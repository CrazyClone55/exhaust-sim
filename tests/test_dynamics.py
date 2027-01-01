#!/usr/bin/env python3
"""Upgrade 4 slice 1 -- exhaustsim/dynamics.py (crank-speed integration).

Fast tests: a handful of 0-D torque-map nodes (one cylinder_cycle each, ~0.45 s)
and short integral marches.  No audio render longer than ~0.4 s.
"""
import hashlib
import json
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from exhaustsim import dynamics as dy  # noqa: E402
from exhaustsim import sweep  # noqa: E402

PRESET = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
ENG = sweep.engine_from_dict(PRESET["engine"])
_CACHE = {}


def tmap(rpms, loads):
    key = (tuple(rpms), tuple(loads))
    if key not in _CACHE:
        _CACHE[key] = dy.GasTorqueMap(PRESET, rpms=list(rpms), loads=list(loads))
    return _CACHE[key]


# --------------------------------------------------------------------------
# torque map / friction
# --------------------------------------------------------------------------
def test_friction_and_map_conventions():
    # Chen-Flynn FMEP [bar] -> N*m through the 4-stroke torque-per-bar factor
    k = dy.torque_per_bar(ENG)
    assert abs(k - ENG.n_cyl * dy.displacement(ENG) / (4 * math.pi)) < 1e-12
    assert abs(k * 1e5 - 25.8) < 1.0            # ~25.8 N*m per bar for 3.2 L
    assert abs(dy.fmep_pa(1000.0) - 1.17e5) < 1e3      # 0.97+0.15+0.05 bar
    assert dy.friction_torque(ENG, 5000.0) > dy.friction_torque(ENG, 1000.0)
    tm = tmap([870.0, 3000.0], [0.0, 1.0])
    # the summed 720-deg trace mean equals the map's mean torque
    tr = tm.trace(3000.0, 1.0)
    assert abs(float(np.mean(tr)) - tm.mean_torque(3000.0, 1.0)) < 0.5
    # firing order 1-5-3-6-2-4 -> six equally spaced torque pulses per 720 deg
    pp0 = tm.ripple_peak_to_peak(870.0, 0.0) / tm.mean_torque(870.0, 0.0)
    pp1 = tm.ripple_peak_to_peak(3000.0, 1.0) / tm.mean_torque(3000.0, 1.0)
    assert 3.0 < pp0 < 6.0 and 2.0 < pp1 < 4.0 and pp0 > pp1
    # WOT mean torque peaks in the upper mid range of the S54
    assert tm.mean_torque(3000.0, 1.0) > tm.mean_torque(870.0, 1.0)
    assert 20.0 < tm.mean_torque(870.0, 0.0) < 80.0


def test_interpolation_error_is_small():
    """0.25 deg table + Catmull-Rom vs a 4x finer 0-D cycle."""
    e = dy.interpolation_error(PRESET, 870.0, 0.0)
    assert e["cubic_rms_frac"] < 0.01 and abs(e["mean_err_nm"]) < 0.5
    assert e["cubic_rms_nm"] < 0.5 and e["cubic_max_nm"] < 10.0
    assert e["dphi_ref_deg"] == pytest.approx(e["dphi_deg"] / 4.0)


# --------------------------------------------------------------------------
# mechanics: steady state, energy, ripple
# --------------------------------------------------------------------------
def test_steady_state_equals_static_equilibrium():
    tm = tmap([6000.0, 6500.0, 7000.0], [1.0])
    grid, row = tm.mean_row(1.0)
    net = [row[i] - dy.friction_torque(ENG, r) for i, r in enumerate(grid)]
    brake = 100.0
    # linear root of  T_gas(rpm) - T_fric(rpm) = brake  (static equilibrium)
    r_star = grid[0] + (grid[1] - grid[0]) * (net[0] - brake) / (net[0] - net[1])
    res = dy.integrate(PRESET, [{"type": "lift", "dur": 0.3, "load": 1.0,
                                 "brake_nm": brake, "gear": 3}],
                       rpm0=r_star, tmap=tm)
    sel = res.t > 0.05
    assert abs(res.rpm[sel].mean() - r_star) < 0.005 * r_star
    assert res.rpm[sel].std() < 0.01 * r_star          # ripple only
    assert abs(res.meta["events"][0]["brake_max_nm"] - brake) < 1e-6


def test_energy_balance_under_acceleration():
    tm = tmap([3000.0, 4000.0, 5000.0], [1.0])
    res = dy.integrate(PRESET, [{"type": "pull", "dur": 0.5, "rpm_to": 5000.0,
                                 "load": 1.0, "gear": 3}], rpm0=3000.0, tmap=tm)
    m = res.meta
    dke = m["ke_end_J"] - m["ke_start_J"]
    assert m["rpm_end"] > 4800.0 and dke > 5000.0
    # d(0.5 J w^2)/dt = P_ind - P_fric - P_load  (trapezoid quadrature)
    res_j = m["energy_residual_J"]
    assert res_j < 0.01 * dke + 5.0
    assert m["work_ind_J"] > m["work_fric_J"] + m["work_load_J"]


def test_idle_ripple_is_firing_order():
    tm = tmap([870.0], [0.0])
    res = dy.integrate(PRESET, [{"type": "idle", "dur": 2.0, "rpm": 870.0}], tmap=tm)
    st = dy.ripple_stats(res.t, res.rpm, win=(0.4, 1.9))
    f_fire = st["mean_rpm"] / 60.0 * 3.0              # n_cyl/2 firings per rev
    assert st["fire_per_rev"] == 3.0
    assert abs(st["f_firing_hz"] - f_fire) < 2.0
    assert abs(st["f_mod_hz"] - f_fire) < 0.05 * f_fire
    # the idle speed is held at the 870 rpm setpoint (active hold gain)
    assert abs(st["mean_rpm"] - 870.0) < 3.0
    # a real but small ripple: ~48 rpm p-p on a heavy stock DMF
    assert 20.0 < st["rpm_pp"] < 80.0
    assert 0.7 < st["firing_swing_pp_mean"] / st["rpm_pp"] < 1.3
    assert 0.02 < st["fm_index_firing"] < 0.2
    # a lighter flywheel ripples proportionally more (J enters domega/dt)
    res_l = dy.integrate(PRESET, [{"type": "idle", "dur": 2.0, "rpm": 870.0}],
                         tmap=tm, j_scale=0.35)
    st_l = dy.ripple_stats(res_l.t, res_l.rpm, win=(0.4, 1.9))
    assert st_l["rpm_pp"] > 1.8 * st["rpm_pp"]


def test_idle_ripple_scales_with_inertia_and_is_not_a_fake_lope():
    """The ripple is purely at firing order; no sub-harmonic lope is added."""
    tm = tmap([870.0], [0.0])
    res = dy.integrate(PRESET, [{"type": "idle", "dur": 2.0, "rpm": 870.0}], tmap=tm)
    st = dy.ripple_stats(res.t, res.rpm, win=(0.6, 1.9))
    # the mean speed is flat (no slow oscillation): 0.5 s block means agree
    bm = [res.rpm[(res.t >= a) & (res.t < a + 0.5)].mean() for a in (0.6, 1.1, 1.6)]
    assert max(bm) - min(bm) < 2.0
    # net change between consecutive firing instants ~ 0 (periodic ripple)
    assert st["firing_swing_mean_abs"] < 0.15 * st["rpm_pp"]
    top = st["ripple_spectrum_top_hz"][0]
    assert abs(top - st["f_firing_hz"]) < 2.0


# --------------------------------------------------------------------------
# shifts: torque cut, sync, rev-match blip
# --------------------------------------------------------------------------
def test_upshift_cut_and_downshift_blip():
    tm = tmap([3000.0, 5000.0], [0.0, 1.0])
    ev = [{"type": "hold", "dur": 0.2, "rpm": 5000.0, "load": 1.0, "gear": 3},
          {"type": "upshift", "gear": 4, "cut": 0.06, "sync": 0.08, "dur": 0.2},
          {"type": "downshift", "gear": 3, "dur": 0.5, "blip": 1.0}]
    res = dy.integrate(PRESET, ev, tmap=tm)
    e_hold, e_up, e_dn = res.meta["events"]
    ratios = PRESET["gearbox"]["ratios"]
    J = dy.engine_inertia(PRESET)[0]

    # --- upshift: ignition/torque cut for `cut` seconds at load 0 --------
    cut = (res.t >= e_up["t0"]) & (res.t <= e_up["t0"] + 0.06)
    assert res.t_ind[cut].mean() < 0.0 and abs(res.t_ind[cut].mean()) < 12.0  # pumping only
    rpm = res.rpm[cut]
    t = res.t[cut]
    rate = (rpm[-1] - rpm[0]) / (t[-1] - t[0])
    tf = dy.friction_torque(ENG, float(rpm[0]))
    expect = -tf / J * 30.0 / math.pi
    assert abs(rate - expect) / abs(expect) < 0.10
    assert rpm[0] - rpm[-1] > 100.0

    # --- sync target = rpm_before * ratio_to / ratio_from ----------------
    target = e_up["rpm_start"] * ratios[3] / ratios[2]
    assert abs(e_up["rpm_end"] - target) < 6.0

    # --- downshift: throttle blip raises rpm back to the 3rd-gear speed --
    target_dn = e_dn["rpm_start"] * ratios[2] / ratios[3]
    assert abs(e_dn["rpm_end"] - target_dn) < 8.0
    assert e_dn["rpm_max"] - e_dn["rpm_start"] > 1000.0
    # the blip is over before the event ends (it is a pulse, not a new hold)
    sel = (res.t >= e_dn["t1"] - 0.02) & (res.t <= e_dn["t1"])
    assert res.load[sel].max() == 0.0


def test_event_validation_and_aliases():
    assert dy.normalize_events([{"type": "lift-off", "dur": 0.5}], PRESET)[0]["type"] == "lift"
    assert dy.normalize_events([{"type": "blip", "dur": 0.5}], PRESET)[0]["type"] == "downshift"
    with pytest.raises(ValueError):
        dy.normalize_events([{"type": "warp", "dur": 0.5}], PRESET)
    with pytest.raises(ValueError):
        dy.normalize_events([{"type": "pull", "dur": 0.0}], PRESET)
    with pytest.raises(ValueError):
        dy.normalize_events([{"type": "upshift", "cut": 0.2, "sync": 0.2, "dur": 0.2}], PRESET)
    # vehicle load model is available for pulls
    evs = dy.normalize_events([{"type": "pull", "dur": 0.1, "load_model": "vehicle"}], PRESET)
    assert evs[0]["load_model"] == "vehicle"


# --------------------------------------------------------------------------
# schedule JSON + synth path + unchanged legacy schedules
# --------------------------------------------------------------------------
def test_dynamic_schedule_render_is_finite_and_uses_fine_trace(tmp_path):
    tm = tmap([870.0, 3000.0], [0.0, 1.0])
    ev = [{"type": "hold", "dur": 0.2, "rpm": 1500.0, "load": 1.0, "gear": 3},
          {"type": "pull", "dur": 0.2, "rpm_to": 2600.0, "load": 1.0, "gear": 3}]
    sched = dy.dynamic_schedule(PRESET, ev, frame_dt=0.05, tmap=tm)
    assert set(sched) >= {"t", "rpm", "load", "gear", "fine", "dynamic"}
    assert sched["t"].shape == sched["rpm"].shape == sched["load"].shape == sched["gear"].shape
    assert np.all(np.diff(sched["t"]) > 0) and np.all(sched["rpm"] > 800.0)
    json.dumps(sched["dynamic"])                      # JSON-safe summary
    fine = sched["fine"]
    assert fine["dt"] == pytest.approx(5e-4) and len(fine["rpm"]) >= 700

    # the frame rpm is the cycle mean of the fine trace (ripple NOT aliased)
    tf = sched["t"][3]
    i0 = int(round(tf / fine["dt"]))
    i1 = int(round(sched["t"][4] / fine["dt"]))
    assert abs(sched["rpm"][3] - float(np.mean(fine["rpm"][i0:i1]))) < 1.0

    fd = sweep.render(PRESET, sched, fs=48000, frame_dt=0.05, f_max=5000.0, verbose=False)
    assert fd.fine is not None
    wav = sweep.synthesize(fd, fs=48000, f_max=5000.0, verbose=False)
    assert np.isfinite(wav).all() and np.max(np.abs(wav)) > 0.0
    assert abs(wav.size / 48000.0 - sched["t"][-1]) < 0.01


def test_fine_trace_drives_the_synthesised_phase():
    """synthesize() integrates the phase from fd.fine (not the 20 ms frames)."""
    n = 5
    t = np.arange(n) * 0.25
    rpm = np.full(n, 870.0)
    rpm_fine = 870.0 + 25.0 * np.sin(2 * np.pi * 43.5 * np.arange(2001) * 5e-4)
    A = np.zeros((n, 101), dtype=complex)
    A[:, 100] = 1.0
    fd = sweep.FrameData(t=t, rpm=rpm, load=np.zeros(n), gear=np.ones(n, int), A=A,
                         n_orders=np.arange(101), f_cycle=rpm / 120.0,
                         mdot_bank=np.zeros(n), T_port=np.zeros(n),
                         flow_pulse=np.zeros((n, 4)), flow_reps=6.0,
                         fine=(np.arange(2001) * 5e-4, rpm_fine / 120.0))
    from scipy.signal import hilbert
    wav = sweep.synthesize(fd, fs=48000, f_max=40000.0, verbose=False)
    # analytic phase of a single harmonic -> instantaneous cycle frequency
    ph = np.unwrap(np.angle(hilbert(wav)))
    f_inst = np.diff(ph) / (2 * np.pi / 48000.0) / 100.0
    # block means over 2 ms (the zero-crossing / Hilbert noise averages out)
    nb = len(f_inst) // 96
    tb = (np.arange(nb) * 96 + 48) / 48000.0
    fb = f_inst[:nb * 96].reshape(nb, 96).mean(axis=1)
    f_ref = np.interp(tb, fd.fine[0], fd.fine[1])
    assert np.max(np.abs(fb[2:-2] - f_ref[2:-2])) / np.mean(f_ref) < 0.01
    assert fb[2:-2].max() - fb[2:-2].min() > 0.5 * (f_ref[2:-2].max() - f_ref[2:-2].min())
    # without the fine trace the phase is frame-interpolated and flat
    fd.fine = None
    wav0 = sweep.synthesize(fd, fs=48000, f_max=40000.0, verbose=False)
    ph0 = np.unwrap(np.angle(hilbert(wav0)))
    f0 = np.diff(ph0) / (2 * np.pi / 48000.0) / 100.0
    n0 = len(f0) // 96
    f0b = f0[:n0 * 96].reshape(n0, 96).mean(axis=1)
    assert np.std(f0b[2:-2]) < 0.005 and abs(np.mean(f0b) - 870.0 / 120.0) < 0.01


@pytest.mark.parametrize("name,segs,digest", [
    ("idle", [{"dur": 2.0, "rpm": 870.0, "load": 0.0, "gear": 1}],
     "6450c2e23efe611654b528c323e22fd6"),
    ("dyno", [{"dur": 3.0, "rpm": [1500.0, 8000.0], "load": 1.0, "gear": 3}],
     "ba6b392b00d25d3fc91b3a2d59fefe64"),
    ("gears", [{"dur": 0.5, "rpm": 2500.0, "load": 0.0, "gear": 2},
               {"dur": 3.0, "rpm": [2500.0, 7500.0], "load": 1.0, "gear": 2},
               {"dur": 0.3, "rpm": [7500.0, 4550.0], "load": 0.0, "gear": 3},
               {"dur": 3.0, "rpm": [4550.0, 7500.0], "load": 1.0, "gear": 3}],
     "7baadb62dc6b85abec478afe32ab69cd"),
    ("json", [{"dur": 1.0, "rpm": 3000.0, "load": 0.3, "gear": 3,
               "shape": "exp", "ramp_in": 0.2}],
     "bf8ed85a563ce99ec678e4a8a840aa92"),
])
def test_existing_schedules_unchanged(name, segs, digest):
    """make_schedule() for the existing schedule kinds is unchanged in shape.

    The frame grid and count are the legacy ones; the only difference since the
    review fix (615ee9d) is the closing sample, which now carries the last
    segment's end value instead of repeating the last interior sample (dyno:
    7891.67 rpm -> 8000.0 at the same 61 frames).  Digests re-pinned for that
    measured change; idle (r0 == r1) is unchanged and still matches its
    pre-fix digest.
    """
    s = sweep.make_schedule(segs, 0.05)
    blob = json.dumps({k: [round(float(x), 6) for x in s[k]] for k in ("t", "rpm", "load")},
                      sort_keys=True)
    assert hashlib.md5(blob.encode()).hexdigest() == digest, name

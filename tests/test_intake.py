"""Tests for the parallel intake tract (exhaustsim.intake)."""
from __future__ import annotations

import json
import math

import numpy as np
import pytest

from exhaustsim import intake, sweep
from exhaustsim import physics as ph
from exhaustsim.geometry import OpPoint
from exhaustsim.source import bank_source


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def _intake_preset(preset, **over):
    import copy
    p = copy.deepcopy(preset)
    p.setdefault("sim", {})["intake"] = dict({"on": True}, **over)
    return p


def _op_from_src(src, rpm=6000.0, load=1.0):
    return OpPoint(rpm=rpm, load=load, mdot_bank=src["mdot_bank"], T_port=src["T_port"])


def _rms(x):
    return float(np.sqrt(np.sum(np.abs(x[1:]) ** 2)))


# ---------------------------------------------------------------------------
# throttle plate
# ---------------------------------------------------------------------------
def test_throttle_open_area_table():
    """Doc §4.3 values for a = 8/50 = 0.16, phi0 = 5 deg."""
    phi = np.array([10.0, 15.0, 20.0, 30.0, 45.0, 60.0])
    ref = np.array([0.030, 0.049, 0.076, 0.151, 0.315, 0.533])
    got = intake.throttle_open_area_frac(phi, closed_deg=5.0, a=0.16)
    assert got.shape == phi.shape
    # the doc quotes the table to 3 decimals (0.0297 vs 0.030 at 10 deg is a
    # 0.9 % relative difference), so compare at that resolution
    assert np.allclose(got, ref, atol=6e-4, rtol=0.0)


def test_throttle_open_area_no_nan_up_to_90():
    phi = np.linspace(0.0, 90.0, 181)
    got = intake.throttle_open_area_frac(phi, a=0.16)
    assert np.all(np.isfinite(got))
    assert np.all((got >= 0.0) & (got <= 1.0))
    assert np.all(np.diff(got) >= -1e-12)          # monotone non-decreasing
    # the raw geometry law keeps a small shaft leakage gap at/below the 5 deg
    # stop (0.014 at 0 deg), it is not forced to zero
    assert got[0] < 0.02
    assert float(intake.throttle_open_area_frac(90.0, a=0.16)) == 1.0


def test_throttle_angle_inverse_round_trip():
    for frac in (0.03, 0.049, 0.076, 0.151, 0.315, 0.533):
        ang = intake.throttle_angle_for_open_frac(frac, closed_deg=5.0, a=0.16)
        back = intake.throttle_open_area_frac(ang, closed_deg=5.0, a=0.16)
        assert back == pytest.approx(frac, abs=2e-4)
        assert 5.0 <= ang <= 90.0


def test_throttle_R_ac_formula_and_monotonic():
    bore, cd, mdot = 0.05, 0.64, 0.05
    A_bore = math.pi * bore ** 2 / 4.0
    loads = np.array([0.02, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0])
    R = np.array([intake.throttle_R_ac(l, mdot, bore=bore, cd=cd) for l in loads])
    assert np.all(np.isfinite(R)) and np.all(R > 0)
    assert np.all(np.diff(R) < 0)                   # decreasing with load
    # hand check at load = 0.5 (open area fraction = 0.5)
    zeta = (1.0 / (cd * 0.5)) ** 2 - 1.0
    assert R[4] == pytest.approx(0.5 * zeta * mdot / A_bore ** 2)
    # at load = 1 the plate is fully open (Cd loss only): finite and positive
    zeta1 = (1.0 / cd) ** 2 - 1.0
    assert R[-1] == pytest.approx(0.5 * zeta1 * mdot / A_bore ** 2)
    assert 1e3 < R[-1] < 1e5          # ~9.3e3 Pa s/m^3 at 0.05 kg/s


# ---------------------------------------------------------------------------
# configuration / network build
# ---------------------------------------------------------------------------
def test_intake_cfg_defaults_and_override(preset):
    cfg = intake.intake_cfg({"sim": {}})
    for k, v in intake.DEFAULTS.items():
        assert cfg[k] == v
    assert cfg["on"] is False
    cfg2 = intake.intake_cfg({"sim": {"intake": {"on": True, "airbox_volume_l": 6.0}}})
    assert cfg2["on"] is True and cfg2["airbox_volume_l"] == 6.0
    assert cfg2["snorkel_len"] == 0.30


def test_build_intake_topology_shunt_and_tail(preset):
    p = _intake_preset(preset)
    op = OpPoint(rpm=3000.0, load=1.0, mdot_bank=0.05, T_port=900.0)
    m = intake.build_intake(p, op, eng=None)
    labels = [e.label for e in m.edges]
    assert labels == ["trumpet", "throttle", "runner", "snorkel"]
    # chain valve -> throttle -> runner_in -> airbox -> mouth
    assert m.edges[0].a == "valve" and m.edges[0].b == "throttle"
    assert m.edges[1].a == "throttle" and m.edges[1].b == "runner_in"
    assert m.edges[1].length == 0.0 and m.edges[1].R_ac > 0
    assert m.edges[2].a == "runner_in" and m.edges[2].b == "airbox"
    assert m.edges[3].a == "airbox" and m.edges[3].b == "mouth"
    assert m.shunt_node_name == "airbox" and m.mouth_node == "mouth"
    assert m.src_node == "valve"
    T = 298.0
    c = float(ph.c_sound(T, 1.40))
    rho = float(ph.density(ph.P_ATM, T))
    assert m.meta["c"] == pytest.approx(c)
    assert m.shunt_C == pytest.approx(10e-3 / (rho * c * c))
    # ducts all at intake temperature / ambient pressure
    for e in m.edges:
        assert e.T_in == pytest.approx(T) and e.T_out == pytest.approx(T)
    # tail geometry from cfg dist=1.5, z_mouth=0.6, cos_dir=0.6, mic height 0.35
    t = m.tail
    assert t["diam"] == pytest.approx(0.07)
    assert t["r2"] == pytest.approx(math.sqrt(1.5 ** 2 + (0.6 + 0.35) ** 2))
    assert t["cos_g"] == pytest.approx((0.6 + 0.35) / t["r2"])
    assert t["cos_d1"] == pytest.approx(0.6) and t["cos_d2"] == pytest.approx(0.6)
    assert t["r"] == pytest.approx(math.sqrt(1.5 ** 2 + (0.6 - 0.35) ** 2))


def test_mdot_total_scaling_from_op(preset):
    p = _intake_preset(preset)
    eng = sweep.engine_from_dict(p["engine"])
    op = OpPoint(mdot_bank=0.05, load=1.0)
    m = intake.build_intake(p, op, eng=eng)
    expect = 0.05 * eng.n_cyl / len(eng.bank_a) / eng.fuel_ratio
    assert m.meta["mdot_total"] == pytest.approx(expect)
    m2 = intake.build_intake(p, op, eng=None)
    assert m2.meta["mdot_total"] == pytest.approx(0.10)
    # zero flow must not make the throttle edge singular
    m0 = intake.build_intake(p, OpPoint(mdot_bank=0.0, load=1.0), eng=eng)
    assert m0.edges[1].R_ac > 0


# ---------------------------------------------------------------------------
# Helmholtz resonance
# ---------------------------------------------------------------------------
def test_helmholtz_resonance_peak_and_model(preset):
    """Peak of |p_mouth| near doc's 56.5 Hz for V=10 L, 0.30 m / 70 mm snorkel.

    The doc value (56.5 Hz) uses both-end flanged end corrections (L + 1.7a);
    this model only carries the mouth-side unflanged end correction supplied by
    the radiation admittance (0.6133a), so its own closed form is ~60.3 Hz.
    The damped pressure peak sits at ~57 Hz, i.e. between the two.
    """
    p = _intake_preset(preset)
    op = OpPoint(rpm=6000.0, load=1.0, mdot_bank=0.0, T_port=300.0)  # quiescent
    f = np.arange(40.0, 80.0, 0.05)
    G, meta = intake.intake_transfer(p, op, f, eng=None)
    model = meta["model"]
    sol = intake.solve_intake(model, f)
    im = model.nodes.index(model.mouth_node)
    f_peak = float(f[np.argmax(np.abs(sol["P"][:, im]))])
    assert abs(f_peak - 56.5) / 56.5 < 0.05          # doc §4.1 anchor
    assert abs(f_peak - meta["f_helmholtz"]) / meta["f_helmholtz"] < 0.08
    assert abs(meta["f_helmholtz"] / 56.5 - 1.0) < 0.10
    # mass-flow free: G must also peak at the same frequency
    assert abs(float(f[np.argmax(np.abs(G))]) - f_peak) < 1.0


def test_airbox_volume_lowers_helmholtz(preset):
    peaks, closed = [], []
    for V in (6.0, 8.0, 10.0, 12.0):
        p = _intake_preset(preset, airbox_volume_l=V)
        op = OpPoint(mdot_bank=0.0, load=1.0, T_port=300.0)
        f = np.arange(40.0, 120.0, 0.1)
        G, meta = intake.intake_transfer(p, op, f, eng=None)
        closed.append(meta["f_helmholtz"])
        peaks.append(float(f[np.argmax(np.abs(G))]))
    assert np.all(np.diff(closed) < 0)
    assert np.all(np.diff(peaks) < 0)
    # closed form scales as 1/sqrt(V): 10 L -> 60.26 Hz, 6 L -> 77.8 Hz
    assert closed[2] == pytest.approx(60.26, rel=1e-2)
    assert closed[0] == pytest.approx(closed[2] * math.sqrt(10.0 / 6.0), rel=1e-6)


# ---------------------------------------------------------------------------
# transfer / pressure
# ---------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stock_6000(preset):
    p = _intake_preset(preset)
    eng = sweep.engine_from_dict(p["engine"])
    src = bank_source(eng, 6000.0, 1.0)
    op = _op_from_src(src)
    return p, eng, src, op


def test_transfer_stock_6000_wot(stock_6000):
    p, eng, src, op = stock_6000
    f = np.geomspace(100.0, 3000.0, 1200)
    G, meta = intake.intake_transfer(p, op, f, eng=eng)
    assert G.shape == f.shape and np.iscomplexobj(G)
    assert np.all(np.isfinite(G))
    assert np.all(np.abs(G) > 0.0)
    # 100 Hz .. 3 kHz: no band where the response collapses to nothing
    assert np.min(np.abs(G)) > 0.05
    assert np.max(np.abs(G)) > 10.0
    # smooth (median step on a 0.28 % log grid; the runner resonance at ~234 Hz
    # is narrow and must not be used as a smoothness measure)
    dlog = np.abs(np.diff(np.log(np.abs(G))))
    assert np.median(dlog) < 0.05
    assert np.percentile(dlog, 90) < 0.5
    # metadata
    # exterior.tail_factor is applied when exhaustsim.exterior exists; the
    # flag only records which path was taken (the module may land separately)
    assert isinstance(meta["exterior"], bool)
    assert meta["f_helmholtz"] == pytest.approx(60.26, rel=1e-2)
    assert meta["mdot_total"] > 0.15                 # ~0.21 kg/s at 6000 WOT
    assert meta["R_ac"] > 0.0


def test_pressure_inline6_harmonics(stock_6000):
    """Inline-6 on one airbox: summed source has period 120 deg -> n = 6, 12, ...

    (SA + SB with equal per-cylinder amplitudes: even multiples of 3 survive,
    odd multiples of 3 cancel because bank B is 120 deg from bank A.)
    """
    p, eng, src, op = stock_6000
    out = intake.intake_pressure(p, eng, 6000.0, 1.0, 36, src=src, op=op)
    assert out.shape == (37,)
    assert out[0] == 0.0
    mx = np.max(np.abs(out))
    assert mx > 0.1
    keep = [n for n in range(1, 37) if n % 6 == 0]
    drop = [n for n in range(1, 37) if n % 6 != 0]
    assert np.all(np.abs(out[keep]) > 1e-4 * mx)
    assert np.all(np.abs(out[drop]) < 1e-9 * mx)


def test_pressure_load_attenuation(stock_6000):
    p, eng, src, op = stock_6000
    p1 = intake.intake_pressure(p, eng, 6000.0, 1.0, 36, src=src, op=op)
    p2 = intake.intake_pressure(p, eng, 6000.0, 0.2, 36)
    db = 20.0 * math.log10(_rms(p2) / _rms(p1))
    assert db < -5.0


def test_gain_db_shift(preset, stock_6000):
    p, eng, src, op = stock_6000
    g0 = intake.intake_pressure(p, eng, 6000.0, 1.0, 24, src=src, op=op)
    p6 = _intake_preset(preset, gain_db=6.0)
    g6 = intake.intake_pressure(p6, eng, 6000.0, 1.0, 24, src=src, op=op)
    ratio = np.abs(g6[1:]) / np.abs(g0[1:])
    assert np.allclose(ratio, 10.0 ** (6.0 / 20.0), rtol=1e-9)


def test_off_returns_zeros(preset, stock_6000):
    p_off = _intake_preset(preset, on=False)
    eng = stock_6000[1]
    out = intake.intake_pressure(p_off, eng, 6000.0, 1.0, 12)
    assert out.shape == (13,) and np.all(out == 0.0)
    # build_intake still works with on=False (the flag is a caller-side gate)
    m = intake.build_intake(p_off, OpPoint(mdot_bank=0.05), eng=eng)
    assert len(m.edges) == 4


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------
def test_intake_report(preset):
    rep = intake.intake_report(preset)
    for k in ("f_helmholtz", "f_quarter_runner", "throttle_table", "tail"):
        assert k in rep
    assert rep["f_helmholtz"] > 50.0 and rep["f_helmholtz"] < 70.0
    assert 200.0 < rep["f_quarter_runner"] < 350.0
    tab = rep["throttle_table"]
    assert len(tab) >= 4
    for row in tab:
        assert set(row) == {"load", "open_frac", "angle_deg", "R_ac"}
        assert 0.0 < row["open_frac"] <= 1.0
        assert 5.0 <= row["angle_deg"] <= 90.0
        assert row["R_ac"] > 0.0
    # R_ac falls as the throttle opens, angle rises
    assert np.all(np.diff([r["R_ac"] for r in tab]) < 0)
    assert np.all(np.diff([r["angle_deg"] for r in tab]) > 0)
    assert rep["tail"]["diam"] == pytest.approx(0.07)
# ===========================================================================
# EngineLab Upgrade 2, slice 1 - lumped intake tract (exhaustsim.intake0d)
# ===========================================================================
from exhaustsim import cylinder0d as c0d
from exhaustsim import intake0d as i0


@pytest.fixture(scope="session")
def eng_l(preset):
    """Stock engine forced onto the lumped tract (the preset ships static)."""
    import copy
    p = copy.deepcopy(preset)
    p["engine"]["intake"]["model"] = "lumped"
    return sweep.engine_from_dict(p["engine"])


@pytest.fixture(scope="session")
def eng_flap(preset):
    """Engine with the two-stage resonance flap enabled (lumped tract)."""
    import copy
    p = copy.deepcopy(preset)
    p["engine"]["intake"].update({"model": "lumped", "flap": True})
    return sweep.engine_from_dict(p["engine"])


def _cyl_state(eng, rpm, load):
    """(m_res, T_ivo) of a settled cycle at (rpm, load) - seeds an event."""
    r = c0d.cylinder_cycle(eng, float(rpm), load)
    g = i0.IntakeTract(eng, float(rpm))
    V_ivo, _ = i0._vol_dvol(eng, g.phi_iv)
    V_ivc, _ = i0._vol_dvol(eng, 588.0)
    T_ivo = r["T_res"] * (V_ivo / V_ivc) ** (1.0 - eng.gamma)
    return r, g, r["m_res"], T_ivo


def test_lumped_plenum_mass_and_energy_conservation(eng_l):
    eng = eng_l
    """Dynamic CV: m_pl - m_pl0 = dm_thr - dm_val and U_pl - U_pl0 = dU_thr - dU_val."""
    r, g, m_res, T_ivo = _cyl_state(eng, 3000.0, 1.0)
    A_thr = c0d.throttle_manifold_ratio(eng, 3000.0, 1.0)[1]
    ev = i0.intake_event(g, 0.98e5, g.T_pl0, m_res, T_ivo, A_thr, g.V_cv, hold_p=False)
    dm = (ev["m_pl"] - ev["m_pl0"]) - (ev["dm_thr"] - ev["dm_val"])
    assert abs(dm) < 1e-9 * abs(ev["dm_val"])
    # cylinder side: what the plenum lost is what the cylinder gained
    assert ev["m_tot"] - m_res == pytest.approx(ev["dm_val"], rel=1e-9)
    U = ev["m_pl"] * g.cv * ev["T_pl"] - ev["m_pl0"] * g.cv * g.T_pl0
    dE = U - (ev["dU_thr"] - ev["dU_val"])
    assert abs(dE) < 5e-3 * abs(ev["dU_val"])
    # the event drew a good part of the plenum charge; at WOT the throttle refills it
    assert ev["m_air"] > 0.3 * ev["m_pl0"]
    assert 0.8 * ev["p_pl0"] < ev["p_pl"] < 1.05 * ph.P_ATM


def test_throttle_law_monotone_in_load_and_area(eng_l):
    eng = eng_l
    loads = [0.0, 0.1, 0.25, 0.5, 0.75, 1.0]
    A = [c0d.throttle_manifold_ratio(eng, 3000.0, l)[1] for l in loads]
    assert all(b > a for a, b in zip(A, A[1:]))
    g = i0.IntakeTract(eng, 3000.0)
    A_wot = A[-1]
    # supply falls with plenum pressure, chokes below P_ATM*rcrit and reverses above P_ATM
    f = [g.throttle_flow(p, g.T_pl0, A_wot) for p in (0.3e5, 0.5e5, 0.7e5, 0.95e5, 1.0e5, 1.05e5)]
    assert f[0] == pytest.approx(f[1], rel=1e-9)          # choked plateau
    assert all(b < a for a, b in zip(f[1:], f[2:]))       # then falling, tapping out
    assert f[-1] < 0.0                                     # backflow into the airbox
    # bigger area -> more flow at the same pressure drop
    assert g.throttle_flow(0.9e5, g.T_pl0, 2 * A_wot) > g.throttle_flow(0.9e5, g.T_pl0, A_wot)
    assert g.throttle_flow(0.9e5, g.T_pl0, 0.0) == 0.0


def test_ram_charging_ve_peak_present(eng_l, preset):
    eng = eng_l
    """Lumped trapped mass -> ve(rpm) with the runner's ram peak (no ve_curve)."""
    ve = {}
    for rpm in (1500.0, 4000.0, 6000.0, 8000.0):
        r, g, m_res, T_ivo = _cyl_state(eng, rpm, 1.0)
        A_thr = c0d.throttle_manifold_ratio(eng, rpm, 1.0)[1]
        s = i0.solve_plenum(g, A_thr, g.V_cv, m_res, T_ivo)
        assert abs(s["p_pl"] - s["p_pl0"]) >= 0.0
        ve[rpm] = s["m_air"] / (float(ph.density(ph.P_ATM, eng.T_intake)) * c0d._vd(eng))
        assert 0.98e5 < s["p_pl"] < 1.03e5          # WOT plenum ~ ambient
    assert ve[6000.0] > ve[1500.0] + 0.05            # ram rise with rpm
    assert ve[6000.0] > ve[8000.0] > ve[4000.0]      # peak near the tuned speed
    # the cylinder path agrees with the standalone balance
    assert r["ve_int"] > 0.9


def test_idle_plenum_pressure(eng_l):
    eng = eng_l
    """Idle plenum ~0.35 bar measured; the lumped tract lands at ~0.29 bar."""
    r, g, m_res, T_ivo = _cyl_state(eng, 870.0, 0.0)
    A_idle = c0d.idle_throttle_area(eng)
    s = i0.solve_plenum(g, A_idle, g.V_cv, m_res, T_ivo)
    assert 0.20e5 < s["p_pl"] < 0.45e5
    assert abs(s["p_pl"] - 0.35e5) < 0.10e5
    assert r["p_pl"] == pytest.approx(s["p_pl"], rel=0.02)


def test_lift_off_plenum_vacuum(eng_l):
    eng = eng_l
    """Throttle snapped shut from WOT: deep vacuum within a few cycles."""
    r, g, m_res, T_ivo = _cyl_state(eng, 8000.0, 1.0)
    A_idle = c0d.idle_throttle_area(eng)
    lo = i0.lift_off(g, A_idle, m_res, T_ivo, p_start=r["p_pl"], n_cycles=5)
    assert lo["p_hist"][0] < 60e3
    assert lo["p_hist"][1] < 35e3                      # < 35 kPa after 2 cycles
    assert lo["p_min"] < 25e3                          # suction pulse inside the event
    assert lo["p_last"] < lo["p_hist"][0]


def test_intake_reversion_bidirectional(eng_l):
    eng = eng_l
    """Runner P below cylinder P -> flow reverses into the runner at IVO."""
    r, g, m_res, T_ivo = _cyl_state(eng, 3000.0, 1.0)
    A_thr = c0d.throttle_manifold_ratio(eng, 3000.0, 1.0)[1]
    tr = i0.intake_event(g, 0.15e5, g.T_pl0, 2.0e-4, 900.0, A_thr, g.V_cv,
                         hold_p=False, trace=True)
    mdot = tr["trace"][:, 1]
    assert mdot.min() < -0.01                          # kg/s, negative = reversion
    assert mdot.max() > 0.01
    # the steady-flow law is signed too
    assert g.mss(0.5e5, g.T_pl0, 0.9e5, 900.0, 1e-4) < 0.0
    assert g.mss(0.9e5, g.T_pl0, 0.5e5, 900.0, 1e-4) > 0.0


def test_trapped_mass_grid_convergence(eng_l):
    eng = eng_l
    """m_air is grid-converged in the cycle substep count."""
    r, g, m_res, T_ivo = _cyl_state(eng, 3000.0, 1.0)
    A_thr = c0d.throttle_manifold_ratio(eng, 3000.0, 1.0)[1]
    m = [i0.intake_event(g, 0.98e5, g.T_pl0, m_res, T_ivo, A_thr, g.V_cv,
                         sub_mult=sm, hold_p=False)["m_air"] for sm in (1.0, 2.0, 4.0)]
    spread = (max(m) - min(m)) / (sum(m) / 3.0)
    assert spread < 2e-3                               # 0.2 % across 4x refinement


def test_static_model_bit_identical(eng_l, preset):
    """intake_model="static" keeps the ve_curve charge: hash of a frame at HEAD."""
    import copy
    import hashlib
    ps = copy.deepcopy(preset)
    ps["engine"].pop("intake", None)
    es = sweep.engine_from_dict(ps["engine"])
    assert es.intake_model == "static"
    r = c0d.cylinder_cycle(es, 3000.0, 0.5)
    assert hashlib.md5(np.ascontiguousarray(r["mdot"]).tobytes()).hexdigest() == \
        "4e3461fce6cb5f0d57f68d458d43966f"
    assert r["intake_model"] == "static" and r["n_bal"] == 0
    # static charge: m_air = x_man * ve_curve * rho * Vd, so ve_int = x_man * ve
    assert r["ve_int"] == pytest.approx(r["x_man"] * r["ve"], rel=1e-12)
    assert r["p_pl"] == 0.0
    rl = c0d.cylinder_cycle(eng_l, 3000.0, 0.5)
    assert rl["intake_model"] == "lumped" and rl["p_pl"] > 0.0 and rl["n_bal"] > 0


# ===========================================================================
# EngineLab Upgrade 2, slice 2 - two-stage variable intake (resonance flap)
# ===========================================================================
def test_flap_switch_selects_the_two_runner_states_with_hysteresis(eng_flap):
    """DISA-style flap: long path below 3750 rpm, short path from 4100 rpm,
    previous state held inside the band; sharp state change at the edges."""
    e = eng_flap
    assert e.flap is True and e.flap_close_rpm == 3750.0 and e.flap_open_rpm == 4100.0
    # outside the band the state is unambiguous and independent of history
    for rpm in (1000.0, 3000.0, 3750.0):
        g = i0.IntakeTract(e, rpm)
        assert g.flap == 0 and g.L_r == pytest.approx(e.runner_len)          # 300 mm long path
    for rpm in (4100.0, 5000.0, 8000.0):
        g = i0.IntakeTract(e, rpm)
        assert g.flap == 1 and g.L_r == pytest.approx(e.runner_len_short)    # 250 mm short path
    # inertance really changes with the state
    gl, gs = i0.IntakeTract(e, 3000.0), i0.IntakeTract(e, 6000.0)
    assert gs.A_L == pytest.approx(gl.A_L * e.runner_len / e.runner_len_short, rel=1e-12)
    # hysteresis band 3750 < rpm < 4100: hold the previous state ...
    for rpm in (3751.0, 3900.0, 4099.0):
        assert i0.flap_state(e, rpm, prev=0) == 0
        assert i0.flap_state(e, rpm, prev=1) == 1
        assert i0.IntakeTract(e, rpm).flap == 0            # no history -> long path
    # ... so a sweep up opens at 4100 and a sweep down closes only at 3750
    assert [i0.flap_state(e, r, prev=0) for r in (3000, 3900, 4099, 4100)] == [0, 0, 0, 1]
    assert [i0.flap_state(e, r, prev=1) for r in (5000, 4100, 3900, 3751, 3750)] == [1, 1, 1, 1, 0]
    # the stock S54 preset has no flap: the state is always the long path
    import copy
    from exhaustsim import sweep as sw
    q = json.loads(open(preset_path()).read())
    assert q["engine"]["intake"]["flap"] is False
    e0 = sw.engine_from_dict(copy.deepcopy(q["engine"]))
    assert i0.flap_state(e0, 8000.0, prev=1) == 0
    assert i0.IntakeTract(e0, 8000.0).L_r == pytest.approx(e0.runner_len)


def preset_path():
    import pathlib
    return pathlib.Path(__file__).resolve().parents[1] / "data" / "e46m3_stock.json"


def test_flap_switch_ve_continuity(eng_flap):
    """ve(rpm) is continuous across the 4100 rpm switch: the runner length step
    300 -> 250 mm moves the trapped VE by ~0.013, not a discontinuity."""
    e = eng_flap
    vb = c0d.cylinder_cycle(e, 4099.0, 1.0)["ve_int"]
    va = c0d.cylinder_cycle(e, 4101.0, 1.0)["ve_int"]
    assert vb > va                                   # long path charges slightly better
    assert 0.0 < vb - va < 0.025                     # measured 0.0131
    # the step is small next to the rpm ramp itself: the uninterrupted long-path
    # curve climbs ~0.15 between 3000 and 6000 rpm, the switch moves it ~0.013
    ramp = c0d.cylinder_cycle(e, 6000.0, 1.0)["ve_int"] - c0d.cylinder_cycle(e, 3000.0, 1.0)["ve_int"]
    assert (vb - va) < 0.2 * ramp
    # and both sides sit on the single-path (no-flap) curve within 0.02: the
    # runner-length step is a kink in the slope, not a jump in the charge
    import copy
    from exhaustsim import sweep as sw
    q = json.loads(open(preset_path()).read())
    q["engine"]["intake"].update({"model": "lumped", "flap": False})
    e_noflap = sw.engine_from_dict(copy.deepcopy(q["engine"]))
    v_lo = c0d.cylinder_cycle(e_noflap, 4099.0, 1.0)["ve_int"]
    v_hi = c0d.cylinder_cycle(e_noflap, 4101.0, 1.0)["ve_int"]
    assert abs(vb - v_lo) < 1e-9                     # below the switch = long path
    assert 0.0 < v_hi - va < 0.025                   # above it = the shorter runner
    assert abs(va - v_lo) < 0.02 and abs(vb - v_hi) < 0.02


@pytest.fixture(scope="session")
def lumped_ve(preset):
    """Lumped WOT ve(rpm) every 500 rpm (no flap, no static override)."""
    import copy
    p = copy.deepcopy(preset)
    p["engine"]["intake"]["model"] = "lumped"
    e = sweep.engine_from_dict(p["engine"])
    return {rpm: c0d.cylinder_cycle(e, float(rpm), 1.0)["ve_int"]
            for rpm in range(1000, 8001, 500)}


def test_lumped_peak_rpm_location(preset, lumped_ve, eng_flap):
    """Geometry alone does not put the lumped VE peak on the dyno peak.

    Measured S54: torque peak 365 Nm at 4900 rpm (ve_curve peaks 1.150 at
    4900).  The single-runner lumped tract peaks at 6000 rpm and misses the
    measured curve by up to 0.072 in 2000-7500 rpm; the two-stage flap moves
    the peak further out (6500) and only trims |dve| to 0.072.  This pins the
    mismatch that keeps the preset on ``model = "static"``.
    """
    curve = preset["engine"]["ve_curve"]
    x = np.array([q[0] for q in curve]); y = np.array([q[1] for q in curve])
    peak_meas = float(x[int(np.argmax(y))])
    assert peak_meas == 4900.0
    rpm_peak = max(lumped_ve, key=lambda r: lumped_ve[r])
    assert rpm_peak == 6000
    assert abs(rpm_peak - peak_meas) > 500.0        # outside the +-500 rpm target
    dev = {r: lumped_ve[r] - float(np.interp(r, x, y)) for r in lumped_ve}
    band = [r for r in lumped_ve if 2000 <= r <= 7500]
    worst = max(abs(dev[r]) for r in band)
    assert worst == pytest.approx(0.0725, abs=0.005)  # target was <= 0.04
    assert worst > 0.04
    assert dev[4000] < -0.05 and dev[1500] > 0.10     # the shape error in words
    # flap on does not rescue it: peak 6500, same 0.0725 at 4000
    ve_flap = {r: c0d.cylinder_cycle(eng_flap, float(r), 1.0)["ve_int"]
               for r in (3000, 4000, 5000, 6000, 6500, 7500)}
    assert max(ve_flap, key=lambda r: ve_flap[r]) == 6500
    assert abs(ve_flap[4000] - float(np.interp(4000, x, y))) > 0.05


def test_default_selection_pin(preset):
    """The stock preset ships the static measured charge; lumped is opt-in."""
    assert preset["engine"]["intake"]["model"] == "static"
    e = sweep.engine_from_dict(preset["engine"])
    assert e.intake_model == "static" and e.flap is False
    r = c0d.cylinder_cycle(e, 3000.0, 1.0)
    assert r["intake_model"] == "static" and r["n_bal"] == 0 and r["p_pl"] == 0.0
    # ve follows the measured curve exactly at WOT
    assert r["ve_int"] == pytest.approx(float(np.interp(3000.0, [q[0] for q in preset["engine"]["ve_curve"]],
                                                        [q[1] for q in preset["engine"]["ve_curve"]])))
    # the lumped tract stays available through the preset key
    import copy
    p = copy.deepcopy(preset)
    p["engine"]["intake"]["model"] = "lumped"
    rl = c0d.cylinder_cycle(sweep.engine_from_dict(p["engine"]), 3000.0, 1.0)
    assert rl["intake_model"] == "lumped" and rl["p_pl"] > 0.0

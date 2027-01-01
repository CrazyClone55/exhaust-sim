#!/usr/bin/env python3
"""Regression tests for the two review synthesis findings.

Finding B: make_schedule ramps must reach their target rpm and the rpm-vs-time
curve must not depend on the frame step (Python and JS).
Finding A: synthesize must remove the port->mic acoustic delay phase before
interpolating complex harmonic amplitudes, restore it at the instantaneous
cycle frequency, and refine extreme rpm transients; measured against a 1 ms
reference the interpolation error must be below -25 dB in all three octave
bands 0.5-1 / 1-2 / 2-4 kHz at 20 ms frames.

Fast: uses analytic frame amplitudes (no network solves) for the synthesis
error, and the built web/studio.html core under node for JS schedule parity.
"""
import json
import pathlib
import subprocess
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from exhaustsim import sweep  # noqa: E402

FS = 48000.0
F_MAX = 7000.0
TAU = 0.01034          # typical derived delay of these ramps [s], labelled test input
BANDS = ((500.0, 1000.0), (1000.0, 2000.0), (2000.0, 4000.0))


def _band_error_db(x, ref):
    freqs = np.fft.rfftfreq(len(ref), 1.0 / FS)
    ps = np.abs(np.fft.rfft(ref)) ** 2
    pe = np.abs(np.fft.rfft(x - ref)) ** 2
    out = []
    for lo, hi in BANDS:
        m = (freqs >= lo) & (freqs < hi)
        out.append(10.0 * np.log10(max(np.sum(pe[m]), 1e-30) /
                                   max(np.sum(ps[m]), 1e-30)))
    return out


def _analytic_fd(segs, frame_dt, tau):
    """FrameData whose harmonics carry a known port->mic delay phase."""
    sched = sweep.make_schedule(segs, frame_dt)
    t = sched["t"]
    rpm = sched["rpm"].astype(float)
    fcyc = np.maximum(rpm, 100.0) / 120.0
    nmax = int(F_MAX / fcyc.min()) + 1
    n = np.arange(nmax + 1)
    scale = 0.6 + 0.4 * rpm / 8000.0
    amp = scale[:, None] / np.maximum(n, 1)[None, :] ** 1.1
    amp[:, 0] = 0.0
    A = amp * np.exp(-1j * 2.0 * np.pi * fcyc[:, None] * n[None, :] * tau)
    return sweep.FrameData(
        t=t, rpm=rpm, load=sched["load"], gear=sched["gear"], A=A,
        n_orders=n, f_cycle=fcyc, mdot_bank=np.ones(len(t)),
        T_port=np.full(len(t), 1000.0), flow_pulse=np.zeros((1, 4)),
        flow_reps=1.0, tau_delay=float(tau))


RAMPS = {
    "ramp": [{"dur": 1.0, "rpm": (1500.0, 2800.0), "load": 1.0}],
    "shift": [{"dur": 0.3, "rpm": (8000.0, 5300.0), "load": 1.0}],
}


# ---------------------------------------------------------------------------
# Finding B: schedule endpoints and frame-step invariance
# ---------------------------------------------------------------------------
def test_make_schedule_reaches_target_and_is_frame_step_invariant():
    seg = [{"dur": 1.0, "rpm": (1500.0, 2800.0), "load": 1.0}]
    curves = {}
    for dt in (0.05, 0.02, 0.002):
        s = sweep.make_schedule(seg, dt)
        n = int(round(1.0 / dt))
        assert len(s["t"]) == n + 1              # unchanged frame count
        assert s["t"][-1] == pytest.approx(1.0)
        assert s["rpm"][0] == pytest.approx(1500.0)
        assert s["rpm"][-1] == pytest.approx(2800.0)   # reaches the target
        # interior sample k sits at t0 + k*dur/n; closing sample at t0+dur
        np.testing.assert_allclose(s["t"][:-1], np.arange(n) / n, atol=1e-12)
        np.testing.assert_allclose(s["rpm"], 1500.0 + 1300.0 * s["t"],
                                   rtol=0, atol=1e-8)
        curves[dt] = s
    g = np.linspace(0.0, 1.0, 101)
    ref = np.interp(g, curves[0.002]["t"], curves[0.002]["rpm"])
    for dt in (0.05, 0.02):
        got = np.interp(g, curves[dt]["t"], curves[dt]["rpm"])
        np.testing.assert_allclose(got, ref, rtol=0, atol=1e-8)


def test_make_schedule_guard_refines_fast_decel_only():
    # fast shift is subdivided to <= 40 rpm/frame, total duration preserved
    s = sweep.make_schedule(RAMPS["shift"], 0.02)
    assert len(s["t"]) >= 68
    assert s["t"][-1] == pytest.approx(0.3)
    assert s["rpm"][-1] == pytest.approx(5300.0)
    assert np.max(np.abs(np.diff(s["rpm"]))) <= sweep.RAMP_DRPM_MAX + 1e-9
    # the stock renders / normal ramps keep their legacy frame counts
    assert len(sweep.make_schedule(RAMPS["ramp"], 0.02)["t"]) == 51
    assert len(sweep.make_schedule(sweep.sched_pull_shift(), 0.02)["t"]) == 379
    assert len(sweep.make_schedule(sweep.sched_dyno(dur=8.0), 0.02)["t"]) == 401


# ---------------------------------------------------------------------------
# Finding B: JS makeSchedule parity
# ---------------------------------------------------------------------------
def _js_schedule(segs, dt):
    html = (ROOT / "web" / "studio.html").read_text()
    core = html.split("/* CORE-START */")[1].split("/* CORE-END */")[0]
    script = core + f"""
const s = makeSchedule({json.dumps(segs)}, {dt});
console.log(JSON.stringify({{t:Array.from(s.t),rpm:Array.from(s.rpm),
  load:Array.from(s.load),gear:Array.from(s.gear)}}));
"""
    p = subprocess.run(["node", "-e", script], capture_output=True, text=True)
    if p.returncode != 0:
        print(p.stderr[-3000:])
        pytest.fail("node failed running makeSchedule parity")
    return json.loads(p.stdout.strip().splitlines()[-1])


def test_js_make_schedule_parity():
    for segs, dt in ((RAMPS["ramp"], 0.05), (RAMPS["ramp"], 0.02),
                     (RAMPS["shift"], 0.02),
                     ([{"dur": 0.5, "rpm": (1000.0, 4000.0), "load": (0.2, 1.0),
                        "shape": "exp"}], 0.02)):
        py = sweep.make_schedule(segs, dt)
        js = _js_schedule(segs, dt)
        assert len(js["t"]) == len(py["t"])
        for k in ("t", "rpm", "load", "gear"):
            np.testing.assert_allclose(np.asarray(js[k], float),
                                       np.asarray(py[k], float),
                                       rtol=0, atol=1e-9, err_msg=k)


# ---------------------------------------------------------------------------
# Finding A: delay-factored interpolation and guard error on the review ramps
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("name", ["ramp", "shift"])
def test_interpolation_error_below_minus25db(name):
    segs = RAMPS[name]
    dur = sum(s["dur"] for s in segs)
    ref_fd = _analytic_fd(segs, 0.001, TAU)
    ref = sweep.synthesize(ref_fd, fs=FS, f_max=F_MAX, verbose=False)
    assert len(ref) == int(round(dur * FS)) + 1

    fd = _analytic_fd(segs, 0.02, TAU)
    new = sweep.synthesize(fd, fs=FS, f_max=F_MAX, verbose=False)
    new_err = _band_error_db(new, ref)
    assert max(new_err) < -25.0, f"{name} after: {new_err}"

    # without delay factoring the same frames fail the target (finding A)
    old_fd = _analytic_fd(segs, 0.02, TAU)
    old_fd.tau_delay = 0.0
    old = sweep.synthesize(old_fd, fs=FS, f_max=F_MAX, verbose=False)
    old_err = _band_error_db(old, ref)
    assert max(old_err) > -25.0, f"{name} before: {old_err}"


def test_synthesize_steady_state_bit_identical():
    seg = [{"dur": 0.2, "rpm": 3000.0, "load": 1.0}]
    fd1 = _analytic_fd(seg, 0.02, TAU)
    fd0 = _analytic_fd(seg, 0.02, TAU)
    fd0.tau_delay = 0.0
    a = sweep.synthesize(fd1, fs=FS, f_max=F_MAX, verbose=False)
    b = sweep.synthesize(fd0, fs=FS, f_max=F_MAX, verbose=False)
    assert np.array_equal(a, b)

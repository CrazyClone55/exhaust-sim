#!/usr/bin/env python3
"""Parity test: batched (vectorised, backend-agnostic) path vs the scalar
reference loop.

Branch 1 acceptance: every SPL/dBA at the tests/test_js_parity.py reference
points agrees with the CPU scalar baseline within < 0.01 dB.  This file also
pins the batched source against ``source.bank_source``, checks that the
dispersion power-averaging in ``sweep._render_batched`` reproduces
``sweep.render(batch=False)``, and exercises the torch backend path when torch
is importable (numerically identical to the numpy path on CPU; on a CUDA box
the same code runs on the device).

Run:  python3 tests/test_batch_parity.py      (also collected by pytest)
"""
import copy
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from exhaustsim import audio, backend as bk, batched as bt, sweep  # noqa: E402
from exhaustsim.source import bank_source, bank_source_batch  # noqa: E402

P_REF = 2e-5
TOL_DB = 0.01          # roadmap acceptance: < 0.01 dB vs the CPU scalar baseline


def _levels(A, fc, nmax):
    """Tonal SPL and dBA exactly as tests/test_js_parity.py::py_ref computes them."""
    pw = pwa = 0.0
    for n in range(1, nmax + 1):
        a2 = abs(A[n]) ** 2 / 2.0
        pw += a2
        pwa += a2 * 10 ** (audio.a_weight(n * fc) / 10.0)
    return 10 * np.log10(pw / P_REF ** 2), 10 * np.log10(pwa / P_REF ** 2)


def _params():
    return json.loads((ROOT / "data" / "e46m3_stock.json").read_text())


# ---------------------------------------------------------------------------
def test_source_batch_matches_scalar():
    """bank_source_batch reproduces bank_source at every operating point."""
    params = _params()
    eng = sweep.engine_from_dict(params["engine"])
    pts = [(850.0, 0.0), (1500.0, 0.0), (3000.0, 0.5), (6000.0, 1.0), (8000.0, 1.0)]
    rpms = np.array([p[0] for p in pts])
    loads = np.array([p[1] for p in pts])
    src = bank_source_batch(eng, rpms, loads)
    assert src["U"].shape[0] == len(pts)
    worst = {"u": 0.0, "mdot": 0.0, "T": 0.0}
    for i, (r, l) in enumerate(pts):
        s = bank_source(eng, r, l)
        ref_U = np.asarray(s["U_single"])
        n = min(len(ref_U), src["U"].shape[1])
        u = np.max(np.abs(src["U"][i, :n] - ref_U[:n])) / max(np.max(np.abs(ref_U[:n])), 1e-30)
        worst["u"] = max(worst["u"], float(u))
        worst["mdot"] = max(worst["mdot"], abs(src["mdot_bank"][i] - s["mdot_bank"])
                          / max(abs(s["mdot_bank"]), 1e-30))
        worst["T"] = max(worst["T"], abs(src["T_port"][i] - s["T_port"]))
    print(f"  source: rel U {worst['u']:.2e} | rel mdot {worst['mdot']:.2e} | "
          f"T_port {worst['T']:.2e} K")
    # Worst case is the closed-throttle 1500 rpm point: the RK2 pulse ODE
    # amplifies float roundoff there (2.4e-4 of the peak coefficient, at
    # n~1440 where |U| is ~-40 dB down); SPL impact is < 1e-4 dB (see below).
    assert worst["u"] < 5e-4, worst
    assert worst["mdot"] < 1e-4, worst
    assert worst["T"] < 1e-6, worst


# ---------------------------------------------------------------------------
def test_reference_points_within_tolerance():
    """Batched transfer vs scalar _frame_transfer at web/ref.json points."""
    params = _params()
    eng = sweep.engine_from_dict(params["engine"])
    ref = json.loads((ROOT / "web" / "ref.json").read_text())
    cache = {}
    worst = 0.0
    for r in ref:
        rpm, load, nmax = float(r["rpm"]), float(r["load"]), int(r["nmax"])
        fc = rpm / 120.0
        A_leg = sweep._frame_transfer(params, eng, rpm, load, nmax, cache)
        src = bank_source_batch(eng, [rpm], [load])
        A_bat = bt.transfer_batch(params, eng, np.array([rpm]), np.array([load]),
                                  np.array([nmax]), src)[0]
        spl_l, dba_l = _levels(A_leg, fc, nmax)
        spl_b, dba_b = _levels(A_bat, fc, nmax)
        d = max(abs(spl_l - spl_b), abs(dba_l - dba_b))
        worst = max(worst, d)
        print(f"  {rpm:5.0f} rpm load {load:.2f} nmax {nmax:4d}: "
              f"SPL {spl_l:6.2f}/{spl_b:6.2f} dBA {dba_l:6.2f}/{dba_b:6.2f} (d={d:.2e} dB)")
        assert d < TOL_DB, f"{rpm} rpm load {load}: {d:.4f} dB"
    print(f"  max delta {worst:.2e} dB (tolerance {TOL_DB} dB)")


# ---------------------------------------------------------------------------
def test_render_schedule_matches_legacy():
    """Full render path incl. dispersion power-averaging equals the legacy loop."""
    params = _params()
    params = copy.deepcopy(params)
    params["sim"]["dispersion"] = 0.03        # exercises the ±dispersion averaging
    sched = sweep.sched_dyno(rpm0=1500, rpm1=6000, dur=0.2, load=1.0, gear=3)
    fd_leg = sweep.render(params, sched, frame_dt=0.02, f_max=4000.0, verbose=False, batch=False)
    fd_bat = sweep.render(params, sched, frame_dt=0.02, f_max=4000.0, verbose=False, batch=True)
    assert fd_leg.A.shape == fd_bat.A.shape
    worst = 0.0
    for i in range(len(fd_leg.t)):
        nm = int(np.floor(4000.0 / fd_leg.f_cycle[i]))
        s_l, a_l = _levels(fd_leg.A[i], fd_leg.f_cycle[i], nm)
        s_b, a_b = _levels(fd_bat.A[i], fd_bat.f_cycle[i], nm)
        worst = max(worst, abs(s_l - s_b), abs(a_l - a_b))
    rel_mdot = np.max(np.abs(fd_leg.mdot_bank - fd_bat.mdot_bank)
                      / np.maximum(np.abs(fd_leg.mdot_bank), 1e-30))
    dT = np.max(np.abs(fd_leg.T_port - fd_bat.T_port))
    print(f"  schedule: {len(fd_leg.t)} frames, max SPL delta {worst:.2e} dB, "
          f"rel mdot {rel_mdot:.2e}, T_port {dT:.2e} K")
    assert worst < TOL_DB, worst
    assert rel_mdot < 1e-5
    assert dT < 1e-6


# ---------------------------------------------------------------------------
def test_batch_flag_env_switch():
    """render(batch=False) and EXHAUSTSIM_BATCH=0 select the legacy loop."""
    params = _params()
    sched = sweep.sched_dyno(rpm0=1500, rpm1=3000, dur=0.04, load=1.0, gear=3)
    fd0 = sweep.render(params, sched, frame_dt=0.02, f_max=3000.0, verbose=False, batch=False)
    import os
    old = os.environ.get("EXHAUSTSIM_BATCH")
    os.environ["EXHAUSTSIM_BATCH"] = "0"
    try:
        fd1 = sweep.render(params, sched, frame_dt=0.02, f_max=3000.0, verbose=False)
    finally:
        if old is None:
            os.environ.pop("EXHAUSTSIM_BATCH", None)
        else:
            os.environ["EXHAUSTSIM_BATCH"] = old
    assert np.array_equal(fd0.A, fd1.A)
    print("  EXHAUSTSIM_BATCH=0 selects the legacy loop (bit-identical)")


# ---------------------------------------------------------------------------
def test_torch_backend_matches_numpy():
    """The torch ops path is numerically identical to the numpy path."""
    try:
        bk.detect_backend("torch")
    except Exception as exc:                       # torch not installed
        print(f"  torch backend not available ({exc}) -- skipped")
        return
    params = _params()
    eng = sweep.engine_from_dict(params["engine"])
    pts = [(1500.0, 0.0, 60), (3000.0, 0.5, 90), (6000.0, 1.0, 120)]
    rpms = np.array([p[0] for p in pts])
    loads = np.array([p[1] for p in pts])
    nmaxs = np.array([p[2] for p in pts], int)
    src = bank_source_batch(eng, rpms, loads)
    A_np = bt.transfer_batch(params, eng, rpms, loads, nmaxs, src,
                             backend=("numpy", "cpu"))
    A_th = bt.transfer_batch(params, eng, rpms, loads, nmaxs, src,
                             backend=("torch", "cpu"))
    worst = 0.0
    for i in range(len(pts)):
        fc = rpms[i] / 120.0
        s_n, a_n = _levels(A_np[i], fc, int(nmaxs[i]))
        s_t, a_t = _levels(A_th[i], fc, int(nmaxs[i]))
        worst = max(worst, abs(s_n - s_t), abs(a_n - a_t))
    print(f"  torch-cpu vs numpy-cpu: max delta {worst:.2e} dB")
    assert worst < TOL_DB, worst


def main():
    test_source_batch_matches_scalar()
    test_reference_points_within_tolerance()
    test_render_schedule_matches_legacy()
    test_batch_flag_env_switch()
    test_torch_backend_matches_numpy()
    print("BATCH PARITY OK")


if __name__ == "__main__":
    main()

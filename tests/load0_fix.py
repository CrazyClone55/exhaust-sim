#!/usr/bin/env python3
"""Evidence table for the 'load-0 is louder than WOT' defect (E46 M3 preset).

Run:  python3 tests/load0_fix.py            (about 2 minutes)

Prints
  1. the 7 reference operating points before/after (T_wall_frac = 0 vs preset),
  2. the full load sweep 0.0 .. 1.0 (step 0.1) at 3000 / 6000 / 8000 rpm,
  3. the decisive T x mdot diagnostic: 1-D transfer gain at 200/400/600/800 Hz
     for the cold-low-flow (overrun) and hot-high-flow (WOT) states,
  4. the per-order level decomposition at 8000 rpm load 0 vs load 1, which shows
     the harmonic energy swap (n=9 @ 600 Hz vs n=3 @ 200 Hz) that inverts the
     loudness ranking,
  5. the levers that were tried and rejected (all on the 7 points only).
"""
import copy
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from exhaustsim import audio, geometry, sweep                      # noqa: E402
from exhaustsim.geometry import OpPoint, build_network, cooling_length   # noqa: E402
from exhaustsim.network import compute_response                    # noqa: E402

P_REF = 2e-5
FMAX = 2500.0
BASE = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
ENG = sweep.engine_from_dict(BASE["engine"])
PTS = [(870, 0.0), (3000, 1.0), (6000, 1.0), (8000, 0.0), (8000, 0.25), (8000, 0.5), (8000, 1.0)]
SWEEP_RPM = (3000.0, 6000.0, 8000.0)


def levels(params, rpm, load):
    """(dB SPL, dBA) of the tonal (harmonic) response, orders up to FMAX."""
    n_max = max(int(FMAX / max(rpm / 120.0, 1.0)), 1)
    eng = sweep.engine_from_dict(params["engine"])
    g = sweep._frame_transfer_single(params, eng, rpm, load, n_max)
    f = np.arange(1, len(g)) * (rpm / 120.0)
    p2 = np.abs(g[1:]) ** 2 / 2.0
    lspl = 20 * np.log10(np.sqrt(p2.sum()) / P_REF)
    lwa = 10 * np.log10((p2 * 10 ** (audio.a_weight(f) / 10)).sum() / P_REF ** 2)
    return lspl, lwa


def table(params, tag, do_sweep=True):
    print(f"\n== {tag}")
    pts = [levels(params, *pt) for pt in PTS]
    print("  7pt  SPL : " + "  ".join("%.1f" % s for s, _ in pts))
    print("  7pt  dBA : " + "  ".join("%.1f" % a for _, a in pts))
    print("  points   : " + "  ".join("%d/%.2f" % pt for pt in PTS))
    if do_sweep:
        for rpm in SWEEP_RPM:
            v = [levels(params, rpm, ld / 10.0)[0] for ld in range(11)]
            print(f"  sweep {rpm:.0f}: " + " ".join("%.1f" % x for x in v))


def diag_grid():
    """1-D transfer gain (sym mode) at 200/400/600/800 Hz vs (T_port, mdot)."""
    print("\n== T x mdot diagnostic, 8000 rpm, sym mode, |p/U_src| per primary (dB re 1 Pa/(m^3/s))")
    print("   T_port  mdot_bank |   200 Hz   400 Hz   600 Hz   800 Hz")
    sim = BASE["sim"]
    fr = np.array([200.0, 400.0, 600.0, 800.0])
    for Tp, md in ((1105.0, 0.0445), (1105.0, 0.1310), (650.0, 0.0445), (650.0, 0.1310)):
        op = OpPoint(rpm=8000, load=0.0, mdot_bank=md, T_port=Tp,
                     T_amb=float(sim.get("T_amb_K", 293.15)),
                     L_cool=cooling_length(sim, md))
        net, src, tails, meta = build_network(BASE, op, mode="sym")
        H = compute_response(net, fr, src, tails, grounded=meta["grounded"])
        g = 20 * np.log10(np.abs(H[:, 0, 0]) + 1e-30)
        print("  %7.0f  %8.4f | " % (Tp, md) + "  ".join("%7.1f" % x for x in g))


def per_order(rpm=8000):
    """Per-order contributions: shows the 200 Hz / 600 Hz energy swap with load."""
    print(f"\n== per-order level decomposition, {rpm} rpm (dB SPL, orders 3..12)")
    print("   load   n=3(200Hz)  n=6(400Hz)  n=9(600Hz)  n=12(800Hz)   total")
    n_max = max(int(FMAX / (rpm / 120.0)), 1)
    for load in (0.0, 0.25, 0.5, 1.0):
        g = sweep._frame_transfer_single(BASE, ENG, rpm, load, n_max)
        col = []
        for n in (3, 6, 9, 12):
            col.append(20 * np.log10(max(abs(g[n]), 1e-12) / np.sqrt(2) / P_REF))
        tot = 20 * np.log10(np.sqrt((np.abs(g[1:]) ** 2 / 2).sum()) / P_REF)
        print("  %5.2f  " % load + "  ".join("%10.1f" % c for c in col) + "  %8.1f" % tot)


def levers():
    """Rejected levers: 7 points only."""
    print("\n== rejected levers (7 points, dB SPL)")
    print("  %-34s %s" % ("setting", "  870/0  3000/1  6000/1  8000/0  0.25   0.5    1.0"))
    cases = [("preset (T_wall_frac=0.85)", BASE)]
    p = copy.deepcopy(BASE); p["sim"]["T_wall_frac"] = 0.0
    cases.append(("legacy law T_wall_frac=0", p))
    p = copy.deepcopy(BASE); p["sim"]["T_wall_frac"] = 0.0; p["sim"]["loss_scale"] = 2.0
    cases.append(("loss_scale=2 (legacy)", p))
    p = copy.deepcopy(BASE); p["sim"]["T_wall_frac"] = 0.0; p["sim"]["junction_mdot_floor"] = 0.12
    cases.append(("junction_mdot_floor=0.12", p))
    p = copy.deepcopy(BASE); p["sim"]["T_wall_frac"] = 0.0; p["sim"]["L_cool_flow_gain"] = 0.0
    cases.append(("L_cool_flow_gain=0 (legacy)", p))
    p = copy.deepcopy(BASE); p["engine"]["source_flow"] = "net"
    cases.append(("source_flow='net'", p))
    for tag, par in cases:
        v = [levels(par, *pt)[0] for pt in PTS]
        print("  %-34s " % tag + " ".join("%6.1f" % x for x in v))


if __name__ == "__main__":
    table(BASE, "preset data/e46m3_stock.json (T_wall_frac=0.85)")
    leg = copy.deepcopy(BASE)
    leg["sim"]["T_wall_frac"] = 0.0
    table(leg, "before: legacy temperature law (T_wall_frac=0, gas relaxes to ambient)")
    diag_grid()
    per_order()
    levers()

#!/usr/bin/env python3
"""Scratch: fine frequency sweep of the linear network gain to locate the ~100 Hz resonance."""
import json
import sys
import numpy as np

sys.path.insert(0, "/root/projects/exhaust-sim")
from exhaustsim import sweep  # noqa: E402
from exhaustsim.sweep import engine_from_dict  # noqa: E402
from exhaustsim.source import bank_source  # noqa: E402

base = json.load(open("/root/projects/exhaust-sim/data/e46m3_stock.json"))
eng = engine_from_dict(base["engine"])
rpm = 4000.0
src = bank_source(eng, rpm, 1.0)
sim = base.get("sim", {})
op = sweep.OpPoint(rpm=rpm, load=1.0, mdot_bank=src["mdot_bank"], T_port=src["T_port"],
                   T_amb=sim.get("T_amb_K", 293.15),
                   L_cool=sweep.cooling_length(sim, src["mdot_bank"]),
                   wall_frac=float(sim.get("T_wall_frac", 0.0)))
freqs = np.arange(40.0, 260.0, 1.0)
for mode in ("sym", "anti"):
    net, sn, tails, meta = sweep.build_network(base, op, mode=mode)
    H = sweep.compute_response(net, freqs, sn, tails, grounded=meta["grounded"])
    Ht = H.sum(axis=0)                    # all tails, incoherent in phase at the array centre
    mag = np.abs(Ht[:, 0])
    k = np.argsort(-mag)[:6]
    print(f"mode {mode}: network nodes={len(net.segments)}  peak f:",
          sorted([(round(float(freqs[j]), 1), round(float(mag[j]), 1)) for j in k]))
    for f0 in (100.0,):
        j = int(np.argmin(abs(freqs - f0)))
        print(f"   |H_sum| at {freqs[j]:.1f} Hz = {mag[j]:.2f}")

#!/usr/bin/env python3
"""Scratch: |H| profile of the 4000 rpm network, 60..700 Hz (no phasor sum)."""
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
freqs = np.arange(60.0, 720.0, 2.0)
out = {}
for mode in ("sym", "anti"):
    net, sn, tails, meta = sweep.build_network(base, op, mode=mode)
    H = sweep.compute_response(net, freqs, sn, tails, grounded=meta["grounded"])
    mag = np.abs(H.sum(axis=(1, 2)))          # |sum over sources and tails|
    out[mode] = mag
    # local maxima / minima
    print(f"--- {mode}: H.shape={H.shape}")
    for i in range(1, len(mag) - 1):
        if mag[i] > mag[i - 1] and mag[i] > mag[i + 1] and mag[i] > 0.3 * mag.max():
            print(f"    max {freqs[i]:6.1f} Hz  {mag[i]:8.1f}")
        if mag[i] < mag[i - 1] and mag[i] < mag[i + 1] and mag[i] < 0.6 * mag[i - 1]:
            print(f"    min {freqs[i]:6.1f} Hz  {mag[i]:8.1f}")
print("\n f     |H|sym   |H|anti")
for f in (66, 100, 130, 150, 180, 200, 220, 300, 400, 500, 600):
    j = int(np.argmin(abs(freqs - f)))
    print(f"{freqs[j]:6.1f} {out['sym'][j]:9.1f} {out['anti'][j]:9.1f}")

#!/usr/bin/env python3
"""Scratch: sensitivity of the n3 half-order at 4000 rpm to source_flow / H-pipe."""
import copy
import json
import sys
import numpy as np

sys.path.insert(0, "/root/projects/exhaust-sim")
from exhaustsim import report  # noqa: E402
from exhaustsim.sweep import engine_from_dict  # noqa: E402
base = json.load(open("/root/projects/exhaust-sim/data/e46m3_stock.json"))


def run(preset, rpm=4000.0, label=""):
    eng = engine_from_dict(preset["engine"])
    fc, nmax, g = report.harmonics(preset, eng, rpm, 1.0, fmax=1000.0)
    p = np.abs(g[1:]) / np.sqrt(2)
    db = 20 * np.log10(np.maximum(p, 1e-12) / 2e-5)
    n3, n6, n9, n12 = db[2], db[5], db[8], db[11]
    tot = 10 * np.log10(np.sum(p ** 2) / (2e-5) ** 2)
    print(f"{label:34s} n3={n3:7.2f} n6={n6:7.2f} n9={n9:7.2f} n12={n12:7.2f} "
          f"n3-n6={n3-n6:+6.2f}  spl={tot:7.2f}")
    return n3 - n6


run(base, label="stock (clip, flow_frac 0.0)")
for mode in ("out", "net"):
    p = copy.deepcopy(base)
    p["engine"]["source_flow"] = mode
    run(p, label=f"source_flow={mode}")

for ff in (0.0, 0.2, 0.5, 1.0):
    p = copy.deepcopy(base)
    p["exhaust"]["hpipe"]["flow_frac"] = ff
    run(p, label=f"hpipe.flow_frac={ff}")

p = copy.deepcopy(base)
p["exhaust"]["hpipe"]["enabled"] = False
run(p, label="hpipe.enabled=False")

for L in (100.0, 250.0, 500.0):
    p = copy.deepcopy(base)
    p["exhaust"]["hpipe"]["L"] = L
    run(p, label=f"hpipe.L={L:.0f} mm")

p = copy.deepcopy(base)
p["sim"]["dispersion"] = 0.0
run(p, label="sim.dispersion=0")
p = copy.deepcopy(base)
p["sim"]["dispersion"] = 0.05
run(p, label="sim.dispersion=0.05")

# where is the low-frequency network gain peak (fine frequency grid)?
from exhaustsim import sweep
from exhaustsim.source import bank_source
eng = engine_from_dict(base["engine"])
rpm0 = 4000.0
fc = rpm0 / 120.0
ns = np.arange(1, int(1200 / fc) + 1)
freqs = ns * fc
src = bank_source(eng, rpm0, 1.0)
sim = base.get("sim", {})
op = sweep.OpPoint(rpm=rpm0, load=1.0, mdot_bank=src["mdot_bank"], T_port=src["T_port"],
                   T_amb=sim.get("T_amb_K", 293.15),
                   L_cool=sweep.cooling_length(sim, src["mdot_bank"]),
                   wall_frac=float(sim.get("T_wall_frac", 0.0)))
phasor = np.exp(-1j * 2 * np.pi * np.outer(ns, src["tdc_deg"]) / 720.0)
for mode in ("sym", "anti"):
    net, sn, tails, meta = sweep.build_network(base, op, mode=mode)
    H = sweep.compute_response(net, freqs, sn, tails, grounded=meta["grounded"])
    Ht = np.einsum("fit,fi->ft", H, phasor)
    signs = np.ones(len(tails)) if mode == "sym" else np.array([t["side"] for t in tails], float)
    G = np.abs((Ht * signs).sum(axis=1))
    print(f"|G_{mode}| at r=1 m, rpm 4000 grid:")
    for j in range(0, len(freqs), 1):
        if freqs[j] <= 780:
            print(f"    {freqs[j]:7.1f} Hz  {G[j]:9.1f}")

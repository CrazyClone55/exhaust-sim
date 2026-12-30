#!/usr/bin/env python3
"""Locate remaining high-Q modes of the current preset at 8000 rpm, load 0 and 1."""
import json, sys, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from exhaustsim import sweep, geometry, network

ROOT = pathlib.Path(__file__).resolve().parents[1]
params = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
eng = sweep.engine_from_dict(params["engine"])
freqs = np.arange(100.0, 1500.0, 0.5)

for load in (0.0, 1.0):
    src = sweep.bank_source(eng, 8000.0, load)
    L = geometry.cooling_length(params.get("sim", {}), src["mdot_bank"])
    op = geometry.OpPoint(rpm=8000.0, load=load, mdot_bank=src["mdot_bank"], T_port=src["T_port"], L_cool=L)
    for mode in ("sym", "anti"):
        net, sn, tails, meta = geometry.build_network(params, op, mode)
        H = np.asarray(network.compute_response(net, freqs, sn, tails, meta.get("grounded") or None))
        H = H.reshape(len(freqs), -1)[:, 0] if H.ndim > 1 else H
        mag = 20 * np.log10(np.abs(H) + 1e-30)
        rel = mag - np.median(mag)
        pk = [i for i in range(2, len(mag) - 2) if mag[i] > mag[i-1] and mag[i] >= mag[i+1] and rel[i] > 8]
        groups = []
        for i in pk:
            if groups and freqs[i] - freqs[groups[-1][-1]] < 4.0: groups[-1].append(i)
            else: groups.append([i])
        rows = []
        for g in groups:
            i = max(g, key=lambda k: mag[k]); half = mag[i] - 3
            lo = i
            while lo > 0 and mag[lo] > half: lo -= 1
            hi = i
            while hi < len(mag) - 1 and mag[hi] > half: hi += 1
            bw = max(freqs[hi] - freqs[lo], 0.5)
            rows.append((rel[i], freqs[i], freqs[i] / bw))
        rows.sort(reverse=True)
        print(f"load {load} {mode}: " + ", ".join(f"{f:.0f}Hz +{r:.0f}dB Q={q:.0f}" for r, f, q in rows[:6]), flush=True)

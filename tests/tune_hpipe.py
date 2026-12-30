#!/usr/bin/env python3
"""Tune H-pipe damping: per-rpm level vs adjacent-frame jump for several loss_a."""
import json, sys, pathlib, copy
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from exhaustsim import sweep, audio

ROOT = pathlib.Path(__file__).resolve().parents[1]
base = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
P_REF = 2e-5
rpms = list(range(4500, 8001, 125))

def levels(params):
    eng = sweep.engine_from_dict(params["engine"])
    cache = {}
    out = []
    for rpm in rpms:
        fc = rpm / 120.0
        nmax = int(5000.0 / fc)
        A = sweep._frame_transfer(params, eng, rpm, 1.0, nmax, cache)
        pw = np.sum(np.abs(A[1:]) ** 2) / 2
        pwa = sum(abs(A[n]) ** 2 / 2 * 10 ** (audio.a_weight(n * fc) / 10) for n in range(1, nmax + 1))
        out.append((10 * np.log10(pw / P_REF ** 2), 10 * np.log10(pwa / P_REF ** 2)))
    return np.array(out)

for la, ff in [(0.0, 0.0), (0.8, 0.0), (1.5, 0.0), (3.0, 0.0), (1.5, 0.05), (3.0, 0.05)]:
    p = copy.deepcopy(base)
    p["exhaust"]["hpipe"]["loss_a"] = la
    p["exhaust"]["hpipe"]["flow_frac"] = ff
    L = levels(p)
    d = np.abs(np.diff(L[:, 1]))
    i = int(np.argmax(L[:, 1]))
    print(f"loss_a={la:4.2f} flow={ff:4.2f}  dBA min {L[:,1].min():5.1f} med {np.median(L[:,1]):5.1f} "
          f"max {L[:,1].max():5.1f} @ {rpms[i]} rpm | max jump {d.max():4.1f} dB | SPL max {L[:,0].max():5.1f}")

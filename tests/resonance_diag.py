#!/usr/bin/env python3
"""Find narrow resonances of the network and report their Q vs H-pipe loss_a."""
import json, sys, pathlib, copy
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from exhaustsim import sweep, geometry, network

ROOT = pathlib.Path(__file__).resolve().parents[1]
base = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())

def resp(params, mode, freqs, rpm=7125.0):
    eng = sweep.engine_from_dict(params["engine"])
    src = sweep.bank_source(eng, rpm, 1.0)
    L = geometry.cooling_length(params.get("sim", {}), src["mdot_bank"])
    op = geometry.OpPoint(rpm=rpm, load=1.0, mdot_bank=src["mdot_bank"], T_port=src["T_port"], L_cool=L)
    net, sn, tails, meta = geometry.build_network(params, op, mode)
    H = network.compute_response(net, freqs, sn, tails, meta.get("grounded") or None)
    H = np.asarray(H)
    return H.reshape(len(freqs), -1)[:, 0] if H.ndim > 1 else H

freqs = np.arange(40.0, 1400.0, 0.5)
for la in (0.0, 0.5, 1.0, 1.5):
    p = copy.deepcopy(base)
    p["exhaust"]["hpipe"]["loss_a"] = la
    line = []
    for mode in ("sym", "anti"):
        H = resp(p, mode, freqs)
        mag = 20 * np.log10(np.abs(H) + 1e-30)
        rel = mag - np.median(mag)
        pk = [i for i in range(2, len(mag) - 2)
              if mag[i] > mag[i - 1] and mag[i] >= mag[i + 1] and rel[i] > 4.0]
        # merge neighbours, report top 4 by rel level
        groups = []
        for i in pk:
            if groups and freqs[i] - freqs[groups[-1][-1]] < 3.0:
                groups[-1].append(i)
            else:
                groups.append([i])
        peaks = []
        for g in groups:
            i = max(g, key=lambda k: mag[k])
            half = mag[i] - 3.0
            lo = i
            while lo > 0 and mag[lo] > half: lo -= 1
            hi = i
            while hi < len(mag) - 1 and mag[hi] > half: hi += 1
            bw = max(freqs[hi] - freqs[lo], 0.5)
            peaks.append((rel[i], freqs[i], freqs[i] / bw))
        peaks.sort(reverse=True)
        line.append(mode + ": " + ", ".join(f"{f:.0f}Hz +{r:.1f}dB Q={q:.0f}" for r, f, q in peaks[:4]))
    print(f"loss_a={la:4.1f}  " + " | ".join(line))

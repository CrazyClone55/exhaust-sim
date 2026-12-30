#!/usr/bin/env python3
"""What damps the load-0 low-temperature resonance near 554 Hz at 8000 rpm?"""
import json, sys, pathlib, copy
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from exhaustsim import sweep, geometry, network

ROOT = pathlib.Path(__file__).resolve().parents[1]
base = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
freqs = np.arange(200.0, 1200.0, 1.0)
eng = sweep.engine_from_dict(base["engine"])
src = sweep.bank_source(eng, 8000.0, 0.0)
L = geometry.cooling_length(base.get("sim", {}), src["mdot_bank"])
op = geometry.OpPoint(rpm=8000.0, load=0.0, mdot_bank=src["mdot_bank"], T_port=src["T_port"], L_cool=L)


def stats(p, mode="sym"):
    net, sn, tails, meta = geometry.build_network(p, op, mode)
    H = np.asarray(network.compute_response(net, freqs, sn, tails, meta.get("grounded") or None))
    H = H.reshape(len(freqs), -1)[:, 0] if H.ndim > 1 else H
    mag = 20 * np.log10(np.abs(H) + 1e-30)
    i = int(np.argmax(mag))
    half = mag[i] - 3
    lo = i
    while lo > 0 and mag[lo] > half: lo -= 1
    hi = i
    while hi < len(mag) - 1 and mag[hi] > half: hi += 1
    bw = max(freqs[hi] - freqs[lo], 0.5)
    return freqs[i], mag[i] - np.median(mag), freqs[i] / bw


def variant(**kw):
    p = copy.deepcopy(base)
    ex = p["exhaust"]
    if "cat" in kw: ex["cat"]["loss_a"] = kw["cat"]
    if "res" in kw: ex["resonator"]["loss_a"] = kw["res"]
    if "hpipe" in kw: ex["hpipe"]["loss_a"] = kw["hpipe"]
    if "chamber" in kw:
        for s in ex["muffler"]["stages"]:
            if s["type"] == "chamber": s["loss_a"] = kw["chamber"]
    if "absorber" in kw:
        for s in ex["muffler"]["stages"]:
            if s["type"] == "absorber": s["loss_a"] = kw["absorber"]
    return p


cases = [("baseline", {}), ("cat 6", dict(cat=6.0)), ("res 10", dict(res=10.0)),
         ("hpipe 6", dict(hpipe=6.0)), ("chamber 6", dict(chamber=6.0)),
         ("absorber 8", dict(absorber=8.0)), ("res10+ch4", dict(res=10.0, chamber=4.0)),
         ("all high", dict(cat=4.0, res=10.0, hpipe=4.0, chamber=4.0, absorber=6.0))]
for name, kw in cases:
    p = variant(**kw)
    out = []
    for mode in ("sym", "anti"):
        f, r, q = stats(p, mode)
        out.append(f"{mode} {f:5.0f}Hz +{r:5.1f}dB Q={q:5.0f}")
    print(f"{name:12s} " + " | ".join(out), flush=True)

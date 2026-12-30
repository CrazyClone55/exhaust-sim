#!/usr/bin/env python3
"""Which element damps the narrow 718 Hz (anti) / 978 Hz (sym) modes?"""
import json, sys, pathlib, copy
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from exhaustsim import sweep, geometry, network

ROOT = pathlib.Path(__file__).resolve().parents[1]
base = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
freqs = np.arange(660.0, 1040.0, 0.5)


def peak_stats(params, mode):
    eng = sweep.engine_from_dict(params["engine"])
    src = sweep.bank_source(eng, 7125.0, 1.0)
    L = geometry.cooling_length(params.get("sim", {}), src["mdot_bank"])
    op = geometry.OpPoint(rpm=7125.0, load=1.0, mdot_bank=src["mdot_bank"], T_port=src["T_port"], L_cool=L)
    net, sn, tails, meta = geometry.build_network(params, op, mode)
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
    if "absorber" in kw:
        for s in ex["muffler"]["stages"]:
            if s["type"] == "absorber": s["loss_a"] = kw["absorber"]
    if "chamber" in kw:
        for s in ex["muffler"]["stages"]:
            if s["type"] == "chamber": s["loss_a"] = kw["chamber"]
    if "resonator" in kw: ex["resonator"]["loss_a"] = kw["resonator"]
    if "cat" in kw: ex["cat"]["loss_a"] = kw["cat"]
    return p


cases = [("baseline", {}), ("absorber 8", dict(absorber=8.0)), ("absorber 15", dict(absorber=15.0)),
         ("chamber 2.0", dict(chamber=2.0)), ("chamber 5.0", dict(chamber=5.0)),
         ("resonator 4", dict(resonator=4.0)), ("resonator 8", dict(resonator=8.0)),
         ("abs8+ch2", dict(absorber=8.0, chamber=2.0)),
         ("abs8+ch2+res4", dict(absorber=8.0, chamber=2.0, resonator=4.0))]
for name, kw in cases:
    p = variant(**kw)
    out = []
    for mode in ("sym", "anti"):
        f, r, q = peak_stats(p, mode)
        out.append(f"{mode} {f:5.0f}Hz +{r:5.1f}dB Q={q:5.0f}")
    print(f"{name:16s} " + " | ".join(out), flush=True)

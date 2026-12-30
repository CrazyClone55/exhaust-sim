#!/usr/bin/env python3
"""Scan loss_scale / junction_mdot_floor: level spread across load, spectrum contrast."""
import json, sys, pathlib, copy
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from exhaustsim import sweep, geometry, network, audio

ROOT = pathlib.Path(__file__).resolve().parents[1]
base = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
PREF = 2e-5
freqs = np.arange(100.0, 1200.0, 2.0)
pts = [(870, 0.0), (3000, 0.5), (6000, 1.0), (7900, 1.0), (8000, 0.0), (8000, 0.25), (8000, 1.0)]


def evaluate(ls, floor):
    p = copy.deepcopy(base)
    p["sim"]["loss_scale"] = ls
    p["sim"]["junction_mdot_floor"] = floor
    eng = sweep.engine_from_dict(p["engine"])
    rows = []
    for rpm, load in pts:
        fc = rpm / 120.0
        nmax = int(4000.0 / fc)
        A = sweep._frame_transfer(p, eng, rpm, load, nmax, {})
        pw = np.sum(np.abs(A[1:]) ** 2) / 2
        pwa = sum(abs(A[n]) ** 2 / 2 * 10 ** (audio.a_weight(n * fc) / 10) for n in range(1, nmax + 1))
        rows.append((10 * np.log10(pw / PREF ** 2), 10 * np.log10(pwa / PREF ** 2)))
    # spectrum contrast at 8000 rpm WOT
    src = sweep.bank_source(eng, 8000.0, 1.0)
    L = geometry.cooling_length(p.get("sim", {}), src["mdot_bank"])
    op = geometry.OpPoint(rpm=8000.0, load=1.0, mdot_bank=src["mdot_bank"], T_port=src["T_port"], L_cool=L)
    spans = []
    for mode in ("sym", "anti"):
        net, sn, tails, meta = geometry.build_network(p, op, mode)
        H = np.asarray(network.compute_response(net, freqs, sn, tails, meta.get("grounded") or None))
        H = H.reshape(len(freqs), -1)[:, 0] if H.ndim > 1 else H
        m = 20 * np.log10(np.abs(H) + 1e-30)
        spans.append(m.max() - m.min())
    return rows, spans


for ls, floor in [(1.0, 0.0), (1.0, 0.03), (2.0, 0.03), (3.0, 0.03), (4.0, 0.03)]:
    rows, spans = evaluate(ls, floor)
    sp = "  ".join(f"{rpm}/{l:.2f}:{spl:5.1f}/{dba:5.1f}" for (rpm, l), (spl, dba) in zip(pts, rows))
    print(f"ls={ls:3.1f} floor={floor:4.2f} span {spans[0]:4.0f}/{spans[1]:4.0f} dB | {sp}", flush=True)

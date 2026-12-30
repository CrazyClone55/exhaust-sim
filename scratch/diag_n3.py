#!/usr/bin/env python3
"""Scratch: decompose the n=3 half-order at 4000 rpm into source and network."""
import json
import sys
import numpy as np

sys.path.insert(0, "/root/projects/exhaust-sim")
from exhaustsim import report, sweep, source  # noqa: E402
from exhaustsim.sweep import engine_from_dict, _frame_transfer_single  # noqa: E402
from exhaustsim.source import bank_source  # noqa: E402

preset = json.load(open("/root/projects/exhaust-sim/data/e46m3_stock.json"))
eng = engine_from_dict(preset["engine"])

for rpm in (4000.0,):
    fc, nmax, g = report.harmonics(preset, eng, rpm, 1.0, fmax=4000.0)
    print("rpm", rpm, "f_cycle", fc, "nmax", nmax)
    for n in range(1, 25):
        p = abs(g[n]) / np.sqrt(2)
        print(f"  n={n:2d} f={n*fc:7.1f} Hz  p_rms={p:9.3f} Pa  {20*np.log10(max(p,1e-12)/2e-5):7.2f} dB")

    # modal split
    src = bank_source(eng, rpm, 1.0)
    U = src["U_single"]
    tdc = src["tdc_deg"]
    ns = np.arange(1, nmax + 1)
    freqs = ns * fc
    sim = preset.get("sim", {})
    op = sweep.OpPoint(rpm=rpm, load=1.0, mdot_bank=src["mdot_bank"], T_port=src["T_port"],
                       T_amb=sim.get("T_amb_K", 293.15),
                       L_cool=sweep.cooling_length(sim, src["mdot_bank"]),
                       wall_frac=float(sim.get("T_wall_frac", 0.0)))
    phasor = np.exp(-1j * 2 * np.pi * np.outer(ns, tdc) / 720.0)
    G = {}
    for mode in ("sym", "anti"):
        net, sn, tails, meta = sweep.build_network(preset, op, mode=mode)
        H = sweep.compute_response(net, freqs, sn, tails, grounded=meta["grounded"])
        Ht = np.einsum("fit,fi->ft", H, phasor)
        signs = np.ones(len(tails)) if mode == "sym" else np.array([t["side"] for t in tails], float)
        G[mode] = (Ht * signs).sum(axis=1)
    e = np.exp(-1j * ns * np.pi / 3.0)
    w_sym, w_anti = 0.5 * (1 + e), 0.5 * (1 - e)
    print("\n   n   f[Hz]    |U_n|   |G_sym|   |G_anti|   |w_s|   |w_a|   sym_pa   anti_pa   |tot|")
    for i in range(nmax):
        n = i + 1
        if n > 24:
            break
        ps = abs(U[n] * w_sym[i] * G["sym"][i])
        pa = abs(U[n] * w_anti[i] * G["anti"][i])
        print(f"  {n:2d} {freqs[i]:8.1f} {abs(U[n]):9.4f} {abs(G['sym'][i]):9.2f} {abs(G['anti'][i]):9.2f}"
              f"  {abs(w_sym[i]):5.2f}  {abs(w_anti[i]):5.2f}  {ps:8.3f} {pa:8.3f}  {abs(g[n]):8.3f}")
    # where is the anti-mode maximum in 20..600 Hz?
    ns2 = np.arange(1, int(600 / fc))
    f2 = ns2 * fc
    for mode in ("sym", "anti"):
        net, sn, tails, meta = sweep.build_network(preset, op, mode=mode)
        H = sweep.compute_response(net, f2, sn, tails, grounded=meta["grounded"])
        Ht = np.einsum("fit,fi->ft", H, phasor[:len(ns2)])
        signs = np.ones(len(tails)) if mode == "sym" else np.array([t["side"] for t in tails], float)
        Gm = (Ht * signs).sum(axis=1)
        k = np.argsort(-np.abs(Gm))[:5]
        print(f"  top |G_{mode}|:", [(round(float(f2[j]), 1), round(float(abs(Gm[j])), 1)) for j in k])

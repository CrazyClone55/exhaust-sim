#!/usr/bin/env python3
"""Reference harmonic amplitudes from the Python solver, for validating the JS port.

Points cover idle (bipolar source flow), a part-load sweep, the high-rpm
VANOS/overrun regime and the WOT pull.  tests/test_js_parity.py reads the
point list straight out of the generated web/ref.json.
"""
import json, sys, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from exhaustsim import sweep, audio

ROOT = pathlib.Path(__file__).resolve().parents[1]
params = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
eng = sweep.engine_from_dict(params["engine"])
cache = {}
P_REF = 2e-5
POINTS = [(870, 0.0),        # idle
          (3000, 0.0),       # overrun, mid rpm (VANOS rpm blend)
          (3000, 0.5),       # part load
          (4500, 0.15),      # light load, high rpm
          (6000, 1.0),       # WOT
          (7000, 0.0),       # high-rpm overrun
          (7900, 1.0)]       # peak power
out = []
for rpm, load in POINTS:
    fc = rpm / 120.0
    nmax = int(5000.0 / fc)
    A = sweep._frame_transfer(params, eng, rpm, load, nmax, cache)
    src = sweep.bank_source(eng, rpm, load)
    pw = 0.0
    pwa = 0.0
    orders = []
    for n in range(1, nmax + 1):
        a2 = abs(A[n]) ** 2 / 2.0
        pw += a2
        pwa += a2 * 10 ** (audio.a_weight(n * fc) / 10.0)
        if n <= 14 or abs(A[n]) > 0.5:
            orders.append([n, float(A[n].real), float(A[n].imag)])
    out.append({
        "rpm": rpm, "load": load, "nmax": nmax,
        "mdot_bank": float(src["mdot_bank"]), "T_port": float(src["T_port"]),
        "spl": 10 * np.log10(pw / P_REF ** 2), "dba": 10 * np.log10(pwa / P_REF ** 2),
        "orders": orders,
    })
(ROOT / "web" / "ref.json").write_text(json.dumps(out, indent=1))
for r in out:
    print(f"{r['rpm']:5.0f} rpm load {r['load']:.2f}: {r['spl']:6.2f} dB / {r['dba']:6.2f} dBA  mdot {r['mdot_bank']:.4f} T {r['T_port']:.0f} K")

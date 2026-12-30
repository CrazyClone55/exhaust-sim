#!/usr/bin/env python3
"""Scan firing_dispersion_deg with the corrected two-bank blend (sweep.py).

Reports, per d_deg and load:
  * half-order power fraction (same metric as tests/test_half_orders.py)
  * the 1.5x series k=3,9,15,21 rel. firing at the measured rpm/load
  * per-line rms vs the measured 1.5x series
Run: python3 scratch/diag_disp_scan.py
"""
import copy
import json
import sys

import numpy as np

ROOT = "/root/projects/exhaust-sim-shape"
sys.path.insert(0, ROOT)
from exhaustsim import report
from exhaustsim.sweep import engine_from_dict

STOCK = json.loads(open(ROOT + "/data/e46m3_stock.json").read())
MEAS = {1.0: {3: 87.58, 6: 109.91, 9: 89.97, 15: 91.57, 21: 94.63},
        0.75: {3: 88.23, 6: 98.03, 9: 84.86, 15: 88.87}}
dbs = lambda x: 20.0 * np.log10(np.maximum(np.abs(x), 1e-300))


def probe(d, rpm, load, kmax):
    p = copy.deepcopy(STOCK)
    p["engine"]["firing_dispersion_deg"] = float(d)
    eng = engine_from_dict(p["engine"])
    _fc, nmax, g = report.harmonics(p, eng, rpm, load, fmax=4000.0)
    a = np.abs(np.asarray(g)[1:nmax + 1]) / np.sqrt(2.0)
    power = a[:kmax] ** 2
    k = np.arange(1, kmax + 1)
    frac = float(power[(k % 3) != 0].sum() / power.sum())
    ser = [float(dbs(g[n]) - dbs(g[6])) for n in (3, 9, 15, 21)
           if n <= len(g) - 1 and n in MEAS[load]]
    return frac, ser


for load, rpm, kmax in ((1.0, 749.3, 24), (0.75, 683.7, 20)):
    ks = [k for k in MEAS[load] if k % 6 == 3]
    meas = np.array([MEAS[load][k] - MEAS[load][6] for k in ks])
    print("\nload %.0f %%  (%s rpm)  measured series %s  (frac %s)" % (
        100 * load, rpm, np.round(meas, 1),
        "0.273" if load == 1.0 else "0.542"))
    print("  d_deg  half-frac   series(k=3,9,15,21)        rms vs meas")
    for d in (0, 4, 6, 8, 9, 10, 11, 12, 14, 16, 20, 24):
        frac, ser = probe(d, rpm, load, kmax)
        ser = [v for v in ser if np.isfinite(v)]
        rms = float(np.sqrt(np.mean((np.array(ser[:len(meas)]) - meas) ** 2))) if ser else float("nan")
        print("  %5.1f   %.3f     %s   %5.1f" % (d, frac, " ".join("%+6.1f" % v for v in ser), rms))

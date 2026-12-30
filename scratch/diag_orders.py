#!/usr/bin/env python3
"""Scratch: model order levels at 750 rpm and 683 rpm for comparison with SwRI data."""
import json
import sys
import numpy as np

sys.path.insert(0, "/root/projects/exhaust-sim")
from exhaustsim import report  # noqa: E402
from exhaustsim.sweep import engine_from_dict  # noqa: E402

preset = json.load(open("/root/projects/exhaust-sim/data/e46m3_stock.json"))
eng = engine_from_dict(preset["engine"])
for rpm, load in ((750.0, 1.0), (683.0, 1.0), (683.0, 0.75), (6000.0, 1.0)):
    fc, nmax, g = report.harmonics(preset, eng, rpm, load, fmax=4000.0)
    p = np.abs(g[1:]) / np.sqrt(2)
    db = 20 * np.log10(np.maximum(p, 1e-12) / 2e-5)
    print(f"rpm {rpm} load {load} fc {fc:.3f} nmax {nmax} spl {report.levels_from_spectrum(g, fc)[0]:.2f}")
    print("   " + "  ".join(f"n{n}={db[n-1]:.1f}" for n in range(1, 25)))
    print("   " + "  ".join(f"o{n/2:.1f}={db[n-1]:.1f}" for n in range(3, 25, 3)))

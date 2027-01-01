"""Level probe: SPL / dBA (tonal, recalibrate convention) + 0-D state."""
import json
import sys
import time

import numpy as np

from exhaustsim import cylinder0d as c0, sweep
from tests.recalibrate import levels

PTS = [(870, 0), (3000, 0), (3000, 0.25), (3000, 1.0), (5925, 0),
       (6000, 0), (6000, 0.25), (6000, 1.0), (8000, 0), (8000, 0.25), (8000, 1.0)]
import os
if os.environ.get("TPM"):
    c0.T_PORT_MIN_K = float(os.environ["TPM"])
    print("T_PORT_MIN_K =", c0.T_PORT_MIN_K)
if len(sys.argv) > 1:
    PTS = [tuple(float(v) for v in a.split("/")) for a in sys.argv[1:]]
p = json.load(open("data/e46m3_stock.json"))
eng = sweep.engine_from_dict(p["engine"])
print(f"{'pt':>10} {'x_man':>6} {'x_res':>6} {'eta':>5} {'cut':>3} {'p_evo':>6} {'T_evo':>6} "
      f"{'T_port':>6} {'mdot_mx':>7} {'SPL':>6} {'dBA':>6} {'t':>5}")
for rpm, load in PTS:
    t0 = time.time()
    r = c0.cylinder_cycle(eng, rpm, load)
    spl, dba = levels(p, eng, rpm, load)
    print(f"{rpm:>7.0f}/{load:<3.2f} {r['x_man']:6.3f} {r['x_res']:6.3f} {r['eta']:5.3f} "
          f"{int(r['fuel_cut']):3d} {r['p_evo']/1e5:6.3f} {r['T_evo']:6.0f} {r['T_port']:6.0f} "
          f"{max(r['mdot_out']):7.4f} {spl:6.1f} {dba:6.1f} {time.time() - t0:5.1f}", flush=True)
    if os.environ.get("SCAN"):
        pass

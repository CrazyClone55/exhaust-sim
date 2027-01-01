import json, os, sys
sys.path.insert(0, "/root/projects/exhaust-sim-el1")
from exhaustsim import sweep
from tests import recalibrate as rc

p = json.load(open("/root/projects/exhaust-sim-el1/data/e46m3_stock.json"))
eng = sweep.engine_from_dict(p["engine"])
pts = [(870.0, 0.0), (749.3, 1.0), (683.7, 0.75), (3000.0, 1.0), (6000.0, 1.0),
       (5925.0, 0.0), (5925.0, 1.0), (8000.0, 0.0), (8000.0, 1.0), (3000.0, 0.25), (6000.0, 0.75)]
for rpm, ld in pts:
    s, d = rc.levels(p, eng, rpm, ld)
    print(f"{rpm:7.1f} / {ld:4.2f}  SPL {s:7.2f}  dBA {d:7.2f}")

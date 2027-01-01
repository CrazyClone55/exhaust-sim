"""State probe for the 0-D load law (no network): rpm/load -> cylinder state."""
import json
import sys
import time

from exhaustsim import cylinder0d as c0
from exhaustsim import sweep

pts = [(870, 0), (1500, 0), (3000, 0), (5925, 0), (6000, 0), (8000, 0),
       (3000, 0.25), (6000, 0.25), (8000, 0.25), (3000, 0.5), (3000, 0.75),
       (3000, 1), (6000, 1), (8000, 1), (749.3, 1), (683.7, 0.75)]
if len(sys.argv) > 1 and sys.argv[1].startswith("idle"):
    pts = [(870, 0), (870, 0.1), (870, 0.25), (3000, 0.25)]
d = json.load(open("data/e46m3_stock.json"))
eng = sweep.engine_from_dict(d["engine"])
print("idle area", c0.idle_throttle_area(eng), "bmep_wot(6000)", c0.bmep_wot(eng, 6000) / 1e5)
print(f"{'pt':>11} {'x_man':>6} {'x_dem':>6} {'m_air':>8} {'m_frsh':>8} {'x_res':>6} "
      f"{'eta':>5} {'cut':>3} {'p_ivo':>7} {'p_ivc':>7} {'p_evo':>7} {'T_evo':>6} {'n_it':>4} {'mdot':>7} {'t':>5}")
for rpm, load in pts:
    t0 = time.time()
    r = c0.cylinder_cycle(eng, rpm, load)
    dt = time.time() - t0
    print(f"{rpm:>7}/{load:<4} {r['x_man']:6.3f} {r['x_man_dem']:6.3f} {r['m_air']:8.2e} "
          f"{r['m_fresh']:8.2e} {r['x_res']:6.3f} {r['eta']:5.3f} {int(r['fuel_cut']):3d} "
          f"{r['p_ivc']/1e5:7.3f} {r['p_ivc']/1e5:7.3f} {r['p_evo']/1e5:7.3f} {r['T_evo']:6.0f} "
          f"{int(r['n_iter']):4d} {max(r['mdot_out']):7.4f} {dt:5.1f}")
print("mass_cycle check (idle)", c0.cylinder_cycle(eng, 870, 0)["mass_cycle"],
      c0.cylinder_cycle(eng, 5925, 0)["mass_cycle"])

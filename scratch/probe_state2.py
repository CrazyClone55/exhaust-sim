import json, sys
sys.path.insert(0, "/root/projects/exhaust-sim-el1")
from exhaustsim import sweep, cylinder0d as c0
p = json.load(open("/root/projects/exhaust-sim-el1/data/e46m3_stock.json"))
eng = sweep.engine_from_dict(p["engine"])
pts = [(870.0, 0.0), (749.3, 1.0), (683.7, 0.75), (3000.0, 1.0), (6000.0, 1.0),
       (5925.0, 0.0), (8000.0, 0.0), (8000.0, 0.5), (8000.0, 0.75), (8000.0, 1.0)]
print("  point      x_man  m_air   m_fresh  x_res  eta    p_ivc  p_evo  p_port  T_evo  T_port  n_it  cut")
for rpm, ld in pts:
    r = c0.cylinder_cycle(eng, rpm, ld)
    print(f"{rpm:7.1f}/{ld:4.2f}  {r['x_man']:5.3f}  {r["m_air"]*1e6:6.1f}  {r["m_fresh"]*1e6:6.1f}  {r['x_res']:5.3f}  {r['eta']:5.3f}  "
          f"{r['p_ivc']/1e5:5.3f}  {r['p_evo']/1e5:5.3f}  {r['p_port']/1e5:5.3f}  {r['T_evo']:6.1f}  {r['T_port']:6.1f}  {r['n_iter']:3d}  {int(r['fuel_cut'])}")

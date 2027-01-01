"""Dump the exhaust-event waveform at one point."""
import json
import sys

import numpy as np

from exhaustsim import cylinder0d as c0, sweep

p = json.load(open("data/e46m3_stock.json"))
eng = sweep.engine_from_dict(p["engine"])
rpm = float(sys.argv[1]); load = float(sys.argv[2])
stride = int(sys.argv[3]) if len(sys.argv) > 3 else 20
r = c0.cylinder_cycle(eng, rpm, load)
print("n_ev", r["n_ev"], "dphi", r["dphi"], "x_res", r["x_res"], "p_evo", r["p_evo"],
      "T_port", r["T_port"], "nsub cap", c0.NSUB_MAX)
i = np.argsort(r["mdot"])
print("mdot min/max", r["mdot"].min(), r["mdot"].max(), "out max", r["mdot_out"].max(),
      "in max", r["mdot_in"].max(), "frac clipped", float((r["mdot"] < 0).mean()))
print("mass_cycle", r["mass_cycle"], "sum(out)", float(r["mdot_out"].sum() * np.radians(r["dphi"])),
      "sum(in)", float(r["mdot_in"].sum() * np.radians(r["dphi"])))
for k in range(0, r["n_ev"], stride):
    print(f"{r['phi'][k]:7.1f} mdot {r['mdot'][k]:8.4f} out {r['mdot_out'][k]:8.4f} in {r['mdot_in'][k]:8.4f} "
          f"p {r['p_cyl'][k]/1e5:6.3f} T {r['T_cyl'][k]:6.0f}")

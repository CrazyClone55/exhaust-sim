"""Numbers needed for the load-law tests and docstrings (2027-01-01)."""
import json
import numpy as np

from exhaustsim import cylinder0d as c0, source, physics as ph
from exhaustsim.sweep import engine_from_dict

p = json.load(open("data/e46m3_stock.json"))
eng = engine_from_dict(p["engine"])

print("== load map ==")
for rpm, load in ((870.0, 0.0), (870.0, 1.0), (3000.0, 0.0), (3000.0, 0.25), (3000.0, 1.0),
                  (5925.0, 0.0), (6000.0, 0.0), (6000.0, 0.25), (6000.0, 0.5), (6000.0, 0.75),
                  (6000.0, 1.0), (8000.0, 0.0), (8000.0, 0.25), (8000.0, 0.5), (8000.0, 0.75),
                  (8000.0, 1.0)):
    r = c0.cylinder_cycle(eng, rpm, load)
    print(f"{rpm:6.0f}/{load:4.2f} x_man {r['x_man']:.3f} x_dem {r['x_man_dem']:.3f} A {r['A_thr']*1e4:6.2f}cm2 "
          f"cut {int(r['fuel_cut'])} m_air {r['m_air']*1e6:6.1f}mg m_fresh {r['m_fresh']*1e6:6.1f}mg "
          f"m_res {r['m_res']*1e6:6.1f}mg x_res {r['x_res']:.3f} eta {r['eta']:.3f} q {r['q_tot']:6.1f}J "
          f"p_evo {r['p_evo']/1e5:.3f} T_evo {r['T_evo']:6.0f} T_port {r['T_port']:6.0f} "
          f"mdotmax {np.max(r['mdot']):.4f} mdotmin {np.min(r['mdot']):.5f} n {r['n_iter']}")

print("== grid convergence 749.3/1 ==")
a = c0.cylinder_cycle(eng, 749.3, 1.0, dphi=0.25)
b = c0.cylinder_cycle(eng, 749.3, 1.0, dphi=0.02)
for k in ("p_evo", "x_res", "T_evo", "eta", "q_tot", "m_fresh"):
    va, vb = float(a[k]), float(b[k])
    print(f"  {k}: {va:.6g} vs {vb:.6g} rel {abs(vb-va)/max(abs(va),1e-30):.2e}")

print("== burn of the idle cycle ==")
idle = c0.cylinder_cycle(eng, 870.0, 0.0)
print(f"  idle x_res {idle['x_res']:.4f} eta {idle['eta']:.4f} q {idle['q_tot']:.1f} "
      f"m_fuel_soc {idle['m_fuel_soc']*1e6:.2f} mg  T_evo {idle['T_evo']:.0f} p_evo {idle['p_evo']/1e5:.3f}")

print("== source U6 ratios ==")
for rpm, load in ((5925.0, 0.0), (5925.0, 1.0), (8000.0, 0.0), (8000.0, 1.0), (870.0, 0.0)):
    s = source.bank_source(eng, rpm, load)
    print(f"  {rpm:6.0f}/{load:4.2f} T_port {s['T_port']:7.1f} mdot_bank {s['mdot_bank']:.5f} "
          f"|U6| {abs(s['U_single'][6]):.5f} p_evo {s['pulse']['p_evo']/1e5:.3f}")

print("== dilution law ==")
for xr in (0.0, 0.05, 0.1, 0.2, 0.35, 0.5, 0.55, 0.7):
    print(f"  x_res {xr:.2f} eta {c0.combustion_efficiency(xr, eng.fuel_ratio):.4f}")
print("  fuel cut:", c0.combustion_efficiency(0.05, eng.fuel_ratio, True),
      "phi_rel:", (eng.fuel_ratio - 1.0) * c0.AFR_STOICH)
print("  cut points:", [c0.overrun_fuel_cut(eng, r, l) for r, l in ((870, 0), (870, 0.5), (1300, 0), (1400, 0), (3000, 0), (3000, 0.02), (3000, 0.03))])

import json, sys, copy
import numpy as np
sys.path.insert(0, '.')
from exhaustsim import sweep, physics as ph
from exhaustsim.geometry import OpPoint, build_network, cooling_length
from exhaustsim.network import solve_node_pressures, edge_admittance
from exhaustsim.source import bank_source

p = json.load(open('data/e46m3_stock.json'))
eng = sweep.engine_from_dict(p['engine'])
src = bank_source(eng, 3000., 1.0)
sim = p['sim']
op = OpPoint(rpm=3000., load=1.0, mdot_bank=src['mdot_bank'], T_port=src['T_port'],
             T_amb=sim.get('T_amb_K', ph.T_AMB),
             L_cool=cooling_length(sim, src['mdot_bank']),
             wall_frac=float(sim.get('T_wall_frac',0.0)))
net, sn, tl, meta = build_network(p, op, mode='sym')

for f0 in (145.0, 150.0):
    fr = np.array([f0])
    P, fac = solve_node_pressures(net, fr, sn, tl, grounded=meta.get('grounded'), sim=sim)
    pv = P[0].mean(axis=1)
    print(f"\nf={f0}: src nodes {[net.node_names[s] for s in sn]}")
    order = np.argsort(-np.abs(pv))
    for i in order[:22]:
        print(f"  {net.node_names[i]:28s} |p|={abs(pv[i]):10.3g}  phase={np.degrees(np.angle(pv[i])):7.1f}")

# list edges touching key nodes
print("\nedges (label, kind, a, b, len, diam):")
for e in net.edges:
    print(f"  {e.label:32s} {e.kind:13s} {e.a:26s} -> {e.b:26s} L={e.length:.3f} d={e.diam:.3f} mdot={e.mdot:.4f} loss_a={e.loss_a} T={e.T_in:.0f}/{e.T_out:.0f} {e.Z_model}")

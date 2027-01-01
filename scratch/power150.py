import json, sys, copy
import numpy as np
sys.path.insert(0, '.')
from exhaustsim import sweep, physics as ph
from exhaustsim.geometry import OpPoint, build_network, cooling_length
from exhaustsim.network import solve_node_pressures, edge_admittance, _network_admittance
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
fr = np.array([145.0, 150.0])
P, fac = solve_node_pressures(net, fr, sn, tl, grounded=meta.get('grounded'), sim=sim)
# average over the 3 sources (coherent unit injections in sym mode are identical up to sym)
pv = P.mean(axis=2)  # (nf, nn)
idx = net.edge_index()
for k, f0 in enumerate(fr):
    pa = pv[k, [i for i,_ in idx]]
    pb = pv[k, [j for _,j in idx]]
    rows=[]
    tot=0
    for e,(ia,ib) in zip(net.edges, idx):
        Ye = edge_admittance(e, fr, ph.P_ATM, ph.GAMMA)
        # U leaving node a into edge, U leaving node b into edge
        Ua = Ye[k,0,0]*pv[k,ia] + Ye[k,0,1]*pv[k,ib]
        Ub = Ye[k,1,0]*pv[k,ia] + Ye[k,1,1]*pv[k,ib]
        Pd = 0.5*np.real(np.conj(pv[k,ia])*Ua + np.conj(pv[k,ib])*Ub)
        rows.append((Pd, e.label, e.kind, e.loss_a, e.mdot, e.diam, e.length))
        tot += Pd
    rows.sort(key=lambda r:-r[0])
    print(f"\n=== f={f0}: total absorbed power {tot:.4g} W (per unit source strength) ===")
    for Pd,lab,kind,la,md,d,L in rows[:28]:
        print(f"  {lab:26s} {kind:13s} P={Pd:9.3g}  ({100*Pd/tot:5.1f}%) loss_a={la:.2f} mdot={md:.4f} d={d:.3f} L={L:.3f}")

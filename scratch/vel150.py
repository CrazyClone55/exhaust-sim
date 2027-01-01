import json, sys
import numpy as np
sys.path.insert(0, '.')
from exhaustsim import sweep, physics as ph
from exhaustsim.geometry import OpPoint, build_network, cooling_length
from exhaustsim.network import solve_node_pressures, edge_admittance
from exhaustsim.source import bank_source
p = json.load(open('data/e46m3_stock.json'))
eng = sweep.engine_from_dict(p['engine'])
for rpm, load in ((3000.,1.0),(6000.,1.0),(3000.,0.0),(5925.,0.0)):
    src = bank_source(eng, rpm, load); sim = p['sim']
    op = OpPoint(rpm=rpm, load=load, mdot_bank=src['mdot_bank'], T_port=src['T_port'],
                 T_amb=sim.get('T_amb_K', ph.T_AMB), L_cool=cooling_length(sim, src['mdot_bank']),
                 wall_frac=float(sim.get('T_wall_frac', 0.0)))
    net, sn, tl, meta = build_network(p, op, mode='sym')
    fr = np.array([100.,150.,200.,250.,300.,400.])
    P, fac = solve_node_pressures(net, fr, sn, tl, grounded=meta.get('grounded'), sim=sim)
    pv = P.mean(axis=2)
    idx = net.edge_index()
    names = [ (e.label, e.kind) for e in net.edges ]
    print(f"\n=== rpm {rpm:.0f} load {load}  mdot_bank={src['mdot_bank']:.4f} kg/s T={src['T_port']:.0f} K ===")
    print("edge kinds:", sorted(set(k for _,k in names)))
    for f0, k in zip(fr, range(len(fr))):
        out = []
        for e,(ia,ib) in zip(net.edges, idx):
            if e.kind in ('lumped_shunt','lumped_series') and ('helm' in e.label or 'perf' in e.label or 'q3' in e.label):
                Ye = edge_admittance(e, fr, ph.P_ATM, ph.GAMMA)
                Ua = Ye[k,0,0]*pv[k,ia] + Ye[k,0,1]*pv[k,ib]
                out.append((e.label, e.kind, abs(pv[k,ia]), abs(Ua)))
        print(f" f={f0:5.0f}  " + "  ".join(f"{lab}: |pa|={pa:.3f}Pa |U|={abs(U):.3e} m3/s" for lab,kd,pa,U in out))

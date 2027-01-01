import json, sys, copy
import numpy as np
sys.path.insert(0, '.')
from exhaustsim import sweep, physics as ph, report
from exhaustsim.geometry import OpPoint, build_network, cooling_length
from exhaustsim.network import compute_response, _network_admittance
from exhaustsim.source import bank_source

p = json.load(open('data/e46m3_stock.json'))
eng = sweep.engine_from_dict(p['engine'])

def feat(rpm, load, p=p, f=(60,420,0.5)):
    src = bank_source(eng, rpm, load)
    sim = p['sim']
    op = OpPoint(rpm=rpm, load=load, mdot_bank=src['mdot_bank'], T_port=src['T_port'],
                 T_amb=sim.get('T_amb_K', ph.T_AMB),
                 L_cool=cooling_length(sim, src['mdot_bank']),
                 wall_frac=float(sim.get('T_wall_frac',0.0)))
    fr = np.arange(f[0], f[1], f[2])
    net, sn, tl, meta = build_network(p, op, mode='sym')
    H = compute_response(net, fr, sn, tl, grounded=meta.get('grounded'))
    G = H.mean(axis=1).sum(axis=1)
    db = 20*np.log10(np.abs(G)+1e-30)
    return fr, db, net, tl, meta

for rpm in (3000., 6000.):
    fr, db, net, tl, meta = feat(rpm, 1.0)
    # local maxima
    idx = [i for i in range(1,len(db)-1) if db[i]>db[i-1] and db[i]>=db[i+1]]
    print(f"\n{rpm:.0f} WOT peaks (Hz, dB):", [(round(float(fr[i]),1), round(float(db[i]),1)) for i in idx])
    i = max(idx, key=lambda j: db[j])
    # Q via -3dB around that peak
    def cross(step):
        j=i
        pk=db[i]
        while 0<=j+step<len(db):
            j2=j+step
            if db[j2] <= pk-3.0:
                t=(pk-3.0-db[j])/(db[j2]-db[j]); return fr[j]+t*(fr[j2]-fr[j])
            j=j2
        return np.nan
    lo,hi = cross(-1),cross(1)
    print(f"  dominant peak {fr[i]:.1f} Hz; -3dB {lo:.1f}..{hi:.1f} bw={hi-lo:.2f} Hz Q={fr[i]/(hi-lo):.2f}, level {db[i]:.1f} dB; median {np.median(db):.1f} prom {db[i]-np.median(db):.1f}")

fr, db, net, tl, meta = feat(3000., 1.0)
print("\n3000 WOT |G_sym| dB every 5 Hz 60-300:")
for i in range(0, len(fr), 10):
    print(f"  {fr[i]:6.1f}  {db[i]:6.1f}")
fr, db, net, tl, meta = feat(6000., 1.0)
print("\n6000 WOT |G_sym| dB every 5 Hz 60-300:")
for i in range(0, len(fr), 10):
    print(f"  {fr[i]:6.1f}  {db[i]:6.1f}")

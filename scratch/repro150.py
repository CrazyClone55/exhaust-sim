"""Baseline anchor + 150 Hz feature diagnostics."""
import json, sys, io, contextlib
import numpy as np
sys.path.insert(0, '.')
from exhaustsim import report, sweep, physics as ph
from exhaustsim.geometry import OpPoint, build_network, cooling_length
from exhaustsim.network import compute_response
from exhaustsim.source import bank_source

p = json.load(open('data/e46m3_stock.json'))
eng = sweep.engine_from_dict(p['engine'])
P_REF=2e-5

def lv(rpm, load, fmax=4000.0):
    r = report.operating_point(p, eng, rpm, load, fmax=fmax)
    return r['spl_db'], r['spl_dba']

for rpm, load in [(3000,1.0),(6000,1.0),(8000,1.0),(870,0.0),(5925,0.0),(5925,1.0)]:
    s,d = lv(rpm, load)
    print(f"{rpm:5.0f}/{load:.1f}: {s:8.2f} dB SPL  {d:8.2f} dBA")

rpms = np.array([1500.,2000.,3000.,4000.,4500.,5000.,5925.,6000.,7000.,8000.])
dba = np.array([lv(r,1.0)[1] for r in rpms])
print("corr(rpm,dba) =", np.corrcoef(rpms, dba)[0,1])
print("load split =", lv(5925,1.0)[1]-lv(5925,0.0)[1])

# order decomposition at 3000 WOT and 6000 WOT
for rpm in (3000., 6000.):
    fc, nmax, g = report.harmonics(p, eng, rpm, 1.0, fmax=4000.0)
    s, d = report.levels_from_spectrum(g, fc)
    a = np.abs(g[1:])**2/2
    f = np.arange(1,len(a)+1)*fc
    from exhaustsim.audio import a_weight
    spl_n = 10*np.log10(np.maximum(a,1e-300)/P_REF**2)
    dba_n = 10*np.log10(np.maximum(a*10**(a_weight(f)/10),1e-300)/P_REF**2)
    idx = np.argsort(-spl_n)[:6]
    print(f"\n{rpm:.0f} WOT total {s:.2f}/{d:.2f}; top orders:")
    for j in idx:
        print(f"  n={j+1:2d} f={f[j]:6.1f} Hz  SPL={spl_n[j]:6.1f} dBA={dba_n[j]:6.1f}")

# --- 150 Hz feature on a dense frequency grid at the 3000 WOT op point -----
def dense_feature(rpm, load, f0=60., f1=400., df=0.25):
    src = bank_source(eng, rpm, load)
    sim = p['sim']
    op = OpPoint(rpm=rpm, load=load, mdot_bank=src['mdot_bank'], T_port=src['T_port'],
                 T_amb=sim.get('T_amb_K', ph.T_AMB),
                 L_cool=cooling_length(sim, src['mdot_bank']),
                 wall_frac=float(sim.get('T_wall_frac',0.0)))
    f = np.arange(f0, f1, df)
    out = {}
    for mode in ('sym','anti'):
        net, sn, tl, meta = build_network(p, op, mode=mode)
        H = compute_response(net, f, sn, tl, grounded=meta['grounded'])
        signs = np.ones(len(tl)) if mode=='sym' else np.array([t['side'] for t in tl])
        out[mode] = (H.mean(axis=1)*signs).sum(axis=1)
    db = 20*np.log10(np.abs(out['sym'])+1e-30)
    i = int(np.argmax(db))
    pk, fp = db[i], f[i]
    # -3 dB bandwidth around pk
    def cross(step):
        j=i
        while 0<=j+step<len(db):
            j2=j+step
            if db[j2] <= pk-3.0:
                t=(pk-3.0-db[j])/(db[j2]-db[j])
                return f[j]+t*(f[j2]-f[j])
            j=j2
        return np.nan
    lo, hi = cross(-1), cross(1)
    Q = fp/(hi-lo) if hi>lo else np.nan
    # prominence: peak minus mean of |G| over the whole window in dB
    prom = pk - np.median(db)
    return fp, Q, pk, prom, lo, hi, out, f

for rpm in (3000., 6000.):
    fp,Q,pk,prom,lo,hi,out,f = dense_feature(rpm, 1.0)
    print(f"\n{3000 if rpm==3000 else 6000} rpm WOT |G_sym|: peak {fp:.2f} Hz, -3dB bw {hi-lo:.2f} Hz (Q={Q:.2f}), peak {pk:.1f} dB, prominence {prom:.1f} dB over median")

# mdot / Mach
for rpm in (3000., 6000., 8000.):
    src = bank_source(eng, rpm, 1.0)
    print(f"{rpm:.0f} WOT mdot_bank={src['mdot_bank']:.4f} kg/s T_port={src['T_port']:.0f} K")

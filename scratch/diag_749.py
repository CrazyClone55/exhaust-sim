import json, copy
import numpy as np
from exhaustsim import report, sweep, source
from exhaustsim.sweep import engine_from_dict
from exhaustsim.geometry import OpPoint, build_network, cooling_length
from exhaustsim.network import compute_response
import exhaustsim.physics as ph

RAW = json.load(open('data/e46m3_stock.json'))
STOCK = copy.deepcopy(RAW)
STOCK['exhaust']['header']['primary_L'] = 316.0
STOCK['exhaust']['header'].pop('primary_spread_mm', None)
DB = lambda x: 20*np.log10(np.maximum(np.abs(x), 1e-300))

def preset_ff(base, **mods):
    p = copy.deepcopy(base)
    for blk in ('ground','directivity','intake'):
        p['sim'][blk]['on'] = False
    for path,val in mods.items():
        d=p
        ks=path.split('.')
        for k in ks[:-1]: d=d[k]
        d[ks[-1]]=val
    return p

def op_of(p, rpm, load):
    eng = engine_from_dict(p['engine'])
    src = source.bank_source(eng, rpm, load)
    sim = p['sim']
    return OpPoint(rpm=rpm, load=load, mdot_bank=src['mdot_bank'], T_port=src['T_port'],
                   T_amb=sim.get('T_amb_K', ph.T_AMB),
                   L_cool=cooling_length(sim, src['mdot_bank']),
                   wall_frac=float(sim.get('T_wall_frac', 0.0))), src, eng

def G_mode(p, rpm, load, freqs, mode='sym'):
    op, src, eng = op_of(p, rpm, load)
    net, sn, tl, meta = build_network(p, op, mode=mode)
    H = compute_response(net, freqs, sn, tl, grounded=meta['grounded'], sim=p['sim'])
    signs = np.ones(len(tl)) if mode == 'sym' else np.array([t['side'] for t in tl])
    # test_lf_shape convention: mean over sources then sum over tails
    return (H.mean(axis=1) * signs).sum(axis=1)

if __name__ == '__main__':
    print('=== g[k] report.harmonics, STOCK sym, ground/intake/directivity as stock ===')
    for rpm, load, ks in [(749.3, 1.0, [3,6,9,12,15,18,21,24]),
                          (683.7, 0.75, [3,6,9,12,15,18,21,24])]:
        eng = engine_from_dict(STOCK['engine'])
        fc, nmax, g = report.harmonics(STOCK, eng, rpm, load, fmax=4000.0)
        print(f'rpm {rpm} load {load} fc {fc:.4f}')
        print(' k f      |g|dB   rel6')
        for k in ks:
            print(f' {k:2d} {k*fc:6.1f} {DB(g[k]):8.2f} {DB(g[k])-DB(g[6]):7.2f}')
        print(' total', report.levels_from_spectrum(g, fc))

    print('\n=== free-field STOCK: |G_sym| / |G_anti| at order freqs, and U ===')
    for rpm, load in [(749.3, 1.0), (683.7, 0.75)]:
        p = preset_ff(STOCK)
        op, src, eng = op_of(p, rpm, load)
        ns = np.arange(1, 25)
        f = ns * rpm / 120.0
        Gs = G_mode(p, rpm, load, f, 'sym')
        Ga = G_mode(p, rpm, load, f, 'anti')
        U = np.asarray(src['U_single'])[1:25]
        print(f'rpm {rpm} load {load}')
        print(' k  f      |U|dB  |Gs|dB  |Ga|dB   g_sym=3U*Gs rel6')
        base = DB(3*U[5]*Gs[5])
        for k in [3,6,9,12,15,18,21,24]:
            i=k-1
            print(f' {k:2d} {f[i]:6.2f} {DB(U[i]):7.2f} {DB(Gs[i]):7.2f} {DB(Ga[i]):7.2f}  {DB(3*U[i]*Gs[i])-base:8.2f}')
        # dense scan
        fr = np.arange(10.0, 221.0, 2.5)
        Gd = G_mode(p, rpm, load, fr, 'sym')
        db = DB(Gd)
        print(' dense peaks:', [(round(float(fr[i]),1), round(float(db[i]),1)) for i in range(1,len(fr)-1) if db[i]>db[i-1] and db[i]>db[i+1]])
        print(' dense at orders:', [(round(float(fr[np.argmin(abs(fr-x))]),1), round(float(db[np.argmin(abs(fr-x))]),1)) for x in [37.5,74.9,112.4,149.9]])

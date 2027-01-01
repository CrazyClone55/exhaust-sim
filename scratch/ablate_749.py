import json, copy
import numpy as np
from exhaustsim import source
from exhaustsim.sweep import engine_from_dict
from exhaustsim.geometry import OpPoint, build_network, cooling_length
from exhaustsim.network import compute_response
import exhaustsim.physics as ph

BASE = json.load(open('data/e46m3_stock.json'))
DB = lambda x: 20*np.log10(np.maximum(np.abs(x), 1e-300))
fr_ord = np.array([18.73, 37.46, 56.20, 74.93, 93.66, 112.39, 131.13, 149.86])
ORD = [3,6,9,12,15,18,21,24]

def G(P, fr, mode='sym', sim=None, load=1.0, rpm=749.3):
    eng = engine_from_dict(P['engine'])
    src = source.bank_source(eng, rpm, load)
    s = P['sim']
    op = OpPoint(rpm=rpm, load=load, mdot_bank=src['mdot_bank'], T_port=src['T_port'],
                 T_amb=s.get('T_amb_K', ph.T_AMB),
                 L_cool=cooling_length(s, src['mdot_bank']),
                 wall_frac=float(s.get('T_wall_frac',0.0)))
    net, sn, tl, meta = build_network(P, op, mode=mode)
    H = compute_response(net, fr, sn, tl, grounded=meta.get('grounded'), sim=sim)
    signs = np.ones(len(tl)) if mode == 'sym' else np.array([t['side'] for t in tl])
    return (H.mean(axis=1) * signs).sum(axis=1)

def ff(P):
    q = copy.deepcopy(P)
    for b in ('ground','directivity','intake'):
        q['sim'][b]['on'] = False
    return q

def muf(P): return P['exhaust']['muffler']['topology']['elements']
def res(P): return P['exhaust']['resonator']['topology']['elements']

def mod(fn):
    p = copy.deepcopy(BASE); fn(p); return p

def drop_helm(p):
    muf(p)[:] = [e for e in muf(p) if e['type'] != 'helmholtz']

def perf_to_duct(p, which):
    arr = muf(p) if which == 'muf' else res(p)
    for i,e in enumerate(arr):
        if e['type'] == 'perforated':
            arr[i] = {k:e[k] for k in ('type','a','b','L','d','nseg') if k in e}
            arr[i]['type'] = 'duct'; arr[i]['loss_a']=0.05; arr[i]['loss_p']=1.2

def chamber_to_duct(p):
    for i,e in enumerate(muf(p)):
        if e['type'] == 'chamber':
            arr = muf(p)
            arr[i] = {'type':'duct','a':e['a'],'b':e['b'],'L':e['L'],'d':e.get('d',57.0),'nseg':e.get('nseg',2),'loss_a':0.05,'loss_p':1.2}

def no_res_top(p): p['exhaust']['resonator'].pop('topology', None)
def no_muf_top(p): p['exhaust']['muffler'].pop('topology', None)
def no_both_top(p):
    p['exhaust']['resonator'].pop('topology', None)
    p['exhaust']['muffler'].pop('topology', None)

cases = {
 'stock': BASE,
 'ff_stock': ff(BASE),
 'no_helm': mod(drop_helm),
 'muf_perf_duct': mod(lambda p: perf_to_duct(p,'muf')),
 'res_perf_duct': mod(lambda p: perf_to_duct(p,'res')),
 'muf_chamber_duct': mod(chamber_to_duct),
 'no_res_topo': mod(no_res_top),
 'no_muf_topo': mod(no_muf_top),
 'no_both_topo': mod(no_both_top),
 'no_muf_comp': mod(lambda p: p['exhaust'].__setitem__('muffler', {'enabled': False})),
 'no_res_comp': mod(lambda p: p['exhaust'].__setitem__('resonator', {'enabled': False})),
}

print('|G_sym| free-field at order freqs (dB re 1 Pa per m3/s)')
print('case'.ljust(20), ' '.join(f'k{k:<2d}' for k in ORD))
for name,P in cases.items():
    try:
        g = DB(G(ff(P), fr_ord, 'sym', sim=None))
        print(name.ljust(20), ' '.join(f'{v:5.1f}' for v in g))
    except Exception as e:
        print(name.ljust(20), 'ERR', e)

print('\n|G_sym| with stock sim ground/directivity on')
for name in ('stock','no_helm','muf_chamber_duct','no_both_topo'):
    P = cases[name]
    g = DB(G(P, fr_ord, 'sym', sim=P['sim']))
    print(name.ljust(20), ' '.join(f'{v:5.1f}' for v in g))

# dense scan for stock ff and no_helm ff
fr = np.arange(10., 221., 2.5)
for name in ('ff_stock','no_helm','muf_chamber_duct','no_both_topo'):
    P=cases[name]
    db=DB(G(P, fr, 'sym', sim=None))
    peaks=[(round(float(fr[i]),1),round(float(db[i]),1)) for i in range(1,len(fr)-1) if db[i]>db[i-1] and db[i]>db[i+1]]
    troughs=[(round(float(fr[i]),1),round(float(db[i]),1)) for i in range(1,len(fr)-1) if db[i]<db[i-1] and db[i]<db[i+1]]
    print(f'\n{name} peaks {peaks}\n   troughs {troughs}')
    print('   at 22.5/37.5/60/75/112.5/140/150:', [(x,round(float(db[np.argmin(abs(fr-x))]),1)) for x in [22.5,37.5,60,75,112.5,140,150]])

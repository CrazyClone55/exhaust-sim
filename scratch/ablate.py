import json, sys, copy
import numpy as np
sys.path.insert(0, '.')
from exhaustsim import sweep, physics as ph
from exhaustsim.geometry import OpPoint, build_network, cooling_length
from exhaustsim.network import compute_response
from exhaustsim.source import bank_source

BASE = json.load(open('data/e46m3_stock.json'))
eng = sweep.engine_from_dict(BASE['engine'])

def G_of(p, rpm=3000., load=1.0, fr=np.arange(50.,520.,10.)):
    src = bank_source(eng, rpm, load)
    sim = p['sim']
    op = OpPoint(rpm=rpm, load=load, mdot_bank=src['mdot_bank'], T_port=src['T_port'],
                 T_amb=sim.get('T_amb_K', ph.T_AMB),
                 L_cool=cooling_length(sim, src['mdot_bank']),
                 wall_frac=float(sim.get('T_wall_frac',0.0)))
    net, sn, tl, meta = build_network(p, op, mode='sym')
    H = compute_response(net, fr, sn, tl, grounded=meta.get('grounded'), sim=sim)
    G = H.mean(axis=1).sum(axis=1)
    return fr, 20*np.log10(np.abs(G)+1e-30)

def mod(m):
    p = copy.deepcopy(BASE); m(p); return p

muf = lambda p: p['exhaust']['muffler']['topology']['elements']
res = lambda p: p['exhaust']['resonator']['topology']['elements']

cases = {}
cases['baseline'] = BASE
cases['no_helm'] = mod(lambda p: muf(p).__setitem__(slice(None), [e for e in muf(p) if e['type']!='helmholtz']))
cases['helm_Vx2'] = mod(lambda p: [e.__setitem__('volume_L', 2*e['volume_L']) for e in muf(p) if e['type']=='helmholtz'])
def _mufperf_duct(p):
    for i,e in enumerate(muf(p)):
        if e['type']=='perforated':
            muf(p)[i] = {'type':'duct','a':e['a'],'b':e['b'],'L':e['L'],'d':e['d'],'nseg':e['nseg'],'loss_a':0.05,'loss_p':1.2}
cases['muf_perf->duct'] = mod(_mufperf_duct)
def _resperf_duct(p):
    e = res(p)[0]
    res(p)[0] = {'type':'duct','a':e['a'],'b':e['b'],'L':e['L'],'d':e['d'],'nseg':e['nseg'],'loss_a':0.05,'loss_p':1.2}
cases['res_perf->duct'] = mod(_resperf_duct)
def _chamber_narrow(p):
    for e in muf(p):
        if e['type']=='chamber': e['width']=57.0; e['height']=57.0
cases['muf_chamber_narrow'] = mod(_chamber_narrow)

res_G = {}
for k,p in cases.items():
    fr, db = G_of(p)
    res_G[k] = db
print("f     " + " ".join(f"{k[:14]:>14s}" for k in cases))
for i in range(len(fr)):
    print(f"{fr[i]:5.0f} " + " ".join(f"{res_G[k][i]:14.1f}" for k in cases))

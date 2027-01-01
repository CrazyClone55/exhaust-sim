import json, sys, copy
import numpy as np
sys.path.insert(0, '/root/projects/exhaust-sim')
import harness as H
from exhaustsim import sweep
BASE = H.BASE
ENG = sweep.engine_from_dict(BASE['engine'])
def muf(p): return p['exhaust']['muffler']['topology']['elements']
def mk(**kw):
    p = copy.deepcopy(BASE)
    for e in muf(p):
        if e['type']=='helmholtz' and 'helm' in kw: e['loss']=kw['helm']
        if e['type']=='perforated' and 'mufpack' in kw: e['packing']['loss_a']=kw['mufpack']
    for e in p['exhaust']['resonator']['topology']['elements']:
        if e['type']=='perforated' and 'respack' in kw: e['packing']['loss_a']=kw['respack']
    if kw.get('nohelm'):
        muf(p)[:] = [e for e in muf(p) if e['type']!='helmholtz']
    return p
CFG = [('base', {}), ('h0.1', {'helm':0.1}), ('h0.2', {'helm':0.2}), ('h0.5', {'helm':0.5}), ('nohelm', {'nohelm':1}), ('mp6h0.2', {'helm':0.2,'mufpack':6.0})]
fs = [50.,75.,100.,125.,150.,175.,200.,225.,250.,275.,300.,350.,400.,450.,500.,600.]
out = {}
for name, kw in CFG:
    out[name] = H._G(mk(**kw), ENG, fs=fs)
print("f     " + " ".join(f"{n:>9s}" for n,_ in CFG))
for f in fs:
    print(f"{f:5.0f} " + " ".join(f"{out[n][f]:9.1f}" for n,_ in CFG))

import json, sys, copy
import numpy as np
sys.path.insert(0, '/root/projects/exhaust-sim')
import harness as H
from exhaustsim import sweep
BASE = H.BASE
ENG = sweep.engine_from_dict(BASE['engine'])
def knit(p, key): return p['exhaust'][key]['topology']['elements']
def mk(**kw):
    p = copy.deepcopy(BASE)
    for key in ('muffler','resonator'):
        els = knit(p, key)
        if kw.get(key+'_pipe'):
            p['exhaust'][key]['enabled'] = False
            continue
        if kw.get(key+'_noperf'):
            # detach the cavity: drop perforate coupling by making the cores plain
            els[:] = [e for e in els if e['type'] not in ('perforated',)]
        if kw.get(key+'_nohelm'):
            els[:] = [e for e in els if e['type'] != 'helmholtz']
        if kw.get(key+'_nochamber'):
            els[:] = [e for e in els if e['type'] != 'chamber']
    return p
CFG = [('base', {}), ('nohelm', {'muffler_nohelm':1}), ('muf_noperf', {'muffler_noperf':1}),
       ('muf_nochamb', {'muffler_nochamber':1}), ('res_noperf', {'resonator_noperf':1}), ('muf_pipe', {'muffler_pipe':1})]
fs = [50.,75.,100.,125.,150.,175.,200.,225.,250.,275.,300.,350.,400.,450.,500.]
out = {}
for n, kw in CFG:
    try: out[n] = H._G(mk(**kw), ENG, fs=fs)
    except Exception as e: print(n, 'ERR', e); out[n] = {f: float('nan') for f in fs}
print("f     " + " ".join(f"{n:>11s}" for n,_ in CFG))
for f in fs:
    print(f"{f:5.0f} " + " ".join(f"{out[n][f]:11.1f}" for n,_ in CFG))

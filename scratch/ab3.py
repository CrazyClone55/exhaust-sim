import json, sys, copy
import numpy as np
sys.path.insert(0, '/root/projects/exhaust-sim')
import harness as H
from exhaustsim import sweep
BASE = H.BASE
ENG = sweep.engine_from_dict(BASE['engine'])
def mk(mult, helm_loss=None):
    p = copy.deepcopy(BASE)
    def walk(o, in_pack=False):
        if isinstance(o, dict):
            for k, v in o.items():
                if k in ('loss_a','loss_p','perf_loss','core_loss_a') and isinstance(v,(int,float)):
                    o[k] = v*mult
                elif k == 'loss' and isinstance(v,(int,float)) and not in_pack:
                    o[k] = (v*mult) if helm_loss is None else helm_loss
                else:
                    walk(v, in_pack or k=='packing')
        elif isinstance(o, list):
            for x in o: walk(x, in_pack)
    walk(p['exhaust'])
    if helm_loss is not None:
        for e in p['exhaust']['muffler']['topology']['elements']:
            if e['type']=='helmholtz': e['loss']=helm_loss
    return p
fs = [50.,75.,100.,125.,150.,175.,200.,225.,250.,300.,350.,400.,450.,500.,1000.,2000.]
CFG = [('base',1.0,None),('x10',10.0,None),('x100',100.0,None),('x100+h1',10.0,1.0)]
out = {n: H._G(mk(m,h), ENG, fs=fs) for n,m,h in CFG}
print("f     " + " ".join(f"{n:>10s}" for n,_,_ in CFG))
for f in fs:
    print(f"{f:5.0f} " + " ".join(f"{out[n][f]:10.1f}" for n,_,_ in CFG))
m = {n: H.metrics(mk(mm,h), ENG) for n,mm,h in CFG}
print()
print("name 3000dBA 6000SPL 6000dBA n5925_0 split corr rise")
for n in m: print(f"{n:8s} {m[n]['wot3000'][1]:7.2f} {m[n]['wot6000'][0]:7.2f} {m[n]['wot6000'][1]:7.2f} {m[n]['n5925'][1]:6.2f} {m[n]['split']:5.2f} {m[n]['corr']:+.3f} {m[n]['pull_rise']:5.2f}")

import json, sys, copy
import numpy as np
sys.path.insert(0, '/root/projects/exhaust-sim'); sys.path.insert(0,'/root/projects/exhaust-sim/scratch')
import harness as H
from exhaustsim import sweep
BASE = H.BASE; ENG = sweep.engine_from_dict(BASE['engine'])
def mk(perf=0.0, helm=0.0):
    p = copy.deepcopy(BASE)
    for sec in ('muffler','resonator'):
        for e in p['exhaust'][sec]['topology']['elements']:
            if e['type']=='perforated': e['perf_loss']=perf
            if e['type']=='helmholtz': e['loss']=helm
    return p
print("perf  helm | 3000dBA 6000SPL 6000dBA n5925_0 split  corr   rise  | dBA@1500 2000 3000 4000 4500 5000 6000 7000 8000")
for perf in (0.0, 0.02, 0.05, 0.1, 0.3, 1.0, 3.0):
    for helm in (0.0,):
        m = H.metrics(mk(perf, helm), ENG)
        print(f"{perf:5.2f} {helm:5.2f} | {m['wot3000'][1]:7.2f} {m['wot6000'][0]:7.2f} {m['wot6000'][1]:7.2f} {m['n5925'][1]:6.2f} {m['split']:5.2f} {m['corr']:+.3f} {m['pull_rise']:5.2f} | " + " ".join(f"{m["acc_dba"][r]:6.1f}" for r in (1500,2000,3000,4000,4500,5000,6000,7000,8000)), flush=True)

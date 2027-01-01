import json, sys, copy
sys.path.insert(0, '/root/projects/exhaust-sim')
import harness as H
from exhaustsim import sweep
BASE = H.BASE; ENG = sweep.engine_from_dict(BASE['engine'])
def mk(la):
    p = copy.deepcopy(BASE)
    for k in ('muffler','resonator'):
        for st in p['exhaust'][k].get('stages',[]):
            if 'loss_a' in st: st['loss_a'] = la
        for e in p['exhaust'][k]['topology']['elements']:
            if 'packing' in e: e['packing']['loss_a'] = la
    return p
fs = [50.,75.,100.,125.,150.,175.,200.,225.,250.,300.,350.,400.,500.]
out = {}
for la in (1.38, 3.0, 6.0, 10.0):
    out[la] = H._G(mk(la), ENG, fs=fs)
print("f    " + " ".join(f"{la:9.2f}" for la in out))
for f in fs: print(f"{f:4.0f} " + " ".join(f"{out[la][f]:9.1f}" for la in out))
for la in out:
    m = H.metrics(mk(la), ENG)
    print(f"la={la:5.2f} 3000dBA {m['wot3000'][1]:6.2f} 6000 {m['wot6000'][0]:6.2f}/{m['wot6000'][1]:6.2f} n0 {m['n5925'][1]:5.2f} split {m['split']:4.2f} corr {m['corr']:+.3f} rise {m['pull_rise']:4.2f}")

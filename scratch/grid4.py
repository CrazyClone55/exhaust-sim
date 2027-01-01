import json, sys, copy
sys.path.insert(0, '/root/projects/exhaust-sim')
import harness as H
from exhaustsim import sweep
BASE = H.BASE; ENG = sweep.engine_from_dict(BASE['engine'])
def mk(la, perf, muf=True, res=True):
    p = copy.deepcopy(BASE)
    for k in (('muffler','resonator') if (muf and res) else (('muffler',) if muf else ('resonator',))):
        for e in p['exhaust'][k]['topology']['elements']:
            if 'packing' in e: e['packing']['loss_a'] = la
            if e['type']=='perforated': e['perf_loss'] = perf
    return p
print("la perf | 3000dBA 6000SPL 6000dBA n0_5925 split  corr   rise   idle  combG")
for la,perf in ((6.0,0.0),(6.0,0.3),(6.0,0.6),(3.0,0.3),(4.0,0.5),(8.0,0.6),(1.38,0.3)):
    m = H.metrics(mk(la,perf), ENG)
    print(f"{la:4.1f} {perf:4.2f} | {m['wot3000'][1]:7.2f} {m['wot6000'][0]:7.2f} {m['wot6000'][1]:7.2f} {m['n5925'][1]:6.2f} {m['split']:5.2f} {m['corr']:+.3f} {m['pull_rise']:5.2f} {m['idle'][1]:6.2f}", flush=True)

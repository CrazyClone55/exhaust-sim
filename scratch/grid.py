import json, sys, copy
import numpy as np
sys.path.insert(0, '/root/projects/exhaust-sim'); sys.path.insert(0, '/root/projects/exhaust-sim/scratch')
import harness as H
from exhaustsim import sweep
BASE = H.BASE; ENG = sweep.engine_from_dict(BASE['engine'])
def muf(p): return p['exhaust']['muffler']['topology']['elements']
def res(p): return p['exhaust']['resonator']['topology']['elements']
def mk(helm, mufpack, respack, perf=0.0):
    p = copy.deepcopy(BASE)
    for e in muf(p):
        if e['type']=='helmholtz': e['loss']=helm
        if e['type']=='perforated':
            e['packing']['loss_a']=mufpack
            if perf: e['perf_loss']=perf
    for e in res(p):
        if e['type']=='perforated':
            e['packing']['loss_a']=respack
            if perf: e['perf_loss']=perf
    return p
print(f"{'helm':>5} {'mpk':>5} {'rpk':>5} | 3000dBA 6000SPL 6000dBA split corr rise")
for helm in (0.0, 0.05, 0.1):
    for mp in (1.38, 2.0, 2.8):
        for rp in (1.15, 2.0):
            m = H.metrics(mk(helm, mp, rp), ENG)
            print(f"{helm:5.2f} {mp:5.2f} {rp:5.2f} | {m['wot3000'][1]:7.2f} {m['wot6000'][0]:7.2f} {m['wot6000'][1]:7.2f} {m['split']:5.2f} {m['corr']:+.3f} {m['pull_rise']:5.2f}", flush=True)

import json, sys, copy, math
import numpy as np
sys.path.insert(0, '/root/projects/exhaust-sim'); sys.path.insert(0, '/root/projects/exhaust-sim/scratch')
import harness as H
from exhaustsim import sweep, exterior

BASE = H.BASE
ENG = sweep.engine_from_dict(BASE['engine'])
def muf(p): return p['exhaust']['muffler']['topology']['elements']
def res(p): return p['exhaust']['resonator']['topology']['elements']

def mk(name, **kw):
    p = copy.deepcopy(BASE)
    if 'helm' in kw:
        for e in muf(p):
            if e['type']=='helmholtz': e['loss']=kw['helm']
    if 'perf' in kw:
        for e in muf(p)+res(p):
            if e['type']=='perforated': e['perf_loss']=kw['perf']
    if 'mufpack' in kw:
        for e in muf(p):
            if e['type']=='perforated': e['packing']['loss_a']=kw['mufpack']
    if 'respack' in kw:
        for e in res(p):
            if e['type']=='perforated': e['packing']['loss_a']=kw['respack']
    return p

def comb_delta(p):
    a = [e for e in muf(p) if e['type']=='helmholtz']
    tail = exterior.comb_report([{'x':3.6,'y':-0.1,'z':0.1,'d':60.0,'yaw':0.0}]) if False else None
    return None

rows = []
def run(name, **kw):
    p = mk(name, **kw)
    m = H.metrics(p, ENG)
    rows.append((name, m))
    print(f"{name:26s} 3000 {m['wot3000'][0]:6.1f}/{m['wot3000'][1]:6.1f} 6000 {m['wot6000'][0]:6.1f}/{m['wot6000'][1]:6.1f} "
          f"n0 {m['n5925'][1]:5.1f} split {m['split']:5.2f} corr {m['corr']:+.3f} rise {m['pull_rise']:5.2f} "
          f"G150 {m['G'][150.0]:5.1f} G400 {m['G'][400.0]:5.1f}", flush=True)

run('baseline')
for l in (0.02, 0.05, 0.1, 0.15, 0.2, 0.3):
    run(f'helm={l}', helm=l)
for l in (0.05, 0.2):
    run(f'perf={l}', perf=l)
for a in (2.0, 4.0, 8.0):
    run(f'mufpack={a}', mufpack=a)
for a in (2.0, 4.0, 8.0):
    run(f'respack={a}', respack=a)

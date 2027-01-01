import json, sys, copy
import numpy as np
sys.path.insert(0, '.')
from exhaustsim import sweep, physics as ph, report
from exhaustsim.geometry import OpPoint, build_network, cooling_length
from exhaustsim.network import compute_response
from exhaustsim.source import bank_source

BASE = json.load(open('data/e46m3_stock.json'))
eng = sweep.engine_from_dict(BASE['engine'])

def evalp(p, label):
    def lv(rpm, load, fmax=4000.0):
        r = report.operating_point(p, eng, rpm, load, fmax=fmax)
        return r['spl_db'], r['spl_dba']
    s3, d3 = lv(3000, 1.0)
    s6, d6 = lv(6000, 1.0)
    s0, d0 = lv(5925, 0.0)
    s1, d1 = lv(5925, 1.0)
    rpms = np.array([1500.,2000.,3000.,4000.,4500.,5000.,5925.,6000.,7000.,8000.])
    dba = np.array([lv(r,1.0)[1] for r in rpms])
    corr = float(np.corrcoef(rpms, dba)[0,1])
    # |G| at 150 Hz for 3000 WOT op
    src = bank_source(eng, 3000., 1.0)
    sim = p['sim']
    op = OpPoint(rpm=3000., load=1.0, mdot_bank=src['mdot_bank'], T_port=src['T_port'],
                 T_amb=sim.get('T_amb_K', ph.T_AMB),
                 L_cool=cooling_length(sim, src['mdot_bank']),
                 wall_frac=float(sim.get('T_wall_frac',0.0)))
    fr = np.array([150.0])
    net, sn, tl, meta = build_network(p, op, mode='sym')
    H = compute_response(net, fr, sn, tl, grounded=meta.get('grounded'), sim=sim)
    G150 = float(abs(H.mean(axis=1).sum(axis=1)[0]))
    print(f"{label:22s} | 3000 {s3:6.1f}/{d3:6.1f} | 6000 {s6:6.1f}/{d6:6.1f} | split {d1-d0:5.2f} | corr {corr:+.3f} | |G150| {G150:8.3g}")

def mod(mutator):
    p = copy.deepcopy(BASE)
    mutator(p)
    return p

def res_elem(p, i=0):
    return p['exhaust']['resonator']['topology']['elements'][i]
def muf_elems(p):
    return p['exhaust']['muffler']['topology']['elements']

# baseline
evalp(BASE, "baseline")

# ablation: no helmholtz
def no_helm(p):
    muf_elems(p)[:] = [e for e in muf_elems(p) if e['type']!='helmholtz']
evalp(mod(no_helm), "no_helmholtz")

# ablation: zero packing on muffler perf
def muf_nopack(p):
    for e in muf_elems(p):
        if e['type']=='perforated': e['packing']['loss_a']=0.0
evalp(mod(muf_nopack), "muf_pack=0")

def res_nopack(p):
    for e in res_elem(p) and [res_elem(p)]:
        e['packing']['loss_a']=0.0
evalp(mod(res_nopack), "res_pack=0")

def both_nopack(p):
    for e in muf_elems(p):
        if e['type']=='perforated': e['packing']['loss_a']=0.0
    res_elem(p)['packing']['loss_a']=0.0
evalp(mod(both_nopack), "all_pack=0")

# helmholtz loss sweep
for lv_ in (0.02,0.05,0.1,0.2,0.5):
    def f(p, lv_=lv_):
        for e in muf_elems(p):
            if e['type']=='helmholtz': e['loss']=lv_
    evalp(mod(f), f"helm loss={lv_}")

# perforate loss sweep (both perf elements)
for ls_ in (0.02,0.05,0.1,0.2,0.5):
    def f(p, ls_=ls_):
        for e in muf_elems(p)+[res_elem(p)]:
            if e['type']=='perforated': e['perf_loss']=ls_
    evalp(mod(f), f"perf loss={ls_}")

# packing scale sweep on muffler perforated
for la in (2.0, 4.0, 8.0, 16.0):
    def f(p, la=la):
        for e in muf_elems(p):
            if e['type']=='perforated': e['packing']['loss_a']=la
    evalp(mod(f), f"muf pack={la}")

# only muffler perforated packing and helmholtz
for lh, lp in ((0.1, 0.0), (0.2, 0.0), (0.1, 0.1), (0.2,0.2)):
    def f(p, lh=lh, lp=lp):
        for e in muf_elems(p):
            if e['type']=='helmholtz': e['loss']=lh
            if e['type']=='perforated': e['perf_loss']=lp
    evalp(mod(f), f"helm={lh} perf={lp}")

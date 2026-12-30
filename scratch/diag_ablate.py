#!/usr/bin/env python3
"""Ablation: which element kills the anti-symmetric (n3/n9/n15) transfer at low f?"""
import json, sys, copy
import numpy as np
sys.path.insert(0, '/root/projects/exhaust-sim-shape')
from exhaustsim import physics as ph
from exhaustsim.source import bank_source
from exhaustsim.sweep import engine_from_dict
from exhaustsim.geometry import OpPoint, build_network, cooling_length
from exhaustsim.network import compute_response

BASE = json.loads(open('/root/projects/exhaust-sim-shape/data/e46m3_stock.json').read())
eng = engine_from_dict(BASE['engine'])
RPM, LOAD = 749.3, 1.0
src = bank_source(eng, RPM, LOAD)
T_amb = BASE.get('sim', {}).get('T_amb_K', ph.T_AMB)

def transfer(P, f, mode):
    sim = P.get('sim', {})
    op = OpPoint(rpm=RPM, load=LOAD, mdot_bank=src['mdot_bank'], T_port=src['T_port'], T_amb=T_amb,
                 L_cool=cooling_length(sim, src['mdot_bank']), wall_frac=float(sim.get('T_wall_frac', 0.0)))
    net, sn, tails, meta = build_network(P, op, mode=mode)
    H = compute_response(net, np.array([f]), sn, tails, grounded=meta['grounded'])
    signs = np.ones(len(tails)) if mode == 'sym' else np.array([t['side'] for t in tails], float)
    return (H[0, 0, :] * signs).sum()

def show(name, P):
    out = []
    for f in (18.7, 37.5, 56.2, 93.7):
        gs, ga = transfer(P, f, 'sym'), transfer(P, f, 'anti')
        out.append((f, 20 * np.log10(abs(gs) + 1e-300), 20 * np.log10(abs(ga) + 1e-300)))
    print('%-22s ' % name + '  '.join('%5.1f: s%+6.1f a%+6.1f (d%+6.1f)' % (f, s, a, a - s) for f, s, a in out))

show('base', BASE)
P = copy.deepcopy(BASE); P['exhaust']['hpipe']['enabled'] = False; show('no hpipe', P)
P = copy.deepcopy(BASE); P['exhaust']['muffler']['enabled'] = False; show('no muffler', P)
P = copy.deepcopy(BASE); P['exhaust']['resonator']['enabled'] = False; show('no resonator', P)
P = copy.deepcopy(BASE); P['exhaust']['cat']['enabled'] = False; show('no cat', P)
P = copy.deepcopy(BASE); P['exhaust']['hpipe']['enabled'] = False; P['exhaust']['muffler']['enabled'] = False; show('no hpipe+no muf', P)
P = copy.deepcopy(BASE); P['exhaust']['muffler']['enabled'] = False; P['exhaust']['resonator']['enabled'] = False; P['exhaust']['cat']['enabled'] = False; show('only pipes', P)

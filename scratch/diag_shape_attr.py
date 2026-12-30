#!/usr/bin/env python3
"""Attribute the low-frequency non-firing 3-multiple deficit (n3/n9/n15).

Splits the model transfer |G(n)| at 749.3 rpm into
  source |U_n|  x  mode weight  x  network (|p_tail/U|)  x  radiation |tail_fac|  x  bank-sum phasor
for the symmetric (n=6,12) and antisymmetric (n=3,9,15) modes.
"""
import json, sys, math
import numpy as np
sys.path.insert(0, '/root/projects/exhaust-sim-shape')
from exhaustsim import physics as ph
from exhaustsim.source import bank_source
from exhaustsim.sweep import engine_from_dict, _frame_transfer_single
from exhaustsim.geometry import OpPoint, build_network, cooling_length
from exhaustsim.network import compute_response

P = json.loads(open('/root/projects/exhaust-sim-shape/data/e46m3_stock.json').read())
eng = engine_from_dict(P['engine'])
RPM = float(sys.argv[1]) if len(sys.argv) > 1 else 749.3
LOAD = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
NMAX = 24

src = bank_source(eng, RPM, LOAD)
U = src['U_single']; tdc = src['tdc_deg']
print('mdot_bank', src['mdot_bank'], 'T_port', src['T_port'], 'tdc', tdc)
fcyc = RPM / 120.0
ns = np.arange(1, NMAX + 1)
freqs = ns * fcyc
sim = P.get('sim', {})
T_amb = sim.get('T_amb_K', ph.T_AMB)
L_cool = cooling_length(sim, src['mdot_bank'])
op = OpPoint(rpm=RPM, load=LOAD, mdot_bank=src['mdot_bank'], T_port=src['T_port'],
             T_amb=T_amb, L_cool=L_cool, wall_frac=float(sim.get('T_wall_frac', 0.0)))
phasor = np.exp(-1j * 2 * np.pi * np.outer(ns, tdc) / 720.0)
if src.get('cyl_amp') is not None:
    phasor = phasor * np.asarray(src['cyl_amp'], float)[None, :]

e = np.exp(-1j * ns * np.pi / 3.0)
w_sym = 0.5 * (1 + e); w_anti = 0.5 * (1 - e)

res = {}
for mode in ('sym', 'anti'):
    net, src_nodes, tails, meta = build_network(P, op, mode=mode)
    H = compute_response(net, freqs, src_nodes, tails, grounded=meta['grounded'])
    Ht = np.einsum('fit,fi->ft', H, phasor)   # (nf, ntail): per unit U, after source sum
    signs = np.ones(len(tails)) if mode == 'sym' else np.array([t['side'] for t in tails], float)
    G = (Ht * signs).sum(axis=1)
    # components: mean |p_tail per unit U| and radiation factor
    nrad = [t for t in tails if t.get('rad', True)]
    # print tails
    if mode == 'sym':
        print('\ntails:')
        for t in tails:
            print('  node %s diam %.3f r %.3f side %+d rad %s' % (net.node_names[t['node']], t['diam'], t['r'], t['side'], t.get('rad', True)))
    res[mode] = dict(G=G, Ht=Ht, tails=tails, net=net)
    print('\nmode', mode, 'grounded', meta['grounded'])

out = _frame_transfer_single(P, eng, RPM, LOAD, NMAX)
print('\n  n   f_hz   Urel   |G_sym|  |G_anti|  |Gtot|  tot-n6  Urel-dB   Gsym-n6  Ganti-n6  w_sym  w_anti')
i6 = 5
for i, n in enumerate(ns):
    db = lambda x: 20 * np.log10(max(abs(x), 1e-30))
    gtot = out[n]
    print('%3d %6.1f  %+6.1f  %+7.1f  %+7.1f  %+7.1f  %+6.1f  %+7.1f  %+8.1f  %+8.1f  %5.2f  %5.2f' % (
        n, freqs[i], db(U[n] / U[6]), db(res['sym']['G'][i] ), db(res['anti']['G'][i]), db(gtot / out[6]),
        db(gtot / out[6]), db(U[n] / U[6]), db(res['sym']['G'][i] / res['sym']['G'][i6]),
        db(res['anti']['G'][i] / res['sym']['G'][i6]), abs(w_sym[i]), abs(w_anti[i])))

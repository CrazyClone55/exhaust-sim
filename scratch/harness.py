"""Anchor metrics harness for the 150 Hz cluster."""
import json, sys, copy, time
import numpy as np
sys.path.insert(0, '/root/projects/exhaust-sim')
from exhaustsim import audio, sweep, physics as ph
from exhaustsim.geometry import OpPoint, build_network, cooling_length
from exhaustsim.network import compute_response
from exhaustsim.source import bank_source

ROOT = '/root/projects/exhaust-sim'
BASE = json.load(open(ROOT + '/data/e46m3_stock.json'))
P_REF = 2e-5
FMAX = 4000.0
ACC_RPMS = [1500., 2000., 3000., 4000., 4500., 5000., 5925., 6000., 7000., 8000.]

def _levels(p, eng, rpm, load):
    fc = rpm / 120.0
    nmax = max(1, int(FMAX / fc))
    A = sweep._frame_transfer(p, eng, rpm, load, nmax, {})
    a = A[1:]
    f = np.arange(1, len(a) + 1) * fc
    p2 = np.abs(a) ** 2 / 2.0
    spl = 10*np.log10(max(p2.sum(), 1e-300)/P_REF**2)
    dba = 10*np.log10(max((p2*10**(audio.a_weight(f)/10)).sum(), 1e-300)/P_REF**2)
    return float(spl), float(dba)

def _G(p, eng, rpm=3000., load=1.0, fs=(100., 150., 200., 250., 300., 400.)):
    src = bank_source(eng, rpm, load)
    sim = p['sim']
    op = OpPoint(rpm=rpm, load=load, mdot_bank=src['mdot_bank'], T_port=src['T_port'],
                 T_amb=sim.get('T_amb_K', ph.T_AMB),
                 L_cool=cooling_length(sim, src['mdot_bank']),
                 wall_frac=float(sim.get('T_wall_frac', 0.0)))
    net, sn, tl, meta = build_network(p, op, mode='sym')
    fr = np.array(fs)
    H = compute_response(net, fr, sn, tl, grounded=meta.get('grounded'), sim=sim)
    G = H.mean(axis=1).sum(axis=1)
    return {float(f): 20*np.log10(abs(g)+1e-30) for f, g in zip(fs, G)}

def metrics(p, eng=None, full=False):
    eng = eng or sweep.engine_from_dict(p['engine'])
    t0 = time.time()
    d = {}
    d['wot3000'] = _levels(p, eng, 3000., 1.0)
    d['wot6000'] = _levels(p, eng, 6000., 1.0)
    d['wot8000'] = _levels(p, eng, 8000., 1.0)
    d['idle'] = _levels(p, eng, 870., 0.0)
    d['n5925'] = _levels(p, eng, 5925., 0.0)
    d['w5925'] = _levels(p, eng, 5925., 1.0)
    d['split'] = d['w5925'][1] - d['n5925'][1]
    dba = np.array([_levels(p, eng, r, 1.0)[1] for r in ACC_RPMS])
    d['corr'] = float(np.corrcoef(np.array(ACC_RPMS), dba)[0, 1])
    d['acc_dba'] = dict(zip([int(r) for r in ACC_RPMS], dba.round(2).tolist()))
    # pull rise proxy: mean dBA power over 1500-2000 vs 4000-4300 rpm
    lo = [_levels(p, eng, float(r), 1.0)[1] for r in (1500, 1600, 1700, 1800, 1900, 2000)]
    hi = [_levels(p, eng, float(r), 1.0)[1] for r in (4000, 4100, 4200, 4300)]
    d['pull_lo'] = 10*np.log10(np.mean(10**(np.array(lo)/10)))
    d['pull_hi'] = 10*np.log10(np.mean(10**(np.array(hi)/10)))
    d['pull_rise'] = d['pull_hi'] - d['pull_lo']
    d['G'] = _G(p, eng)
    if full:
        d['wot_curve'] = {int(r): _levels(p, eng, float(r), 1.0) for r in range(1500, 8001, 500)}
    d['sec'] = round(time.time()-t0, 1)
    return d

if __name__ == '__main__':
    m = metrics(BASE, full=True)
    print(json.dumps(m, indent=1, default=str))

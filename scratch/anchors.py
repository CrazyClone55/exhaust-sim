import json, sys, time
import numpy as np
sys.path.insert(0, '/root/projects/exhaust-sim-el1')
from exhaustsim import audio, sweep, report

P_REF = 2e-5
FMAX = 4000.0


def levels(p, eng, rpm, load, fmax=FMAX):
    fc = rpm / 120.0
    nmax = max(1, int(fmax / fc))
    A = sweep._frame_transfer(p, eng, rpm, load, nmax, {})
    a = A[1:]
    f = np.arange(1, len(a) + 1) * fc
    p2 = np.abs(a) ** 2 / 2.0
    spl = 10.0 * np.log10(max(p2.sum(), 1e-300) / P_REF ** 2)
    dba = 10.0 * np.log10(max((p2 * 10.0 ** (audio.a_weight(f) / 10.0)).sum(), 1e-300) / P_REF ** 2)
    return float(spl), float(dba)


def run(sm, sf='clip'):
    p = json.load(open('/root/projects/exhaust-sim-el1/data/e46m3_stock.json'))
    d = dict(p['engine']); d['source_model'] = sm; d['source_flow'] = sf
    p2 = dict(p); p2['engine'] = d
    eng = sweep.engine_from_dict(d)
    out = {}
    for rpm, load in [(870., 0.), (749.3, 1.0), (683.7, 0.75), (3000., 1.0), (6000., 1.0), (5925., 0.), (5925., 1.0)]:
        t = time.time()
        out[(rpm, load)] = levels(p2, eng, rpm, load) + (time.time() - t,)
    return out


if __name__ == '__main__':
    for sm in ('cylinder0d', 'legacy'):
        o = run(sm)
        for k, v in o.items():
            print('%-11s %7.1f %4.2f  %7.2f %7.2f  (%.2fs)' % (sm, k[0], k[1], v[0], v[1], v[2]))
        print('%-11s split(5925) %.2f dB' % (sm, o[(5925., 1.0)][1] - o[(5925., 0.)][1]))

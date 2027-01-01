import json, sys
import numpy as np
sys.path.insert(0, '/root/projects/exhaust-sim')
from exhaustsim import audio, sweep
p = json.load(open('/root/projects/exhaust-sim/data/e46m3_stock.json'))
eng = sweep.engine_from_dict(p['engine'])
P_REF=2e-5
for rpm in (1500., 2000., 3000., 4000., 4500., 5000., 6000., 7000., 8000.):
    fc = rpm/120.0; nmax = int(4000/fc)
    A = sweep._frame_transfer(p, eng, rpm, 1.0, nmax, {})
    a = A[1:]; f = np.arange(1,len(a)+1)*fc
    p2 = np.abs(a)**2/2
    aw = 10**(audio.a_weight(f)/10)
    spl = 10*np.log10(np.maximum(p2,1e-300)/P_REF**2)
    dba = 10*np.log10(np.maximum(p2*aw,1e-300)/P_REF**2)
    tot_s = 10*np.log10(p2.sum()/P_REF**2); tot_d = 10*np.log10((p2*aw).sum()/P_REF**2)
    j = np.argsort(-dba)[:4]
    print(f"{rpm:5.0f}: tot {tot_s:6.1f}/{tot_d:6.1f} | " + " ; ".join(f"n{int(k)+1}@{f[k]:.0f}Hz {spl[k]:.1f}/{dba[k]:.1f}" for k in j))

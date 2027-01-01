import json, sys
import numpy as np
sys.path.insert(0, '/root/projects/exhaust-sim')
import harness as H
from exhaustsim import sweep, audio
BASE = H.BASE; ENG = sweep.engine_from_dict(BASE['engine'])
MEAS_100 = {3: 87.58, 6: 109.91, 9: 89.97, 12: 98.13, 15: 91.57, 18: 96.67, 21: 94.63, 24: 95.84}
MEAS_75  = {3: 88.23, 6: 98.03, 9: 84.86, 12: 99.31, 15: 88.87, 18: 100.88}
rpm = 749.3; fc = rpm/120.0
A = sweep._frame_transfer(BASE, ENG, rpm, 1.0, 24, {})
a = A[1:]
for k in sorted(MEAS_100):
    spl = 20*np.log10(abs(a[k-1])/2e-5 + 1e-30)
    print(f"n{k:2d} f={k*fc:6.1f} Hz  model {spl:6.1f}  meas {MEAS_100[k]:6.1f}  diff {spl-MEAS_100[k]:+5.1f}")
print('--- 75% ---')
A = sweep._frame_transfer(BASE, ENG, 683.7, 0.75, 24, {})
a = A[1:]
fc = 683.7/120.0
for k in sorted(MEAS_75):
    spl = 20*np.log10(abs(a[k-1])/2e-5 + 1e-30)
    print(f"n{k:2d} f={k*fc:6.1f} Hz  model {spl:6.1f}  meas {MEAS_75[k]:6.1f}  diff {spl-MEAS_75[k]:+5.1f}")

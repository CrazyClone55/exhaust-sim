import sys, json
import numpy as np
sys.path.insert(0,'.')
from exhaustsim import sweep, report
p = json.load(open('data/e46m3_stock.json'))
p2 = json.loads(json.dumps(p)); p2['engine']['firing_dispersion_deg']=2.0; p2['engine']['firing_dispersion_amp']=0.9
eng = sweep.engine_from_dict(p2['engine'])
fc, nmax, g = report.harmonics(p2, eng, 749.3, 1.0, fmax=4000.0)
DB = lambda x: 20*np.log10(abs(x)+1e-30)
MEAS = {3:87.58, 6:109.91, 9:89.97, 12:98.13, 15:91.57, 18:96.67, 21:94.63, 24:95.84}
print(" k   f     model   meas    diff   model-rel  meas-rel")
for k in (3,6,9,12,15,18,21,24):
    m = DB(g[k]); print(f"{k:2d} {k*fc:6.1f} {m:7.1f} {MEAS[k]:7.1f} {m-MEAS[k]:+6.1f}   {m-DB(g[6]):+7.1f}  {MEAS[k]-MEAS[6]:+7.1f}")
ks=[3,9,15,21]
model=np.array([DB(g[k])-DB(g[6]) for k in ks]); meas=np.array([MEAS[k]-MEAS[6] for k in ks])
print("1.5x rms", float(np.sqrt(np.mean((model-meas)**2))))

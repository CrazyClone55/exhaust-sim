"""Phase-2 numerical exploration: half-order fraction vs deterministic
per-cylinder phase/amplitude dispersion at the two SwRI load points, and the
amplitude-CV needed to reach the measured fractions analytically."""
import json, math, copy
import numpy as np
from exhaustsim import report
from exhaustsim.sweep import engine_from_dict

base = json.load(open('data/e46m3_stock.json'))

def frac_at(deg=0.0, amp=0.0, rpm=749.3, load=1.0, kmax=24):
    p = copy.deepcopy(base)
    p['engine']['firing_dispersion_deg'] = deg
    p['engine']['firing_dispersion_amp'] = amp
    eng = engine_from_dict(p['engine'])
    fc, nmax, g = report.harmonics(p, eng, rpm, load, fmax=4500.0)
    db = 20*np.log10(np.maximum(np.abs(np.asarray(g)[1:min(nmax,kmax)])/math.sqrt(2),1e-12)/2e-5)
    db = np.maximum(db, -200.0)
    k = np.arange(1, len(db)+1); m = k % 3 != 0
    return 100*np.sum(10**(db[m]/10))/np.sum(10**(db/10)), db

print('deg   frac100  frac75   firing100 firing75  max100 max75')
for deg in (0,1,2,4,6.5,8,10,11.1,12):
    f100,d100=frac_at(deg=deg,rpm=749.3,load=1.0)
    f75,d75=frac_at(deg=deg,rpm=683.7,load=0.75)
    print(f'{deg:4.1f} {f100:7.1f} {f75:8.1f}  {d100[5]:8.1f} {d75[5]:8.1f}  {d100.max():5.1f} {d75.max():5.1f}')
print('\namp   frac100  frac75')
for amp in (0.0,0.02,0.05,0.1,0.3,0.5,1.0,2.0):
    f100,_=frac_at(amp=amp,rpm=749.3,load=1.0)
    f75,_=frac_at(amp=amp,rpm=683.7,load=0.75)
    print(f'{amp:4.2f} {f100:7.2f} {f75:8.2f}')
print('\nanalytic equal-3-cylinder amplitude CV needed for a fraction f:')
for f in (0.273,0.54):
    # 2V/(M^2+2V)=f -> V/M^2 = f/(2(1-f)); CV = sqrt(V)/M
    cv=math.sqrt(f/(2*(1-f)))
    print(f'  fraction {100*f:.1f}% -> CV {100*cv:.1f}%')

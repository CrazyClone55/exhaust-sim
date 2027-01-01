"""Sensitivity of the 3000 rpm (150 Hz) level and the lf gates to a150 / a37."""
import json, sys
import numpy as np
sys.path.insert(0, "/root/projects/exhaust-sim/scratch")
import harness as H
import exhaustsim.physics as ph
from exhaustsim import sweep, audio

FULL = json.load(open('/root/projects/exhaust-sim/data/e46m3_stock.json'))

def wot_dba(p, rpm):
    eng = sweep.engine_from_dict(p['engine'])
    fc = rpm/120.0; nmax = int(4000.0/fc)
    A = sweep._frame_transfer(p, eng, rpm, 1.0, nmax, {})
    a = A[1:]; f = np.arange(1, len(a)+1)*fc
    p2 = np.abs(a)**2/2.0
    spl = 10*np.log10(p2.sum()/2e-5**2)
    dba = 10*np.log10((p2*10**(audio.a_weight(f)/10)).sum()/2e-5**2)
    return float(spl), float(dba)

orig = ph.packing_attenuation

def mk(a150, p_lo=1.15, fk=150.0):
    """alpha(150) = a150 scaled from loss_a; below fk exponent p_lo, above DB."""
    def law(f, loss_a, loss_p=1.5, f_knee=0.0, p_hi=0.405):
        f = np.asarray(f, float)
        s = loss_a/1.38          # per-preset scale of the fitted amplitude
        a = a150*s
        lo = a*(f/fk)**p_lo
        hi = a*(f/fk)**0.405
        return np.where(f < fk, lo, hi)
    return law

print("a150  a37   slope  leg   n6    rms   3000dBA  6000SPL/dBA  spl3000")
for a150 in (0.40, 0.49, 0.55, 0.60, 0.643):
    for fk, p_lo in ((150.0, 1.15),):
        ph.packing_attenuation = mk(a150, p_lo, fk)
        m = H.metrics(H.STOCK)
        a37 = float(ph.packing_attenuation(37.5, 1.38))
        s3, d3 = wot_dba(FULL, 3000.0)
        s6, d6 = wot_dba(FULL, 6000.0)
        print(f"{a150:5.3f} {a37:5.3f} {m['slope']:5.2f} {m['slope_leg']:5.2f} {m['n6']:5.2f} "
              f"{m['rms']:5.2f}  {d3:7.2f}  {s6:6.2f}/{d6:5.2f} {s3:7.2f}")
ph.packing_attenuation = orig

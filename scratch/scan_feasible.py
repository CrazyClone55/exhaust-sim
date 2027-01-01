"""Feasibility map: (knee, p_lo) piecewise power law vs the lf-shape gates."""
import sys
import numpy as np
sys.path.insert(0, "/root/projects/exhaust-sim/scratch")
import harness as H
import exhaustsim.physics as ph

P_HI = 0.405
orig = ph.packing_attenuation

def mk(fk, p_lo):
    def law(f, loss_a, loss_p=1.5, f_knee=0.0, p_hi=P_HI):
        f = np.asarray(f, float)
        return np.where(f < fk, loss_a*(fk/1000.0)**P_HI*(f/fk)**p_lo,
                        loss_a*(f/1000.0)**P_HI)
    return law

print("fk   p_lo  a37   a150  slope(10.5-14) leg(5-9.5) n6    rms<=6  ok")
for fk in (70., 80., 90., 100., 120., 150., 200., 250., 300.):
    for p_lo in (0.7, 0.8, 0.9, 1.0, 1.1, 1.2):
        ph.packing_attenuation = mk(fk, p_lo)
        m = H.metrics(H.STOCK)
        a37 = float(ph.packing_attenuation(37.5, 1.38))
        a150 = float(ph.packing_attenuation(150.0, 1.38))
        ok = (10.5 < m['slope'] < 14.0) and (5.0 < m['slope_leg'] < 9.5) and (m['rms'] <= 6.0)
        print(f"{fk:4.0f} {p_lo:4.1f} {a37:5.3f} {a150:5.3f} {m['slope']:6.2f}       "
              f"{m['slope_leg']:5.2f}     {m['n6']:5.2f}  {m['rms']:5.2f}  {'*' if ok else ''}")
ph.packing_attenuation = orig

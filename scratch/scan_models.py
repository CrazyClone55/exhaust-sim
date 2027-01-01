"""Compare candidate two-regime laws on the measured 1.5x series line by line."""
import copy, sys
import numpy as np
sys.path.insert(0, "/root/projects/exhaust-sim/scratch")
import harness as H
import exhaustsim.physics as ph

P_HI = 0.405
orig = ph.packing_attenuation
MEAS = np.array([-22.33, -19.94, -18.34, -15.28])

def mk(fk, p_lo):
    def law(f, loss_a, loss_p=1.5, f_knee=0.0, p_hi=P_HI):
        f = np.asarray(f, float)
        lo = loss_a * (fk/1000.0)**P_HI * (f/fk)**p_lo
        return np.where(f < fk, lo, loss_a*(f/1000.0)**P_HI)
    return law

print("meas                      ", np.round(MEAS, 2))
for fk, p_lo in [(150, 1.15), (150, 1.0), (120, 1.15), (100, 1.15), (80, 1.15),
                 (150, 1.3), (75, 1.15)]:
    ph.packing_attenuation = mk(fk, p_lo)
    m = H.metrics(H.STOCK)
    a37 = float(ph.packing_attenuation(37.5, 1.38))
    print(f"fk={fk:4.0f} p={p_lo:4.2f} a37={a37:.3f} prom={m['prom']:5.2f} slope={m['slope']:5.2f} "
          f"n6={m['n6']:6.2f} leg={m['slope_leg']:5.2f} rms={m['rms']:5.2f} "
          f"model={np.round(m['model'],2)}")
ph.packing_attenuation = orig

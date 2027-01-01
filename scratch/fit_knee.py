"""1-D fit of the knee: J(f_k) = rms of the measured SwRI 1.5x series (749.3 rpm)."""
import sys
import numpy as np
sys.path.insert(0, "/root/projects/exhaust-sim/scratch")
import harness as H
import exhaustsim.physics as ph

exec(open('/root/projects/exhaust-sim/scratch/scan_layer_law.py').read().split("_grid =")[0])
_grid = np.geomspace(8.0, 400.0, 60)
_sh = _alpha_exact(_grid)
_sh = _sh/float(np.interp(150.0, _grid, _sh))     # normalise at 150 Hz (stable)
def S(f):
    return np.interp(np.asarray(f, float), _grid, _sh)

P_HI = 0.405
orig = ph.packing_attenuation
def mk(knee):
    def law(f, loss_a, loss_p=1.5, f_knee=0.0, p_hi=P_HI):
        f = np.asarray(f, float)
        ak = loss_a*(knee/1000.0)**P_HI
        return np.where(f < knee, ak*S(f)/S(knee), loss_a*(f/1000.0)**P_HI)
    return law

print("f_k   a37   slope  leg   n6    J_rms")
for knee in (40., 50., 60., 70., 80., 85., 90., 95., 100., 110., 120., 150.):
    ph.packing_attenuation = mk(knee)
    m = H.metrics(H.STOCK)
    a37 = float(ph.packing_attenuation(37.5, 1.38))
    print(f"{knee:4.0f} {a37:5.3f} {m['slope']:5.2f} {m['slope_leg']:5.2f} {m['n6']:5.2f} {m['rms']:5.2f}")
ph.packing_attenuation = orig

"""Closed-form lumped-layer law: scan the knee against the lf-shape gates."""
import sys
import numpy as np
sys.path.insert(0, "/root/projects/exhaust-sim/scratch")
import harness as H
import exhaustsim.physics as ph

P_HI = 0.405
X1K = 1.85

def im_nd(X):
    Nr = 1.0 + 0.0571*X**-0.754; Ni = -0.087*X**-0.732
    Dr = 1.0 + 0.0978*X**-0.700; Di = -0.189*X**-0.595
    return (Ni*Dr - Nr*Di)/(Dr*Dr + Di*Di)

def shape(f):
    f = np.asarray(f, float)
    y = im_nd(X1K*f/1000.0)
    x = (1.0 - np.sqrt(np.maximum(1.0 - 4.0*y*y, 0.0)))/(2.0*y)
    return x*f

orig = ph.packing_attenuation
def mk(knee):
    sk = float(shape(knee))
    def law(f, loss_a, loss_p=1.5, f_knee=0.0, p_hi=P_HI):
        f = np.asarray(f, float)
        ak = loss_a*(knee/1000.0)**P_HI
        return np.where(f < knee, ak*shape(f)/sk, loss_a*(f/1000.0)**P_HI)
    return law

print("shape ratios at 150: a37/a150=%.4f" % (float(shape(37.5))/float(shape(150.0))))
print("f_k   a37   a150  slope  leg   n6    J_rms")
for knee in (70., 80., 85., 90., 95., 100., 110., 120., 150.):
    ph.packing_attenuation = mk(knee)
    m = H.metrics(H.STOCK)
    a37 = float(ph.packing_attenuation(37.5, 1.38))
    a150 = float(ph.packing_attenuation(150.0, 1.38))
    print(f"{knee:4.0f} {a37:5.3f} {a150:5.3f} {m['slope']:5.2f} {m['slope_leg']:5.2f} {m['n6']:5.2f} {m['rms']:5.2f}")
ph.packing_attenuation = orig

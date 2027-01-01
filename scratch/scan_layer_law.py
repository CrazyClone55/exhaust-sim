"""Evaluate the pure layer-impedance law and the knee variants on all gates."""
import json, sys
import numpy as np
sys.path.insert(0, "/root/projects/exhaust-sim/scratch")
import harness as H
import exhaustsim.physics as ph
from exhaustsim import sweep, audio

# exact lumped sleeve match shape (muffler geometry, T=920 K, Rf=208 Pa s/m^2)
RHO, C = 0.384, 597.0
D_CORE, L = 0.057, 0.336
AP = np.pi*D_CORE*L
SCAV = np.pi*0.138**2/4
T_LAY = SCAV/(np.pi*D_CORE)
Z0 = RHO*C/SCAV
RF = 208.0

def _zs(f):
    w = 2*np.pi*f; X = RHO*f/RF
    Zc = RHO*C*(1+0.0571*X**-0.754-1j*0.087*X**-0.732)
    kc = (w/C)*(1+0.0978*X**-0.700-1j*0.189*X**-0.595)
    return -1j*Zc/np.tan(kc*T_LAY)

def _alpha_exact(f):
    out = []
    for ff in np.atleast_1d(f):
        target = _zs(ff).real/AP
        lo, hi = 1e-7, 3.0
        for _ in range(80):
            mid = 0.5*(lo+hi)
            k = 2*np.pi*ff/C - 1j*mid
            if (-1j*Z0/np.tan(k*L)).real < target: lo = mid
            else: hi = mid
        out.append(0.5*(lo+hi))
    return np.array(out)

_grid = np.geomspace(8.0, 1500.0, 60)
_shape = _alpha_exact(_grid); _shape /= float(_alpha_exact(np.array([1000.0]))[0])
print("layer shape: a37/a150=%.3f a37/a100=%.3f a150=%.4f a300=%.4f a2000=%.4f" % (
    np.interp(37.5, _grid, _shape)/np.interp(150., _grid, _shape),
    np.interp(37.5, _grid, _shape)/np.interp(100., _grid, _shape),
    np.interp(150., _grid, _shape), np.interp(300., _grid, _shape),
    np.interp(2000., _grid, _shape)))

P_HI = 0.405
def S(f):
    return np.interp(np.asarray(f, float), _grid, _shape)

orig = ph.packing_attenuation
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

def mk_layer(knee):
    def law(f, loss_a, loss_p=1.5, f_knee=0.0, p_hi=P_HI):
        f = np.asarray(f, float)
        ak = loss_a*(knee/1000.0)**P_HI
        lo = ak*S(f)/S(knee)
        return np.where(f < knee, lo, loss_a*(f/1000.0)**P_HI)
    return law

print("\nlaw                  a37   a150  slope  leg   n6    rms  3000dBA 6000SPL/dBA")
print("DB (current)        0.371 0.643  9.48  3.78  36.43 6.52  %s" % (
    "%.2f/%.2f" % wot_dba(FULL, 6000.0)))
print("DB 3000 dBA          %s" % (wot_dba(FULL, 3000.0),))

for knee in (1000.0, 200.0, 150.0, 130.0, 120.0, 100.0, 90.0):
    ph.packing_attenuation = mk_layer(knee)
    m = H.metrics(H.STOCK)
    a37 = float(ph.packing_attenuation(37.5, 1.38))
    a150 = float(ph.packing_attenuation(150.0, 1.38))
    s3, d3 = wot_dba(FULL, 3000.0)
    s6, d6 = wot_dba(FULL, 6000.0)
    print("layer knee=%6.0f   %.3f %.3f %5.2f %5.2f %5.2f %5.2f  %5.2f  %5.2f/%.2f" % (
        knee, a37, a150, m['slope'], m['slope_leg'], m['n6'], m['rms'], d3, s6, d6))
ph.packing_attenuation = orig

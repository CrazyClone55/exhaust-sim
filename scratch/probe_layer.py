"""Probe: DB finite-thickness rigid-backed layer impedance vs model cavity stub."""
import numpy as np

rho, c = 0.384, 597.0     # exhaust gas at 920 K
d_core, L = 0.057, 0.336  # muffler packed sleeve geometry
A_p = np.pi * d_core * L
S_cav = np.pi * 0.138 ** 2 / 4.0
t = S_cav / (np.pi * d_core)     # equivalent slab thickness = A_ann/perimeter

def zc_kc(f, Rf, rho=rho, c=c):
    w = 2*np.pi*np.asarray(f, float)
    X = rho*np.asarray(f, float)/Rf
    Zc = rho*c*(1 + 0.0571*X**-0.754 - 1j*0.087*X**-0.732)
    kc = (w/c)*(1 + 0.0978*X**-0.700 - 1j*0.189*X**-0.595)
    return Zc, kc, X

def alpha_db(f, Rf):
    _, kc, _ = zc_kc(f, Rf)
    return -kc.imag

def Z_layer(f, Rf, t=t):
    Zc, kc, X = zc_kc(f, Rf)
    return -1j*Zc/np.tan(kc*t)      # specific impedance, Pa s/m

def Z_stub(f, alpha, c=c, rho=rho, S=S_cav, L=L):
    w = 2*np.pi*np.asarray(f, float)
    k = w/c - 1j*alpha
    return -1j*(rho*c/S)/np.tan(k*L)   # Pa s/m^3

def alpha_equiv(f, Rf, t=t):
    """alpha such that Re(Z_stub) matches Re(Z_layer/A_p) (loss part)."""
    f = np.atleast_1d(np.asarray(f, float))
    Zl = Z_layer(f, Rf, t)
    out = np.empty_like(f)
    for i, ff in enumerate(f):
        target = Zl[i].real / A_p
        lo, hi = 1e-6, 50.0
        for _ in range(80):
            mid = 0.5*(lo+hi)
            if Z_stub(np.array([ff]), np.array([mid]))[0].real < target:
                lo = mid
            else:
                hi = mid
        out[i] = 0.5*(lo+hi)
    return out

fs = np.array([18.7, 25, 37.5, 75, 150, 300, 650.0, 1000.0, 2000.0, 4000.0])
for Rf in (208.0, 2000.0, 5000.0, 20000.0):
    a_db = alpha_db(fs, Rf)
    a_eq = alpha_equiv(fs, Rf)
    print(f"\nRf={Rf:8.1f}  X(37.5)={rho*37.5/Rf:.2e} X(1k)={rho*1000/Rf:.2e} t={t:.3f}")
    print("  f      alpha_db   alpha_equiv  ratio eq/db   (normalised to 1 kHz)")
    for i, f in enumerate(fs):
        print(f"  {f:7.1f} {a_db[i]:9.4f} {a_eq[i]:10.4f} {a_eq[i]/a_db[i]:9.3f}"
              f"   {a_eq[i]/a_eq[7]:8.4f}  {(f/1000)**0.405:8.4f}")

"""Probe 2: analytic low-frequency equivalent alpha from the DB rigid-backed layer."""
import numpy as np

rho, c = 0.384, 597.0
d_core, L = 0.057, 0.336
A_p = np.pi * d_core * L
S_cav = np.pi * 0.138 ** 2 / 4.0
t_geom = S_cav / (np.pi * d_core)


def Z_layer(f, Rf, t):
    f = np.asarray(f, float); w = 2*np.pi*f
    X = rho*f/Rf
    Zc = rho*c*(1 + 0.0571*X**-0.754 - 1j*0.087*X**-0.732)
    kc = (w/c)*(1 + 0.0978*X**-0.700 - 1j*0.189*X**-0.595)
    return -1j*Zc/np.tan(kc*t), Zc, kc, X


def alpha_eq(f, Rf, t):
    Zs, Zc, kc, X = Z_layer(f, Rf, t)
    w = 2*np.pi*np.asarray(f, float)
    K = (S_cav*L/(rho*c))*Zs.real/A_p
    return K*(w/c)**2, Zs


fs = np.array([18.7, 25.0, 37.5, 75.0, 150.0, 250.0, 300.0, 500.0, 1000.0])
print("alpha_eq shape (normalised at 150 Hz), and tan delta = Re/|Im| of Z_layer")
print("Rf      t     " + " ".join(f"{x:7.1f}" for x in fs))
for Rf in (100.0, 208.0, 500.0, 1500.0, 5000.0, 20000.0):
    for t in (0.04, 0.059, 0.0835):
        a, Zs = alpha_eq(fs, Rf, t)
        norm = a[4]
        td = Zs.real/np.abs(Zs.imag)
        print(f"{Rf:6.0f} {t:5.3f} norm " + " ".join(f"{x/norm:7.3f}" for x in a))
        print(f"             tanD " + " ".join(f"{x:7.3f}" for x in td))

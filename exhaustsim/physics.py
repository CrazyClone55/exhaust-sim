"""Gas properties and acoustic element helpers for the exhaust simulator.

Conventions
-----------
* SI units everywhere (m, kg, s, Pa, K).
* Phasors are *peak* amplitudes with e^{+j w t} time dependence.
* Plane-wave acoustics in ducts; mean flow enters through the wavenumbers
  k+ = w/(c+u), k- = w/(c-u) (convected wave equation, no mean-flow
  correction on the characteristic impedance -- adequate for M < 0.4).
"""
from __future__ import annotations

import numpy as np
from scipy.special import j1, struve

R_AIR = 287.05
P_ATM = 101325.0
T_AMB = 293.15
GAMMA = 1.35          # hot exhaust gas (CO2/H2O rich), ~1.33-1.36
PR = 0.71


def cp(gamma: float = GAMMA) -> float:
    return gamma * R_AIR / (gamma - 1.0)


def cv(gamma: float = GAMMA) -> float:
    return R_AIR / (gamma - 1.0)


def c_sound(T, gamma: float = GAMMA):
    return np.sqrt(gamma * R_AIR * np.asarray(T, dtype=float))


def density(p, T):
    return np.asarray(p, float) / (R_AIR * np.asarray(T, float))


def dynamic_viscosity(T):
    """Sutherland's law for air (kg/m/s)."""
    T = np.asarray(T, float)
    return 1.458e-6 * T**1.5 / (T + 110.4)


def alpha_viscothermal(f, T, d, p=P_ATM, gamma: float = GAMMA):
    """Kirchhoff viscothermal attenuation of the plane wave, Np/m.

    alpha = 1/(a c) * sqrt(pi f nu) * (1 + (gamma-1)/sqrt(Pr))
    """
    a = 0.5 * np.asarray(d, float)
    c = c_sound(T, gamma)
    mu = dynamic_viscosity(T)
    nu = mu / density(p, T)
    f = np.asarray(f, float)
    return (1.0 / (a * c)) * np.sqrt(np.pi * f * nu) * (1.0 + (gamma - 1.0) / np.sqrt(PR))


# ----------------------------------------------------------------------------
# Packing / perforate wall attenuation
# ----------------------------------------------------------------------------
LOSS_KNEE_HZ = 400.0   # top of the low-frequency (perforate-cavity) calibration range
LOSS_P_HI = 0.4        # high-frequency exponent, Delany-Bazley fibrous absorber


def packing_attenuation(f, loss_a, loss_p=1.5, f_knee=LOSS_KNEE_HZ, p_hi=LOSS_P_HI):
    """Effective attenuation (Np/m) of a perforated-tube packed silencer section.

    Two-slope law.  Below the knee the loss follows the power law that was
    fitted to the firing-order balance of the stock can (alpha = 1.1 Np/m at
    300 Hz and 1.6 Np/m at 400 Hz, i.e. loss_a * (f/1 kHz)^loss_p).  Above the
    knee that low-frequency rise is not extrapolated: it describes the
    perforate/cavity coupling, which stops dominating once the cavity is well
    inside its pass band.  There the dissipation is set by the porous packing
    itself, whose propagation loss follows the Delany-Bazley fibrous-absorber
    scaling alpha ~ f^0.4 (D. L. f. X = rho0 f / R_f; Im(kc) ~ f^(1-0.595)).
    The law is continuous at the knee; it is NOT fitted to any high-frequency
    level (the only measured high-frequency data is a total spectrum, see
    docs/spectral_validation.md).
    """
    f = np.asarray(f, float)
    a_k = loss_a * (f_knee / 1000.0) ** loss_p
    return np.where(f <= f_knee,
                    loss_a * (f / 1000.0) ** loss_p,
                    a_k * (f / f_knee) ** p_hi)


# ----------------------------------------------------------------------------
# Radiation impedance of an open pipe end
# ----------------------------------------------------------------------------
def radiation_impedance_norm(f, d, c):
    """Normalised radiation impedance z = Z_rad / (rho c / S) of an UNFLANGED
    pipe end.  Returns (R, X).

    Low-ka asymptote (Levine & Schwinger 1948): R = (ka)^2/4, X = 0.6133 ka.
    For ka > ~0.5 we blend to a smooth high-frequency asymptote (R -> 1).
    The implemented fit is
        R = 0.25 ka^2/(1 + 0.25 ka^2),  X = 0.6133 ka/(1 + 0.75 ka^2)
    checked against the Levine & Schwinger unflanged table (ka=0.5: R~0.06,
    X~0.31; ka=1: R~0.24, X~0.42): the fit gives R=0.059/0.200 and
    X=0.258/0.351 at ka=0.5/1.0, i.e. reactive part 17 % low at ka=1 and
    resistive part 17 % low there.  Documented mismatch: the docstring used to
    quote denominators 0.3/0.5 -- the code has always used 0.25/0.75.
    """
    ka = 2 * np.pi * np.asarray(f, float) / c * (d / 2.0)
    ka = np.maximum(ka, 1e-9)
    R = 0.25 * ka**2 / (1.0 + 0.25 * ka**2)
    X = 0.6133 * ka / (1.0 + 0.75 * ka**2)
    return R, X


def radiation_flanged_norm(f, d, c):
    """Exact flanged-pipe (piston in infinite baffle) normalised impedance."""
    ka = 2 * np.pi * np.asarray(f, float) / c * (d / 2.0)
    ka = np.maximum(ka, 1e-9)
    R = 1.0 - j1(2 * ka) / ka
    X = struve(1, 2 * ka) / ka
    return R, X


# ----------------------------------------------------------------------------
# Levels
# ----------------------------------------------------------------------------
def a_weight(f):
    """A-weighting gain (linear amplitude factor) for frequency f [Hz]."""
    f = np.asarray(f, float)
    f2 = f**2
    num = (12194.0**2) * f2**2
    den = (f2 + 20.6**2) * np.sqrt((f2 + 107.7**2) * (f2 + 737.9**2)) * (f2 + 12194.0**2)
    ra = num / den
    # IEC 61672 defines A(f) = 20 log10(ra) + 2.00 dB, so the linear amplitude factor is
    # ra * 10^(2/20) (1.2589), NOT ra / 10^(2/20): the old division put this helper 4.00 dB
    # below audio.a_weight at every frequency.  No caller uses this helper (all level code
    # imports audio.a_weight), so nothing downstream changes; tests/test_abs_level.py pins
    # the two to agree so the two copies cannot drift apart again.
    return ra * 10 ** (2.0 / 20.0)   # amplitude factor, 1.0 at 1 kHz


def spl_db(p_rms):
    """dB SPL re 20 uPa."""
    return 20 * np.log10(np.maximum(np.abs(p_rms), 1e-30) / 20e-6)


def dba_from_spectrum(mag_peak, freqs_weights):
    return None  # placeholder (kept for API clarity; weighting applied where needed)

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
LOSS_KNEE_HZ = 400.0   # DEPRECATED: retained for signature/JSON compatibility; ignored
LOSS_P_HI = 0.405      # [literature] Delany & Bazley (1970) fibrous absorber: 1 - 0.595


def packing_attenuation(f, loss_a, loss_p=1.5, f_knee=LOSS_KNEE_HZ, p_hi=LOSS_P_HI):
    """Effective attenuation (Np/m) of a perforated-tube packed silencer section.

    Single power law over the full audio range:

        alpha(f) = loss_a * (f / 1 kHz) ** p_hi,   p_hi = 0.405

    The exponent is the Delany-Bazley (1970) fibrous-absorber scaling for the
    propagation loss of a porous packing, alpha ~ f^(1 - 0.595) = f^0.405
    [literature]: for a characteristic impedance Z_c = rho0 c0 (1 + 0.0571 X^-0.754
    - j 0.087 X^-0.732) and wavenumber k_c = (w/c0)(1 + 0.0978 X^-0.700
    - j 0.189 X^-0.595), the imaginary part scales as f^(1-0.595) = f^0.405.
    `loss_a` is the fitted amplitude at 1 kHz (Np/m); `loss_p`, `f_knee` and the
    former 400 Hz two-slope knee are accepted for backwards compatibility with
    the preset JSON and call signatures but are ignored.  The previous two-slope
    law fitted its low-frequency exponent (1.2) to the legacy staged-can model;
    on the Branch 5 topology that made the packed cavity nearly lossless at
    150 Hz and produced the 149.5 Hz whole-line pole (docs/recalibration.md).
    """
    f = np.asarray(f, float)
    return loss_a * (f / 1000.0) ** p_hi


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


# ----------------------------------------------------------------------------
# Branch 5 lumped / distributed element impedances
# ----------------------------------------------------------------------------
# Constant provenance labels used in the docstrings below:
#   [literature]  published closed-form result, with the source named
#   [estimate]    engineering estimate used where no validated data exist
#   [fitted]      fitted to the preset calibration (none of the constants below)
HELMHOLTZ_END_CORR = 1.7      # [literature] total end correction 2*0.85*a_n for a
                              # neck open at both ends (Rayleigh; Ingard 1953).
                              # Flanged both ends alternative: 2*0.8216*a_n = 1.643*a_n.
PERFORATE_END_CORR = 0.85     # [literature] hole end correction per diameter:
                              # t_eff = t_w + 0.85 d_h (two unflanged ends, 0.85*a each)
                              # (Sullivan & Crocker 1975; Bies & Hansen).
BAFFLE_TURN_K = 1.0           # [literature/estimate] 180-deg return-bend loss coefficient
                              # K=1.0 (Idelchik, Handbook of Hydraulic Resistance, sharp
                              # 180-deg bend); treated here as an engineering estimate.


def helmholtz_impedance(f, T, neck_L, neck_d, volume_L, loss=0.0,
                        p=P_ATM, gamma: float = GAMMA):
    """Specific acoustic impedance Z(f) [Pa s/m^3] of a Helmholtz side branch.

    Model (Rayleigh / Ingard & LaCivita; see Kinsler & Frey, *Fundamentals of
    Acoustics*, 4th ed., ch. 10; Pierce, *Acoustics*, sec. 7.3):

        Z(f) = R + j w M + 1/(j w C)
        M = rho L_eff / S_n                 [kg/m^4]
        L_eff = L_n + 1.7 a_n               [m]  (both ends unflanged; 1.7 = 2*0.85,
                                              literature Rayleigh end correction)
        C = V / (rho c^2)                   [m^5/N]
        R_visc = sqrt(2 rho mu w) L_eff / (S_n a_n)   [Pa s/m^3]

    R_visc is the wide-tube Kirchhoff boundary-layer resistance (Rayleigh;
    Beranek, *Acoustics*, 1954; equivalent to the `~ sqrt(2 rho mu w)` form in
    the Branch 5 spec).  All constants are literature except `loss`:

        loss : dimensionless extra linear resistance, only if supplied;
               R_loss = loss * rho*c/S_n  [estimate, represents a linearised
               orifice/end-loss term; the true nonlinear orifice loss is
               amplitude dependent and is not represented in the frequency
               domain].  Default 0 = linear model.

    rho and c are evaluated at the local gas temperature T (and p, gamma).
    `f` may be a scalar or an array; returns a complex array shaped like `f`.
    Re Z >= 0 for w > 0 (passive).
    """
    w = 2.0 * np.pi * np.asarray(f, dtype=float)
    T = float(T)
    rho = float(density(p, T))
    c = float(c_sound(T, gamma))
    mu = float(dynamic_viscosity(T))
    a_n = 0.5 * float(neck_d)
    S_n = np.pi * a_n * a_n
    L_eff = float(neck_L) + HELMHOLTZ_END_CORR * a_n
    M = rho * L_eff / S_n
    C = float(volume_L) / (rho * c * c)
    w_safe = np.where(w > 0.0, w, 1.0)
    R = np.sqrt(2.0 * rho * mu * w) * L_eff / (S_n * a_n)
    R = R + float(loss) * rho * c / S_n
    Z = R + 1j * w * M + 1.0 / (1j * w_safe * C)
    # Z(f=0) is not used by the solvers; return a large real (open) limit.
    return np.where(w > 0.0, Z, np.inf + 0j)


def perforate_specific_impedance(f, T, porosity, hole_d, wall_m,
                                 loss=0.0, p=P_ATM, gamma: float = GAMMA):
    """Wall-averaged specific transfer impedance z_p(f) [Pa s/m] of a perforate.

    Sullivan & Crocker (1975) / Bies & Hansen, *Engineering Noise Control*,
    4th ed., sec. 8.5 (perforated-plate impedance), with a positive real
    resistance and an inductive neck term (e^{+j w t} convention):

        z_p(f) = (1/phi) [ R + j w rho (t_w + 0.85 d_h) ]
        R      = sqrt(2 rho mu w) (t_w + 0.85 d_h) / a_h      [Pa s/m]

    Normalisation derivation: `z_p` is pressure jump divided by the *wall
    averaged* normal velocity v_wall = phi v_hole.  A single circular hole of
    radius a_h has specific impedance p/v_hole = R_h + j w rho L_eff / S_h
    with S_h = pi a_h^2; multiplying by the open-area fraction on the wall
    (v_hole = v_wall / phi) gives p/v_wall = (1/phi)(R_h + j w rho L_eff),
    and R_h = sqrt(2 rho mu w) L_eff / (S_h a_h) times S_h = sqrt(...) L_eff/a_h.
    The 0.85 d_h = 2*(0.85 a_h) end correction is the sum of the two unflanged
    circular-aperture end corrections (Rayleigh / Sullivan & Crocker; [literature]).
    R follows the wide-tube Kirchhoff boundary layer (Rayleigh) [literature].
    `loss` adds an optional linear resistance loss*rho*c/phi [estimate], default 0.
    Grazing-flow resistance (Mach) is NOT included (not calibrated here).

    rho, mu and c use the local gas temperature T.  Re z_p >= 0 for w > 0;
    returns complex array shaped like `f`.  `hole_d`, `wall_m` in metres.
    """
    f_arr = np.asarray(f, dtype=float)
    w = 2.0 * np.pi * f_arr
    T = float(T)
    rho = float(density(p, T))
    c = float(c_sound(T, gamma))
    mu = float(dynamic_viscosity(T))
    a_h = 0.5 * float(hole_d)
    L_eff = float(wall_m) + PERFORATE_END_CORR * float(hole_d)
    R = np.sqrt(2.0 * rho * mu * w) * L_eff / a_h
    R = R + float(loss) * rho * c
    Z = (1.0 / float(porosity)) * (R + 1j * w * rho * L_eff)
    return Z


def perforate_segment_impedance(f, T, d_core, seg_len, porosity, hole_d,
                                wall_m, loss=0.0, p=P_ATM, gamma: float = GAMMA):
    """Lumped shunt impedance Z_seg(f) [Pa s/m^3] of one perforate segment.

    For a core of diameter d_core and segment length l_seg, the perforated wall
    area is pi d_core l_seg.  With the wall-averaged specific impedance z_p
    from :func:`perforate_specific_impedance`, the volume velocity through the
    wall is U = (pi d_core l_seg) (p_core - p_cav) / z_p, hence

        Z_seg(f) = z_p(f) / (pi d_core l_seg)        [Pa s/m^3].

    This matches the Branch 5 spec's `Z_seg = z_p(f)/(pi d_core * ell_seg)`.
    Re Z_seg >= 0 for w > 0.  `d_core`, `seg_len`, `hole_d`, `wall_m` in metres.
    """
    z_p = perforate_specific_impedance(f, T, porosity, hole_d, wall_m,
                                       loss=loss, p=p, gamma=gamma)
    return z_p / (np.pi * float(d_core) * float(seg_len))


def baffle_turn_loss(mdot, d_port, K=BAFFLE_TURN_K):
    """Linearised series resistance [Pa s/m^3] of a 180-degree baffle turn.

    Sudden-turn/expansion loss dp = K * rho * u^2/2 linearised about the mean
    flow mdot: R = K * mdot / S_port^2.  K = 1.0 for a sharp 180-deg return
    bend is taken from Idelchik's handbook correlation [literature/estimate];
    this is an engineering estimate, not a validated 3-D baffle result.
    """
    S = np.pi * float(d_port) ** 2 / 4.0
    return float(K) * max(float(mdot), 0.0) / (S * S)

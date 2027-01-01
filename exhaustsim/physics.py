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
LOSS_KNEE_LF_HZ = 86.0  # [fitted] regime knee, see packing_attenuation
PACK_X_1K = 1.85       # [fitted] X = rho0*f/R_f of the effective sleeve at 1 kHz


def db_sleeve_reactance(f, x_1k=PACK_X_1K):
    """Dimensionless loss factor of a lumped rigid-backed Delany-Bazley sleeve.

    For the DB medium

        Z_c = rho0 c0 (1 + 0.0571 X^-0.754 - j 0.087 X^-0.732)      [literature]
        k_c = (w/c0) (1 + 0.0978 X^-0.700 - j 0.189 X^-0.595),  X = rho0 f / R_f

    a rigid-backed layer of thickness t has the surface impedance
    Z_s = -j Z_c cot(k_c t) [literature].  At low X the layer is optically thin
    (|k_c t| << 1) and Z_s is dominated by its COMPLIANCE: Z_s ~ 1/(j k_c t/Z_c)
    = -j (rho0 c0^2/(w t)) (N/D), so its surface resistance is
    Re Z_s = (rho0 c0^2/(w t)) Im(N/D) with N, D the two DB brackets above.
    With the model's packed cavity (volume V = S_cav L, perforated area
    A_p = pi d L, t = S_cav/(pi d) so that S_cav/(t A_p) = 1) the shunt added
    in parallel with the core duct has, at the cavity branch,

        y(f) = w C Re(Z_s)/A_p = Im(N/D)                    (geometry-free)

    where C = V/(rho0 c0^2) is the cavity compliance.  The cavity branch of the
    network is a duct whose propagation constant carries alpha; a shunt
    resistance across a compliance 1/(j w C) has the loss factor
    tan delta = (alpha c0/w)/(1 + (alpha c0/w)^2), so matching y = tan delta
    gives the exact lumped equivalence

        x = alpha c0 / w = (1 - sqrt(1 - 4 y^2)) / (2 y),  tan delta_max = 1/2.

    This function returns x(f); x ~ y for thin layers.  [fitted] x_1k = 1.85 ->
    R_f = rho0 * 1 kHz / X_1k = 208 Pa s/m^2 at the 920 K cavity gas
    ([estimated] state at 749.3 rpm, rho0 = 0.384 kg/m^3).  A
    realistic mineral-wool R_f (>= 1500 Pa s/m^2) drives the DB brackets to
    Im(N/D) < 0 below ~70 Hz, i.e. the DB medium is not a valid description of a
    stiff fill at low X; the fitted effective medium is the one that reproduces
    the 1 kHz amplitude `loss_a`, so it is the self-consistent choice here.
    """
    X = np.maximum(x_1k * np.asarray(f, float) / 1000.0, 1e-12)
    nr = 1.0 + 0.0571 * X ** -0.754
    ni = -0.087 * X ** -0.732
    dr = 1.0 + 0.0978 * X ** -0.700
    di = -0.189 * X ** -0.595
    y = (ni * dr - nr * di) / (dr * dr + di * di)
    y = np.maximum(y, 0.0)
    return (1.0 - np.sqrt(np.maximum(1.0 - 4.0 * y * y, 0.0))) / (2.0 * np.maximum(y, 1e-30))


def packing_attenuation(f, loss_a, loss_p=1.5, f_knee=LOSS_KNEE_HZ, p_hi=LOSS_P_HI):
    """Effective attenuation (Np/m) of a perforated-tube packed silencer section.

    Two regimes, one physical split:

        f >= f_k (dissipative sleeve, DB plane-wave propagation)   [literature]
            alpha(f) = loss_a * (f / 1 kHz) ** p_hi,   p_hi = 0.405
        f <  f_k (cavity compliance + sleeve flow resistance)       [literature]
            alpha(f) = alpha(f_k) * x(f) * f / (x(f_k) * f_k)

    p_hi is the Delany-Bazley (1970) fibrous-absorber scaling of the plane-wave
    propagation loss, alpha ~ f^(1 - 0.595) = f^0.405, and `loss_a` is the
    fitted amplitude at 1 kHz (Np/m).

    The packed cavity of the Branch 5 topology is a dead-end cavity branch, not
    a through duct: below the frequency where it stops being a lumped volume its
    wave never travels the sleeve length, so its dissipation is set by the
    sleeve's SURFACE RESISTANCE in series with the cavity compliance, not by a
    plane-wave attenuation per metre.  `db_sleeve_reactance` derives that
    limit from the same DB medium; x(f) ~ Im(N/D) there, i.e. alpha ~ f *
    Im(N/D) ~ f^1.1-1.6 instead of f^0.405, which is the whole difference
    (alpha(37.5 Hz) = 0.18 Np/m here vs 0.37 Np/m for the flat DB law).  It is
    this low-frequency damping that sets the 37.5 Hz can+tailpipe pole
    (measured 749.3 rpm 1.5x order family) whereas the DB level at 150 Hz sets
    the 149.5 Hz whole-line pole (measured 3000 rpm WOT level) - a single power
    law cannot do both.

    Knee f_k = 86 Hz [fitted]: 1-D fit of the knee to the measured SwRI
    749.3 rpm (100 % load) 1.5x order family, objective
        J(f_k) = rms_k [20 log10 |G_sym(n_k)| - (MEAS_100[k] - MEAS_100[6])]
    over k = 3, 9, 15, 21, which has an interior minimum J = 4.09 dB at 86 Hz
    (J < 4.15 dB for 74-96 Hz).  Continuity at f_k is exact
    (alpha(f_k^-) = alpha(f_k^+)), nothing else is fitted: `loss_a` (the stock
    fit to the 6000 rpm WOT anchor) is untouched, and `loss_p` / `f_knee` stay
    accepted-but-ignored for JSON/call-signature compatibility.

    Falsified branches (probes kept in scratch/, numbers in
    docs/recalibration.md): (i) taking the *absolute* layer equivalence - using
    the DB layer resistance with no knee at all - gives alpha(150 Hz) = 0.17
    Np/m (vs 0.64 for the DB law) and re-grows the 149.5 Hz whole-line pole:
    3000 rpm WOT 102.4 -> 104.6+ dBA against 102.1 dBA measured, and the whole
    low-frequency series goes flat (slope -8.9 dB/oct); (ii) the same absolute
    layer with the knee at the optical-thickness crossing |k_c t| = 1 (1 kHz)
    is the same regime; (iii) a pure "loss factor" match, alpha = tan delta *
    w/c with tan delta = Re Z_s/|Im Z_s| = 0.11-0.13, gives alpha(150) =
    0.19 Np/m, also falsified by the 3000 rpm level; (iv) a DB-only law with a
    refitted amplitude cannot separate the two poles (37.5 Hz needs
    <= 0.20 Np/m, 150 Hz needs >= 0.6 Np/m, and they are one power law apart).

    Low-frequency limit of the fitted effective medium: Im(N/D) turns negative
    below X ~ 0.014 (f ~ 7.5 Hz, i.e. below the DB validity range), where y is
    floored to 0 so alpha -> 0 (alpha(9 Hz) = 0.005, alpha(12 Hz) = 0.018 Np/m).
    That is honest: the two-regime split is a description of the cavity branch
    down to ~10 Hz (18.7 Hz is the lowest measured 1.5x line); below it the
    packed branch is a pure compliance in the network, which is also what the
    exact lumped stub does.  Measured effect of the low end of the branch: idle
    870 rpm 87.38 -> 87.72 dB SPL (+0.01 dBA), 3000 rpm coasting +1.0 dB SPL.
    """
    f = np.asarray(f, float)
    db = loss_a * (f / 1000.0) ** p_hi
    fk = LOSS_KNEE_LF_HZ
    shape = db_sleeve_reactance(f) * f
    lo = loss_a * (fk / 1000.0) ** p_hi * shape / (float(db_sleeve_reactance(fk)) * fk)
    out = np.where(f < fk, lo, db)
    return float(out) if np.ndim(f) == 0 else out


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

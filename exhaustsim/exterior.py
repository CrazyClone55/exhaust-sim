"""Exterior (outdoor) acoustics: ground reflection, tailpipe directivity, per-tail factor.

Sign conventions
----------------
Everything here is written for the code's intrinsic time dependence ``e^{+i w t}``
(as in :mod:`exhaustsim.physics` and :mod:`exhaustsim.network`), with an outgoing
far field ``e^{-i k r}/r``.  The Delany-Bazley / Miki impedance output is already in
that convention (passive porous ground has ``Im Z_s <= 0``); the spherical-wave image
coefficient ``Q`` is derived in the e^{-iwt} literature form and conjugated back, per
docs/research/branch3_exterior_intake.md sections 1.3-1.4.  The field over a ground is

    p ~ e^{-ikR1}/R1 + Q e^{-ikR2}/R2

so :func:`tail_factor` returns the multiplier ``ext`` that replaces the free-field
``e^{-ik r}/r`` factor of ``network.compute_response``.

Calibration choice
------------------
Directivity is **pattern-normalised** (``D(0) = 1``), i.e. it redistributes the
already-calibrated monopole radiation without changing the on-axis level.  The
on-axis power gain ``pipe_gain0`` (the ``sqrt(ka^2/(1-|R|^2))`` increase of the
absolute radiated level as the mouth becomes directive) is **opt-in** through
``sim["directivity"]["gain0"]`` so the existing absolute SPL calibration
(``--spl-ref`` / ``spl_cal_db``) is preserved by default.  With ``gain0: true`` the
levels shift up by 20 log10(pipe_gain0) and the calibration has to be redone.
"""
from __future__ import annotations

import numpy as np
from scipy.special import j1, wofz

#: Speed of sound used by the exterior model (matches the doc tables, 343 m/s).
C_AIR = 343.0

#: First zero of J1: plane-wave (1-D) pipe model cuts off here.
KA_CUTOFF = 3.8317

#: Static end correction of the unflanged pipe, l/a (Levine & Schwinger 1948; the
#: 0.612701 value confirmed in arXiv:2612.01816, not the 0.6133 printed in LS).
END_CORR_OVER_A = 0.6127


# ---------------------------------------------------------------------------
# Porous ground impedance (Delany-Bazley / Miki)
# ---------------------------------------------------------------------------
def porous_Z(f, sigma, thickness=0.0, model="miki", c_air=None):
    """Normalised surface impedance ``Z_s/(rho c)`` of a porous ground layer.

    e^{+i w t} convention: a passive absorber has ``Re Z > 0`` and ``Im Z <= 0``.
    Broadcasting over ``f`` (scalar or ndarray); returns a complex ndarray with the
    shape of ``f``.

    Parameters
    ----------
    f : frequency [Hz] (scalar or array; |f| is clamped to >= 1e-3 Hz so the
        semi-infinite and layer formulas stay finite at f = 0)
    sigma : flow resistivity [Pa s/m^2] (must be > 0)
    thickness : layer thickness [m] on a rigid backing; 0 = semi-infinite
    model : "miki" (default) or "db"/"delany"/"delany-bazley"

    Formulas (doc section 2.1, X = 1000 f / sigma clamped to >= 1e-6):
        Miki:  Zc/(rho c) = 1 + 5.50 X^-0.632 - i 8.43 X^-0.632
               kc/(w/c)   = 1 + 7.81 X^-0.618 - i 11.41 X^-0.618
        DB:    Zc/(rho c) = 1 + 9.08 X^-0.75  - i 11.9 X^-0.73
               kc/(w/c)   = 1 + 10.8 X^-0.70  - i 10.3 X^-0.59
    Layer:  Z_s = -i Zc cot(kc_layer t),  kc_layer = (w/c) (kc/(w/c))
    """
    if sigma <= 0:
        raise ValueError("flow resistivity sigma must be > 0")
    key = str(model).lower()
    if key not in ("miki", "db", "delany", "delany-bazley", "delany_bazley"):
        raise ValueError(f"unknown porous model {model!r} (use 'miki' or 'db')")

    fa = np.asarray(f, dtype=float)
    # clamp |f| to >= 1e-3 Hz: avoids 0/0 in the layer formula and keeps the alpha
    # table well defined at f = 0 (the 1 mHz value is indistinguishable from DC here)
    fq = np.where(np.abs(fa) < 1e-3, np.where(fa < 0, -1e-3, 1e-3), fa)
    X = np.maximum(1000.0 * np.abs(fq) / float(sigma), 1e-6)

    if key == "miki":
        Zc = 1.0 + 5.50 * X ** (-0.632) - 1j * 8.43 * X ** (-0.632)
        kc = 1.0 + 7.81 * X ** (-0.618) - 1j * 11.41 * X ** (-0.618)
    else:  # Delany-Bazley: distinct exponents for the real and imaginary parts
        Zc = 1.0 + 9.08 * X ** (-0.75) - 1j * 11.9 * X ** (-0.73)
        kc = 1.0 + 10.8 * X ** (-0.70) - 1j * 10.3 * X ** (-0.59)

    if thickness and float(thickness) > 0.0:
        k0 = 2.0 * np.pi * fq / (C_AIR if c_air is None else float(c_air))
        karg = kc * (k0 * float(thickness))
        den = np.tan(karg)
        # |tan| -> 0 at DC / very thin layer: cap the denominator so Z_s stays finite
        tiny = 1e-30 * (1.0 + 0.0j)
        den = np.where(np.abs(den) < 1e-30, tiny, den)
        Z = -1j * Zc / den
    else:
        Z = Zc

    return np.asarray(Z, dtype=complex)


def normal_alpha(f, sigma, thickness=0.0, model="miki"):
    """Normal-incidence absorption coefficient ``1 - |(Z-1)/(Z+1)|^2`` (0..1)."""
    Z = np.asarray(porous_Z(f, sigma, thickness, model), dtype=complex)
    a = 1.0 - np.abs((Z - 1.0) / (Z + 1.0)) ** 2
    # clip the ~1e-7 negative round-off at very low f / very stiff layers
    return np.asarray(np.clip(a, 0.0, 1.0), dtype=float)


# ---------------------------------------------------------------------------
# Spherical-wave image-source reflection coefficient
# ---------------------------------------------------------------------------
def ground_Q(f, sigma, R2, cos_g, thickness=0.0, model="miki", c_air=None):
    """Spherical-wave image reflection coefficient ``Q`` (complex).

    Code convention: e^{+i w t} intrinsic, far field ``e^{-i k r}/r``; the reflected
    path contributes ``Q e^{-i k R2}/R2``.  ``sigma`` > 0 is a passive ground
    (``sigma -> infinity`` gives ``|Q| -> 1``, the rigid comb).

    Follows docs/research/branch3_exterior_intake.md sections 1.3-1.4 (Chien & Soroka
    / Nijs & Lee / Attenborough Eq. 2.40a,c form), which are printed in e^{-i w t}:

        Zs    = conj(porous_Z(...))          # flip the reactance sign
        k     = 2 pi f / C_AIR                # C_AIR = 343 m/s (no c_amb argument)
        Rp    = (Zs cos_g - 1) / (Zs cos_g + 1)
        w     = sqrt(1j k R2 / 2) (cos_g + 1/Zs)
        F     = 1 + 1j sqrt(pi) w wofz(w)     # scipy.special.wofz
        Q     = conj(Rp + (1 - Rp) F)

    ``cos_g`` is the cosine of the incidence angle measured from the ground normal
    (``(h_s+h_m)/R2``).  Finite and warning-free for f = 0 and for R2 -> infinity.
    Note: |Q| <= 1 holds for a semi-infinite passive ground at moderate incidence,
    but the spherical-wave (boundary-loss) term can push |Q| slightly or (at grazing
    incidence) well above 1; that is a property of the Chien-Soroka form and is not
    clamped here.
    """
    fa, R2a, cga = np.broadcast_arrays(
        np.asarray(f, dtype=float),
        np.asarray(R2, dtype=float),
        np.asarray(cos_g, dtype=float),
    )
    Z = np.asarray(porous_Z(fa, sigma, thickness, model, c_air=c_air), dtype=complex)
    Zs = np.conj(Z)
    k = 2.0 * np.pi * fa / (C_AIR if c_air is None else float(c_air))
    Rp = (Zs * cga - 1.0) / (Zs * cga + 1.0)
    w = np.sqrt(1j * k * R2a / 2.0) * (cga + 1.0 / Zs)
    F = 1.0 + 1j * np.sqrt(np.pi) * w * wofz(w)
    return np.asarray(np.conj(Rp + (1.0 - Rp) * F), dtype=complex)


# ---------------------------------------------------------------------------
# Tailpipe mouth directivity
# ---------------------------------------------------------------------------
def _reflection_and_deficit(ka):
    """|R| of the unflanged pipe and ``1 - |R|^2`` (computed without cancellation)."""
    ka = np.maximum(np.asarray(ka, dtype=float), 0.0)
    kas = np.maximum(ka, 1e-12)                       # guard the log at ka = 0

    # low-ka branch (ka <= 1): |R| = exp(-u), 1-|R|^2 = -expm1(-2u)
    logterm = np.log(1.0 / (1.781 * kas)) + 19.0 / 12.0
    low_arg = np.where(ka <= 1.0, ka ** 4 / 6.0 * logterm, 0.0)
    u = 0.5 * ka * ka - np.log1p(low_arg)
    R_low = np.exp(-u)
    om_low = -np.expm1(-2.0 * u)

    # high-ka branch (ka > 1)
    R_hi = np.where(
        ka > 0.0,
        np.sqrt(np.pi * ka) * np.exp(-ka) * (1.0 + 3.0 / (32.0 * kas ** 2)),
        0.0,
    )
    om_hi = 1.0 - R_hi ** 2

    m = ka <= 1.0
    return ka, np.where(m, R_low, R_hi), np.where(m, om_low, om_hi)


def pipe_reflection_mag(ka):
    """Modulus ``|R|`` of the plane-wave reflection at an unflanged pipe mouth.

    Doc section 3.1 two-piece LS fit (ka clamped >= 0):
        ka <= 1:  exp(-ka^2/2) [1 + ka^4/6 (ln(1/(gamma ka)) + 19/12)], gamma=1.781
        ka >  1:  sqrt(pi ka) e^{-ka} [1 + 3/(32 ka^2)]
    The two pieces join continuously near ka = 1 (0.7086 / 0.7127).
    """
    _, R, _ = _reflection_and_deficit(ka)
    return np.asarray(R, dtype=float)


def _piston_factor(x):
    """``|2 J1(x)/x|`` with the x -> 0 limit 1 (no NaN)."""
    x = np.asarray(x, dtype=float)
    xs = np.where(x < 1e-8, 1.0, x)
    return np.where(x < 1e-8, 1.0, np.abs(2.0 * j1(xs) / xs))


def pipe_directivity(cos_theta, ka, kind="unflanged"):
    """Normalised pressure-amplitude directivity ``D`` of the tailpipe mouth.

    e^{+i w t} amplitude convention, far field e^{-i k r}/r; ``cos_theta`` is the
    cosine of the angle from the pipe axis, broadcast against ``ka``.

    Calibration: pattern-normalised, ``D(0) = 1`` exactly.  The absolute on-axis
    level change is *not* included here -- that is :func:`pipe_gain0`, opt-in via
    ``sim["directivity"]["gain0"]``.

    kind:
      * "none"      -> 1.0
      * "unflanged" -> sqrt of corrected Levine & Schwinger Eq. VII.5 (doc section 3.2):
            D^2 = [J1(ka sin t)/(ka sin t)]^2 / 4 *
                  [ (1+c)^2 + 2 sin^2 t |R| cos(2 k l) + (1-c)^2 |R|^2 ]
        with c = cos_theta, k l = 0.6127 ka, |R| from :func:`pipe_reflection_mag`;
        radicand clamped >= 0.  D(0)=1, D(pi)=|R|, no nulls for ka < 3.8317.
      * "piston"    -> |2 J1(x)/x|, x = ka sin_theta (x -> 0 limit 1)
    """
    key = str(kind).lower()
    c = np.clip(np.asarray(cos_theta, dtype=float), -1.0, 1.0)
    ka = np.asarray(ka, dtype=float)
    c, ka = np.broadcast_arrays(c, ka)

    if key == "none":
        return np.ones(c.shape, dtype=float)

    sin2 = np.maximum(0.0, 1.0 - c * c)
    sin_t = np.sqrt(sin2)
    x = ka * sin_t

    if key == "piston":
        return np.asarray(_piston_factor(x), dtype=float)

    if key == "unflanged":
        R = pipe_reflection_mag(ka)
        kl = END_CORR_OVER_A * np.maximum(ka, 0.0)
        bracket = (
            (1.0 + c) ** 2
            + 2.0 * sin2 * R * np.cos(2.0 * kl)
            + (1.0 - c) ** 2 * R * R
        )
        rad = _piston_factor(x) ** 2 * bracket / 4.0
        return np.asarray(np.sqrt(np.maximum(rad, 0.0)), dtype=float)

    raise ValueError(f"unknown directivity kind {kind!r} (use 'none', 'unflanged', 'piston')")


def pipe_gain0(ka, kind="unflanged"):
    """On-axis pressure gain of the mouth re a low-ka monopole of the same U.

    Opt-in absolute-level correction (see module docstring): multiplying the
    free-field monopole by this shifts the predicted SPL, so it is off by default
    (``sim["directivity"]["gain0"]``) to preserve the existing --spl-ref calibration.

      * "unflanged" -> sqrt(ka^2 / (1 - |R|^2))
      * "piston"    -> sqrt(ka^2 / 2)
      * "none"      -> 1.0
    """
    key = str(kind).lower()
    ka = np.maximum(np.asarray(ka, dtype=float), 0.0)
    if key == "none":
        return np.ones(ka.shape, dtype=float)
    if key == "piston":
        return np.asarray(np.sqrt(ka * ka / 2.0), dtype=float)
    if key == "unflanged":
        kac, _, om = _reflection_and_deficit(ka)
        denom = np.maximum(om, 1e-300)
        g = np.sqrt(kac * kac / denom)
        return np.asarray(np.where(kac > 0.0, g, 1.0), dtype=float)
    raise ValueError(f"unknown directivity kind {kind!r} (use 'none', 'unflanged', 'piston')")


# ---------------------------------------------------------------------------
# Per-tail exterior factor and geometry report
# ---------------------------------------------------------------------------
def tail_factor(freqs, tail, sim, c_amb=343.0):
    """Multiplier on the free-field ``Yrad exp(-i k r)/r`` factor for one tail.

    Code convention: intrinsic e^{+i w t}, far field e^{-i k r}/r.  Returns a complex
    array of shape (nf,) such that

        ext = D1 + Q (r1/r2) D2 exp(-i k (r2 - r1))

    multiplies the free-field monopole term of ``network.compute_response`` (the
    ``Yrad`` mouth coupling is unchanged; the reflection acts after the mouth).
    With both blocks of ``sim`` missing/off, returns ``ones(nf)`` so the existing
    free-field result is reproduced bit-for-bit.

    Parameters
    ----------
    freqs : (nf,) array of frequencies [Hz]
    tail : dict with keys
        r      direct path distance R1 [m]
        r2     mirror path distance R2 [m] (optional; no ground term without it)
        cos_g  cosine of the reflected path angle from the ground normal
        cos_d1 cosine of the direct path angle from the pipe axis (dx/R1)
        cos_d2 same for the mirror path
        diam   tailpipe diameter [m]
    sim : preset sim dict; read ``sim["ground"]`` {on, model, sigma, thickness}
        and ``sim["directivity"]`` {on, kind, gain0} (gain0 defaults to False).
    c_amb : ambient speed of sound [m/s]

    Calibration: D is pattern-normalised (D(0)=1); the on-axis gain
    :func:`pipe_gain0` is applied only if ``directivity.gain0`` is true, so the
    existing absolute SPL calibration is preserved by default.
    """
    f = np.atleast_1d(np.asarray(freqs, dtype=float))
    nf = f.size

    gnd = sim.get("ground") or {}
    dirc = sim.get("directivity") or {}
    g_on = bool(gnd.get("on", False))
    d_on = bool(dirc.get("on", False))

    if not g_on and not d_on:
        return np.ones(nf, dtype=complex)

    k = 2.0 * np.pi * f / float(c_amb)
    a = 0.5 * float(tail["diam"])
    ka = k * a

    D1 = np.ones(nf, dtype=complex)
    D2 = np.ones(nf, dtype=complex)
    if d_on:
        kind = dirc.get("kind", "unflanged")
        c1 = float(tail.get("cos_d1", 1.0))
        c2 = float(tail.get("cos_d2", c1))
        d1 = np.asarray(pipe_directivity(c1, ka, kind), dtype=float).reshape(nf)
        d2 = np.asarray(pipe_directivity(c2, ka, kind), dtype=float).reshape(nf)
        if bool(dirc.get("gain0", False)):
            g0 = np.asarray(pipe_gain0(ka, kind), dtype=float).reshape(nf)
            d1 = d1 * g0
            d2 = d2 * g0
        D1 = d1.astype(complex)
        D2 = d2.astype(complex)

    r1 = float(tail["r"])
    r2 = tail.get("r2", None)
    if g_on and r2 is not None and float(r2) > 0.0:
        r2 = float(r2)
        sigma = float(gnd.get("sigma", 2.0e7))
        thickness = float(gnd.get("thickness", 0.0))
        model = gnd.get("model", "miki")
        cos_g = float(tail.get("cos_g", 1.0))
        Q = np.asarray(
            ground_Q(f, sigma, r2, cos_g, thickness, model, c_air=c_amb), dtype=complex
        ).reshape(nf)
        ext = D1 + Q * (r1 / r2) * D2 * np.exp(-1j * k * (r2 - r1))
    else:
        ext = D1

    return np.asarray(ext, dtype=complex).reshape(nf)


def comb_report(tail, c_amb=343.0):
    """Geometry summary of the direct + image path comb for one tail.

    Returns a dict with keys r1, r2, delta_r (R2-R1), f_null1 = c/(2 delta_r),
    f_plus6 = c/(4 delta_r) (first constructive max / coherent +6 dB plateau edge),
    cos_g, cos_dir1 and f_cut = 3.8317 c/(2 pi a) (unflanged plane-wave cut-off,
    a = diam/2).  Frequencies are ``inf`` when delta_r <= 0 or diam <= 0.
    """
    r1 = float(tail["r"])
    r2 = float(tail.get("r2", r1))
    dr = r2 - r1
    if dr > 0.0:
        f_null1 = float(c_amb) / (2.0 * dr)
        f_plus6 = float(c_amb) / (4.0 * dr)
    else:
        f_null1 = float("inf")
        f_plus6 = float("inf")
    a = 0.5 * float(tail.get("diam", 0.0) or 0.0)
    f_cut = KA_CUTOFF * float(c_amb) / (2.0 * np.pi * a) if a > 0.0 else float("inf")
    return {
        "r1": r1,
        "r2": r2,
        "delta_r": dr,
        "f_null1": f_null1,
        "f_plus6": f_plus6,
        "cos_g": float(tail.get("cos_g", 1.0)),
        "cos_dir1": float(tail.get("cos_d1", 1.0)),
        "f_cut": float(f_cut),
    }

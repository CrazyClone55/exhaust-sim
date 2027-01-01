"""Psychoacoustic mastering chain (EngineLab Realism Upgrade 5, slice 1).

The scientific renders (``--raw-pa --mono``) stay untouched: they are the raw
far-field pressure waveform [Pa] mapped to 16 bit with ``audio.write_wav`` and
a fixed SPL reference (``--spl-ref``, default 132 dB SPL = 0 dBFS rms).  This
module is the *listening* layer on top of that waveform, used by
``--master`` (the default for ordinary WAV renders):

    1. optional short outdoor/asphalt early-reflection reverb (``reverb_wet``)
    2. phase-coherent low-shelf boost, 50-130 Hz  (RBJ biquad, 2nd order)
    3. soft-knee "capsule" saturation above 115 dB SPL (C1 tanh knee)
    4. slow-attack (50 ms) broadcast compressor, 2:1, stereo-linked detector
    5. fixed make-up gain, then a linked peak guard (never a hard clip)

Everything is NumPy only and deterministic; there is no torch dependency and
no randomness anywhere.  The same chain is mirrored bit-for-bit in the browser
studio (``web/studio_template.html``, function ``masterChain``) and the parity
is asserted by ``tests/test_master.py`` / ``tests/test_js_parity.py``.

Constants: every number below is labelled

    [spec]        given in docs/research/enginelab_realism_upgrade_v2.md
    [literature]  standard audio engineering value
    [estimated]   chosen here by ear/measurement for this exhaust, not sourced
    [measured]    derived from the rendered stock WAVs (see docs/research/
                  enginelab_upgrade5_notes.md)

All levels are "dB SPL" in the model's calibration: ``audio.P_REF`` is 20 uPa
and the WAV map is ``sample = p / audio.spl_ref_scale(spl_ref)``.
"""
from __future__ import annotations

import numpy as np

from .audio import P_REF, spl_ref_scale

SPL_REF_DEFAULT = 132.0      # [spec] CLI default --spl-ref (0 dBFS <-> 132 dB SPL)

# --- 2. low shelf ---------------------------------------------------------
SHELF_FC_HZ = 100.0          # [estimated] centre of the 50-130 Hz band (spec band)
SHELF_GAIN_DB = 4.0          # [estimated] +4 dB plateau (the "warm growl")
SHELF_SLOPE = 0.70           # [estimated] RBJ shelf slope S (=1 for steepest)

# --- 3. capsule saturation ------------------------------------------------
SAT_KNEE_SPL_DB = 115.0      # [spec] soft knee above ~115 dB SPL
SAT_CEIL_SPL_DB = 118.0      # [estimated] tanh asymptote, 3 dB above the knee

# --- 4. compressor --------------------------------------------------------
COMP_ATTACK_S = 0.050        # [spec] slow attack 50 ms (lets firing pulses through)
COMP_RELEASE_S = 0.120        # [estimated] ~ one firing cycle; short enough to avoid pumping on rpm sweeps
COMP_RATIO = 2.0             # [estimated] 2:1
COMP_THRESH_DB = 112.0       # [estimated] SPL of the smoothed detector (1.5 dB over stock RMS)
COMP_MAKEUP_DB = 8.0         # [estimated] fixed make-up -> flagship dyno_pull lands at
                             # -15.2 dBFS rms (spec complaint: raw average "low, -17 dBFS")

# --- 5. output guard ------------------------------------------------------
PEAK_MAX = 0.98              # [spec] clip-free: no sample at full scale
# 20 Hz one-pole DC blocker after the amp stages [estimated, standard value]:
# the C1 tanh saturation has an asymmetric asymptote pair, so a loud sustained
# section gets a small negative DC component (measured 3.8e-3 FS on the shifts
# render, -48 dBFS, 19 LSB, before this stage); an audio file must not carry it.
DC_BLOCK_FC_HZ = 20.0

# --- 1. reverb ------------------------------------------------------------
REVERB_WET_DEFAULT = 0.12    # [spec] sim.reverb_wet default
C_AMB = 343.0                # [literature] speed of sound at 20 C, 1 atm
# Early reflections off the road surface / car body / roadside, as
# (perpendicular distance of the reflecting plane [m], level [dB], one-pole
# cutoff [Hz]).  extra path = 2 * distance, delay = 2 * distance / c.  Every
# tap is a one-pole low-passed impulse (asphalt absorption grows with range).
# All five rows [estimated] from a typical 1 m / 0.35 m road-level mic setup.
REVERB_TAPS = (
    (0.50, -9.0, 4000.0),    # car body / underbody ~0.5 m off the axis
    (1.00, -13.0, 2500.0),   # asphalt bounce 1 m behind the mic
    (1.70, -17.0, 1800.0),   # asphalt / gravel shoulder
    (2.60, -21.0, 1200.0),   # nearby wall or guard rail
    (3.80, -25.0, 900.0),    # far hard surface
)


# ---------------------------------------------------------------------------
# 2. phase-coherent low shelf (RBJ audio-EQ-cookbook low shelf, 2nd order)
# ---------------------------------------------------------------------------
def shelf_coeffs(fs=48000, fc=SHELF_FC_HZ, gain_db=SHELF_GAIN_DB, S=SHELF_SLOPE):
    """(b0, b1, b2, a1, a2) of the low-shelf biquad (a0 normalised to 1).

    A causal *minimum-phase* linear filter applied identically to every
    channel: it cannot move an inter-channel delay and it cannot alter the
    harmonic phase relationships (the coherent sum is filtered as a waveform,
    not per-harmonic), hence "phase-coherent".
    """
    A = 10.0 ** (gain_db / 40.0)
    w0 = 2.0 * np.pi * fc / fs
    cw, sw = np.cos(w0), np.sin(w0)
    alpha = 0.5 * sw * np.sqrt((A + 1.0 / A) * (1.0 / S - 1.0) + 2.0)
    sq = 2.0 * np.sqrt(A) * alpha
    b0 = A * ((A + 1.0) - (A - 1.0) * cw + sq)
    b1 = 2.0 * A * ((A - 1.0) - (A + 1.0) * cw)
    b2 = A * ((A + 1.0) - (A - 1.0) * cw - sq)
    a0 = (A + 1.0) + (A - 1.0) * cw + sq
    a1 = -2.0 * ((A - 1.0) + (A + 1.0) * cw)
    a2 = (A + 1.0) + (A - 1.0) * cw - sq
    return (b0 / a0, b1 / a0, b2 / a0, a1 / a0, a2 / a0)


def shelf_response(f, fs=48000, fc=SHELF_FC_HZ, gain_db=SHELF_GAIN_DB, S=SHELF_SLOPE):
    """Complex frequency response of the shelf at f [Hz] (for tests / docs)."""
    b0, b1, b2, a1, a2 = shelf_coeffs(fs, fc, gain_db, S)
    z = np.exp(-1j * 2.0 * np.pi * np.asarray(f, float) / fs)
    return (b0 + b1 * z + b2 * z * z) / (1.0 + a1 * z + a2 * z * z)


def shelf(x, fs=48000, fc=SHELF_FC_HZ, gain_db=SHELF_GAIN_DB, S=SHELF_SLOPE):
    """Apply the low shelf to x (n,) mono or (n, 2) stereo (direct form II T)."""
    b0, b1, b2, a1, a2 = shelf_coeffs(fs, fc, gain_db, S)
    x = np.asarray(x, float)
    if x.ndim == 1:
        return _shelf_1d(x, b0, b1, b2, a1, a2)
    return np.stack([_shelf_1d(x[:, c], b0, b1, b2, a1, a2)
                     for c in range(x.shape[1])], axis=1)


def _shelf_1d(x, b0, b1, b2, a1, a2):
    y = np.empty_like(x)
    z1 = z2 = 0.0
    for i in range(len(x)):
        xi = float(x[i])
        yi = b0 * xi + z1
        z1 = b1 * xi - a1 * yi + z2
        z2 = b2 * xi - a2 * yi
        y[i] = yi
    return y


# ---------------------------------------------------------------------------
# 3. soft-knee capsule saturation above 115 dB SPL
# ---------------------------------------------------------------------------
def sat_levels(spl_ref_db=SPL_REF_DEFAULT, knee_db=SAT_KNEE_SPL_DB,
               ceil_db=SAT_CEIL_SPL_DB):
    """(A_knee, A_ceil) in Pa peak amplitude of a sine at knee_db / ceil_db."""
    return (float(np.sqrt(2.0) * P_REF * 10.0 ** (knee_db / 20.0)),
            float(np.sqrt(2.0) * P_REF * 10.0 ** (ceil_db / 20.0)))


def saturate(x, spl_ref_db=SPL_REF_DEFAULT, knee_db=SAT_KNEE_SPL_DB,
             ceil_db=SAT_CEIL_SPL_DB):
    """C1 soft-knee saturator: identity below A_knee, tanh knee up to A_ceil.

    For |x| <= A_knee the sample is untouched (gain 1, no discontinuity); above
    it the output is ``A_knee + (A_ceil - A_knee) * tanh((|x| - A_knee) /
    (A_ceil - A_knee))``, which is strictly increasing, has unit slope at the
    knee and saturates at A_ceil < full scale, so the stage can never produce a
    clipped sample.  Odd symmetry -> no DC.
    """
    ak, ac = sat_levels(spl_ref_db, knee_db, ceil_db)
    x = np.asarray(x, float)
    ax = np.abs(x)
    span = ac - ak
    y = np.where(ax <= ak, ax, ak + span * np.tanh((ax - ak) / span))
    return np.sign(x) * y


# ---------------------------------------------------------------------------
# 4. slow-attack broadcast compressor (stereo-linked detector)
# ---------------------------------------------------------------------------
def compress(x, fs=48000, attack_s=COMP_ATTACK_S, release_s=COMP_RELEASE_S,
             ratio=COMP_RATIO, thresh_db=COMP_THRESH_DB, makeup_db=COMP_MAKEUP_DB):
    """Feed-forward peak/RMS compressor on a smoothed power detector.

    Detector: p2 = max over channels of x^2, one-pole smoothed in the power
    domain with tau = attack_s while rising and release_s while falling
    (coefficient ``1 - exp(-1/(tau fs))``, the exact exponential step response).
    Static curve: over = max(L - thresh, 0), L = 10 log10(p2 / P_REF^2) in dB
    SPL, gain reduction = over * (1 - 1/ratio), applied to every channel with
    the same gain (linked), so the inter-channel level and delay differences
    of the dry stereo pair are preserved exactly by this stage.

    Returns (y, info) with the smallest applied gain reduction and the mean.
    """
    x = np.asarray(x, float)
    stereo = x.ndim == 2
    p2_in = x ** 2
    if stereo:
        p2_in = p2_in.max(axis=1)
    ca = 1.0 - np.exp(-1.0 / (max(attack_s, 1e-6) * fs))
    cr = 1.0 - np.exp(-1.0 / (max(release_s, 1e-6) * fs))
    n = len(p2_in)
    g = np.empty(n)
    p2 = 0.0
    mk = 10.0 ** (makeup_db / 20.0)
    thr = float(thresh_db)
    k = 1.0 - 1.0 / float(ratio)
    gr_max = 0.0
    gr_sum = 0.0
    for i in range(n):
        v = float(p2_in[i])
        p2 += (ca if v > p2 else cr) * (v - p2)
        L = 10.0 * np.log10(max(p2, 1e-30) / (P_REF * P_REF))
        over = L - thr
        gr = over * k if over > 0.0 else 0.0
        if gr > gr_max:
            gr_max = gr
        gr_sum += gr
        g[i] = 10.0 ** ((makeup_db - gr) / 20.0)
    if stereo:
        y = x * g[:, None]
    else:
        y = x * g
    return y, {"gr_max_db": float(gr_max), "gr_mean_db": float(gr_sum / max(n, 1)),
               "makeup_db": float(makeup_db),
            "dc_block_fc_hz": DC_BLOCK_FC_HZ,
            "dc_block_fc_hz": DC_BLOCK_FC_HZ, "thresh_db": float(thresh_db),
               "ratio": float(ratio)}


# ---------------------------------------------------------------------------
# 1. documented outdoor / asphalt early-reflection impulse response
# ---------------------------------------------------------------------------
def reverb_ir(fs=48000, c_amb=C_AMB, taps=REVERB_TAPS):
    """Documented early-reflection IR built from ``taps`` (no randomness).

    Each row (distance_m, level_db, cutoff_hz) of ``REVERB_TAPS`` contributes a
    one-pole low-passed impulse at delay ``2 * distance_m / c_amb``: the
    reflecting plane is ``distance_m`` off the direct path, so the extra path
    is twice that.  The IR is normalised to unit energy (sum h^2 = 1), which
    makes ``wet`` a true energy mix rather than a level boost.

    Returns (ir, taps) where ``taps`` is a list of dicts
    {distance_m, delay_ms, level_db, cutoff_hz, sample} for docs/tests.
    """
    max_d = max(t[0] for t in taps)
    n = int(np.ceil(2.0 * max_d / c_amb * fs)) + int(0.010 * fs)
    ir = np.zeros(n)
    info = []
    for dist, lvl_db, fc in taps:
        d_s = max(int(round(2.0 * dist / c_amb * fs)), 1)
        a = float(np.exp(-2.0 * np.pi * fc / fs))      # one-pole pole radius
        m = min(int(np.ceil(np.log(1e-4) / np.log(max(a, 1e-6)))), n - d_s)
        if m <= 0:
            continue
        h = (1.0 - a) * a ** np.arange(m)
        ir[d_s:d_s + m] += 10.0 ** (lvl_db / 20.0) * h
        info.append({"distance_m": float(dist), "delay_ms": 1e3 * d_s / fs,
                     "level_db": float(lvl_db), "cutoff_hz": float(fc),
                     "sample": int(d_s)})
    e = float(np.sum(ir ** 2))
    if e > 0.0:
        ir = ir / np.sqrt(e)
    return ir, info


def apply_reverb(x, fs=48000, wet=REVERB_WET_DEFAULT, ir=None):
    """Mix ``wet`` of the reverb (unit-energy IR, same on both channels).

    y = (1 - wet) * x + wet * conv(x, ir)[:len(x)].  ``wet <= 0`` returns x
    unchanged (exact bypass: the raw array is returned, not a copy-scaled one).
    """
    x = np.asarray(x, float)
    wet = float(wet)
    if wet <= 0.0:
        return x
    if ir is None:
        ir, _ = reverb_ir(fs)
    if x.ndim == 1:
        y = np.convolve(x, ir)[:len(x)]
    else:
        y = np.stack([np.convolve(x[:, c], ir)[:len(x)] for c in range(x.shape[1])],
                     axis=1)
    return (1.0 - wet) * x + wet * y


# ---------------------------------------------------------------------------
# DC blocker
# ---------------------------------------------------------------------------
def dc_block(x, fs=48000, fc=DC_BLOCK_FC_HZ):
    """First-order DC blocker y[n] = x[n] - x[n-1] + R y[n-1], R = exp(-2*pi*fc/fs).

    Applied per channel after the amp stages (shelf, saturation, compressor,
    make-up) and before the peak guard.  At 20 Hz the pole is two decades below
    the 150 Hz firing content and 0.1 dB down at 400 Hz, so it removes only the
    offset the asymmetric saturation creates; the same filter runs on both
    channels, so the inter-channel phase relation is untouched.
    """
    x = np.asarray(x, float)
    if x.ndim == 2:
        return np.stack([dc_block(x[:, i], fs, fc) for i in range(x.shape[1])], axis=1)
    if not x.size:
        return x.copy()
    R = float(np.exp(-2.0 * np.pi * fc / fs))
    # one-pole recurrence written out so the JS mirror (mDcBlock) runs the same
    # arithmetic in the same order (no scipy dependency: numpy only)
    y = np.empty_like(x)
    px = 0.0
    py = 0.0
    for i in range(x.size):
        v = float(x[i])
        py = v - px + R * py
        px = v
        y[i] = py
    return y


# ---------------------------------------------------------------------------
# levels / statistics
# ---------------------------------------------------------------------------
def levels(x, fs=48000, spl_ref_db=SPL_REF_DEFAULT):
    """Peak/rms/crest in dBFS (sample units of audio.write_wav) and dB SPL."""
    x = np.asarray(x, float)
    scale = spl_ref_scale(spl_ref_db)
    pk = float(np.max(np.abs(x))) if x.size else 0.0
    rms = float(np.sqrt(np.mean(x ** 2))) if x.size else 0.0
    pk_db = 20.0 * np.log10(max(pk, 1e-12))
    rms_db = 20.0 * np.log10(max(rms, 1e-12))
    return {"peak_dbfs": pk_db - 20.0 * np.log10(scale),
            "rms_dbfs": rms_db - 20.0 * np.log10(scale),
            "crest_db": pk_db - rms_db,
            "spl_db": 20.0 * np.log10(max(rms, 1e-12) / P_REF),
            "peak_pa": pk, "rms_pa": rms}


# ---------------------------------------------------------------------------
# full chain
# ---------------------------------------------------------------------------
def master(x, fs=48000, spl_ref_db=SPL_REF_DEFAULT, reverb_wet=0.0,
           shelf_gain_db=SHELF_GAIN_DB, sat=True, comp=True, makeup_db=COMP_MAKEUP_DB,
           peak_max=PEAK_MAX):
    """Run the mastering chain on x [Pa] ((n,) mono or (n, 2) stereo).

    Returns (y, info): y is the mastered waveform [Pa]; info carries the
    before/after levels, the measured loudness gain and the stage settings.
    """
    x = np.asarray(x, float)
    n = len(x)
    before = levels(x, fs, spl_ref_db)
    info = {"chain": ["reverb", "shelf", "saturation", "compressor", "makeup",
                      "dc_block", "peak_guard"],
            "fs": int(fs), "spl_ref_db": float(spl_ref_db),
            "reverb_wet": float(reverb_wet),
            "shelf_fc_hz": SHELF_FC_HZ, "shelf_gain_db": float(shelf_gain_db),
            "sat_knee_db": SAT_KNEE_SPL_DB, "sat_ceil_db": SAT_CEIL_SPL_DB,
            "comp_attack_s": COMP_ATTACK_S, "comp_release_s": COMP_RELEASE_S,
            "comp_ratio": COMP_RATIO, "comp_thresh_db": COMP_THRESH_DB,
            "makeup_db": float(makeup_db),
            "dc_block_fc_hz": DC_BLOCK_FC_HZ,
            "dc_block_fc_hz": DC_BLOCK_FC_HZ,
            "reverb_taps": len(REVERB_TAPS) if reverb_wet > 0.0 else 0,
            "peak_limited": False,
            "before": before}

    y = x
    if reverb_wet > 0.0:
        y = apply_reverb(y, fs, reverb_wet)
    y = shelf(y, fs, SHELF_FC_HZ, shelf_gain_db, SHELF_SLOPE)
    info["shelf"] = levels(y, fs, spl_ref_db)
    if sat:
        y = saturate(y, spl_ref_db, SAT_KNEE_SPL_DB, SAT_CEIL_SPL_DB)
    ak, ac = sat_levels(spl_ref_db, SAT_KNEE_SPL_DB, SAT_CEIL_SPL_DB)
    info["sat_fraction"] = float(np.mean(np.abs(y) >= ak * 0.999))
    info["sat"] = levels(y, fs, spl_ref_db)
    cinfo = {}
    if comp:
        y, cinfo = compress(y, fs, COMP_ATTACK_S, COMP_RELEASE_S, COMP_RATIO,
                            COMP_THRESH_DB, makeup_db)
    else:
        y = y * 10.0 ** (makeup_db / 20.0)
    info["comp"] = cinfo
    y = dc_block(y, fs, DC_BLOCK_FC_HZ)
    after = levels(y, fs, spl_ref_db)
    # peak guard: a global linked trim, never a sample clip
    if peak_max is not None and after["peak_dbfs"] > 20.0 * np.log10(peak_max):
        trim = peak_max * spl_ref_scale(spl_ref_db) / after["peak_pa"]
        y = y * trim
        info["peak_limited"] = True
        info["peak_trim_db"] = float(20.0 * np.log10(trim))
        after = levels(y, fs, spl_ref_db)
    info["after"] = after
    info["loudness_gain_db"] = float(after["rms_dbfs"] - before["rms_dbfs"])
    info["peak_gain_db"] = float(after["peak_dbfs"] - before["peak_dbfs"])
    info["crest_reduction_db"] = float(before["crest_db"] - after["crest_db"])
    info["n_samples"] = int(n)
    return y, info

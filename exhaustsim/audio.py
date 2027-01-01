"""WAV export, level calibration and simple spectral analysis.

Two sound sources are reported everywhere: the *tonal* part (harmonics of the
firing orders, ``spl_db`` / ``dba``) and the *broadband* flow noise
(``noise.noise_spl_db`` / ``noise_rms_pa``).  The audio you actually hear or
export is the sum of both, and because they are uncorrelated their powers add:

    L_total = 10 log10(10^(L_tonal/10) + 10^(L_noise/10))

``combine_spl`` implements that power sum and is used by the CLI (sweep,
analyze, scan) to report ``total_spl_db`` / ``total_dba`` next to the tonal
numbers.  The broadband A-weighted level is estimated with
``noise_aweight_offset`` — the A-weighting applied to the noise spectrum shape
of ``noise.flow_state`` (peak at f_pk = St * U_mean / D) on a 1/3-octave band
grid — so the number is available per frame without rendering audio; it agrees
with the exact FFT A-weighting of the rendered noise to within ~0.2 dB.
"""
from __future__ import annotations

import numpy as np
import soundfile as sf

from .sweep import FrameData

P_REF = 2e-5

# Nominal 1/3-octave band centres (20 Hz .. 20 kHz) used by the broadband
# A-weighting estimate.  Mirrored in the studio (see web/studio_template.html).
NOISE_BANDS = (25, 31.5, 40, 50, 63, 80, 100, 125, 160, 200, 250, 315, 400, 500,
               630, 800, 1000, 1250, 1600, 2000, 2500, 3150, 4000, 5000, 6300,
               8000, 10000, 12500, 16000, 20000)
F_PK_CLIP = (40.0, 6000.0)   # same clamp noise.flow_noise puts on the shaping


def spl_ref_scale(spl_ref_db: float = 120.0) -> float:
    """Pa per full-scale (0 dBFS <-> spl_ref_db SPL, i.e. rms SPL of a full-scale sine)."""
    return P_REF * 10 ** (spl_ref_db / 20.0)


def spl(x, ref=P_REF):
    rms = float(np.sqrt(np.mean(np.asarray(x) ** 2)))
    return 20 * np.log10(max(rms, 1e-12) / ref)


def a_weight(f):
    f2 = np.asarray(f, float) ** 2
    ra = (12194.0 ** 2 * f2 ** 2) / ((f2 + 20.6 ** 2) *
                                     np.sqrt((f2 + 107.7 ** 2) * (f2 + 737.9 ** 2)) *
                                     (f2 + 12194.0 ** 2))
    return (20 * np.log10(np.maximum(ra, 1e-12)) + 2.00)


def write_wav(path: str, x, fs: int = 48000, spl_ref_db: float = 120.0):
    """Write a float signal [Pa] to a 16-bit WAV using a fixed SPL->dBFS map.

    ``x`` may be mono (n,) or stereo (n, 2).  The mono path is unchanged
    (byte-for-byte what it always was); a stereo array is written as a
    2-channel 48 kHz file, and the reported ``spl_db`` / ``dba`` are those of
    the mid signal ``0.5 (L + R)`` in pascals (the same units as the input,
    so ``spl_db`` keeps its pre-Upgrade-5 meaning).
    """
    gain = 1.0 / spl_ref_scale(spl_ref_db)
    x = np.asarray(x, float)
    y = x * gain
    peak = float(np.max(np.abs(y))) if len(y) else 0.0
    clipped = peak > 0.999
    if clipped:
        y = y / peak * 0.999
    sf.write(path, y.astype(np.float32), fs, subtype="PCM_16")
    mid = x if x.ndim == 1 else x.mean(axis=1)
    return {"path": path, "peak_dbfs": 20 * np.log10(max(peak, 1e-12)),
            "spl_ref_db": spl_ref_db, "clipped": bool(clipped),
            "spl_db": spl(mid), "dba": dba(mid, fs),
            "channels": 1 if y.ndim == 1 else int(y.shape[1])}


def dba(x, fs=48000):
    """A-weighted level of a signal (whole-signal, via FFT)."""
    X = np.fft.rfft(np.asarray(x, float))
    f = np.fft.rfftfreq(len(x), 1.0 / fs)
    f[0] = 1e-3
    X = X * 10 ** (a_weight(f) / 20.0)
    y = np.fft.irfft(X, len(x))
    return spl(y)


def order_analysis(fd: FrameData, i_frame: int, n_show: int = 12):
    """Spectrum at one schedule frame: list of (order, f Hz, dB SPL peak, dB rel)."""
    rpm = float(fd.rpm[i_frame])
    fc = rpm / 120.0
    a = fd.A[i_frame]
    ns = np.arange(1, len(a))
    p_db = 20 * np.log10(np.maximum(np.abs(a[1:]) / P_REF, 1e-12))
    tot_rms = float(np.sqrt(np.sum(np.abs(a[1:]) ** 2) / 2.0))
    order = np.argsort(-np.abs(a[1:]))[:n_show]
    rows = [(int(ns[j]), float(ns[j] * fc), float(p_db[j]), float(p_db[j] - p_db.max()))
            for j in order]
    return {"rpm": rpm, "load": float(fd.load[i_frame]), "dba_est": float(
        10 * np.log10(np.sum(np.abs(a[1:]) ** 2 / 2.0 * 10 ** (a_weight(ns * fc) / 10.0)) / P_REF ** 2) + 0.0),
        "spl_db": float(20 * np.log10(max(tot_rms, 1e-12) / P_REF)), "orders": rows}


def frame_levels(fd: FrameData, fs=48000):
    """Per-frame SPL / dBA from the harmonic amplitudes (no time rendering)."""
    out = []
    for i in range(len(fd.rpm)):
        a = fd.A[i]
        ns = np.arange(1, len(a))
        f = ns * fd.f_cycle[i]
        rms = float(np.sqrt(np.sum(np.abs(a[1:]) ** 2) / 2.0))
        lwa = float(np.sum(np.abs(a[1:]) ** 2 / 2.0 * 10 ** (a_weight(f) / 10.0)))
        out.append(dict(t=float(fd.t[i]), rpm=float(fd.rpm[i]), load=float(fd.load[i]),
                        spl=20 * np.log10(max(rms, 1e-12) / P_REF),
                        dba=10 * np.log10(max(lwa, 1e-30) / P_REF ** 2)))
    return out


# ----------------------------------------------------------------------------
# Tonal + broadband: total levels
# ----------------------------------------------------------------------------
def combine_spl(tonal_db, noise_db):
    """Power (incoherent) sum of two dB levels.

    ``combine_spl(80, 70) == 80.41``.  ``-inf`` (a silent component) is
    neutral, so ``combine_spl(x, -inf) == x``.
    """
    a, b = float(tonal_db), float(noise_db)
    m = max(a, b)
    if m == -np.inf:
        return float("-inf")
    if not np.isfinite(m):        # +inf or NaN
        return float(m)
    return float(m + 10.0 * np.log10(10.0 ** ((a - m) / 10.0)
                                     + 10.0 ** ((b - m) / 10.0)))


def noise_shape_power(f, f_pk):
    """Power spectrum shape of the broadband noise (mirrors noise.flow_noise).

    Amplitude shape is q / (1 + q^2)^2 / (1 + (f/8000)^4) with q = f / f_pk,
    zero below 25 Hz; this returns the power shape.  f_pk is clamped to the
    range flow_noise uses for the shaping filter, so the result matches the
    rendered spectrum.  Keep in step with noise.noise_shape_amplitude.
    """
    from . import noise as _noise
    return _noise.noise_shape_amplitude(f, f_pk) ** 2


def noise_aweight_offset(f_pk):
    """A-weighting offset [dB] of the broadband spectrum (SPL -> dBA).

    Splits the noise power over 1/3-octave bands according to the spectral
    shape, then sums the band powers weighted by the A-weighting at the band
    centre.  Depends only on f_pk = St * U_mean / D, i.e. on the operating point.
    """
    k = 2.0 ** (1.0 / 6.0)
    acc = 0.0
    acc_a = 0.0
    for fc in NOISE_BANDS:
        lo, hi = fc / k, fc * k
        edges = np.geomspace(lo, hi, 5)
        w = float(np.mean(noise_shape_power(edges, f_pk)))
        if w <= 0.0:
            continue
        p2 = w * (hi - lo)
        acc += p2
        acc_a += p2 * 10 ** (a_weight(fc) / 10.0)
    if acc <= 0.0:
        return 0.0
    return float(10.0 * np.log10(acc_a / acc))


def noise_dba(noise_spl_db, f_pk):
    """A-weighted level [dBA] of broadband noise with overall SPL and peak f_pk."""
    return float(noise_spl_db) + noise_aweight_offset(f_pk)


def total_levels(spl_db, dba_db, noise_spl_db, noise_dba_db):
    """(total_spl_db, total_dba) = power sum of the tonal and broadband levels."""
    return (combine_spl(spl_db, noise_spl_db), combine_spl(dba_db, noise_dba_db))


def broadband_frame_levels(fd: FrameData, params: dict):
    """Per-frame broadband level of a rendered schedule, from noise.flow_state.

    Returns a list of dicts ``{t, spl_db, dba, f_pk}``.  Same model as
    noise.flow_noise (which calibrates the rendered noise to this p_rms
    envelope), but available without synthesising audio — this is what the
    browser studio computes per frame.
    """
    from . import noise as _noise
    st = _noise.flow_state(fd, params)
    pr = np.asarray(st["p_rms"], float)
    fpk = np.asarray(st["f_pk"], float)
    out = []
    for i, (p, fp) in enumerate(zip(pr, fpk)):
        s = float(20 * np.log10(max(float(p), 1e-12) / P_REF))
        out.append({"t": float(fd.t[i]) if i < len(fd.t) else 0.0,
                    "spl_db": s, "dba": noise_dba(s, float(fp)),
                    "f_pk": float(fp)})
    return out


def _flow_frames(params: dict, mdot_bank: float, T_port: float, n: int = 2):
    """Minimal FrameData at one steady flow state (for the noise envelope)."""
    return FrameData(t=np.linspace(0.0, 0.02, n), rpm=np.full(n, 1.0),
                     load=np.zeros(n), gear=np.ones(n),
                     A=np.zeros((n, 2), complex), n_orders=np.arange(2),
                     f_cycle=np.full(n, 1.0),
                     mdot_bank=np.full(n, float(mdot_bank)),
                     T_port=np.full(n, float(T_port)))


def broadband_from_flow(params: dict, mdot_bank: float, T_port: float):
    """(noise_spl_db, noise_dba, f_pk) at one steady flow state.

    Only the mean bank flow and the port temperature enter noise.flow_state at
    a steady point, so no engine solve is needed.
    """
    lv = broadband_frame_levels(_flow_frames(params, mdot_bank, T_port), params)[0]
    return lv["spl_db"], lv["dba"], lv["f_pk"]


def shell_at_point(params: dict, rpm: float, load: float):
    """Branch-6 shell-borne broadband level at the mic, or ``None`` if off.

    Only present when the preset carries ``sim.shell`` (absent => the legacy
    path is untouched).  The four octave-ish shell bands of
    :func:`exhaustsim.shell_vib.shell_band_levels` are power-summed (SPL) and
    A-weighted at their band centres 750/1.5k/3k/6k Hz to give a dBA value;
    ``sim.shell.gains_db`` is the calibration knob of spec 4.3 (default 0).
    """
    sh = ((params or {}).get("sim") or {}).get("shell")
    if sh is None:
        return None
    from . import shell_vib as _sv
    lv = _sv.preset_shell_report(params, rpm, load)
    keys = ("band_0_5_1k", "band_1_2k", "band_2_4k", "band_4_8k")
    g = float(sh.get("gains_db", 0.0))
    b = np.array([float(lv[k]) + g for k in keys])
    aw = a_weight(np.array([750.0, 1500.0, 3000.0, 6000.0]))
    spl_db = float(10.0 * np.log10(max(float(np.sum(10.0 ** (b / 10.0))), 1e-30)))
    dba = float(10.0 * np.log10(max(float(np.sum(10.0 ** ((b + aw) / 10.0))), 1e-30)))
    return {"spl_db": spl_db, "dba": dba, "gains_db": g, "bands": lv}


def intake_noise_at_point(params: dict, rpm: float, load: float):
    """Induction (intake) broadband level at the mic, or ``None`` if off.

    Separate additive radiation path (``exhaustsim.intake_noise``); only
    present when the preset sets ``sim.intake_noise.on = true`` (stock preset
    default false), so the legacy path is untouched.
    """
    from . import intake_noise as _inz
    return _inz.at_point(params, rpm, load)


def broadband_at_point(params: dict, rpm: float, load: float):
    """(noise_spl_db, noise_dba, f_pk) at one steady operating point."""
    from .sweep import bank_source, engine_from_dict
    eng = engine_from_dict(params["engine"])
    src = bank_source(eng, float(rpm), float(load))
    ns, nd, fpk = broadband_from_flow(params, src["mdot_bank"], src["T_port"])
    sh = shell_at_point(params, rpm, load)
    if sh is not None:
        ns = combine_spl(ns, sh["spl_db"])
        nd = combine_spl(nd, sh["dba"])
    inz = intake_noise_at_point(params, rpm, load)
    if inz is not None:
        ns = combine_spl(ns, inz["spl_db"])
        nd = combine_spl(nd, inz["dba"])
    return ns, nd, fpk


def format_levels(tonal_spl, tonal_dba, noise_spl, noise_dba, total_spl, total_dba):
    """One-line human-readable summary of tonal + broadband = total."""
    def f(v, spec=".1f"):
        return "—" if not np.isfinite(v) else format(v, spec)
    return (f"level @ mic: tonal {f(tonal_spl)} dB SPL / {f(tonal_dba)} dBA + "
            f"broadband {f(noise_spl)} dB SPL / {f(noise_dba)} dBA = "
            f"total {f(total_spl)} dB SPL / {f(total_dba)} dBA")



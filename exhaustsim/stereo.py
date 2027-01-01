"""True dual-ear stereo observer (EngineLab Realism Upgrade 5, slices 1-2).

There is no panning and no artificial width: the observer is a pair of ears
``EAR_SPACING_M`` apart around the preset's mic position, and EACH ear is
rendered through the full exterior path - its own path length ``r`` per
tailpipe (so its own delay ``r/c`` and its own ``1/r`` decay), its own mouth
directivity angle ``cos_d1`` / ``cos_d2`` (``ka`` directivity in
``exterior.py``) and its own Miki porous-asphalt ground reflection (image
source at ``z = -z_tip``).  The two ears therefore differ only because the
physics of the two observer positions differ.

Slice 2 adds the head itself: a rigid-sphere diffraction model (Brown & Duda
1998, eqs 2-5) gives each ear its own head-shadow low-pass and Woodworth
arrival time, so the far ear is shadowed above ~1.5 kHz the way a real head
does it.  It is a linear per-ear correction on top of the free-field ear
signal (``apply_head_pair``), not a pan: see the "spherical-head" section
below.  With ``--no-hrtf`` the stereo render is the slice-1 free-field pair;
with ``spacing == 0`` there is no interaural baseline, hence no head, and the
two channels stay bit-identical.

How it works: the ear is a lateral move of the observer, i.e. a change of
``sim.mic.offset`` by ``-spacing/2`` (left) and ``+spacing/2`` (right).  Every
consumer of the observer geometry reads ``sim.mic`` - the exhaust tailpipes
(``geometry.build_network``), the intake mouth (``intake.intake_transfer``) and
the block/head structural radiation (``mechanics.block_pressure``) - so
re-rendering the whole chain with the patched preset gives a coherent complex
harmonic sum per ear, phase-exact at every harmonic.  With
``spacing == 0`` the two channels are the same render (identical samples).

The cost is 2x the mono render: the two ears are independent observer
positions, solved once each (in parallel threads when available).
"""
from __future__ import annotations

import copy
import math
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from . import audio, intake_noise, master, noise, overrun, sweep
from .geometry import observer_tails

EAR_SPACING_M = 0.18          # [literature] mean human interaural distance (head width)
C_AMB = 343.0                 # [literature] speed of sound at 20 C

# ---- spherical-head (HRTF) model constants --------------------------------
# All three are the published Brown & Duda (1998) values for an adult head [],
# none of them was fitted to this simulator.
HEAD_RADIUS_M = 0.0875        # [literature] mean adult head radius (Brown & Duda 1998; Kuhn 1977)
HRTF_ALPHA_MIN = 0.1          # [literature] Brown & Duda eq (5) high-frequency shadow floor
HRTF_THETA_MIN_DEG = 150.0    # [literature] Brown & Duda eq (5) shadow-edge angle
HRTF_BANDS_HZ = (500.0, 1000.0, 2000.0, 4000.0, 8000.0)   # report bands


# ---------------------------------------------------------------------------
# observer geometry
# ---------------------------------------------------------------------------
def ear_offsets(spacing=EAR_SPACING_M):
    """(left, right) lateral offsets [m] relative to the preset mic position.

    The listener faces the car from behind (the mic sits ``sim.mic.dist``
    behind the tip plane looking forward), so the left ear is at -y and the
    right ear at +y in the preset's lateral coordinate.
    """
    s = 0.5 * float(spacing)
    return (-s, +s)


def ear_params(params, delta):
    """Deep copy of ``params`` with the observer moved laterally by ``delta`` [m]."""
    p = copy.deepcopy(params)
    mic = p.setdefault("sim", {}).setdefault("mic", {})
    mic["offset"] = float(mic.get("offset", 0.0)) + float(delta)
    return p


def ear_geometries(params, spacing=EAR_SPACING_M, c_amb=C_AMB, fs=48000):
    """Documented per-ear geometry for the preset's tailpipes (no network solve).

    For each ear (``left``, ``right``) and each tailpipe tip (radiating side and
    mirror ghost) this returns the path length ``r``, its delay ``r/c`` in
    samples, the ``1/r`` level, and the same for the ground-reflected path
    ``r2``.  Also the inter-ear differences for every tip: ``dr_m`` (r_right -
    r_left), the delay difference in samples (the ITD that tip alone would
    produce) and the ``1/r`` level difference in dB (the ILD it alone would
    produce, before the reflecting ground and the mouth directivity).

    Sign conventions are the same as :func:`stereo_metrics`: ``itd_samples``
    and ``itd_ground_samples`` are positive when the LEFT ear is the later one
    (i.e. r_left > r_right), negative when the left ear leads (a near-side
    tailpipe on the listener's left, which is the stock preset: the left ear is
    closer, so the geometric ITD is negative and ``ild_db_1_over_r`` is positive
    = left louder).
    """
    out = {"spacing_m": float(spacing), "c_amb": float(c_amb), "fs": int(fs),
           "ears": {}, "tips": []}
    y0 = float(params.get("sim", {}).get("mic", {}).get("offset", 0.0))
    dl, dr = ear_offsets(spacing)
    tl = observer_tails(params, y_mic=y0 + dl)
    tr = observer_tails(params, y_mic=y0 + dr)
    for name, y in (("left", y0 + dl), ("right", y0 + dr)):
        out["ears"][name] = {"y_m": y, "tails": tl if name == "left" else tr}
    for a, b in zip(tl, tr):
        dr_m = b["r"] - a["r"]
        out["tips"].append({
            "side": a["side"], "y_m": a["y"], "r_left_m": a["r"], "r_right_m": b["r"],
            "dr_m": dr_m, "itd_samples": -dr_m / c_amb * fs,
            # 1/r only: p ~ 1/r, so ILD = 20log10(r_right/r_left) (positive = left louder)
            "ild_db_1_over_r": 20.0 * np.log10(b["r"] / a["r"]),
            "r_left_ground_m": a["r2"], "r_right_ground_m": b["r2"],
            "dr_ground_m": b["r2"] - a["r2"],
            "itd_ground_samples": -(b["r2"] - a["r2"]) / c_amb * fs,
        })
    # dominant (near-side) tip: shortest direct path
    near = min(out["tips"], key=lambda t: t["r_left_m"])
    out["nearest_tip"] = near
    out["il_range_db_1_over_r"] = [min(t["ild_db_1_over_r"] for t in out["tips"]),
                                   max(t["ild_db_1_over_r"] for t in out["tips"])]
    out["itd_range_samples"] = [min(t["itd_samples"] for t in out["tips"]),
                                max(t["itd_samples"] for t in out["tips"])]
    return out


# ---------------------------------------------------------------------------
# Upgrade 5 slice 2: spherical-head (HRTF) interaural model
# ---------------------------------------------------------------------------
# The slice-1 ears are two free-field points: their only difference is the
# straight-line geometry (r/c delay, 1/r level, mouth directivity, ground
# reflection), so the predicted ILD stays at the 1/r value (0.2 - 0.7 dB) at
# every frequency.  A real head is an acoustic obstacle: above ~1.5 kHz it
# shadows the far ear, and the interaural delay follows the Woodworth arc
# delay around the sphere rather than the straight chord.  Slice 2 adds that
# physics as a linear per-ear correction on top of the slice-1 waveform.
#
# Model - Brown & Duda, "A structural model for binaural sound synthesis",
# IEEE Trans. Speech Audio Process. 6(5), 1998 (the rigid-sphere structural
# model: interaural arrival time, first-order head-shadow filter, and the
# high-frequency gain alpha(theta) interpolated to alpha_min) for a rigid
# sphere of radius a = HEAD_RADIUS_M:
#
#   w0 = c / a
#   H(s, theta) = (1 + alpha s / (2 w0)) / (1 + s / (2 w0))
#   alpha(theta) = (1 + alpha_min/2) + (1 - alpha_min/2) cos(pi min(theta/theta_min, 1))
#   tau(theta) = -(a/c) cos theta                 for theta <= pi/2
#              =  (a/c) (theta - pi/2)            for theta >  pi/2
#
# ``theta`` is the angle at the head centre between the source direction and
# THAT ear's own axis: theta = 0 is a source straight out along the ear axis
# (that ear is the bright spot: alpha(0) = 2 = +6 dB high-frequency gain),
# theta = pi/2 is the median plane (alpha = 0.757 = -2.4 dB, the shadow starts
# at theta_flat = 77.5 deg where alpha = 1), theta >= theta_min = 150 deg is
# the shadow proper (alpha = alpha_min = 0.1 = -20 dB, clamped there for the
# rest of the back of the head).  The pole of H sits at
# f_p = c/(pi a) = 1.25 kHz, so the shadow turns on about there; |H| -> alpha
# asymptotically.  The arrival-time tau(theta) is the Woodworth arrival time: the
# interaural difference of the two ears is (a/c)(phi + sin phi) for a source
# at azimuth phi from the median plane, which at phi = 90 deg is 0.656 ms =
# 31.5 samples at 48 kHz - the literature value for a human head, and 25%
# more than the straight chord (spacing/c = 0.525 ms) the slice-1 geometry
# gives.
#
# How it is applied: the slice-1 ear waveform is a free-field pressure at the
# ear point, so the head model multiplies it by
#
#     C(w) = H(jw, theta_ear) * exp(-j w * dtau),
#     dtau = tau(theta) + (a/c) cos(theta)
#
# where dtau removes the part of the eq (2) delay that the straight-line
# geometry already contains (a free-field ear of radius a leads the head centre
# by (a/c) cos theta).  dtau is exactly 0 on the lit side (theta <= pi/2) and
# rises to (a/c)(pi/2 - 1) = 0.145 ms at theta = pi (the far-ear arc delay
# beyond the chord).  Because H -> 1 and dtau -> 0 for ka << 1 (f << 625 Hz),
# the slice-1 low-frequency ITD/ILD are left exactly as the geometry produced
# them; the head only acts where a head physically acts.
#
# The direction is that of the dominant (nearest) tailpipe tip [approximation]:
# the ear channel is the coherent sum of both banks' tips, their ground paths,
# the intake mouth and the block radiation, whose azimuths differ.  The
# nearest tip carries most of the energy (1/r^2) and sets the sign and size of
# the interaural cue; docs/research/hrtf_notes.md quantifies the sensitivity
# to that choice.
def head_direction(params):
    """Direction (x forward, y lateral, z up) from the head centre to the
    dominant (nearest) tailpipe tip, and the tip's range."""
    mic = params.get("sim", {}).get("mic", {})
    tp = params.get("exhaust", {}).get("tailpipe", {})
    y0 = float(mic.get("offset", 0.0))
    near = min(observer_tails(params, y_mic=y0), key=lambda t: t["r"])
    d_mic = float(mic.get("dist", 1.0))          # m behind the tip plane
    z_mic = float(mic.get("height", 0.35))
    z_tip = float(tp.get("z_tip", z_mic))
    dy = float(near["y"]) - y0
    dz = z_tip - z_mic
    r = math.sqrt(d_mic ** 2 + dy ** 2 + dz ** 2)
    return {"side": int(near["side"]), "y_m": float(near["y"]), "r_m": r,
            "unit": (d_mic / r, dy / r, dz / r)}


def head_angles(params, spacing=EAR_SPACING_M):
    """(theta_left, theta_right) [rad] angle of incidence at each ear.

    The listener faces the car from behind, so the interaural axis is the
    preset's lateral axis: the left ear's axis is -y and the right ear's +y.
    The angle is measured between the head-centre-to-source direction and
    that ear's axis, so a source on the listener's left gives theta_left <
    pi/2 < theta_right (the right ear is the shadowed one).
    """
    ux, uy, uz = head_direction(params)["unit"]
    c_l = max(-1.0, min(1.0, -uy))
    c_r = max(-1.0, min(1.0, +uy))
    return math.acos(c_l), math.acos(c_r)


def hrtf_alpha(theta):
    """Brown & Duda (1998) head-shadow filter: high-frequency gain of the filter.

    alpha(theta) = (1 + a_min/2) + (1 - a_min/2) cos(pi * min(theta/theta_min, 1))
    = alpha(0) = 2 (+6 dB, the bright spot at the illuminated point of the
    sphere), alpha(pi/2) = 0.757 (-2.4 dB), alpha(theta_min = 150 deg) =
    alpha_min = 0.1 (-20 dB), and alpha_min for theta > theta_min (the back of
    the head stays the deepest shadow: min(theta/theta_min, 1) is clamped).
    """
    th = float(theta)
    th_min = math.radians(HRTF_THETA_MIN_DEG)
    if th <= 0.0:
        return 2.0
    if th >= th_min:
        return HRTF_ALPHA_MIN
    return (1.0 + 0.5 * HRTF_ALPHA_MIN
            + (1.0 - 0.5 * HRTF_ALPHA_MIN) * math.cos(math.pi * th / th_min))


def hrtf_woodworth_delay(theta, a=HEAD_RADIUS_M, c_amb=C_AMB):
    """Brown & Duda (1998) interaural arrival time at the ear surface relative
    to the head centre [s]; negative = that ear leads.

    Lit side (theta <= pi/2): -(a/c) cos theta, the straight chord.  Shadow
    side: the wave creeps round the sphere, (a/c)(theta - pi/2).  The
    interaural difference is the Woodworth ITD (a/c)(phi + sin phi).
    """
    th = float(theta)
    if th <= 0.5 * math.pi:
        return -(a / c_amb) * math.cos(th)
    return (a / c_amb) * (th - 0.5 * math.pi)


def hrtf_delay_correction(theta, a=HEAD_RADIUS_M, c_amb=C_AMB):
    """Arrival-time difference [s] the head model adds on top of the free-field
    ear delay the slice-1 geometry already renders.

    0 for theta <= pi/2 (the free-field ear leads by exactly -(a/c) cos theta),
    (a/c)(theta - pi/2 + cos theta) on the shadow side: up to 0.145 ms at
    theta = pi.  Always >= 0.
    """
    th = float(theta)
    return hrtf_woodworth_delay(th, a, c_amb) + (a / c_amb) * math.cos(th)


def hrtf_shadow_coeffs(theta, fs=48000, a=HEAD_RADIUS_M, c_amb=C_AMB):
    """Bilinear-transform coefficients (b0, b1, a1) of the head-shadow filter.

    y[n] = b0 x[n] + b1 x[n-1] - a1 y[n-1]   (a1 is the *negated* feedback
    coefficient, the same convention as master.py's shelf).  H(s) is
    mapped with s = 2 fs (1 - z^-1)/(1 + z^-1): pole at f_p = c/(pi a) =
    1.25 kHz (|a1| = 0.849 < 1 for every alpha), DC gain 1, high-frequency
    gain alpha.
    """
    alpha = hrtf_alpha(theta)
    beta = 2.0 * c_amb / a                    # 2 w0 [rad/s], eq (3)-(4)
    k = 2.0 * fs
    den = beta + k
    return (beta + alpha * k) / den, (beta - alpha * k) / den, (beta - k) / den


def hrtf_response(theta, f, a=HEAD_RADIUS_M, c_amb=C_AMB):
    """Continuous-time head-shadow response H(j 2 pi f, theta) (no delay)."""
    alpha = hrtf_alpha(theta)
    w0 = c_amb / a
    s = 2j * math.pi * float(f)
    return (1.0 + alpha * s / (2.0 * w0)) / (1.0 + s / (2.0 * w0))


def hrtf_iir_response(theta, f, fs=48000, a=HEAD_RADIUS_M, c_amb=C_AMB):
    """Frequency response of the digital (bilinear) filter actually applied."""
    b0, b1, a1 = hrtf_shadow_coeffs(theta, fs, a, c_amb)
    z1 = complex(math.cos(2.0 * math.pi * f / fs), -math.sin(2.0 * math.pi * f / fs))
    return (b0 + b1 * z1) / (1.0 + a1 * z1)


def _lagrange_weights(nu, n=4):
    """Cubic (4-tap) Lagrange weights for a delay of nu in [0, 1) samples."""
    w = []
    for i in range(n):
        p = 1.0
        for j in range(n):
            if i != j:
                p *= (float(nu) - j) / float(i - j)
        w.append(p)
    return w


def apply_head_shadow(x, fs, theta, delay_corr_s=0.0, a=HEAD_RADIUS_M, c_amb=C_AMB):
    """Apply the spherical-head correction to one ear's free-field waveform.

    Head-shadow IIR (Brown & Duda rigid-sphere filter, causal, unity DC gain) followed by
    the Woodworth arc-delay correction ``delay_corr_s`` (4-tap Lagrange
    fractional delay).  Linearity: filtering a sum equals the sum of the
    filtered parts.
    """
    x = np.asarray(x, float)
    n = len(x)
    b0, b1, a1 = hrtf_shadow_coeffs(theta, fs, a, c_amb)
    y = np.empty(n, float)
    z = 0.0
    for i in range(n):
        xi = float(x[i])
        yi = b0 * xi + z
        z = b1 * xi - a1 * yi
        y[i] = yi
    d = float(delay_corr_s) * fs
    if d > 1e-6:
        m = int(math.floor(d))
        nu = d - m
        out = np.zeros(n, float)
        if nu < 1e-9:
            if m < n:
                out[m:] = y[:n - m]
        else:
            w = _lagrange_weights(nu)
            for k in range(4):
                s = m + k
                if s < n and w[k] != 0.0:
                    out[s:] += w[k] * y[:n - s]
        y = out
    return y


def head_model(params, spacing=EAR_SPACING_M, fs=48000, c_amb=C_AMB, a=HEAD_RADIUS_M):
    """Documented per-ear head-model constants (for the manifest / docs).

    ``enabled`` is False when ``spacing == 0``: with the two ears at the same
    point there is no interaural axis, hence no head, and the channels stay
    bit-identical.
    """
    spacing = float(spacing)
    enabled = spacing > 0.0
    d = head_direction(params)
    th_l, th_r = head_angles(params, spacing)
    f_pole = c_amb / (math.pi * a)
    info = {
        "enabled": bool(enabled),
        "model": "rigid-sphere head shadow, Brown & Duda 1998",
        "head_radius_m": a, "alpha_min": HRTF_ALPHA_MIN,
        "theta_min_deg": HRTF_THETA_MIN_DEG, "c_amb": c_amb,
        "source": {"side": d["side"], "y_m": d["y_m"], "r_m": d["r_m"]},
        "ear_axis": "lateral (left = -y, right = +y)",
        "pole_hz": f_pole,
        "ears": {},
    }
    for name, th in (("left", th_l), ("right", th_r)):
        alpha = hrtf_alpha(th)
        b0, b1, a1 = hrtf_shadow_coeffs(th, fs, a, c_amb)
        tau_bd = hrtf_woodworth_delay(th, a, c_amb)
        tau_ff = -(a / c_amb) * math.cos(th)
        dtau = hrtf_delay_correction(th, a, c_amb)
        info["ears"][name] = {
            "theta_rad": th, "theta_deg": math.degrees(th),
            "alpha": alpha, "hf_gain_db": 20.0 * math.log10(alpha),
            "zero_hz": f_pole / alpha,
            "tau_woodworth_us": tau_bd * 1e6,
            "tau_freefield_us": tau_ff * 1e6,
            "delay_corr_us": dtau * 1e6, "delay_corr_samples": dtau * fs,
            "b": [b0, b1], "a": [1.0, a1],
            "h_db": {str(int(f)): round(20.0 * math.log10(abs(
                        hrtf_iir_response(th, f, fs, a, c_amb))), 3)
                     for f in HRTF_BANDS_HZ},
        }
    info["ild_head_db"] = {
        str(int(f)): round(info["ears"]["left"]["h_db"][str(int(f))]
                           - info["ears"]["right"]["h_db"][str(int(f))], 3)
        for f in HRTF_BANDS_HZ}
    return info


def apply_head_pair(pair, params, spacing=EAR_SPACING_M, fs=48000,
                    c_amb=C_AMB, a=HEAD_RADIUS_M):
    """Apply the head model to a ``(left, right)`` pair of ear waveforms.

    Returns ``(out, info)``.  With ``spacing == 0`` the pair is returned
    unchanged (bit-identical channels): no interaural baseline, no head.
    """
    info = head_model(params, spacing, fs, c_amb, a)
    out = [np.asarray(x, float) for x in pair]
    if not info["enabled"]:
        return out, info
    for k, name in enumerate(("left", "right")):
        e = info["ears"][name]
        out[k] = apply_head_shadow(out[k], fs, e["theta_rad"],
                                   e["delay_corr_us"] * 1e-6, a, c_amb)
    return out, info


# ---------------------------------------------------------------------------
# per-channel audio
# ---------------------------------------------------------------------------
def mix_channel(fd, params, fs=48000, f_max=7000.0, noise_on=True, overrun_on=True,
                noise_gain_db=0.0, direct_audio=False):
    """One observer's full waveform [Pa]: tonal + overrun pops + flow noise.

    Mirrors the CLI's mono mixture stage verbatim (same order of addition, same
    helper calls), so with the preset's own mic position it is bit-identical to
    what ``cmd_sweep`` produced before Upgrade 5.
    """
    if direct_audio:
        sig = sweep.synthesize_direct(fd, fs=fs, f_max=f_max, verbose=False)
        return sig, {}, {"tonal": sig, "pops": None, "noise": None}
    sig = sweep.synthesize(fd, fs=fs, f_max=f_max, verbose=False, params=params)
    parts = {"tonal": sig, "pops": None, "noise": None}
    tonal_spl = audio.spl(sig)
    tonal_dba = audio.dba(sig, fs)
    info = {"tonal_spl_db": tonal_spl, "tonal_dba": tonal_dba}
    if overrun_on:
        pop_sig, popinfo = overrun.overrun_pops(fd, params, tonal=sig, fs=fs, f_max=f_max)
        info["overrun"] = {"pops": popinfo["pops"], "windows": popinfo["windows"]}
        if popinfo["pops"]:
            sig = sig + pop_sig
            parts["pops"] = pop_sig
            info["overrun"]["pop_spl_db"] = round(audio.spl(pop_sig), 1)
            info["overrun"]["pop_peak_pa"] = round(popinfo["peak_pa"], 3)
    noise_spl = noise_dba = float("-inf")
    if noise_on:
        nz, nst = noise.flow_noise(fd, params, fs=fs)
        if noise_gain_db != 0.0:
            nz = nz * (10.0 ** (noise_gain_db / 20.0))
        sig = sig + nz
        parts["noise"] = nz
        noise_spl = audio.spl(nz)
        noise_dba = audio.dba(nz, fs)
        info["noise_spl_db"] = noise_spl
        info["noise_dba"] = noise_dba
        info["noise_rms_pa"] = nst["rms_pa"] * (10.0 ** (noise_gain_db / 20.0))
        if noise_gain_db != 0.0:
            info["td_noise_gain_db"] = noise_gain_db
        if intake_noise.is_on(params):
            # induction noise: separate additive radiation path, mixed into the
            # broadband total like the exhaust flow noise (parts["noise"] holds
            # the combined broadband so total = tonal + noise stays consistent)
            inz, ist = intake_noise.flow_noise(fd, params, fs=fs)
            sig = sig + inz
            parts["intake_noise"] = inz
            info["intake_noise_spl_db"] = audio.spl(inz)
            info["intake_noise_dba"] = audio.dba(inz, fs)
            info["intake_noise_rms_pa"] = ist["rms_pa"]
            nz_tot = nz + inz
            parts["noise"] = nz_tot
            noise_spl = audio.spl(nz_tot)
            noise_dba = audio.dba(nz_tot, fs)
            info["noise_spl_db"] = noise_spl
            info["noise_dba"] = noise_dba
    info["_noise_spl"], info["_noise_dba"] = noise_spl, noise_dba
    return sig, info, parts


def render_ears(params, schedule, fs=48000, frame_dt=0.02, f_max=7000.0, verbose=True,
                batch=None, solver="linear", tdopts=None, spacing=EAR_SPACING_M,
                parallel=True):
    """Render the left and right ear FrameData for one schedule.

    Returns ``(fds, params_list)``; both entries are the same object when
    ``spacing == 0`` (nothing to solve twice).
    """
    dl, dr = ear_offsets(spacing)
    pl = ear_params(params, dl)
    pr = ear_params(params, dr)
    if dl == dr:
        fd = sweep.render(pl, schedule, fs=fs, frame_dt=frame_dt, f_max=f_max,
                          verbose=verbose, batch=batch, solver=solver, tdopts=tdopts)
        return [fd, fd], [pl, pr]
    kw = dict(fs=fs, frame_dt=frame_dt, f_max=f_max, verbose=False, batch=batch,
              solver=solver, tdopts=tdopts)
    if parallel:
        try:
            with ThreadPoolExecutor(max_workers=2) as ex:
                f1 = ex.submit(sweep.render, pl, schedule, **kw)
                f2 = ex.submit(sweep.render, pr, schedule, **kw)
                return [f1.result(), f2.result()], [pl, pr]
        except Exception:
            pass
    return [sweep.render(pl, schedule, **kw), sweep.render(pr, schedule, **kw)], [pl, pr]


# ---------------------------------------------------------------------------
# stereo metrics
# ---------------------------------------------------------------------------
def stereo_metrics(sig, fs=48000, max_lag_s=0.004):
    """Measured inter-channel level and delay difference.

    ILD = 20 log10(rms_left / rms_right) [dB] (positive: left louder).
    ITD: cross-correlation ``c(lag) = sum_t L[t + lag] R[t]``, peak refined by
    a parabola; returned in samples.  A positive ITD means the LEFT channel is
    the delayed one (the right ear leads) - i.e. the source is on the right.
    """
    x = np.asarray(sig, float)
    if x.ndim != 2 or x.shape[1] != 2:
        raise ValueError("stereo_metrics needs an (n, 2) signal")
    L, R = x[:, 0], x[:, 1]
    rl = float(np.sqrt(np.mean(L ** 2)))
    rr = float(np.sqrt(np.mean(R ** 2)))
    ild = 20.0 * np.log10(max(rl, 1e-30) / max(rr, 1e-30))
    n = len(L)
    m = 1 << int(np.ceil(np.log2(2 * n)))
    cc = np.fft.irfft(np.fft.rfft(L, m) * np.conj(np.fft.rfft(R, m)), m)
    ml = int(round(max_lag_s * fs))
    lags = np.arange(-ml, ml + 1)
    vals = cc[lags % m]
    k = int(np.argmax(vals))
    frac = 0.0
    if 0 < k < len(vals) - 1:
        a, b, c = vals[k - 1], vals[k], vals[k + 1]
        den = a - 2.0 * b + c
        if den != 0.0:
            frac = 0.5 * (a - c) / den
    itd = float(lags[k] + frac)
    # normalised correlation at the peak
    denom = float(np.sqrt(np.sum(L ** 2) * np.sum(R ** 2)))
    ncc = float(vals[k] / denom) if denom > 0 else 0.0
    return {"ild_db": float(ild), "itd_samples": itd,
            "itd_us": float(itd / fs * 1e6), "ncc": ncc,
            "rms_left_pa": rl, "rms_right_pa": rr}


def stereo_summary(sig, fs=48000, spl_ref_db=master.SPL_REF_DEFAULT):
    """Levels + stereo metrics of a mastered 2-channel signal (for the manifest)."""
    m = stereo_metrics(sig, fs)
    lv = master.levels(sig, fs, spl_ref_db)
    mid = 0.5 * (sig[:, 0] + sig[:, 1])
    lv_mid = master.levels(mid, fs, spl_ref_db)
    m.update({"mid_spl_db": lv_mid["spl_db"], "mid_rms_dbfs": lv_mid["rms_dbfs"],
              "left_spl_db": master.levels(sig[:, 0], fs, spl_ref_db)["spl_db"],
              "right_spl_db": master.levels(sig[:, 1], fs, spl_ref_db)["spl_db"],
              "peak_dbfs": lv["peak_dbfs"], "rms_dbfs": lv["rms_dbfs"]})
    return m

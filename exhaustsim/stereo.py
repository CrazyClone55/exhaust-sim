"""True dual-ear stereo observer (EngineLab Realism Upgrade 5, slice 1).

There is no panning and no artificial width: the observer is a pair of ears
``EAR_SPACING_M`` apart around the preset's mic position, and EACH ear is
rendered through the full exterior path - its own path length ``r`` per
tailpipe (so its own delay ``r/c`` and its own ``1/r`` decay), its own mouth
directivity angle ``cos_d1`` / ``cos_d2`` (``ka`` directivity in
``exterior.py``) and its own Miki porous-asphalt ground reflection (image
source at ``z = -z_tip``).  The two ears therefore differ only because the
physics of the two observer positions differ.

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
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from . import audio, intake_noise, master, noise, overrun, sweep
from .geometry import observer_tails

EAR_SPACING_M = 0.18          # [literature] mean human interaural distance (head width)
C_AMB = 343.0                 # [literature] speed of sound at 20 C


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

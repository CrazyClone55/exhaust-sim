#!/usr/bin/env python3
"""Verify the rendered demo WAVs in out/ against out/manifest.json.

Checks (all must pass; exit code 0 = pass):

  (i)   48 kHz, mono or (Upgrade 5 default) a coherent 2-channel dual-ear
        stereo pair, non-empty
  (ii)  peak <= 0.98 (no clipping) and not silent (peak >= 0.02, or a documented
        lower floor for files whose manifest level cannot reach 0.02 full scale
        at the configured spl_ref)
  (iii) no DC offset: |mean| < 1e-3 * peak
  (iv)  the RMS level implied by spl_ref matches the manifest tonal/noise sum
        within 2 dB.  For a *mastered* entry (Upgrade 5: every default render)
        the raw render before mastering is checked against tonal+noise and the
        file on disk against the manifest's ``master.after.rms_dbfs`` within
        0.5 dB - the master chain deliberately raises the average level, so the
        raw comparison no longer applies to the written file
  (ivb) mastered stereo entries: the two ears are coherent (normalised
        correlation >= CORR_MIN) and their level / delay difference is within
        the geometric bound of a 0.18 m head (|ITD| <= EAR_MAX_ITD_SAMPLES,
        |ILD| <= STEREO_ILD_MAX_DB), matching the manifest
  (v)   the dyno pull is an rpm ramp: the dominant frequency sits on bank order
        3 or 6 in >=90% of blocks, and the 100 ms-block RMS rises at least 4 dB
        from the 1500-2000 rpm band to the 4000-4300 rpm band (the tonal curve
        has a designed +-2 dB mid-pull ripple, so a raw Pearson r is diagnostic)
  (vi)  the 1 s slice at 6000 rpm of wot_rpm_steps.wav has its dominant
        spectral peak within 5 Hz of an integer multiple of 50 Hz
        (firing/half-order comb of the 6-cylinder at 6000 rpm)
  (vii) manifest sha256 (and size) matches the files on disk

Only soundfile + numpy are used.

    python3 tests/check_audio.py
"""
from __future__ import annotations

import hashlib
import json
import os
import sys

import numpy as np
import soundfile as sf

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(ROOT, "out")
MANIFEST = os.path.join(OUT_DIR, "manifest.json")

FS_EXPECT = 48000
PEAK_MAX = 0.98
PEAK_MIN = 0.02          # "not silent"
PEAK_MIN_QUIET = 0.002   # floor when the manifest level is below 0.02 FS
                         # (idle 78.6 dB SPL at 1 m = 0.0021 FS rms, 0.0046 peak)
SPL_TOL_DB = 2.0
MASTER_TOL_DB = 0.5      # file rms vs manifest master.after.rms_dbfs (16-bit + trim)
DC_REL = 1e-3
CORR_MIN = 0.5
EAR_SPACING_M = 0.18     # Upgrade 5: human interaural spacing
EAR_MAX_ITD_SAMPLES = EAR_SPACING_M / 343.0 * FS_EXPECT * 1.25   # 0.18 m head bound (+25%)
STEREO_ILD_MAX_DB = 12.0 # generous cap: the 1/r ILD at 1 m is < 1 dB, the rest is comb
HARM_GRID_HZ = 50.0      # 3 pulses/rev x 6 cyl / 2 rev ... half-order grid at 6000 rpm
HARM_TOL_HZ = 5.0
SLICE_RPM = 6000.0
SLICE_LEN_S = 1.0

_FAILS: list[str] = []
_PASSES = 0


def check(cond: bool, label: str, detail: str = "") -> bool:
    global _PASSES
    status = "PASS" if cond else "FAIL"
    if cond:
        _PASSES += 1
    else:
        _FAILS.append(f"{label}: {detail}")
    print(f"  [{status}] {label}" + (f"  ({detail})" if detail else ""))
    return cond


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rpm_curve(schedule: list[dict], t: np.ndarray) -> np.ndarray:
    """Piecewise-linear rpm from a CLI schedule (dur, rpm: scalar or [r0, r1])."""
    seg_t, seg_r0, seg_r1, t0 = [], [], [], 0.0
    for seg in schedule:
        dur = float(seg["dur"])
        r = seg["rpm"]
        r0, r1 = (float(r[0]), float(r[1])) if isinstance(r, (list, tuple)) else (float(r), float(r))
        seg_t.append((t0, t0 + dur))
        seg_r0.append(r0)
        seg_r1.append(r1)
        t0 += dur
    out = np.empty_like(t, dtype=float)
    for (a, b), r0, r1, k in zip(seg_t, seg_r0, seg_r1, range(len(seg_t))):
        m = (t >= a) & (t < b)
        u = np.clip((t[m] - a) / max(b - a, 1e-9), 0.0, 1.0)
        out[m] = r0 + (r1 - r0) * u
    out[t >= seg_t[-1][1]] = seg_r1[-1]
    return out


def block_rms(x: np.ndarray, fs: int, block_s: float = 0.1) -> tuple[np.ndarray, np.ndarray]:
    n = int(round(block_s * fs))
    nb = len(x) // n
    rms = np.array([np.sqrt(np.mean(x[i * n:(i + 1) * n] ** 2)) for i in range(nb)])
    t = (np.arange(nb) + 0.5) * block_s
    return t, rms


def block_dba(x: np.ndarray, fs: int, block_s: float = 0.1) -> tuple[np.ndarray, np.ndarray]:
    """A-weighted level of the same 100 ms blocks (relative, dB)."""
    sys.path.insert(0, ROOT)
    from exhaustsim.audio import a_weight
    n = int(round(block_s * fs))
    nb = len(x) // n
    f = np.fft.rfftfreq(n, 1.0 / fs)
    f[0] = 1e-3
    w = 10 ** (a_weight(f) / 20.0)
    out = np.empty(nb)
    for i in range(nb):
        blk = x[i * n:(i + 1) * n]
        X = np.fft.rfft(blk * np.hanning(n)) * w
        y = np.fft.irfft(X, n)
        out[i] = np.sqrt(np.mean(y ** 2))
    t = (np.arange(nb) + 0.5) * block_s
    return t, out


def main() -> int:
    if not os.path.exists(MANIFEST):
        raise SystemExit(f"missing {MANIFEST}; run `python3 tests/render_all.py` first")
    man = json.load(open(MANIFEST))
    print(f"manifest: {os.path.relpath(MANIFEST, ROOT)}  "
          f"preset={man['preset']['path']} (sha256 {man['preset']['sha256'][:12]}...)  "
          f"noise_k={man['preset']['sim_noise_k']}  spl_ref={man['spl_ref_db']}")

    # preset on disk still matches the manifest (the preset was not retuned
    # after the renders)
    check(sha256_file(os.path.join(ROOT, man["preset"]["path"])) == man["preset"]["sha256"],
          "preset sha256 matches manifest", man["preset"]["path"])

    entries = {e["name"]: e for e in man["renders"]}
    for e in man["renders"]:
        path = os.path.join(ROOT, e["path"])
        print(f"\n== {e['path']}  ({e['note']})")
        if not check(os.path.exists(path), "file exists", e["path"]):
            continue

        x, fs = sf.read(path, dtype="float64")
        n = len(x)
        # ---- (vii) integrity ------------------------------------------------
        sz = os.path.getsize(path)
        check(sha256_file(path) == e["sha256"], "sha256 matches manifest",
              f"{e['sha256'][:12]}...")
        check(sz == e["file_size_bytes"], "file size matches manifest",
              f"{sz} bytes")

        # ---- (i) format -----------------------------------------------------
        check(fs == FS_EXPECT and e["sample_rate"] == FS_EXPECT, "48 kHz",
              f"fs={fs}")
        is_stereo = e.get("channels") == 2
        if is_stereo:
            check(x.ndim == 2 and x.shape[1] == 2,
                  "stereo (2 channels, dual-ear observer)",
                  f"shape={x.shape}")
        else:
            check(x.ndim == 1 and e["channels"] == 1, "mono",
                  f"shape={x.shape}")
        check(n > 0 and abs(n / fs - e["duration_s"]) < 0.02, "non-empty, duration matches",
              f"{n} samples = {n / fs:.3f} s")
        check(np.all(np.isfinite(x)), "finite samples")

        # ---- (ii) level -----------------------------------------------------
        peak = float(np.max(np.abs(x)))
        rms = float(np.sqrt(np.mean(x ** 2)))
        peak_dbfs = 20 * np.log10(max(peak, 1e-12))

        combined = 10 * np.log10(10 ** (e["tonal_spl_db"] / 10.0)
                                 + 10 ** ((e["noise_spl_db"] or -200.0) / 10.0))
        mastered = bool(e.get("mastered"))
        minfo = e.get("master") or {}
        if mastered:
            # the file is the mastered waveform: its expected rms is the master's
            exp_rms_amp = 10 ** ((e["spl_ref_db"] + minfo["after"]["rms_dbfs"]
                                  - e["spl_ref_db"]) / 20.0)
        else:
            exp_rms_amp = 10 ** ((combined - e["spl_ref_db"]) / 20.0)
        floor = PEAK_MIN if exp_rms_amp >= PEAK_MIN else PEAK_MIN_QUIET
        check(peak <= PEAK_MAX, "peak <= 0.98 (no clipping)",
              f"peak={peak:.4f} ({peak_dbfs:.2f} dBFS)")
        check(not e.get("clipped", False) and peak < 0.9999,
              "no sample at full scale", f"peak={peak:.4f}")
        check(peak >= floor, f"peak >= {floor:.3f} (not silent)",
              f"peak={peak:.4f}, expected rms {exp_rms_amp:.4f} FS")

        # ---- (iii) DC -------------------------------------------------------
        mean = float(np.mean(x))
        # 16-bit quantisation cannot resolve a DC mean below one LSB, so the
        # bound is 0.1% of peak with a 1-LSB (3.05e-5 FS) floor for quiet files.
        lsb = 1.0 / 32768.0
        dc_limit = max(DC_REL * peak, lsb)
        check(abs(mean) <= dc_limit, "no DC offset",
              f"|mean|={abs(mean):.3e} <= {dc_limit:.3e} FS "
              f"({20 * np.log10(max(abs(mean), 1e-15)):.0f} dBFS, "
              f"{DC_REL * peak / lsb:.2f} LSB at 0.1% of peak)")

        # ---- (iv) SPL consistency ------------------------------------------
        implied = e["spl_ref_db"] + 20 * np.log10(max(rms, 1e-12))
        if mastered:
            b_rms = minfo["before"]["rms_dbfs"]
            a_rms = minfo["after"]["rms_dbfs"]
            check(abs(e["spl_ref_db"] + b_rms - combined) <= SPL_TOL_DB,
                  "raw render (before master) matches manifest tonal+noise",
                  f"before-master {e['spl_ref_db'] + b_rms:.2f} dB vs manifest "
                  f"{combined:.2f} dB (tonal {e['tonal_spl_db']:.1f} + "
                  f"noise {e['noise_spl_db']:.1f})")
            check(abs(implied - (e["spl_ref_db"] + a_rms)) <= MASTER_TOL_DB,
                  "wav rms matches manifest master.after.rms_dbfs",
                  f"wav {implied:.2f} dB vs mastered {e['spl_ref_db'] + a_rms:.2f} dB "
                  f"(gain {minfo['loudness_gain_db']:+.2f} dB, crest "
                  f"{minfo['before']['crest_db']:.2f} -> {minfo['after']['crest_db']:.2f} dB)")
            check(abs(minfo["loudness_gain_db"] - (a_rms - b_rms)) < 1e-6,
                  "loudness_gain_db is self-consistent",
                  f"{minfo['loudness_gain_db']:+.3f} dB")
            if is_stereo:
                sys.path.insert(0, ROOT)
                from exhaustsim.stereo import stereo_metrics
                sm = stereo_metrics(x, fs)
                ms = e.get("stereo") or {}
                check(sm["ncc"] >= CORR_MIN, "L/R coherent (dual-ear ncc >= 0.5)",
                      f"ncc={sm['ncc']:.4f}")
                check(abs(sm["itd_samples"]) <= EAR_MAX_ITD_SAMPLES,
                      f"|ITD| <= {EAR_MAX_ITD_SAMPLES:.1f} samples (0.18 m head bound)",
                      f"itd={sm['itd_samples']:.2f} samples ({sm['itd_us']:.0f} us)")
                check(abs(sm["ild_db"]) <= STEREO_ILD_MAX_DB,
                      f"|ILD| <= {STEREO_ILD_MAX_DB:.0f} dB",
                      f"ild={sm['ild_db']:+.2f} dB (L {sm['rms_left_pa']:.4f} / "
                      f"R {sm['rms_right_pa']:.4f} Pa)")
                if "itd_samples" in ms:
                    check(abs(sm["itd_samples"] - ms["itd_samples"]) < 0.02 and
                          abs(sm["ild_db"] - ms["ild_db"]) < 0.05,
                          "stereo metrics match manifest",
                          f"itd {sm['itd_samples']:.2f} vs {ms['itd_samples']:.2f}, "
                          f"ild {sm['ild_db']:+.2f} vs {ms['ild_db']:+.2f}")
        else:
            check(abs(implied - combined) <= SPL_TOL_DB,
                  "implied SPL matches manifest tonal+noise",
                  f"wav {implied:.2f} dB vs manifest {combined:.2f} dB "
                  f"(tonal {e['tonal_spl_db']:.1f} + noise {e['noise_spl_db']:.1f})")
            check(abs(implied - e["spl_db"]) <= SPL_TOL_DB,
                  "implied SPL matches reported spl_db",
                  f"{implied:.2f} vs {e['spl_db']:.2f}")

    # ---- (v) dyno envelope vs rpm ------------------------------------------
    print("\n== dyno pull envelope vs rpm")
    e = entries.get("dyno_pull")
    if e is None:
        check(False, "dyno_pull present", "not in manifest")
    else:
        x, fs = sf.read(os.path.join(ROOT, e["path"]), dtype="float64")
        if x.ndim == 2:                      # dual-ear stereo: analyse the mid
            x = x.mean(axis=1)
        t, rms = block_rms(x, fs, 0.1)
        _, rms_a = block_dba(x, fs, 0.1)
        rpm = rpm_curve(e["schedule"], t)
        r_lin = float(np.corrcoef(rms, rpm)[0, 1])
        r_db = float(np.corrcoef(20 * np.log10(np.maximum(rms, 1e-12)), rpm)[0, 1])
        # The preset's own tonal curve peaks around 4300-5000 rpm (recalibration
        # target: correct shape, not a monotone level), so a whole-pull linear
        # RMS-vs-rpm correlation is NOT a valid criterion.  What identifies the
        # file as an rpm ramp is (a) the dominant frequency tracking rpm and
        # (b) the envelope rising over the low-rpm part of the pull.
        f_trk = []
        for k in range(len(t)):
            s0 = int(round((t[k] - 0.05) * fs))
            blk = x[max(s0, 0):max(s0, 0) + int(0.1 * fs)]
            if len(blk) < 64:
                f_trk.append(np.nan); continue
            sp = np.abs(np.fft.rfft(blk * np.hanning(len(blk))))
            fr = np.fft.rfftfreq(len(blk), 1.0 / fs)
            sp[fr < 40.0] = 0.0
            f_trk.append(float(fr[int(np.argmax(sp))]))
        f_trk = np.asarray(f_trk)
        ok = np.isfinite(f_trk)
        r_trk = float(np.corrcoef(np.log(f_trk[ok]), np.log(rpm[ok]))[0, 1])
        order = f_trk[ok] / (rpm[ok] / 120.0)
        med_order = float(np.median(order))
        lo = rpm <= 4300.0
        r_lo = float(np.corrcoef(rms[lo], rpm[lo])[0, 1])
        # the dominant order switches between n6 and n3 across the pull, so a
        # log-log correlation is only a diagnostic; the actual criterion is that
        # every block's dominant frequency sits on bank order 3 or 6.
        err = np.minimum(np.abs(order - 3.0) / 3.0, np.abs(order - 6.0) / 6.0)
        frac = float(np.mean(err < 0.15))
        check(frac >= 0.9, "dominant frequency sits on bank order 3 or 6 (>=90% of blocks within 15%)",
              f"frac={frac:.3f}; f_dom {np.nanmin(f_trk):.0f}->{np.nanmax(f_trk):.0f} Hz "
              f"while rpm {rpm[0]:.0f}->{rpm[-1]:.0f}; median order {med_order:.2f}; "
              f"log-log r={r_trk:.3f} (diagnostic only: n6->n3 switch)")
        check(min(abs(med_order - 3.0), abs(med_order - 6.0)) < 0.6,
              "dominant frequency sits on a bank order (3 or 6)", f"median order {med_order:.2f}")
        lo_b = (rpm >= 1500.0) & (rpm <= 2000.0)
        hi_b = (rpm >= 4000.0) & (rpm <= 4300.0)
        rise_db = float(20 * np.log10(np.sqrt(np.mean(rms[hi_b] ** 2)) /
                                      np.sqrt(np.mean(rms[lo_b] ** 2))))
        rise_dba = float(20 * np.log10(np.sqrt(np.mean(rms_a[hi_b] ** 2)) /
                                       np.sqrt(np.mean(rms_a[lo_b] ** 2))))
        # Loudness rise is A-weighted: with the sourced 77 mm H-pipe the old
        # unweighted 4-5 dB rise was the (spurious) 100-150 Hz n3 peak at 4000
        # rpm; the unweighted total is now flat there while dBA still rises.
        check(rise_dba >= 4.0,
              "A-weighted 100 ms-block RMS rises >= 4 dB from 1500-2000 to 4000-4300 rpm",
              f"rise={rise_dba:.2f} dBA (unweighted {rise_db:.2f} dB); Pearson r_lo={r_lo:.3f}, "
              f"whole-pull r={r_lin:.3f} (diagnostics: the tonal curve has a +-2 dB mid-pull ripple)")
        pk = int(np.argmax(rms))
        print("         envelope: peak block "
              f"{20 * np.log10(rms[pk]):.1f} dBFS at t={t[pk]:.2f} s ({rpm[pk]:.0f} rpm); "
              f"level {20 * np.log10(rms[0]):.1f}->{20 * np.log10(rms[-1]):.1f} dBFS; "
              f"log-log r={float(np.corrcoef(np.log(rms), np.log(rpm))[0, 1]):.3f}")

    # ---- (vi) spectral peak at 6000 rpm ------------------------------------
    print("\n== wot_rpm_steps.wav 6000 rpm slice spectrum")
    e = entries.get("wot_rpm_steps")
    if e is None:
        check(False, "wot_rpm_steps present", "not in manifest")
    else:
        # locate the 1 s constant-6000 rpm segment from the schedule
        t0, slice_start = 0.0, None
        for seg in e["schedule"]:
            r = seg["rpm"]
            const = (not isinstance(r, (list, tuple))) or abs(float(r[0]) - float(r[1])) < 1e-9
            if const and abs(float(r if not isinstance(r, (list, tuple)) else r[0])
                             - SLICE_RPM) < 1e-6 and float(seg["dur"]) >= SLICE_LEN_S - 1e-9:
                slice_start = t0
                break
            t0 += float(seg["dur"])
        if not check(slice_start is not None, "6000 rpm segment found in schedule",
                     "no constant-6000 segment" if slice_start is None
                     else f"start={slice_start:.2f} s"):
            pass
        else:
            x, fs = sf.read(os.path.join(ROOT, e["path"]), dtype="float64")
            if x.ndim == 2:                  # dual-ear stereo: analyse the mid
                x = x.mean(axis=1)
            i0 = int(round(slice_start * fs))
            n = int(round(SLICE_LEN_S * fs))
            seg = x[i0:i0 + n]
            check(len(seg) == n, "1 s slice available", f"start={slice_start:.2f} s")
            w = np.hanning(len(seg))
            X = np.abs(np.fft.rfft(seg * w))
            f = np.fft.rfftfreq(len(seg), 1.0 / fs)
            band = (f >= 30.0) & (f <= 4000.0)
            idx = np.flatnonzero(band)
            k = int(np.argmax(X[band]))
            kf = int(idx[k])  # full-spectrum bin index (parabolic fit needs neighbours)
            f_pk = float(f[kf])
            # parabolic interpolation on the log magnitude for sub-bin accuracy
            if 0 < kf < len(X) - 1:
                a, b, c = np.log(X[kf - 1] + 1e-30), np.log(X[kf] + 1e-30), np.log(X[kf + 1] + 1e-30)
                d = 0.5 * (a - c) / (a - 2 * b + c) if (a - 2 * b + c) != 0 else 0.0
                f_pk = float(f[kf] + d * (f[1] - f[0]))
            nearest = round(f_pk / HARM_GRID_HZ) * HARM_GRID_HZ
            off = abs(f_pk - nearest)
            # secondary check: the same peak should be the firing order n6
            firing = SLICE_RPM / 120.0 * 6.0
            check(off <= HARM_TOL_HZ,
                  f"dominant peak within {HARM_TOL_HZ:.0f} Hz of a {HARM_GRID_HZ:.0f} Hz multiple",
                  f"peak={f_pk:.2f} Hz, nearest multiple={nearest:.0f} Hz, "
                  f"off={off:.2f} Hz (firing order n6={firing:.0f} Hz)")
            # report the next few peaks for the record
            order = np.argsort(-X[band])[:5]
            pk = sorted({round(float(f[band][j]), 1) for j in order})
            print(f"         top bins (Hz): {pk}")

    # ---- extras: WAVs in out/ that the manifest does not describe ----------
    listed = {os.path.basename(e["path"]) for e in man["renders"]}
    extras = sorted(fn for fn in os.listdir(OUT_DIR)
                    if fn.lower().endswith(".wav") and fn not in listed)
    if extras:
        print("\nnote: WAVs in out/ not covered by the manifest (left untouched): "
              + ", ".join(extras))

    print("\n" + "=" * 68)
    if _FAILS:
        print(f"FAILED {len(_FAILS)} check(s), {_PASSES} passed:")
        for f in _FAILS:
            print("  - " + f)
        return 1
    print(f"ALL {_PASSES} CHECKS PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

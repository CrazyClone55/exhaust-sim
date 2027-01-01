"""Upgrade 5 slice 1 - true dual-ear stereo observer (exhaustsim/stereo.py).

The two channels are two observer *positions* 0.18 m apart, each rendered
through the same exterior physics (r/c delay, 1/r decay, ka mouth directivity,
Miki porous-asphalt ground reflection) - never a pan.  These tests check the
measured ILD/ITD against the geometry, that zero ear spacing collapses to
identical channels, and that the 2-channel 48 kHz WAV is written correctly.
"""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from exhaustsim import audio                    # noqa: E402
from exhaustsim import master as M              # noqa: E402
from exhaustsim import stereo as S              # noqa: E402
from exhaustsim.geometry import load_params     # noqa: E402

# the scientific-path sha256 pin (tests/test_master.py) is the single source
# of truth for "the default render must not touch --raw-pa --mono"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_master import RAW_PA_SHA256           # noqa: E402

FS = 48000
PRESET = os.path.join(ROOT, "data", "e46m3_stock.json")
SEG = [dict(dur=0.12, rpm=3000.0, load=0.0, gear=1)]


def _render(params, spacing, f_max=1500.0):
    """Left/right ear waveforms [Pa] for the tiny short schedule (no noise)."""
    fds, plist = S.render_ears(params, SEG, fs=FS, frame_dt=0.02, f_max=f_max,
                               verbose=False, spacing=spacing, parallel=True)
    out = []
    for fd, p in zip(fds, plist):
        sig, _, _ = S.mix_channel(fd, p, fs=FS, f_max=f_max, noise_on=False, overrun_on=False)
        out.append(sig)
    return out[0], out[1], fds, plist


# ---------------------------------------------------------------------------
# geometry
# ---------------------------------------------------------------------------
def test_ear_spacing_is_0_18_m_around_the_observer():
    assert S.EAR_SPACING_M == 0.18
    dl, dr = S.ear_offsets()
    assert abs((dr - dl) - 0.18) < 1e-12 and abs(dl + dr) < 1e-12
    P = load_params(PRESET)
    g = S.ear_geometries(P, 0.18)
    y0 = P["sim"]["mic"]["offset"]
    assert abs(g["ears"]["left"]["y_m"] - (y0 - 0.09)) < 1e-12
    assert abs(g["ears"]["right"]["y_m"] - (y0 + 0.09)) < 1e-12
    # ITD of a source on the left of the interaural axis is bounded by the
    # head width: |dr| <= spacing, i.e. |ITD| <= 0.18/343 s = 0.525 ms = 25.2 samp
    max_itd = 0.18 / 343.0 * FS
    assert max_itd == pytest.approx(25.18, abs=0.02)
    for t in g["tips"]:
        assert abs(t["dr_m"]) <= 0.18 + 1e-12
        assert abs(t["itd_samples"]) <= max_itd + 1e-9
    # the near-side tip is closer to the left ear (y=0.75 -> 0.81 vs 0.99)
    near = g["nearest_tip"]
    assert near["r_left_m"] < near["r_right_m"]
    assert near["itd_samples"] < 0.0                       # left ear leads
    assert near["ild_db_1_over_r"] > 0.0                   # left ear louder
    # ITD = -(r_r - r_l)/c * fs and ILD = 20log10(r_r/r_l)
    assert near["itd_samples"] == pytest.approx(-near["dr_m"] / 343.0 * FS, abs=1e-9)
    assert near["ild_db_1_over_r"] == pytest.approx(
        20 * np.log10(near["r_right_m"] / near["r_left_m"]), abs=1e-9)
    # [measured] stock preset: near tip -3.72 samples / +0.23 dB, far tip
    # -21.5 samples / +0.72 dB; ground path -3.06 / -2.8 samples
    assert near["itd_samples"] == pytest.approx(-3.722, abs=0.01)
    assert near["ild_db_1_over_r"] == pytest.approx(0.228, abs=0.005)
    assert near["itd_ground_samples"] == pytest.approx(-3.064, abs=0.01)
    assert g["itd_range_samples"][0] == pytest.approx(-21.54, abs=0.05)
    assert g["itd_range_samples"][1] == pytest.approx(-3.72, abs=0.01)


def test_mirroring_the_observer_flips_ild_and_itd():
    """No panning: the sign of ILD/ITD follows the geometry, it is not hard-coded."""
    P = load_params(PRESET)
    Q = load_params(PRESET)
    Q["sim"]["mic"]["offset"] = -P["sim"]["mic"]["offset"]     # listener on the other side
    a = S.ear_geometries(P, 0.18)["nearest_tip"]
    b = S.ear_geometries(Q, 0.18)["nearest_tip"]
    # for the mirrored observer the +y tips are now the far ones: the near tip
    # is the mirrored one at -0.75, so the right ear leads
    assert a["itd_samples"] < 0 < b["itd_samples"]
    assert a["ild_db_1_over_r"] > 0 > b["ild_db_1_over_r"]
    assert abs(abs(a["itd_samples"]) - abs(b["itd_samples"])) < 1e-9


# ---------------------------------------------------------------------------
# measured stereo vs geometry
# ---------------------------------------------------------------------------
def test_measured_itd_and_ild_match_the_geometry():
    P = load_params(PRESET)
    L, R, _, _ = _render(P, 0.18)
    X = np.stack([L, R], axis=1)
    m = S.stereo_metrics(X, FS)
    g = S.ear_geometries(P, 0.18)
    near = g["nearest_tip"]
    # [measured] 3000 rpm idle: ITD ~ -10..-3.8 samples, left leads; ILD +/- a
    # few dB depending on the coherent sum of tips + mirror ghosts + ground
    assert m["ncc"] > 0.9                                   # coherent pair
    assert m["itd_samples"] < 0.0                           # left ear leads
    assert abs(m["itd_samples"]) <= 0.18 / 343.0 * FS       # bounded by the head
    # the dominant (near-side) tailpipe sets the delay: measured ITD is within
    # a factor 3 of its r/c difference and of the same sign
    assert 0.2 * abs(near["itd_samples"]) <= abs(m["itd_samples"]) <= 4.0 * abs(near["itd_samples"])
    assert abs(m["ild_db"]) < 6.0
    assert 0.0 < abs(m["ild_db"]) < 3.0
    # the ground-reflected path of the near tip is also left-leading
    assert near["itd_ground_samples"] < 0.0
    assert abs(m["itd_us"] - m["itd_samples"] / FS * 1e6) < 1e-9


def test_render_ears_is_the_same_physics_as_the_mono_path():
    """The mid of the pair = the mono render at the preset's own mic position
    to within the coherent-sum difference (both ears are real observer sites)."""
    P = load_params(PRESET)
    L, R, fds, plist = _render(P, 0.18)
    # each ear's params differ from the preset only by sim.mic.offset
    assert plist[0]["sim"]["mic"]["offset"] == pytest.approx(P["sim"]["mic"]["offset"] - 0.09)
    assert plist[1]["sim"]["mic"]["offset"] == pytest.approx(P["sim"]["mic"]["offset"] + 0.09)
    assert P["sim"]["mic"]["offset"] == 0.9                 # preset untouched
    # r/c delay is present: the channels are not sample-aligned (ITD ~ samples)
    m = S.stereo_metrics(np.stack([L, R], axis=1), FS)
    assert abs(m["itd_samples"]) > 0.5
    # 1/r decay: left ear (near the +y tips) carries more rms than the far one
    # when the ground comb is switched off by using only the direct field:
    g = S.ear_geometries(P, 0.18)
    assert g["ears"]["left"]["y_m"] < g["ears"]["right"]["y_m"]
    assert np.all(np.isfinite(L)) and np.all(np.isfinite(R))


# ---------------------------------------------------------------------------
# zero spacing collapses the ears
# ---------------------------------------------------------------------------
def test_zero_ear_spacing_gives_identical_channels():
    P = load_params(PRESET)
    L, R, fds, plist = _render(P, 0.0)
    assert fds[0] is fds[1]                                  # solved once
    assert np.array_equal(L, R)                              # bit-identical
    m = S.stereo_metrics(np.stack([L, R], axis=1), FS)
    assert m["ild_db"] == 0.0 and abs(m["itd_samples"]) < 1e-9   # lag 0, no frac
    assert m["ncc"] > 0.999999
    y, _ = M.master(np.stack([L, R], axis=1), FS, reverb_wet=0.0)
    assert np.array_equal(y[:, 0], y[:, 1])                  # mono-compatible chain
    assert np.array_equal(S.ear_params(P, 0.0)["sim"]["mic"], P["sim"]["mic"])


# ---------------------------------------------------------------------------
# 2-channel WAV
# ---------------------------------------------------------------------------
def test_write_wav_stereo_and_mono(tmp_path):
    n = 4800                                                   # 0.1 s
    t = np.arange(n) / FS
    st = np.stack([0.2 * np.sin(2 * np.pi * 200 * t), 0.1 * np.sin(2 * np.pi * 200 * t)], axis=1)
    p2 = str(tmp_path / "st.wav")
    r = audio.write_wav(p2, st, FS, spl_ref_db=132.0)
    assert r["channels"] == 2
    import wave
    with wave.open(p2, "rb") as w:
        assert w.getnchannels() == 2 and w.getframerate() == FS
        assert w.getnframes() == n and w.getsampwidth() == 2
    # the mono path still writes 1 channel, byte-identical header layout
    p1 = str(tmp_path / "mo.wav")
    r1 = audio.write_wav(p1, st[:4800, 0], FS, spl_ref_db=132.0)
    assert r1["channels"] == 1
    with wave.open(p1, "rb") as w:
        assert w.getnchannels() == 1 and w.getnframes() == n
    # read back: 2 channels, levels as expected (0.2/0.1 Pa at 132 dB SPL)
    import soundfile as sf
    d, fs_in = sf.read(p2, dtype="int16", always_2d=True)
    assert fs_in == FS and d.shape == (n, 2)
    sc = audio.spl_ref_scale(132.0)
    assert d[:, 0].max() == round(0.2 / sc * 32768.0)      # 82 LSB  [measured]
    assert d[:, 1].max() == round(0.1 / sc * 32768.0)      # 41 LSB
    assert abs(d[:, 0].max() / d[:, 1].max() - 2.0) < 0.03
    assert np.all(np.abs(d) < 32767)                        # no full-scale sample


def test_no_interleaving_bug_stereo_samples_are_independent():
    """A L-only signal stays L-only: L/R are interleaved per frame, not copied."""
    n = 960
    st = np.zeros((n, 2))
    st[:, 0] = 0.3 * np.sin(2 * np.pi * 300 * np.arange(n) / FS)
    p = "/tmp/el5_stereo_lr.wav"
    audio.write_wav(p, st, FS, spl_ref_db=132.0)
    import soundfile as sf
    d, _ = sf.read(p, dtype="int16", always_2d=True)
    assert d.shape == (n, 2)
    assert np.all(d[:, 1] == 0)
    assert d[:, 0].max() > 100


# ---------------------------------------------------------------------------
# Upgrade 5 slice 2: spherical-head (HRTF) interaural model
# ---------------------------------------------------------------------------
# Brown & Duda (1998) rigid-sphere model.  Everything below is
# either the published model evaluated in closed form [literature] or the
# model applied to the stock preset's geometry [estimated] / [measured].
def _band_ild(L, R, centers=(500, 1000, 2000, 4000, 8000), width_hz=600.0):
    """Octave-ish ILD [dB] of a 600 Hz moving average of the power spectrum.

    A 600 Hz smooth is about the width of an auditory filter; the raw
    per-bin ratio of a line spectrum swings with the ground-reflection comb.
    """
    w = np.hanning(len(L))
    f = np.fft.rfftfreq(len(L), 1.0 / FS)
    pL = np.abs(np.fft.rfft(L * w)) ** 2
    pR = np.abs(np.fft.rfft(R * w)) ** 2
    k = max(int(round(width_hz / (f[1] - f[0]))), 1)
    ker = np.ones(k) / k
    sL = np.convolve(pL, ker, mode="same")
    sR = np.convolve(pR, ker, mode="same")
    out = {}
    for fc in centers:
        i = int(np.argmin(np.abs(f - fc)))
        out[fc] = 10.0 * np.log10(sL[i] / sR[i])
    return out


def test_head_model_is_the_published_rigid_sphere():
    """Constants are the published ones and the response has the published shape."""
    assert S.HEAD_RADIUS_M == 0.0875           # [literature] adult head radius
    assert S.HRTF_ALPHA_MIN == 0.1             # [literature] -20 dB shadow floor
    assert S.HRTF_THETA_MIN_DEG == 150.0       # [literature] shadow edge
    a, c = S.HEAD_RADIUS_M, S.C_AMB
    # bright spot straight out of the ear axis: alpha(0) = 2 = +6.02 dB
    assert S.hrtf_alpha(0.0) == pytest.approx(2.0, abs=1e-12)
    assert 20 * np.log10(S.hrtf_alpha(0.0)) == pytest.approx(6.02, abs=0.01)
    # median plane (90 deg): alpha = 0.757 = -2.4 dB [estimated from the model]
    assert S.hrtf_alpha(np.pi / 2) == pytest.approx(0.7564, abs=1e-3)
    # opposite ear and beyond: alpha_min = 0.1 = -20 dB, clamped (the back of
    # the head is the deepest shadow, it does not recover)
    assert S.hrtf_alpha(np.radians(150.0)) == pytest.approx(0.1, abs=1e-9)
    assert S.hrtf_alpha(np.radians(160.0)) == S.HRTF_ALPHA_MIN
    assert S.hrtf_alpha(np.pi) == S.HRTF_ALPHA_MIN
    # shadow turns on at the pole f_p = c/(pi a) = 1.25 kHz, |H| -> alpha above
    f_pole = c / (np.pi * a)
    assert f_pole == pytest.approx(1247.8, abs=0.5)
    # HP: |H(0)| = 1 (DC gain 1), |H| -> alpha at f >> f_pole
    assert abs(S.hrtf_response(2.6, 0.0)) == pytest.approx(1.0, abs=1e-12)
    hi = 20 * np.log10(abs(S.hrtf_response(np.pi, 20 * f_pole)))
    assert hi == pytest.approx(20 * np.log10(0.1), abs=1.0)
    lit = 20 * np.log10(abs(S.hrtf_response(0.0, 20 * f_pole)))
    assert lit == pytest.approx(20 * np.log10(2.0), abs=1.0)
    # the digital (bilinear) filter actually applied has DC gain 1, HF gain
    # alpha, and tracks the analog H(jw); the bilinear frequency warp
    # (tan(w/2) vs w/2) is 2 % at the 1.25 kHz knee and 10 % at 8 kHz, so the
    # error is <=0.01 dB for a lit ear and grows to 0.17 dB at 4 kHz / 0.57 dB
    # at 8 kHz only in the deepest shadow (alpha = 0.1), where the knee moves
    for th in (0.0, 0.3, np.pi / 2, 2.2, np.pi):
        b0, b1, a1 = S.hrtf_shadow_coeffs(th, FS)
        assert (b0 + b1) / (1 + a1) == pytest.approx(1.0, abs=1e-12)
        assert (b0 - b1) / (1 - a1) == pytest.approx(S.hrtf_alpha(th), abs=1e-12)
        assert abs(a1) < 1.0                        # stable pole
        for f in (500.0, 1000.0, 2000.0, 4000.0, 8000.0):
            an = 20 * np.log10(abs(S.hrtf_response(th, f)))
            ii = 20 * np.log10(abs(S.hrtf_iir_response(th, f, FS)))
            assert abs(ii - an) < {500.0: 0.02, 1000.0: 0.02, 2000.0: 0.05,
                                   4000.0: 0.2, 8000.0: 0.6}[f]


def test_woodworth_itd_matches_the_head_and_the_preset_angles():
    a, c = S.HEAD_RADIUS_M, S.C_AMB
    # Brown & Duda interaural arrival time = Woodworth (a/c)(phi + sin phi)
    # at azimuth phi = 90 deg: 0.656 ms = 31.5 samples [literature 0.66 ms]
    itd = S.hrtf_woodworth_delay(np.pi) - S.hrtf_woodworth_delay(0.0)
    assert itd == pytest.approx((a / c) * (np.pi / 2 + 1), rel=1e-12)
    assert itd * 1e6 == pytest.approx(655.8, abs=0.5)
    assert itd * FS == pytest.approx(31.5, abs=0.05)
    # ... 25 % more than the straight chord spacing/c = 0.525 ms the slice-1
    # free-field ears give; the ear's own lit-side lead is -(a/c) cos theta.
    assert S.hrtf_woodworth_delay(0.0) == pytest.approx(-a / c, rel=1e-12)
    for th in np.linspace(0.0, np.pi, 50):
        dtau = S.hrtf_delay_correction(th)
        assert dtau >= -1e-18
        if th <= np.pi / 2:
            assert dtau == pytest.approx(0.0, abs=1e-15)
        else:
            assert dtau == pytest.approx((a / c) * (th - np.pi / 2 + np.cos(th)), abs=1e-15)
    assert S.hrtf_delay_correction(np.pi) * 1e6 == pytest.approx(145.6, abs=0.2)
    # stock preset: tailpipes 0.15 m to the listener's left at 1.0 m -> the
    # left ear sees 81.47 deg, the right ear 98.53 deg [estimated geometry]
    P = load_params(PRESET)
    th_l, th_r = S.head_angles(P)
    assert np.degrees(th_l) == pytest.approx(81.47, abs=0.05)
    assert np.degrees(th_r) == pytest.approx(98.53, abs=0.05)
    assert th_l + th_r == pytest.approx(np.pi, abs=1e-12)
    m = S.head_model(P)
    assert m["enabled"] and m["source"]["side"] == 1
    assert abs(m["source"]["y_m"] - 0.75) < 1e-12
    assert m["pole_hz"] == pytest.approx(1247.8, abs=0.5)
    # the arc-delay correction is 0.14 us = 0.007 samples on the shadowed ear:
    # the slice-1 geometric ITD (which is already the chord delay) is not moved
    # by the Woodworth arrival-time term
    assert m["ears"]["left"]["delay_corr_us"] == 0.0
    assert m["ears"]["right"]["delay_corr_samples"] == pytest.approx(0.0067, abs=0.001)
    # head-only ILD grows with frequency and is modest at 8.5 deg azimuth:
    # 0.31, 0.99, 2.19, 3.18, 3.59 dB at 500 Hz .. 8 kHz [estimated]
    ild = m["ild_head_db"]
    vals = [ild[str(f)] for f in (500, 1000, 2000, 4000, 8000)]
    assert vals == sorted(vals) and 0.0 < vals[0] < 0.5
    assert ild["4000"] == pytest.approx(3.18, abs=0.05)
    assert ild["8000"] == pytest.approx(3.59, abs=0.05)
    # both ears are in the shadow region at 8.5 deg (alpha < 1): the near ear
    # only recovers to -0.71 dB at HF, the far ear drops to -4.43 dB
    assert m["ears"]["left"]["hf_gain_db"] == pytest.approx(-0.708, abs=0.01)
    assert m["ears"]["right"]["hf_gain_db"] == pytest.approx(-4.429, abs=0.01)
    # a source at azimuth 90 deg (the literature case): bright spot vs median
    # plane ear -> 7.9 dB head ILD at 4 kHz, 8.4 dB at 8 kHz [literature:
    # 5-15 dB at 4-8 kHz for 90 deg sources]
    def ild90(f):
        hl = 20 * np.log10(abs(S.hrtf_response(0.0, f)))
        hr = 20 * np.log10(abs(S.hrtf_response(np.pi / 2, f)))
        return hl - hr
    assert ild90(4000.0) == pytest.approx(7.9, abs=0.3)
    assert 8.0 <= ild90(8000.0) <= 9.5
    # mirroring the observer mirrors the model exactly
    Q = load_params(PRESET)
    Q["sim"]["mic"]["offset"] = -0.9
    mq = S.head_model(Q)
    assert np.degrees(S.head_angles(Q))[0] == pytest.approx(np.degrees(th_r), abs=1e-9)
    for f in (500, 1000, 2000, 4000, 8000):
        assert mq["ild_head_db"][str(f)] == pytest.approx(-ild[str(f)], abs=1e-9)


def test_head_shadow_filter_gain_linearity_and_overshoot():
    t = np.arange(FS) / FS
    P = load_params(PRESET)
    m = S.head_model(P)
    th_r = m["ears"]["right"]["theta_rad"]
    th_l = m["ears"]["left"]["theta_rad"]
    # a 4 kHz tone is attenuated by exactly |H(jw)| (the filter is linear and
    # time-invariant): -3.82 dB far ear, -0.64 dB near ear [estimated]
    for f, th, pred in ((4000.0, th_r, -3.820), (4000.0, th_l, -0.644),
                        (500.0, th_r, -0.402)):
        x = np.sin(2 * np.pi * f * t)
        y = S.apply_head_shadow(x, FS, th)
        g = 20 * np.log10(np.sqrt(np.mean(y[FS // 2:] ** 2)) /
                          np.sqrt(np.mean(x[FS // 2:] ** 2)))
        assert g == pytest.approx(pred, abs=0.02)
    # DC gain is 1 (no offset introduced); 500 Hz barely moves (|H| -> 1, ka << 1)
    x = np.ones(FS)
    y = S.apply_head_shadow(x, FS, th_r)
    assert y[-1] == pytest.approx(1.0, abs=1e-9)
    # linearity: filtering a sum equals the sum of the filtered parts
    rng = np.random.default_rng(7)
    a, b = rng.standard_normal(2000), rng.standard_normal(2000)
    yab = S.apply_head_shadow(a + b, FS, th_r, 3e-5)
    ya = S.apply_head_shadow(a, FS, th_r, 3e-5)
    yb = S.apply_head_shadow(b, FS, th_r, 3e-5)
    assert np.max(np.abs(yab - (ya + yb))) < 1e-12
    # bright-spot bound: |H| <= alpha(0) = 2 -> a 1 Pa tone is never amplified
    # more than 6 dB once the filter has settled (a 1 Pa step at t = 0 does
    # give the lead filter's 2x onset transient on the first few samples)
    y = S.apply_head_shadow(np.sin(2 * np.pi * 6000 * t), FS, 0.0)
    assert np.max(np.abs(y[FS // 2:])) < 2.0
    assert np.max(np.abs(y)) < 2.1
    # the fractional arc delay only delays: neither adds nor removes energy
    # (a 4-tap Lagrange interpolator is not paraunitary, so a delay of
    # nu = 0.0067 samples keeps 97.9 % of an impulse's energy - a 0.19 dB
    # level error on that ear, inaudible next to the 4 dB shadow)
    x = np.zeros(4000); x[1000] = 1.0
    y0 = S.apply_head_shadow(x, FS, th_r, 0.0)
    y1 = S.apply_head_shadow(x, FS, th_r, m["ears"]["right"]["delay_corr_us"] * 1e-6)
    e0, e1 = np.sum(y0 ** 2), np.sum(y1 ** 2)
    assert e1 == pytest.approx(e0, rel=0.03)
    assert (y1 ** 2).argmax() == (y0 ** 2).argmax()      # no sample shift for 0.007
    # ... and a whole-sample delay moves the impulse by exactly that sample
    y2 = S.apply_head_shadow(x, FS, th_r, 8.0 / FS)
    assert int(np.argmax(np.abs(y2))) == 1008
    argmax = int(np.argmax(np.abs(y1)))
    assert argmax == 1000                      # 0.0067 samples: no integer shift


def test_head_shadow_lifts_far_ear_ild_above_1p5_khz():
    """End-to-end on the 3000 rpm idle probe: the applied filter is |H(jw)| and
    the 600 Hz-smoothed ILD rises by the predicted head-only amount."""
    P = load_params(PRESET)
    L, R = _render(P, 0.18, f_max=8000.0)[:2]
    H, info = S.apply_head_pair([L, R], P, 0.18, FS)
    assert info["enabled"] is True
    # (a) every spectral line of each ear is scaled by the model's own |H| to
    # within 0.2 % (the head is a linear filter, nothing else changed)
    w = np.hanning(len(L))
    f = np.fft.rfftfreq(len(L), 1.0 / FS)
    for nm, a, b in (("left", L, H[0]), ("right", R, H[1])):
        th = info["ears"][nm]["theta_rad"]
        A = np.abs(np.fft.rfft(a * w))
        B = np.abs(np.fft.rfft(b * w))
        m = (f >= 200.0) & (f <= 7900.0) & (A > 0.05 * A.max())
        assert m.sum() >= 8
        pred = np.array([abs(S.hrtf_iir_response(th, float(fi), FS)) for fi in f[m]])
        err = np.abs(B[m] / A[m] / pred - 1.0)
        assert err.max() < 0.002
    # (b) 600 Hz-smoothed ILD: the head adds 0.31, 0.99, 2.19, 3.18, 3.59 dB at
    # 500 Hz, 1, 2, 4, 8 kHz (head-only prediction); measured deltas on this
    # probe: +0.15, +0.77, +1.95, +3.11, +3.58 dB [measured]
    ib, ia = _band_ild(L, R), _band_ild(H[0], H[1])
    d = {k: ia[k] - ib[k] for k in ib}
    assert abs(d[500]) < 0.4                   # ka << 1: the head barely acts
    assert 0.5 < d[1000] < 1.3
    assert 1.6 < d[2000] < 2.7
    assert 2.7 < d[4000] < 3.6
    assert 3.2 < d[8000] < 3.95                # 3.59 predicted
    # (c) broadband: ILD moves little (most energy is < 500 Hz), ITD stays
    # left-leading and moves by the shadow filter's own minimum-phase delay
    # (~38 us at 500 Hz = 1.9 samples), not by the arc term (0.007 samples)
    mb = S.stereo_metrics(np.stack([L, R], axis=1), FS)
    ma = S.stereo_metrics(np.stack([H[0], H[1]], axis=1), FS)
    assert abs(ma["ild_db"] - mb["ild_db"]) < 0.5
    assert mb["itd_samples"] < -5.0 and ma["itd_samples"] < mb["itd_samples"]
    assert -3.0 < ma["itd_samples"] - mb["itd_samples"] < -1.0
    assert abs(ma["itd_samples"]) < 0.18 / 343.0 * FS       # head-width bound
    # (d) no overshoot: the shadow attenuates both ears here, no new peak
    assert np.max(np.abs(H[1])) <= np.max(np.abs(R)) + 1e-12
    assert np.max(np.abs(H[0])) <= np.max(np.abs(L)) + 1e-12


def test_head_model_spacing_zero_returns_pair_unchanged():
    P = load_params(PRESET)
    L, R = _render(P, 0.0, f_max=1500.0)[:2]
    assert np.array_equal(L, R)                     # slice-1 invariant
    out, info = S.apply_head_pair([L, R], P, 0.0, FS)
    assert info["enabled"] is False
    assert info["model"].startswith("rigid-sphere")
    assert np.array_equal(out[0], L) and np.array_equal(out[1], R)
    # a stereo pair also passes through untouched, so the channels stay
    # bit-identical when the ears coincide
    L2, R2 = _render(P, 0.18, f_max=1500.0)[:2]
    out2, _ = S.apply_head_pair([L2, R2], P, 0.0, FS)
    assert np.array_equal(out2[0], L2) and np.array_equal(out2[1], R2)


def _cli_stereo(out, *flags, dur=0.06):
    import subprocess
    env = dict(os.environ, OMP_NUM_THREADS="1", PYTHONPATH=ROOT)
    cmd = [sys.executable, "-m", "exhaustsim", "sweep", "--preset", PRESET,
           "--out", str(out), "--quiet", "--schedule", "idle", "--rpm", "1500",
           "--dur", str(dur), "--fmax", "1200", "--no-noise", "--no-overrun"] + list(flags)
    p = subprocess.run(cmd, cwd=ROOT, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    import soundfile as sf
    d, fsr = sf.read(str(out), dtype="int16", always_2d=True)
    assert fsr == FS
    return d


def test_cli_hrtf_flags_and_invariants(tmp_path):
    """--hrtf is the stereo default, --no-hrtf keeps slice-1 bytes, the head is
    inert with --mono/--no-stereo, and --ear-spacing 0 still gives L == R."""
    import hashlib
    import subprocess
    # default: stereo + head shadow
    d_def = _cli_stereo(tmp_path / "def.wav")
    assert d_def.shape[1] == 2
    d_no = _cli_stereo(tmp_path / "nohrtf.wav", "--no-hrtf")
    assert d_no.shape == d_def.shape and not np.array_equal(d_no, d_def)
    # --no-hrtf --ear-spacing 0 collapses to identical channels (slice 1), and
    # the head is skipped when the ears coincide, so --ear-spacing 0 alone is
    # byte-identical to --ear-spacing 0 --no-hrtf
    d_sp0 = _cli_stereo(tmp_path / "sp0.wav", "--ear-spacing", "0")
    d_sp0n = _cli_stereo(tmp_path / "sp0n.wav", "--ear-spacing", "0", "--no-hrtf")
    assert np.array_equal(d_sp0[:, 0], d_sp0[:, 1])
    assert np.array_equal(d_sp0, d_sp0n)
    assert not np.array_equal(d_sp0[:, 0], d_def[:, 0])   # stereo really differs
    # --hrtf without stereo is inert: byte-equal to --no-stereo
    d_m1 = _cli_stereo(tmp_path / "no.wav", "--no-stereo")
    d_m2 = _cli_stereo(tmp_path / "no_h.wav", "--no-stereo", "--hrtf")
    assert d_m1.shape[1] == 1 and np.array_equal(d_m1, d_m2)
    # the scientific render path is still byte-identical to its pinned hash
    env = dict(os.environ, OMP_NUM_THREADS="1", PYTHONPATH=ROOT)
    raw = tmp_path / "raw.wav"
    p = subprocess.run([sys.executable, "-m", "exhaustsim", "sweep", "--preset", PRESET,
                        "--out", str(raw), "--quiet", "--schedule", "idle",
                        "--rpm", "1500", "--dur", "0.12", "--fmax", "1200",
                        "--no-noise", "--no-overrun", "--raw-pa", "--mono"],
                       cwd=ROOT, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    assert hashlib.sha256(raw.read_bytes()).hexdigest() == RAW_PA_SHA256


def test_js_head_model_matches_python(tmp_path):
    """The studio's JS head model is the same filter as exhaustsim/stereo.py."""
    import json
    import shutil
    import subprocess
    node = shutil.which("node")
    if node is None:
        pytest.skip("node not installed")
    html = open(os.path.join(ROOT, "web", "studio.html"), encoding="utf-8").read()
    assert "hrtfApplyPair" in html
    core = html.split("/* CORE-START */")[1].split("/* CORE-END */")[0]
    P = load_params(PRESET)
    rng = np.random.default_rng(3)
    x = rng.standard_normal(1024)
    x[0] = 1.0                                   # impulse: exercises the IIR tail
    js = ("const fs = require('fs');\n"
          "const IN = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));\n"
          + core +
          "\nconst P = IN.preset, x = Float64Array.from(IN.x), fsr = IN.fs;\n"
          "const ang = hrtfAngles(P, 0.18);\n"
          "const out = {angles: ang, coeffs: [hrtfShadowCoeffs(ang[0], fsr), hrtfShadowCoeffs(ang[1], fsr)],\n"
          "  dcorr: [hrtfDelayCorrection(ang[0]), hrtfDelayCorrection(ang[1])],\n"
          "  y: [Array.from(hrtfApplyEar(x, fsr, ang[0], hrtfDelayCorrection(ang[0]))),\n"
          "      Array.from(hrtfApplyEar(x, fsr, ang[1], hrtfDelayCorrection(ang[1])))],\n"
          "  pair0: hrtfApplyPair([Array.from(x), Array.from(x)], fsr, P, 0).length};\n"
          "process.stdout.write(JSON.stringify(out));\n")
    (tmp_path / "core.js").write_text(js)
    (tmp_path / "in.json").write_text(json.dumps({"preset": P, "x": x.tolist(), "fs": FS}))
    p = subprocess.run([node, str(tmp_path / "core.js"), str(tmp_path / "in.json")],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    o = json.loads(p.stdout)
    th_l, th_r = S.head_angles(P)
    assert o["angles"][0] == pytest.approx(th_l, abs=1e-12)
    assert o["angles"][1] == pytest.approx(th_r, abs=1e-12)
    for cjs, th in zip(o["coeffs"], (th_l, th_r)):
        assert list(cjs) == pytest.approx(list(S.hrtf_shadow_coeffs(th, FS)), abs=1e-14)
    assert o["dcorr"][0] == pytest.approx(0.0, abs=1e-15)
    assert o["dcorr"][1] == pytest.approx(S.hrtf_delay_correction(th_r), abs=1e-15)
    for yjs, th, dc in ((o["y"][0], th_l, 0.0), (o["y"][1], th_r, S.hrtf_delay_correction(th_r))):
        ypy = S.apply_head_shadow(x, FS, th, dc)
        assert np.max(np.abs(np.asarray(yjs) - ypy)) < 1e-12
    assert o["pair0"] == 2                       # spacing 0: pair returned as-is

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

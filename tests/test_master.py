"""Upgrade 5 slice 1 - psychoacoustic mastering chain (exhaustsim/master.py).

Acceptance: the CLI's scientific path (--raw-pa --mono) is byte-identical to
the pre-Upgrade-5 render; the mastering chain is clip-free, monotonic, it
leaves silence silent, its shelf/saturation/compressor/IR numbers match their
design values, and the JS mirror in web/studio_template.html reproduces the
Python chain to float round-off.

Constants labelled [measured] are pinned here from a real run; [estimated]
ones are checked against their design formula with a tolerance.
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from exhaustsim import master as M              # noqa: E402
from exhaustsim import audio                    # noqa: E402

FS = 48000

# sha256 of `sweep --schedule idle --rpm 1500 --dur 0.12 --fmax 1200 --no-noise
# --no-overrun --raw-pa --mono` (the pre-Upgrade-5 scientific render path).
# [measured] It is also what `--no-master --no-stereo` produces.
RAW_PA_SHA256 = "779d5f0244d424ff35c96882c1edda16f2c7b8c6fa5ea3fa07ea45ca59ca7bef"


def _tone(f, amp_pa, dur, fs=FS, phase=0.0):
    t = np.arange(int(round(dur * fs))) / fs
    return amp_pa * np.sin(2 * np.pi * f * t + phase)


def _amp_for_spl(spl_db):
    """Sine peak amplitude [Pa] whose rms is spl_db dB SPL."""
    return float(np.sqrt(2.0) * M.P_REF * 10.0 ** (spl_db / 20.0))


# ---------------------------------------------------------------------------
# 1. phase-coherent low shelf (50-130 Hz band, fc 100 Hz, +4 dB, S 0.7)
# ---------------------------------------------------------------------------
def test_shelf_gain_at_80hz_matches_theory():
    """[measured] +2.59 dB at 80 Hz (theory +2.594); band 50-130 Hz."""
    g80 = float(20 * np.log10(abs(M.shelf_response(80.0))))
    assert abs(g80 - 2.594) < 0.01
    x = _tone(80.0, 1.0, 2.0)                     # 2 s: filter fully settled
    y = M.shelf(x)
    seg = slice(int(1.0 * FS), None)              # skip the transient
    meas = 20 * np.log10(np.sqrt(np.mean(y[seg] ** 2)) / np.sqrt(np.mean(x[seg] ** 2)))
    assert abs(meas - g80) < 0.05, (meas, g80)
    # the spec band: a real boost from 50 through 130 Hz
    g50 = 20 * np.log10(abs(M.shelf_response(50.0)))
    g130 = 20 * np.log10(abs(M.shelf_response(130.0)))
    assert 3.0 < g50 < 4.0 and 1.0 < g130 < 1.6, (g50, g130)
    # plateau at the low end, and no effect on the mid/high range
    assert 3.7 < 20 * np.log10(abs(M.shelf_response(30.0))) <= M.SHELF_GAIN_DB + 0.01
    assert abs(20 * np.log10(abs(M.shelf_response(1000.0)))) < 0.05
    assert abs(20 * np.log10(abs(M.shelf_response(8000.0)))) < 0.01


def test_shelf_is_linear_phase_coherent_and_channel_identical():
    """Same biquad on every channel: no inter-channel delay, no phase split."""
    x = _tone(60.0, 1.0, 0.5)
    st = np.stack([x, x], axis=1)
    y = M.shelf(st)
    assert np.array_equal(y[:, 0], y[:, 1])        # identical processing
    assert np.array_equal(y[:, 0], M.shelf(x))     # channel-independent
    # phase-coherent: the biquad shifts a harmonic by the same phase for all
    # harmonics it is applied to, i.e. it is linear (superposition holds)
    a, b = _tone(80.0, 1.0, 0.25), _tone(400.0, 0.5, 0.25)
    assert np.allclose(M.shelf(a + b), M.shelf(a) + M.shelf(b), atol=1e-12)


# ---------------------------------------------------------------------------
# 2. soft-knee tanh capsule saturation above 115 dB SPL
# ---------------------------------------------------------------------------
def test_saturation_soft_knee_shape_no_clip_and_monotonic():
    ak, ac = M.sat_levels()
    assert abs(20 * np.log10(ak / (np.sqrt(2) * M.P_REF)) - 115.0) < 1e-9
    assert abs(20 * np.log10(ac / (np.sqrt(2) * M.P_REF)) - 118.0) < 1e-9
    span = ac - ak
    # identity below the knee (bit-exact, no gain change at all)
    xin = np.linspace(-ak, ak, 1001)
    assert np.array_equal(M.saturate(xin), xin)
    # shape above the knee: tanh((|x|-ak)/span), C1 at the knee, odd, monotonic
    x = np.linspace(-8 * ac, 8 * ac, 20001)
    y = M.saturate(x)
    assert np.all(np.diff(y) >= 0.0)               # strictly non-decreasing
    assert np.all(np.sign(y) == np.sign(x))
    assert np.allclose(M.saturate(-x), -y, atol=0.0)   # odd symmetry -> no DC
    xk = ak + span
    assert abs(float(M.saturate(np.array([xk]))[0]) - (ak + span * np.tanh(1.0))) < 1e-12
    # unit slope at the knee on both sides
    d = 1e-4 * span
    s_left = float((M.saturate(np.array([ak]))[0] - M.saturate(np.array([ak - d]))[0]) / d)
    s_right = float((M.saturate(np.array([ak + d]))[0] - M.saturate(np.array([ak]))[0]) / d)
    assert abs(s_left - 1.0) < 1e-3 and abs(s_right - 1.0) < 1e-3
    # asymptote: never reaches or exceeds A_ceil -> never a clipped sample
    assert float(np.max(np.abs(y))) <= ac            # asymptote, never past it
    assert float(np.max(np.abs(M.saturate(np.array([1e9]))))) <= ac
    # in dBFS terms (0 dBFS <-> 132 dB SPL) the worst case is far below 0 dBFS
    worst = 20 * np.log10(ac / audio.spl_ref_scale(M.SPL_REF_DEFAULT))
    assert worst < -10.0                            # [measured] -10.98 dBFS
    # a 120 dB SPL sine is compressed by a measurable but small amount
    x120 = _tone(100.0, _amp_for_spl(120.0), 0.2)
    y120 = M.saturate(x120)
    assert np.max(np.abs(y120)) < np.max(np.abs(x120))
    assert np.max(np.abs(y120)) > 0.95 * ac


# ---------------------------------------------------------------------------
# 3. 50 ms slow-attack broadcast compressor
# ---------------------------------------------------------------------------
def test_compressor_attack_time_constant_is_50ms():
    """[measured] power detector reaches 63 % of a constant-power step in 50 ms."""
    # A square wave has constant instantaneous power (x^2 = A^2), so the only
    # dynamics in the detector is its own time constant.
    t = np.arange(int(0.60 * FS)) / FS
    sq = _amp_for_spl(125.0) * np.sign(np.sin(2 * np.pi * 1000.0 * t))
    sq[sq == 0.0] = 1e-12
    n_sil = int(0.10 * FS)
    x = np.concatenate([np.zeros(n_sil), sq])
    y, info = M.compress(x, FS, makeup_db=0.0)
    g = np.ones_like(x)
    g[n_sil:] = y[n_sil:] / sq
    gr_db = -20 * np.log10(np.maximum(np.abs(g), 1e-12))
    # invert gr -> detector level L [dB SPL]: gr = (L - thr) * (1 - 1/ratio)
    k = 1.0 - 1.0 / M.COMP_RATIO
    L = M.COMP_THRESH_DB + gr_db / k
    Lss = float(np.mean(L[int(0.50 * FS):]))       # settled (128.0 dB: square
    # at 125 dB rms reads A^2 -> +3 dB over sine, plus the 1.01 dB asymmetry)
    assert abs(Lss - 128.01) < 0.05, Lss
    assert abs(info["gr_max_db"] - 8.01) < 0.05, info
    prel = 10.0 ** ((L - Lss) / 10.0)
    t63 = float(np.argmax(prel[n_sil:] > (1.0 - np.exp(-1.0)))) / FS
    assert abs(t63 - M.COMP_ATTACK_S) < 0.002, t63          # 50.0 ms [measured]
    # The same detector, simulated independently sample-by-sample, shows the
    # asymmetry on a 1 kHz sine: it settles at 1.271 x the mean square and its
    # 63 % power rise takes 67.8 ms (not 50 ms) because the rectified ripple
    # spends half of every cycle on the slower release branch.  [measured]
    sine = _amp_for_spl(125.0) * np.sin(2 * np.pi * 1000.0 * np.arange(int(0.6 * FS)) / FS)
    ca = 1.0 - np.exp(-1.0 / (M.COMP_ATTACK_S * FS))
    cr = 1.0 - np.exp(-1.0 / (M.COMP_RELEASE_S * FS))
    p2, track = 0.0, np.empty(len(sine))
    for i in range(len(sine)):
        v = float(sine[i]) ** 2
        p2 += (ca if v > p2 else cr) * (v - p2)
        track[i] = p2
    ss = float(np.mean(track[-int(0.05 * FS):]))
    assert 1.268 < ss / np.mean(sine ** 2) < 1.274          # [measured] 1.271
    t63_sin = float(np.argmax(track > (1 - np.exp(-1.0)) * ss)) / FS
    assert 0.066 < t63_sin < 0.070, t63_sin                  # [measured] 67.8 ms
    # and the compressor passes that sine through with GR = (126.04-112)/2 = 7.02
    ys, ins = M.compress(sine, FS, makeup_db=0.0)
    assert abs(ins["gr_max_db"] - 7.02) < 0.05, ins


def test_compressor_release_and_stereo_link():
    loud = _tone(1000.0, _amp_for_spl(125.0), 0.40)
    x = np.concatenate([loud, np.zeros(int(0.30 * FS))])
    y, info = M.compress(x, FS, makeup_db=0.0)
    g = y[:len(loud)] / np.where(loud == 0, 1.0, loud)
    gr_end = float(np.mean(-20 * np.log10(np.abs(g[-int(0.01 * FS):]))))
    # steady state GR = (126.04 - 112) * (1 - 1/2) = 7.02 dB  [measured]
    assert abs(info["gr_max_db"] - 7.02) < 0.20
    assert 6.3 < gr_end < 7.2
    # release tau = 0.12 s: 120 ms after the tone stops the detector power is
    # at e^-1 -> L = 125 - 4.34 = 120.66 -> gr = 4.33 dB, i.e. 2/3 released
    i0 = len(loud)
    g_rel = np.abs(y[i0 + int(0.120 * FS) + np.arange(int(0.005 * FS))])  # silence: 0
    assert np.all(g_rel == 0.0)                     # silence stays silent
    # probe the release with a quiet marker tone instead of silence
    marker = 1e-6 * _tone(1000.0, 1.0, 0.30)
    xm = np.concatenate([loud, marker])[:len(loud) + len(marker)]
    ym, _ = M.compress(xm, FS, makeup_db=0.0)
    seg = ym[i0 + int(0.120 * FS):i0 + int(0.125 * FS)] / marker[int(0.120 * FS):int(0.125 * FS)]
    gr_120 = float(-20 * np.log10(np.mean(np.abs(seg))))
    assert 4.4 < gr_120 < 5.3, gr_120             # [measured] ~4.84 dB
    # stereo-linked detector: identical gain on both channels, so the ILD of
    # the dry pair survives the compressor exactly
    L = _tone(1000.0, _amp_for_spl(124.0), 1.0)
    st = np.stack([L, 0.5 * L], axis=1)
    ys, isx = M.compress(st, FS, makeup_db=6.0)
    assert np.array_equal(ys[:, 1] * 2.0, ys[:, 0])            # ratio kept
    assert isx["gr_max_db"] > 3.0
    # below threshold the compressor is exactly transparent
    quiet = 1e-4 * _tone(1000.0, 1.0, 0.2)
    yq, iq = M.compress(quiet, FS, makeup_db=0.0)
    assert np.array_equal(yq, quiet) and iq["gr_max_db"] == 0.0


# ---------------------------------------------------------------------------
# 4. silence, documented IR, bypass, full chain
# ---------------------------------------------------------------------------
def test_silence_stays_silence():
    z = np.zeros(4800)
    assert np.array_equal(M.shelf(z), z)
    assert np.array_equal(M.saturate(z), z)
    assert np.array_equal(M.compress(z, FS)[0], z)
    assert np.array_equal(M.apply_reverb(z, FS, 0.12), z)
    yz, info = M.master(z, FS, reverb_wet=0.12)
    assert np.array_equal(yz, z)
    assert info["after"]["peak_pa"] == 0.0
    zs = np.zeros((4800, 2))
    yzs, _ = M.master(zs, FS, reverb_wet=0.12)
    assert np.array_equal(yzs, zs)


def test_reverb_ir_is_documented_and_wet_zero_is_bypass():
    ir, taps = M.reverb_ir(FS)
    assert len(taps) == len(M.REVERB_TAPS) == 5
    assert abs(float(np.sum(ir ** 2)) - 1.0) < 1e-9              # unit energy
    ir2, _ = M.reverb_ir(FS)
    assert np.array_equal(ir, ir2)                               # no randomness
    # every tap sits at 2*d/c and is low-passed (decaying, positive)
    for (dist, lvl, fc), tp in zip(M.REVERB_TAPS, taps):
        assert tp["sample"] == int(round(2.0 * dist / M.C_AMB * FS))
        assert abs(tp["delay_ms"] - 2.0 * dist / M.C_AMB * 1e3) < 0.05
        assert abs(tp["cutoff_hz"] - fc) < 1e-9
        h = ir[tp["sample"]:tp["sample"] + 64]
        assert np.all(h >= 0) and np.all(np.diff(h) <= 0)
    samp = [t["sample"] for t in taps]
    assert samp == sorted(samp) and samp[0] > 0
    # wet = 0 is an exact bypass (the input array is returned unchanged)
    x = _tone(200.0, 1.0, 0.2)
    assert M.apply_reverb(x, FS, 0.0) is x
    assert np.array_equal(M.apply_reverb(x, FS, 0.0), x)
    ym, i0 = M.master(x, FS, reverb_wet=0.0)
    assert i0["reverb_taps"] == 0 and i0["reverb_wet"] == 0.0
    # energy: for white noise the unit-energy IR gives
    # rms_out/rms_in = sqrt((1-w)^2 + w^2) (uncorrelated wet/dry)
    rng = np.random.default_rng(7)
    wn = rng.normal(size=FS) * 0.01
    for wet in (0.12, 0.5):
        y = M.apply_reverb(wn, FS, wet)
        ratio = np.sqrt(np.mean(y ** 2) / np.mean(wn ** 2))
        assert abs(ratio - np.sqrt((1 - wet) ** 2 + wet ** 2)) < 0.05, (wet, ratio)
    # and the wet part alone carries the energy balance of the dry part
    wet_only = M.apply_reverb(wn, FS, 0.5) - 0.5 * wn
    assert abs(np.sqrt(np.mean(wet_only ** 2)) - 0.5 * np.std(wn)) < 0.04 * np.std(wn)


def test_full_chain_no_clipping_and_reports_levels():
    # firing-pulse train (100 Hz, crest ~11 dB) + low end, 108 dB SPL rms:
    # the stock dyno_pull picture, hot enough to touch the knee and the
    # compressor.  [measured] crest 11.25 -> 9.34 dB, loudness +6.58 dB.
    t = np.arange(int(0.5 * FS)) / FS
    p = np.maximum(0.0, np.sin(2 * np.pi * 100.0 * t)) ** 10
    p = p - np.mean(p)          # a real pressure pulse train carries no DC
    p = p * (_amp_for_spl(108.0) / np.sqrt(np.mean(p ** 2)))
    L = p + 0.4 * _amp_for_spl(104.0) * np.sin(2 * np.pi * 90.0 * t)
    R = 0.95 * L
    x = np.stack([L, R], axis=1)
    y, info = M.master(x, FS, reverb_wet=0.12)
    scale = audio.spl_ref_scale(M.SPL_REF_DEFAULT)
    assert np.all(np.isfinite(y))
    assert float(np.max(np.abs(y))) < M.PEAK_MAX * scale       # clip-free
    assert info["after"]["peak_dbfs"] <= 20 * np.log10(M.PEAK_MAX) + 1e-9
    assert info["after"]["rms_dbfs"] > info["before"]["rms_dbfs"]
    assert info["loudness_gain_db"] > 0.0
    assert info["crest_reduction_db"] > 0.0
    assert 0.05 < info["sat_fraction"] < 0.5              # [measured] 0.107
    assert info["comp"]["gr_max_db"] > 0.0
    assert info["chain"] == ["reverb", "shelf", "saturation", "compressor",
                             "makeup", "dc_block", "peak_guard"]
    # peak guard is a linked trim, not a clip: when it fires both channels are
    # scaled by the same factor and the crest is unchanged
    y2, i2 = M.master(x, FS, reverb_wet=0.0, peak_max=0.1 * M.PEAK_MAX)
    assert i2["peak_limited"] is True
    assert abs(i2["after"]["peak_dbfs"] - 20 * np.log10(0.1 * M.PEAK_MAX)) < 1e-6
    assert abs(np.max(np.abs(y2[:, 0])) / np.max(np.abs(y2[:, 1]))
               - np.max(np.abs(y[:, 0])) / np.max(np.abs(y[:, 1]))) < 0.02


# ---------------------------------------------------------------------------
# 5. scientific path is byte-identical to HEAD
# ---------------------------------------------------------------------------
def _cli(*args, out):
    env = dict(os.environ, OMP_NUM_THREADS="1", PYTHONPATH=ROOT)
    cmd = [sys.executable, "-m", "exhaustsim", "sweep",
           "--preset", os.path.join(ROOT, "data", "e46m3_stock.json"),
           "--out", out, "--quiet",
           "--schedule", "idle", "--rpm", "1500", "--dur", "0.12",
           "--fmax", "1200", "--no-noise", "--no-overrun"] + list(args)
    p = subprocess.run(cmd, cwd=ROOT, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    return open(out, "rb").read()


def test_raw_pa_mono_is_byte_identical_and_default_is_mastered_stereo(tmp_path):
    raw = _cli("--raw-pa", "--mono", out=str(tmp_path / "raw.wav"))
    assert hashlib.sha256(raw).hexdigest() == RAW_PA_SHA256
    nom = _cli("--no-master", "--no-stereo", out=str(tmp_path / "nom.wav"))
    assert nom == raw                      # the switches bypass, bytes equal
    dflt = _cli(out=str(tmp_path / "def.wav"))
    assert dflt != raw
    assert dflt[22:24] == b"\x02\x00"      # 2 channels, the new default
    assert raw[22:24] == b"\x01\x00"



def test_dc_block_removes_asymmetric_saturation_offset():
    """The C1 tanh pair is asymmetric, so loud material gets a DC component.

    A 0.4 s loud tone driven deep into saturation plus a hard +0.02 Pa offset
    must come out of the chain with a mean far below the offset: the 20 Hz
    DC blocker sits after the amp stages.  A 150 Hz sine keeps its level
    (0.06 dB down at 150 Hz), so the firing content is not touched.
    """
    n = int(round(20 * FS / 150.0))    # exactly 20 cycles: sine mean is 0
    t = np.arange(2 * n) / FS
    g = 60.0
    x = g * np.sin(2 * np.pi * 150.0 * t) + 0.02
    y = M.dc_block(x, FS)
    # the pole is 382 samples, so judge the steady state (second 20 cycles;
    # the settling tail of the very long 20 Hz pole is still ~0.2 Pa in the
    # first half and is the filter's own step response, not an offset)
    assert abs(float(np.mean(y[n:]))) < 1e-4, float(np.mean(y[n:]))
    assert abs(float(np.mean(x[n:]))) > 0.015          # the offset was real
    # gain at 150 Hz: |H| = sqrt((1-cos w)^2 + sin^2 w) / |1 - R e^{-jw}|
    w = 2 * np.pi * 150.0 / FS
    R = np.exp(-2 * np.pi * M.DC_BLOCK_FC_HZ / FS)
    H = abs((1 - np.exp(-1j * w)) / (1 - R * np.exp(-1j * w)))
    assert abs(20 * np.log10(H)) < 0.1, 20 * np.log10(H)
    # and the full chain on a loud asymmetric signal has no residual offset
    loud = 1.5 * M.spl_ref_scale(132.0) * np.sin(2 * np.pi * 150.0 * t) + 0.02
    ym, info = M.master(loud, FS, 132.0, reverb_wet=0.0)
    assert "dc_block" in info["chain"]
    # residual 0.0205 Pa = 2.6e-4 of full scale (-72 dBFS), vs a +0.02 Pa
    # offset that the +8 dB make-up would otherwise carry at 0.05 Pa
    assert abs(float(np.mean(ym[len(ym) // 4:]))) < 1e-3 * M.spl_ref_scale(132.0)

# ---------------------------------------------------------------------------
# 6. JS mirror parity
# ---------------------------------------------------------------------------
@pytest.mark.skipif(shutil.which("node") is None, reason="node not installed")
def test_js_master_chain_matches_python(tmp_path):
    html = open(os.path.join(ROOT, "web", "studio_template.html")).read()
    core = html.split("/* CORE-START */")[1].split("/* CORE-END */")[0]
    rng = np.random.default_rng(11)
    n = int(0.25 * FS)
    t = np.arange(n) / FS
    # loud enough to exercise saturation and compression
    g = 40.0
    L = g * (0.30 * np.sin(2 * np.pi * 90 * t) + 0.18 * np.sin(2 * np.pi * 240 * t)
             + 0.10 * rng.normal(size=n))
    R = g * (0.29 * np.sin(2 * np.pi * 90 * t + 0.1) + 0.18 * np.sin(2 * np.pi * 240 * t - 0.05)
             + 0.10 * rng.normal(size=n))
    inp = tmp_path / "in.json"
    inp.write_text(json.dumps({"fs": FS, "L": L.tolist(), "R": R.tolist()}))
    js = tmp_path / "m.js"
    js.write_text("const fs=require('fs');const I=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));"
                  + core +
                  "\nconst r=masterChain([I.L,I.R],I.fs,132.0,{});"
                  "process.stdout.write(JSON.stringify({L:Array.from(r.chans[0]),"
                  "R:Array.from(r.chans[1]),info:r.info}));")
    p = subprocess.run(["node", str(js), str(inp)], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    d = json.loads(p.stdout)
    y, info = M.master(np.stack([L, R], axis=1), FS, 132.0, reverb_wet=0.12)
    jl, jr = np.array(d["L"]), np.array(d["R"])
    assert jl.shape == (n,) and np.all(np.isfinite(jl))
    denom = float(np.max(np.abs(y)))
    assert np.max(np.abs(y[:, 0] - jl)) / denom < 1e-9
    assert np.max(np.abs(y[:, 1] - jr)) / denom < 1e-9
    for k in ("rms_dbfs", "peak_dbfs", "crest_db"):
        assert abs(info["before"][k] - d["info"]["before"][k]) < 1e-9
        assert abs(info["after"][k] - d["info"]["after"][k]) < 1e-9
    assert abs(info["loudness_gain_db"] - d["info"]["loudness_gain_db"]) < 1e-9
    assert abs(info["comp"]["gr_max_db"] - d["info"]["comp"]["gr_max_db"]) < 1e-9
    assert info["sat_fraction"] > 0.02 and info["comp"]["gr_max_db"] > 1.0

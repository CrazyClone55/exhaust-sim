"""Branch 2 stochastic-source, pulse-synchronous noise and overrun tests.

Covers:
  * source.cycle_jitter: zero-mean clipped Gaussian draws, determinism.
  * sweep.synthesize: per-720deg-cycle amplitude / EVO-timing jitter
    (amp-only, timing-only, combined), average level preserved, cycles vary;
    params=None keeps the deterministic steady-cycle model.
  * noise.flow_noise: pulse-synchronous amplitude modulation of the broadband
    noise keeps the overall level, adds a firing-frequency envelope.
  * overrun: window detection on a gear-shift lift-off, Poisson pops inside the
    window, seed dependence, disable knob, audibility, impulse responses.
  * CLI: `python3 -m exhaustsim sweep` gears render with and without
    --no-overrun.

Levels are 1 m SPL re 20 uPa, fs 48 kHz, stock E46 M3 preset.
"""
from __future__ import annotations

import json
import pathlib
import subprocess
import sys

import numpy as np
import pytest

from exhaustsim import audio, noise, overrun, source, sweep

ROOT = pathlib.Path(__file__).resolve().parents[1]
P_REF = 2e-5
FS = 48000


def _preset() -> dict:
    return json.loads((ROOT / "data" / "e46m3_stock.json").read_text())


def _with_sim(params: dict, **kw) -> dict:
    q = json.loads(json.dumps(params))
    q.setdefault("sim", {}).update(kw)
    return q


# ---------------------------------------------------------------------------
# (1) cycle_jitter draws
def test_cycle_jitter_statistics():
    """cycle_jitter returns zero-mean, +-half-clipped Gaussians with
    sigma = half/3, reproducible from the seed and exactly zero when the
    half-width is zero."""
    n = 20000
    amp, tim = source.cycle_jitter(n, amp_half=0.06, deg_half=1.2, seed=7)
    assert amp.shape == (n,) and tim.shape == (n,)
    assert amp.dtype.kind == "f" and tim.dtype.kind == "f"
    for arr, half in ((amp, 0.06), (tim, 1.2)):
        assert np.max(np.abs(arr)) <= half + 1e-12
        assert abs(float(np.mean(arr))) < 0.05 * half, f"mean {np.mean(arr)}"
        sigma = half / 3.0
        assert abs(float(np.std(arr)) - sigma) < 0.15 * sigma, (
            f"std {np.std(arr)} vs sigma {sigma}")
    # reproducible, and a different seed gives a different draw
    a2, t2 = source.cycle_jitter(n, amp_half=0.06, deg_half=1.2, seed=7)
    assert np.array_equal(amp, a2) and np.array_equal(tim, t2)
    a3, _ = source.cycle_jitter(n, amp_half=0.06, deg_half=1.2, seed=8)
    assert not np.array_equal(amp, a3)
    # zero half-widths -> exact zeros (deterministic steady model)
    za, zt = source.cycle_jitter(64, 0.0, 0.0, seed=7)
    assert np.all(za == 0.0) and np.all(zt == 0.0)
    oa, _ = source.cycle_jitter(64, 0.05, 0.0, seed=7)
    assert np.all(oa != 0.0)
    _, ot = source.cycle_jitter(64, 0.0, 0.8, seed=7)
    assert np.all(ot != 0.0)


# ---------------------------------------------------------------------------
# shared render for the jitter tests: 3000 rpm / load 0.5, 30 firing cycles
@pytest.fixture(scope="module")
def steady_fd() -> sweep.FrameData:
    p = _preset()
    return sweep.render(p, [{"dur": 1.2, "rpm": 3000.0, "load": 0.5}],
                        fs=FS, frame_dt=0.05, f_max=7000.0, verbose=False)


@pytest.fixture(scope="module")
def jitter_signals(steady_fd):
    p = _preset()
    return {
        "steady": sweep.synthesize(steady_fd, fs=FS, f_max=7000.0, verbose=False),
        "zero": sweep.synthesize(
            steady_fd, fs=FS, f_max=7000.0, verbose=False,
            params=_with_sim(p, cycle_jitter_amp=0.0, cycle_jitter_deg=0.0)),
        "amp": sweep.synthesize(
            steady_fd, fs=FS, f_max=7000.0, verbose=False,
            params=_with_sim(p, cycle_jitter_amp=0.03, cycle_jitter_deg=0.0)),
        "deg": sweep.synthesize(
            steady_fd, fs=FS, f_max=7000.0, verbose=False,
            params=_with_sim(p, cycle_jitter_amp=0.0, cycle_jitter_deg=0.5)),
        "comb": sweep.synthesize(
            steady_fd, fs=FS, f_max=7000.0, verbose=False,
            params=_with_sim(p, cycle_jitter_amp=0.03, cycle_jitter_deg=0.5)),
    }


def _cycle_metrics(sig: np.ndarray, fd: sweep.FrameData, order: int) -> dict:
    """Per-720deg-cycle RMS coefficient of variation, dominant-order amplitude
    coefficient of variation and phase std (radians) across full cycles."""
    ts = np.arange(len(sig)) / FS
    fcyc = np.interp(ts, fd.t, fd.f_cycle)
    phi = 2.0 * np.pi * np.cumsum(fcyc) / FS
    phi -= phi[0]
    cyc = np.floor(phi / (2.0 * np.pi)).astype(int)
    rms, amps, phs = [], [], []
    for k in range(1, int(cyc.max())):          # skip partial first/last cycles
        m = cyc == k
        x = sig[m]
        ph = phi[m]
        N = x.size
        c = 2.0 / N * np.sum(x * np.exp(-1j * order * ph))
        rms.append(np.sqrt(np.mean(x ** 2)))
        amps.append(abs(c))
        phs.append(np.angle(c))
    rms = np.asarray(rms, float)
    amps = np.asarray(amps, float)
    phs = np.unwrap(np.asarray(phs, float))
    assert rms.size >= 20, f"only {rms.size} full cycles"
    return {
        "n_cycles": int(rms.size),
        "rms_cv": float(rms.std() / rms.mean()),
        "amp_cv": float(amps.std() / amps.mean()),
        "phase_std": float(phs.std()),
    }


@pytest.fixture(scope="module")
def cycle_order(steady_fd) -> int:
    """Strongest harmonic order present (the 6-cylinder firing family)."""
    mean_amp = np.abs(steady_fd.A).mean(axis=0)
    return int(np.argmax(mean_amp[1:])) + 1


def test_synthesize_params_none_is_deterministic(jitter_signals):
    """params=None (and params with both jitter half-widths 0) is the
    deterministic steady-cycle model: bit-identical syntheses."""
    s = jitter_signals
    assert np.array_equal(s["steady"], s["zero"]), (
        "params=None must equal the zero-jitter params path")
    assert not np.array_equal(s["steady"], s["amp"])
    assert not np.array_equal(s["steady"], s["deg"])
    assert not np.array_equal(s["steady"], s["comb"])
    assert not np.array_equal(s["amp"], s["deg"])


def test_jitter_preserves_average_spl(jitter_signals):
    """Jitter is zero-mean: the overall SPL stays within +-0.5 dB of the
    deterministic steady-cycle target for amp-only, timing-only and combined."""
    s = jitter_signals
    ref = audio.spl(s["steady"])
    for name in ("amp", "deg", "comb"):
        d = audio.spl(s[name]) - ref
        assert abs(d) <= 0.5, f"{name} jitter SPL delta {d:+.3f} dB"


def test_amp_jitter_varies_cycle_rms_not_phase(jitter_signals, steady_fd,
                                               cycle_order):
    """Amplitude jitter scales each cycle's harmonics but does not rotate
    their phase; cycle RMS and dominant-order amplitude vary cycle to cycle."""
    s = jitter_signals
    order = cycle_order
    base = _cycle_metrics(s["steady"], steady_fd, order)
    amp = _cycle_metrics(s["amp"], steady_fd, order)
    # steady cycles are identical to numerical precision
    assert base["rms_cv"] < 0.002 and base["amp_cv"] < 0.002
    assert base["phase_std"] < 0.002
    # amplitude jitter: cycle RMS and harmonic amplitude vary, phase does not
    assert amp["rms_cv"] > 0.004, f"amp jitter cycle RMS cv {amp['rms_cv']:.5f}"
    assert amp["amp_cv"] > 0.004, f"amp jitter harmonic amp cv {amp['amp_cv']:.5f}"
    assert amp["phase_std"] < 0.002, (
        f"amp jitter rotated harmonic phase ({amp['phase_std']:.5f} rad)")


def test_timing_jitter_varies_harmonic_phase_not_rms(jitter_signals,
                                                    steady_fd, cycle_order):
    """EVO-timing jitter phase-rotates each cycle's harmonics (phase variance
    grows with order) while the cycle RMS and harmonic amplitude stay nearly
    constant."""
    s = jitter_signals
    order = cycle_order
    base = _cycle_metrics(s["steady"], steady_fd, order)
    deg = _cycle_metrics(s["deg"], steady_fd, order)
    # timing jitter: phase varies, amplitude and cycle RMS essentially unchanged
    assert deg["phase_std"] > 0.005, (
        f"timing jitter harmonic phase std {deg['phase_std']:.5f} rad")
    assert deg["phase_std"] > 10.0 * base["phase_std"]
    assert deg["rms_cv"] < 0.003, (
        f"timing jitter changed cycle RMS cv to {deg['rms_cv']:.5f}")
    assert deg["amp_cv"] < 0.003, (
        f"timing jitter changed harmonic amplitude cv to {deg['amp_cv']:.5f}")


def test_combined_jitter_varies_rms_and_phase(jitter_signals, steady_fd,
                                              cycle_order):
    """With both knobs on, consecutive cycles vary in amplitude and phase."""
    s = jitter_signals
    order = cycle_order
    comb = _cycle_metrics(s["comb"], steady_fd, order)
    assert comb["rms_cv"] > 0.004
    assert comb["phase_std"] > 0.005


# ---------------------------------------------------------------------------
# (2) pulse-synchronous broadband noise modulation
@pytest.fixture(scope="module")
def noise_case(steady_fd):
    p = _preset()
    on, st_on = noise.flow_noise(steady_fd, p, fs=FS, seed=7)
    off, st_off = noise.flow_noise(
        steady_fd, _with_sim(p, noise_pulse_mod=False), fs=FS, seed=7)
    return {"on": on, "off": off, "st_on": st_on, "st_off": st_off}


def _fold_depth(x: np.ndarray, f_fire: float, nbin: int = 16) -> float:
    """Phase-fold |x| at f_fire and return (max-min)/mean of the binned
    envelope: a measure of how periodic the amplitude envelope is at the
    firing frequency."""
    t = np.arange(len(x)) / FS
    idx = ((np.mod(f_fire * t, 1.0) * nbin).astype(int)) % nbin
    env = np.abs(x)
    prof = np.array([env[idx == b].mean() for b in range(nbin)])
    return float((prof.max() - prof.min()) / prof.mean())


def test_noise_pulse_modulation_preserves_level(noise_case):
    """Pulse-synchronous amplitude modulation is renormalised: the broadband
    level with modulation on matches the unmodulated render within 0.05 dB,
    and the info flag reflects the knob."""
    on, off = noise_case["on"], noise_case["off"]
    assert len(on) == len(off)
    assert noise_case["st_on"]["pulse_mod"] is True
    assert noise_case["st_off"]["pulse_mod"] is False
    d = audio.spl(on) - audio.spl(off)
    assert abs(d) <= 0.05, f"pulse-modulated noise level delta {d:+.4f} dB"


def test_noise_pulse_modulation_creates_firing_envelope(noise_case, steady_fd):
    """Folding |noise| at the firing frequency rpm/20 Hz shows a much stronger
    periodic envelope with modulation on than off (the blowdown is loud, the
    interval between pulses quiet)."""
    f_fire = float(np.mean(steady_fd.rpm)) / 20.0
    assert abs(f_fire - 150.0) < 1.0        # 3000 rpm -> 6 cyl -> 150 Hz
    d_on = _fold_depth(noise_case["on"], f_fire)
    d_off = _fold_depth(noise_case["off"], f_fire)
    assert d_on > 0.8, f"modulated envelope fold depth {d_on:.3f}"
    assert d_on > 3.0 * d_off, (
        f"fold depth on {d_on:.3f} vs off {d_off:.3f}")


def test_pulse_modulation_waveform_unit_rms(steady_fd):
    """noise.pulse_modulation returns a unit-RMS waveform over one firing
    interval, peaking where the instantaneous flow pulse peaks."""
    p = _preset()
    mod = noise.pulse_modulation(steady_fd, FS, 24000, exponent=1.0)
    assert mod is not None and len(mod) == 24000
    assert abs(float(np.sqrt(np.mean(mod ** 2))) - 1.0) < 0.02
    assert float(mod.max()) > 2.0 * float(mod.min())
    # exp = 2 sharpens the modulation (unit RMS preserved)
    mod2 = noise.pulse_modulation(steady_fd, FS, 24000, exponent=2.0)
    assert mod2 is not None and abs(float(np.sqrt(np.mean(mod2 ** 2))) - 1.0) < 0.02
    assert float(mod2.max()) > float(mod.max())


# ---------------------------------------------------------------------------
# (3) overrun / afterfire pops
GEAR_SEGS = [
    {"dur": 0.5, "rpm": 1500, "load": 0.0, "gear": 2},
    {"dur": 1.0, "rpm": (1500, 7000), "load": 1.0, "gear": 2},
    {"dur": 0.30, "rpm": (7000, 5500), "load": 0.0, "gear": 3},
    {"dur": 0.6, "rpm": (5650, 7000), "load": 1.0, "gear": 3},
]


@pytest.fixture(scope="module")
def gears_fd() -> sweep.FrameData:
    p = _preset()
    return sweep.render(p, GEAR_SEGS, fs=FS, frame_dt=0.02,
                        f_max=7000.0, verbose=False)


@pytest.fixture(scope="module")
def gears_case(gears_fd):
    p = _preset()
    tonal = sweep.synthesize(gears_fd, fs=FS, f_max=7000.0, verbose=False,
                             params=p)
    sig, info = overrun.overrun_pops(gears_fd, p, tonal=tonal, fs=FS,
                                     f_max=7000.0)
    return {"tonal": tonal, "sig": sig, "info": info}


def test_detect_overrun_windows_gear_shift(gears_fd, steady_fd):
    """The lift-off (throttle snaps shut at 7000 rpm) opens exactly one overrun
    window around the gear shift; a steady schedule and a below-3500 rpm
    lift-off open none."""
    w = overrun.detect_overrun_windows(gears_fd.t, gears_fd.rpm, gears_fd.load)
    assert len(w) == 1, f"windows {w}"
    t0, t1 = w[0]
    assert abs(t0 - 1.48) <= 0.03 and abs(t1 - 1.78) <= 0.04, f"window {w[0]}"
    assert t1 > t0
    # steady schedule: no lift-off
    assert overrun.detect_overrun_windows(
        steady_fd.t, steady_fd.rpm, steady_fd.load) == []
    # below 3500 rpm the lift-off must not trigger
    low = sweep.make_schedule(
        [{"dur": 0.4, "rpm": 2500, "load": 1.0},
         {"dur": 0.5, "rpm": (2800, 2400), "load": 0.0}], 0.02)
    assert overrun.detect_overrun_windows(low["t"], low["rpm"], low["load"]) == []


def test_overrun_pops_events_inside_window_and_vary(gears_case):
    """Pops are Poisson events inside the window with lognormal gains that
    vary pop to pop; peak/rms info is populated."""
    info = gears_case["info"]
    sig = gears_case["sig"]
    assert info["pops"] >= 1
    assert len(info["windows"]) == 1
    t0, t1 = info["windows"][0]
    assert len(info["events"]) == info["pops"]
    for e in info["events"]:
        assert t0 - 1e-6 <= e["t"] <= t1 + 1e-6, f"event {e} outside [{t0},{t1}]"
        assert "gain_db" in e
    gains = [e["gain_db"] for e in info["events"]]
    assert len(set(gains)) >= 2, f"pop gains do not vary: {gains}"
    assert info["peak_pa"] > 0.0 and info["rms_pa"] > 0.0
    assert np.max(np.abs(sig)) > 0.0


def test_overrun_signal_length_and_seeds(gears_fd, gears_case):
    """Signal length equals round(fd.t[-1]*fs)+1; the same seed reproduces
    the render and seed 7 vs 8 give different event times / samples."""
    p = _preset()
    tonal = gears_case["tonal"]
    sig, info = overrun.overrun_pops(gears_fd, p, tonal=tonal, fs=FS,
                                     f_max=7000.0, seed=7)
    assert len(sig) == int(round(float(gears_fd.t[-1]) * FS)) + 1
    assert np.array_equal(sig, gears_case["sig"]), "seed 7 must be reproducible"
    sig8, info8 = overrun.overrun_pops(gears_fd, p, tonal=tonal, fs=FS,
                                       f_max=7000.0, seed=8)
    assert info8["pops"] >= 1
    assert not np.array_equal(sig, sig8), "seeds 7 and 8 must differ"
    assert [e["t"] for e in info["events"]] != [e["t"] for e in info8["events"]]


def test_overrun_disabled_gives_silence(gears_fd):
    """sim.overrun_pops = False returns an all-zero signal and no pops."""
    p = _with_sim(_preset(), overrun_pops=False)
    sig, info = overrun.overrun_pops(gears_fd, p, fs=FS, f_max=7000.0)
    assert info["pops"] == 0
    assert info["events"] == []
    assert info["windows"] == []
    assert len(sig) == int(round(float(gears_fd.t[-1]) * FS)) + 1
    assert np.all(sig == 0.0)


def test_overrun_pops_are_audible(gears_case):
    """Inside the window a pop transient peaks at least 1.5x the local tonal
    RMS and adds >= 3 dB of energy above 1 kHz."""
    sig = gears_case["sig"]
    tonal = gears_case["tonal"]
    info = gears_case["info"]
    t0, t1 = info["windows"][0]
    i0 = int(round(t0 * FS))
    i1 = int(round(t1 * FS))
    tone_rms = float(np.sqrt(np.mean(tonal[i0:i1] ** 2)))
    pop_peak = float(np.max(np.abs(sig[i0:i1])))
    assert pop_peak >= 1.5 * tone_rms, (
        f"pop peak {pop_peak:.2f} Pa vs tonal RMS {tone_rms:.2f} Pa")

    def band_energy(x):
        X = np.abs(np.fft.rfft(x * np.hanning(len(x)))) ** 2
        f = np.fft.rfftfreq(len(x), 1.0 / FS)
        return float(X[f > 1000.0].sum())

    e_tone = band_energy(tonal[i0:i1])
    e_mix = band_energy(tonal[i0:i1] + sig[i0:i1])
    delta_db = 10.0 * np.log10(e_mix / max(e_tone, 1e-30))
    assert delta_db >= 3.0, f"pops add only {delta_db:.2f} dB above 1 kHz"


def test_pop_impulse_responses_peak_normalised(gears_fd):
    """pop_impulse_responses returns sym/anti responses, peak-normalised to
    1 Pa, decaying and finite.  (Note: with n_fft=1024 the returned response
    is 1024 samples = 21 ms, shorter than the 0.15 s stated in the docstring;
    see the final report.)"""
    p = _preset()
    t0, t1 = overrun.detect_overrun_windows(
        gears_fd.t, gears_fd.rpm, gears_fd.load)[0]
    rpm_w = float(np.interp(0.5 * (t0 + t1), gears_fd.t, gears_fd.rpm))
    ir = overrun.pop_impulse_responses(p, rpm_w, 0.0, fs=FS)
    assert set(ir.keys()) == {"sym", "anti"}
    for mode, h in ir.items():
        assert h.ndim == 1 and h.size > 64
        assert np.all(np.isfinite(h))
        assert abs(float(np.max(np.abs(h))) - 1.0) < 1e-9, (
            f"{mode} IR not peak-normalised: {np.max(np.abs(h))}")
        # the taper means the tail is far below the peak
        tail = float(np.max(np.abs(h[-max(h.size // 8, 1):])))
        assert tail < 0.5 * float(np.max(np.abs(h))), (
            f"{mode} IR tail {tail:.3f} of peak (not tapered)")


# ---------------------------------------------------------------------------
# (4) end-to-end CLI
def _run_cli(args, timeout=180):
    return subprocess.run([sys.executable, "-m", "exhaustsim", *args],
                          cwd=str(ROOT), capture_output=True, text=True,
                          timeout=timeout)


def _parse_info(stdout: str) -> dict:
    """cmd_sweep prints the JSON info block (indent=2) after its human lines."""
    lines = stdout.splitlines()
    start = None
    for i, ln in enumerate(lines):
        if ln == "{":                      # top-level block, nested ones indent
            start = i
    assert start is not None, f"no JSON info block in output:\n{stdout[-1000:]}"
    return json.loads("\n".join(lines[start:]))


def test_cli_gears_overrun_and_no_overrun(tmp_path):
    """`python3 -m exhaustsim sweep --schedule gears` renders an overrun pop
    event (JSON info['overrun']['pops'] > 0); --no-overrun disables it (pops 0,
    different WAV)."""
    # the flags the test relies on must exist in the CLI
    h = _run_cli(["sweep", "--help"], timeout=60)
    assert h.returncode == 0
    assert "--no-overrun" in h.stdout and "--overrun" in h.stdout

    common = ["sweep", "--schedule", "gears", "--gears", "2,3",
              "--dur", "0.25", "--rpm", "1500", "7000",
              "--frame-dt", "0.02", "--no-noise"]
    wav_on = tmp_path / "gears_on.wav"
    wav_off = tmp_path / "gears_off.wav"

    r_on = _run_cli(common + ["--out", str(wav_on)])
    assert r_on.returncode == 0, f"CLI failed:\n{r_on.stderr[-2000:]}"
    info_on = _parse_info(r_on.stdout)
    assert info_on["overrun"]["pops"] > 0, (
        f"expected pops on a gears lift-off, got {info_on.get('overrun')}")
    assert len(info_on["overrun"]["windows"]) >= 1
    assert wav_on.exists() and wav_on.stat().st_size > 1000

    r_off = _run_cli(common + ["--out", str(wav_off), "--no-overrun"])
    assert r_off.returncode == 0, f"CLI failed:\n{r_off.stderr[-2000:]}"
    info_off = _parse_info(r_off.stdout)
    assert info_off.get("overrun", {}).get("pops", 0) == 0, (
        f"--no-overrun still reported pops: {info_off.get('overrun')}")
    assert wav_off.exists() and wav_off.stat().st_size > 1000
    # the disabled render must not contain the pop transients
    assert wav_on.read_bytes() != wav_off.read_bytes()

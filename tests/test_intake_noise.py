"""Intake (induction) broadband noise: exhaustsim/intake_noise.py.

Covers the separate additive radiation path for the airbox / throttle-inlet
induction roar:

* opt-in: stock preset ships ``sim.intake_noise.on = false`` and the legacy
  level/rendered paths are untouched while it is off;
* physics: U**6 compact-dipole power law on the airbox-mouth velocity from the
  0-D lumped intake cycle, gain scaling, airbox Helmholtz + runner
  quarter/half-wave colouring from the repo intake geometry;
* calibration: the 6000 rpm WOT pass-by anchor (intake = exhaust - 6 dB, i.e.
  91.8 dBA -> 101.86 dB SPL at the 1.5 m mouth observer);
* modulation spectral spread: the level-only path (flow_state aweight_offset,
  used by analyze/scan) and the rendered, pulse-modulated noise agree on dBA
  because both carry the k*f_cycle sidebands of the cycle pulse waveform;
* the rendered envelope shows the firing line (n_cyl*rpm/120 = 300 Hz at
  6000 rpm) and its half order;
* JS readout mirror: intakeNoiseLevels() in web/studio.html matches Python.

Levels are re 20 uPa at the intake mouth observer (1.5 m slant distance).
"""
from __future__ import annotations

import argparse
import copy
import json
import pathlib
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pytest

from exhaustsim import audio, intake, intake_noise, stereo, sweep

ROOT = pathlib.Path(__file__).resolve().parents[1]
FS = 48000
STOCK = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
K_STOCK = 0.07957          # [fitted] see intake_noise._calibrate_k / docs notes


def _preset(on: bool = True, **over) -> dict:
    p = copy.deepcopy(STOCK)
    blk = {"on": bool(on), "gain_db": 0.0}
    blk.update(over)
    p.setdefault("sim", {})["intake_noise"] = blk
    return p


def _steady(params: dict, rpm: float, load: float, dur: float = 1.0,
            frame_dt: float = 0.1) -> sweep.FrameData:
    return sweep.render(params,
                        [{"dur": dur, "rpm": float(rpm), "load": float(load)}],
                        fs=FS, frame_dt=frame_dt, f_max=7000.0, verbose=False)


# ---------------------------------------------------------------------------
# opt-in / legacy identity
def test_stock_preset_ships_intake_noise_off():
    """Stock default: no sim.intake_noise block at all (so the preset file
    stays bit-identical to the rendered manifest) and the module default is
    off."""
    assert "intake_noise" not in STOCK["sim"]
    assert intake_noise.DEFAULTS["on"] is False
    assert intake_noise.DEFAULTS["gain_db"] == 0.0
    assert intake_noise.DEFAULTS["k"] == pytest.approx(K_STOCK, rel=1e-3)
    assert intake_noise.is_on(STOCK) is False
    assert intake_noise.at_point(STOCK, 6000.0, 1.0) is None


def test_off_is_identical_to_absent_block():
    """No sim.intake_noise block, or an off block: same broadband numbers."""
    a = copy.deepcopy(STOCK)
    a["sim"].pop("intake_noise", None)
    b = _preset(False)
    for rpm, load in ((870.0, 0.25), (3000.0, 1.0), (6000.0, 1.0)):
        la = audio.broadband_at_point(a, rpm, load)
        lb = audio.broadband_at_point(b, rpm, load)
        assert la == lb


def test_on_combines_into_broadband_at_point():
    off = _preset(False)
    on = _preset(True)
    ns0, nd0, _ = audio.broadband_at_point(off, 6000.0, 1.0)
    ns1, nd1, _ = audio.broadband_at_point(on, 6000.0, 1.0)
    inz = intake_noise.at_point(on, 6000.0, 1.0)
    assert ns1 == pytest.approx(audio.combine_spl(ns0, inz["spl_db"]), abs=1e-9)
    assert nd1 == pytest.approx(audio.combine_spl(nd0, inz["dba"]), abs=1e-9)
    assert ns1 > ns0 and nd1 > nd0


# ---------------------------------------------------------------------------
# physics: law, geometry, colouring modes
def test_power_law_is_u6_and_gain_is_dB():
    """Level = 10 log10(K rho U^6 D^2/c^3 * F) + colour: k/gain_db shifts dB."""
    p0 = _preset(True)
    p6 = _preset(True, gain_db=6.0)
    r0 = intake_noise.at_point(p0, 6000.0, 1.0)
    r6 = intake_noise.at_point(p6, 6000.0, 1.0)
    assert r6["spl_db"] - r0["spl_db"] == pytest.approx(6.0, abs=1e-6)
    assert r6["dba"] - r0["dba"] == pytest.approx(6.0, abs=1e-6)

    # U^6: two operating points, ratio of the radiating power (p_rms^2 / F)
    # over the ratio of U^6 at the same ambient and mouth diameter
    r3 = intake_noise.at_point(p0, 3000.0, 1.0)
    st3 = intake_noise.flow_state(_fd([3000.0], [1.0]), p0)
    st6 = intake_noise.flow_state(_fd([6000.0], [1.0]), p0)
    p3 = float(st3["p_rms"][0]) ** 2 / float(st3["rad_factor"][0])
    p6_ = float(st6["p_rms"][0]) ** 2 / float(st6["rad_factor"][0])
    u_ratio = (float(st6["U"][0]) / float(st3["U"][0])) ** 6
    assert p6_ / p3 == pytest.approx(u_ratio, rel=2e-3)
    assert r3["U"] < r0["U"] < intake_noise.at_point(p0, 8000.0, 1.0)["U"]


def _fd(rpms, loads) -> sweep.FrameData:
    n = len(rpms)
    return sweep.FrameData(
        t=np.linspace(0.0, 0.02, n), rpm=np.asarray(rpms, float),
        load=np.asarray(loads, float), gear=np.ones(n),
        A=np.zeros((n, 2), complex), n_orders=np.arange(2),
        f_cycle=np.asarray(rpms, float) / 120.0, mdot_bank=np.zeros(n),
        T_port=np.full(n, 298.0))


def test_colouring_modes_come_from_repo_intake_geometry():
    p = _preset(True)
    g = intake.intake_cfg(p)
    c_amb = intake_noise._c_amb(p)
    f_h = intake.helmholtz_frequency(g, c_amb)
    f_q = intake.quarter_wave_runner(g, c_amb)
    modes = intake_noise.resonance_modes(p)
    names = [m[0] for m in modes]
    assert names == ["helmholtz", "runner_qw", "runner_hw"]
    assert modes[0][1] == pytest.approx(f_h, rel=1e-9)
    assert modes[1][1] == pytest.approx(f_q, rel=1e-9)
    assert modes[2][1] == pytest.approx(2.0 * f_q, rel=1e-9)
    # documented stock values (10 L box, 0.30 m snorkel d 0.07, 0.30 m runner
    # d 0.05, 337 m/s ambient sound speed)
    assert f_h == pytest.approx(58.7, abs=0.5)
    assert f_q == pytest.approx(267.2, abs=1.0)
    assert [m[2] for m in modes] == [intake_noise.Q_HELMHOLTZ,
                                     intake_noise.Q_RUNNER, intake_noise.Q_RUNNER]
    assert [m[3] for m in modes] == [intake_noise.A_HELMHOLTZ,
                                     intake_noise.A_RUNNER_QW, intake_noise.A_RUNNER_HW]
    # the colouring is a real, frequency-localised boost around the modes
    f = np.array([58.7, 267.2, 1000.0])
    col = intake_noise.colour_amplitude(f, modes)
    # 58.7 Hz: Helmholtz term 0.3 plus the tails of the runner modes (1.41)
    assert col[0] == pytest.approx(1.41, abs=0.05)
    # 267 Hz: runner quarter-wave term 3.0 plus the mode tails (4.15)
    assert col[1] == pytest.approx(4.15, abs=0.10)
    # 1000 Hz: far above every mode, close to the uncoloured shape
    assert col[2] < 1.3
    assert col[1] > col[0] > col[2] > 1.0


def test_radiation_convention_matches_exhaust_tail_factor():
    """4*pi free-field monopole at the slant distance times exterior tail."""
    p = _preset(True)
    modes = intake_noise.resonance_modes(p)
    f_pk = 139.4
    F = intake_noise.radiation_factor(p, modes, f_pk)
    tail = intake._tail(intake.intake_cfg(p), p)
    r = float(tail["r"])
    assert r == pytest.approx(np.hypot(1.5, 0.6 - 0.35), abs=1e-9)
    # ground image + directivity: tail factor raises the level a few dB
    delta_db = 10.0 * np.log10(F * r * r)
    assert 2.0 < delta_db < 8.0


# ---------------------------------------------------------------------------
# calibration anchor
def test_6000_wot_pass_by_anchor():
    """intake = exhaust - 6 dB at 6000 rpm WOT: 91.8 dBA, 101.86 dB SPL."""
    p = _preset(True)
    r = intake_noise.at_point(p, 6000.0, 1.0)
    assert r["dba"] == pytest.approx(91.8, abs=0.2)
    assert r["spl_db"] == pytest.approx(101.86, abs=0.2)
    # the SPL/dBA gap is the coloured + modulated A-weight offset
    eng = sweep.engine_from_dict(p["engine"])
    tab, _ev = intake_noise.pulse_table(eng, 6000.0, 1.0)
    mod_w = intake_noise.modulation_weights(tab, 3.0)
    aw = intake_noise.aweight_offset(r["f_pk"], intake_noise.resonance_modes(p),
                                     6000.0 / 120.0, mod_w)
    assert r["spl_db"] - r["dba"] == pytest.approx(-aw, abs=1e-6)
    # anchor vs the exhaust broadband part at the same point (pass-by: the
    # intake total is ~6 dB below the exhaust *total*; the exhaust broadband
    # part alone is 95.7 dB SPL / 84.8 dBA, tonal-dominated total 107.5 / 97.8)
    ns, nd, _ = audio.broadband_at_point(_preset(False), 6000.0, 1.0)
    assert ns == pytest.approx(95.73, abs=0.3)
    assert nd == pytest.approx(84.78, abs=0.3)


def test_point_levels_rise_with_rpm_and_load():
    p = _preset(True)
    lv = [intake_noise.at_point(p, rpm, load)
          for rpm, load in ((870.0, 0.0), (3000.0, 1.0), (6000.0, 1.0), (8000.0, 1.0))]
    spl = [r["spl_db"] for r in lv]
    assert spl == sorted(spl)
    assert all(np.isfinite(r["dba"]) for r in lv)
    # idle: U ~ 1.7 m/s, ~86 dB below the WOT point (U^6 law)
    assert spl[0] < spl[2] - 70.0


# ---------------------------------------------------------------------------
# modulation spectral spread: level-only path vs rendered noise
def test_level_only_and_rendered_dba_agree():
    """The rendered (pulse-modulated) noise and the level-only path (used by
    analyze/scan) must agree on both SPL and dBA: both carry the k*f_cycle
    sidebands of the cycle pulse waveform (modulation_weights)."""
    p = _preset(True)
    fd = _steady(p, 6000.0, 1.0, 1.0)
    nz, st = intake_noise.flow_noise(fd, p, fs=FS)
    r = intake_noise.at_point(p, 6000.0, 1.0)
    spl_r, dba_r = audio.spl(nz), audio.dba(nz, FS)
    assert abs(spl_r - r["spl_db"]) <= 0.6, (spl_r, r["spl_db"])
    assert abs(dba_r - r["dba"]) <= 0.6, (dba_r, r["dba"])
    # and no modulation-spread bias: rendered dBA - rendered SPL equals the
    # level-only A-weight offset to within the same budget
    assert abs((dba_r - spl_r) - (r["dba"] - r["spl_db"])) <= 0.5
    assert st["pulse_mod"] is True


def test_pulse_modulation_spread_shifts_aweight_offset():
    """Turning pulse_mod off removes the sidebands: SPL unchanged (unit-RMS
    modulation), dBA must follow the narrower spectrum."""
    p_on = _preset(True)
    p_off = _preset(True, pulse_mod=False)
    r_on = intake_noise.at_point(p_on, 6000.0, 1.0)
    r_off = intake_noise.at_point(p_off, 6000.0, 1.0)
    assert r_on["spl_db"] == pytest.approx(r_off["spl_db"], abs=1.0)
    # unfolded spectrum sits lower -> less A-weighted (sidebands at 300/600 Hz
    # are A-heavier than the 139 Hz peak), so dBA must drop when off
    assert r_off["dba"] < r_on["dba"] - 1.0
    fd = _steady(p_off, 6000.0, 1.0, 1.0)
    nz, st = intake_noise.flow_noise(fd, p_off, fs=FS)
    assert st["pulse_mod"] is False
    assert abs(audio.dba(nz, FS) - r_off["dba"]) <= 0.8
    assert abs(audio.spl(nz) - r_off["spl_db"]) <= 0.6


def test_modulation_weights_normalised_and_firing_harmonic_present():
    p = _preset(True)
    eng = sweep.engine_from_dict(p["engine"])
    tab, _ev = intake_noise.pulse_table(eng, 6000.0, 1.0)
    assert tab.shape == (intake_noise.PULSE_GRID,)
    assert float(np.mean(tab)) == pytest.approx(1.0, abs=1e-9)
    w = intake_noise.modulation_weights(tab, 3.0)
    assert float(w[0] + 2.0 * np.sum(w[1:])) == pytest.approx(1.0, abs=1e-9)
    # k = 6 is the firing harmonic (6 cylinders) of the 50 Hz cycle
    assert w[6] > 0.02 and w[12] < w[6]


# ---------------------------------------------------------------------------
# firing line visible in the rendered noise envelope
def _envelope_lines(nz: np.ndarray, fs: int, lines_hz, bw: float = 8.0):
    """Relative power [dB] of the amplitude envelope at the given lines."""
    from scipy.signal import hilbert

    env = np.abs(hilbert(nz))
    env = env - np.mean(env)
    n = len(env)
    E = np.abs(np.fft.rfft(env * np.hanning(n))) ** 2
    f = np.fft.rfftfreq(n, 1.0 / fs)
    ref = None
    out = {}
    for fl in lines_hz:
        m = np.abs(f - fl) <= bw
        val = float(np.sum(E[m]))
        out[fl] = val
        if ref is None or val > ref:
            ref = val
    return {fl: 10.0 * np.log10(max(v / ref, 1e-12)) for fl, v in out.items()}


def test_firing_line_and_half_order_in_noise_envelope():
    p = _preset(True)
    fd = _steady(p, 6000.0, 1.0, 1.5, frame_dt=0.05)
    nz, st = intake_noise.flow_noise(fd, p, fs=FS)
    f_fire = 6 * 6000.0 / 120.0            # 300 Hz
    lines = _envelope_lines(nz, FS, [f_fire / 2.0, f_fire, 2.0 * f_fire, 3.0 * f_fire])
    # firing line dominates the envelope
    assert lines[f_fire] > lines[f_fire / 2.0] + 2.0
    assert lines[f_fire] > lines[2.0 * f_fire] + 6.0
    assert lines[f_fire] > lines[3.0 * f_fire] + 6.0
    # half order present but below the firing line (front/rear asymmetry)
    assert -20.0 < lines[f_fire / 2.0] - lines[f_fire] < -2.0


# ---------------------------------------------------------------------------
# stereo / CLI wiring
def test_mix_channel_reports_intake_part():
    p = _preset(True)
    fd = _steady(p, 6000.0, 1.0, 0.3, frame_dt=0.1)
    sig_on, info_on, parts_on = stereo.mix_channel(fd, p, fs=FS, f_max=7000.0,
                                                   overrun_on=False)
    sig_off, info_off, parts_off = stereo.mix_channel(fd, _preset(False), fs=FS,
                                                      f_max=7000.0, overrun_on=False)
    assert "intake_noise" in parts_on and "intake_noise" not in parts_off
    assert info_on["intake_noise_dba"] == pytest.approx(audio.dba(parts_on["intake_noise"], FS))
    assert info_on["noise_dba"] > info_off["noise_dba"] + 1.0
    assert not np.array_equal(sig_on, sig_off)
    # intake part is a separate, additive component of the file
    assert audio.combine_spl(info_off["noise_dba"], info_on["intake_noise_dba"]) == pytest.approx(
        info_on["noise_dba"], abs=0.3)


def test_cli_flag_overrides_preset_block():
    from exhaustsim.__main__ import _apply_intake_noise_flag

    p = copy.deepcopy(STOCK)
    assert intake_noise.is_on(p) is False
    q = _apply_intake_noise_flag(argparse.Namespace(intake_noise=True), p)
    assert intake_noise.is_on(q) is True
    r = _apply_intake_noise_flag(argparse.Namespace(intake_noise=False),
                                 _preset(True))
    assert intake_noise.is_on(r) is False
    # no flag: preset untouched
    s = _apply_intake_noise_flag(argparse.Namespace(intake_noise=None), _preset(True))
    assert intake_noise.is_on(s) is True


# ---------------------------------------------------------------------------
# JS readout mirror (web/studio.html)
def _js_readout(params: dict, points):
    html = (ROOT / "web" / "studio.html").read_text()
    core = html.split("/* CORE-START */")[1].split("/* CORE-END */")[0]
    bb = "/* BB-START:" + html.split("/* BB-START:")[1].split("/* BB-END */")[0]
    node = (
        "const fs=require('fs');\n"
        "const PRESET=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));\n"
        "const POINTS=JSON.parse(fs.readFileSync(process.argv[3],'utf8'));\n"
        + core + "\n" + bb + "\n"
        "const fd={t:POINTS.map((p,i)=>i*0.02),rpm:POINTS.map(p=>p.rpm),\n"
        "  load:POINTS.map(p=>p.load)};\n"
        "process.stdout.write(JSON.stringify(intakeNoiseLevels(PRESET,fd)));\n")
    tmp = pathlib.Path(tempfile.mkdtemp())
    (tmp / "ink.js").write_text(node)
    (tmp / "preset.json").write_text(json.dumps(params))
    (tmp / "points.json").write_text(json.dumps(points))
    proc = subprocess.run(["node", str(tmp / "ink.js"), str(tmp / "preset.json"),
                           str(tmp / "points.json")], capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr[-2000:])
    return json.loads(proc.stdout)


def test_js_readout_matches_python():
    if shutil.which("node") is None:
        pytest.skip("node not available")
    pts = [{"rpm": 870.0, "load": 0.0}, {"rpm": 3000.0, "load": 1.0},
           {"rpm": 6000.0, "load": 1.0}, {"rpm": 8000.0, "load": 1.0}]
    p = _preset(True)
    js = _js_readout(p, pts)
    assert js is not None and len(js) == len(pts)
    for pt, j in zip(pts, js):
        r = intake_noise.at_point(p, pt["rpm"], pt["load"])
        assert abs(j["spl"] - r["spl_db"]) <= 0.3, (pt, j["spl"], r["spl_db"])
        assert abs(j["dba"] - r["dba"]) <= 0.3, (pt, j["dba"], r["dba"])
        assert j["fpk"] == pytest.approx(r["f_pk"], rel=2e-3)


def test_js_readout_null_when_off():
    if shutil.which("node") is None:
        pytest.skip("node not available")
    js = _js_readout(_preset(False), [{"rpm": 6000.0, "load": 1.0}])
    assert js is None

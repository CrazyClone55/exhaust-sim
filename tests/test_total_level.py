"""Total level reporting: tonal + broadband (power sum) in Python and the CLI.

The CLI used to report the tonal (harmonic) level only, while the audio you
hear also contains the broadband flow noise.  These tests pin down:

  * audio.combine_spl: exact power summation (80 dB + 70 dB -> 80.41 dB);
  * the reported total at the 7 reference points is >= max(tonal, noise) and
    <= min(tonal, noise) + 3.01 dB, for both SPL and dBA;
  * the 1/3-octave A-weighting estimate of the broadband agrees with the exact
    FFT A-weighting of the rendered noise flow_noise() produces;
  * the CLI (analyze, scan, sweep) reports the new keys and the tonal keys
    spl_db / dba keep their old values.
"""
import json
import pathlib
import subprocess
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from exhaustsim import audio, noise, report, sweep  # noqa: E402

P_REF = 2e-5
REF = {round(r["rpm"]): r for r in json.loads((ROOT / "web" / "ref.json").read_text())}


def _preset():
    return json.loads((ROOT / "data" / "e46m3_stock.json").read_text())


# --- (b) exact power summation ------------------------------------------------
def test_combine_spl_exact():
    assert abs(audio.combine_spl(80.0, 70.0) - 80.4139) < 0.005      # 10log10(1+0.1)
    assert abs(audio.combine_spl(70.0, 80.0) - 80.4139) < 0.005      # symmetric
    assert abs(audio.combine_spl(80.0, 80.0) - 83.0103) < 0.005      # equal parts: +3.01
    assert abs(audio.combine_spl(80.0, 20.0) - 80.000043) < 1e-4     # tiny part: unchanged
    assert audio.combine_spl(80.0, float("-inf")) == 80.0            # silent part neutral
    assert audio.combine_spl(float("-inf"), float("-inf")) == float("-inf")


def test_total_levels_is_power_sum_of_both_quantities():
    s, a = audio.total_levels(90.0, 85.0, 84.0, 83.0)
    assert abs(s - audio.combine_spl(90.0, 84.0)) < 1e-12
    assert abs(a - audio.combine_spl(85.0, 83.0)) < 1e-12
    assert audio.total_levels(90.0, 85.0, float("-inf"), float("-inf")) == (90.0, 85.0)


# --- (a) bounds at the reference points ---------------------------------------
def test_total_bounds_at_reference_points():
    p = _preset()
    eng = sweep.engine_from_dict(p["engine"])
    checked = 0
    for rpm, r in REF.items():
        for load in (0.0, 0.5, 1.0):
            src = sweep.bank_source(eng, rpm, load)
            mdot_b = src["mdot_bank"]
            if mdot_b <= 0.02:            # flow noise is flat zero below the floor
                continue
            nspl, ndba, fpk = audio.broadband_from_flow(p, mdot_b, src["T_port"])
            # tonal at this point comes from the same core the CLI uses
            rp = report.operating_point(p, eng, rpm, load, fmax=3000.0)
            for tonal, noise_lv in ((rp["spl_db"], nspl), (rp["spl_dba"], ndba)):
                tot = audio.combine_spl(tonal, noise_lv)
                assert tot >= max(tonal, noise_lv) - 1e-9
                assert tot <= max(tonal, noise_lv) + 3.0103 + 1e-9   # two equal parts max
            assert abs(rp["total_spl_db"] - audio.combine_spl(rp["spl_db"], rp["noise_spl_db"])) < 1e-12
            assert abs(rp["total_dba"] - audio.combine_spl(rp["spl_dba"], rp["noise_dba"])) < 1e-12
            checked += 1
    assert checked >= 7


def test_noise_dba_matches_rendered_noise_fft():
    """The 1/3-octave A-weighting estimate tracks the exact FFT A-weighting."""
    p = _preset()
    eng = sweep.engine_from_dict(p["engine"])
    for rpm, load in [(3000, 0.5), (6000, 1.0), (7900, 1.0)]:
        src = sweep.bank_source(eng, rpm, load)
        nspl, ndba, fpk = audio.broadband_from_flow(p, src["mdot_bank"], src["T_port"])
        n = 4 * 1024
        fd = sweep.FrameData(t=np.linspace(0.0, 0.4, n), rpm=np.full(n, float(rpm)),
                             load=np.full(n, float(load)), gear=np.ones(n),
                             A=np.zeros((n, 2), complex), n_orders=np.arange(2),
                             f_cycle=np.full(n, rpm / 120.0),
                             mdot_bank=np.full(n, src["mdot_bank"]),
                             T_port=np.full(n, src["T_port"]))
        nz, st = noise.flow_noise(fd, p, fs=48000)
        assert abs(audio.spl(nz) - nspl) < 0.3           # envelope matches the render
        assert abs(audio.dba(nz, 48000) - ndba) < 0.8    # A-weighting estimate


# --- (d) CLI still works and prints the new keys ------------------------------
def _run(*args):
    return subprocess.run([sys.executable, "-m", "exhaustsim", *args], cwd=ROOT,
                          capture_output=True, text=True)


def test_cli_analyze_reports_total_and_keeps_tonal():
    proc = _run("analyze", "--rpm", "6000", "--load", "1.0", "--top", "3")
    assert proc.returncode == 0, proc.stderr[-2000:]
    out = json.loads(proc.stdout)                      # stdout stays pure JSON
    for k in ("spl_db", "dba", "total_spl_db", "total_dba", "noise_spl_db",
              "noise_dba", "noise_f_pk_hz", "level_summary"):
        assert k in out, k
    # tonal keys unchanged (web/ref.json 6000/1.0: 106.95 SPL / 98.32 dBA)
    assert abs(out["spl_db"] - REF[6000]["spl"]) < 0.06
    assert abs(out["dba"] - REF[6000]["dba"]) < 0.06
    tot = audio.combine_spl(out["spl_db"], out["noise_spl_db"])
    assert abs(out["total_spl_db"] - tot) < 0.11       # both rounded to 0.1 dB
    assert abs(out["total_dba"] - audio.combine_spl(out["dba"], out["noise_dba"])) < 0.11
    assert out["total_spl_db"] >= max(out["spl_db"], out["noise_spl_db"]) - 1e-9
    assert "total" in out["level_summary"] and "broadband" in out["level_summary"]


def test_cli_scan_reports_total():
    proc = _run("scan", "--rpms", "3000,6000", "--loads", "1.0")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "total dB SPL" in proc.stdout and "total dBA" in proc.stdout
    res = report.cmd_scan(type("A", (), {"preset": str(ROOT / "data" / "e46m3_stock.json"),
                                         "rpms": "3000,6000", "loads": "1.0", "fmax": 3000.0,
                                         "out": None})())
    assert res["total_spl_db"].shape == (2, 1)
    for i in range(2):
        assert res["total_spl_db"][i, 0] >= res["spl"][i, 0] - 1e-9
        assert res["total_dba"][i, 0] >= res["dba"][i, 0] - 1e-9
        assert abs(res["total_spl_db"][i, 0] - audio.combine_spl(res["spl"][i, 0],
                                                                res["noise_spl_db"][i, 0])) < 1e-12


def test_cli_sweep_reports_total(tmp_path):
    wav = tmp_path / "wot.wav"
    proc = _run("sweep", "--schedule", "idle", "--dur", "0.4", "--rpm", "6000",
                "--load", "1.0", "--frame-dt", "0.05", "--out", str(wav))
    assert proc.returncode == 0, proc.stderr[-2000:]
    head, _, rest = proc.stdout.partition("{")
    assert "total" in head and "broadband" in head          # the printed level line
    info = json.loads("{" + rest)
    assert wav.exists() and wav.stat().st_size > 1000
    for k in ("spl_db", "dba", "total_spl_db", "total_dba", "noise_spl_db", "noise_dba",
              "level_summary"):
        assert k in info, k
    assert abs(info["spl_db"] - info["tonal_spl_db"]) < 1e-9   # tonal keys stay tonal
    assert abs(info["total_spl_db"] - audio.combine_spl(info["tonal_spl_db"],
                                                        info["noise_spl_db"])) < 1e-9

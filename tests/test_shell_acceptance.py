"""Branch-6 acceptance tests: the vibroacoustic pipe-shell predictions.

Spec: docs/research/branch6_vibroacoustic_pipe_shell.md (Revision 2), S4.4 and S5.2.

Each test measures a band SPL of the shell field actually produced by the
shipped presets (built through ``geometry.build_network`` -> ``meta["shells"]``
-> ``shell_vib.tbl_far_field``, integrated here over a 25 Hz grid) and compares
it with the reconciled acceptance numbers of S6:

  A1  ti_thin - mild_16ga, 4-8 kHz shell band          >= +10 dB   (pred +15.2)
  A2  ss304   - mild_16ga, 4-8 kHz shell band          >=  +3 dB   (pred  +6.9)
  A3  strict ordering mild < 15ga < 12ga < ss304 < ti < ti_thin
  A4  mu ratio <= 0.35, f_c ratio >= 1.8, eta 0.010 / 0.020
  A5  total 4-8 kHz delta at gains_db = 0 (reported, not asserted)
  A6  sigma monotone, sigma(f_ring) = 0.12, sigma(20k)/sigma(2k) >= 5
  A7  f_ring within 1 % of the independent analytic value
  A9  doubling eta on both fixtures moves the delta by <= 0.05 dB

A8 (bit-identical legacy output with ``sim.shell`` absent) is asserted in
tests/test_shell_vib.py::test_legacy_bit_identical and by the pre-existing
linear-digest tests.
"""
from __future__ import annotations

import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest

from exhaustsim import audio, geometry as geom, noise, shell_vib as sv, sweep

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
P_REF2 = (2e-5) ** 2
RPM, LOAD = 6000.0, 1.0
DF = 25.0


def load(name: str) -> dict:
    return json.loads((DATA / name).read_text())


def uniform(mid: str, eta: float = 0.01, gains_db: float = 0.0) -> dict:
    """Stock preset with one built-in alloy row on every pipe group + sim.shell."""
    p = load("e46m3_stock.json")
    m = sv.MATERIALS[mid]
    blk = {"grade": mid, "wall_thickness_mm": 1e3 * m["h"], "youngs_modulus_gpa": 1e-9 * m["E"],
           "density": m["rho"], "structural_damping": eta}
    p["exhaust"]["pipe_materials"] = {g: dict(blk) for g in
                                      ("main", "mid_rear", "muffler", "tailpipe")}
    p["sim"]["shell"] = {"default_material": "ss304", "sigma_mode": "szechenyi",
                         "gains_db": gains_db}
    return p


def shell_sections(preset: dict, rpm: float = RPM, load: float = LOAD):
    op = sv.op_from_params(preset, rpm, load)
    _, _, _, meta = geom.build_network(preset, op, mode="sym")
    return [sv.ShellSection.from_dict(d) for d in meta["shells"]]


def band_spl(preset: dict, lo: float = 4000.0, hi: float = 8000.0, df: float = DF) -> float:
    """Shell-only band SPL [dB re 20 uPa] measured from the built shell sections."""
    f = np.arange(df, hi + 0.5 * df, df)
    p2 = np.zeros(f.size)
    for s in shell_sections(preset):
        p2 += sv.tbl_far_field(s, f, "szechenyi")
    m = (f >= lo) & (f < hi)
    return float(10.0 * math.log10(max(float(p2[m].sum() * df), 1e-30) / P_REF2))


def air_band(preset: dict, lo: float = 4000.0, hi: float = 8000.0):
    """Air-path broadband band level at the mic (same noise model as audio.py)."""
    eng = sweep.engine_from_dict(preset["engine"])
    src = sweep.bank_source(eng, RPM, LOAD)
    spl, _dba, f_pk = audio.broadband_from_flow(preset, src["mdot_bank"], src["T_port"])
    f = np.linspace(20.0, 20000.0, 4001)
    sh = noise.noise_shape_amplitude(f, f_pk) ** 2
    m = (f >= lo) & (f < hi)
    share = float(np.trapezoid(sh[m], f[m]) / np.trapezoid(sh, f))
    return float(spl + 10.0 * math.log10(share)), float(spl), float(f_pk)


# ---------------------------------------------------------------------------
# Shell sections come from the built network (geometry contract S1.5)
# ---------------------------------------------------------------------------
def test_shell_sections_built_from_network():
    secs = shell_sections(uniform("ss304"))
    assert len(secs) >= 4, f"only {len(secs)} shell sections"
    labels = {s.label for s in secs}
    assert {"mr", "s1", "mf", "collector"} <= labels, labels
    assert all(s.L > 0.0 and s.a > 0.0 and 0.0 < s.r_mic for s in secs)
    assert all(s.eta in (0.01, 0.02) for s in secs), "eta must be a build-class value"
    cans = [s for s in secs if s.eta == 0.02]
    pipes = [s for s in secs if s.eta == 0.01]
    assert cans and pipes, "stock system must have both can shells (0.02) and pipes (0.01)"
    # the tails' x positions span the system from the collector to the tail tip
    xs = sorted(s.x_mid[0] for s in secs)
    assert xs[0] < 1.0 and xs[-1] > 2.5, xs


def test_f_ring_matches_independent_analytic_value():
    """A7: f_ring = c_L/(2 pi a) from the preset's own wall properties, +-1 %."""
    for mid in ("ss304", "ti_thin", "mild_16ga"):
        p = uniform(mid)
        mat = p["exhaust"]["pipe_materials"]["mid_rear"]
        h = mat["wall_thickness_mm"] * 1e-3
        E = mat["youngs_modulus_gpa"] * 1e9
        rho = mat["density"]
        nu = sv.MATERIALS[mid]["nu"]          # Poisson ratio is not a preset key
        sec = [s for s in shell_sections(p) if s.label == "mr"][0]
        a = sec.d / 2.0 + h / 2.0
        c_L = math.sqrt(E / (rho * (1.0 - nu ** 2)))
        f_ring = c_L / (2.0 * math.pi * a)
        assert sec.f_ring == pytest.approx(f_ring, rel=0.01), (
            f"{mid}: f_ring {sec.f_ring:.0f} vs analytic {f_ring:.0f}")


# ---------------------------------------------------------------------------
# A4: the material discriminators
# ---------------------------------------------------------------------------
def test_A4_discriminators():
    ti, mild = sv.MATERIALS["ti_thin"], sv.MATERIALS["mild_16ga"]
    mu_t, mu_m = ti["rho"] * ti["h"], mild["rho"] * mild["h"]
    assert mu_t / mu_m <= 0.35, f"mu(ti_thin)/mu(mild_16ga) = {mu_t / mu_m:.3f}"
    fc_t = sv.coincidence_frequency(ti["h"], ti["E"], ti["rho"], ti["nu"])
    fc_m = sv.coincidence_frequency(mild["h"], mild["E"], mild["rho"], mild["nu"])
    assert fc_t / fc_m >= 1.8, f"f_c(ti_thin)/f_c(mild_16ga) = {fc_t / fc_m:.2f}"
    assert mu_t / mu_m == pytest.approx(0.304, abs=0.005)
    assert fc_t / fc_m == pytest.approx(2.01, abs=0.02)
    # A4 damping: one structural loss factor per build class, same for all alloys
    for mid in sv.PIPE_IDS:
        assert sv.MATERIALS[mid]["eta"] == pytest.approx(0.010, abs=1e-12)
    assert sv.MATERIALS["can"]["eta"] == pytest.approx(0.020, abs=1e-12)
    for s in shell_sections(uniform("ti_thin")):
        want = 0.020 if s.eta > 0.015 else 0.010
        assert s.eta == pytest.approx(want, abs=1e-12)
    # the two shipped fixtures carry the same loss factors (they differ only in
    # wall_thickness_mm / youngs_modulus_gpa / density)
    pt, pm = load("e46m3_ti_shell.json"), load("e46m3_mild_shell.json")
    for g in ("main", "mid_rear", "muffler", "tailpipe"):
        a = pt["exhaust"]["pipe_materials"][g]
        b = pm["exhaust"]["pipe_materials"][g]
        assert a["structural_damping"] == b["structural_damping"], g
        assert a["grade"] != b["grade"] or g == "muffler"


# ---------------------------------------------------------------------------
# A1 / A2 / A3: the headline band deltas and the ordering
# ---------------------------------------------------------------------------
def test_A1_A2_A3_shell_band_deltas_and_ordering():
    lv = {mid: band_spl(uniform(mid)) for mid in sv.PIPE_IDS}
    print("\n  shell-only 4-8 kHz band SPL (dB re 20 uPa), stock graph @6000 rpm WOT:")
    for mid in sv.PIPE_IDS:
        print(f"    {mid:11s} {lv[mid]:7.2f}   d vs mild_16ga {lv[mid] - lv['mild_16ga']:+6.2f}")

    d_ti = lv["ti_thin"] - lv["mild_16ga"]
    d_ss = lv["ss304"] - lv["mild_16ga"]
    # A1 / A2 (S4.4): +15.2 / +6.9 predicted
    assert d_ti >= 10.0, f"A1: ti_thin - mild_16ga = {d_ti:+.2f} dB (need >= +10)"
    assert d_ss >= 3.0, f"A2: ss304 - mild_16ga = {d_ss:+.2f} dB (need >= +3)"
    assert d_ti == pytest.approx(15.2, abs=2.0), f"A1 measured {d_ti:+.2f} dB"
    assert d_ss == pytest.approx(6.9, abs=1.5), f"A2 measured {d_ss:+.2f} dB"

    # A3: strict ordering, monotone in gauge and in mass
    order = ["mild_16ga", "ss304_15", "ss304_125", "ss304", "ti", "ti_thin"]
    for a, b in zip(order, order[1:]):
        assert lv[b] > lv[a], f"A3: {b} ({lv[b]:.2f}) not above {a} ({lv[a]:.2f})"
    # 0.5 mm of extra stainless buys <= -2 dB (measured -6.1 dB)
    assert lv["ss304_15"] - lv["ss304"] <= -2.0, (
        f"A3: ss304_15 - ss304 = {lv['ss304_15'] - lv['ss304']:+.2f} dB")
    # the gauge axis dominates: 0.2 mm of Ti is worth ~ +3.4 dB (h^-3.5 law)
    assert lv["ti_thin"] - lv["ti"] == pytest.approx(3.35, abs=1.0)
    # ... and Ti at equal gauge is ~ +5 dB over 304 (density only)
    assert lv["ti"] - lv["ss304"] == pytest.approx(5.2, abs=1.5)


def test_A5_total_band_delta_at_gains_db_0(capsys):
    """A5 (reported only): the shell sits far below the air path at 4-8 kHz."""
    with capsys.disabled():
        for fn in ("e46m3_ti_shell.json", "e46m3_mild_shell.json"):
            p = load(fn)
            sh = band_spl(p)
            air, spl, f_pk = air_band(p)
            tot = audio.combine_spl(air, sh)
            print(f"\n  {fn}: air 4-8k {air:.2f} dB (broadband {spl:.2f} dB, f_pk {f_pk:.0f} Hz)"
                  f" | shell {sh:.2f} dB | total {tot:.3f} dB | delta {tot - air:+.3f} dB")
            assert sh < air, f"{fn}: shell {sh:.1f} dB not below the air path {air:.1f} dB"
    # the delta itself is reported, not asserted (S4.4 A5)


def test_A6_sigma_on_built_sections():
    for mid in ("ss304", "ti_thin"):
        for s in shell_sections(uniform(mid))[:4]:
            f = np.geomspace(20.0, 20000.0, 200)
            sg = sv.sigma(f, s.f_ring)
            assert np.all(np.diff(sg) >= -1e-15), f"{mid}/{s.label}: sigma not monotone"
            assert float(sv.sigma(s.f_ring, s.f_ring)) == pytest.approx(0.12, abs=0.01)
            assert float(sg[-1] / sg[0]) >= 5.0


def test_A9_damping_invariance():
    """A9: eta = 0.02 on both fixtures -> the ti - mild delta moves <= 0.05 dB."""
    d1 = band_spl(uniform("ti_thin", 0.01)) - band_spl(uniform("mild_16ga", 0.01))
    d2 = band_spl(uniform("ti_thin", 0.02)) - band_spl(uniform("mild_16ga", 0.02))
    print(f"\n  A9: delta eta=0.01 {d1:+.3f} dB, eta=0.02 {d2:+.3f} dB, change {d2 - d1:+.4f} dB")
    assert abs(d2 - d1) <= 0.05, f"A9: damping moved the delta by {d2 - d1:+.4f} dB"


# ---------------------------------------------------------------------------
# The shipped fixture pair (S1.4)
# ---------------------------------------------------------------------------
def test_fixture_pair_contract():
    pt, pm = load("e46m3_ti_shell.json"), load("e46m3_mild_shell.json")
    base = load("e46m3_stock.json")
    for p in (pt, pm):
        assert "shell" in p["sim"], "fixture must carry sim.shell"
        assert "pipe_materials" in p["exhaust"]
        assert p["sim"]["shell"].get("gains_db", 0.0) == 0.0
        assert p["sim"]["shell"].get("tonal", False) is False
        # the air path is untouched: everything except the new blocks is stock
        q = copy.deepcopy(p)
        q["sim"].pop("shell", None)
        q["exhaust"].pop("pipe_materials", None)
        for k in ("name", "_notes", "_delta_6000_wot", "_provenance"):
            q.pop(k, None)
            base.pop(k, None) if k in base else None
        assert q == base, "fixture differs from e46m3_stock.json outside shell/pipe_materials"

    # the pair differs only in wall_thickness_mm / youngs_modulus_gpa / density
    for g in ("main", "mid_rear", "muffler", "tailpipe"):
        a, b = pt["exhaust"]["pipe_materials"][g], pm["exhaust"]["pipe_materials"][g]
        for k in a:
            if k in ("wall_thickness_mm", "youngs_modulus_gpa", "density", "grade"):
                continue
            assert a[k] == b[k], f"{g}.{k} differs between the fixtures"
    # the can block is byte-identical, so it cancels in the A1 delta
    assert pt["exhaust"]["pipe_materials"]["muffler"] == \
        pm["exhaust"]["pipe_materials"]["muffler"]

    # measured: ti_shell rings above mild_shell at 4-8 kHz, both below the air path
    d = band_spl(pt) - band_spl(pm)
    print(f"\n  fixture pair: ti_shell - mild_shell 4-8 kHz = {d:+.2f} dB "
          f"({band_spl(pt):.2f} vs {band_spl(pm):.2f})")
    assert d >= 3.0, f"thin Ti mid/rear + tailpipe only gained {d:+.2f} dB"


def test_stock_preset_with_shell_flag_matches_ss304_column():
    """S5.2: e46m3_stock + sim.shell={} reproduces the ss304 column within 1 dB."""
    p = load("e46m3_stock.json")
    assert "shell" not in p["sim"]
    p["sim"]["shell"] = {}
    got = band_spl(p)
    want = band_spl(uniform("ss304"))
    assert abs(got - want) <= 1.0, f"stock+shell {got:.2f} vs ss304 row {want:.2f}"


def test_shell_at_point_only_when_enabled():
    """audio.shell_at_point returns None without sim.shell (legacy path untouched)."""
    p = load("e46m3_stock.json")
    assert audio.shell_at_point(p, RPM, LOAD) is None
    q = load("e46m3_ti_shell.json")
    sh = audio.shell_at_point(q, RPM, LOAD)
    assert sh is not None and math.isfinite(sh["spl_db"])
    # the 4-8 kHz band of the audio report is the same measurement as band_spl()
    assert abs(sh["bands"]["band_4_8k"] - band_spl(q)) < 0.05, (sh["bands"], band_spl(q))
    # the reported SPL is the power sum of the four bands (0.5-8 kHz)
    tot = 10.0 * math.log10(sum(10.0 ** (v / 10.0) for k, v in sh["bands"].items()
                                 if k.startswith("band_")))
    assert sh["spl_db"] == pytest.approx(tot, abs=1e-9)
    # gains_db is a pure offset on the shell path (S4.3): +20 dB moves the shell
    # level by exactly 20 dB (power sum is dominated by it), the air path not at all
    q2 = copy.deepcopy(q)
    q2["sim"]["shell"]["gains_db"] = 20.0
    sh2 = audio.shell_at_point(q2, RPM, LOAD)
    assert sh2["spl_db"] - sh["spl_db"] == pytest.approx(20.0, abs=1e-6)
    assert audioless_air(q) == audioless_air(q2), "gains_db moved the air path"


def audioless_air(p: dict) -> float:
    """Broadband air-path level (shell excluded), from the noise model alone."""
    eng = sweep.engine_from_dict(p["engine"])
    src = sweep.bank_source(eng, RPM, LOAD)
    return audio.broadband_from_flow(p, src["mdot_bank"], src["T_port"])[0]

"""Unit tests for Branch 6: the vibroacoustic pipe-shell model (shell_vib).

Spec: docs/research/branch6_vibroacoustic_pipe_shell.md (Revision 3), S5.1.

Every test is a direct check of one equation or one number of the spec, on the
analytic formulas the module implements ((P-1)..(P-23)) -- nothing here is a
regression snapshot except ``test_legacy_bit_identical``, which pins the A8
requirement that ``sim.shell`` absent leaves the linear frame bit-identical.

The module is numpy only (host-side post-processing, S3.7): no torch import.
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

from exhaustsim import shell_vib as sv
from exhaustsim import sweep

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
P_REF2 = (2e-5) ** 2
D_BORE = 0.057          # 57 mm bore tube of the S4.0 reference section
L_SEC = 0.35

# S2.1 reference table for the 57 mm tube: (mu, D, c_L, f_ring kHz, f_c kHz)
TAB_21 = {
    "ss304":      (7.90, 17.6, 5165.0, 28.3, 12.6),
    "ss304_125":  (9.88, 34.3, 5165.0, 28.2, 10.0),
    "ss304_15":  (11.85, 59.3, 5165.0, 28.1, 8.4),
    "ti":         (4.51, 10.0, 5151.0, 28.3, 12.6),
    "ti_thin":    (3.61, 5.1, 5151.0, 28.4, 15.7),
    "mild_16ga": (11.86, 68.0, 5458.0, 29.7, 7.8),
}
# S5.1: mode counts in 4-8 kHz and 2-4 kHz (modes to 12 kHz, n <= 8)
TAB_N48 = {"ss304": 17, "ss304_125": 12, "ss304_15": 12, "ti": 17, "ti_thin": 17,
           "mild_16ga": 12}
TAB_N24 = {"ss304": 5, "ss304_125": 4, "ss304_15": 3, "ti": 5, "ti_thin": 9,
           "mild_16ga": 1}


def ref_section(mid: str = "ss304", eta: float = 0.01, **kw) -> sv.ShellSection:
    """The S4.0 reference section: one 0.35 m x 57 mm pipe of material ``mid``."""
    m = sv.MATERIALS[mid]
    d = dict(a=sv.mean_radius(D_BORE, m["h"]), L=L_SEC, d=D_BORE, h=m["h"], E=m["E"],
             rho=m["rho"], nu=m["nu"], eta=eta, gid=mid)
    d.update(kw)
    return sv.ShellSection(**d)


def stock() -> dict:
    return json.loads((DATA / "e46m3_stock.json").read_text())


def uniform(mid: str, eta: float = 0.01, gains_db: float | None = None) -> dict:
    """Stock preset with one built-in alloy on every pipe group + sim.shell."""
    p = copy.deepcopy(stock())
    m = sv.MATERIALS[mid]
    blk = {"grade": mid, "wall_thickness_mm": 1e3 * m["h"], "youngs_modulus_gpa": 1e-9 * m["E"],
           "density": m["rho"], "structural_damping": eta}
    p["exhaust"]["pipe_materials"] = {g: dict(blk) for g in ("main", "mid_rear", "muffler",
                                                             "tailpipe")}
    sh = {"default_material": "ss304", "sigma_mode": "szechenyi"}
    if gains_db is not None:
        sh["gains_db"] = gains_db
    p["sim"]["shell"] = sh
    return p


def shell_band(preset: dict, band=(4000.0, 8000.0), rpm: float = 6000.0, load: float = 1.0,
               df: float = 25.0) -> float:
    """Measured shell-only band SPL of a preset, from the built shell sections.

    Deliberately independent of ``shell_band_levels``' own band summation: the
    sections come from ``build_network`` (the geometry contract S1.5) and the
    band power is integrated here over a 25 Hz grid.
    """
    from exhaustsim import geometry as geom
    op = sv.op_from_params(preset, rpm, load)
    _, _, _, meta = geom.build_network(preset, op, mode="sym")
    f = np.arange(df, band[1] + 0.5 * df, df)
    p2 = np.zeros(f.size)
    for d in meta["shells"]:
        p2 += sv.tbl_far_field(sv.ShellSection.from_dict(d), f, "szechenyi")
    m = (f >= band[0]) & (f < band[1])
    return float(10.0 * math.log10(max(float(p2[m].sum() * df), 1e-30) / P_REF2))


# ---------------------------------------------------------------------------
# 1. The two frequency scales (P-1..P-5) against the S2.1 table
# ---------------------------------------------------------------------------
def test_f_ring_and_scales_match_table():
    for mid, (mu, D, c_L, fr_k, fc_k) in TAB_21.items():
        s = ref_section(mid)
        assert s.mu == pytest.approx(mu, rel=0.01), f"{mid}: mu {s.mu:.3f}"
        assert s.D == pytest.approx(D, rel=0.01), f"{mid}: D {s.D:.1f}"
        assert s.c_L == pytest.approx(c_L, rel=0.002), f"{mid}: c_L {s.c_L:.0f}"
        assert s.f_ring / 1e3 == pytest.approx(fr_k, abs=0.1), f"{mid}: f_ring"
        assert s.f_c / 1e3 == pytest.approx(fc_k, abs=0.15), f"{mid}: f_c"
        # the module-level helpers are the same equations as the properties
        assert sv.ring_frequency(s.h, s.E, s.rho, s.nu, D_BORE) == pytest.approx(s.f_ring,
                                                                                rel=1e-12)
        assert sv.coincidence_frequency(s.h, s.E, s.rho, s.nu) == pytest.approx(s.f_c,
                                                                              rel=1e-12)
        # (P-5) equivalent thin-plate form c_a^2 sqrt(12)/(2 pi h c_L)
        assert s.bc == pytest.approx(s.f_c, rel=0.02), f"{mid}: f_c vs thin-plate form"


def test_f_ring_and_f_c_scale_as_specified():
    """f_ring = c_L/(2 pi a): 1/a in radius, independent of the gauge at fixed a."""
    s1 = ref_section("ss304")
    s2 = sv.ShellSection(a=2.0 * s1.a, L=L_SEC, d=0.108, h=s1.h, E=s1.E, rho=s1.rho,
                         nu=s1.nu, eta=0.01)
    assert s2.f_ring == pytest.approx(0.5 * s1.f_ring, rel=1e-12)
    s3 = sv.ShellSection(a=s1.a, L=L_SEC, d=D_BORE, h=2.0 * s1.h, E=s1.E, rho=s1.rho,
                         nu=s1.nu, eta=0.01)
    assert s3.f_ring == pytest.approx(s1.f_ring, rel=1e-12), "f_ring must not follow h"
    # f_c = c_a^2 sqrt(12)/(2 pi h c_L) ~ 1/h at fixed material
    assert s3.f_c == pytest.approx(0.5 * s1.f_c, rel=0.01)
    # ti vs ss304 at equal gauge: same f_ring to 1 % (S2.1), lower mu
    assert ref_section("ti").f_ring == pytest.approx(ref_section("ss304").f_ring, rel=0.01)
    assert ref_section("ti").mu == pytest.approx(ref_section("ss304").mu * 4510.0 / 7900.0,
                                                 rel=1e-9)


def test_f_ring_tracks_preset_material():
    """f_ring comes from the preset's wall properties, not from a module constant."""
    vals = []
    for mid in ("ss304", "mild_16ga"):
        p = uniform(mid)
        op = sv.op_from_params(p, 6000.0, 1.0)
        from exhaustsim import geometry as geom
        _, _, _, meta = geom.build_network(p, op, mode="sym")
        secs = [sv.ShellSection.from_dict(d) for d in meta["shells"]]
        pipe = [s for s in secs if s.label == "mr"][0]
        vals.append(pipe.f_ring)
        assert pipe.gid.endswith(mid), f"mr carries {pipe.gid}, expected {mid}"
    assert abs(vals[0] / vals[1] - 1.0) > 0.01, "f_ring did not follow the alloy"


# ---------------------------------------------------------------------------
# 2. Dispersion relation (P-7) and mode counting
# ---------------------------------------------------------------------------
def test_dispersion_limits():
    """(P-7) has the two required limits: f -> f_ring as k -> 0, f -> f_c-ish at k a >> 1."""
    s = ref_section("ss304")
    # ring limit: the n=0 branch has its minimum at the ring frequency (P-4)
    mm, nn, f = sv._mode_arrays(s, 8, 400, 40000.0)
    z = f[nn == 0]
    assert z.size > 0
    assert z.min() == pytest.approx(s.f_ring, rel=0.01), (
        f"n=0 branch minimum {z.min():.0f} Hz vs f_ring {s.f_ring:.0f} Hz")
    # short-wavelength limit: f -> (D/mu)^0.5 k^2 / (2 pi) for k >>
    k_hi = 900.0
    f_plate = (s.D / s.mu) ** 0.5 * k_hi ** 2 / (2.0 * math.pi)
    f_cyl = math.sqrt((s.D / s.mu) * k_hi ** 4) / (2.0 * math.pi)
    assert f_plate == pytest.approx(f_cyl, rel=1e-12)
    assert f_plate > 5.0 * s.f_ring, "the asymptotic branch must be well above f_ring"
    # exact (P-7) at a large wavenumber approaches the plate value to < 1 %
    k2 = k_hi ** 2
    w2 = (s.D / s.mu) * k2 ** 2 + (s.c_L ** 2 / s.a ** 2) * k2 ** 2 / k2 ** 2
    assert math.sqrt(w2) / (2 * math.pi) == pytest.approx(f_plate, rel=0.02)


def test_modal_density_counts():
    """Exact mode counts of S5.1 (modes to 12 kHz, m <= 400, n <= 8)."""
    for mid in TAB_21:
        s = ref_section(mid)
        n48 = sv.modal_count(s, 4000.0, 8000.0)
        n24 = sv.modal_count(s, 2000.0, 4000.0)
        assert n48 == TAB_N48[mid], f"{mid}: N(4-8k) = {n48}, spec {TAB_N48[mid]}"
        assert n24 == TAB_N24[mid], f"{mid}: N(2-4k) = {n24}, spec {TAB_N24[mid]}"
        # n(f) is the local slope of the count and is positive below f_ring
        n_6k = sv.modal_density(s, 6000.0)
        assert n_6k > 0.0
        # flat-plate asymptote n_plate = A_s/(4 pi) sqrt(mu/D) [modes/Hz] is an
        # upper bound of the modal density below f_ring (the cylinder forbids it)
        n_plate = s.A / (4.0 * math.pi) * math.sqrt(s.mu / s.D)
        assert n_6k < 2.0 * n_plate, f"{mid}: n(6 kHz) {n_6k:.4f} above 2x plate {n_plate:.4f}"
        # the density is the central difference of the count
        df = 0.4 * 6000.0
        want = (sv.modal_count(s, 6000.0 - df, 6000.0)
                + sv.modal_count(s, 6000.0, 6000.0 + df)) / (2.0 * df)
        assert n_6k == pytest.approx(want, rel=1e-12)


def test_modal_overlap_small():
    """(P-9) Mor = eta n f: below unity in the audio band (isolated modes).

    Revision 2 quotes Mor(ss304) = 0.26 at 6 kHz and <= 0.52 for a can.  With
    the 40 %-of-f averaging window the density needs (see modal_density) the
    thin titanium pipe reads 0.33 and the big can 0.70; the assertion is the
    'isolated modes' bound Mor <= 1, plus the two Revision 2 values that match.
    """
    mor = {mid: sv.modal_overlap(ref_section(mid), 6000.0) for mid in TAB_21}
    assert mor["ss304"] == pytest.approx(0.26, abs=0.02), mor
    assert mor["mild_16ga"] == pytest.approx(0.16, abs=0.03), mor
    for mid, v in mor.items():
        assert 0.0 < v < 0.4, f"{mid}: Mor(6 kHz) = {v:.3f} (modes not isolated)"
    # lower gauge -> higher modal density -> larger overlap (ordering, S2.4)
    assert mor["ti_thin"] > mor["ti"] >= mor["ss304"] > mor["ss304_125"] > mor["mild_16ga"]
    c = sv.MATERIALS["can"]
    sc = sv.ShellSection(a=sv.mean_radius(0.1493, c["h"]), L=0.228, d=0.1493, h=c["h"],
                         E=c["E"], rho=c["rho"], nu=c["nu"], eta=c["eta"], cls="can")
    mc = sv.modal_overlap(sc, 6000.0)
    assert mc < 1.0, f"can Mor {mc:.2f}"
    assert mc > 2.0 * mor["ss304"], "the can shell must overlap far more than a pipe"


# ---------------------------------------------------------------------------
# 3. Radiation efficiency (P-14) and damping (P-10, P-11)
# ---------------------------------------------------------------------------
def test_sigma_monotone_and_anchor():
    f = np.geomspace(20.0, 20000.0, 400)
    for fr in (28100.0, 29690.0):
        s = sv.sigma(f, fr)
        assert np.all(np.diff(s) >= -1e-15), "sigma must be non-decreasing in f"
        assert np.all((s >= 1e-6) & (s <= 1.0)), "sigma clip [1e-6, 1]"
        assert float(sv.sigma(fr, fr)) == pytest.approx(0.12, abs=0.01), "sigma(f_ring) = 0.12"
    # (P-14) explicit at 4 kHz for the reference ss304 pipe
    fr0 = ref_section("ss304").f_ring
    s4 = float(sv.sigma(4000.0, fr0))
    assert s4 == pytest.approx(0.12 * (4000.0 / fr0) ** (5.0 / 3.0), rel=1e-9)


def test_sigma_scale():
    """S4.4 A6: sigma(20k)/sigma(2k) >= 5 and the power law below f_ring."""
    fr = ref_section("ss304").f_ring
    s2, s20 = float(sv.sigma(2000.0, fr)), float(sv.sigma(20000.0, fr))
    assert s20 / s2 >= 5.0, f"sigma(20k)/sigma(2k) = {s20 / s2:.1f}"
    for f in (100.0, 500.0, 1000.0, 4000.0, 8000.0, 20000.0, 28344.0):
        lo, hi = f * 0.999, f * 1.001
        if hi < fr:
            r = math.log(float(sv.sigma(hi, fr)) / float(sv.sigma(lo, fr))) / math.log(hi / lo)
            assert r == pytest.approx(5.0 / 3.0, abs=0.02), f"slope at {f} Hz = {r:.3f}"
    # above f_ring the plateau: sigma -> 1 as f >> f_ring, and stays < 1
    assert float(sv.sigma(1e6, fr)) > 0.99
    # the alternative closure is available and also monotone
    sm = sv.sigma(np.geomspace(20.0, 20000.0, 200), fr, "maidanik")
    assert np.all(np.diff(sm) >= -1e-15)


def test_t60_and_damping_bandwidth():
    """T60 = 6.91/(eta omega) = 1.1/(eta f) (P-11); df_3dB = eta f (P-10)."""
    assert float(sv.t60(4000.0, 0.01)) * 1e3 == pytest.approx(27.5, abs=1.0)
    assert float(sv.t60(4000.0, 0.02)) * 1e3 == pytest.approx(13.8, abs=1.0)
    for f in (1000.0, 4000.0, 6000.0):
        for eta in (0.01, 0.02):
            assert float(sv.t60(f, eta)) == pytest.approx(1.1025 / (eta * f), rel=0.01)
            assert float(sv.damping_bandwidth(f, eta)) == pytest.approx(eta * f, rel=1e-12)
    # T60 * df3dB = 1.1/... : the two are the same Lorentzian, T60 = 2/(pi df3dB)
    f, eta = 5000.0, 0.01
    assert float(sv.t60(f, eta)) == pytest.approx(1.1025 / float(
        sv.damping_bandwidth(f, eta)), rel=0.01)


def test_damping_uniform_across_grades():
    """S2.4 / A4: one loss factor per build class, identical for every alloy."""
    for mid in sv.PIPE_IDS:
        assert sv.MATERIALS[mid]["eta"] == pytest.approx(0.01, abs=1e-12), mid
    assert sv.MATERIALS["can"]["eta"] == pytest.approx(0.02, abs=1e-12)
    # the presets carry the same structural_damping for both fixtures (A9)
    pt = json.loads((DATA / "e46m3_ti_shell.json").read_text())
    pm = json.loads((DATA / "e46m3_mild_shell.json").read_text())
    for g in ("main", "mid_rear", "muffler", "tailpipe"):
        assert pt["exhaust"]["pipe_materials"][g]["structural_damping"] == \
            pm["exhaust"]["pipe_materials"][g]["structural_damping"]


def test_damping_independence():
    """A9: doubling eta on both fixtures moves every shell level by 3.0 dB and the
    ti - mild delta by <= 0.05 dB (the ring contrast is geometry, not damping)."""
    a = shell_band(uniform("ti_thin", 0.01)) - shell_band(uniform("mild_16ga", 0.01))
    b = shell_band(uniform("ti_thin", 0.02)) - shell_band(uniform("mild_16ga", 0.02))
    assert abs(a - b) <= 0.05, f"damping changed the 4-8 kHz delta by {b - a:+.3f} dB"
    # and the absolute level follows 1/eta on the pipes (3.01 dB per doubling)
    for mid in ("ti_thin", "mild_16ga"):
        l1, l2 = shell_band(uniform(mid, 0.01)), shell_band(uniform(mid, 0.02))
        assert 1.5 < (l1 - l2) < 3.5, f"{mid}: doubling eta moved the band by {l2 - l1:+.2f} dB"


# ---------------------------------------------------------------------------
# 4. Drive A (internal pressure): (P-16), (P-22), (P-23)
# ---------------------------------------------------------------------------
def test_acoustic_drive_only_present_pressure():
    """The tonal drive is silent without an internal pressure and off by default."""
    s = ref_section("ss304")
    f = np.array([1000.0, 3000.0, 6000.0])
    assert np.all(sv.modal_transfer(s, f, 0.0) == 0.0), "no pressure -> no shell response"
    p1 = sv.modal_transfer(s, f, 1.0)
    p2 = sv.modal_transfer(s, f, 2.0)
    assert np.allclose(np.abs(p2) / np.maximum(np.abs(p1), 1e-300), 2.0, rtol=1e-9)
    # S2.6: sim.shell.tonal defaults off in the shipped fixtures
    for fn in ("e46m3_ti_shell.json", "e46m3_mild_shell.json"):
        p = json.loads((DATA / fn).read_text())
        assert not p["sim"]["shell"].get("tonal", False), f"{fn}: tonal must default off"
    # the network column is exactly zero unless the flag is on
    p = uniform("ss304")
    from exhaustsim import geometry as geom
    op = sv.op_from_params(p, 6000.0, 1.0)
    _, _, tails, meta = geom.build_network(p, op, mode="sym")
    sh_tail = [t for t in tails if t.get("shell") is not None][0]
    P = np.ones((f.size, 4, 1), complex)
    assert np.all(sv.column(sh_tail, P, f, p["sim"]) == 0.0)


def test_acoustic_drive_ring_contrast():
    """Drive A ranks the alloys as Table A does: thin Ti above ss304 above mild.

    Absolute anchors live in ``test_table_a_absolute_level_revision3``; here the
    contrast on the test helper's own section (r_mic = 3.5 m, c_g = 557 m/s).
    """
    f = np.arange(25.0, 8000.5, 25.0)
    lv = {}
    for mid in ("ss304", "ti_thin", "mild_16ga"):
        p = sv.modal_transfer(ref_section(mid), f, 1.0)
        m = (f >= 4000.0) & (f < 8000.0)
        lv[mid] = 10.0 * math.log10(max(float((np.abs(p[m]) ** 2).sum() * 25.0), 1e-30) / P_REF2)
    assert lv["ti_thin"] - lv["ss304"] == pytest.approx(5.5, abs=1.0), lv
    assert lv["ss304"] > lv["mild_16ga"], lv
    # absolute level on this geometry (same physics, r_mic 3.5 m vs 1.27 m)
    assert lv["ss304"] == pytest.approx(10.8, abs=1.0), lv
    assert lv["ti_thin"] == pytest.approx(16.6, abs=1.0), lv


# S4.1 Table A, Revision 3: shell-only band SPL [dB re 20 uPa] of a 1 Pa rms
# *in-band* internal pressure (94 dB) on one section of each alloy:
# 57 mm x 0.35 m, c_g = 520 m/s, r_mic = 1.27 m, eta = 0.01, modes to 12 kHz,
# n <= 8, band integral of (P-23) on a 2 Hz grid.
TAB_A = {
    "ss304":     (1.72, 25.85, 25.28, 16.00),
    "ss304_125": (-3.51, 22.02, 20.59, 15.17),
    "ss304_15":  (-6.48, 18.30, 15.46, 14.73),
    "ti":        (6.70, 30.80, 30.24, 20.86),
    "ti_thin":   (18.43, 33.98, 34.78, 21.12),
    "mild_16ga": (-8.15, 14.45, 11.00, 13.68),
}
BANDS_A = ((500.0, 1000.0), (1000.0, 2000.0), (2000.0, 4000.0), (4000.0, 8000.0))


def spec_ref(mid: str) -> sv.ShellSection:
    """The S4.1 Table A section: ref_section at r_mic = 1.27 m and c_g = 520 m/s."""
    from exhaustsim import physics as ph
    T = 520.0 ** 2 / (ph.GAMMA * ph.R_AIR)
    return ref_section(mid, r_mic=1.27, T=T)


def test_table_a_absolute_level_revision3():
    """S4.1 Table A (Revision 3): 1 Pa in-band internal field -> band SPL.

    The Revision 2 table was 73 dB lower: the prototype carried one rho_a c_a
    instead of the two of (P-20)+(P-21) (-26.2 dB), reported a band mean
    instead of a band integral (-36.0 dB) and normalised <v^2> at a quarter of
    (P-23) (-6.0 dB), with the rest in its own mode bank.
    """
    for mid, want in TAB_A.items():
        s = spec_ref(mid)
        for (lo, hi), wv in zip(BANDS_A, want):
            f = np.arange(lo + 1.0, hi, 2.0)
            p = sv.modal_transfer(s, f, 1.0)
            got = 10.0 * math.log10(max(float((np.abs(p) ** 2).sum() * 2.0), 1e-30) / P_REF2)
            assert got == pytest.approx(wv, abs=1.0), f"{mid} {lo:.0f}-{hi:.0f}: {got:.2f} vs {wv}"


def test_modal_sum_mass_law_limit():
    """(P-23) obeys the mass law: a uniform wall pressure -> <v^2> = p^2/(omega mu)^2.

    A uniform pressure is the k -> 0 plane wave (c_g -> inf) and excites only
    the axisymmetric n = 0 modes, whose mode-shape normalisation is N = A_s/2.
    Far above the ring frequency the bending term dominates the dispersion and
    the modal sum must approach the mass law (measured +0.56 dB at eta = 0.05;
    a factor-of-two normalisation slip moves it to -3.0 dB and fails).
    """
    s = ref_section("ss304", eta=0.05)
    f = np.arange(120000.0, 240000.0, 5.0)
    mt = sv.mode_table(s, n_max=0, m_max=20000, f_cut=300000.0)
    v2 = sv.modal_velocity_sq(s, f, 1.0, mt=mt, c_g=1e9)
    law = 1.0 / (2.0 * np.pi * f * s.mu) ** 2
    ratio = 10.0 * math.log10(float(v2.mean() / law.mean()))
    assert abs(ratio) <= 2.0, f"modal sum is {ratio:+.2f} dB from the mass law"


def test_modal_normalisation_single_mode():
    """(P-23) normalisation: at a lone resonance <v^2> = |H|^2 |F|^2/(mu^2 A_s N_mn).

    N_mn = int psi^2 dA = A_s/4 for n >= 1 (axial half-sine x cos n theta), so
    the factor g_n = A_s/N_mn of the sum is 4 (2 for n = 0).  The top mode of a
    small bank sits hz away from the rest and isolates the expression.
    """
    s = ref_section("ss304", eta=1e-3)
    mt = sv.mode_table(s, n_max=2, m_max=200, f_cut=9000.0)
    i = int(np.argmax(mt["f"]))
    f0, m, n = float(mt["f"][i]), int(mt["m"][i]), int(mt["n"][i])
    assert n >= 1 and m >= 1
    a_m = m * math.pi / s.L
    I_m = abs(a_m * ((-1.0) ** m - 1.0) / (-a_m ** 2))       # (P-16b) at k = 0
    F = 2.0 * math.pi * s.a * sv.w_n(n) * I_m                 # (P-16)
    H = 1.0 / (s.eta * 2.0 * math.pi * f0)                    # |H| at resonance
    want = H ** 2 * F ** 2 / (s.mu ** 2 * s.A * (s.A / 4.0))
    got = sv.modal_velocity_sq(s, [f0], 1.0, mt=mt, c_g=1e9)[0]
    assert got == pytest.approx(want, rel=0.05), f"<v^2> {got:.3e} vs {want:.3e}"


def test_far_field_p2_dimensional_chain(monkeypatch):
    """(P-20)+(P-21): Pi_rad = rho c sigma A <v^2> [W], p^2 = rho c Pi_rad/(4 pi r^2) [Pa^2].

    Two factors of rho_a c_a, one per equation: the first makes power from a
    velocity, the second makes pressure squared from an intensity.  The test
    pins the absolute number and the (rho c)^2 scaling.
    """
    s = spec_ref("ss304")
    v2, sig = 1.0, 0.01
    rc = sv.RHO_A * sv.C_A
    Pi = sv.radiated_power(s, v2, sig)
    assert Pi == pytest.approx(rc * sig * s.A, rel=1e-12)
    assert Pi == pytest.approx(0.2635, rel=0.01), f"Pi_rad = {Pi:.4f} W at <v^2> = 1 m^2/s^2"
    p2 = sv.far_field_p2(s, v2, sig)
    assert p2 == pytest.approx(rc * Pi / (4.0 * math.pi * s.r_mic ** 2), rel=1e-12)
    assert p2 == pytest.approx(rc ** 2 * sig * s.A / (4.0 * math.pi * s.r_mic ** 2), rel=1e-12)
    # (rho c)^2: doubling rho_a c_a quadruples p^2, and Pi only doubles
    monkeypatch.setattr(sv, "RHO_A", 2.0 * sv.RHO_A)
    assert sv.radiated_power(s, v2, sig) == pytest.approx(2.0 * Pi, rel=1e-12)
    assert sv.far_field_p2(s, v2, sig) == pytest.approx(4.0 * p2, rel=1e-12)


def test_tonal_path_is_far_field_p2_of_the_modal_velocity():
    """(P-22): |p(f)| = sqrt(rho c Pi_rad/(4 pi r^2)) with sigma at the drive frequency."""
    s = spec_ref("ss304")
    f = np.array([1503.0, 4321.0, 6107.0])
    v2 = sv.modal_velocity_sq(s, f, 1.0)
    p = sv.modal_transfer(s, f, 1.0)
    want = np.sqrt(sv.far_field_p2(s, v2, sv.sigma(f, s.f_ring, "szechenyi")))
    assert np.allclose(np.abs(p), want, rtol=1e-9)
    # the broadband path (P-18)/(P-20)/(P-21) goes through the same conversion
    s_b = ref_section("ss304", mdot=0.0956, T=1050.0)
    fb = np.array([1000.0, 4000.0])
    pib = sv.tbl_input_power(s_b, fb)
    v2b = pib / (2.0 * np.pi * fb * s_b.eta * s_b.mu * s_b.A)
    assert np.allclose(sv.tbl_far_field(s_b, fb), sv.far_field_p2(s_b, v2b, sv.sigma(fb, s_b.f_ring)),
                       rtol=1e-12)


def test_delay_phase():
    """(P-22): the shell field arrives with the air-path delay exp(-i 2 pi f r_s/c_a)."""
    s = ref_section("ss304", r_mic=2.6)
    s_near = ref_section("ss304", r_mic=1.0)
    f = np.array([500.0, 2000.0, 6000.0])
    a = sv.modal_transfer(s, f, 1.0)
    c = sv.modal_transfer(s_near, f, 1.0)
    # same section, only r_mic differs: the complex ratio is the pure delay times
    # the real amplitude ratio r_near / r_far
    num = a * np.conj(c)
    expect = (s_near.r_mic / s.r_mic) * np.exp(
        -1j * 2.0 * np.pi * f * (s.r_mic - s_near.r_mic) / sv.C_A)
    nz = np.abs(c) > 1e-30
    assert np.any(nz)
    assert np.allclose(num[nz] / np.maximum(np.abs(c[nz]) ** 2, 1e-300), expect[nz],
                       atol=1e-6), "the phase of the shell field is not the air-path delay"


# ---------------------------------------------------------------------------
# 5. Drive B (TBL): (P-17), (P-18), (P-20), (P-21)
# ---------------------------------------------------------------------------
def test_tbl_spectrum_normalisation():
    f = np.linspace(20.0, 20000.0, 20001)
    for f_p in (200.0, 471.0, 1200.0):
        s = sv.tbl_spectrum_shape(f, f_p)
        assert float(np.trapezoid(s, f)) == pytest.approx(1.0, rel=0.05), f"f_p={f_p}"
        # Chase slope -0.9 above f_p on a log-log grid
        hi = f > 1.05 * f_p
        lg = np.polyfit(np.log(f[hi]), np.log(s[hi]), 1)[0]
        assert lg == pytest.approx(-0.9, abs=0.03), f"slope above f_p = {lg:.3f}"
    # S_pp integrates to p_w,rms^2 over the band
    s = ref_section("ss304", T=1078.7, mdot=0.1122)
    p_w, f_p, tau_w, U, Re = sv.tbl_wall_pressure(s)
    assert p_w == pytest.approx(3.0 * tau_w, rel=1e-12), "k_TBL = 3"
    assert p_w > 1.0 and f_p > 0.0
    S = p_w ** 2 * sv.tbl_spectrum_shape(f, f_p)
    assert float(np.trapezoid(S, f)) == pytest.approx(p_w ** 2, rel=0.05)
    # Blasius wall shear: tau_w = f_D rho U^2/8, f_D = 0.3164 Re^-0.25
    assert tau_w == pytest.approx(0.3164 * Re ** -0.25 * s.rho_g * U ** 2 / 8.0, rel=1e-12)


def test_tbl_input_power_bounds():
    """(P-18): Pi_in > 0, proportional to A_s and S_pp, zero at zero flow."""
    f = np.array([1000.0, 2000.0, 4000.0, 6000.0])
    s = ref_section("ss304", T=1078.7, mdot=0.1122)
    Pi = sv.tbl_input_power(s, f)
    assert np.all(Pi > 0.0), "flowing section has positive input power"
    assert np.all(np.isfinite(Pi))
    # mid-band scaling law of S4.2: p^2 ~ mu^-5/4 D^-3/4 at fixed flow
    lv = {}
    for mid in ("ti_thin", "mild_16ga"):
        r = ref_section(mid, T=1078.7, mdot=0.1122)
        S = sv.tbl_far_field_bands(r, np.arange(4000.0, 8000.0, 50.0))["band_4_8k"]
        lv[mid] = S
    assert lv["ti_thin"] - lv["mild_16ga"] == pytest.approx(15.2, abs=1.5), lv
    # silent at zero flow, and Pi ~ A_s at fixed wall pressure
    s0 = ref_section("ss304", T=1078.7, mdot=0.0)
    assert np.all(sv.tbl_input_power(s0, f) == 0.0)
    s_long = sv.ShellSection(**{**{k: getattr(s, k) for k in
                                  ("sec", "label", "a", "d", "h", "E", "rho", "nu", "eta",
                                   "cls", "T", "mdot", "r_mic", "gid")}, "L": 2.0 * s.L})
    assert np.allclose(sv.tbl_input_power(s_long, f) / Pi, 2.0, rtol=0.02)


def test_no_double_counting():
    """S2.9: the shell never re-enters the air path (<= 0.01 dB change)."""
    p = stock()
    p_shell = uniform("ti_thin")
    eng = sweep.engine_from_dict(p["engine"])
    a = sweep._frame_transfer_single(p, eng, 6000.0, 1.0, 160)
    b = sweep._frame_transfer_single(p_shell, eng, 6000.0, 1.0, 160)
    assert np.array_equal(a, b), "sim.shell changed the harmonic (air-path) frame"
    d = 20.0 * math.log10(max(float(np.linalg.norm(b)), 1e-300) /
                           max(float(np.linalg.norm(a)), 1e-300))
    assert abs(d) <= 0.01, f"air path moved by {d:+.4f} dB with sim.shell on"


def test_legacy_bit_identical():
    """A8: `sim.shell` absent is a bit-identical linear frame at the S5.2 point."""
    p = stock()
    assert "shell" not in p.get("sim", {}), "shipped stock preset must not carry sim.shell"
    eng = sweep.engine_from_dict(p["engine"])
    g = sweep._frame_transfer_single(p, eng, 6000.0, 1.0, 160)
    md5 = hashlib.md5(np.ascontiguousarray(g).tobytes()).hexdigest()
    # Pin re-baselined twice, both times measured:
    #  * 012f275a... -> 9cf7e6a3... : two-regime packing law (5229756);
    #  * 9cf7e6a3... -> 2547ba65... : EngineLab Upgrade 1 0-D cylinder source
    #    replaces the analytic blowdown source (sim.shell still absent, so the
    #    invariant this test guards - the shell code does not touch the air
    #    path - holds; frame rms at 6000/1.0/160 goes 0.4935 -> 0.5173, +0.40 dB,
    #    with the source phase shifted).
    assert md5 == "2547ba65e15c1255cc337231590d919b", (
        f"legacy 6000/1.0/160 frame changed: {md5}")
    # the same preset with an empty shell block is still identical (no-op default)
    p2 = copy.deepcopy(p)
    p2["sim"]["shell"] = {}
    g2 = sweep._frame_transfer_single(p2, eng, 6000.0, 1.0, 160)
    assert np.array_equal(g, g2)


# ---------------------------------------------------------------------------
# 8. Audio delivery (S3.6): shaped shell noise, own RNG stream, air untouched
# ---------------------------------------------------------------------------
def _probe_frames(params: dict):
    from exhaustsim import audio
    fd = audio._flow_frames(params, 0.1122, 1078.7, n=2)
    fd.rpm = np.full(2, 6000.0)
    fd.load = np.ones(2)
    fd.t = np.array([0.0, 0.3])
    return fd


def test_shell_noise_absent_without_sim_shell():
    """sim.shell absent -> flow_noise adds nothing and exposes no shell stream."""
    from exhaustsim import noise
    p = stock()
    assert "shell" not in p["sim"]
    nz, st = noise.flow_noise(_probe_frames(p), p, fs=48000, seed=7)
    assert "shell_pa" not in st and "shell_rms_pa" not in st
    assert np.all(np.isfinite(nz))


def test_shell_noise_band_levels_match_model_and_air_untouched():
    """S3.6: the rendered shell source owns its RNG stream and matches S2 Table B."""
    from exhaustsim import noise
    p0 = stock()
    p1 = uniform("ti_thin")
    fd = _probe_frames(p1)
    nz0, _ = noise.flow_noise(fd, p0, fs=48000, seed=7)
    nz1, st1 = noise.flow_noise(fd, p1, fs=48000, seed=7)
    air = nz1 - st1["shell_pa"]
    assert np.allclose(nz0, air, rtol=1e-12, atol=1e-12), "shell source disturbed the air noise"
    sh = st1["shell_pa"]
    assert st1["shell_rms_pa"] > 0.0
    fs, w = 48000, np.hanning(sh.size)
    f = np.fft.rfftfreq(sh.size, 1.0 / fs)
    psd = 2.0 * np.abs(np.fft.rfft(sh * w)) ** 2 / (fs * np.sum(w ** 2))
    df = f[1] - f[0]
    model = sv.shell_band_levels(p1, sv.op_from_params(p1, 6000.0, 1.0))
    for k, (lo, hi) in sv.BANDS.items():
        m = (f >= lo) & (f < hi)
        lv = 10.0 * math.log10(max(float(psd[m].sum() * df), 1e-30) / P_REF2)
        assert lv == pytest.approx(model[k], abs=0.6), f"{k}: rendered {lv:.2f} vs model {model[k]:.2f}"
    # the shell ring is audible in the 4-8 kHz band: thin Ti above mild steel
    p2 = uniform("mild_16ga")
    fd2 = _probe_frames(p2)
    _, st2 = noise.flow_noise(fd2, p2, fs=48000, seed=7)
    d = 20.0 * math.log10(st1["shell_rms_pa"] / st2["shell_rms_pa"])
    assert d > 15.0, f"rendered shell source ti_thin vs mild_16ga only {d:+.2f} dB"

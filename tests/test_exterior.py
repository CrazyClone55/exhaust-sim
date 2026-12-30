"""Tests for exhaustsim.exterior (ground reflection, directivity, tail factor).

Reference numbers are from docs/research/branch3_exterior_intake.md sections 1.5,
2.3 and 3.2 (tables marked † there were generated with the same formulas).

Sign convention under test: intrinsic e^{+i w t}, far field e^{-i k r}/r; porous
impedance Im Z <= 0, reflected path contributes Q e^{-i k R2}/R2.
"""
from __future__ import annotations

import numpy as np
import pytest

from exhaustsim.exterior import (
    C_AIR,
    comb_report,
    ground_Q,
    normal_alpha,
    pipe_directivity,
    pipe_gain0,
    pipe_reflection_mag,
    porous_Z,
    tail_factor,
)

# default preset geometry: d = 1.0 m behind, dy = 0.9 m lateral, h_s = h_m = 0.35 m
D, DY, H = 1.0, 0.9, 0.35
R1 = np.sqrt(D * D + DY * DY + (H - H) ** 2)          # 1.3454
R2 = np.sqrt(D * D + DY * DY + (H + H) ** 2)          # 1.5166
DR = R2 - R1                                          # 0.17121
COS_G = (H + H) / R2                                  # 0.4616
F_NULL1 = C_AIR / (2.0 * DR)                          # 1001.68 Hz
TAIL_DIAM = 0.06


def _tail(**kw):
    t = dict(
        r=R1, r2=R2, cos_g=COS_G, cos_d1=D / R1, cos_d2=D / R2, diam=TAIL_DIAM
    )
    t.update(kw)
    return t


def _comb_db(f, Q, r1=R1, r2=R2):
    """|1 + Q (r1/r2) exp(-i k dr)| in dB (doc section 1.2)."""
    k = 2.0 * np.pi * np.asarray(f, float) / C_AIR
    return 20.0 * np.log10(np.abs(1.0 + Q * (r1 / r2) * np.exp(-1j * k * (r2 - r1))))


# ---------------------------------------------------------------------------
# porous_Z / normal_alpha
# ---------------------------------------------------------------------------
def test_porous_alpha_matches_doc_tables():
    """Doc 2.3: Miki normal-incidence alpha, semi-infinite and 50 mm layer."""
    f = np.array([125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0])
    semi = {
        3e4: [0.44, 0.58, 0.73, 0.84, 0.92, 0.96],
        1e5: [0.23, 0.34, 0.47, 0.62, 0.76, 0.87],
        2e7: [0.009, 0.014, 0.021, 0.032, 0.050, 0.077],
    }
    for sigma, ref in semi.items():
        np.testing.assert_allclose(normal_alpha(f, sigma), ref, atol=0.01)
    # 50 mm layer on a rigid backing (-i Zc cot(kc t))
    np.testing.assert_allclose(
        normal_alpha(f, 3e4, 0.05), [0.11, 0.31, 0.67, 0.90, 0.91, 0.97], atol=0.015
    )
    np.testing.assert_allclose(
        normal_alpha(f, 1e5, 0.05), [0.18, 0.34, 0.49, 0.62, 0.76, 0.87], atol=0.015
    )


def test_porous_Z_convention_model_and_shape():
    """e^{+iwt} passive: Re Z > 0, Im Z <= 0; scalar in -> 0-d array, array in -> same shape."""
    Z = porous_Z(1000.0, 2e7)
    assert isinstance(Z, np.ndarray) and Z.shape == ()
    assert Z.real > 1.0 and Z.imag < 0.0

    fa = np.array([125.0, 500.0, 2000.0])
    Za = porous_Z(fa, 2e7)
    assert isinstance(Za, np.ndarray) and Za.shape == fa.shape
    assert np.all(Za.real > 0.0) and np.all(Za.imag <= 0.0)

    # semi-infinite Z is the characteristic impedance of the model; Miki vs DB differ
    Zdb = porous_Z(fa, 2e7, model="db")
    assert Zdb.shape == fa.shape and np.all(Zdb.imag < 0.0)
    assert not np.allclose(Zdb, Za)

    # alpha identity
    np.testing.assert_allclose(
        normal_alpha(fa, 3e4), 1.0 - np.abs((porous_Z(fa, 3e4) - 1) / (porous_Z(fa, 3e4) + 1)) ** 2
    )

    with pytest.raises(ValueError):
        porous_Z(fa, 3e4, model="nope")
    with pytest.raises(ValueError):
        porous_Z(fa, 0.0)


def test_porous_Z_edge_frequencies_finite():
    """f = 0 / 1e-9 stay finite (no 0/0, no RuntimeWarning) for Z and alpha."""
    f = np.array([0.0, 1e-9, 1e-3, 1.0])
    for t in (0.0, 0.05):
        Z = porous_Z(f, 3e4, t)
        a = normal_alpha(f, 3e4, t)
        assert np.all(np.isfinite(Z)) and np.all(np.isfinite(a))
        assert np.all((a >= 0.0) & (a <= 1.0))
    # negative frequencies mirror |f| (passive), not NaN from fractional powers
    Zn = porous_Z(-1000.0, 3e4)
    assert np.isfinite(Zn) and Zn.imag < 0.0


# ---------------------------------------------------------------------------
# ground_Q
# ---------------------------------------------------------------------------
def test_ground_Q_edge_cases_finite():
    """f = 0, R2 -> huge, cos_g = 0 all return finite Q (no warning)."""
    for args in [
        (0.0, 2e7, R2, COS_G, 0.0),
        (1e-9, 2e7, R2, COS_G, 0.0),
        (1000.0, 2e7, 1e12, COS_G, 0.0),
        (1.0, 2e7, 1e9, COS_G, 0.0),
        (1000.0, 2e7, R2, 0.0, 0.0),
        (0.0, 3e4, R2, COS_G, 0.05),
    ]:
        Q = ground_Q(*args)
        assert np.all(np.isfinite(Q)), args
    # at DC the spherical wave collapses onto the plane-wave value 1 (rigid-ish)
    assert abs(ground_Q(0.0, 2e7, R2, COS_G) - 1.0) < 0.05


def test_ground_Q_passive_bounded():
    """Passive ground: |Q| <= 1 (to 0.5 %) for semi-infinite ground, default geometry."""
    f = np.logspace(1.5, 4.3, 200)
    for sigma in (3e4, 1e5, 2e6, 2e7, 2e8, 1e9):
        q = np.abs(ground_Q(f, sigma, R2, COS_G))
        assert np.all(np.isfinite(q))
        assert q.max() <= 1.005, (sigma, q.max())
    # dense / very hard ground stays below 1
    for sigma in (2e7, 2e8):
        assert np.abs(ground_Q(f, sigma, R2, COS_G)).max() <= 1.0005


def test_ground_Q_rigid_limit_and_comb_notch():
    """sigma -> infinity: |Q| -> 1 and notch depth -> 20 log10(1 - r1/r2) = -18.9 dB."""
    f = np.array([125.0, 500.0, 1002.0, 2000.0, 4000.0])
    Q = ground_Q(f, 1e10, R2, COS_G)  # sigma -> infinity: Zs -> infinity, Rp -> 1
    assert np.allclose(np.abs(Q), 1.0, atol=0.002)
    # "very hard" (2e8) is within 2 % of rigid over the audio band
    assert np.allclose(np.abs(ground_Q(f, 2e8, R2, COS_G)), 1.0, atol=0.02)

    ff = np.linspace(800.0, 1200.0, 4001)
    curve = _comb_db(ff, ground_Q(ff, 2e8, R2, COS_G))
    i = int(np.argmin(curve))
    assert abs(ff[i] - F_NULL1) < 5.0
    depth_ref = 20.0 * np.log10(1.0 - R1 / R2)  # -18.93 dB
    assert abs(curve[i] - depth_ref) < 1.0
    # coherent +6 dB plateau (20 log10(1 + r1/r2) = +5.51 dB) below the c/(4 dr) edge
    ff_low = np.linspace(20.0, 400.0, 381)
    assert _comb_db(ff_low, ground_Q(ff_low, 2e8, R2, COS_G)).max() > 5.0


def test_ground_Q_dense_asphalt_table_and_dip():
    """Doc 1.5 row sigma=2e7: |Q| column, DeltaL column and the ~-16.5 dB first dip."""
    f = np.array([125.0, 500.0, 850.0, 1002.0, 2000.0, 3003.0, 6000.0])
    ref_q = [1.00, 0.99, 0.98, 0.97, 0.95, 0.94, 0.90]
    ref_dl = [5.33, 2.31, -7.75, -16.55, 5.31, -13.81, 5.05]
    Q = ground_Q(f, 2e7, R2, COS_G)
    np.testing.assert_allclose(np.abs(Q), ref_q, atol=0.02)
    np.testing.assert_allclose(_comb_db(f, Q), ref_dl, atol=1.0)

    # first null, on a fine grid: within a few dB of the doc's 16.6 dB, and within
    # ~2 % of f_null1 (arg Q shifts the minimum a few Hz sideways)
    ff = np.linspace(900.0, 1100.0, 4001)
    curve = _comb_db(ff, ground_Q(ff, 2e7, R2, COS_G))
    i = int(np.argmin(curve))
    assert 950.0 < ff[i] < 1050.0
    assert abs(curve[i] + 16.55) < 2.0


def test_ground_Q_porous_asphalt_washes_comb_out():
    """Doc 1.5: sigma=3e4 gives |Q| ~ 0.3 and no deep null (absorption kills the comb)."""
    f = np.array([500.0, 850.0, 1002.0, 2000.0, 3003.0, 4000.0])
    q = np.abs(ground_Q(f, 3e4, R2, COS_G))
    assert np.all((q > 0.25) & (q < 0.45)), q
    np.testing.assert_allclose(
        np.abs(ground_Q(np.array([125.0, 250.0, 4000.0]), 3e4, R2, COS_G)),
        [0.85, 0.65, 0.29],
        atol=0.03,
    )

    ff = np.linspace(800.0, 1200.0, 2001)
    curve = _comb_db(ff, ground_Q(ff, 3e4, R2, COS_G))
    assert curve.min() > -4.0, curve.min()  # no deep null
    assert abs(curve.max()) < 4.0


# ---------------------------------------------------------------------------
# Directivity
# ---------------------------------------------------------------------------
def test_pipe_reflection_mag_fit():
    """Two-piece LS fit: 0 <= |R| <= 1, continuous at ka = 1, monotone decreasing."""
    ka = np.array([0.0, 1e-9, 0.01, 0.1, 0.5, 0.999, 1.0, 1.001, 2.0, 3.0, 5.0])
    R = pipe_reflection_mag(ka)
    assert np.all((R >= 0.0) & (R <= 1.0))
    assert R[0] == 1.0 and abs(R[1] - 1.0) < 1e-5
    assert abs(R[6] - R[5]) < 0.005  # piece joins continuously at ka = 1 (0.7086/0.7127)
    grid = np.linspace(0.05, 5.0, 300)
    assert np.all(np.diff(pipe_reflection_mag(grid)) < 0.0)
    # small-ka behaviour: 1 - |R|^2 ~ ka^2 (monopole limit of G0)
    assert abs((1.0 - pipe_reflection_mag(1e-4) ** 2) / 1e-8 - 1.0) < 0.05
    # negative ka is clamped to 0
    assert np.allclose(pipe_reflection_mag(np.array([-1.0, -0.1])), 1.0)


def test_pipe_directivity_doc_table_low_ka():
    """Doc 3.2 table: closed form equals the exact-LS table to ~0.05 at ka = 0.5, 1."""
    angles = np.array([0.0, 45.0, 90.0, 135.0, 180.0])
    ct = np.cos(np.deg2rad(angles))
    table = {
        0.5: [1.00, 0.95, 0.86, 0.85, 0.90],
        1.0: [1.00, 0.88, 0.67, 0.60, 0.71],
    }
    for ka, ref in table.items():
        got = pipe_directivity(ct, ka)
        np.testing.assert_allclose(got, ref, atol=0.06, err_msg=f"ka={ka}")


def test_pipe_directivity_doc_table_high_ka():
    """ka = 2, 3: the doc table is the exact LS integral; the closed form tracks it.

    Measured diffs for the implemented corrected-LS-VII.5 form: ka=3 within 0.05 at
    every angle; ka=2 within 0.11 (90 deg, 90.5 deg null region).  See the doc note
    in the final report: the closed form in doc 3.2 is missing the Bessel factor and
    is 4-7 dB off the table at ka = 2..3, this implementation restores it.
    """
    angles = np.array([0.0, 45.0, 90.0, 135.0, 180.0])
    ct = np.cos(np.deg2rad(angles))
    for ka, ref, atol in [
        (2.0, [1.00, 0.68, 0.33, 0.25, 0.35], 0.12),
        (3.0, [1.00, 0.49, 0.13, 0.09, 0.15], 0.06),
    ]:
        got = pipe_directivity(ct, ka)
        np.testing.assert_allclose(got, ref, atol=atol, err_msg=f"ka={ka}")
        # no nulls below cut-off and weak back lobe
        assert np.all(got > 0.0)


def test_pipe_directivity_invariants():
    """D(0)=1 exactly, D(pi)=|R| exactly, monotone to 90 deg, no NaN at x -> 0."""
    ka = np.array([0.01, 0.5, 1.0, 2.0, 3.0])
    assert np.all(pipe_directivity(1.0, ka) == 1.0)
    assert np.all(pipe_directivity(np.cos(0.0), ka) == 1.0)
    np.testing.assert_allclose(
        pipe_directivity(-1.0, ka), pipe_reflection_mag(ka), rtol=1e-12
    )
    th = np.linspace(0.0, np.pi / 2.0, 46)
    for k in ka:
        d = pipe_directivity(np.cos(th), k)
        assert np.all(np.isfinite(d)) and np.all(d > 0.0)
        assert np.all(np.diff(d) <= 1e-12), k  # monotone fall-off
    # the restored J1 factor makes the pattern really directive at ka = 3
    assert pipe_directivity(np.cos(np.pi / 4.0), 3.0) < 0.55
    # "none" is omni
    assert np.all(pipe_directivity(np.array([-1.0, 0.0, 1.0]), 2.0, "none") == 1.0)
    # piston: x -> 0 limit is 1 (no 0/0), D(pi) = 1, matches |2 J1(x)/x| away from 0
    assert pipe_directivity(1.0, 0.0, "piston") == 1.0
    assert pipe_directivity(np.array([1.0, -1.0]), 0.0, "piston").tolist() == [1.0, 1.0]
    assert abs(pipe_directivity(-1.0, 2.0, "piston") - 1.0) < 1e-12
    from scipy.special import j1

    ka2, th2 = 2.0, np.deg2rad(37.0)
    x = ka2 * np.sin(th2)
    assert abs(pipe_directivity(np.cos(th2), ka2, "piston") - abs(2 * j1(x) / x)) < 1e-12

    with pytest.raises(ValueError):
        pipe_directivity(0.5, 1.0, "bogus")


def test_pipe_gain0():
    """On-axis power gain: unflanged sqrt(ka^2/(1-|R|^2)), piston sqrt(ka^2/2), none 1."""
    ka = np.array([0.0, 1e-9, 0.1, 0.5, 1.0, 2.0, 3.0])
    g = pipe_gain0(ka)
    assert np.all(np.isfinite(g)) and np.all(g >= 1.0)
    assert g[0] == 1.0 and g[1] == 1.0  # ka -> 0 monopole limit, denominator guarded
    np.testing.assert_allclose(
        g[3:], np.sqrt(ka[3:] ** 2 / (1.0 - pipe_reflection_mag(ka[3:]) ** 2)), rtol=1e-12
    )
    assert np.all(np.diff(g[2:]) > 0.0)
    kp = np.array([0.5, 1.0, 2.0])
    np.testing.assert_allclose(pipe_gain0(kp, "piston"), np.sqrt(kp ** 2 / 2.0))
    assert pipe_gain0(kp, "none") == pytest.approx(np.ones(3))


# ---------------------------------------------------------------------------
# tail_factor / comb_report
# ---------------------------------------------------------------------------
def test_tail_factor_off_returns_exact_ones():
    """Both blocks missing or off -> exactly 1 (bit-for-bit free-field legacy path)."""
    f = np.array([125.0, 1000.0, 4000.0])
    for sim in ({}, {"ground": {"on": False}}, {"directivity": {"on": False}},
                {"ground": {}, "directivity": {}}):
        out = tail_factor(f, _tail(), sim)
        assert out.shape == f.shape and out.dtype == complex
        assert np.array_equal(out, np.ones(f.size, dtype=complex))


def test_tail_factor_directivity_only():
    """Only directivity on: |tail_factor| == D1 and no ground term."""
    f = np.array([125.0, 500.0, 1000.0, 2000.0, 4000.0])
    tail = _tail()
    ka = 2.0 * np.pi * f / C_AIR * (tail["diam"] / 2.0)
    for kind in ("unflanged", "piston", "none"):
        sim = {"directivity": {"on": True, "kind": kind}}
        out = tail_factor(f, tail, sim)
        D1 = pipe_directivity(tail["cos_d1"], ka, kind)
        np.testing.assert_array_equal(out, D1.astype(complex))

    # gain0 is opt-in: off by default, on multiplies D by pipe_gain0
    sim_g = {"directivity": {"on": True, "kind": "unflanged", "gain0": True}}
    out_g = tail_factor(f, tail, sim_g)
    D1_unf = pipe_directivity(tail["cos_d1"], ka, "unflanged")
    np.testing.assert_allclose(
        np.abs(out_g), D1_unf * pipe_gain0(ka, "unflanged"), rtol=1e-12
    )
    assert np.all(np.abs(out_g) > np.abs(tail_factor(f, tail, {"directivity": {"on": True}})))


def test_tail_factor_ground_formula_and_comb():
    """Ground term = D1 + Q (r1/r2) D2 exp(-i k dr); dense asphalt notches at f_null1."""
    f = np.array([500.0, 1002.0, 2000.0])
    tail = _tail()
    k = 2.0 * np.pi * f / C_AIR
    a = tail["diam"] / 2.0
    Q = ground_Q(f, 2e7, R2, COS_G, 0.0, "miki")
    D1 = pipe_directivity(tail["cos_d1"], k * a)
    D2 = pipe_directivity(tail["cos_d2"], k * a)
    ref = D1 + Q * (R1 / R2) * D2 * np.exp(-1j * k * (R2 - R1))

    sim = {
        "ground": {"on": True, "model": "miki", "sigma": 2e7, "thickness": 0.0},
        "directivity": {"on": True, "kind": "unflanged"},
    }
    np.testing.assert_allclose(tail_factor(f, tail, sim), ref, rtol=1e-12)

    # ground only: |ext| reproduces the doc DeltaL comb (directivity off)
    sim_g = {"ground": {"on": True, "model": "miki", "sigma": 2e7, "thickness": 0.0}}
    got = 20.0 * np.log10(np.abs(tail_factor(f, tail, sim_g)))
    np.testing.assert_allclose(got, [2.31, -16.55, 5.31], atol=1.0)

    # no r2 in the tail -> no ground term even if the block is on
    t_no_r2 = {k_: v for k_, v in tail.items() if k_ != "r2"}
    out = tail_factor(f, t_no_r2, sim)
    np.testing.assert_array_equal(out, D1.astype(complex))

    # geometry with h = 0 (source and mic on the ground) has dr = 0, mirror = direct
    t_flat = _tail(r2=R1, cos_g=1.0)
    out_flat = tail_factor(f, t_flat, sim_g)
    assert np.all(np.isfinite(out_flat))


def test_tail_factor_finite_at_edge_frequencies():
    """f = 0, 1e-9, 1, 10 kHz: finite, with every block on (incl. 50 mm layer)."""
    f = np.array([0.0, 1e-9, 1.0, 1e4])
    tail = _tail()
    sims = [
        {"ground": {"on": True, "sigma": 2e7, "thickness": 0.0},
         "directivity": {"on": True, "kind": "unflanged"}},
        {"ground": {"on": True, "sigma": 3e4, "thickness": 0.05, "model": "db"},
         "directivity": {"on": True, "kind": "piston", "gain0": True}},
        {"ground": {"on": True, "sigma": 3e4, "thickness": 0.05, "model": "miki"},
         "directivity": {"on": True, "kind": "none"}},
    ]
    for sim in sims:
        out = tail_factor(f, tail, sim)
        assert out.shape == f.shape
        assert np.all(np.isfinite(out))
    # unflanged gain0(ka -> 0) = 1, so the DC value is the D1 = 1 / Q = 1 sum
    sim = sims[0]
    assert abs(tail_factor(np.array([0.0]), tail, sim)[0]) > 1.0


def test_comb_report_default_geometry():
    """Doc 1.5: R1 1.345, R2 1.517, dr 0.1712, f_null1 1.002 kHz, f_cut 6.97 kHz (60 mm)."""
    rep = comb_report(_tail())
    assert set(rep) == {
        "r1", "r2", "delta_r", "f_null1", "f_plus6", "cos_g", "cos_dir1", "f_cut"
    }
    assert abs(rep["r1"] - 1.3454) < 1e-3
    assert abs(rep["r2"] - 1.5166) < 1e-3
    assert abs(rep["delta_r"] - 0.17121) < 1e-4
    assert abs(rep["f_null1"] - 1001.68) < 1.0
    assert abs(rep["f_null1"] - 1002.0) < 1.0
    assert abs(rep["f_plus6"] - 500.84) < 1.0
    assert abs(rep["cos_g"] - 0.4616) < 1e-3
    assert abs(rep["cos_dir1"] - D / R1) < 1e-9
    assert abs(rep["f_cut"] - 3.8317 * 343.0 / (2 * np.pi * 0.03)) < 1.0
    assert abs(rep["f_cut"] - 6972.4) < 1.0
    # different c_amb scales both the comb and the cut-off
    rep2 = comb_report(_tail(), c_amb=340.0)
    assert abs(rep2["f_null1"] - 340.0 / (2 * DR)) < 1e-9

    # degenerate tails: no r2 (dr = 0) and no diam -> inf rather than ZeroDivisionError
    rep0 = comb_report({"r": 1.0, "cos_g": 0.5, "cos_d1": 0.7})
    assert rep0["delta_r"] == 0.0
    assert np.isinf(rep0["f_null1"]) and np.isinf(rep0["f_plus6"]) and np.isinf(rep0["f_cut"])

"""Audit tests that lock in the *conventions* verified by the independent
harnesses (`tests/fdtd_crosscheck.py`, `tests/audit_network.py`).

Nothing in exhaustsim/ is modified by these tests.  The xfail-marked tests
encode behaviour that the audit found to be inconsistent with the module's own
documentation; they are expected to fail until the owner decides.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
TESTS = Path(__file__).resolve().parent
for p in (ROOT, TESTS):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import audit_network as an  # noqa: E402
import fdtd_crosscheck as fc  # noqa: E402
from exhaustsim import physics as ph  # noqa: E402
from exhaustsim.geometry import OpPoint  # noqa: E402
from exhaustsim.network import Edge, edge_admittance, edge_transfer_matrix  # noqa: E402

HZ = np.array([100.0, 300.0, 600.0, 950.0, 1200.0])


@pytest.fixture(scope="module")
def audit_sym():
    return an.analyse("sym", freqs=HZ, verbose=False)


@pytest.fixture(scope="module")
def audit_anti():
    return an.analyse("anti", freqs=HZ, verbose=False)


# ---------------------------------------------------------------------------
# 1. the shipped solver == a from-scratch rebuild of the whole nodal system
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("mode", ["sym", "anti"])
def test_assembly_matches_shipped_solver(mode, audit_sym, audit_anti):
    o = audit_sym[0] if mode == "sym" else audit_anti[0]
    # 1e-5: the 27.5 mm H stub has B ~ L -> large Y entries, so the two
    # independent 2-port->Y conversions differ by ~1e-6 of max|G| (solve
    # residual is 1e-13, LU vs QR 1e-12); sym mode is 2e-14.
    assert o["H_diff"] < 1e-5, f"{mode}: |G| rebuilt vs API = {o['H_diff']:.3e}"


@pytest.mark.parametrize("mode", ["sym", "anti"])
def test_linear_solve_residual(mode, audit_sym, audit_anti):
    o = audit_sym[0] if mode == "sym" else audit_anti[0]
    assert o["resid"].max() < 1e-10


@pytest.mark.parametrize("mode", ["sym", "anti"])
def test_lu_equals_qr_and_schur(mode, audit_sym, audit_anti):
    o = audit_sym[0] if mode == "sym" else audit_anti[0]
    assert o["n_deg2"] >= 10
    assert o["qr_diff"].max() < 1e-9
    assert o["schur_diff"].max() < 1e-9


@pytest.mark.parametrize("mode", ["sym", "anti"])
def test_passivity(mode, audit_sym, audit_anti):
    """P^H (Y + Y^H) P > 0 for the physical (volume-velocity) source vector."""
    o = audit_sym[0] if mode == "sym" else audit_anti[0]
    assert o["Q"].real.min() > 0.0
    assert np.abs(o["Q"]).min() / np.abs(o["Q"]).max() > 1e-3


# ---------------------------------------------------------------------------
# 2. reciprocity: exact at zero flow, violated by exactly the 2-port determinant
# ---------------------------------------------------------------------------
def test_reciprocity_zero_flow():
    o, *_ = an.analyse("sym", freqs=HZ, verbose=False, op=OpPoint(mdot_bank=0.0))
    assert o["recip"].max() < 1e-10, f"zero-flow reciprocity {o['recip'].max():.3e}"


def test_nonreciprocity_is_the_flow_determinant():
    """With mean flow Y is non-symmetric, and the antisymmetric part is exactly
    sum_e (1 - det T_e) / t12_e (the exact convected 2-port), not an assembly bug."""
    o, net, f, H, P, Y, B, meta, src, tails = an.analyse("sym", freqs=HZ, verbose=False)
    pred = np.zeros((f.size, 2), complex)   # per edge, no: accumulate per (ia, ib)
    nn = net.n_nodes
    A = np.zeros((f.size, nn, nn), complex)
    for e in net.edges:
        if e.length <= 0.0:
            continue
        T = edge_transfer_matrix(e, f)
        d = (1.0 - np.linalg.det(T)) / T[:, 0, 1]
        ia, ib = net.node_index[e.a], net.node_index[e.b]
        A[:, ia, ib] += d
        A[:, ib, ia] -= d
    got = Y - np.transpose(Y, (0, 2, 1))
    assert np.abs(A - got).max() / np.abs(Y).max() < 1e-12
    # Branch 5: the lumped perforate/Helmholtz edges now dominate max|Y|, so the
    # same flow non-reciprocity is a smaller fraction of it (measured 9.0e-5 at
    # 950 Hz, was > 1e-4 with the staged can).  Zero-flow value is < 1e-10.
    assert o["recip"].max() > 1e-5      # non-reciprocal by the flow term, not zero


# ---------------------------------------------------------------------------
# 3. R_ac branch: 2-node series element, symmetric, passive, right units
# ---------------------------------------------------------------------------
def test_rac_edge_admittance_convention():
    f = np.array([100.0, 1000.0])
    e = Edge("a", "b", length=0.0, diam=0.05, R_ac=5000.0, nseg=1)
    Y = edge_admittance(e, f)
    g = 1.0 / 5000.0
    assert np.allclose(Y[:, 0, 0], g)
    assert np.allclose(Y[:, 1, 1], g)
    assert np.allclose(Y[:, 0, 1], -g)
    assert np.allclose(Y[:, 1, 0], -g)
    assert np.allclose(Y.sum(axis=1), 0.0)          # no net current
    assert np.allclose(Y - np.transpose(Y, (0, 2, 1)), 0.0)
    assert (Y[0].real).max() > 0.0                  # passive


# ---------------------------------------------------------------------------
# 4. sym/anti modal weights (sweep._frame_transfer_single)
# ---------------------------------------------------------------------------
def test_sym_anti_weights_modal_structure():
    ns = np.arange(1, 13)
    e = np.exp(-1j * ns * np.pi / 3.0)
    w_sym, w_anti = 0.5 * (1 + e), 0.5 * (1 - e)
    assert np.allclose(w_sym + w_anti, 1.0)
    for n in ns:                                    # only n = 3k survives the 3-cylinder sum
        if n % 3:
            continue
        if n % 6:                                   # 3, 9, ... -> purely antisymmetric
            assert abs(w_sym[n - 1]) < 1e-12
            assert abs(w_anti[n - 1] - 1.0) < 1e-12
        else:                                       # 6, 12, ... -> purely symmetric
            assert abs(w_anti[n - 1]) < 1e-12
            assert abs(w_sym[n - 1] - 1.0) < 1e-12


# ---------------------------------------------------------------------------
# 5. far-field factor: 4*pi monopole consistent with R = (ka)^2/4 at low ka
# ---------------------------------------------------------------------------
def test_far_field_power_balance_low_ka():
    d, r = 0.06, 1.0
    T = ph.T_AMB
    c, rho = float(ph.c_sound(T)), float(ph.density(ph.P_ATM, T))
    for f in (50.0, 300.0):
        farr = np.array([f])
        R, X = ph.radiation_impedance_norm(farr, d, c)
        S = np.pi * d * d / 4.0
        Z0 = rho * c / S
        P_imp = 0.5 * 1.0 ** 2 * R[0] * Z0                   # |U| = 1, half-peak
        fac = 1j * 2 * np.pi * f * rho / (4 * np.pi * r) * np.exp(-1j * 2 * np.pi * f * r / c) / r
        P_far = abs(fac) ** 2 / (2 * rho * c) * 4 * np.pi
        assert P_imp / P_far == pytest.approx(1.0, abs=0.01)


# ---------------------------------------------------------------------------
# 6. time-domain cross-check (short, cheap cases) -- the real teeth
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("case,f0,tol_amp,tol_deg", [
    ("anechoic", 300.0, 1.5, 1.5),
    ("anechoic", 1000.0, 2.5, 2.5),
    ("chamber", 300.0, 2.0, 2.0),
    ("chamber", 1000.0, 2.5, 2.5),
    ("sidebranch", 300.0, 2.0, 2.0),
    ("radiation", 300.0, 2.0, 2.0),
])
def test_time_domain_matches_frequency_domain(case, f0, tol_amp, tol_deg):
    dx = 0.004
    if case == "anechoic":
        net, gr = fc.net_straight(0.05, 0.4)
        td = fc.td_straight(0.05, 0.4, dx=dx)
        Hfd = fc.fd_node_pressure(net, np.array([f0]), ["src"], "out", grounded=gr)[0, 0]
    elif case == "chamber":
        net, gr = fc.net_chamber(0.045, 0.12, 0.35)
        td = fc.td_chamber(0.045, 0.12, 0.35, dx=dx)
        Hfd = fc.fd_node_pressure(net, np.array([f0]), ["src"], "out", grounded=gr)[0, 0]
    elif case == "sidebranch":
        net, gr = fc.net_sidebranch(0.05, 0.03, 0.15)
        td = fc.td_sidebranch(0.05, 0.03, 0.15, dx=dx)
        Hfd = fc.fd_node_pressure(net, np.array([f0]), ["src"], "out", grounded=gr)[0, 0]
    else:
        net, gr = fc.net_rad(0.05, 0.4, f0=f0)
        td, _ = fc.td_rad(0.05, 0.4, f0=f0, dx=dx)
        Hfd = fc.fd_node_pressure(net, np.array([f0]), ["src"], "out", rad=True,
                                  diam=0.05)[0, 0]
    Htd = fc.td_phasor(td, "out", f0, n_meas=12, t_settle=0.25)
    amp = 100.0 * (abs(Htd) / abs(Hfd) - 1.0)
    deg = np.degrees(np.angle(Htd / Hfd))
    assert abs(amp) < tol_amp, f"{case} {f0} Hz: amp err {amp:+.2f}%"
    assert abs(deg) < tol_deg, f"{case} {f0} Hz: phase err {deg:+.2f} deg"


# ---------------------------------------------------------------------------
# 7. previously flagged documentation mismatches -- both resolved
# ---------------------------------------------------------------------------
def test_radiation_docstring_matches_code():
    """Radiation impedance fit: docstring and code now both document the
    0.25/0.75 denominators; check they agree with the implementation and that
    the fit stays near the Levine & Schwinger unflanged table."""
    f = np.array([100.0, 500.0, 1000.0])
    c, d = 343.0, 0.06
    ka = 2 * np.pi * f / c * (d / 2)
    R, X = ph.radiation_impedance_norm(f, d, c)
    assert np.allclose(R, 0.25 * ka ** 2 / (1 + 0.25 * ka ** 2), rtol=1e-9)
    assert np.allclose(X, 0.6133 * ka / (1 + 0.75 * ka ** 2), rtol=1e-9)
    # low-ka asymptotes
    assert R[0] == pytest.approx(0.25 * ka[0] ** 2, rel=1e-2)
    assert X[0] == pytest.approx(0.6133 * ka[0], rel=1e-2)


def test_end_correction_matches_docstring():
    """Docstring rule: end_corr = 0.6 * r_small (fixed from the old 0.3 factor)."""
    from exhaustsim.geometry import build_network, load_params
    net, *_ = build_network(load_params(ROOT / "data" / "e46m3_stock.json"), OpPoint(),
                            mode="sym")
    ec = [e for e in net.edges if e.end_corr > 0.0]
    assert ec, "no end-corrected edge in the stock network"
    radii = sorted({float(np.sqrt(o.area / np.pi)) for o in net.edges
                    if o.length > 0.0 and o.R_ac == 0.0})
    for e in ec:
        target = e.end_corr / 0.6
        hit = [r for r in radii if abs(target - r) < 1e-6]
        assert hit, (f"{e.label}: end_corr={e.end_corr:.4f} m -> 0.6*r_small would need "
                     f"r_small={target:.4f} m (not a radius in the network)")

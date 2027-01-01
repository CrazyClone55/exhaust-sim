"""Tests for the per-cell harmonic field reconstruction (Branch 4 FD warm start).

``network.field_at_cells`` evaluates the linear frequency-domain solution at
arbitrary duct cells (the time-domain solver's cell centres) rather than only at
the tailpipe, which is all ``compute_response`` returns.

Run:  python3 -m pytest -q tests/test_td_warm_start.py
"""
from __future__ import annotations

import copy
import json
import pathlib

import numpy as np
import pytest

from exhaustsim import geometry, network, physics as ph, source, sweep
from exhaustsim.network import AcousticNetwork, Edge

ROOT = pathlib.Path(__file__).resolve().parents[1]


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def _op(preset, eng, rpm, load):
    src = source.bank_source(eng, rpm, load)
    sim = preset.get("sim", {})
    tol = sim.get("T_amb_K", ph.T_AMB)
    return geometry.OpPoint(
        rpm=float(rpm), load=float(load), mdot_bank=src["mdot_bank"],
        T_port=src["T_port"], T_amb=tol,
        L_cool=geometry.cooling_length(sim, src["mdot_bank"]),
        wall_frac=float(sim.get("T_wall_frac", 0.0)),
    )


def _cells_of(net, dx=0.010):
    """Cell centres of the TD grid for every edge: (k+0.5)/n along the edge."""
    cells = []
    for i, e in enumerate(net.edges):
        L = e.length + e.end_corr
        n = max(1, int(round(L / dx))) if e.length > 0 else 1
        for k in range(n):
            cells.append({"edge": i, "xi": (k + 0.5) / n, "A": e.area,
                          "T0": e.T_in + (e.T_out - e.T_in) * (k + 0.5) / n})
    return cells


def _node_name(net, idx):
    if isinstance(idx, str):
        return idx
    for k, v in net.node_index.items():
        if v == idx:
            return k
    raise KeyError(idx)


def _db_deg(a, b, mask=None):
    """Max |dB| and |deg| deviation of complex arrays a vs b on `mask`."""
    a = np.asarray(a, complex)
    b = np.asarray(b, complex)
    if mask is None:
        mask = np.abs(b) > 1e-9 * np.max(np.abs(b))
    db = 20 * np.log10(np.abs(a[mask]) / np.abs(b[mask]))
    deg = np.degrees(np.angle(a[mask] / b[mask]))
    return float(np.max(np.abs(db))), float(np.max(np.abs(deg)))


def _uniform_duct_net(T):
    """Single uniform duct  src --(1 m, 60 mm)-- mouth, nseg=4, no losses."""
    net = AcousticNetwork()
    net.node("src")
    net.node("mth")
    net.add(Edge(a="src", b="mth", length=1.0, diam=0.06, T_in=T, T_out=T,
                 mdot=0.0, loss_a=0.0, nseg=4))
    return net


def _analytic_rad_duct(f, L, d, T):
    """Travelling-wave solution of the model's own 2-port + radiation load.

    The radiation admittance is normalised with ambient rho*c (see
    ``network.tail_far_field_factor``), so the exact analytic solution only
    closes with the duct at T_amb.
    """
    c = float(ph.c_sound(T))
    P = float(ph.P_ATM)
    S = np.pi * d ** 2 / 4.0
    rho = float(ph.density(P, T))
    k = 2 * np.pi * f / c - 1j * ph.alpha_viscothermal(f, T, d, P)
    R, X = ph.radiation_impedance_norm(f, d, c)
    gam = (R + 1j * X - 1.0) / (R + 1j * X + 1.0)

    def p_ratio(xi):
        p0 = 1.0 + gam * np.exp(-2j * k * L)
        return (np.exp(-1j * k * xi * L) + gam * np.exp(1j * k * (xi * L - 2 * L))) / p0

    def u_over_p(xi):
        ex = np.exp(-1j * k * xi * L)
        ey = gam * np.exp(1j * k * (xi * L - 2 * L))
        return S / (rho * c) * (ex - ey) / (ex + ey)

    return p_ratio, u_over_p


# ---------------------------------------------------------------------------
# 1. single uniform duct: interior field vs the independent analytic solution
# ---------------------------------------------------------------------------
def test_uniform_duct_interior_matches_analytic():
    T = float(ph.T_AMB)
    net = _uniform_duct_net(T)
    e = net.edges[0]
    ia, im = net.node_index["src"], net.node_index["mth"]
    f = np.array([20000.0])
    tails = [{"node": im, "diam": e.diam, "r": 1.0, "rad": True}]
    Pn, _ = network.solve_node_pressures(net, f, src_nodes=[ia], tails=tails)
    p_a, p_b = Pn[:, ia], Pn[:, im]
    p_ratio, u_over_p = _analytic_rad_duct(f, e.length, e.diam, T)
    rp_err = []
    up_err = []
    for xi in (0.0, 0.13, 0.25, 0.37, 0.5, 0.71, 0.9, 1.0):
        p_xi, U_xi = network.edge_field(e, f, xi, p_a, p_b)
        rp = p_xi[0, 0] / p_a[0, 0]
        rp_err.append(abs(rp / p_ratio(xi)[0] - 1.0))
        up_err.append(abs((U_xi[0, 0] / p_xi[0, 0]) / u_over_p(xi)[0] - 1.0))
    assert max(rp_err) < 1e-9, f"p(xi)/p(0) rel err {max(rp_err):.2e} (expect < 1e-9)"
    assert max(up_err) < 1e-9, f"U/p rel err {max(up_err):.2e} (expect < 1e-9)"
    assert abs(p_a[0, 0] - 1.0) > 1.0  # the solve is non-degenerate


def test_uniform_duct_field_continuous_across_segment_faces():
    """p and U are continuous across the internal faces where T jumps."""
    net = AcousticNetwork()
    net.node("src")
    net.node("mth")
    net.add(Edge(a="src", b="mth", length=1.0, diam=0.06, T_in=900.0, T_out=500.0,
                 mdot=0.0, loss_a=0.0, nseg=4))
    e = net.edges[0]
    f = np.array([300.0, 900.0])
    rng = np.random.default_rng(0)
    p_a = rng.normal(size=(2, 1)) + 1j * rng.normal(size=(2, 1))
    p_b = rng.normal(size=(2, 1)) + 1j * rng.normal(size=(2, 1))
    worst_p = 0.0
    worst_U = 0.0
    for face in (0.25, 0.5, 0.75):
        pp, Up = network.edge_field(e, f, face - 1e-9, p_a, p_b)
        pm, Um = network.edge_field(e, f, face + 1e-9, p_a, p_b)
        worst_p = max(worst_p, np.abs(pp - pm).max() / np.abs(pp).max())
        worst_U = max(worst_U, np.abs(Up - Um).max() / np.abs(Up).max())
    assert worst_p < 1e-6, f"p jump across a segment face {worst_p:.2e}"
    assert worst_U < 1e-6, f"U jump across a segment face {worst_U:.2e}"
    # endpoints reproduce the node pressures exactly
    p0, _ = network.edge_field(e, f, 0.0, p_a, p_b)
    p1, _ = network.edge_field(e, f, 1.0, p_a, p_b)
    assert np.abs(p0 - p_a).max() < 1e-9 * np.abs(p_a).max()
    assert np.abs(p1 - p_b).max() < 1e-9 * np.abs(p_b).max()


def test_lumped_resistance_edge_is_linear_interpolation():
    net = AcousticNetwork()
    net.node("a")
    net.node("b")
    e = Edge(a="a", b="b", length=0.0, diam=0.05, R_ac=1000.0)
    net.add(e)
    f = np.array([100.0, 200.0])
    p_a = np.array([[2.0], [3.0]], complex)
    p_b = np.array([[0.5], [1.0]], complex)
    p_mid, U_mid = network.edge_field(e, f, 0.5, p_a, p_b)
    assert np.allclose(p_mid, 0.5 * (p_a + p_b), atol=1e-12)
    assert np.allclose(U_mid, (p_a - p_b) / 1000.0, atol=1e-15)


# ---------------------------------------------------------------------------
# 2. quarter-wave / travelling-wave phase checks
# ---------------------------------------------------------------------------
def test_quarter_wavelength_phase_quadrature():
    """Two points lambda/4 apart in a near-anechoic duct differ by ~ -90 deg."""
    T = float(ph.T_AMB)
    net = _uniform_duct_net(T)
    e = net.edges[0]
    ia, im = net.node_index["src"], net.node_index["mth"]
    f = np.array([20000.0])
    tails = [{"node": im, "diam": e.diam, "r": 1.0, "rad": True}]
    Pn, _ = network.solve_node_pressures(net, f, src_nodes=[ia], tails=tails)
    c = float(ph.c_sound(T))
    lam = c / f[0]
    x1 = 0.31
    x2 = x1 + lam / 4.0
    p1, _ = network.edge_field(e, f, x1, Pn[:, ia], Pn[:, im])
    p2, _ = network.edge_field(e, f, x2, Pn[:, ia], Pn[:, im])
    p_ratio, _ = _analytic_rad_duct(f, e.length, e.diam, T)
    r = p2[0, 0] / p1[0, 0]
    ra = p_ratio(x2)[0] / p_ratio(x1)[0]
    phase = np.degrees(np.angle(r))
    phase_an = np.degrees(np.angle(ra))
    ka = 2 * np.pi * f[0] * e.diam / 2 / c
    assert abs(phase - phase_an) < 1e-6, (
        f"lambda/4 phase {phase:.3f} deg vs analytic {phase_an:.3f} deg (ka={ka:.1f})")
    assert abs(phase + 90.0) < 5.0, (
        f"lambda/4 phase {phase:.3f} deg should be within 5 deg of -90 "
        f"(ka={ka:.1f}, |r|={abs(r):.4f} vs analytic {abs(ra):.4f})")
    assert abs(r / ra - 1.0) < 1e-9, f"|r|/analytic err {abs(r/ra-1):.2e}"


def test_open_closed_quarter_wave_profile():
    """Pressure-release end (large radiating mouth): sin(k(L-x)) quarter-wave profile."""
    T = 600.0
    net = AcousticNetwork()
    net.node("src")
    net.node("open")
    net.add(Edge(a="src", b="open", length=1.0, diam=0.06, T_in=T, T_out=T,
                 mdot=0.0, loss_a=0.0, nseg=4))
    e = net.edges[0]
    ia, ib = net.node_index["src"], net.node_index["open"]
    c = float(ph.c_sound(T))
    f1 = c / 4.0
    f = np.array([f1])
    # a very large radiating mouth is a pressure-release end (p ~ 0) of the
    # model's own radiation admittance, without the grounded-node penalty
    tails = [{"node": ib, "diam": 6.0, "r": 1.0, "rad": True}]
    Pn, _ = network.solve_node_pressures(net, f, src_nodes=[ia], tails=tails)
    p_a, p_b = Pn[:, ia], Pn[:, ib]
    open_ratio = abs(p_b[0, 0] / p_a[0, 0])
    assert open_ratio < 1e-3, f"|p_open/p_closed| = {open_ratio:.2e}"
    # interior profile with the *measured* p_a, p_b vs the 2-wave analytic
    k = 2 * np.pi * f / c - 1j * ph.alpha_viscothermal(f, T, e.diam, ph.P_ATM)
    L = e.length
    mags = []
    for xi in (0.25, 0.5, 0.75):
        p_xi, _ = network.edge_field(e, f, xi, p_a, p_b)
        an = (p_a * np.sin(k * L * (1 - xi)) + p_b * np.sin(k * xi)) / np.sin(k * L)
        err = abs(p_xi[0, 0] / an[0, 0] - 1.0)
        assert err < 1e-9, f"xi={xi}: 2-wave analytic err {err:.2e}"
        mags.append(abs(p_xi[0, 0] / p_a[0, 0]))
    # quarter-wave: |p(x)/p(0)| ~ sin(k(L-x)): 0.924, 0.707, 0.383
    for xi, got in zip((0.25, 0.5, 0.75), mags):
        want = abs(np.sin(k[0] * L * (1 - xi)) / np.sin(k[0] * L))
        assert abs(got / want - 1.0) < 1e-3, (
            f"xi={xi}: |p/p(0)| = {got:.5f} vs sin(k(L-x))/sin(kL) = {want:.5f}")


# ---------------------------------------------------------------------------
# 3. tail agreement with compute_response
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("rpm,load", [(6000.0, 1.0), (870.0, 0.0)])
@pytest.mark.parametrize("mode", ["sym", "anti"])
def test_tail_agrees_with_compute_response(preset, eng, rpm, load, mode):
    op = _op(preset, eng, rpm, load)
    net, src_nodes, tails, meta = geometry.build_network(preset, op, mode=mode)
    orders = np.arange(1, 13)
    freqs = orders * rpm / 120.0
    Href = network.compute_response(net, freqs, src_nodes, tails,
                                    grounded=meta["grounded"],
                                    sim=preset.get("sim"))
    fac = network.tail_far_field_factor(freqs, tails, sim=preset.get("sim"))

    # a single-cylinder source: unit volume velocity on the first primary only
    n_src = len(src_nodes)
    src = {"U_single": np.concatenate([[0.0], np.ones(orders.max())]),
           "tdc_deg": [0.0] * n_src}
    # cells at xi=1.0 of the two tail edges -> the tail nodes
    tail_edges = [i for i, e in enumerate(net.edges) if e.label.startswith("tail")]
    cells = [{"edge": i, "xi": 1.0} for i in tail_edges]
    out = network.field_at_cells(preset, op, cells, order_list=orders, mode=mode,
                                 bank="A", source=src)
    node2cell = {_node_name(net, net.edges[i].b): k for k, i in enumerate(tail_edges)}
    q = np.exp(-1j * 2 * np.pi * np.outer(orders, np.zeros(n_src)) / 720.0)
    q[:, 0] = 1.0
    worst_db = worst_deg = 0.0
    for j, t in enumerate(tails):
        c = node2cell[_node_name(net, t["node"])]
        Hf = out["p"][:, c] * fac[:, j]
        Hr = np.einsum("fi,fi->f", q, Href[:, :, j])
        db, deg = _db_deg(Hf, Hr)
        worst_db = max(worst_db, db)
        worst_deg = max(worst_deg, deg)
    assert worst_db < 0.01, f"{rpm}/{load} {mode}: tail amp err {worst_db:.3e} dB"
    assert worst_deg < 0.5, f"{rpm}/{load} {mode}: tail phase err {worst_deg:.3e} deg"


@pytest.mark.parametrize("rpm,load,n_max", [(6000.0, 1.0, 40), (870.0, 0.0, 60)])
def test_both_mode_tail_matches_sweep_frame(preset, eng, rpm, load, n_max):
    """mode='both' with the engine source == sweep._frame_transfer_single."""
    sim = copy.deepcopy(preset.get("sim", {}))
    sim["intake"] = {"on": False}
    # network identity: the block-radiation path is not part of the tail field
    sim.setdefault("mech_nvh", {})["on"] = False
    p2 = copy.deepcopy(preset)
    p2["sim"] = sim
    out_sweep = sweep._frame_transfer_single(p2, eng, rpm, load, n_max)
    ref = out_sweep[1:n_max + 1]
    op = _op(p2, eng, rpm, load)
    net, src_nodes, tails, meta = geometry.build_network(p2, op, mode="sym")
    orders = np.arange(1, n_max + 1)
    freqs = orders * rpm / 120.0
    tail_edges = [i for i, e in enumerate(net.edges) if e.label.startswith("tail")]
    cells = [{"edge": i, "xi": 1.0} for i in tail_edges]
    rA = network.field_at_cells(p2, op, cells, order_list=orders, mode="both", bank="A")
    rB = network.field_at_cells(p2, op, cells, order_list=orders, mode="both", bank="B")
    fac = network.tail_far_field_factor(freqs, tails, sim=sim)
    node2cell = {_node_name(net, net.edges[i].b): k for k, i in enumerate(tail_edges)}
    H = np.zeros(n_max, complex)
    for j, t in enumerate(tails):
        c = node2cell[_node_name(net, t["node"])]
        p = rA["p"][:, c] if t.get("side", 1) > 0 else rB["p"][:, c]
        H += fac[:, j] * p
    db, deg = _db_deg(H, ref)
    assert db < 0.01, f"{rpm}/{load}: sweep frame tail amp err {db:.3e} dB"
    assert deg < 0.5, f"{rpm}/{load}: sweep frame tail phase err {deg:.3e} deg"


def test_both_mode_reduces_to_sym_and_anti_with_matched_banks(preset, eng):
    """tdc_b = tdc_a -> symmetric-only; tdc_b = tdc_a + 360 -> antisymmetric-only."""
    op = _op(preset, eng, 6000.0, 1.0)
    net, src_nodes, tails, meta = geometry.build_network(preset, op, mode="sym")
    cells = _cells_of(net)[::37]
    tdc_a = [0.0, 480.0, 240.0]
    u = np.full(10, 0.001 + 0j)
    src_sym = {"U_single": u, "tdc_deg": tdc_a, "tdc_b_deg": tdc_a}
    # tdc_b = tdc_a + 360 multiplies the B phasors by (-1)^n: antisymmetric for
    # odd orders only
    src_anti = {"U_single": u, "tdc_deg": tdc_a,
                "tdc_b_deg": [t + 360.0 for t in tdc_a]}
    orders_sym = np.array([1, 2, 3, 4, 6, 9])
    orders_anti = np.array([1, 3, 5, 9])
    for label, src, md, orders in (("sym", src_sym, "sym", orders_sym),
                                   ("anti", src_anti, "anti", orders_anti)):
        r_both = network.field_at_cells(preset, op, cells, order_list=orders,
                                        mode="both", bank="A", source=src)
        r_one = network.field_at_cells(preset, op, cells, order_list=orders,
                                       mode=md, bank="A", source=src)
        rel = np.abs(r_both["p"] - r_one["p"]).max() / np.abs(r_one["p"]).max()
        rel_U = np.abs(r_both["U"] - r_one["U"]).max() / np.abs(r_one["U"]).max()
        # graph-grid geometry accumulation differs in the last float bits;
        # 1e-10 still proves the symmetry reduction (observed ~3e-12)
        assert rel < 1e-10, f"both vs {label}: p rel diff {rel:.2e}"
        assert rel_U < 1e-10, f"both vs {label}: U rel diff {rel_U:.2e}"
    # bank B mirrors the anti component: in-phase sources -> B == A,
    # antiphase sources -> B == -A
    rA = network.field_at_cells(preset, op, cells, order_list=orders_sym,
                                mode="both", bank="A", source=src_sym)
    rB = network.field_at_cells(preset, op, cells, order_list=orders_sym,
                                mode="both", bank="B", source=src_sym)
    rel = np.abs(rB["p"] - rA["p"]).max() / np.abs(rA["p"]).max()
    assert rel < 1e-12, f"symmetric banks in phase: A vs B rel diff {rel:.2e}"
    rA = network.field_at_cells(preset, op, cells, order_list=orders_anti,
                                mode="both", bank="A", source=src_anti)
    rB = network.field_at_cells(preset, op, cells, order_list=orders_anti,
                                mode="both", bank="B", source=src_anti)
    rel = np.abs(rB["p"] + rA["p"]).max() / np.abs(rA["p"]).max()
    assert rel < 1e-12, f"antiphase banks: A vs -B rel diff {rel:.2e}"


# ---------------------------------------------------------------------------
# 4. phase convention
# ---------------------------------------------------------------------------
def test_source_phase_convention_theta_zero():
    """Shifting the cylinder timing by d_deg rotates order n by -2 pi n d/720."""
    preset = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
    eng = sweep.engine_from_dict(preset["engine"])
    op = _op(preset, eng, 6000.0, 1.0)
    net, src_nodes, tails, meta = geometry.build_network(preset, op, mode="sym")
    orders = np.array([3])
    cells = [{"edge": 0, "xi": 0.5}]
    tdc0 = [0.0, 480.0, 240.0]
    u = np.zeros(1600)
    u[3] = 1.0
    s0 = {"U_single": u, "tdc_deg": tdc0}
    s1 = {"U_single": u, "tdc_deg": [t + 60.0 for t in tdc0]}
    r0 = network.field_at_cells(preset, op, cells, order_list=orders,
                                mode="sym", source=s0)
    r1 = network.field_at_cells(preset, op, cells, order_list=orders,
                                mode="sym", source=s1)
    ratio = r1["p"][0, 0] / r0["p"][0, 0]
    expect = np.exp(-1j * 2 * np.pi * 3 * 60.0 / 720.0)  # = -1j
    assert abs(ratio - expect) < 1e-10, (
        f"phase rotation {ratio:.6f} vs expected {expect:.6f} (-90 deg for n=3,"
        " 60 deg shift)")


def test_waveform_block_is_inverse_harmonic_sum_at_theta0(preset, eng):
    """p_td(t) = p0 + Re sum_n p_n e^{+j n Omega t}, t=0 at theta=0; DFT recovers p_n."""
    op = _op(preset, eng, 6000.0, 1.0)          # 960 samples, 50 Hz cycle
    net, *_ = geometry.build_network(preset, op, mode="sym")
    cells = _cells_of(net)[::40]
    orders = np.arange(0, 41)
    fs = 48000.0
    r = network.field_at_cells(preset, op, cells, order_list=orders, mode="both",
                               waveform=True, fs=fs)
    n_s = len(r["t"])
    assert n_s == int(round(120.0 * fs / 6000.0)) == 960
    assert abs(r["t"][-1] + 1.0 / fs - 1.0 / 50.0) < 1e-15
    x = r["p_td"] - r["p0"][None, :]
    k = np.arange(n_s)
    rec = (2.0 / n_s) * np.einsum("kn,kc->nc", np.exp(-2j * np.pi * np.outer(k, orders) / n_s), x)
    err = np.abs(rec[1:] - r["p"][1:]).max() / np.abs(r["p"][1:]).max()
    assert err < 1e-12, f"DFT recovery of harmonic phasors err {err:.2e}"
    # velocity block too, and offset by the mean flow
    u0 = r["u_td"][0] - r["u_mean"]
    assert np.abs(u0 - r["u"][1:].real.sum(axis=0)).max() < 1e-9 * np.abs(r["u"]).max()
    # Parseval: rms of the fluctuation block == sqrt(0.5 sum |p_n|^2)
    rms_t = np.sqrt(np.mean(x ** 2, axis=0))
    rms_h = np.sqrt(0.5 * np.sum(np.abs(r["p"][1:]) ** 2, axis=0))
    rel = np.abs(rms_t / rms_h - 1.0).max()
    assert rel < 1e-9, f"Parseval rms mismatch {rel:.2e} (rms {rms_t.max():.3f} Pa)"


# ---------------------------------------------------------------------------
# 5. stock preset: full-grid field at WOT and idle
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("rpm,load,n_max", [(6000.0, 1.0, 40), (870.0, 0.0, 60)])
def test_stock_grid_field_finite_and_nontrivial(preset, eng, rpm, load, n_max):
    op = _op(preset, eng, rpm, load)
    net, src_nodes, tails, meta = geometry.build_network(preset, op, mode="sym")
    cells = _cells_of(net)
    orders = np.arange(0, n_max + 1)
    fs = 48000.0
    r = network.field_at_cells(preset, op, cells, order_list=orders, mode="both",
                               waveform=True, fs=fs)
    p, u = r["p"], r["u"]
    assert np.isfinite(p).all() and np.isfinite(u).all()
    assert np.isfinite(r["p_td"]).all() and np.isfinite(r["u_td"]).all()
    assert p.shape == (orders.size, len(cells))
    assert np.abs(p[0]).max() == 0.0, "order 0 must be zero (linear model)"
    pmax = np.abs(p).max()
    umax = np.abs(u).max()
    # the field must be non-trivial and in a physically sensible range
    assert 1.0 < pmax < 1.0e5, f"{rpm}/{load}: max harmonic |p| = {pmax:.3g} Pa"
    assert 1e-3 < umax < 1000.0, f"{rpm}/{load}: max harmonic |u| = {umax:.3g} m/s"
    # mean state
    assert np.all(r["p0"] == ph.P_ATM)
    assert np.all(r["rho0"] > 0.05) and np.all(r["rho0"] < 3.0)
    assert np.all(r["u_mean"] >= -1e-9), "mean flow must run downstream"
    assert r["u_mean"].max() > 0.2, f"mean flow {r['u_mean'].max():.3f} m/s too small"
    # time-domain block
    n_s = int(round(120.0 * fs / rpm))
    assert len(r["t"]) == n_s
    assert r["p_td"].shape == (n_s, len(cells))
    assert r["u_td"].shape == (n_s, len(cells))
    ptp_p = np.ptp(r["p_td"], axis=0).max()
    ptp_u = np.ptp(r["u_td"], axis=0).max()
    assert ptp_p > 1.0, f"{rpm}/{load}: pressure swing {ptp_p:.3g} Pa too small"
    assert ptp_u > 1e-3, f"{rpm}/{load}: velocity swing {ptp_u:.3g} m/s too small"
    # the waveform must stay a perturbation of the mean state (no sign flips)
    assert np.all(r["p_td"] > 0.0)
    assert np.all(r["rho0"][None, :] > 0.0)
    # Parseval on the fluctuation block.  Exact for a trig polynomial sampled
    # at > 2 n_max points per cycle; at 870 rpm fs*120/rpm = 6620.69 is not an
    # integer, so the rounded block is 0.005 % longer than one cycle and the
    # discrete orthogonality leaves a ~1e-5 residual.
    x = r["p_td"] - r["p0"][None, :]
    rms_t = np.sqrt(np.mean(x ** 2, axis=0))
    rms_h = np.sqrt(0.5 * np.sum(np.abs(p[1:]) ** 2, axis=0))
    # graph cavities that carry no linear acoustic field have rms_h == 0;
    # Parseval is only defined where energy is (check the rest strictly)
    m = rms_h > 1e-12
    assert m.any(), f"{rpm}/{load}: no cell carries acoustic energy"
    rel = np.abs(rms_t[m] / rms_h[m] - 1.0).max()
    assert rel < 1e-3, f"{rpm}/{load}: Parseval rms mismatch {rel:.2e}"


def test_stock_cell_descriptor_defaults_and_errors(preset, eng):
    op = _op(preset, eng, 6000.0, 1.0)
    net, *_ = geometry.build_network(preset, op, mode="sym")
    e = net.edges[10]
    orders = np.array([3, 6])
    r_obj = network.field_at_cells(preset, op, [{"edge": e}], order_list=orders)
    r_idx = network.field_at_cells(preset, op, [{"edge": 10, "xi": 0.5}],
                                   order_list=orders)
    assert np.allclose(r_obj["p"], r_idx["p"], rtol=1e-12)
    assert np.allclose(r_obj["T0"], 0.5 * (e.T_in + e.T_out))
    assert np.allclose(r_obj["A"], e.area)
    assert np.allclose(r_obj["mdot"], e.mdot)
    # cells are evaluated per cell, not per edge: two xi differ
    r2 = network.field_at_cells(preset, op, [{"edge": 10, "xi": 0.2},
                                             {"edge": 10, "xi": 0.8}],
                                order_list=orders)
    assert abs(r2["p"][0, 0] - r2["p"][0, 1]) > 1e-6 * np.abs(r2["p"]).max()
    with pytest.raises(ValueError):
        network.field_at_cells(preset, op, [{"edge": 10, "xi": 1.2}])
    with pytest.raises(ValueError):
        network.field_at_cells(preset, op, [{"edge": 10}], order_list=np.array([2000]))
    with pytest.raises(ValueError):
        network.field_at_cells(preset, op, [{"edge": 10}], mode="nope")


# ---------------------------------------------------------------------------
# 6. read-only: no mutation of network / preset / op, compute_response stable
# ---------------------------------------------------------------------------
def test_read_only_no_mutation(preset, eng):
    op = _op(preset, eng, 6000.0, 1.0)
    net, src_nodes, tails, meta = geometry.build_network(preset, op, mode="sym")
    cells = _cells_of(net)[::7]
    orders = np.arange(1, 13)
    freqs = orders * 6000.0 / 120.0
    before_params = copy.deepcopy(preset)
    before_op = copy.deepcopy(op)
    H0 = network.compute_response(net, freqs, src_nodes, tails,
                                  grounded=meta["grounded"],
                                  sim=preset.get("sim"))
    edges_before = copy.deepcopy(net.edges)
    out = network.field_at_cells(preset, op, cells, order_list=orders,
                                 mode="both", waveform=True)
    # results are fresh arrays, not views into the network
    out["p"][0, 0] = 12345.0
    H1 = network.compute_response(net, freqs, src_nodes, tails,
                                  grounded=meta["grounded"],
                                  sim=preset.get("sim"))
    assert np.array_equal(H0, H1), "compute_response changed after field_at_cells"
    assert preset == before_params, "preset dict was mutated"
    assert op == before_op, "OpPoint was mutated"
    assert net.edges == edges_before, "network edges were mutated"
    assert json.dumps(preset, sort_keys=True) == json.dumps(before_params, sort_keys=True)


def test_no_signature_change_compute_response(preset, eng):
    """compute_response keeps its positional/keyword contract."""
    op = _op(preset, eng, 3000.0, 0.5)
    net, src_nodes, tails, meta = geometry.build_network(preset, op, mode="sym")
    freqs = np.array([25.0, 50.0])
    H = network.compute_response(net, freqs, src_nodes, tails,
                                 grounded=meta["grounded"], sim=preset.get("sim"))
    H2 = network.compute_response(net, freqs, src_nodes, tails,
                                  meta["grounded"], ph.P_ATM, ph.T_AMB,
                                  ph.GAMMA, preset.get("sim"))
    assert np.array_equal(H, H2)
    assert H.shape == (2, len(src_nodes), len(tails))

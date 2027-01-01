"""Branch 5 muffler-graph tests (docs/research/branch5_muffler_networks.md §6).

The tests cover the schema/builder, the new frequency-dependent lumped edge
kinds, analytic transmission-loss checks, reciprocity/passivity, asymmetric
headers, reactive-first attenuation, and the bit-identity guard for presets
without a topology block.
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

from exhaustsim import geometry, physics as ph, sweep
from exhaustsim.geometry import OpPoint
from exhaustsim.network import (
    AcousticNetwork,
    Edge,
    compute_response,
    edge_admittance,
    edge_transfer_matrix,
    lumped_impedance,
    solve_node_pressures,
)

ROOT = Path(__file__).resolve().parents[1]


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def _stock_copy():
    return json.loads((ROOT / "data" / "e46m3_stock.json").read_text())


def _topo_net(elements, *, in_name="a", out_name="b", T=300.0, d=0.057,
              area_scale=1.0, comp_key="t", loss_scale=1.0, mdot=0.0):
    """Build one topology component into a tiny network via the public builder.

    The component is fed at a single node ``src`` and its output node is
    returned; the tiny inlet connector is part of the normal builder path.
    """
    net = AcousticNetwork()
    net.node("src")
    st = {"node": "src", "d": float(d), "x": 0.0}
    topo = {"in": in_name, "out": out_name, "elements": elements}
    geometry._add_topology(net, st, comp_key, {}, topo,
                           lambda x: float(T), float(mdot), float(mdot),
                           float(loss_scale), float(area_scale))
    return net, st["node"]


def _terminate_matched(net, node, T, d):
    rho = ph.density(ph.P_ATM, T)
    c = ph.c_sound(T)
    Z0 = rho * c / (math.pi * d * d / 4.0)
    net.add(Edge(a=node, b="", length=0.0, diam=d, T_in=T, T_out=T,
                 kind="lumped_shunt", Z_model="resistance",
                 Z_params={"R": Z0}))
    return Z0


def _tl_db(net, src, out, freqs, T, d):
    """Transmission loss from a pressure-source injection at ``src``.

    Port 2 is terminated by a matched shunt resistance.  With Q_in = 1 m3/s
    the incident-wave pressure at port 1 is (p_in + Z0)/2, and p_out is the
    transmitted wave pressure (anechoic termination), so
    TL = 20 log10 |(p_in + Z0)/(2 p_out)|.
    """
    Z0 = _terminate_matched(net, out, T, d)
    P, _ = solve_node_pressures(net, np.asarray(freqs, float),
                                src_nodes=[net.node_index[src]], tails=[])
    pin = P[:, net.node_index[src], 0]
    pout = P[:, net.node_index[out], 0]
    return 20.0 * np.log10(np.abs((pin + Z0) / (2.0 * pout)))


def _shunt_network(shunt_edge, *, T=300.0, L1=0.02, L2=0.02, d=0.057):
    net = AcousticNetwork()
    net.add(Edge(a="in", b="q", length=L1, diam=d, T_in=T, T_out=T,
                 mdot=0.0, loss_a=0.0, loss_p=0.0, nseg=1))
    net.add(Edge(a="q", b="out", length=L2, diam=d, T_in=T, T_out=T,
                 mdot=0.0, loss_a=0.0, loss_p=0.0, nseg=1))
    net.add(shunt_edge)
    return net


# ---------------------------------------------------------------------------
# §6(a) Helmholtz notch and V^-1/2 scaling
# ---------------------------------------------------------------------------
def _helmholtz_notch(volume_L, T=300.0, neck_L=0.04, neck_d=0.03):
    c = ph.c_sound(T)
    a = neck_d / 2.0
    S_n = math.pi * a * a
    L_eff = neck_L + ph.HELMHOLTZ_END_CORR * a
    fH = c / (2.0 * math.pi) * math.sqrt(S_n / (volume_L * L_eff))
    shunt = Edge(a="q", b="", length=0.0, diam=neck_d, T_in=T, T_out=T,
                 kind="lumped_shunt", Z_model="helmholtz",
                 Z_params={"neck_L": neck_L, "neck_d": neck_d,
                           "volume_L": volume_L, "loss": 0.0})
    net = _shunt_network(shunt, T=T)
    d = 0.057
    _terminate_matched(net, "out", T, d)
    f = np.linspace(0.5 * fH, 1.5 * fH, 2001)
    P, _ = solve_node_pressures(net, f, src_nodes=[net.node_index["in"]],
                                tails=[])
    pout = np.abs(P[:, net.node_index["out"], 0])
    f_notch = float(f[int(np.argmin(pout))])
    return fH, f_notch


def test_helmholtz_notch_matches_analytic_within_2pct():
    fH, f_notch = _helmholtz_notch(2.0e-3)
    assert abs(f_notch / fH - 1.0) < 0.02
    # printed by pytest -s for the report
    print(f"Helmholtz: analytic f_H={fH:.3f} Hz, network notch={f_notch:.3f} Hz "
          f"({100.0*(f_notch/fH-1.0):+.3f} %)")


def test_helmholtz_volume_scaling_is_inverse_sqrt():
    fH1, fn1 = _helmholtz_notch(2.0e-3)
    fH4, fn4 = _helmholtz_notch(8.0e-3)
    ratio = fn4 / fn1
    assert abs(ratio - 0.5) < 0.02
    assert abs(fH4 / fH1 - 0.5) < 1e-12
    print(f"Helmholtz V x4: notch {fn1:.3f} -> {fn4:.3f} Hz, ratio {ratio:.4f} "
          f"(analytic 0.5)")


# ---------------------------------------------------------------------------
# §6(b) quarter-wave notch at c/(4L)
# ---------------------------------------------------------------------------
def test_quarter_wave_notch_matches_c_over_4L_within_2pct():
    T = 300.0
    d = 0.057
    L = 0.35
    c = ph.c_sound(T)
    f_qw = c / (4.0 * L)
    net = AcousticNetwork()
    net.add(Edge(a="in", b="q", length=0.02, diam=d, T_in=T, T_out=T,
                 mdot=0.0, loss_a=0.0, loss_p=0.0, nseg=1))
    net.add(Edge(a="q", b="out", length=0.02, diam=d, T_in=T, T_out=T,
                 mdot=0.0, loss_a=0.0, loss_p=0.0, nseg=1))
    net.add(Edge(a="q", b="dead", length=L, diam=0.038, T_in=T, T_out=T,
                 mdot=0.0, loss_a=0.0, loss_p=0.0, nseg=4))
    _terminate_matched(net, "out", T, d)
    f = np.linspace(0.5 * f_qw, 1.5 * f_qw, 2001)
    P, _ = solve_node_pressures(net, f, src_nodes=[net.node_index["in"]],
                                tails=[])
    pout = np.abs(P[:, net.node_index["out"], 0])
    fn = float(f[int(np.argmin(pout))])
    assert abs(fn / f_qw - 1.0) < 0.02
    print(f"Quarter-wave: analytic c/(4L)={f_qw:.3f} Hz, network notch={fn:.3f} Hz "
          f"({100.0*(fn/f_qw-1.0):+.3f} %)")


# ---------------------------------------------------------------------------
# §6(c) lossless expansion-chamber TL vs 1-D analytic
# ---------------------------------------------------------------------------
def test_lossless_expansion_chamber_tl_matches_analytic_below_plane_wave():
    T = 300.0
    d_in = 0.057
    d_ch = 0.18          # transverse cutoff c/(2*d_ch) ~ 0.95 kHz
    L = 0.40
    c = ph.c_sound(T)
    rho = ph.density(ph.P_ATM, T)
    Z0 = rho * c / (math.pi * d_in * d_in / 4.0)
    e = Edge(a="a", b="b", length=L, diam=d_ch, T_in=T, T_out=T,
             mdot=0.0, loss_a=0.0, loss_p=0.0, nseg=1)
    f = np.linspace(50.0, 800.0, 1000)
    M = edge_transfer_matrix(e, f)
    TL = 20.0 * np.log10(np.abs(M[:, 0, 0] + M[:, 0, 1] / Z0
                               + M[:, 1, 0] * Z0 + M[:, 1, 1]) / 2.0)
    m = (d_ch / d_in) ** 2
    k = 2.0 * math.pi * f / c
    TL_analytic = 10.0 * np.log10(
        1.0 + 0.25 * (m - 1.0 / m) ** 2 * np.sin(k * L) ** 2)
    peak_model = float(TL.max())
    peak_analytic = float(10.0 * np.log10(1.0 + 0.25 * (m - 1.0 / m) ** 2))
    assert abs(peak_model - peak_analytic) < 1.0
    assert float(np.max(np.abs(TL - TL_analytic))) < 1.0
    print(f"Chamber TL: peak {peak_model:.3f} dB at {f[TL.argmax()]:.1f} Hz "
          f"(analytic {peak_analytic:.3f} dB); max |diff| "
          f"{np.max(np.abs(TL-TL_analytic)):.3f} dB below "
          f"c/(2*d_ch)={c/(2*d_ch):.0f} Hz")


# ---------------------------------------------------------------------------
# §6(d) reciprocity and passivity of each new element
# ---------------------------------------------------------------------------
def _element_edges(T=600.0):
    return {
        "duct": Edge(a="a", b="b", length=0.20, diam=0.057, T_in=T, T_out=T - 60,
                     mdot=0.0, loss_a=0.2, loss_p=1.2, nseg=3),
        "chamber": Edge(a="a", b="b", length=0.30, diam=0.15, T_in=T, T_out=T - 60,
                        mdot=0.0, loss_a=0.0, loss_p=1.2, nseg=2),
        "perforate_seg": Edge(a="a", b="b", length=0.0, diam=0.057, T_in=T, T_out=T,
                              mdot=0.0, nseg=1, kind="lumped_series",
                              Z_model="perforate_seg",
                              Z_params={"d_core": 0.057, "seg_len": 0.05,
                                        "porosity": 0.22, "hole_d": 0.003,
                                        "wall_m": 0.001, "loss": 0.0}),
        "helmholtz": Edge(a="a", b="", length=0.0, diam=0.03, T_in=T, T_out=T,
                          mdot=0.0, nseg=1, kind="lumped_shunt",
                          Z_model="helmholtz",
                          Z_params={"neck_L": 0.04, "neck_d": 0.03,
                                    "volume_L": 0.002, "loss": 0.0}),
        "quarter_wave": Edge(a="a", b="dead", length=0.35, diam=0.038,
                             T_in=T, T_out=T, mdot=0.0, loss_a=0.1, loss_p=1.2,
                             nseg=3),
    }


def test_new_elements_are_reciprocal_and_passive():
    f = np.array([80.0, 150.0, 300.0, 700.0, 1500.0])
    rng = np.random.default_rng(5)
    for name, e in _element_edges().items():
        T = edge_transfer_matrix(e, f)
        det = T[:, 0, 0] * T[:, 1, 1] - T[:, 0, 1] * T[:, 1, 0]
        assert np.max(np.abs(det - 1.0)) < 1e-6, (name, det)
        Y = edge_admittance(e, f)
        # edge_admittance is reciprocal: Y[a,b] == Y[b,a] (zero for one-port)
        assert np.max(np.abs(Y[:, 0, 1] - Y[:, 1, 0])) < 1e-9, name
        # passivity: Re(p^H Y p) >= 0 for random complex port pressures
        p = rng.normal(size=(len(f), 2)) + 1j * rng.normal(size=(len(f), 2))
        if e.kind == "lumped_shunt":
            p[:, 1] = 0.0
        diss = np.einsum("fi,fij,fj->f", np.conj(p), Y, p).real
        assert np.min(diss) > -1e-8 * max(1.0, np.max(np.abs(diss))), (name, diss)


def test_lumped_impedances_are_vectorised_and_passive():
    f = np.array([10.0, 50.0, 126.0, 500.0, 2000.0])
    for name in ("perforate_seg", "helmholtz"):
        e = _element_edges()[name]
        Z = lumped_impedance(e, f)
        assert Z.shape == f.shape
        assert np.all(np.isfinite(Z))
        assert np.all(Z.real >= 0.0), (name, Z.real)
    # frequency-dependent, not a constant placeholder
    e = _element_edges()["perforate_seg"]
    Z = lumped_impedance(e, f)
    assert np.ptp(Z.real) > 0.0 and np.ptp(Z.imag) > 0.0
    e = _element_edges()["helmholtz"]
    Z = lumped_impedance(e, f)
    assert np.ptp(Z.real) > 0.0 and np.ptp(Z.imag) > 0.0


# ---------------------------------------------------------------------------
# §6(e) builder validation and topology construction
# ---------------------------------------------------------------------------
def _res_topology_params(topo):
    p = _stock_copy()
    p["exhaust"]["resonator"] = {"enabled": True, "topology": topo}
    p["exhaust"]["muffler"]["enabled"] = False
    return p


def test_builder_rejects_disconnected_dangling_unknown_and_self_loop():
    good = [{"type": "duct", "a": "a", "b": "b", "L": 100, "d": 57}]
    cases = {
        "disconnected": {
            "in": "a", "out": "b", "elements": [
                {"type": "duct", "a": "a", "b": "b", "L": 100, "d": 57},
                {"type": "duct", "a": "c", "b": "d", "L": 50, "d": 57},
            ]},
        "dangling": {
            "in": "a", "out": "b", "elements": [
                {"type": "duct", "a": "a", "b": "b", "L": 100, "d": 57},
                {"type": "helmholtz", "at": "x", "neck_L": 40, "neck_d": 30,
                 "volume_L": 2.0},
            ]},
        "unknown": {
            "in": "a", "out": "b", "elements": [
                {"type": "bogus", "a": "a", "b": "b", "L": 100},
            ]},
        "self_loop": {
            "in": "a", "out": "b", "elements": [
                {"type": "duct", "a": "a", "b": "a", "L": 100, "d": 57},
                {"type": "duct", "a": "a", "b": "b", "L": 100, "d": 57},
            ]},
        "same_in_out": {
            "in": "a", "out": "a", "elements": good},
        "no_directed_path": {
            "in": "a", "out": "b", "elements": [
                {"type": "duct", "a": "b", "b": "a", "L": 100, "d": 57},
                {"type": "duct", "a": "a", "b": "c", "L": 100, "d": 57},
            ]},
    }
    for name, topo in cases.items():
        with pytest.raises(ValueError):
            geometry.build_network(_res_topology_params(topo),
                                   OpPoint(rpm=3000, load=1.0))

    # finer message checks for the three headline validation errors
    with pytest.raises(ValueError, match="disconnected"):
        geometry.build_network(_res_topology_params(cases["disconnected"]),
                               OpPoint())
    with pytest.raises(ValueError, match="dangling"):
        geometry.build_network(_res_topology_params(cases["dangling"]),
                               OpPoint())
    with pytest.raises(ValueError, match="unknown element type"):
        geometry.build_network(_res_topology_params(cases["unknown"]),
                               OpPoint())


def test_builder_constructs_all_topology_element_types_and_cools_Tx():
    topo = {
        "in": "m_in", "out": "q3", "elements": [
            {"type": "duct", "a": "m_in", "b": "q1", "L": 150, "d": 57,
             "nseg": 2},
            {"type": "chamber", "a": "q1", "b": "q2", "L": 200, "width": 150,
             "height": 175, "nseg": 2},
            {"type": "perforated", "a": "q2", "b": "q3", "L": 200, "d": 57,
             "nseg": 2, "porosity": 0.25, "hole_d": 3.0, "wall_mm": 1.0,
             "cavity": {"width": 150, "height": 175},
             "packing": {"loss_a": 4.0, "loss_p": 1.2}},
            {"type": "helmholtz", "at": "q1", "neck_L": 40, "neck_d": 30,
             "volume_L": 2.0, "loss": 0.0},
            {"type": "quarter_wave", "at": "q2", "L": 350, "d": 38, "nseg": 2},
        ]}
    p = _res_topology_params(topo)
    net, src, tails, meta = geometry.build_network(p, OpPoint(rpm=6000, load=1.0))
    labels = [e.label for e in net.edges]
    assert any("_helmholtz" in x for x in labels)
    assert any("_perf" in x and "_seg" in x for x in labels)
    assert any("_quarterwave" in x for x in labels)
    # T(x) cooling along the main path: each successive main-path edge cools
    by_label = {e.label: e for e in net.edges}
    main = [by_label["res_inlet"], by_label["res_duct0"],
            by_label["res_chamber1"], by_label["res_perfcore2_0a"],
            by_label["res_perfcore2_0b"], by_label["res_perfcore2_1a"],
            by_label["res_perfcore2_1b"]]
    T_in = [e.T_in for e in main]
    assert all(b <= a + 1e-9 for a, b in zip(T_in, T_in[1:]))
    assert T_in[-1] < T_in[0]
    # the local Helmholtz T follows the node's cooled T, not T_port
    he = next(e for e in net.edges if e.label.startswith("res_helmholtz"))
    q1 = by_label["res_duct0"]
    assert he.T_in == pytest.approx(q1.T_out, abs=5.0)


# ---------------------------------------------------------------------------
# §6(f) non-topology bit identity + grid-level header guards
# ---------------------------------------------------------------------------
def test_non_topology_preset_hash_is_unchanged():
    """Pin the analyze-JSON hash for a legacy (no `topology`) preset.

    `data/nissan_vq35de_350z_stock.json` has no topology block; its output is
    generated entirely by the legacy chain.  History of the digest: 09bdf12b…
    after the geometry/network/physics edits, 73436bfa… once the concurrent
    sweeper/TD changes landed, 8b276195… after the packing law became the
    single Delany-Bazley power law (alpha = loss_a (f/1 kHz)^0.405, see
    exhaustsim/physics.packing_attenuation) — the legacy chain routes its
    packing loss through the same law, so that change alone moved the digest.
    ad3fe2a5… after the packing law became the two-regime law (lumped
    Delany-Bazley sleeve resistance x cavity compliance below the 86 Hz knee,
    DB plane-wave above); the legacy chain routes its packing loss through the
    same law, so the digest moved again for that reason alone.
    27913303… after EngineLab Upgrade 1 made the one-way 0-D cylinder the
    default source (engine.source_model="cylinder0d", exhaustsim/cylinder0d.py):
    the nissan preset carries no source_model, so it inherits the new default
    and its p_evo / T_port / pulse shape now come from the cylinder state.
    Nothing in the legacy chain (geometry, network, packing) changed.
    287b316d… after the physical load law of EngineLab Upgrade 1 (throttle-
    solved charge, residual dilution of combustion efficiency, overrun fuel
    cut): at 6000 rpm WOT the nissan charge is unchanged (x_man == 1) but
    eta = 0.3934 (1 - X_res) replaces the constant 0.38, so T_port and the
    pulse moved.  Geometry, network, packing untouched.
    d090304f… after EngineLab Upgrade 3 slice 1 added the default-ON block /
    head structural radiation term (exhaustsim/mechanics.py, `--mech-nvh`):
    the analyze JSON levels are the coherent sum of the tailpipe and the
    structure, so every tonal level moves; geometry, network, packing and the
    legacy chain are untouched.
    """
    preset = ROOT / "data" / "nissan_vq35de_350z_stock.json"
    env = {"PYTHONPATH": str(ROOT), "PATH": "/usr/local/bin:/usr/bin:/bin"}
    out = subprocess.check_output(
        [sys.executable, "-m", "exhaustsim", "analyze", "--preset", str(preset),
         "--rpm", "6000", "--load", "1.0"], cwd=str(ROOT), env=env)
    h = hashlib.sha256(out).hexdigest()
    assert h == "d090304f4ee9af5b40a9c2d2882150c669701e32592032f1d46157957f2a8839", h


def test_scalar_header_is_identical_to_repeated_list():
    p = _stock_copy()
    hd = p["exhaust"]["header"]
    hd["primary_L"] = 316.0
    hd["primary_d"] = 37.0
    net1, _, _, meta1 = geometry.build_network(p, OpPoint())
    hd["primary_L"] = [316.0, 316.0, 316.0]
    hd["primary_d"] = [37.0, 37.0, 37.0]
    net2, _, _, meta2 = geometry.build_network(p, OpPoint())
    assert not meta1["header"]["asym"] and not meta2["header"]["asym"]
    assert len(net1.edges) == len(net2.edges)
    for e1, e2 in zip(net1.edges, net2.edges):
        for k in ("a", "b", "length", "diam", "T_in", "T_out", "mdot",
                  "loss_a", "loss_p", "R_ac", "nseg", "end_corr", "kind",
                  "Z_model"):
            assert getattr(e1, k) == getattr(e2, k), (e1.label, k)


def test_primary_spread_expands_deterministically_and_is_in_meta():
    p = _stock_copy()
    hd = p["exhaust"]["header"]
    hd["primary_L"] = 316.0
    hd["primary_d"] = 37.0
    hd["primary_spread_mm"] = 20.0
    net, _, _, meta = geometry.build_network(p, OpPoint())
    hm = meta["header"]
    assert hm["primary_L_mm"] == [296.0, 316.0, 336.0]
    assert hm["delta_mm"] == 40.0 and hm["asym"] is True
    prim = [e for e in net.edges if e.label.startswith("primary")]
    assert [round(e.length * 1e3, 6) for e in prim] == [296.0, 316.0, 336.0]
    # no randomness: a second build gives the same ordered list
    _, _, _, meta2 = geometry.build_network(p, OpPoint())
    assert meta2["header"]["primary_L_mm"] == hm["primary_L_mm"]
    # wrong list length is rejected
    hd["primary_spread_mm"] = 0.0
    hd["primary_L"] = [300.0, 320.0]
    with pytest.raises(ValueError, match="primary_L list"):
        geometry.build_network(p, OpPoint())


def _bank_weighted_orders(params, rpm=6000.0, load=1.0, orders=(1, 2, 3, 4, 5, 6)):
    """Per-source phasor-weighted response for the two-bank half-model.

    sweep.py averages the three source-node responses before multiplying by the
    bank phasor sum (correct only when the primaries are identical).  This
    helper keeps the per-source transfer functions so a per-primary length
    spread shows up in the order spectrum.
    """
    from exhaustsim import source
    eng = sweep.engine_from_dict(params["engine"])
    src = source.bank_source(eng, rpm, load)
    U = src["U_single"]
    tdc = np.asarray(src["tdc_deg"], float)
    tdc_b = np.asarray(src["tdc_b_deg"], float)
    ns = np.asarray(orders, float)
    f = ns * (rpm / 120.0)
    sim = params.get("sim", {})
    op = OpPoint(rpm=rpm, load=load, mdot_bank=src["mdot_bank"],
                 T_port=src["T_port"], T_amb=sim.get("T_amb_K", ph.T_AMB),
                 L_cool=geometry.cooling_length(sim, src["mdot_bank"]),
                 wall_frac=float(sim.get("T_wall_frac", 0.0)))
    G = {}
    for mode in ("sym", "anti"):
        net, sn, tails, meta = geometry.build_network(params, op, mode=mode)
        H = compute_response(net, f, sn, tails, grounded=meta["grounded"], sim=sim)
        signs = (np.ones(len(tails)) if mode == "sym"
                 else np.array([t["side"] for t in tails], float))
        G[mode] = np.einsum("fit,t->fi", H, signs)
    pa = np.exp(-1j * 2 * np.pi * np.outer(ns, tdc) / 720.0)
    pb = np.exp(-1j * 2 * np.pi * np.outer(ns, tdc_b) / 720.0)
    A = np.einsum("fi,fi->f", G["sym"], pa)
    B = np.einsum("fi,fi->f", G["sym"], pb)
    C = np.einsum("fi,fi->f", G["anti"], pa)
    D = np.einsum("fi,fi->f", G["anti"], pb)
    return (U[1:len(orders) + 1] * (0.5 * (A + B) + 0.5 * (C - D)))


def test_asymmetric_header_revives_cancelled_orders_and_records_change():
    p = _stock_copy()
    p["exhaust"]["header"]["primary_L"] = 316.0
    p["exhaust"]["header"].pop("primary_spread_mm", None)
    sym = _bank_weighted_orders(p, orders=(1, 2, 3, 4, 5, 6))
    sym_db = 20.0 * np.log10(np.maximum(np.abs(sym), 1e-300))

    asym_db = {}
    for spread in (15.0, 20.0, 35.0):
        q = copy.deepcopy(p)
        q["exhaust"]["header"]["primary_spread_mm"] = spread
        y = _bank_weighted_orders(q, orders=(1, 2, 3, 4, 5, 6))
        asym_db[spread] = 20.0 * np.log10(np.maximum(np.abs(y), 1e-300))

    # With symmetric runners the half-order banks cancel exactly (phases
    # 1+1+1 times tdc roots of unity): orders 1,2,4,5 are numerical zero.
    for idx in (0, 1, 3, 4):
        assert sym_db[idx] < -200.0
    # Asymmetry breaks the exact cancellation and revives those orders.
    for spread in (15.0, 20.0, 35.0):
        for idx in (0, 1, 3, 4):
            assert asym_db[spread][idx] > sym_db[idx] + 20.0
        # revived amplitude grows monotonically with spread
    for idx in (0, 1, 3, 4):
        assert asym_db[15.0][idx] < asym_db[20.0][idx] < asym_db[35.0][idx]

    # Orders 3 and 6 are 3-cylinder-coherent; their change is tiny and is the
    # quantity requested for the report.
    d3 = {s: float(asym_db[s][2] - sym_db[2]) for s in asym_db}
    d6 = {s: float(asym_db[s][5] - sym_db[5]) for s in asym_db}
    for s in d3:
        assert abs(d3[s]) < 0.2 and abs(d6[s]) < 0.2
    print("Asymmetric header (6000 rpm), dB vs symmetric:")
    print(f"  cancelled orders 1/2/4/5 sym={sym_db[[0,1,3,4]].round(1)} "
          f"-> +20 mm {asym_db[20.0][[0,1,3,4]].round(1)}")
    print(f"  order 3: sym {sym_db[2]:.2f} dB, delta(15/20/35mm)="
          f"{d3[15.0]:+.3f}/{d3[20.0]:+.3f}/{d3[35.0]:+.3f} dB")
    print(f"  order 6: sym {sym_db[5]:.2f} dB, delta(15/20/35mm)="
          f"{d6[15.0]:+.3f}/{d6[20.0]:+.3f}/{d6[35.0]:+.3f} dB")


# ---------------------------------------------------------------------------
# Branch 4 B: reactive-first low-frequency attenuation
# ---------------------------------------------------------------------------
def test_lossless_chamber_low_frequency_transmission_and_helmholtz_notch():
    T = 300.0
    d = 0.057
    f = np.linspace(50.0, 150.0, 201)

    # Modest lossless expansion chamber: transmission stays above -3 dB
    # (TL < 3 dB) across 50-150 Hz: no broadband artificial dissipation.
    chamber = {"type": "chamber", "a": "a", "b": "b", "L": 100,
               "width": 100, "height": 100, "nseg": 2,
               "loss_a": 0.0, "loss_p": 0.0, "baffle": "none"}
    net, out = _topo_net([chamber], T=T, d=d)
    tl_c = _tl_db(net, "src", out, f, T, d)
    assert float(np.max(tl_c)) < 3.0
    assert float(np.min(-tl_c)) > -3.0

    # Helmholtz side branch tuned to ~126 Hz (analytic f_H at 300 K) gives a
    # deep reactive notch in the same band.
    h_elements = [
        {"type": "duct", "a": "a", "b": "q", "L": 50, "d": 57, "nseg": 1,
         "loss_a": 0.0, "loss_p": 0.0},
        {"type": "duct", "a": "q", "b": "b", "L": 50, "d": 57, "nseg": 1,
         "loss_a": 0.0, "loss_p": 0.0},
        {"type": "helmholtz", "at": "q", "neck_L": 40, "neck_d": 30,
         "volume_L": 2.0, "loss": 0.0},
    ]
    net_h, out_h = _topo_net(h_elements, T=T, d=d)
    tl_h = _tl_db(net_h, "src", out_h, f, T, d)
    assert float(np.max(tl_h)) > 10.0
    print(f"Reactive-first: chamber max TL 50-150 Hz {np.max(tl_c):.2f} dB; "
          f"Helmholtz notch {np.max(tl_h):.1f} dB at "
          f"{f[int(np.argmax(tl_h))]:.1f} Hz")


def test_packing_loss_follows_the_delany_bazley_power_law():
    """Packing attenuation: two regimes, DB plane-wave power law above the knee.

    alpha(f) = loss_a * (f / 1 kHz) ** 0.405 ([literature], Delany & Bazley
    1970: Im(k_c) ~ f^(1-0.595)) for f >= 86 Hz; below the knee the packed
    cavity is a lumped volume whose loss is the DB sleeve's surface resistance
    (exhaustsim/physics.py::packing_attenuation, db_sleeve_reactance).  `loss_p`
    / `f_knee` are accepted but ignored.  See tests/test_loss_law.py.
    """
    from exhaustsim import physics as ph

    fk = ph.LOSS_KNEE_LF_HZ
    f_chk = np.array([fk, 100.0, 150.0, 900.0, 1000.0])
    a = ph.packing_attenuation(f_chk, 4.0, loss_p=1.2)
    assert np.allclose(a, 4.0 * (f_chk / 1000.0) ** 0.405, rtol=1e-12)
    assert np.allclose(a, ph.packing_attenuation(f_chk, 4.0, loss_p=0.405), rtol=0)
    assert a[2] / a[4] == pytest.approx(0.15 ** 0.405, rel=1e-9)   # 0.463
    # below the knee the sleeve resistance x compliance branch is less lossy
    # than the flat DB law and stays positive/monotone
    f_lo = np.array([20.0, 37.5, 60.0])
    a_lo = ph.packing_attenuation(f_lo, 4.0, loss_p=1.2)
    assert np.all(a_lo < 4.0 * (f_lo / 1000.0) ** 0.405) and np.all(a_lo > 0.0)

    T = 300.0
    d = 0.057
    f = np.array([60.0, 100.0, 140.0, 900.0, 1400.0])

    def tl(loss_a, loss_p=1.2):
        perf = {"type": "perforated", "a": "a", "b": "b", "L": 200, "d": 57,
                "nseg": 4, "porosity": 0.25, "hole_d": 3.0, "wall_mm": 1.0,
                "cavity": {"width": 100, "height": 100},
                "packing": {"loss_a": loss_a, "loss_p": loss_p}, "loss_a": 0.0}
        net, out = _topo_net([perf], T=T, d=d)
        return _tl_db(net, "src", out, f, T, d)

    diff = tl(4.0) - tl(0.0)
    assert np.allclose(diff, tl(4.0, 0.405) - tl(0.0), rtol=0, atol=1e-12)
    assert float(np.min(diff[:3])) > 1.0          # 60-140 Hz: dissipative, not a knee term
    assert float(np.max(np.abs(diff))) > 2.0
    print("Packing DB-law TL difference (loss_a=4 minus 0) at "
          f"{f.astype(int).tolist()} Hz: {np.round(diff, 2).tolist()} dB")


# ---------------------------------------------------------------------------
# §6(g) perforated core TL vs published curve
# ---------------------------------------------------------------------------
def test_perforated_core_tl_matches_digitised_published_curve():
    """Short concentric-tube resonator, Dickey, Selamet & Novak (OSU J24).

    Geometry from Table 2 of the OSU multi-pass perforated-tube report
    (Dickey, Selamet & Novak, citing Sullivan & Crocker 1975/1978): core
    d1=5.08 cm, cavity d2=7.62 cm, perforated length l=6.67 cm, wall
    t=0.079 cm, porosity sigma=0.037, orifice d_h=0.249 cm, no mean flow.
    The circular cavity is entered through the schema's rectangular section
    with width=height=sqrt(pi/4)*d2 = 67.52 mm, so gross cavity area equals
    pi/4*d2^2 and the builder subtracts the 5.08 cm core to leave the round
    annulus.

    Reference curve values are DIGITISED/ESTIMATED by eye from Figure 6 of
    that report (experiment + lumped model); they are approximate, not a
    machine-readable data set.  The tolerances below are deliberately broad
    enough for eye-digitisation, finite nseg and the idealised 1-D perforate
    model (no mean flow / end chambers).
    """
    T = 300.0
    d1 = 0.0508
    d2 = 0.0762
    L = 0.0667
    wall = 0.00079
    phi = 0.037
    dh = 0.00249
    w_mm = math.sqrt(math.pi / 4.0) * d2 * 1e3
    perf = {"type": "perforated", "a": "a", "b": "b", "L": L * 1e3,
            "d": d1 * 1e3, "nseg": 16, "porosity": phi, "hole_d": dh * 1e3,
            "wall_mm": wall * 1e3,
            "cavity": {"width": w_mm, "height": w_mm}, "loss_a": 0.0}
    net, out = _topo_net([perf], T=T, d=d1)
    f = np.linspace(50.0, 3000.0, 1200)
    tl = _tl_db(net, "src", out, f, T, d1)
    # broad peak below the cavity upper-order structure
    m = f < 2600.0
    i_pk = np.where(m)[0][int(np.argmax(tl[m]))]
    f_pk, tl_pk = float(f[i_pk]), float(tl[i_pk])

    # Digitised/estimated (frequency Hz -> TL dB) from OSU J24 Fig. 6.
    published = {100: 0.5, 600: 2.0, 1200: 4.0, 1500: 6.0, 1800: 8.0,
                 2000: 11.0, 2100: 14.0, 2200: 19.0, 2300: 20.0,
                 2400: 16.5, 2600: 10.5, 2700: 9.5, 2800: 10.0}
    diffs = []
    for fr, pub in published.items():
        i = int(np.argmin(np.abs(f - fr)))
        diffs.append(float(tl[i] - pub))
    rms = float(np.sqrt(np.mean(np.square(diffs))))
    # Published broad peak is ~2.25 kHz / ~21 dB.  Our idealised model is
    # narrower and sits ~8% low; assert broad agreement, not sample parity.
    assert abs(f_pk - 2250.0) / 2250.0 < 0.10
    assert abs(tl_pk - 21.0) < 4.0
    assert rms < 5.5
    print(f"Perforated short resonator: model broad peak {tl_pk:.1f} dB at "
          f"{f_pk:.0f} Hz vs published ~21 dB / ~2250 Hz; "
          f"digitised-curve RMS difference {rms:.2f} dB, max "
          f"{max(abs(x) for x in diffs):.1f} dB")


# ---------------------------------------------------------------------------
# Edge / API contracts
# ---------------------------------------------------------------------------
def test_lumped_shunt_is_one_port_and_closed_end_duct_is_dead_end():
    T = 300.0
    # one-port: no second node is registered and no current leaks to node b
    e = Edge(a="q", b="", length=0.0, diam=0.03, T_in=T, T_out=T,
             kind="lumped_shunt", Z_model="helmholtz",
             Z_params={"neck_L": 0.04, "neck_d": 0.03, "volume_L": 0.002,
                       "loss": 0.0})
    net = _shunt_network(e, T=T)
    assert net.node_index.get("") is None
    idx = net.edge_index()
    assert idx[-1] == (net.node_index["q"], net.node_index["q"])
    assert net.node_index.get("") is None
    Y = edge_admittance(e, np.array([126.0, 200.0]))
    assert np.all(Y[:, 1, 1] == 0.0)
    assert np.all(Y[:, 0, 1] == 0.0)
    # closed-end quarter-wave duct has a real dead node, and the dead node has
    # no connection other than the stub (no source/termination there)
    netq, outq = _topo_net(
        [{"type": "duct", "a": "a", "b": "b", "L": 100, "d": 57},
         {"type": "quarter_wave", "at": "a", "L": 350, "d": 38, "nseg": 2}],
        T=T)
    dead_edges = [e for e in netq.edges if e.b.startswith("top_t___dead_qw")]
    assert len(dead_edges) == 1 and dead_edges[0].kind == "duct"

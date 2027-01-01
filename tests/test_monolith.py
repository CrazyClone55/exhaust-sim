"""Physical E46 M3 catalyst monolith element (work-order task 6 / finding H).

The stock preset models each bank's two 400 cpsi ceramic bricks with the
narrow-channel Kirchhoff/Tijdeman solution (exhaustsim/monolith.py).  These
tests pin the geometry from the preset, the passive/reciprocal brick matrix,
the absence of any fitted loss in the monolith path, the retained lossy-pipe
fallback, and the TD grid mapping.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from exhaustsim import audio, monolith, physics as ph, sweep  # noqa: E402
from exhaustsim.geometry import OpPoint, build_network, cooling_length  # noqa: E402
from exhaustsim.source import bank_source  # noqa: E402

P_REF = 2e-5
DATA = os.path.join(ROOT, "data")


def stock_preset():
    """Stock preset with the monolith element switched on.

    The shipped default stays ``cat.model == "lossy_pipe"`` (the calibrated
    fitted element, see docs/research/catalyst_monolith_notes.md, "Default
    policy"); these tests exercise the physical monolith by selecting it in
    memory.
    """
    with open(os.path.join(DATA, "e46m3_stock.json")) as fh:
        p = json.load(fh)
    p["exhaust"]["cat"]["model"] = "monolith"
    return p


def raw_stock_preset():
    with open(os.path.join(DATA, "e46m3_stock.json")) as fh:
        return json.load(fh)


def test_shipped_default_is_the_fitted_lossy_pipe():
    c = raw_stock_preset()["exhaust"]["cat"]
    assert c["model"] == "lossy_pipe"
    assert c["loss_a"] == 1.5 and c["loss_p"] == 0.5
    # the brick geometry is carried in the preset so the monolith is one key away
    assert c["cell_density_cpsi"] == 400.0 and c["brick_L"] == 120.0


def op_for(p, rpm=6000.0, load=1.0):
    eng = sweep.engine_from_dict(p["engine"])
    src = bank_source(eng, rpm, load)
    sim = p["sim"]
    return OpPoint(rpm=rpm, load=load, mdot_bank=src["mdot_bank"],
                   T_port=src["T_port"], T_amb=sim.get("T_amb_K", ph.T_AMB),
                   L_cool=cooling_length(sim, src["mdot_bank"]),
                   wall_frac=float(sim.get("T_wall_frac", 0.0)))


def levels(p, engine, rpm, load, fmax=4000.0):
    fc = rpm / 120.0
    nmax = max(1, int(fmax / fc))
    A = sweep._frame_transfer(p, engine, rpm, load, nmax, {})
    a = A[1:]
    f = np.arange(1, len(a) + 1) * fc
    p2 = np.abs(a) ** 2 / 2.0
    spl = 10.0 * np.log10(max(p2.sum(), 1e-300) / P_REF ** 2)
    dba = 10.0 * np.log10(
        max((p2 * 10.0 ** (audio.a_weight(f) / 10.0)).sum(), 1e-300) / P_REF ** 2)
    return float(spl), float(dba)


def test_stock_geometry_and_labels():
    cat = stock_preset()["exhaust"]["cat"]
    assert cat["model"] == "monolith"
    assert cat["cell_density_cpsi"] == 400.0
    assert cat["n_sec"] == 2
    assert cat["brick_L"] == 120.0
    assert cat["brick_d"] == 110.0
    assert cat["wall_mm"] == 0.165
    assert cat["open_area_ratio"] == 0.757
    assert cat["loss_a"] == 1.5 and cat["loss_p"] == 0.5   # fallback only
    g = monolith.monolith_geometry(cat)
    assert g["pitch_m"] == pytest.approx(0.0254 / 20.0)
    assert g["open_area_ratio"] == pytest.approx(0.757, abs=1e-3)
    assert g["channel_m"] == pytest.approx(1.105e-3, rel=2e-3)
    assert g["d_h_m"] == pytest.approx(g["channel_m"])
    assert g["a_eq_m"] == pytest.approx(0.5 * g["channel_m"])
    assert g["S_open_m2"] == pytest.approx(np.pi * 0.110 ** 2 / 4.0 * 0.757)
    assert g["end_corr_m"] == pytest.approx(2.0 * 0.85 * g["a_eq_m"])


def test_geometry_validation():
    cat = dict(stock_preset()["exhaust"]["cat"])
    bad = dict(cat, cell_density_cpsi=0.0)
    with pytest.raises(ValueError):
        monolith.monolith_geometry(bad)
    bad = dict(cat, open_area_ratio=0.5)
    with pytest.raises(ValueError):
        monolith.monolith_geometry(bad)
    bad = dict(cat, wall_mm=2.0)
    with pytest.raises(ValueError):
        monolith.monolith_geometry(bad)
    p = stock_preset()
    p["exhaust"]["cat"]["L"] = 200.0       # cannot hold two 120 mm bricks
    with pytest.raises(ValueError, match="cannot hold"):
        build_network(p, op_for(p), mode="sym")


def test_bessel_series_matches_literature_limit():
    # Small-x (Poiseuille) and large-x (boundary-layer) limits of F(x) both
    # give a passive, slowing channel; in between, the exact series solution
    # must stay finite (the series is truncated where the JS mirror truncates).
    f = np.array([10.0, 100.0, 1000.0, 4000.0, 8000.0, 20000.0])
    w = 2.0 * np.pi * f
    for a in (0.2e-3, 0.5525e-3, 1.0e-3):
        k, z, rho, c, nu = monolith.narrow_channel(f, 900.0, a)
        assert np.all(np.isfinite(k)) and np.all(np.isfinite(z))
        assert np.all(-np.imag(k) > 0.0)
        assert np.all(z.real > 0.0)
        # phase speed is positive and below the inviscid sound speed; at
        # kHz+ it approaches c (boundary layer is thin compared with a)
        cph = w / np.real(k)
        assert np.all(cph < c) and np.all(cph > 0.0)
        assert cph[-1] > 0.8 * c
        # attenuation rises with frequency and stays sub-wide-tube at high f
        assert np.all(np.diff(-np.imag(k)) > 0.0)


def test_brick_matrix_reciprocal_and_passive():
    from dataclasses import replace
    p = stock_preset()
    op = op_for(p, rpm=6000.0, load=1.0)
    net, *_ = build_network(p, op, mode="sym")
    bricks = [e for e in net.edges if e.kind == "monolith"]
    assert len(bricks) == 2
    assert [e.label for e in bricks] == ["cat_brick0", "cat_brick1"]
    f = np.array([100.0, 150.0, 400.0, 1000.0, 4000.0, 8000.0])
    for e in bricks:
        M = monolith.monolith_matrix(replace(e, mdot=0.0), f)
        assert np.allclose(M[:, 0, 0], M[:, 1, 1], rtol=0, atol=1e-12)
        det = M[:, 0, 0] * M[:, 1, 1] - M[:, 0, 1] * M[:, 1, 0]
        assert np.allclose(det, 1.0, rtol=1e-10, atol=1e-10)
        # matched anechoic termination at zero flow: brick transmission
        # is 1/(A + B/Z0) and must not exceed 1 (passive brick)
        mg = monolith.monolith_geometry(e.Z_params)
        T = 0.5 * (float(e.T_in) + float(e.T_out))
        _, z, _, _, _ = monolith.narrow_channel(f, T, mg["a_eq_m"])
        Z0 = z / mg["S_open_m2"]
        trans = 1.0 / (M[:, 0, 0] + M[:, 0, 1] / Z0)
        assert np.all(np.abs(trans) < 1.0)
        # face contraction/end correction makes B non-zero at every frequency
        assert np.all(np.abs(M[:, 0, 1]) > 0.0)
        # with the WOT mean flow the matrix is convected (non-reciprocal
        # determinant exp(j (kp-km) L)), but it stays finite and non-singular
        Mf = monolith.monolith_matrix(e, f)
        detf = Mf[:, 0, 0] * Mf[:, 1, 1] - Mf[:, 0, 1] * Mf[:, 1, 0]
        assert np.all(np.isfinite(Mf)) and np.all(np.abs(detf) > 0.0)
        assert np.all(np.abs(detf) <= 1.0 + 1e-9)


def test_field_endpoints():
    p = stock_preset()
    net, *_ = build_network(p, op_for(p), mode="sym")
    e = [x for x in net.edges if x.kind == "monolith"][0]
    f = np.array([150.0, 400.0, 1000.0])
    p_a = np.array([[1.0 + 0.2j], [2.0 - 0.1j], [0.5 + 0.4j]])
    p_b = np.array([[0.4 - 0.3j], [1.1 + 0.2j], [0.2 - 0.1j]])
    p0, _ = monolith.monolith_field(e, f, 0.0, p_a, p_b)
    p1, _ = monolith.monolith_field(e, f, 1.0, p_a, p_b)
    assert np.allclose(p0, p_a, rtol=1e-10, atol=1e-10)
    assert np.allclose(p1, p_b, rtol=1e-10, atol=1e-10)


def test_no_fitted_loss_in_monolith_path():
    p0 = stock_preset()
    eng = sweep.engine_from_dict(p0["engine"])
    pc = json.loads(json.dumps(p0))
    pc["exhaust"]["cat"]["loss_a"] = 0.0
    pc["exhaust"]["cat"]["loss_p"] = 0.0
    pd = json.loads(json.dumps(p0))
    pd["exhaust"]["cat"]["loss_a"] = 99.0
    pd["exhaust"]["cat"]["loss_p"] = 2.0
    for q in (p0, pc, pd):
        assert q["exhaust"]["cat"]["model"] == "monolith"
    A0 = sweep._frame_transfer(p0, eng, 6000.0, 1.0, 12, {})
    Ac = sweep._frame_transfer(pc, eng, 6000.0, 1.0, 12, {})
    Ad = sweep._frame_transfer(pd, eng, 6000.0, 1.0, 12, {})
    assert np.allclose(A0, Ac, rtol=1e-12, atol=1e-12)
    assert np.allclose(A0, Ad, rtol=1e-12, atol=1e-12)


def test_lossy_pipe_fallback_reproduces_anchor():
    p = stock_preset()
    p["exhaust"]["cat"]["model"] = "lossy_pipe"
    eng = sweep.engine_from_dict(p["engine"])
    s, d = levels(p, eng, 870.0, 0.0)
    assert abs(s - 80.01) < 0.02 and abs(d - 63.68) < 0.02
    net, *_ = build_network(p, op_for(p), mode="sym")
    cats = [e for e in net.edges if e.label == "cat"]
    assert len(cats) == 1 and cats[0].kind == "duct"
    assert cats[0].length == pytest.approx(0.260)


def test_all_e46_presets_use_the_same_monolith_geometry():
    base = monolith.monolith_geometry(stock_preset()["exhaust"]["cat"])
    for fn in sorted(os.listdir(DATA)):
        if not (fn.startswith("e46m3_") and fn.endswith(".json")):
            continue
        with open(os.path.join(DATA, fn)) as fh:
            p = json.load(fh)
        cat = p["exhaust"]["cat"]
        if cat.get("enabled", True) is False:
            continue
        # shipped default is the fitted lossy pipe; the brick parameters are
        # identical in every preset so switching model="monolith" is uniform
        assert cat.get("model") in ("monolith", "lossy_pipe"), fn
        assert monolith.monolith_geometry(cat) == base, fn


def test_td_grid_uses_open_area_and_channel_attenuation():
    from exhaustsim import td
    p = stock_preset()
    op = op_for(p)
    cfg = td.TDConfig(dx=0.01, dx_dia=0.002, cfl=0.45)
    g = td.build_td_grid(p, op, cfg, full=True)
    # Two bricks' worth of TD cells must be present with the channel-open area
    # and the narrow-channel attenuation (no fitted loss_a).
    mg = monolith.monolith_geometry(p["exhaust"]["cat"])
    labels = np.array([str(x) for x in g.cell_label])
    sel = np.array([lab.startswith("cat_brick") for lab in labels])
    assert sel.any()
    assert np.allclose(g.A[sel], mg["S_open_m2"], rtol=1e-6)
    assert np.all(g.r_pack[sel] > 0.0)
    assert np.all(g.r_wall[sel] == 0.0)
    assert np.all(np.isfinite(g.r_lin[sel]))

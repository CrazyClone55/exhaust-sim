"""Tests for the parallel intake tract (exhaustsim.intake)."""
from __future__ import annotations

import math

import numpy as np
import pytest

from exhaustsim import intake, sweep
from exhaustsim import physics as ph
from exhaustsim.geometry import OpPoint
from exhaustsim.source import bank_source


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def _intake_preset(preset, **over):
    import copy
    p = copy.deepcopy(preset)
    p.setdefault("sim", {})["intake"] = dict({"on": True}, **over)
    return p


def _op_from_src(src, rpm=6000.0, load=1.0):
    return OpPoint(rpm=rpm, load=load, mdot_bank=src["mdot_bank"], T_port=src["T_port"])


def _rms(x):
    return float(np.sqrt(np.sum(np.abs(x[1:]) ** 2)))


# ---------------------------------------------------------------------------
# throttle plate
# ---------------------------------------------------------------------------
def test_throttle_open_area_table():
    """Doc §4.3 values for a = 8/50 = 0.16, phi0 = 5 deg."""
    phi = np.array([10.0, 15.0, 20.0, 30.0, 45.0, 60.0])
    ref = np.array([0.030, 0.049, 0.076, 0.151, 0.315, 0.533])
    got = intake.throttle_open_area_frac(phi, closed_deg=5.0, a=0.16)
    assert got.shape == phi.shape
    # the doc quotes the table to 3 decimals (0.0297 vs 0.030 at 10 deg is a
    # 0.9 % relative difference), so compare at that resolution
    assert np.allclose(got, ref, atol=6e-4, rtol=0.0)


def test_throttle_open_area_no_nan_up_to_90():
    phi = np.linspace(0.0, 90.0, 181)
    got = intake.throttle_open_area_frac(phi, a=0.16)
    assert np.all(np.isfinite(got))
    assert np.all((got >= 0.0) & (got <= 1.0))
    assert np.all(np.diff(got) >= -1e-12)          # monotone non-decreasing
    # the raw geometry law keeps a small shaft leakage gap at/below the 5 deg
    # stop (0.014 at 0 deg), it is not forced to zero
    assert got[0] < 0.02
    assert float(intake.throttle_open_area_frac(90.0, a=0.16)) == 1.0


def test_throttle_angle_inverse_round_trip():
    for frac in (0.03, 0.049, 0.076, 0.151, 0.315, 0.533):
        ang = intake.throttle_angle_for_open_frac(frac, closed_deg=5.0, a=0.16)
        back = intake.throttle_open_area_frac(ang, closed_deg=5.0, a=0.16)
        assert back == pytest.approx(frac, abs=2e-4)
        assert 5.0 <= ang <= 90.0


def test_throttle_R_ac_formula_and_monotonic():
    bore, cd, mdot = 0.05, 0.64, 0.05
    A_bore = math.pi * bore ** 2 / 4.0
    loads = np.array([0.02, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0])
    R = np.array([intake.throttle_R_ac(l, mdot, bore=bore, cd=cd) for l in loads])
    assert np.all(np.isfinite(R)) and np.all(R > 0)
    assert np.all(np.diff(R) < 0)                   # decreasing with load
    # hand check at load = 0.5 (open area fraction = 0.5)
    zeta = (1.0 / (cd * 0.5)) ** 2 - 1.0
    assert R[4] == pytest.approx(0.5 * zeta * mdot / A_bore ** 2)
    # at load = 1 the plate is fully open (Cd loss only): finite and positive
    zeta1 = (1.0 / cd) ** 2 - 1.0
    assert R[-1] == pytest.approx(0.5 * zeta1 * mdot / A_bore ** 2)
    assert 1e3 < R[-1] < 1e5          # ~9.3e3 Pa s/m^3 at 0.05 kg/s


# ---------------------------------------------------------------------------
# configuration / network build
# ---------------------------------------------------------------------------
def test_intake_cfg_defaults_and_override(preset):
    cfg = intake.intake_cfg({"sim": {}})
    for k, v in intake.DEFAULTS.items():
        assert cfg[k] == v
    assert cfg["on"] is False
    cfg2 = intake.intake_cfg({"sim": {"intake": {"on": True, "airbox_volume_l": 6.0}}})
    assert cfg2["on"] is True and cfg2["airbox_volume_l"] == 6.0
    assert cfg2["snorkel_len"] == 0.30


def test_build_intake_topology_shunt_and_tail(preset):
    p = _intake_preset(preset)
    op = OpPoint(rpm=3000.0, load=1.0, mdot_bank=0.05, T_port=900.0)
    m = intake.build_intake(p, op, eng=None)
    labels = [e.label for e in m.edges]
    assert labels == ["trumpet", "throttle", "runner", "snorkel"]
    # chain valve -> throttle -> runner_in -> airbox -> mouth
    assert m.edges[0].a == "valve" and m.edges[0].b == "throttle"
    assert m.edges[1].a == "throttle" and m.edges[1].b == "runner_in"
    assert m.edges[1].length == 0.0 and m.edges[1].R_ac > 0
    assert m.edges[2].a == "runner_in" and m.edges[2].b == "airbox"
    assert m.edges[3].a == "airbox" and m.edges[3].b == "mouth"
    assert m.shunt_node_name == "airbox" and m.mouth_node == "mouth"
    assert m.src_node == "valve"
    T = 298.0
    c = float(ph.c_sound(T, 1.40))
    rho = float(ph.density(ph.P_ATM, T))
    assert m.meta["c"] == pytest.approx(c)
    assert m.shunt_C == pytest.approx(10e-3 / (rho * c * c))
    # ducts all at intake temperature / ambient pressure
    for e in m.edges:
        assert e.T_in == pytest.approx(T) and e.T_out == pytest.approx(T)
    # tail geometry from cfg dist=1.5, z_mouth=0.6, cos_dir=0.6, mic height 0.35
    t = m.tail
    assert t["diam"] == pytest.approx(0.07)
    assert t["r2"] == pytest.approx(math.sqrt(1.5 ** 2 + (0.6 + 0.35) ** 2))
    assert t["cos_g"] == pytest.approx((0.6 + 0.35) / t["r2"])
    assert t["cos_d1"] == pytest.approx(0.6) and t["cos_d2"] == pytest.approx(0.6)
    assert t["r"] == pytest.approx(math.sqrt(1.5 ** 2 + (0.6 - 0.35) ** 2))


def test_mdot_total_scaling_from_op(preset):
    p = _intake_preset(preset)
    eng = sweep.engine_from_dict(p["engine"])
    op = OpPoint(mdot_bank=0.05, load=1.0)
    m = intake.build_intake(p, op, eng=eng)
    expect = 0.05 * eng.n_cyl / len(eng.bank_a) / eng.fuel_ratio
    assert m.meta["mdot_total"] == pytest.approx(expect)
    m2 = intake.build_intake(p, op, eng=None)
    assert m2.meta["mdot_total"] == pytest.approx(0.10)
    # zero flow must not make the throttle edge singular
    m0 = intake.build_intake(p, OpPoint(mdot_bank=0.0, load=1.0), eng=eng)
    assert m0.edges[1].R_ac > 0


# ---------------------------------------------------------------------------
# Helmholtz resonance
# ---------------------------------------------------------------------------
def test_helmholtz_resonance_peak_and_model(preset):
    """Peak of |p_mouth| near doc's 56.5 Hz for V=10 L, 0.30 m / 70 mm snorkel.

    The doc value (56.5 Hz) uses both-end flanged end corrections (L + 1.7a);
    this model only carries the mouth-side unflanged end correction supplied by
    the radiation admittance (0.6133a), so its own closed form is ~60.3 Hz.
    The damped pressure peak sits at ~57 Hz, i.e. between the two.
    """
    p = _intake_preset(preset)
    op = OpPoint(rpm=6000.0, load=1.0, mdot_bank=0.0, T_port=300.0)  # quiescent
    f = np.arange(40.0, 80.0, 0.05)
    G, meta = intake.intake_transfer(p, op, f, eng=None)
    model = meta["model"]
    sol = intake.solve_intake(model, f)
    im = model.nodes.index(model.mouth_node)
    f_peak = float(f[np.argmax(np.abs(sol["P"][:, im]))])
    assert abs(f_peak - 56.5) / 56.5 < 0.05          # doc §4.1 anchor
    assert abs(f_peak - meta["f_helmholtz"]) / meta["f_helmholtz"] < 0.08
    assert abs(meta["f_helmholtz"] / 56.5 - 1.0) < 0.10
    # mass-flow free: G must also peak at the same frequency
    assert abs(float(f[np.argmax(np.abs(G))]) - f_peak) < 1.0


def test_airbox_volume_lowers_helmholtz(preset):
    peaks, closed = [], []
    for V in (6.0, 8.0, 10.0, 12.0):
        p = _intake_preset(preset, airbox_volume_l=V)
        op = OpPoint(mdot_bank=0.0, load=1.0, T_port=300.0)
        f = np.arange(40.0, 120.0, 0.1)
        G, meta = intake.intake_transfer(p, op, f, eng=None)
        closed.append(meta["f_helmholtz"])
        peaks.append(float(f[np.argmax(np.abs(G))]))
    assert np.all(np.diff(closed) < 0)
    assert np.all(np.diff(peaks) < 0)
    # closed form scales as 1/sqrt(V): 10 L -> 60.26 Hz, 6 L -> 77.8 Hz
    assert closed[2] == pytest.approx(60.26, rel=1e-2)
    assert closed[0] == pytest.approx(closed[2] * math.sqrt(10.0 / 6.0), rel=1e-6)


# ---------------------------------------------------------------------------
# transfer / pressure
# ---------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stock_6000(preset):
    p = _intake_preset(preset)
    eng = sweep.engine_from_dict(p["engine"])
    src = bank_source(eng, 6000.0, 1.0)
    op = _op_from_src(src)
    return p, eng, src, op


def test_transfer_stock_6000_wot(stock_6000):
    p, eng, src, op = stock_6000
    f = np.geomspace(100.0, 3000.0, 1200)
    G, meta = intake.intake_transfer(p, op, f, eng=eng)
    assert G.shape == f.shape and np.iscomplexobj(G)
    assert np.all(np.isfinite(G))
    assert np.all(np.abs(G) > 0.0)
    # 100 Hz .. 3 kHz: no band where the response collapses to nothing
    assert np.min(np.abs(G)) > 0.05
    assert np.max(np.abs(G)) > 10.0
    # smooth (median step on a 0.28 % log grid; the runner resonance at ~234 Hz
    # is narrow and must not be used as a smoothness measure)
    dlog = np.abs(np.diff(np.log(np.abs(G))))
    assert np.median(dlog) < 0.05
    assert np.percentile(dlog, 90) < 0.5
    # metadata
    # exterior.tail_factor is applied when exhaustsim.exterior exists; the
    # flag only records which path was taken (the module may land separately)
    assert isinstance(meta["exterior"], bool)
    assert meta["f_helmholtz"] == pytest.approx(60.26, rel=1e-2)
    assert meta["mdot_total"] > 0.15                 # ~0.21 kg/s at 6000 WOT
    assert meta["R_ac"] > 0.0


def test_pressure_inline6_harmonics(stock_6000):
    """Inline-6 on one airbox: summed source has period 120 deg -> n = 6, 12, ...

    (SA + SB with equal per-cylinder amplitudes: even multiples of 3 survive,
    odd multiples of 3 cancel because bank B is 120 deg from bank A.)
    """
    p, eng, src, op = stock_6000
    out = intake.intake_pressure(p, eng, 6000.0, 1.0, 36, src=src, op=op)
    assert out.shape == (37,)
    assert out[0] == 0.0
    mx = np.max(np.abs(out))
    assert mx > 0.1
    keep = [n for n in range(1, 37) if n % 6 == 0]
    drop = [n for n in range(1, 37) if n % 6 != 0]
    assert np.all(np.abs(out[keep]) > 1e-4 * mx)
    assert np.all(np.abs(out[drop]) < 1e-9 * mx)


def test_pressure_load_attenuation(stock_6000):
    p, eng, src, op = stock_6000
    p1 = intake.intake_pressure(p, eng, 6000.0, 1.0, 36, src=src, op=op)
    p2 = intake.intake_pressure(p, eng, 6000.0, 0.2, 36)
    db = 20.0 * math.log10(_rms(p2) / _rms(p1))
    assert db < -5.0


def test_gain_db_shift(preset, stock_6000):
    p, eng, src, op = stock_6000
    g0 = intake.intake_pressure(p, eng, 6000.0, 1.0, 24, src=src, op=op)
    p6 = _intake_preset(preset, gain_db=6.0)
    g6 = intake.intake_pressure(p6, eng, 6000.0, 1.0, 24, src=src, op=op)
    ratio = np.abs(g6[1:]) / np.abs(g0[1:])
    assert np.allclose(ratio, 10.0 ** (6.0 / 20.0), rtol=1e-9)


def test_off_returns_zeros(preset, stock_6000):
    p_off = _intake_preset(preset, on=False)
    eng = stock_6000[1]
    out = intake.intake_pressure(p_off, eng, 6000.0, 1.0, 12)
    assert out.shape == (13,) and np.all(out == 0.0)
    # build_intake still works with on=False (the flag is a caller-side gate)
    m = intake.build_intake(p_off, OpPoint(mdot_bank=0.05), eng=eng)
    assert len(m.edges) == 4


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------
def test_intake_report(preset):
    rep = intake.intake_report(preset)
    for k in ("f_helmholtz", "f_quarter_runner", "throttle_table", "tail"):
        assert k in rep
    assert rep["f_helmholtz"] > 50.0 and rep["f_helmholtz"] < 70.0
    assert 200.0 < rep["f_quarter_runner"] < 350.0
    tab = rep["throttle_table"]
    assert len(tab) >= 4
    for row in tab:
        assert set(row) == {"load", "open_frac", "angle_deg", "R_ac"}
        assert 0.0 < row["open_frac"] <= 1.0
        assert 5.0 <= row["angle_deg"] <= 90.0
        assert row["R_ac"] > 0.0
    # R_ac falls as the throttle opens, angle rises
    assert np.all(np.diff([r["R_ac"] for r in tab]) < 0)
    assert np.all(np.diff([r["angle_deg"] for r in tab]) > 0)
    assert rep["tail"]["diam"] == pytest.approx(0.07)

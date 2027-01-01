"""EngineLab Upgrade 1: the 0-D finite cylinder chamber (exhaustsim.cylinder0d).

Fast unit guards for the physical laws and the numerics of
``source_model="cylinder0d"`` (the shipped default source):

  * isentropic valve flow: choked plateau vs the analytic critical pressure
    ratio ``(2/(gamma+1))**(gamma/(gamma-1))`` and the subcritical branch;
  * closed-period compression/expansion is isentropic (``P V^gamma`` const);
  * mass and energy close over a cycle / over the valve event;
  * ``p_evo`` ordering: idle below the port pressure (no blowdown, reversion),
    WOT far above it (blowdown present);
  * the residual-burned-gas carry-over fixed point converges to the same state
    from either seed;
  * the output pulse is grid-converged at 749.3 rpm in ``dphi`` and in the
    substep limit ``ETA_CFL``.

Constant tags used in the docstrings: [measured] preset/measured data,
[estimated] derived or chosen here, [literature] standard IC-engine value,
[fitted] calibrated to a named measured anchor.
"""
import copy
import json
import math
import pathlib

import numpy as np
import pytest

from exhaustsim import cylinder0d as c0
from exhaustsim import physics as ph
from exhaustsim.sweep import engine_from_dict

ROOT = pathlib.Path(__file__).resolve().parents[1]
STOCK = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())


def _eng(**kw):
    e = engine_from_dict(copy.deepcopy(STOCK["engine"]))
    for k, v in kw.items():
        setattr(e, k, v)
    return e


def _crit_psi(gamma):
    """Analytic choked flow function sqrt(gamma)*(2/(gamma+1))^((gamma+1)/(2(gamma-1)))."""
    return math.sqrt(gamma) * (2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))


def _cycle_harm(mdot, phi, dphi, n):
    """|U_n| of a pulse sampled on its own event grid (2/N normalisation)."""
    return abs(2.0 * np.sum(mdot * np.exp(-2j * np.pi * n * phi / 720.0)) * dphi / 720.0)


# ---------------------------------------------------------------------------
# 1. valve flow: analytic limits
# ---------------------------------------------------------------------------
def test_critical_pressure_ratio_and_choked_plateau():
    """Choked flow at and below ``(2/(gamma+1))**(gamma/(gamma-1))`` [analytic],
    with the analytic choked value ``A p_up/sqrt(R T) psi_ch``."""
    gamma = float(ph.GAMMA)                      # [measured] preset gamma
    rc = c0.critical_ratio(gamma)
    assert rc == pytest.approx((2.0 / (gamma + 1.0)) ** (gamma / (gamma - 1.0)), rel=1e-12)
    assert rc == pytest.approx(0.5369, abs=1e-3)   # gamma = 1.35

    p_up, T, A = 4.0e5, 1050.0, 5.0e-4
    m_ch = c0.orifice_mdot(p_up, T, rc * p_up * 0.5, A, gamma)
    ref = A * p_up / math.sqrt(ph.R_AIR * T) * _crit_psi(gamma)
    assert m_ch == pytest.approx(ref, rel=1e-12)
    # plateau: any lower downstream pressure gives the same (choked) flow
    for f in (0.9, 0.6, 0.1):
        assert c0.orifice_mdot(p_up, T, rc * p_up * f, A, gamma) == pytest.approx(ref, rel=1e-9)


def test_subcritical_branch_is_monotone_and_continuous_at_choke():
    """Above the critical ratio the subcritical branch rises monotonically to
    zero at ``p_dn = p_up`` and joins the choked plateau at ``rc``."""
    gamma = float(ph.GAMMA)                      # [measured] preset gamma
    rc = c0.critical_ratio(gamma)
    p_up, T, A = 2.0e5, 900.0, 3.0e-4
    rs = np.linspace(rc, 1.0 - 1e-6, 40)
    m = np.array([c0.orifice_mdot(p_up, T, r * p_up, A, gamma) for r in rs])
    assert np.all(np.diff(m) < 0.0)
    assert m[-1] < 1.0e-2 * m[0]
    edge_hi = c0.orifice_mdot(p_up, T, rc * (1.0 + 1e-9) * p_up, A, gamma)
    edge_lo = c0.orifice_mdot(p_up, T, rc * (1.0 - 1e-9) * p_up, A, gamma)
    assert edge_hi == pytest.approx(edge_lo, rel=1e-6)


# ---------------------------------------------------------------------------
# 2. closed phase: P V^gamma = const
# ---------------------------------------------------------------------------
def test_closed_phase_is_isentropic(monkeypatch):
    """With the heat release switched off ([fitted] ETA_COMB / [literature]
    LHV) the IVC -> EVO period is a closed isentropic compression+expansion:
    ``p_evo/p_ivc = (V_ivc/V_evo)^gamma`` and ``T_evo/T_ivc =
    (V_ivc/V_evo)^(gamma-1)``.  RK2 on N_COMPRESS_DEG = 2 deg [estimated]
    holds this to 1e-3."""
    e = _eng()
    gamma = float(e.gamma)
    base = c0.cylinder_cycle(e, 3000.0, 1.0)
    q_ref = base["m_fuel_soc"] * c0.LHV_J_PER_KG * c0.ETA_COMB
    monkeypatch.setattr(c0, "LHV_J_PER_KG", 0.0)
    r = c0.cylinder_cycle(e, 3000.0, 1.0)
    vr = c0.cyl_vol(e, c0.THETA_IVC_DEG) / c0.cyl_vol(e, r["phi_o"])
    assert r["p_evo"] / r["p_ivc"] == pytest.approx(vr ** gamma, rel=1e-3)
    assert r["T_evo"] / r["T_ivc"] == pytest.approx(vr ** (gamma - 1.0), rel=1e-3)
    # combustion (default LHV, [literature] 43 MJ/kg) does put heat back in
    assert base["T_evo"] > 1.15 * r["T_evo"]
    assert base["q_tot"] == pytest.approx(q_ref, rel=1e-12)


# ---------------------------------------------------------------------------
# 3. mass / energy closure
# ---------------------------------------------------------------------------
def test_mass_closes_over_the_cycle():
    """The converged cycle moves exactly the induced fresh charge: the residual
    is the same at IVC and EVC, so ``mass_cycle == m_fresh`` (1e-3), and the
    species split is the stoichiometric [measured] fuel_ratio charge."""
    for rpm, load in ((870.0, 0.0), (3000.0, 1.0)):
        e = _eng()
        r = c0.cylinder_cycle(e, rpm, load)
        assert r["mass_cycle"] == pytest.approx(r["m_fresh"], rel=1e-3)
        assert r["m_fuel_soc"] == pytest.approx(r["m_fresh"] * (1.0 - 1.0 / e.fuel_ratio), rel=1e-12)
        assert 0.0 < r["m_res"] < r["m_trap"]
        assert 0.01 < r["x_res"] < 0.45
        assert r["m_trap"] == pytest.approx(r["m_fresh"] + r["m_res"], rel=1e-3)


def test_energy_closes_over_the_valve_event():
    """First law over EVO -> EVC:  dU = -W + H_in - H_out (no wall term by
    default; ``woschni=False``).  The residual is the energy leak of the
    pressure-limited exchange clamp (eta_CFL = 0.04 [estimated] keeps it below
    1 % of the enthalpy that leaves the cylinder)."""
    g = float(ph.GAMMA)                          # [measured] preset gamma
    cv = ph.R_AIR / (g - 1.0)
    cp = g * cv
    for rpm, load in ((870.0, 0.0), (3000.0, 1.0)):
        e = _eng()
        r = c0.cylinder_cycle(e, rpm, load)
        phi, dphi = r["phi"], r["dphi"]
        dt = math.radians(dphi) / (rpm * 2.0 * math.pi / 60.0)
        V = c0.cyl_vol(e, phi)
        W = float(np.sum(0.5 * (r["p_cyl"][:-1] + r["p_cyl"][1:]) * np.diff(V)))
        H_out = float(np.sum(r["mdot_out"][1:] * cp * r["T_cyl"][1:]) * dt)
        H_in = float(np.sum(r["mdot_in"][1:] * cp * r["T_port"]) * dt)
        dU = r["m_res"] * cv * r["T_evc"] - r["m_evo"] * cv * r["T_evo"]
        resid = dU + W - H_in + H_out
        assert abs(resid) < 0.01 * H_out, f"{rpm:.0f}/{load}: {resid:.2f} J of {H_out:.1f} J"


# ---------------------------------------------------------------------------
# 4. p_evo ordering: idle below the port, WOT blowdown
# ---------------------------------------------------------------------------
def test_p_evo_ordering_idle_reversion_vs_wot_blowdown():
    """Idle 870/0: the throttled charge lands below the port pressure at EVO
    (``p_evo < p_port`` = [measured] ambient + back pressure), so there is no
    blowdown and the event starts with reversion into the cylinder
    (``mdot < 0``).  WOT 3000/1: the cylinder is 4x the port pressure and the
    pulse opens with a blowdown spike an order of magnitude above the
    displacement flow."""
    e = _eng()
    idle = c0.cylinder_cycle(e, 870.0, 0.0)
    wot = c0.cylinder_cycle(e, 3000.0, 1.0)
    assert idle["p_port"] == pytest.approx(ph.P_ATM + e.p_back_bar * 1e5 * 0.0, rel=1e-12)
    assert idle["p_evo"] < idle["p_port"], "idle must not blow down"
    assert idle["p_evo"] > 0.6 * idle["p_port"]
    assert float(np.min(idle["mdot"])) < 0.0, "idle event must show reversion"
    assert wot["p_evo"] > 3.0 * wot["p_port"]
    assert float(np.max(wot["mdot"])) > 1e-3
    assert float(np.max(wot["mdot"])) > 3.0 * float(np.mean(wot["mdot"]))


# ---------------------------------------------------------------------------
# 5. residual carry-over fixed point
# ---------------------------------------------------------------------------
def test_residual_carry_over_converges_to_a_steady_state():
    """The (m_res, T_res) map contracts (|lambda| ~ 0.6), so the converged
    state is independent of the seed [estimated] and the iterate history is a
    geometric contraction."""
    e = _eng()
    a = c0.cylinder_cycle(e, 870.0, 0.0, return_hist=True)
    b = c0.cylinder_cycle(e, 870.0, 0.0, res_seed=(2.0e-4, 900.0))
    assert a["x_res"] == pytest.approx(b["x_res"], rel=1e-3)
    assert a["T_evo"] == pytest.approx(b["T_evo"], rel=1e-3)
    h = np.array(a["hist"])
    steps = np.abs(np.diff(h[:, 0]))
    assert steps[0] > 0.0
    assert steps[-1] < 0.05 * steps[0], f"residual iteration not contracting: {steps}"
    assert a["n_iter"] <= c0.N_CYCLE_MAX


# ---------------------------------------------------------------------------
# 6. grid convergence of the pulse (dphi and the substep limit)
# ---------------------------------------------------------------------------
def test_pulse_is_grid_converged_at_low_rpm(monkeypatch):
    """749.3 rpm / 1.0: |U6| and |U12| of the source pulse move < 0.2 dB
    between dphi 0.25 and 0.02 deg, and < 0.1 dB when the substep limit
    ETA_CFL [estimated] is tightened 4x (0.04 -> 0.01).  S7.9: the legacy
    placeholder pulse moved 3.6 dB / 6 dB on the same pair."""
    e = _eng()
    out = {}
    for dp in (0.25, 0.02):
        r = c0.cylinder_cycle(e, 749.3, 1.0, dphi=dp)
        out[dp] = (r, _cycle_harm(r["mdot"], r["phi"], r["dphi"], 6),
                   _cycle_harm(r["mdot"], r["phi"], r["dphi"], 12))
    a, b = out[0.25], out[0.02]
    assert b[0]["p_evo"] == pytest.approx(a[0]["p_evo"], rel=1e-3)
    assert b[0]["x_res"] == pytest.approx(a[0]["x_res"], rel=2e-2)
    d6 = abs(20.0 * np.log10(b[1] / a[1]))
    d12 = abs(20.0 * np.log10(b[2] / a[2]))
    assert d6 < 0.2 and d12 < 0.2, f"dphi 0.25 vs 0.02: |U6| {d6:.3f} |U12| {d12:.3f} dB"
    monkeypatch.setattr(c0, "ETA_CFL", 0.01)
    c = c0.cylinder_cycle(e, 749.3, 1.0, dphi=0.25)
    assert abs(20.0 * np.log10(_cycle_harm(c["mdot"], c["phi"], c["dphi"], 6) / a[1])) < 0.1
    assert c["p_evo"] == pytest.approx(a[0]["p_evo"], rel=1e-3)

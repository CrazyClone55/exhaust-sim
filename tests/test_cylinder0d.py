"""EngineLab Upgrade 1: the 0-D finite cylinder chamber (exhaustsim.cylinder0d).

Fast unit guards for the physical laws and the numerics of
``source_model="cylinder0d"`` (the shipped default source):

  * isentropic valve flow: choked plateau vs the analytic critical pressure
    ratio ``(2/(gamma+1))**(gamma/(gamma-1))`` and the subcritical branch;
  * closed-period compression/expansion is isentropic (``P V^gamma`` const);
  * mass and energy close over a cycle / over the valve event;
  * the load law: throttle-solved charge mass (Willans-line manifold pressure,
    closed-throttle area at idle), residual-gas dilution of the combustion
    efficiency, overrun fuel cut (load 0 above idle = a motoring gas pump);
  * ``p_evo`` ordering over load: motoring (no combustion) far below the port,
    idle mildly above it, WOT 4-5x above it (blowdown present);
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
    # q_tot carries the converged dilution efficiency eta(x_res) of this cycle
    q_ref = base["m_fuel_soc"] * c0.LHV_J_PER_KG * base["eta"]
    monkeypatch.setattr(c0, "LHV_J_PER_KG", 0.0)
    r = c0.cylinder_cycle(e, 3000.0, 1.0)
    vr = c0.cyl_vol(e, c0.THETA_IVC_DEG) / c0.cyl_vol(e, r["phi_o"])
    assert r["p_evo"] / r["p_ivc"] == pytest.approx(vr ** gamma, rel=1e-3)
    assert r["T_evo"] / r["T_ivc"] == pytest.approx(vr ** (gamma - 1.0), rel=1e-3)
    # combustion (default LHV, [literature] 43 MJ/kg) does put heat back in
    assert base["T_evo"] > 1.15 * r["T_evo"]
    assert base["q_tot"] == pytest.approx(q_ref, rel=1e-12)
    # eta is evaluated on the iterate's X_res, the reported x_res is the
    # converged one (RES_TOL 2e-4 of m_fresh), so they agree to ~1e-4
    assert base["eta"] == pytest.approx(
        c0.ETA_COMB * (1.0 - c0.ETA_DILUTION_A * base["x_res"]), rel=1e-3)
    assert base["eta"] < c0.ETA_COMB, "dilution must cost efficiency at WOT 3000"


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
    """EVO pressure ordering over the load axis.

    * Overrun 5925/0 (fuel cut): a *motoring* gas pump -- no heat release, the
      gas is expanded from the IVC state, so ``p_evo`` is 0.15 bar, far *below*
      the [measured] 1.013 bar port, and the event is dominated by reversion
      (choked inflow through the open exhaust valve).
    * Idle 870/0: a closed-throttle *fired* cycle with a large residual
      fraction; the burnt gas is diluted (eta 0.31 of ETA_COMB), so ``p_evo``
      is 1.10 bar = 1.08x the port -- a mild blowdown, not the 4x of WOT.
    * WOT 3000/1: 3.8x the port pressure, blowdown spike 4x the mean flow."""
    e = _eng()
    over = c0.cylinder_cycle(e, 5925.0, 0.0)
    idle = c0.cylinder_cycle(e, 870.0, 0.0)
    wot = c0.cylinder_cycle(e, 3000.0, 1.0)
    assert idle["p_port"] == pytest.approx(ph.P_ATM + e.p_back_bar * 1e5 * 0.0, rel=1e-12)
    assert over["p_port"] == pytest.approx(ph.P_ATM, rel=1e-12)
    assert over["p_evo"] < 0.5 * over["p_port"], "a motoring pump cannot blow down"
    assert idle["p_evo"] > idle["p_port"], "idle is fired: mild blowdown"
    assert idle["p_evo"] < 1.3 * idle["p_port"]
    assert float(np.min(idle["mdot"])) < 0.0, "idle event must show reversion"
    assert wot["p_evo"] > 3.0 * wot["p_port"]
    assert over["p_evo"] < idle["p_evo"] < wot["p_evo"]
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
    # p_evo to 2e-3: the residual fixed point (RES_TOL 2e-4 of m_fresh) is the
    # only dphi-dependent state, and the dilution law maps x_res into eta and
    # hence into T_evo / p_evo (measured here: x_res 0.0932 vs 0.0917 ->
    # d(eta)/eta 1.7e-3 -> d(p_evo)/p_evo 1.2e-3).
    assert b[0]["p_evo"] == pytest.approx(a[0]["p_evo"], rel=2e-3)
    # x_res is the most dphi-sensitive state: 1.7e-2 on the static ve_curve charge,
    # 2.5e-2 on the lumped intake (m_air is fixed by the intake event, m_res moves
    # with the closed-phase grid); measured 0.07945 vs 0.07745 here.
    assert b[0]["x_res"] == pytest.approx(a[0]["x_res"], rel=3e-2)
    d6 = abs(20.0 * np.log10(b[1] / a[1]))
    d12 = abs(20.0 * np.log10(b[2] / a[2]))
    assert d6 < 0.2 and d12 < 0.2, f"dphi 0.25 vs 0.02: |U6| {d6:.3f} |U12| {d12:.3f} dB"
    monkeypatch.setattr(c0, "ETA_CFL", 0.01)
    c = c0.cylinder_cycle(e, 749.3, 1.0, dphi=0.25)
    assert abs(20.0 * np.log10(_cycle_harm(c["mdot"], c["phi"], c["dphi"], 6) / a[1])) < 0.1
    # same residual-fixed-point sensitivity: the substep tightening shifts the
    # converged X_res by ~2e-4 (rel) and hence p_evo by ~2e-3
    assert c["p_evo"] == pytest.approx(a[0]["p_evo"], rel=3e-3)


# ---------------------------------------------------------------------------
# 7. the load law: throttle / charge mass, residual dilution, overrun fuel cut
# ---------------------------------------------------------------------------
def test_throttle_is_wide_open_at_wot_and_closed_at_idle():
    """The fresh charge is the throttle-solved intake air mass, not a load
    blend: ``x*S = A*psi(x)`` with the manifold ratio ``x`` from the
    Willans-line BMEP demand (``x_dem = (load*BMEP_wot + p_atm)/(BMEP_wot +
    p_atm)``, [literature] / [measured] torque_nm) and the area floored at the
    closed-throttle idle area ``IDLE_OPEN_GAIN * idle_load_floor * S_idle``
    ([fitted] 1.63 to the measured 0.35 bar idle manifold).

    Assertions: at WOT the throttle is wide open (``x_man == 1``) at every
    rpm above the idle area; at 870 rpm / load 0 it sits at the closed-stop
    value and is a closed-throttle charge (x_man < 0.45); ``m_air`` grows
    monotonically with load; idle ``m_fresh`` is a small fraction of WOT.

    Run on ``intake_model="static"`` (the steady x*S = A*psi(x) charge law this
    test documents); the preset default is the static measured charge, the
    lumped intake tract of Upgrade 2 is opt-in and checked at the end and in
    ``tests/test_intake.py``."""
    e = _eng(intake_model="static")
    for rpm in (3000.0, 6000.0, 8000.0):
        r = c0.cylinder_cycle(e, rpm, 1.0)
        assert r["x_man"] == pytest.approx(1.0, abs=1e-9), rpm
    idle = c0.cylinder_cycle(e, 870.0, 0.0)
    assert 0.2 < idle["x_man"] < 0.45, idle["x_man"]
    # the demand area at load 0 is below the closed-throttle floor: the stop,
    # not the Willans line, sets the idle manifold ratio
    assert idle["x_man"] > 1.2 * idle["x_man_dem"]
    assert idle["m_fresh"] < 0.35 * c0.cylinder_cycle(e, 6000.0, 1.0)["m_fresh"]
    assert idle["m_air"] == pytest.approx(idle["m_fresh"] / e.fuel_ratio, rel=1e-9)
    prev = -1.0
    for ld in (0.15, 0.25, 0.5, 0.75, 1.0):
        r = c0.cylinder_cycle(e, 6000.0, ld)
        assert r["x_man"] > prev, (ld, r["x_man"])
        prev = r["x_man"]
    # closed-throttle area is below the bore area and the idle point uses it
    a_idle = c0.idle_throttle_area(e)
    a_bore = c0.THR_CD * 3.141592653589793 * c0.THR_BORE_M ** 2 / 4.0
    assert 0.0 < a_idle < a_bore
    # lumped intake (opt-in since Upgrade 2 slice 2, engine.intake.model): the
    # throttle is still wide open at WOT, but the charge is the integrated valve
    # event - x_man = m_air/(rho*Vd) lands just under 1 (0.9994 at 3000,
    # 0.9966 at 6000, 0.9944 at 8000)
    el = _eng(intake_model="lumped")
    for rpm in (3000.0, 8000.0):
        r = c0.cylinder_cycle(el, rpm, 1.0)
        assert 0.99 < r["x_man"] <= 1.0, (rpm, r["x_man"])
    r0 = c0.cylinder_cycle(el, 870.0, 0.0)
    assert 0.2 < r0["x_man"] < 0.45
    assert r0["m_fresh"] < 0.35 * c0.cylinder_cycle(el, 6000.0, 1.0)["m_fresh"]


def test_overrun_is_a_motoring_gas_pump(monkeypatch):
    """Overrun fuel cut: load <= FUEL_CUT_LOAD above FUEL_CUT_RPM_FRAC*idle_rpm
    -> the injector is cut, ``eta == 0``, ``q_tot == 0``: no combustion heat
    release, the piston drags the charge through the ports.  The cycle still
    pumps mass (``mass_cycle > 0``, a strong positive outflow spike), EVO
    pressure is 0.15-0.19 bar (no blowdown), T_evo is near the expanded-gas
    value.  At 870 rpm / load 0 the engine is *idling*, not coasting: the cut
    is inactive and the cycle fires."""
    e = _eng()
    fired = c0.cylinder_cycle(e, 870.0, 0.0)
    assert fired["fuel_cut"] is False and fired["q_tot"] > 0.0
    for rpm in (3000.0, 5925.0, 8000.0):
        r = c0.cylinder_cycle(e, rpm, 0.0)
        assert r["fuel_cut"] is True
        assert r["eta"] == 0.0
        assert r["q_tot"] == 0.0
        assert r["m_fuel_soc"] == 0.0
        assert r["m_fresh"] == pytest.approx(r["m_air"], rel=1e-12)
        assert r["mass_cycle"] > 1e-5 and r["mass_cycle"] == pytest.approx(r["m_fresh"], rel=1e-3)
        assert float(np.max(r["mdot_out"])) > 1e-3, "still pumps through the port"
        assert r["p_evo"] < 0.5 * r["p_port"]
        assert r["T_evo"] < 1.6 * e.T_intake, r["T_evo"]
    # the same rpm at a load above the cut fires
    assert c0.overrun_fuel_cut(e, 8000.0, 0.0) is True
    assert c0.overrun_fuel_cut(e, 8000.0, c0.FUEL_CUT_LOAD * 2.0) is False
    assert c0.overrun_fuel_cut(e, e.idle_rpm * 1.1, 0.0) is False


def test_combustion_efficiency_falls_monotonically_with_residual_dilution(monkeypatch):
    """Dilution law ``eta = eta0 (1 - a X_res)`` [literature] linear SI form
    with a=1 [literature] and eta0 = 0.3934 [fitted] (anchored so that 6000 rpm
    WOT, X_res 0.034, keeps T_evo 1150 K); ``eta == 0`` at X_res >= 0.55
    [literature] (EGR/swirl limit) and for the fuel cut; lean/rich outside
    phi 0.5-1.8 [literature] is also zero."""
    fr = 1.08
    assert c0.combustion_efficiency(0.0, fr) == pytest.approx(c0.ETA_COMB, rel=1e-12)
    etas = [c0.combustion_efficiency(x, fr) for x in np.linspace(0.0, 0.5, 26)]
    assert all(b < a for a, b in zip(etas, etas[1:])), "not strictly decreasing"
    assert etas[0] - etas[-1] > 0.15 * c0.ETA_COMB
    assert c0.combustion_efficiency(c0.X_RES_LIMIT, fr) == 0.0
    assert c0.combustion_efficiency(0.6, fr) == 0.0
    assert c0.combustion_efficiency(0.05, fr, fuel_cut=True) == 0.0
    assert c0.combustion_efficiency(0.05, 1.0) == 0.0          # phi = 0, lean limit
    assert c0.combustion_efficiency(0.05, 1.20) == 0.0         # phi 2.9, rich limit
    # the cycle uses it: a diluted (idle-like) charge burns less per kg fuel
    e = _eng()
    idle = c0.cylinder_cycle(e, 870.0, 0.0)
    assert idle["x_res"] > 0.12
    # eta is evaluated on the iterate's X_res, the reported x_res is one
    # residual-map step later (RES_TOL 2e-4 of m_fresh) -> agreement to 1e-4
    assert idle["eta"] == pytest.approx(c0.combustion_efficiency(idle["x_res"], e.fuel_ratio), rel=1e-3)
    assert idle["eta"] < 0.9 * c0.ETA_COMB
    # with the dilution switched off the same cycle releases more heat and
    # reaches a higher EVO pressure
    q_dil, p_dil = idle["q_tot"], idle["p_evo"]
    monkeypatch.setattr(c0, "ETA_DILUTION_A", 0.0)
    plain = c0.cylinder_cycle(e, 870.0, 0.0)
    assert plain["eta"] == pytest.approx(c0.ETA_COMB, rel=1e-12)
    assert plain["q_tot"] > 1.15 * q_dil
    assert plain["p_evo"] > p_dil


def test_charge_and_evo_pressure_rise_monotonically_with_load():
    """Monotone load map at fixed rpm: x_man, air charge, EVO pressure and EVO
    temperature all rise with load; the overrun point is the bottom of the
    ordering and the charge is still a closed-throttle charge below the idle
    area floor.  Also: idle charge < WOT charge and idle residual fraction >
    WOT residual fraction (the closed-throttle cycle traps the burnt gas)."""
    e = _eng()
    for rpm in (6000.0, 8000.0):
        rows = [c0.cylinder_cycle(e, rpm, ld) for ld in (0.0, 0.25, 0.5, 0.75, 1.0)]
        for k in ("m_air", "m_fresh", "p_evo", "T_evo", "x_res"):
            vals = [r[k] for r in rows]
            if k == "x_res":
                assert all(b < a for a, b in zip(vals, vals[1:])), (rpm, k, vals)
            else:
                assert all(b > a for a, b in zip(vals, vals[1:])), (rpm, k, vals)
        assert rows[0]["p_evo"] < 0.25 * rows[-1]["p_evo"], "motoring far below WOT"
    idle = c0.cylinder_cycle(e, 870.0, 0.0)
    wot = c0.cylinder_cycle(e, 6000.0, 1.0)
    assert idle["m_fresh"] < wot["m_fresh"]
    assert idle["x_res"] > 3.0 * wot["x_res"]
    assert idle["p_evo"] < wot["p_evo"]

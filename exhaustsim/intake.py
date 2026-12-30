"""Parallel intake tract: airbox compliance, snorkel, runner, throttle, mouth.

A small standalone 1-D network (same element set as the exhaust: ``Edge`` plus one
shunt compliance at the airbox node) solved directly here.  It is deliberately NOT
assembled through :func:`exhaustsim.network.compute_response` because the intake
needs an extra shunt admittance (the airbox volume) at a node; the assembly below
replicates ``compute_response`` exactly otherwise: ``Y`` is the sum of
``edge_admittance`` blocks (with the off-diagonal sign convention of the edge
matrix, i.e. subtraction at (a,b)/(b,a) as produced by ``edge_admittance``), the
mouth node gets the unflanged radiation admittance, and the far field is

    fac = 1j*w*rho/(4*pi) * Yrad * exp(-1j*k*r)/r                 [Pa per m^3/s]

Topology (doc ``docs/research/branch3_exterior_intake.md`` §4.1, §5.4)::

    valve (source) --trumpet--> throttle --[throttle plate, length 0, R_ac]-->
    runner_in --runner--> airbox (shunt C = V/(rho c^2)) --snorkel--> mouth
    (radiation admittance)

All ducts are at the intake air temperature (``T_intake_K`` from the preset
engine block, else ``physics.T_AMB``), pressure ``P_ATM``, ``gamma`` from the
intake config (default 1.40, i.e. fresh air, not the 1.35 hot-exhaust default).

Mean flow: ``geometry.OpPoint`` exposes ``mdot_bank`` (exhaust gas in one bank),
not a total air flow, so the total engine air mass flow is rebuilt from it as
``mdot_bank * n_cyl / len(bank_a) / fuel_ratio`` (with ``eng`` given) or
``mdot_bank * 2`` without an engine; that total is what the runner and snorkel
edges carry.  See the module notes in ``intake_transfer``'s ``meta``.

Harmonic indexing: the source spectrum ``U_single[n]`` of ``source.bank_source``
is indexed on the 720 deg cycle, ``n = 1 -> rpm/120 Hz`` (same as ``sweep``).
``intake_pressure`` therefore uses ``f_cycle = rpm/120``, so the returned array
index ``n`` is the cycle harmonic (n = 3 and n = 6 for the 3rd/6th firing order of
an inline-6).  The task brief's ``f_cycle = rpm/60 * n_cyl/2`` would be the
*firing* frequency and would put the cycle-indexed ``U_single[n]`` a factor
``n_cyl/2`` too high in frequency; ``rpm/120`` is what keeps frequency and
amplitude index consistent (it is also what sweep._frame_transfer_single uses).
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np

from . import physics as ph
from .network import Edge, edge_admittance

# end-correction coefficient of the unflanged open end: Z_rad ~ i*0.6133*ka
# (physics.radiation_impedance_norm), i.e. L_eff = L + 0.6133*a.
_RAD_END_C = 0.6133

DEFAULTS = {
    "on": False,
    "gain_db": 0.0,
    "load_exp": 1.0,
    "airbox_volume_l": 10.0,
    "snorkel_len": 0.30,
    "snorkel_diam": 0.07,
    "runner_len": 0.30,
    "runner_diam": 0.05,
    "trumpet_len": 0.06,
    "throttle_bore": 0.05,
    "throttle_shaft": 0.008,
    "throttle_closed_deg": 5.0,
    "cd": 0.64,
    "mouth_diam": 0.07,
    "gamma": 1.40,
    "dist": 1.5,
    "z_mouth": 0.6,
    "cos_dir": 0.6,
    "zeta_flow": 1.0,        # duct mean-flow loss coefficient (turbulent, linearised)
    "zeta_filter": 2.0,      # airbox filter element loss coefficient (snorkel)
}


# ---------------------------------------------------------------------------
# Throttle plate (§4.3)
# ---------------------------------------------------------------------------
def throttle_open_area_frac(phi_deg, closed_deg=5.0, a=0.16):
    """Geometric open area fraction A(phi)/A_bore of a butterfly throttle.

    Doc §4.3 (US 6,591,667 eq. 13 / Heywood)::

        A/A_bore = 1 - cos(phi)/cos(phi0)
                   + (2/pi) * [ a*arcsin(a*cos(phi0)/cos(phi))
                                - a*sqrt(1-a^2) + arcsin(a) ]

    ``phi_deg`` is the angle from closed, ``closed_deg`` = phi0, ``a = d_shaft/
    D_bore``.  The arcsin argument is clamped to [-1, 1] (it exceeds 1 near 90
    deg and would return NaN) and the result is clipped to [0, 1] (the raw
    formula overshoots 1 beyond ~70 deg for a = 0.16; the bore cannot be more
    than fully open).  Accepts scalars or ndarrays.
    """
    phi = np.asarray(phi_deg, float)
    c = np.cos(np.radians(phi))
    c0 = np.cos(np.radians(float(closed_deg)))
    arg = np.clip(a * c0 / np.maximum(c, 1e-12), -1.0, 1.0)
    frac = (1.0 - c / c0
            + (2.0 / np.pi) * (a * np.arcsin(arg) - a * np.sqrt(1.0 - a * a)
                               + np.arcsin(np.clip(a, -1.0, 1.0))))
    frac = np.clip(frac, 0.0, 1.0)
    return frac if frac.ndim else float(frac)


def throttle_angle_for_open_frac(frac, closed_deg=5.0, a=0.16):
    """Inverse of :func:`throttle_open_area_frac` by bisection on [closed, 90]."""
    target = float(frac)
    if target <= 0.0:
        return float(closed_deg)
    lo, hi = float(closed_deg), 90.0
    if throttle_open_area_frac(hi, closed_deg, a) <= target:
        return hi
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if throttle_open_area_frac(mid, closed_deg, a) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def throttle_R_ac(load, mdot, bore=0.05, shaft=0.008, closed_deg=5.0, cd=0.64):
    """Linearised series resistance [Pa s/m^3] of the throttle plate.

    Open area fraction follows the load (``clip(load, 0.02, 1.0)``), then
    ``A = A_bore*frac``, ``zeta = max((A_bore/(cd*A))**2 - 1, 0)`` and
    ``R_ac = 0.5*zeta*mdot/A_bore**2`` (the 0.5 factor matches
    ``geometry._res_ac``'s convention ``K*mdot/S^2``).  ``bore``, ``shaft`` and
    ``closed_deg`` are part of the signature for callers that parameterise the
    plate; only ``bore`` enters the resistance, because the open fraction is
    prescribed directly by the load.
    """
    frac = float(np.clip(load, 0.02, 1.0))
    A_bore = np.pi * float(bore) ** 2 / 4.0
    A = A_bore * frac
    zeta = max((A_bore / (float(cd) * A)) ** 2 - 1.0, 0.0)
    return 0.5 * zeta * max(float(mdot), 0.0) / (A_bore ** 2)


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
def flow_resistance(mdot, diam, zeta=1.0):
    """Mean-flow (turbulent) series acoustic resistance of a duct [Pa s/m^3].

    Quasi-steady orifice loss ``dp = zeta * 0.5*rho*u*|u|`` linearised about
    the mean flow: ``R = 0.5*zeta*mdot/S**2`` (rho cancels via ``u=mdot/(rho*S)``).
    Same convention as :func:`throttle_R_ac` and ``geometry._res_ac``.  This is
    what damps the intake resonances (Helmholtz, runner quarter-wave): a purely
    convective mean flow shifts the poles but dissipates nothing.
    """
    S = np.pi * float(diam) ** 2 / 4.0
    return 0.5 * float(zeta) * abs(float(mdot)) / (S * S)


def intake_cfg(params):
    """Defaults merged with ``params['sim']['intake']``."""
    cfg = dict(DEFAULTS)
    blk = (params or {}).get("sim", {}).get("intake", {}) if params else {}
    if isinstance(blk, dict):
        cfg.update(blk)
    cfg["on"] = bool(cfg.get("on", False))
    return cfg


def intake_temperature(params):
    """Intake air temperature: preset ``T_intake_K`` if present, else T_AMB."""
    params = params or {}
    for val in ((params.get("engine", {}) or {}).get("T_intake_K"),
                (params.get("sim", {}) or {}).get("T_intake_K"),
                params.get("T_intake_K")):
        if val is not None:
            return float(val)
    return float(ph.T_AMB)


def _mdot_total(op, eng=None):
    """Total engine intake air mass flow from OpPoint.mdot_bank.

    OpPoint carries the exhaust gas mass flow of ONE bank.  Scale to all
    cylinders and remove the fuel mass (``eng.fuel_ratio``) when the engine is
    given; without an engine assume two banks and no fuel correction.
    """
    mb = float(getattr(op, "mdot_bank", 0.0) or 0.0)
    if mb <= 0.0:
        return 0.0
    if eng is not None:
        n_cyl = int(getattr(eng, "n_cyl", 6))
        nb = max(len(getattr(eng, "bank_a", ()) or ()), 1)
        fr = float(getattr(eng, "fuel_ratio", 1.0) or 1.0)
        return mb * n_cyl / nb / max(fr, 1e-6)
    return mb * 2.0


def _geometry_dict(params):
    return ((params or {}).get("sim", {}) or {}).get("mic", {}) or {}


def _tail(cfg, params):
    """Observer geometry for the intake mouth (mirrors geometry.build_network)."""
    h_mic = float(_geometry_dict(params).get("height", 0.35))
    d = float(cfg["dist"])
    z = float(cfg["z_mouth"])
    r = float(np.sqrt(d * d + (z - h_mic) ** 2))
    r2 = float(np.sqrt(d * d + (z + h_mic) ** 2))
    cos_g = float((z + h_mic) / r2)
    cos_dir = float(cfg["cos_dir"])
    return {"r": r, "r2": r2, "cos_g": cos_g, "cos_d1": cos_dir, "cos_d2": cos_dir,
            "diam": float(cfg["mouth_diam"]), "z": z}


def helmholtz_frequency(cfg, c):
    """Closed-form Helmholtz frequency of the box + snorkel in this model.

    ``f_H = c/(2pi) * sqrt(S_snorkel / (V * L_eff))`` with ``L_eff =
    snorkel_len + 0.6133*a_mouth``: the single end correction is the one the
    unflanged radiation impedance supplies at the mouth.  The box side has no
    junction end correction in the network (the compliance is an ideal shunt),
    so the box-end 0.85a of doc §4.1 is absent here.
    """
    S = np.pi * float(cfg["snorkel_diam"]) ** 2 / 4.0
    V = float(cfg["airbox_volume_l"]) * 1e-3
    Leff = float(cfg["snorkel_len"]) + _RAD_END_C * 0.5 * float(cfg["mouth_diam"])
    return float(c / (2.0 * np.pi) * np.sqrt(S / (V * Leff)))


def quarter_wave_runner(cfg, c):
    """Open-ended quarter-wave of the runner, L_eff = runner_len + 0.6133*a."""
    Leff = float(cfg["runner_len"]) + _RAD_END_C * 0.5 * float(cfg["runner_diam"])
    return float(c / (4.0 * Leff))


# ---------------------------------------------------------------------------
# Network model
# ---------------------------------------------------------------------------
@dataclass
class IntakeModel:
    edges: list
    nodes: list
    shunt_node_name: str
    shunt_C: float
    mouth_node: str
    src_node: str
    tail: dict
    meta: dict = field(default_factory=dict)


def build_intake(params, op, eng=None):
    """Build the intake network (edges + node list + shunt compliance + tail).

    Returns an :class:`IntakeModel`.  ``meta`` carries f_helmholtz,
    f_quarter_runner, throttle open fraction / angle / R_ac, mdot_total, T/c/rho
    and the geometry used.
    """
    cfg = intake_cfg(params)
    gamma = float(cfg.get("gamma", 1.40))
    T = intake_temperature(params)
    c = float(ph.c_sound(T, gamma))
    p_amb = float(ph.P_ATM)
    rho = float(ph.density(p_amb, T))
    V = float(cfg["airbox_volume_l"]) * 1e-3
    shunt_C = V / (rho * c * c)

    mdot_total = _mdot_total(op, eng)

    load = float(getattr(op, "load", 1.0))
    open_frac = float(np.clip(load, 0.02, 1.0))
    bore = float(cfg["throttle_bore"])
    shaft = float(cfg["throttle_shaft"])
    a_shaft = shaft / max(bore, 1e-9)
    closed = float(cfg["throttle_closed_deg"])
    R_ac = throttle_R_ac(load, mdot_total, bore=bore, shaft=shaft,
                         closed_deg=closed, cd=float(cfg.get("cd", 0.64)))
    if R_ac <= 0.0:
        # zero flow: the plate is acoustically transparent.  A zero-length Edge
        # with R_ac = 0 has a singular admittance (t12 = 0), so use a very small
        # resistance (Y = 1 Pa s/m^3 against ~1e5 characteristic impedances).
        R_ac = 1.0

    kw = dict(T_in=T, T_out=T, loss_a=0.0)
    zf = float(cfg.get("zeta_flow", 0.5))
    zflt = float(cfg.get("zeta_filter", 2.0))
    d_run = float(cfg["runner_diam"])
    d_snk = float(cfg["snorkel_diam"])
    edges = [
        Edge(a="valve", b="throttle", length=float(cfg["trumpet_len"]),
             diam=d_run, mdot=mdot_total, nseg=2, label="trumpet",
             R_ser=flow_resistance(mdot_total, d_run, zf), **kw),
        Edge(a="throttle", b="runner_in", length=0.0, diam=bore,
             mdot=mdot_total, R_ac=R_ac, nseg=1, label="throttle", **kw),
        Edge(a="runner_in", b="airbox", length=float(cfg["runner_len"]),
             diam=d_run, mdot=mdot_total, nseg=4, label="runner",
             R_ser=flow_resistance(mdot_total, d_run, zf), **kw),
        Edge(a="airbox", b="mouth", length=float(cfg["snorkel_len"]),
             diam=d_snk, mdot=mdot_total, nseg=4, label="snorkel",
             R_ser=flow_resistance(mdot_total, d_snk, zf + zflt), **kw),
    ]
    nodes = ["valve", "throttle", "runner_in", "airbox", "mouth"]
    tail = _tail(cfg, params)
    meta = {
        "f_helmholtz": helmholtz_frequency(cfg, c),
        "f_quarter_runner": quarter_wave_runner(cfg, c),
        "throttle_open_frac": open_frac,
        "throttle_angle_deg": throttle_angle_for_open_frac(open_frac, closed, a_shaft),
        "R_ac": float(R_ac),
        "mdot_total": float(mdot_total),
        "mdot_bank": float(getattr(op, "mdot_bank", 0.0) or 0.0),
        "T_intake": T,
        "c": c,
        "rho": rho,
        "gamma": gamma,
        "airbox_volume_m3": V,
        "shunt_C": shunt_C,
        "load": load,
        "tail": tail,
        "airbox_end_corr": 0.0,
    }
    return IntakeModel(edges=edges, nodes=nodes, shunt_node_name="airbox",
                       shunt_C=shunt_C, mouth_node="mouth", src_node="valve",
                       tail=tail, meta=meta)


def solve_intake(model, freqs, params=None):
    """Solve the intake network for unit volume velocity at the valve node.

    Assembly is ``compute_response``'s: ``Y`` = sum of ``edge_admittance`` blocks
    (off-diagonals as the edge matrix returns them), plus ``Yrad`` at the mouth
    node, plus the airbox shunt ``i*w*C``.

    Returns dict with
      P     : (nf, nn) complex node pressures [Pa per m^3/s]
      nodes : node name list
      Yrad  : (nf,) mouth radiation admittance [m^3/s/Pa]
      fac   : (nf,) far-field factor 1j*w*rho/(4pi)*Yrad*exp(-ikr)/r
      c, rho, k
    """
    f = np.asarray(freqs, float)
    nf = f.size
    meta = model.meta
    c = meta["c"]
    rho = meta["rho"]
    gamma = meta["gamma"]
    p_amb = float(ph.P_ATM)
    nodes = list(model.nodes)
    idx = {n: i for i, n in enumerate(nodes)}
    nn = len(nodes)
    w = 2.0 * np.pi * f
    k = w / c

    Y = np.zeros((nf, nn, nn), complex)
    for e in model.edges:
        ia, ib = idx[e.a], idx[e.b]
        Ye = edge_admittance(e, f, p_amb, gamma)
        Y[:, ia, ia] += Ye[:, 0, 0]
        Y[:, ia, ib] += Ye[:, 0, 1]
        Y[:, ib, ia] += Ye[:, 1, 0]
        Y[:, ib, ib] += Ye[:, 1, 1]

    # airbox shunt compliance: Y_box = i*w*V/(rho c^2)
    iab = idx[model.shunt_node_name]
    Y[:, iab, iab] += 1j * w * model.shunt_C

    # radiating mouth, exactly as compute_response does for a tail
    im = idx[model.mouth_node]
    d_mouth = float(model.tail["diam"])
    S = np.pi * d_mouth ** 2 / 4.0
    R, X = ph.radiation_impedance_norm(f, d_mouth, c)
    Yrad = (S / (rho * c)) / (R + 1j * X)
    Y[:, im, im] += Yrad

    B = np.zeros((nf, nn), complex)
    B[:, idx[model.src_node]] = 1.0
    P = np.linalg.solve(Y, B[:, :, None])[:, :, 0]

    r = float(model.tail["r"])
    fac = 1j * w * rho / (4.0 * np.pi) * Yrad * np.exp(-1j * k * r) / r
    return {"P": P, "nodes": nodes, "Yrad": Yrad, "fac": fac,
            "c": c, "rho": rho, "k": k, "w": w}


def intake_transfer(params, op, freqs, eng=None):
    """Far-field intake mic pressure per unit volume velocity at the valve.

    Returns (G, meta): ``G`` complex (nf,) [Pa per m^3/s at the observer],
    ``meta`` the build metadata plus the numbers of this solve.  The far-field
    factor is ``1j*w*rho/(4pi)*Yrad*exp(-ikr)/r`` (free field); when
    :mod:`exhaustsim.exterior` provides ``tail_factor`` the mouth field is
    multiplied by it (ground reflection + directivity), free field otherwise.
    """
    f = np.asarray(freqs, float)
    model = build_intake(params, op, eng=eng)
    sol = solve_intake(model, f, params)
    G = sol["P"][:, model.nodes.index(model.mouth_node)] * sol["fac"]

    try:
        from .exterior import tail_factor
    except ImportError:
        tail_factor = None
    meta = dict(model.meta)
    if tail_factor is not None:
        G = G * tail_factor(f, model.tail, (params or {}).get("sim", {}),
                            c_amb=sol["c"])
        meta["exterior"] = True
    else:
        meta["exterior"] = False
    meta["tail"] = model.tail
    meta["freqs"] = f
    meta["model"] = model
    return G, meta


# ---------------------------------------------------------------------------
# Harmonic pressure at the mic
# ---------------------------------------------------------------------------
def intake_pressure(params, eng, rpm, load, n_max, src=None, op=None):
    """Mic harmonic pressure amplitudes [Pa peak] of the intake, index 0 = 0.

    ``out[n] = G(f_n) * U_int[n]`` with
      f_n     = n * rpm/120                   (cycle harmonics, see module doc)
      U_int   = U_single[n] * rho_ratio * (SA[n] + SB[n])
                * load**load_exp * 10**(gain_db/20)
    ``SA``/``SB`` are the bank phasor sums of sweep._frame_transfer_single, so
    ``SA + SB`` sums all six cylinders of the inline-6 on one common airbox.
    ``rho_ratio = rho(p_port, T_port) / rho(P_ATM, T_intake)`` uses the source's
    own port temperature/backpressure (``src['T_port']``, ``src['p_port']``).
    """
    from .geometry import OpPoint, cooling_length
    from .source import bank_source

    cfg = intake_cfg(params)
    n_max = int(n_max)
    out = np.zeros(n_max + 1, complex)
    if not cfg.get("on", False):
        return out
    rpm = float(rpm)
    load = float(load)
    sim = (params or {}).get("sim", {}) or {}
    if src is None:
        src = bank_source(eng, rpm, load)
    if op is None:
        T_amb = float(sim.get("T_amb_K", ph.T_AMB))
        L_cool = cooling_length(sim, src["mdot_bank"])
        op = OpPoint(rpm=rpm, load=load, mdot_bank=src["mdot_bank"],
                     T_port=src["T_port"], T_amb=T_amb, L_cool=L_cool,
                     wall_frac=float(sim.get("T_wall_frac", 0.0)))

    f_cycle = rpm / 120.0
    ns = np.arange(1, n_max + 1)
    freqs = ns * f_cycle
    G, meta = intake_transfer(params, op, freqs, eng=eng)

    U_single = np.asarray(src["U_single"], complex)
    U = np.zeros(n_max + 1, complex)
    n_avail = min(n_max, U_single.size - 1)
    U[1:n_avail + 1] = U_single[1:n_avail + 1]

    ns_f = ns.astype(float)
    tdc = np.asarray(src["tdc_deg"], float)
    tdc_b = src.get("tdc_b_deg")
    if tdc_b is None:
        tdc_b = [t + 720.0 / (2.0 * len(tdc)) for t in tdc]
    tdc_b = np.asarray(tdc_b, float)
    amp = src.get("cyl_amp")
    amp_b = src.get("cyl_amp_b", amp)
    phA = np.exp(-1j * 2 * np.pi * np.outer(ns_f, tdc) / 720.0)
    phB = np.exp(-1j * 2 * np.pi * np.outer(ns_f, tdc_b) / 720.0)
    if amp is not None:
        phA = phA * np.asarray(amp, float)[None, :]
    if amp_b is not None:
        phB = phB * np.asarray(amp_b, float)[None, :]
    w_int = phA.sum(axis=1) + phB.sum(axis=1)

    T_intake = intake_temperature(params)
    T_port = float(src.get("T_port", getattr(eng, "T_evo_wot", T_intake)))
    p_port = float(src.get("p_port", ph.P_ATM))
    rho_ratio = float(ph.density(p_port, T_port) / ph.density(ph.P_ATM, T_intake))

    scale = (rho_ratio * (load ** float(cfg["load_exp"]))
             * 10.0 ** (float(cfg["gain_db"]) / 20.0))
    out[1:] = G * U[1:] * w_int * scale
    return out


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------
def intake_report(params):
    """Summary numbers for a preset (no operating point needed)."""
    cfg = intake_cfg(params)
    gamma = float(cfg.get("gamma", 1.40))
    T = intake_temperature(params)
    c = float(ph.c_sound(T, gamma))
    rho = float(ph.density(ph.P_ATM, T))
    bore = float(cfg["throttle_bore"])
    shaft = float(cfg["throttle_shaft"])
    a_shaft = shaft / max(bore, 1e-9)
    closed = float(cfg["throttle_closed_deg"])
    table = []
    for load in (0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0):
        frac = float(np.clip(load, 0.02, 1.0))
        table.append({
            "load": load,
            "open_frac": frac,
            "angle_deg": throttle_angle_for_open_frac(frac, closed, a=a_shaft),
            "R_ac": throttle_R_ac(load, 0.05, bore=bore, shaft=shaft,
                                  closed_deg=closed, cd=float(cfg.get("cd", 0.64))),
        })
    return {
        "f_helmholtz": helmholtz_frequency(cfg, c),
        "f_quarter_runner": quarter_wave_runner(cfg, c),
        "throttle_table": table,
        "tail": _tail(cfg, params),
        "T_intake": T,
        "c": c,
        "rho": rho,
        "shunt_C": float(cfg["airbox_volume_l"]) * 1e-3 / (rho * c * c),
        "cfg": cfg,
    }

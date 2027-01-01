"""EngineLab Upgrade 3 slice 1 -- engine block / cylinder-head structural radiation.

Physics chain (all in the complex harmonic domain, ``e^{+i w t`` like the rest of
the code base):

1.  **Force** -- per cylinder, from the converged 0-D cycle of
    :mod:`exhaustsim.cylinder0d`:

        F(theta) = A_p [p_cyl(theta) - p_amb]                 (gas, [N])
                 + m_recip r omega^2 [cos theta + lam cos(2 theta)]   (inertia)

    with ``A_p = pi b^2/4``, ``r = stroke/2``, ``lam = r/l_rod`` and
    ``m_recip = m_piston + m_rod/3``.  ``p_cyl(theta)`` is rebuilt over the full
    720 deg cycle from the 0-D state: the closed phase (IVC -> EVO) is
    re-integrated isentropically plus the same Wiebe release the 0-D solve uses
    (so it is the *same* pressure trace, not a correlation), and the open phase
    (EVO -> EVC) is taken directly from ``cyc["p_cyl"]``.

2.  **Gas torque** -- the reaction torque the block sees about the crank axis is
    ``T(theta) = [p_cyl(theta) - p_amb] dV/dtheta`` (virtual work, per radian).

3.  **Modal bank** -- 16 modes of block + head + oil pan (:func:`mode_table`):
    2 rigid-body (vertical translation, roll about the crank axis), 2 vertical
    plane bending, 2 torsion about the crank axis, 4 side-wall panels, 4 head
    deck panels, 2 oil-pan panels.  Natural frequencies are computed from the
    geometry/material (slider-crank-free: plate, Euler-Bernoulli beam and
    thin-walled closed-section torsion formulas); modal masses from the mass
    that follows the shape; every constant is labelled
    [literature]/[estimated]/[measured] in the tables below.

4.  **Modal transfer** -- the same second-order resonance form as the Branch-6
    shell spec (``H = 1/(m (w_m^2 - w^2 + i eta w_m w))``, eta = 2 zeta); the
    modal force per order is the force harmonic times the firing phasor sum
    ``sum_c psi_m,c exp(-i 2 pi n tdc_c/720)``, using the *same* cylinder
    firing phases as the exhaust source (:func:`source.bank_tdc`).

5.  **Radiation** -- Branch-6 chain: surface velocity ->
    ``Pi = rho c sigma A <v^2>`` -> far field.  ``sigma(f)`` is the Maidanik
    panel law ``(f/f_c)^2`` (capped at 1 above coincidence) for the panels and
    the compact-body law ``(ka)^2/2`` for the global modes.  The mic pressure is
    ``p = sqrt(rho c Pi/(2 pi r^2))`` (half-space, 2 pi spreading, see the
    ground note) times the exterior ground-interference pattern (reusing
    :func:`exhaustsim.exterior.tail_factor`), with ``1/r`` spreading and the path
    delay ``r/c`` in ``exp(-i k r)``.

Contract: with a zero force waveform (no combustion, no inertia) every output
harmonic is exactly ``0.0`` -- the path has no un-driven oscillator.

Conventions / decisions documented in ``docs/research/enginelab_upgrade3_notes.md``:
  * the block is a compact source at the block centre, ``x_total + d_mic`` from
    the mic along the exhaust axis;
  * free-field would be 4 pi; with the road reflection on we use the half-space
    2 pi spreading and the *normalised* image pattern ``ext(f)/ext(0)`` so the
    low-frequency limit is consistent with the coherent image doubling;
  * the modal participation is normalised once (per channel) so that the
    uncorrelated sum of the modal responses reproduces the structure's
    driving-point mass law (see :func:`participation_scale`);
  * the path is additive on the synthesised mic pressure, in the same complex
    harmonic domain as the exhaust and intake terms (phase-coherent).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from . import physics as ph
from .source import EngineParams, bank_tdc

P_REF = 2.0e-5
C_AIR = 343.0                              # exterior.C_AIR (20 C ambient)
RHO_AIR = float(ph.density(ph.P_ATM, ph.T_AMB))

# ---------------------------------------------------------------------------
# Material properties -- [literature]
# ---------------------------------------------------------------------------
# The S54B32 block is cast iron (BMW S54 training material: "the S54 engine
# block is cast iron in order to absorb the high forces"; bare block ~48 kg),
# the cylinder head is a single aluminium casting.
CAST_IRON = {"E": 100.0e9, "rho": 7150.0, "nu": 0.26}      # GJL-250 / G3000 class
ALUMINIUM = {"E": 70.0e9, "rho": 2680.0, "nu": 0.33}       # AlSi7Mg (A356-T6)
STEEL = {"E": 210.0e9, "rho": 7850.0, "nu": 0.30}          # deep-drawn oil pan

# ---------------------------------------------------------------------------
# Defaults.  Every number is a documented material / geometry property, never a
# level fit.  Tags: [lit] literature, [est] estimated from geometry/typical
# engines of this size.
# ---------------------------------------------------------------------------
DEFAULTS = {
    "on": True,                 # Upgrade 3 slice 1 is ON by default
    # reciprocating mass [est]: 87 mm forged piston, titanium-free I6 rod
    "piston_kg": 0.30,
    "rod_kg": 0.55,
    "rod_recip_frac": 1.0 / 3.0,
    # structure masses [lit]/[est]
    "block_kg": 48.0,           # [lit] S54B32 bare cast-iron block ~48 kg
    "head_kg": 25.0,            # [est] head casting + valvetrain
    "pan_kg": 3.5,              # [est] 1.5 mm steel sump + oil film
    "block_wall_m": 0.006,      # [est] cast-iron water-jacket wall
    "head_plate_m": 0.010,      # [est] aluminium deck plate
    "pan_m": 0.0015,            # [est] steel sump wall
    "wall_height_m": 0.20,      # [est] block side-wall height
    "block_width_m": 0.22,      # [est] block/head width
    "pan_bays": 3,              # [est] sump divided into bays
    # modal damping ratios (1-3 % band, Ex. spec) [est]
    "zeta_global": 0.02,
    "zeta_side": 0.03,
    "zeta_head": 0.02,
    "zeta_pan": 0.05,
    # observer geometry [est]
    "z_block_m": 0.45,          # crank-line height above the road
    "mic_c_air": 343.0,
    # driving-point mass fraction [est]: the mass that follows one bore
    "dp_mass_frac": 0.5,
}

# How far a mode's shape extends over the rest of the structure (used for the
# modal mass): the shape is defined on its own surface patch; the structure it
# is bolted to follows with the mass-weighted factor below.  [est]
_FAMILY_MASS_FACTOR = {"rigid": 1.0, "bend": 1.0, "tors": 1.0,
                       "side": 1.0, "head": 1.0, "pan": 1.0}

IVC_DEG = 588.0                 # = cylinder0d.THETA_IVC_DEG (compression start)


@dataclass
class MechConfig:
    """Resolved mechanics configuration (defaults overlaid with sim['mech_nvh'])."""

    values: dict = field(default_factory=dict)

    def get(self, key):
        return self.values.get(key, DEFAULTS.get(key))

    @property
    def on(self):
        return bool(self.get("on"))

    @property
    def m_recip(self):
        return float(self.get("piston_kg")) + float(self.get("rod_kg")) * float(self.get("rod_recip_frac"))


def config_from_params(params) -> MechConfig:
    sim = (params or {}).get("sim", {}) or {}
    raw = sim.get("mech_nvh")
    vals = dict(DEFAULTS)
    if isinstance(raw, dict):
        vals.update({k: v for k, v in raw.items() if v is not None})
    return MechConfig(values=vals)


def cyc_at(pulse, b: int) -> dict:
    """One operating point out of a batched 0-D pulse dict (leading axis B).

    Used by the batched render path so the mechanics term reuses the 0-D cycle
    it already has instead of re-solving it.
    """
    out = {}
    nb = int(np.asarray(pulse["mass_cycle"]).size)
    for k, v in pulse.items():
        out[k] = v[b] if isinstance(v, np.ndarray) and v.ndim >= 1 and v.shape[0] == nb else v
    return out


# ---------------------------------------------------------------------------
# 1. Force waveform
# ---------------------------------------------------------------------------
def _vol_dvol(eng: EngineParams, th_deg):
    """Cylinder volume [m^3] and dV/dtheta [m^3/rad] (slider-crank)."""
    ap = math.pi * eng.bore * eng.bore / 4.0
    vd = ap * eng.stroke
    vc = vd / (eng.cr - 1.0)
    r = eng.stroke / 2.0
    lc = eng.rod_ratio * eng.stroke
    th = math.radians(th_deg % 360.0)
    sn = math.sin(th)
    cs = math.cos(th)
    q = math.sqrt(lc * lc - (r * sn) ** 2)
    V = vc + ap * ((r + lc) - (r * cs + q))
    ds = -r * sn - (r * r * sn * cs) / q
    return V, -ap * ds


def _linear_resample(x_src, y_src, x_dst):
    """Piecewise-linear interp of y_src(x_src) at x_dst (x_src ascending)."""
    n = x_src.size
    out = np.empty(x_dst.size)
    j = 0
    for k in range(x_dst.size):
        x = x_dst[k]
        if x <= x_src[0]:
            out[k] = y_src[0]
            continue
        if x >= x_src[n - 1]:
            out[k] = y_src[n - 1]
            continue
        while j < n - 2 and x_src[j + 1] < x:
            j += 1
        while j > 0 and x_src[j] > x:
            j -= 1
        t = (x - x_src[j]) / (x_src[j + 1] - x_src[j])
        out[k] = y_src[j] + t * (y_src[j + 1] - y_src[j])
    return out


def pressure_trace(eng: EngineParams, cyc, rpm, dphi=None):
    """720 deg in-cylinder pressure trace ``p(theta)`` [Pa], theta = 0 at TDC firing.

    Closed phase: isentropic compression from IVC (``cyc['T_ivc']``,
    ``cyc['m_trap']``) with the 0-D Wiebe release ``cyc['q_tot']`` on the same
    0.25 deg RK2 grid the 0-D solver integrates; open phase: the 0-D event trace
    ``cyc['p_cyl']`` interpolated onto the grid.

    Returns ``(theta, p, p_at_evo)``.
    """
    dphi = float(eng.dphi if dphi is None else dphi)
    N = int(round(720.0 / dphi))
    theta = np.arange(N, dtype=float) * dphi
    p = np.full(N, float(cyc["p_port"]))
    omega = max(float(rpm), 100.0) * 2.0 * math.pi / 60.0
    fac = math.degrees(omega)
    m = float(cyc["m_trap"])
    q_tot = float(cyc["q_tot"])
    phi_o = float(cyc["phi_o"])
    cv = ph.R_AIR / (eng.gamma - 1.0)

    def rhs(th, T):
        V, dV = _vol_dvol(eng, th)
        pp = m * ph.R_AIR * T / V
        qr = 0.0
        if 0.0 < th < phi_o:
            from . import cylinder0d
            qr = float(cylinder0d.wiebe_dxb_dtheta(th)) * fac
        return (-pp * dV * omega + q_tot * qr) / (m * cv)

    T = float(cyc["T_ivc"])
    h = dphi
    dt = math.radians(h) / omega

    # (a) EVC -> IVC isentropic recompression: IVC -> 720 (theta = 0)
    th = IVC_DEG
    n_a = int(round((720.0 - IVC_DEG) / h))
    for _ in range(n_a):
        k1 = rhs(th, T)
        k2 = rhs(th + 0.5 * h, T + 0.5 * dt * k1)
        T = max(T + dt * k2, 60.0)
        th += h
        p[int(round((th % 720.0) / h)) % N] = m * ph.R_AIR * T / _vol_dvol(eng, th)[0]
    # (b) compression + combustion: 0 -> EVO
    th = 0.0
    n_b = int(round(phi_o / h))
    for _ in range(n_b):
        k1 = rhs(th, T)
        k2 = rhs(th + 0.5 * h, T + 0.5 * dt * k1)
        T = max(T + dt * k2, 60.0)
        th += h
        if th <= phi_o + 1e-9:
            p[int(round((th % 720.0) / h)) % N] = m * ph.R_AIR * T / _vol_dvol(eng, th)[0]

    # (c) open phase from the 0-D event trace
    phi = np.asarray(cyc["phi"], dtype=float)
    p_ev = np.asarray(cyc["p_cyl"], dtype=float)
    sel = (theta >= phi_o - 1e-9) & (theta <= float(cyc["phi_c"]) + 1e-9)
    if np.any(sel):
        p[sel] = _linear_resample(phi, p_ev, theta[sel])
    p_evo = float(p_ev[0])
    return theta, p, p_evo


def force_cycle(eng: EngineParams, cyc, rpm, cfg: MechConfig, dphi=None):
    """Gas force, reciprocating inertia force and gas torque over the 720 deg cycle.

    Returns ``(theta, f_gas, f_inertia, t_gas)`` with forces in N and the gas
    torque about the crank axis in N*m (positive = driving the crank).
    """
    theta, p, _ = pressure_trace(eng, cyc, rpm, dphi=dphi)
    ap = math.pi * eng.bore * eng.bore / 4.0
    dp = p - ph.P_ATM
    f_gas = ap * dp
    omega = max(float(rpm), 100.0) * 2.0 * math.pi / 60.0
    r = eng.stroke / 2.0
    lam = 0.5 / max(float(eng.rod_ratio), 1e-6)
    th = np.radians(theta % 360.0)
    f_in = cfg.m_recip * r * omega * omega * (np.cos(th) + lam * np.cos(2.0 * th))
    dV = np.array([_vol_dvol(eng, t)[1] for t in theta])
    t_gas = dp * dV
    return theta, f_gas, f_in, t_gas


def _harmonics(x, n_max):
    """Complex *peak* harmonics of a 720 deg periodic trace: (2/N) sum x e^{-i 2pi n k/N}."""
    N = x.size
    F = np.fft.rfft(x) * (2.0 / N)
    n_out = min(n_max, F.size - 1)
    out = np.zeros(n_max + 1, complex)
    out[: n_out + 1] = F[: n_out + 1]
    out[0] = 0.0
    return out


# ---------------------------------------------------------------------------
# 2. Modal bank
# ---------------------------------------------------------------------------
def _beam_shapes():
    """Free-free Euler-Bernoulli mode shapes on xi = x/(L/2) in [-1, 1]."""
    betas = [4.730040745, 7.853204624, 10.99560784]
    xi = np.linspace(-1.0, 1.0, 401)
    shapes = []
    for be in betas:
        sg = (math.cosh(be) - math.cos(be)) / (math.sinh(be) - math.sin(be))
        psi = (np.cosh(be * xi) + np.cos(be * xi)
               - sg * (np.sinh(be * xi) + np.sin(be * xi)))
        psi = psi / np.max(np.abs(psi))
        shapes.append(psi)
    return xi, shapes


def _cylinder_x(eng: EngineParams):
    """Axial cylinder stations [m] along the crank axis (cyl 1 at -L/2)."""
    pitch = float(eng.stroke)          # S54 bore spacing = stroke = 91 mm [lit]
    n = int(eng.n_cyl)
    return np.array([(c - (n + 1) / 2.0) * pitch for c in range(1, n + 1)], float)


def modal_transfer(md: dict, freqs, kappa: float = 1.0) -> np.ndarray:
    """Second-order modal response per unit force harmonic on mode ``md``.

    ``q(f) = kappa / (m * (w0^2 - w^2 + i * 2*zeta*w0*w))`` -- the same form as
    the Branch-6 ``shell_vib.modal_transfer`` (structural damping, unit modal
    force).  ``|q|`` peaks at ``f = f_n`` and drops by 3 dB at ``f_n*(1 +- zeta)``.
    """
    w0 = 2.0 * math.pi * float(md["f"])
    eta = 2.0 * float(md["zeta"])
    om = 2.0 * math.pi * np.asarray(freqs, float)
    return float(kappa) / (float(md["mass"]) * (w0 * w0 - om * om + 1j * eta * w0 * om))


def _sigma_panel(f, f_c):
    """Maidanik sub-coincidence panel radiation efficiency, clipped to [1e-6, 1]."""
    f = np.asarray(f, float)
    fc = max(float(f_c), 1.0)
    return np.clip((f / fc) ** 2, 1e-6, 1.0)


def _sigma_compact(f, a_eq):
    """Compact-body (ka)^2/2 radiation efficiency, clipped to [1e-6, 1]."""
    f = np.asarray(f, float)
    ka = 2.0 * np.pi * f * a_eq / C_AIR
    return np.clip(0.5 * ka * ka, 1e-6, 1.0)


def _plate_freq(E, rho, nu, t, a, b, m, n):
    """Simply supported plate natural frequency [Hz] for mode (m, n)."""
    D = E * t ** 3 / (12.0 * (1.0 - nu ** 2))
    mu = rho * t
    return (math.pi / 2.0) * math.sqrt(D / mu) * ((m / a) ** 2 + (n / b) ** 2)


def _plate_fc(E, rho, nu, t):
    """Coincidence frequency [Hz] of a plate of thickness t."""
    D = E * t ** 3 / (12.0 * (1.0 - nu ** 2))
    mu = rho * t
    return C_AIR ** 2 / (2.0 * math.pi) * math.sqrt(mu / D)


def mode_table(eng: EngineParams, cfg: MechConfig):
    """The 16-mode block + head + pan modal bank.

    Each entry is a dict:
      name, family, driver ("force" | "torque"), f (Hz), zeta,
      mass (kg for force-driven, kg*m^2 for torque-driven),
      psi (n_cyl,)  participation shape at the cylinder stations (peak 1),
      area (m^2)    radiating area,
      sigma         "panel" (f_c set) or "compact",
      f_c (Hz), s_ratio (surface velocity per unit generalized velocity).
    """
    n_cyl = int(eng.n_cyl)
    pitch = float(eng.stroke)
    L_b = n_cyl * pitch
    H_w = float(cfg.get("wall_height_m"))
    W_b = float(cfg.get("block_width_m"))
    m_tot = float(cfg.get("block_kg")) + float(cfg.get("head_kg")) + float(cfg.get("pan_kg"))
    A_struct = 2.0 * L_b * H_w + 2.0 * L_b * W_b + 2.0 * W_b * H_w
    a_eq = math.sqrt(A_struct / (4.0 * math.pi))
    x_c = _cylinder_x(eng)
    xi = x_c / (L_b / 2.0)
    modes = []

    # --- 1-2: rigid body -------------------------------------------------
    modes.append(dict(name="rigid_tx", family="rigid", driver="force", f=0.0, zeta=0.0,
                      mass=m_tot, psi=np.ones(n_cyl), area=A_struct, sigma="compact",
                      f_c=0.0, s_ratio=1.0))
    # roll about the crank axis: polar radius of gyration from the same walls
    r_g2 = 0.5 * ((H_w / 2.0) ** 2 + (W_b / 2.0) ** 2)
    J_p = m_tot * r_g2
    r_eff = 0.5 * (H_w + W_b) / 2.0
    modes.append(dict(name="rigid_roll", family="rigid", driver="torque", f=0.0, zeta=0.0,
                      mass=J_p, psi=np.ones(n_cyl), area=A_struct, sigma="compact",
                      f_c=0.0, s_ratio=r_eff))

    # --- 3-4: vertical-plane bending of the block+head beam ---------------
    ci = CAST_IRON
    t_w = float(cfg.get("block_wall_m"))
    t_h = float(cfg.get("head_plate_m"))
    A_w = 2.0 * H_w * t_w
    A_d = W_b * t_h
    z_w, z_d = 0.0, H_w / 2.0
    zc = (A_w * z_w + A_d * z_d) / (A_w + A_d)
    I_sec = (2.0 * (t_w * H_w ** 3 / 12.0 + H_w * t_w * (z_w - zc) ** 2)
             + A_d * (z_d - zc) ** 2)
    c_b = math.sqrt(ci["E"] * I_sec / (ci["rho"] * (A_w + A_d)))     # sqrt(EI/rhoA) per unit
    betas = [4.730040745, 7.853204624]
    xi_tab, shapes = _beam_shapes()
    for k in range(2):
        f = betas[k] ** 2 * c_b / (2.0 * math.pi * L_b ** 2)
        psi_full = np.interp(xi, xi_tab, shapes[k])
        m_m = m_tot * float(np.mean(shapes[k] ** 2))
        modes.append(dict(name=f"bend_{k+1}", family="bend", driver="force", f=f,
                          zeta=float(cfg.get("zeta_global")), mass=m_m, psi=psi_full,
                          area=A_struct, sigma="compact", f_c=0.0, s_ratio=1.0))

    # --- 5-6: torsion about the crank axis ---------------------------------
    G = ci["E"] / (2.0 * (1.0 + ci["nu"]))
    Am = W_b * H_w
    J_t = 4.0 * Am ** 2 / ((2.0 * W_b + 2.0 * H_w) / t_w)            # thin-walled box
    I_len = 2.0 * ci["rho"] * t_w * H_w * (H_w / 2.0) ** 2 + ci["rho"] * t_h * W_b * (H_w / 2.0) ** 2
    c_t = math.sqrt(G * J_t / max(I_len, 1e-12))
    psi_t = np.cos(math.pi * x_c / L_b)
    psi_t2 = np.cos(2.0 * math.pi * x_c / L_b)
    for k, psi_k in enumerate((psi_t, psi_t2)):
        f = (k + 1) * c_t / (2.0 * L_b)
        modes.append(dict(name=f"tors_{k+1}", family="tors", driver="torque", f=f,
                          zeta=float(cfg.get("zeta_global")), mass=J_p * 0.5, psi=psi_k,
                          area=A_struct, sigma="compact", f_c=0.0,
                          s_ratio=r_eff * math.sqrt(0.5)))

    # --- 7-10: block side-wall panels (cast iron, both walls) --------------
    for (m, n) in ((1, 1), (2, 1), (3, 1), (1, 2)):
        f = _plate_freq(ci["E"], ci["rho"], ci["nu"], t_w, L_b, H_w, m, n)
        f_c = _plate_fc(ci["E"], ci["rho"], ci["nu"], t_w)
        mass = m_tot * (2.0 * L_b * H_w / A_struct) * 0.25
        psi_k = np.sin(m * math.pi * (x_c + L_b / 2.0) / L_b)
        modes.append(dict(name=f"side_{m}{n}", family="side", driver="force", f=f,
                          zeta=float(cfg.get("zeta_side")), mass=mass, psi=psi_k,
                          area=2.0 * L_b * H_w, sigma="panel", f_c=f_c, s_ratio=0.5))

    # --- 11-14: cylinder-head deck plate (aluminium) -------------------------
    al = ALUMINIUM
    for (m, n) in ((1, 1), (2, 1), (3, 1), (1, 2)):
        f = _plate_freq(al["E"], al["rho"], al["nu"], t_h, L_b, W_b, m, n)
        f_c = _plate_fc(al["E"], al["rho"], al["nu"], t_h)
        mass = m_tot * (L_b * W_b / A_struct) * 0.25
        psi_k = np.sin(m * math.pi * (x_c + L_b / 2.0) / L_b)
        modes.append(dict(name=f"head_{m}{n}", family="head", driver="force", f=f,
                          zeta=float(cfg.get("zeta_head")), mass=mass, psi=psi_k,
                          area=L_b * W_b, sigma="panel", f_c=f_c, s_ratio=0.5))

    # --- 15-16: oil pan (steel, bay length) ----------------------------------
    st = STEEL
    n_bay = max(int(cfg.get("pan_bays")), 1)
    a_p = L_b / n_bay
    b_p = W_b
    t_p = float(cfg.get("pan_m"))
    for (m, n) in ((1, 1), (2, 1)):
        f = _plate_freq(st["E"], st["rho"], st["nu"], t_p, a_p, b_p, m, n)
        f_c = _plate_fc(st["E"], st["rho"], st["nu"], t_p)
        mass = m_tot * (a_p * b_p / A_struct) * 0.25
        modes.append(dict(name=f"pan_{m}{n}", family="pan", driver="force", f=f,
                          zeta=float(cfg.get("zeta_pan")), mass=mass,
                          psi=np.full(n_cyl, 2.0 / math.pi), area=a_p * b_p,
                          sigma="panel", f_c=f_c, s_ratio=0.5))
    return modes, A_struct, a_eq, J_p


def participation_scale(modes, cfg: MechConfig, m_tot, J_p):
    """One normalisation per drive channel so the modal sum obeys the mass law.

    The 16-mode basis is incomplete; without normalisation the light panel
    modes would over-predict the bore mobility by ~15-20 dB.  The constraint is
    purely geometric: for a point force on the structure
    ``sum_m psi_m^2 / mass_m = 1 / M_dp`` with ``M_dp = dp_mass_frac * M_tot``
    (the mass that follows one bore).  Applied to both channels (force: 1/M_dp,
    torque: 1/J_p).
    """
    m_dp = max(float(cfg.get("dp_mass_frac")), 0.05) * m_tot
    s_f = 0.0
    s_t = 0.0
    for md in modes:
        v = float(np.mean(np.square(md["psi"]))) / max(md["mass"], 1e-9)
        if md["driver"] == "torque":
            s_t += v
        else:
            s_f += v
    k_f = math.sqrt((1.0 / m_dp) / s_f) if s_f > 0.0 else 1.0
    k_t = math.sqrt((1.0 / max(J_p, 1e-9)) / s_t) if s_t > 0.0 else 1.0
    return {"force": k_f, "torque": k_t}


# ---------------------------------------------------------------------------
# 3. Radiation -> mic pressure
# ---------------------------------------------------------------------------
def _mic_geometry(eng: EngineParams, params, x_total=None):
    """Block-centre -> mic geometry in the exterior.py coordinate convention."""
    sim = (params or {}).get("sim", {}) or {}
    mic = sim.get("mic", {}) or {}
    d_mic = float(mic.get("dist", 1.0))
    y_mic = float(mic.get("offset", 0.0))
    z_mic = float(mic.get("height", 0.35))
    cfg = config_from_params(params)
    if x_total is None:
        x_total = float(sim.get("exhaust_len_m", 4.0))
    L_ex = max(float(x_total), 0.0)
    dx = L_ex + d_mic
    y_b = 0.0                                   # engine on the car centreline
    z_b = float(cfg.get("z_block_m"))
    dy = y_b - y_mic
    dz = z_b - z_mic
    r1 = math.sqrt(dx * dx + dy * dy + dz * dz)
    up = z_b + z_mic
    r2 = math.sqrt(dx * dx + dy * dy + up * up)
    tail = {"r": r1, "r2": r2, "cos_g": float(up / r2),
            "cos_d1": 1.0, "cos_d2": 1.0, "diam": 0.0}
    return tail


def block_pressure(params, eng: EngineParams, rpm, load, n_max,
                   x_total=None, cyc=None, cfg: MechConfig | None = None,
                   force_scale: float = 1.0, debug: dict | None = None):
    """Block/head radiated mic pressure harmonics [Pa peak], index 0 = 0.

    Summed in the same complex harmonic domain and with the same phasor
    convention as the exhaust path (``exp(-i 2 pi n tdc/720)``, ``exp(-i k r)``).
    """
    cfg = cfg if cfg is not None else config_from_params(params)
    out = np.zeros(n_max + 1, complex)
    if not cfg.on or n_max < 1 or force_scale == 0.0:
        return out
    if cyc is None:
        from .source import bank_source
        cyc = bank_source(eng, rpm, load)["pulse"]

    # --- force + torque harmonics ----------------------------------------
    theta, f_gas, f_in, t_gas = force_cycle(eng, cyc, rpm, cfg)
    f_tot = (f_gas + f_in) * float(force_scale)
    if not np.any(f_tot) and not np.any(t_gas):
        return out
    Fh = _harmonics(f_tot, n_max)
    Th = _harmonics(t_gas * float(force_scale), n_max)

    # --- firing phasors (same phases as the exhaust source) ----------------
    tdc, _, tdc_b, _ = bank_tdc(eng)
    n_cyl = int(eng.n_cyl)
    bank_a = list(eng.bank_a)
    bank_b = [c for c in list(eng.firing_order) if c not in bank_a]
    tdc_by_cyl = {}
    for c, t in zip(bank_a, tdc):
        tdc_by_cyl[int(c)] = float(t)
    for c, t in zip(bank_b, tdc_b):
        tdc_by_cyl[int(c)] = float(t)
    if len(tdc_by_cyl) != n_cyl:
        # unassigned cylinders: share the firing order evenly
        for c in range(1, n_cyl + 1):
            if c not in tdc_by_cyl:
                tdc_by_cyl[c] = float(list(eng.firing_order).index(c)) * 720.0 / n_cyl
    tdc_c = np.array([tdc_by_cyl[c] for c in range(1, n_cyl + 1)], float)
    ns = np.arange(1, n_max + 1, dtype=float)
    freqs = ns * (rpm / 120.0)
    om = 2.0 * np.pi * freqs
    phas = np.exp(-1j * 2.0 * np.pi * np.outer(ns, tdc_c) / 720.0)     # (nf, n_cyl)

    modes, A_struct, a_eq, J_p = mode_table(eng, cfg)
    ks = participation_scale(modes, cfg, float(cfg.get("block_kg")) + float(cfg.get("head_kg"))
                            + float(cfg.get("pan_kg")), J_p)

    tail = _mic_geometry(eng, params, x_total=x_total)
    r_mic = tail["r"]
    sim = (params or {}).get("sim", {}) or {}
    gnd = (sim.get("ground") or {})
    g_on = bool(gnd.get("on", False))
    from . import exterior
    c_amb = float(cfg.get("mic_c_air"))
    ext = np.asarray(exterior.tail_factor(freqs, tail, sim, c_amb=c_amb), complex).reshape(ns.size)
    ext0 = (1.0 + tail["r"] / tail["r2"]) if g_on else 1.0
    gfac = ext / ext0
    npi = 2.0 if g_on else 4.0

    pi_tot = np.zeros(n_max + 1)
    coh = np.zeros(n_max + 1, complex)
    for md in modes:
        k = ks[md["driver"]]
        W = (phas @ md["psi"]) * k
        Q = (Th[1:] if md["driver"] == "torque" else Fh[1:]) * W
        q = Q * modal_transfer(md, freqs)
        vpk = om * np.abs(q) * md["s_ratio"]
        if md["sigma"] == "panel":
            sig = _sigma_panel(freqs, md["f_c"])
        else:
            sig = _sigma_compact(freqs, a_eq)
        pi_m = RHO_AIR * C_AIR * sig * md["area"] * (vpk * vpk) * 0.5
        pi_tot[1:] += pi_m
        coh[1:] += om * q * md["s_ratio"] * np.sqrt(sig * md["area"])
        if debug is not None:
            debug.setdefault("modes", []).append(
                dict(name=md["name"], f=md["f"], zeta=md["zeta"], mass=md["mass"],
                     kappa=k, area=md["area"], max_v=float(np.max(vpk)),
                     max_pi=float(np.max(pi_m))))
    if debug is not None:
        debug["Fh"] = Fh
        debug["Th"] = Th
        debug["f_gas_peak"] = float(np.max(np.abs(f_gas)))
        debug["f_in_peak"] = float(np.max(np.abs(f_in)))
        debug["A_struct"] = A_struct
        debug["a_eq"] = a_eq
        debug["r_mic"] = r_mic
        debug["kappa"] = ks
        debug["ext"] = ext

    p_rms2 = RHO_AIR * C_AIR * pi_tot / (npi * r_mic * r_mic)
    amp = np.sqrt(2.0 * np.maximum(p_rms2, 0.0))
    mag = np.abs(coh)
    unit = np.where(mag > 0.0, coh / np.where(mag > 0.0, mag, 1.0), 1.0 + 0j)
    gm = np.ones(n_max + 1)
    gph = np.ones(n_max + 1, complex)
    gm[1:] = np.abs(gfac)
    gph[1:] = np.where(gm[1:] > 0.0, gfac / np.where(gm[1:] > 0.0, gm[1:], 1.0), 1.0 + 0j)
    k_wave = np.zeros(n_max + 1)
    k_wave[1:] = 2.0 * np.pi * freqs / c_amb
    out[1:] = (amp[1:] * unit[1:] * gph[1:]
               * np.exp(-1j * k_wave[1:] * r_mic) * gm[1:])
    return out

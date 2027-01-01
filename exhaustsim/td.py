"""Nonlinear quasi-1-D finite-volume time-domain exhaust solver (Branch 4).

The frequency-domain network (:mod:`exhaustsim.network`) is linear: every
harmonic propagates independently and the radiated pressure at order n is the
linear image of the source at order n.  This module is the complementary engine
-- a finite-volume discretisation of the quasi-1-D Euler equations in a
variable-area duct, integrated in time with a second-order Godunov scheme
(MUSCL/minmod reconstruction, HLLC Riemann solver, SSP-RK2).  It keeps the gas
dynamics nonlinear: finite pressure pulses steepen into shocks, the mean flow
interacts with the pulses (convection), and the wave field at one harmonic
depends on all the others.

Governing equations
-------------------
The conserved state per unit cross-sectional area is

    U = [rho, rho*u, rho*E]                       (n, 3) float64

with ``E = p/((gamma-1) rho) + u^2/2``.  The cell volume is ``A_i dx_i`` and
the semi-discrete scheme is

    dU_i/dt = -(A_{i+1/2} F_{i+1/2} - A_{i-1/2} F_{i-1/2}) / (A_i dx_i) + S_i

where the face areas ``A_{i+1/2}`` are the averages of the adjacent cell areas
(a cell's outer boundary face uses the cell area).  The pressure-area source
``p_i (A_{i+1/2} - A_{i-1/2}) / (A_i dx_i)`` uses exactly the same face areas,
so a static uniform-pressure state with ``u = 0`` has zero RHS (well-balanced).
Note that the state is stored *per unit area* (the existing ``primitives`` /
``conserve`` convention), not area-weighted; the area only enters the fluxes
and the source.

Topology
--------
The grid is built from the same preset geometry as the frequency-domain half
model (:func:`exhaustsim.geometry.build_network`) by duplicating the bank
chain for both cylinder banks and joining the two h-pipe stubs at the centre
plane, i.e. the *full* two-bank exhaust: 6 valve inflow boundaries, 2
collectors, one catalyst/pipe/muffler chain per bank joined by the crossing
pipe, and 2 radiating tailpipes per bank (4 tails total).  Unlike the linear
network the two banks are not superposed as sym/anti modes -- they are solved
together so that bank-to-bank coupling through the h-pipe is nonlinear too.
``full=False`` builds a single-bank grid whose h-pipe stub ends in a closed
wall (the symmetry plane of the half model).

Losses and heat transfer
------------------------
* Per-cell linear acoustic damping ``r = 2 c alpha(f_ref)`` reproducing the
  network's viscothermal + packing attenuation at the calibration frequency
  ``cfg.f_ref``.  The coefficient is split into ``r_wall`` (viscothermal wall
  loss) and ``r_pack`` (muffler packing/absorber loss).  ``r_wall`` damps the
  full momentum ``rho u``; ``r_pack`` acts on the momentum *perturbation*
  about the operating-point mean flow ``mdot_mean/A`` scaled by the
  instantaneous total valve-inflow fraction (``cfg.damp_pack_on_perturbation``,
  default True).  Rationale: in the linear network packing attenuation is a
  liner loss on acoustic waves, not a drag on the mean flow; applying it to
  the full mean momentum produced an unphysical mean pressure drop of tens of
  kPa.  With ``mdot_ports = 0`` or ``None`` the reference is zero, so the
  damping vanishes at ``u = 0`` and a static uniform state stays well
  balanced.  Zero-length ``R_ac`` discontinuity edges become one short
  diaphragm cell of length ``cfg.dx_dia``; the linear resistance is converted
  to a momentum damping ``r_lin = R_ac S / (rho dx_dia)`` (assigned to
  ``r_wall``) so that the steady pressure drop is ``R_ac * U``.
* Optional quadratic Darcy friction (``cfg.darcy`` multiplier, Haaland /
  laminar ``64/Re`` friction factor evaluated from the local state).
* Transient convective wall heat transfer: each cell carries a lumped wall
  temperature ``T_w`` with

      C_w dT_w/dt = h P dx (T_gas - T_w) + h_o P dx (T_amb - T_w)

  and ``h`` from Dittus-Boelter ``Nu = 0.023 Re^0.8 Pr^0.4`` with a laminar
  floor ``Nu >= 3.66``.  The gas loses the same heat from its energy equation,
  ``d(rho E)/dt -= (P/A) h (T_gas - T_w)``, so total (gas + wall) energy is
  conserved by the coupling.  ``T_w`` is a state advanced together with ``U``
  by :func:`step` (SSP-RK2 on the coupled system).
* ``end_corr`` is carried as extra duct length (same as the FD model).

Boundaries
----------
* Valve faces: prescribed **mass inflow flux** ``rho*u*A = mdot(t)`` with a
  prescribed inflow stagnation temperature ``T0``.  The face pressure is taken
  from the interior cell (outgoing pressure characteristic, zero gradient), the
  face velocity follows from mass flux + stagnation enthalpy
  ``h0 = cp T0 = cp T + u^2/2`` and the density from ``p/(R T)``.  This gives
  an exact mass and stagnation-enthalpy flux, is positive and continuous as
  ``mdot -> 0`` (limit: wall flux ``[0, p, 0]``).  Negative ``mdot``
  (backflow) is currently treated as transmissive outflow of the interior
  state -- the prescribed backflow magnitude is *not* enforced.
  Modelling approximation: the face pressure is the interior cell pressure
  rather than the linearised outgoing Riemann invariant of
  ``docs/research/branch4_nonlinear_td.md`` section 3.5.
* Junctions (collector, h-pipe tee, tail split): 0-D node with one pressure,
  linearised characteristic coupling (design reference section 3.5).  With
  ``u_n`` the outward normal velocity of a branch and ``c, rho`` its interior
  values, the outgoing invariant is ``w = u_n + p/(rho c)`` and

      p_J = sum_j A_j rho_j w_j / sum_j A_j / c_j ,
      u_n,j = w_j - p_J / (rho_j c_j).

  Mass flux ``A_j rho_j u_n,j`` sums to zero over the node to round-off, so
  the junction is exactly mass-conserving.  A 0-D node cannot store energy,
  so the net stagnation-enthalpy flux over its faces must vanish: every
  branch uses a common mixing stagnation temperature ``T_mix`` (mass-flux
  weighted over the branches flowing into the node, with an ``|m fl|``-weighted
  fallback), giving ``sum_j A_j Fe_j = cp T_mix sum_j A_j Fm_j = 0`` to
  round-off.  Approximation: the node model carries no density equation and
  no finite-volume energy mixing; the face density is the interior branch
  density and the linearised characteristic pressure ``p_J`` is used in the
  momentum flux.
* Tailpipe ends: characteristic radiating boundary.  With the acoustic
  variables relative to ambient, the outgoing invariant is
  ``J+ = u + (p - p_amb)/(rho c)`` and the face state satisfies
  ``p - p_amb = R rho c u`` with the *real part* of the FD's normalised
  unflanged radiation impedance ``R`` (``physics.radiation_impedance_norm``)
  evaluated at ``cfg.f_ref`` for the tail diameter and ``c_amb``.  This gives
  ``u_face = J+/(1+R)``, ``p_face = p_amb + R rho c u_face``: anechoic with
  ``R = 1``, pressure-release (fully reflecting, ``Gamma -> -1``) at low
  ``ka`` where ``R -> 0``.  **Not implemented:** the reactive part ``X`` of
  the radiation impedance (end correction / inertia) and any frequency
  dependence of ``R`` -- a full FIR/TIBC reflection filter matching
  ``(z-1)/(z+1)`` is left for later.  ``cfg.n_fir`` is unused.
* Closed end (single-bank symmetry plane, synthetic ducts): reflecting wall
  ``u = 0``, flux ``[0, p, 0]``.
* Synthetic transmissive ends (Sod/order tests): flux of the interior state.

The far-field response is *not* computed here; the tail volume-velocity
harmonic coefficients from :func:`extract_harmonics` are intended to be fed
to the same monopole/ground factor as the frequency-domain model by the
caller.  Harmonic extraction projects one 720-degree cycle at the exact order
frequencies, as in section 4 of the design reference.  Test/verification
helpers living in this module: :func:`sod_tube_test`, :func:`sod_l1_order` and
:func:`smooth_acoustic_test`; they exercise the same ``rhs``/``step`` code.

Numerical scheme
----------------
* MUSCL reconstruction in primitive ``(rho, u, p)`` with the minmod limiter
  (``cfg.order`` 1 or 2); boundary cells use zero slope.  Floors
  ``p >= cfg.p_floor_frac * p_amb`` and ``rho >= cfg.rho_floor_frac * rho_ref``
  are applied to the reconstructed face states and, after each RK stage, to
  the cell state; trips are counted in the ``stats`` dict.
* HLLC flux with Einfeldt/Davis wave speed bounds
  ``S_L = min(uL-cL, uR-cR)``, ``S_R = max(uL+cL, uR+cR)``.
* SSP-RK2 (Heun), sources and wall temperature advanced in the same stages.
* ``float64`` numpy, elementwise over ``(n,)`` arrays (no Python loop over
  cells in :func:`rhs` / :func:`step`; only a static scatter over junction
  faces).
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np

from . import physics as ph
from .geometry import OpPoint, build_network


# ---------------------------------------------------------------------------
# configuration
# ---------------------------------------------------------------------------
@dataclass
class TDConfig:
    dx: float = 0.010            # m target cell length
    dx_dia: float = 0.002        # m fictitious length of a 0-length R_ac element
    cfl: float = 0.45
    f_ref: float = 500.0         # Hz linear-loss calibration + radiation R freq
    order: int = 2               # 1 or 2 (MUSCL/minmod)
    n_fir: int = 48              # reserved; FIR radiation filter not implemented
    wall_ht: bool = True         # transient convective wall heat transfer
    wall_thick: float = 0.0015   # m pipe wall thickness (lumped capacity)
    wall_rho_c: float = 3.95e6   # J/(m^3 K) wall volumetric heat capacity
    t_wall_init: str = "profile"  # "profile" (initial gas T(x)) or "ambient"
    h_o: float = 10.0            # W/m^2/K outer wall -> ambient coefficient
    darcy: float = 0.0           # multiplier on the quadratic Darcy term
    darcy_rel_rough: float = 0.0  # relative roughness for Haaland friction
    p_floor_frac: float = 1e-4   # pressure floor as a fraction of p_amb
    rho_floor_frac: float = 1e-6  # density floor as a fraction of rho(p_amb,T_amb)
    cycles_min: int = 6
    cycles_max: int = 24
    tol: float = 2e-3            # periodicity tolerance (RMS / peak-to-peak)
    t_end_max: float = 0.0       # 0 -> derived from cycles_max
    u_ref_flux: float = 0.0      # <0: quiet start (no imposed mean flow)
    init_quiescent: bool = False
    entropy_fix: bool = True     # reserved (HLLC needs no Roe entropy fix)
    damp_pack_on_perturbation: bool = True  # packing r acts on (rho u - mean) not full mean flow
    loss_split: bool = False     # dispersion-exact loss: half of r_lin as momentum drag on
    #                              (rho u - u_mean), half as a pressure sink on (p - p_mean)
    #                              about the tracked cycle-mean field (see rhs / harvest_cycle).
    #                              False -> all of r_lin as momentum drag (the old model).
    extra_drag: float = 0.0      # 1/s relaxation drag of (rho u - mdot_mean/A); 0 = off.
    #                              Used only by steady_operating_point() to kill the
    #                              acoustic transient of the start-up march; it vanishes
    #                              identically at the operating-point mean flow, so the
    #                              stationary state of the plain rhs is unchanged.


# ---------------------------------------------------------------------------
# grid container
# ---------------------------------------------------------------------------
@dataclass
class TDGrid:
    gamma: float
    n: int
    A: np.ndarray               # (n,) cell area
    dx: np.ndarray              # (n,) cell length
    d: np.ndarray               # (n,) hydraulic diameter
    r_lin: np.ndarray           # (n,) total linear damping [1/s] (wall + packing)
    T0: np.ndarray              # (n,) initial gas temperature (K)
    Tw0: np.ndarray             # (n,) initial wall temperature (K)
    cw: np.ndarray              # (n,) wall heat capacity per cell [J/K]
    l: np.ndarray               # (n,) left neighbour cell (-1 = boundary face)
    r: np.ndarray               # (n,) right neighbour cell (-1 = boundary face)
    # generic node faces (junctions)
    jn_cell: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    jn_side: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    jn_node: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    n_nodes: int = 0
    # valve faces
    v_cell: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    v_side: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    v_src: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    v_rho: np.ndarray = field(default_factory=lambda: np.zeros(0))
    v_p: np.ndarray = field(default_factory=lambda: np.zeros(0))
    v_T: np.ndarray = field(default_factory=lambda: np.zeros(0))
    # radiating tail faces
    t_cell: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    t_side: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    t_diam: np.ndarray = field(default_factory=lambda: np.zeros(0))
    t_umean: np.ndarray = field(default_factory=lambda: np.zeros(0))
    t_R: np.ndarray = field(default_factory=lambda: np.zeros(0))
    t_geom: list = field(default_factory=list)
    # closed / transmissive boundary faces
    wall_cell: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    wall_side: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    open_cell: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    open_side: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    # mean mass flow per cell [kg/s] (for a quasi-steady initial condition)
    mdot_mean: np.ndarray = None
    # operating-point mean pressure per cell [Pa].  When set, the linear losses
    # r_lin are split equally between momentum relaxation and an acoustic
    # pressure (internal-energy) sink on (p - p_mean), which reproduces the
    # dispersion-free attenuation k = w/c - i*alpha of the frequency-domain
    # network exactly (see rhs).  None -> the full loss acts as momentum drag
    # only (uniform test grids and the steady_operating_point march).
    p_mean: np.ndarray = None
    # operating-point mean momentum rho*u per cell [kg/(m^2 s)]: the reference
    # of the momentum part of the split loss (see rhs).  Tracked together with
    # p_mean by harvest_cycle; None -> mdot_mean/A is used.
    mom_mean: np.ndarray = None
    # provenance of each cell in the acoustic network (filled by build_td_grid;
    # empty for make_uniform_grid): index into net.edges of the sym-mode network
    # (the edge list is identical in sym/anti), fraction xi along that edge
    # (0 = node a, 1 = node b; 0.5 for zero-length lumped R_ac diaphragm cells),
    # and bank index (0 = bank A, 1 = bank B).
    cell_edge: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    cell_xi: np.ndarray = field(default_factory=lambda: np.zeros(0))
    cell_bank: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    # network edge label of each cell ('' for zero-length lumped R_ac cells and
    # for make_uniform_grid); used to locate the exhaust runner (primary pipes +
    # collector) when the full-amplitude linear runner field is inadmissible.
    cell_label: list = field(default_factory=list)
    p_amb: float = ph.P_ATM
    T_amb: float = ph.T_AMB
    meta: dict = field(default_factory=dict)
    # ---- Branch 5 lumped ODE branches (empty for duct-only grids) ---------
    # Each branch is a scalar second-order state S = [Q, s1]:
    #   Q  : volume velocity from node a into the element [m^3/s]
    #   s1 : cavity pressure p_cav [Pa] for a shunt (kind="shunt"), or the
    #        compliance pressure drop v_C [Pa] for a series branch
    #        (kind="series"); 0 when C = inf (pure R-L).
    # ODE (advanced inside the RK2 stage of :func:`step`):
    #   shunt : Qdot = (p_a - p_cav - R Q)/M,  p_cavdot = Q/C
    #   series: Qdot = (p_a - p_b - R Q - v_C)/M,  v_Cdot = Q/C
    # Both are passive: d/dt(0.5 M Q^2 + 0.5 C s1^2) = Q*(driving pressure)
    # - R Q^2, with R >= 0 and C > 0.  A one-port Helmholtz resonator is a
    # shunt to the acoustic pressure reference p = 0, i.e. the absolute
    # cavity pressure state starts at p_amb and p_a is the node pressure.
    # A perforate segment is a two-terminal series R-L branch between the
    # core node and the annular-cavity node (C = inf, s1 carries no state).
    n_lump: int = 0
    lump_M: np.ndarray = field(default_factory=lambda: np.zeros(0))       # (n_lump,) kg/m^4
    lump_R: np.ndarray = field(default_factory=lambda: np.zeros(0))       # (n_lump,) Pa s/m^3
    lump_C: np.ndarray = field(default_factory=lambda: np.zeros(0))       # (n_lump,) m^5/N (inf = none)
    lump_kind: list = field(default_factory=list)     # "shunt" | "series"
    lump_node_a: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    lump_node_b: np.ndarray = field(default_factory=lambda: np.zeros(0, int))  # -1 = shunt
    lump_label: list = field(default_factory=list)    # edge label per branch
    lump_S0: np.ndarray = field(default_factory=lambda: np.zeros((0, 2)))
    lump_info: list = field(default_factory=list)     # dict per branch (edge, nodes, Z model, M/R/C)
    # derived helper arrays (filled by finalize)
    lc: np.ndarray = None
    rc: np.ndarray = None
    Tw: np.ndarray = None
    wall_area_frac: np.ndarray = None   # P/A per cell
    P: np.ndarray = None
    Afl: np.ndarray = None      # area of each cell's left face
    Afr: np.ndarray = None      # area of each cell's right face
    int_l: np.ndarray = None    # cells with a right neighbour (interior faces)
    int_r: np.ndarray = None
    n_src: int = 0
    n_tail: int = 0
    r_wall: np.ndarray = None   # (n,) wall-viscous + diaphragm part of r_lin, acts on full rho*u
    r_pack: np.ndarray = None   # (n,) packing/absorber part of r_lin, acts on the perturbation
    r_darcy: np.ndarray = None  # (n,) cfg.darcy/(2d) coefficient (with f_D in rhs)

    def finalize(self):
        self.lc = np.where(self.l >= 0, self.l, 0)
        self.rc = np.where(self.r >= 0, self.r, 0)
        self.P = np.pi * self.d
        self.wall_area_frac = self.P / self.A
        if self.Tw is None:
            self.Tw = self.Tw0.copy()
        self.Afl = np.where(self.l >= 0, 0.5 * (self.A + self.A[self.lc]), self.A)
        self.Afr = np.where(self.r >= 0, 0.5 * (self.A + self.A[self.rc]), self.A)
        self.int_l = np.nonzero(self.r >= 0)[0]
        self.int_r = self.r[self.int_l]
        self.n_src = int(self.v_src.max()) + 1 if self.v_src.size else 0
        self.n_tail = int(self.t_cell.size)
        # every boundary face must be owned by exactly one boundary condition
        nl = self.l < 0
        nr = self.r < 0
        al = np.zeros(self.n, bool)
        ar = np.zeros(self.n, bool)
        for cells, sides in ((self.v_cell, self.v_side), (self.t_cell, self.t_side),
                             (self.jn_cell, self.jn_side), (self.wall_cell, self.wall_side),
                             (self.open_cell, self.open_side)):
            if cells.size == 0:
                continue
            ml = sides < 0
            if np.any(ml):
                al[cells[ml]] = True
            if np.any(~ml):
                ar[cells[~ml]] = True
        missing = int(np.count_nonzero(nl & ~al)) + int(np.count_nonzero(nr & ~ar))
        if missing:
            raise ValueError(f"TDGrid: {missing} boundary face(s) without a BC")
        return self


# ---------------------------------------------------------------------------
# primitive / conservative conversions (per unit area)
# ---------------------------------------------------------------------------
def primitives(U, gamma, p_min=1.0, rho_min=1e-9):
    rho = np.maximum(U[:, 0], rho_min)
    u = U[:, 1] / rho
    p = (gamma - 1.0) * (U[:, 2] - 0.5 * rho * u * u)
    p = np.maximum(p, p_min)
    return rho, u, p


def conserve(rho, u, p, gamma):
    U = np.empty((np.size(rho), 3))
    U[:, 0] = rho
    U[:, 1] = rho * u
    U[:, 2] = p / (gamma - 1.0) + 0.5 * rho * u * u
    return U


def _flux3(rho, u, p, gamma):
    """Euler flux per unit area, vectorised: returns (Fm, Fp, Fe)."""
    gm1 = gamma - 1.0
    m = rho * u
    Fp = m * u + p
    Fe = u * (p / gm1 + 0.5 * rho * u * u + p)
    return m, Fp, Fe


def _hllc(rL, uL, pL, rR, uR, pR, gamma):
    """HLLC flux per unit area for left/right states (Toro, ch. 10)."""
    gm1 = gamma - 1.0
    cL = np.sqrt(gamma * pL / rL)
    cR = np.sqrt(gamma * pR / rR)
    EL = pL / gm1 + 0.5 * rL * uL * uL
    ER = pR / gm1 + 0.5 * rR * uR * uR

    FLm = rL * uL
    FLp = rL * uL * uL + pL
    FLe = uL * (EL + pL)
    FRm = rR * uR
    FRp = rR * uR * uR + pR
    FRe = uR * (ER + pR)

    SL = np.minimum(uL - cL, uR - cR)
    SR = np.maximum(uL + cL, uR + cR)

    den = rL * (SL - uL) - rR * (SR - uR)
    den = np.where(np.abs(den) < 1e-30, 1e-30, den)
    Ss = (pR - pL + rL * uL * (SL - uL) - rR * uR * (SR - uR)) / den

    dL = SL - Ss
    dR = SR - Ss
    dL = np.where(np.abs(dL) < 1e-30, 1e-30, dL)
    dR = np.where(np.abs(dR) < 1e-30, 1e-30, dR)
    aL = rL * (SL - uL)
    aR = rR * (SR - uR)
    fL = aL / dL                      # rho*_L
    fR = aR / dR                      # rho*_R
    # guard (SL - uL) ~ 0 in the star energy term
    gL = np.where(np.abs(aL) < 1e-30, 1e-30, aL)
    gR = np.where(np.abs(aR) < 1e-30, 1e-30, aR)
    UsLm = fL
    UsLp = fL * Ss
    UsLe = fL * (EL / rL + (Ss - uL) * (Ss + pL / gL))
    UsRm = fR
    UsRp = fR * Ss
    UsRe = fR * (ER / rR + (Ss - uR) * (Ss + pR / gR))

    FL_A_m = FLm + SL * (UsLm - rL)
    FL_A_p = FLp + SL * (UsLp - rL * uL)
    FL_A_e = FLe + SL * (UsLe - EL)
    FR_A_m = FRm + SR * (UsRm - rR)
    FR_A_p = FRp + SR * (UsRp - rR * uR)
    FR_A_e = FRe + SR * (UsRe - ER)

    left = SL >= 0.0
    right = SR <= 0.0
    starL = (~left) & (~right) & (Ss >= 0.0)
    starR = (~left) & (~right) & (Ss < 0.0)

    Fm = np.where(left, FLm, np.where(right, FRm, np.where(starL, FL_A_m, FR_A_m)))
    Fp = np.where(left, FLp, np.where(right, FRp, np.where(starL, FL_A_p, FR_A_p)))
    Fe = np.where(left, FLe, np.where(right, FRe, np.where(starL, FL_A_e, FR_A_e)))
    return Fm, Fp, Fe


def _minmod(a, b):
    s = np.sign(a)
    return np.where(s == np.sign(b), s * np.minimum(np.abs(a), np.abs(b)), 0.0)


def _minmod3(a, b, c):
    return _minmod(_minmod(a, b), c)


def _haaland(Re, rel_rough):
    """Darcy friction factor (Haaland explicit approximation)."""
    Re = np.maximum(Re, 1e-12)
    arg = (rel_rough / 3.7) ** 1.11 + 6.9 / Re
    return 1.0 / (1.8 * np.log10(np.maximum(arg, 1e-30))) ** 2


# ---------------------------------------------------------------------------
# Branch 5 lumped element -> TD ODE branch parameters
# ---------------------------------------------------------------------------
def _lumped_branch_params(e, cfg, p_amb, gamma, label):
    """Map a Branch 5 lumped Edge to ``(kind, M, R, C)`` TD branch parameters.

    The frequency-domain element is ``Z(f) = R + j w M + 1/(j w C)``
    (:func:`exhaustsim.network.lumped_impedance`).  The TD branch carries the
    same R, M, C as scalar constants, with R evaluated at ``cfg.f_ref`` (the
    same frequency at which the duct damping is pinned).  ``C = inf`` is a
    pure R-L branch (no compliance state).

    Returns ``(kind, M, R, C)`` with kind ``"shunt"`` or ``"series"``.
    Raises a ValueError naming the element for anything unsupported.
    """
    kind_e = str(getattr(e, "kind", "duct") or "duct")
    zm = str(getattr(e, "Z_model", "") or "")
    pr = getattr(e, "Z_params", None) or {}
    T = float(getattr(e, "T_in", ph.T_AMB))
    rho = float(ph.density(p_amb, T))
    c = float(ph.c_sound(T, gamma))
    mu = float(ph.dynamic_viscosity(T))
    w = 2.0 * np.pi * float(cfg.f_ref)

    def need(keys):
        miss = [k for k in keys if k not in pr]
        if miss:
            raise ValueError(
                f"TD grid: lumped element {label!r} ({kind_e}/{zm}) is missing "
                f"Z_params field(s): {', '.join(miss)}")

    if zm == "helmholtz":
        need(("neck_L", "neck_d", "volume_L"))
        neck_L = float(pr["neck_L"])
        neck_d = float(pr["neck_d"])
        volume = float(pr["volume_L"])
        loss = float(pr.get("loss", 0.0))
        a_n = 0.5 * neck_d
        S_n = np.pi * a_n * a_n
        if a_n <= 0.0 or S_n <= 0.0 or volume <= 0.0 or neck_L < 0.0:
            raise ValueError(
                f"TD grid: lumped element {label!r} (helmholtz) has non-physical "
                f"dimensions neck_L={neck_L}, neck_d={neck_d}, volume_L={volume}")
        L_eff = neck_L + float(ph.HELMHOLTZ_END_CORR) * a_n
        M = rho * L_eff / S_n
        C = volume / (rho * c * c)
        R = (np.sqrt(2.0 * rho * mu * w) * L_eff / (S_n * a_n)
             + loss * rho * c / S_n)
        return ("shunt" if kind_e == "lumped_shunt" else "series",
                float(M), float(R), float(C))

    if zm == "perforate_seg":
        need(("d_core", "seg_len", "porosity", "hole_d", "wall_m"))
        d_core = float(pr["d_core"])
        seg_len = float(pr["seg_len"])
        phi = float(pr["porosity"])
        hole_d = float(pr["hole_d"])
        wall_m = float(pr["wall_m"])
        loss = float(pr.get("loss", 0.0))
        if d_core <= 0.0 or seg_len <= 0.0 or not (0.0 < phi <= 1.0) or hole_d <= 0.0:
            raise ValueError(
                f"TD grid: lumped element {label!r} (perforate_seg) has "
                f"non-physical dimensions d_core={d_core}, seg_len={seg_len}, "
                f"porosity={phi}, hole_d={hole_d}")
        a_h = 0.5 * hole_d
        L_eff = wall_m + float(ph.PERFORATE_END_CORR) * hole_d
        area_wall = np.pi * d_core * seg_len
        M = rho * L_eff / (phi * area_wall)
        R = ((np.sqrt(2.0 * rho * mu * w) * L_eff / a_h
              + loss * rho * c) / (phi * area_wall))
        if kind_e == "lumped_shunt":
            raise ValueError(
                f"TD grid: lumped element {label!r} (perforate_seg, "
                f"lumped_shunt) is a pure R-L admittance with no cavity "
                f"compliance; model the enclosed cavity volume as a duct or "
                f"use a lumped_series branch between core and cavity nodes")
        return ("series", float(M), float(R), float(np.inf))

    if zm == "resistance":
        if kind_e == "lumped_shunt":
            raise ValueError(
                f"TD grid: lumped element {label!r} (resistance, lumped_shunt) "
                f"is unsupported: a pure shunt resistance to p=0 has no "
                f"restoring compliance")
        # lumped_series resistance with R > 0 is handled as a diaphragm cell
        # before this helper is called.
        raise ValueError(
            f"TD grid: lumped element {label!r} (resistance, lumped_series) "
            f"was not mapped to a diaphragm cell")

    raise ValueError(
        f"TD grid: lumped element {label!r} ({kind_e}) has unsupported "
        f"Z_model {zm!r}; supported models are 'helmholtz' and "
        f"'perforate_seg' (and 'resistance' for lumped_series)")


# ---------------------------------------------------------------------------
# grid construction from the preset geometry
# ---------------------------------------------------------------------------
def build_td_grid(params: dict, op: OpPoint, cfg: TDConfig | None = None,
                  full: bool = True) -> TDGrid:
    """Build the nonlinear TD grid for one operating point.

    full=True  : both banks solved together (6 valve sources, 2 chains joined
                 at the h-pipe, 2*n_per_side tails).  This is the production
                 grid.
    full=False : the half model of one bank only; the h-pipe centre plane is a
                 closed wall (used by reciprocity / passivity audits).
    """
    cfg = cfg or TDConfig()
    net, src_nodes, tails, meta = build_network(params, op, mode="sym")
    gamma = float((params.get("sim") or {}).get("gamma", ph.GAMMA))
    p_amb = float(op.p_amb)
    T_amb = float(op.T_amb)

    # ---- union-find over node names for zero-length connectors -----------
    names = list(net.node_names)
    idx = {nm: i for i, nm in enumerate(names)}
    parent = list(range(len(names)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(i, j):
        a, b = find(i), find(j)
        if a != b:
            parent[b] = a

    connector_edges = []
    duct_edges = []
    lump_ode_edges = []
    edge_pos = {id(e): i for i, e in enumerate(net.edges)}
    edge_kind = {id(e): str(getattr(e, "kind", "duct") or "duct") for e in net.edges}

    def _elname(e):
        lab = str(getattr(e, "label", "") or "")
        return lab or f"{getattr(e, 'a', '?')!r}->{getattr(e, 'b', '?')!r}"

    def _is_lumped(e):
        return edge_kind[id(e)] in ("lumped_shunt", "lumped_series")

    def _series_res_R(e):
        """A pure-resistance lumped_series edge is a zero-length diaphragm."""
        return (edge_kind[id(e)] == "lumped_series"
                and str(getattr(e, "Z_model", "")) == "resistance")

    def _rac_of(e):
        if _is_lumped(e):
            pr = getattr(e, "Z_params", {}) or {}
            try:
                return float(pr["R"])
            except KeyError:
                raise ValueError(
                    f"TD grid: lumped_series resistance element {_elname(e)!r} "
                    f"is missing Z_params['R']") from None
        return float(e.R_ac)

    def _is_diaph(e):
        if _is_lumped(e):
            return _series_res_R(e) and _rac_of(e) > 0.0
        return e.R_ac > 0.0 and e.length <= 1e-6

    for e in net.edges:
        kd = edge_kind[id(e)]
        if kd not in ("duct", "lumped_shunt", "lumped_series", "monolith"):
            raise ValueError(
                f"TD grid: element {_elname(e)!r} has unsupported edge kind "
                f"{kd!r}; the TD solver supports ordinary duct edges plus "
                f"lumped_shunt / lumped_series (helmholtz, perforate_seg, "
                f"resistance) lumped elements and monolith bricks")
        if kd == "lumped_shunt" or kd == "lumped_series":
            if _is_diaph(e):
                duct_edges.append(e)      # resistive series coupling: diaphragm
            elif _series_res_R(e):
                # zero / negative resistance: a perfect connector between nodes
                if not getattr(e, "b", ""):
                    raise ValueError(
                        f"TD grid: lumped_series element {_elname(e)!r} has no "
                        f"second node b")
                connector_edges.append(e)
            else:
                lump_ode_edges.append(e)  # Helmholtz / perforate ODE branch
            continue
        if e.R_ac > 0.0 and e.length <= 1e-6:
            duct_edges.append(e)          # diaphragm cell (does not merge nodes)
        elif e.length <= 1e-5:
            connector_edges.append(e)     # pure connector: merge nodes
        else:
            duct_edges.append(e)
    for e in connector_edges:
        if getattr(e, "b", ""):
            union(idx[e.a], idx[e.b])

    banks = [("A", 0)] if not full else [("A", 0), ("B", 1)]

    node_ids: dict[str, int] = {}

    def nid(key):
        if key not in node_ids:
            node_ids[key] = len(node_ids)
        return node_ids[key]

    def node_key(bank, nm):
        if nm == "h_center":
            return "H"
        return f"{bank}:{nm}"

    src_names = {net.node_names[s] for s in src_nodes}
    per_node_tails: dict[str, list] = {}
    for t in tails:
        if not t.get("rad", True):
            continue
        per_node_tails.setdefault(net.node_names[t["node"]], []).append(t)

    A_l, dx_l, d_l, rl_l, rw_l, rp_l, T_l, Tw_l, cw_l = [], [], [], [], [], [], [], [], []
    mdot_l, isdia_l, rac_l = [], [], []
    ce_l, cx_l, cb_l = [], [], []      # cell provenance (edge index, xi, bank)
    cl_l = []                          # edge label per cell
    left_key, right_key = [], []
    l_l, r_l = [], []
    lump_records = []

    for bank, bi in banks:
        root_of = {}
        for nm in names:
            if nm == "h_center":
                root_of[nm] = nid("H")
                continue
            r = find(idx[nm])
            rname = net.node_names[r]
            if rname == "h_center":
                root_of[nm] = nid("H")
            else:
                root_of[nm] = nid(node_key(bank, rname))
        tail_ids = {root_of[nm] for nm in per_node_tails if nm in root_of}
        # ---- Branch 5 lumped ODE branches for this bank -------------------
        for e in lump_ode_edges:
            lab = _elname(e)
            kd = edge_kind[id(e)]
            ka = root_of[e.a]
            kb = -1
            if kd == "lumped_series":
                if not getattr(e, "b", ""):
                    raise ValueError(
                        f"TD grid: lumped_series element {lab!r} has no second "
                        f"node b")
                if e.b not in root_of:
                    raise ValueError(
                        f"TD grid: lumped_series element {lab!r} references "
                        f"unknown node {e.b!r}")
                kb = root_of[e.b]
                if ka == kb:
                    raise ValueError(
                        f"TD grid: lumped_series element {lab!r} connects node "
                        f"{e.a!r} to itself after zero-length connector merging; "
                        f"use a lumped_shunt for a one-port branch")
            elif getattr(e, "b", ""):
                raise ValueError(
                    f"TD grid: lumped_shunt element {lab!r} has a second node "
                    f"{e.b!r}; a one-port shunt must leave b empty")
            lk, M, R, C = _lumped_branch_params(e, cfg, p_amb, gamma, lab)
            lump_records.append(dict(
                bank=bank, bi=bi, edge_pos=edge_pos[id(e)], kind=lk,
                node_a=ka, node_b=kb, M=float(M), R=float(R), C=float(C),
                label=lab, Z_model=str(getattr(e, "Z_model", "")),
                edge_kind=kd))
        # Zero-length resistive connectors (diaphragm cells) are represented
        # by a cell of fictitious length dx_dia.  That length is not part of
        # the network: take it back off the adjacent duct edge(s) so the
        # discretised acoustic path length equals sum(Leff).
        edge_corr = {}
        if any(_is_diaph(e) for e in duct_edges):
            node_adj = {}
            for e in duct_edges:
                if _is_diaph(e):
                    continue
                for nd in (root_of[e.a], root_of[e.b]):
                    node_adj.setdefault(nd, []).append(e)
            for de in duct_edges:
                if not _is_diaph(de):
                    continue
                best = None
                for nd in (root_of[de.a], root_of[de.b]):
                    att = node_adj.get(nd, [])
                    if not att:
                        continue
                    Lmax = max(ee.length for ee in att)
                    score = (Lmax, -len(att))
                    share = cfg.dx_dia / len(att)
                    if min(ee.length for ee in att) - share < 2.0 * cfg.dx_dia:
                        continue
                    if best is None or score > best[0]:
                        best = (score, att, share)
                if best is not None:
                    _, att, share = best
                    for ee in att:
                        edge_corr[id(ee)] = edge_corr.get(id(ee), 0.0) + share
        for e in duct_edges:
            kd = edge_kind[id(e)]
            ei_e = edge_pos[id(e)]
            ka = root_of[e.a]
            kb = root_of[e.b]
            if ka == kb:
                continue
            if _is_diaph(e):
                Lc = cfg.dx_dia
                d = e.diam
                S = np.pi * d * d / 4.0
                A_l.append(S)
                dx_l.append(Lc)
                d_l.append(d)
                rl_l.append(0.0)          # fixed after linking (needs local T)
                rw_l.append(0.0)
                rp_l.append(0.0)
                T_l.append(0.0)
                Tw_l.append(0.0)
                cw_l.append(cfg.wall_rho_c * np.pi * d * cfg.wall_thick * Lc)
                mdot_l.append(0.0)
                isdia_l.append(True)
                rac_l.append(_rac_of(e))
                ce_l.append(ei_e)
                cx_l.append(0.5)
                cb_l.append(bi)
                cl_l.append("")
                left_key.append(ka)
                right_key.append(kb)
                l_l.append(-1)
                r_l.append(-1)
                continue
            Leff = e.length + e.end_corr - edge_corr.get(id(e), 0.0)
            # Radiation reactance of an unflanged mouth.  The network loads the
            # tail node with Y_rad = (S/(rho_amb c_amb))/(R + jX), i.e. the
            # reactive part is an inertance in *ambient* impedance units:
            #   p_x = (rho_amb c_amb) X u = w * (0.6133 a) * rho_amb * u.
            # In the duct (local density rho_loc) an inertance is an extra
            # acoustic length Delta with p_x = w * Delta * rho_loc * u, hence
            #   Delta = 0.6133 * a * rho_amb / rho_loc,
            # exact to O(ka^2) of the radiation-impedance expansion (<= 2 % at
            # 300 Hz, 5 % at 500 Hz for this tail).
            if (ka in tail_ids) != (kb in tail_ids):
                T_end = e.T_in if ka in tail_ids else e.T_out
                rho_ratio = ph.density(p_amb, T_amb) / ph.density(p_amb, T_end)
                Leff = Leff + 0.6133 * 0.5 * float(e.diam) * rho_ratio
            n = max(1, int(np.ceil(Leff / cfg.dx)))
            Lc = Leff / n
            is_mono = (kd == "monolith")
            if is_mono:
                from .monolith import monolith_geometry, monolith_alpha
                mg_mono = monolith_geometry(e.Z_params or {})
                S = mg_mono["S_open_m2"]
                d = float(np.sqrt(4.0 * S / np.pi))
            else:
                d = e.diam
                S = np.pi * d * d / 4.0
            base = len(A_l)
            for k in range(n):
                f = (k + 0.5) / n
                Tc = e.T_in + (e.T_out - e.T_in) * f
                c_c = float(ph.c_sound(Tc, gamma))
                if is_mono:
                    al = 0.0
                    al_p = float(monolith_alpha(np.array([cfg.f_ref]), Tc,
                                                mg_mono, p_amb, gamma)[0])
                else:
                    al = float(ph.alpha_viscothermal(np.array([cfg.f_ref]), Tc, d, p_amb, gamma)[0])
                    al_p = 0.0
                    if e.loss_a:
                        al_p = float(ph.packing_attenuation(np.array([cfg.f_ref]), e.loss_a, e.loss_p)[0])
                A_l.append(S)
                dx_l.append(Lc)
                d_l.append(d)
                rl_l.append(2.0 * c_c * (al + al_p))
                rw_l.append(2.0 * c_c * al)
                rp_l.append(2.0 * c_c * al_p)
                T_l.append(Tc)
                Tw_l.append(Tc)
                cw_l.append(cfg.wall_rho_c * np.pi * d * cfg.wall_thick * Lc)
                mdot_l.append(float(e.mdot))
                isdia_l.append(False)
                rac_l.append(0.0)
                ce_l.append(ei_e)
                cx_l.append(f)
                cb_l.append(bi)
                cl_l.append(str(e.label or ""))
                left_key.append(ka)
                right_key.append(kb)
                l_l.append(base + k - 1 if k > 0 else -1)
                r_l.append(base + k + 1 if k < n - 1 else -1)

    n = len(A_l)
    A = np.array(A_l, float)
    dx = np.array(dx_l, float)
    d = np.array(d_l, float)
    r_lin = np.array(rl_l, float)
    r_wall = np.array(rw_l, float)
    r_pack = np.array(rp_l, float)
    T0 = np.array(T_l, float)
    Tw0 = np.array(Tw_l, float)
    cw = np.array(cw_l, float)
    mdot = np.array(mdot_l, float)
    is_dia = np.array(isdia_l, bool)
    rac = np.array(rac_l, float)
    lk = np.array(left_key, int)
    rk = np.array(right_key, int)
    n_nodes = len(node_ids)

    # boundary faces per node: only the free ends of each edge
    faces: dict[int, list] = {}
    for i in range(n):
        if l_l[i] < 0:
            faces.setdefault(lk[i], []).append((i, -1))
        if r_l[i] < 0:
            faces.setdefault(rk[i], []).append((i, +1))

    l = np.array(l_l, int)
    r = np.array(r_l, int)
    jn_cell, jn_side, jn_node = [], [], []
    v_cell, v_side, v_src = [], [], []
    t_cell, t_side, t_diam = [], [], []
    t_geom = []
    wall_cell, wall_side = [], []

    # nodes carrying lumped ODE branches: they must stay explicit junctions
    # (never merged as a straight pipe, never a reflecting dead-end wall)
    lump_nodes: dict[int, list] = {}
    for rec in lump_records:
        lump_nodes.setdefault(rec["node_a"], []).append(rec["label"])
        if rec["node_b"] >= 0:
            lump_nodes.setdefault(rec["node_b"], []).append(rec["label"])

    id_to_key = {v: k for k, v in node_ids.items()}
    n_prim = int(meta.get("n_prim", 3))

    for nid_, flist in faces.items():
        key = id_to_key[nid_]
        has_lump = nid_ in lump_nodes
        if ":" in key:
            bank, nm = key.split(":", 1)
        else:
            bank, nm = "A", key
        if has_lump and (nm in src_names or nm in per_node_tails):
            raise ValueError(
                f"TD grid: lumped element {lump_nodes[nid_][0]!r} is attached "
                f"to boundary node {key!r} ({'valve face' if nm in src_names else 'tail end'}); "
                f"move the lumped branch to an interior node")
        if nm in src_names and len(flist) == 1:
            cell, side = flist[0]
            v_cell.append(cell)
            v_side.append(side)
            ci = int(nm.replace("src", ""))
            v_src.append(bi_of(bank) * n_prim + ci)
            continue
        if nm in per_node_tails:
            tg = per_node_tails[nm][0]
            for cell, side in flist:
                t_cell.append(cell)
                t_side.append(side)
                t_diam.append(float(tg["diam"]))
                y = float(tg.get("y", 0.0))
                if bank == "B":
                    y = -y
                g_obs = _tail_obs_geom(tg, y, params, full)
                g_obs["bank"] = bank
                t_geom.append(g_obs)
            continue
        # degree-2 straight join: one right-face cell and one left-face cell
        # (a node with a lumped element stays an explicit 0-D junction)
        if len(flist) == 2 and not has_lump:
            a, b = flist
            if a[1] == +1 and b[1] == -1:
                r[a[0]] = b[0]
                l[b[0]] = a[0]
                continue
            if a[1] == -1 and b[1] == +1:
                r[b[0]] = a[0]
                l[a[0]] = b[0]
                continue
        if len(flist) == 1 and not has_lump:
            # dead end (single-bank symmetry plane, closed stub, quarter-wave
            # stub): reflecting zero-flux wall u = 0
            cell, side = flist[0]
            wall_cell.append(cell)
            wall_side.append(side)
            continue
        if has_lump and len(flist) == 0:
            raise ValueError(
                f"TD grid: lumped element {lump_nodes[nid_][0]!r} is attached "
                f"to node {key!r} which has no connected duct branch")
        for cell, side in flist:
            jn_cell.append(cell)
            jn_side.append(side)
            jn_node.append(nid_)

    for nd, labs in lump_nodes.items():
        if nd not in faces:
            raise ValueError(
                f"TD grid: lumped element {labs[0]!r} is attached to node "
                f"{id_to_key.get(nd, nd)!r} which has no connected duct branch")

    # ---- diaphragm cells borrow the local temperature / mean flow --------
    if np.any(is_dia):
        nb = np.where(l >= 0, l, r)
        ok = (l >= 0) | (r >= 0)
        m = is_dia & ok
        if np.any(m):
            T0[m] = T0[nb[m]]
            Tw0[m] = Tw0[nb[m]]
            mdot[m] = mdot[nb[m]]
            rho_d = ph.density(p_amb, T0[m])
            r_dia = rac[m] * A[m] / (rho_d * dx[m])
            r_lin[m] = r_dia
            r_wall[m] = r_dia
            r_pack[m] = 0.0
        if np.any(is_dia & ~ok):
            T0[is_dia & ~ok] = p_amb / ph.R_AIR / 1.0  # degenerate isolated cell

    Tw0 = T0.copy() if cfg.t_wall_init == "profile" else np.full(n, T_amb)

    # ---- valve face defaults from the local state -------------------------
    v_cell_a = np.array(v_cell, int)
    v_side_a = np.array(v_side, int)
    v_src_a = np.array(v_src, int)
    if v_cell_a.size:
        v_T = T0[v_cell_a].copy()
        v_rho = ph.density(p_amb, v_T)
        v_p = np.full(v_cell_a.size, p_amb)
    else:
        v_T = v_rho = v_p = np.zeros(0)

    # ---- tail arrays -------------------------------------------------------
    t_cell_a = np.array(t_cell, int)
    t_side_a = np.array(t_side, int)
    t_diam_a = np.array(t_diam, float)
    if t_cell_a.size:
        c_amb = float(ph.c_sound(T_amb, gamma))
        rho_amb = float(ph.density(p_amb, T_amb))
        # the network normalises Z_rad with the *ambient* rho*c:
        # Y_rad = (S/(rho_amb c_amb)) / (R + jX).  The characteristic BC uses
        # the local rho*c from the posterior state, so rescale R by
        # (rho_amb c_amb)/(rho_loc c_loc) to represent the same impedance.
        rho_t = ph.density(p_amb, T0[t_cell_a])
        c_t = float(ph.c_sound(T0[t_cell_a].mean(), gamma)) if t_cell_a.size else c_amb
        t_R = (ph.radiation_impedance_norm(np.array([cfg.f_ref]), t_diam_a, c_amb)[0]
               * (rho_amb * c_amb) / (rho_t * c_t))
        # mean exit velocity per tip: bank mean flow split over its radiating tips
        bank_tails = {}
        for gg in t_geom:
            bank_tails[gg["bank"]] = bank_tails.get(gg["bank"], 0) + 1
        n_tips_bank = max(1, max(bank_tails.values()))
        u_mean = (op.mdot_bank / n_tips_bank) / (rho_t * A[t_cell_a])
        t_umean = u_mean
    else:
        t_R = np.zeros(0)
        t_umean = np.zeros(0)

    mdot_mean = mdot.copy()

    # ---- lumped ODE branch arrays -----------------------------------------
    n_lump = len(lump_records)
    if n_lump:
        lump_M = np.array([r_["M"] for r_ in lump_records], float)
        lump_R = np.array([r_["R"] for r_ in lump_records], float)
        lump_C = np.array([r_["C"] for r_ in lump_records], float)
        lump_node_a = np.array([r_["node_a"] for r_ in lump_records], int)
        lump_node_b = np.array([r_["node_b"] for r_ in lump_records], int)
        lump_kind = [r_["kind"] for r_ in lump_records]
        lump_label = [r_["label"] for r_ in lump_records]
        lump_S0 = np.zeros((n_lump, 2), float)
        # shunt state s1 is the *absolute* cavity pressure; start it at
        # ambient so the initial pressure difference is the local mean only
        for i_, k_ in enumerate(lump_kind):
            if k_ == "shunt":
                lump_S0[i_, 1] = p_amb
        for arr_ in (lump_M, lump_R):
            if np.any(~np.isfinite(arr_)) or np.any(arr_ <= 0.0):
                raise ValueError(
                    "TD grid: non-positive or non-finite lumped branch "
                    "inertance/resistance")
        lump_info = [dict(r_) for r_ in lump_records]
    else:
        lump_M = np.zeros(0)
        lump_R = np.zeros(0)
        lump_C = np.zeros(0)
        lump_node_a = np.zeros(0, int)
        lump_node_b = np.zeros(0, int)
        lump_kind = []
        lump_label = []
        lump_S0 = np.zeros((0, 2))
        lump_info = []

    g = TDGrid(gamma=gamma, n=n, A=A, dx=dx, d=d, r_lin=r_lin,
               r_wall=r_wall, r_pack=r_pack,
               r_darcy=cfg.darcy / (2.0 * d),
               T0=T0, Tw0=Tw0, cw=cw, l=l, r=r,
               jn_cell=np.array(jn_cell, int), jn_side=np.array(jn_side, int),
               jn_node=np.array(jn_node, int), n_nodes=n_nodes,
               v_cell=v_cell_a, v_side=v_side_a, v_src=v_src_a,
               v_rho=v_rho, v_p=v_p, v_T=v_T,
               t_cell=t_cell_a, t_side=t_side_a, t_diam=t_diam_a,
               t_umean=t_umean, t_R=t_R, t_geom=t_geom,
               wall_cell=np.array(wall_cell, int),
               wall_side=np.array(wall_side, int),
               mdot_mean=mdot_mean,
               cell_edge=np.array(ce_l, int), cell_xi=np.array(cx_l, float),
               cell_bank=np.array(cb_l, int), cell_label=list(cl_l),
               p_amb=p_amb, T_amb=T_amb,
               n_lump=n_lump, lump_M=lump_M, lump_R=lump_R, lump_C=lump_C,
               lump_kind=lump_kind, lump_node_a=lump_node_a,
               lump_node_b=lump_node_b, lump_label=lump_label,
               lump_S0=lump_S0, lump_info=lump_info,
               meta={"meta": meta, "cfg": cfg, "op": op,
                     "banks": [b for b, _ in banks], "full": full})
    return g.finalize()


def bi_of(bank):
    return 0 if bank == "A" else 1


def _tail_obs_geom(t, y, params, full):
    """Observer geometry for a tip at lateral position y (mirrors geometry)."""
    sim = params.get("sim", {}) or {}
    mic = sim.get("mic", {}) or {}
    d_mic = float(mic.get("dist", 1.0))
    y_mic = float(mic.get("offset", 0.0))
    z_mic = float(mic.get("height", 0.35))
    tp = params["exhaust"].get("tailpipe", {})
    z_tip = float(tp.get("z_tip", z_mic))
    dy = y - y_mic
    dz = z_tip - z_mic
    r1 = float(np.sqrt(d_mic ** 2 + dy ** 2 + dz ** 2))
    up = z_tip + z_mic
    r2 = float(np.sqrt(d_mic ** 2 + dy ** 2 + up ** 2))
    return {"r": r1, "r2": r2, "cos_g": float(up / r2),
            "cos_d1": float(d_mic / r1), "cos_d2": float(d_mic / r2),
            "y": float(y), "diam": float(t["diam"]), "side": 1.0}


# ---------------------------------------------------------------------------
# synthetic 1-D duct (scheme verification / Sod shock tube)
# ---------------------------------------------------------------------------
def make_uniform_grid(n=400, length=1.0, diam=0.05, gamma=None, bc="open",
                      T0=300.0, p0=None, r_lin=0.0, cfg=None) -> TDGrid:
    """Uniform 1-D duct grid exercising the same rhs/step code.

    bc is "open" (transmissive both ends), "closed" (reflecting walls) or a
    pair ``(left, right)`` of these.  p0 sets the ambient/reference pressure
    used by floors and open boundaries (defaults to 101325 Pa).
    """
    cfg = cfg or TDConfig()
    gamma = float(ph.GAMMA if gamma is None else gamma)
    p0 = float(ph.P_ATM if p0 is None else p0)
    n = int(n)
    A0 = np.pi * diam * diam / 4.0
    A = np.full(n, A0)
    dxv = np.full(n, float(length) / n)
    d = np.full(n, float(diam))
    rl = np.broadcast_to(np.asarray(r_lin, float), (n,)).copy()
    T = np.full(n, float(T0))
    Tw = T.copy()
    P = np.pi * d
    cw = cfg.wall_rho_c * P * cfg.wall_thick * dxv
    l = np.arange(n) - 1
    r = np.arange(n) + 1
    r = np.where(r >= n, -1, r)
    l[0] = -1
    if isinstance(bc, str):
        bcl = bcr = bc
    else:
        bcl, bcr = bc
    wall_cell, wall_side, open_cell, open_side = [], [], [], []
    for side, kind, cell, wl, ws, ol, os in (
            (-1, bcl, 0, wall_cell, wall_side, open_cell, open_side),
            (+1, bcr, n - 1, wall_cell, wall_side, open_cell, open_side)):
        if kind == "closed":
            wl.append(cell)
            ws.append(side)
        elif kind == "open":
            ol.append(cell)
            os.append(side)
        else:
            raise ValueError(f"unknown bc {kind!r}")
    g = TDGrid(gamma=gamma, n=n, A=A, dx=dxv, d=d, r_lin=rl,
               r_darcy=cfg.darcy / (2.0 * d),
               T0=T, Tw0=Tw, cw=cw, l=l, r=r,
               wall_cell=np.array(wall_cell, int),
               wall_side=np.array(wall_side, int),
               open_cell=np.array(open_cell, int),
               open_side=np.array(open_side, int),
               mdot_mean=np.zeros(n),
               p_amb=p0, T_amb=float(T0),
               meta={"cfg": cfg, "synthetic": True, "bc": bc})
    return g.finalize()


def quiescent_state(g, p0=None, u0=0.0):
    """Uniform rest state at ambient pressure and the grid's T0 profile."""
    p0 = g.p_amb if p0 is None else float(p0)
    rho = ph.density(p0, g.T0)
    u = np.full(g.n, float(u0))
    return conserve(rho, u, np.full(g.n, p0), g.gamma)


def steady_state(g, p0=None):
    """Quasi-steady initial state: ambient pressure, T0 profile, mean flow.

    Uses the per-cell mean mass flow parsed from the network edges (split
    correctly at the junctions); jumps in temperature/velocity at area jumps
    are ignored -- this is a warm start, not an equilibrium.
    """
    p0 = g.p_amb if p0 is None else float(p0)
    rho = ph.density(p0, g.T0)
    md = g.mdot_mean if g.mdot_mean is not None else np.zeros(g.n)
    u = md / (rho * g.A)
    return conserve(rho, u, np.full(g.n, p0), g.gamma)


# ---------------------------------------------------------------------------
# right-hand side
# ---------------------------------------------------------------------------
def _port_values(x, t, n_src, default=None):
    if x is None:
        if default is None:
            return None
        return np.full(n_src, float(default))
    if callable(x):
        x = x(t)
    a = np.asarray(x, float)
    if a.ndim == 0:
        return np.full(n_src, float(a))
    if a.size != n_src:
        raise ValueError(f"port array has {a.size} entries, expected {n_src}")
    return a.reshape(n_src)


def _assign_faces(FL, FR, cells, sides, Fm, Fp, Fe):
    if cells.size == 0:
        return
    ml = sides < 0
    if np.any(ml):
        c = cells[ml]
        FL[c, 0] = Fm[ml]
        FL[c, 1] = Fp[ml]
        FL[c, 2] = Fe[ml]
    if np.any(~ml):
        c = cells[~ml]
        FR[c, 0] = Fm[~ml]
        FR[c, 1] = Fp[~ml]
        FR[c, 2] = Fe[~ml]


def tail_face_state(g, rho, u, p, p_min=1.0):
    """Mouth (boundary-face) state of the radiating tail ends.

    Characteristic impedance BC with the real part of the radiation
    impedance: p_f - p_amb = (rho c) R u_f, u_f = Jp/(1+R) with the outgoing
    Riemann invariant Jp = u + (p - p_amb)/(rho c) at the tail cell.  The
    reactive part of Z_rad is carried by the end-correction length added to
    the tail edge in :func:`build_td_grid`.  Returns (rhof, uf, pf) for the
    g.t_cell entries, in the same order as g.t_cell.
    """
    tc = g.t_cell
    rc = rho[tc]
    uc = u[tc]
    pc = np.maximum(p[tc], p_min)
    cc = np.sqrt(g.gamma * pc / rc)
    Jp = uc + (pc - g.p_amb) / (rc * cc)
    R = g.t_R
    uf = Jp / (1.0 + R)
    pf = np.maximum(g.p_amb + R * rc * cc * uf, p_min)
    rhof = rc * np.power(np.maximum(pf / pc, 1e-12), 1.0 / g.gamma)
    return rhof, uf, pf


def rhs(U, g, mdot_ports=None, T_ports=None, Tw=None, cfg=None, t=0.0,
        stats=None, S=None, return_lump=False):
    """Semi-discrete right-hand side dU/dt (and dTw/dt).

    Parameters
    ----------
    U : (n, 3) float64 conserved state per unit area [rho, rho u, rho E]
    g : TDGrid
    mdot_ports : None | scalar | (n_src,) array | callable(t) -> (n_src,)
        Prescribed valve mass inflow [kg/s], positive into the duct.
    T_ports : None | scalar | (n_src,) array | callable(t)
        Inflow stagnation temperature [K]; default ``g.v_T``.
    Tw : (n,) wall temperature [K]; default ``g.Tw`` / ``g.Tw0``.
    cfg : TDConfig; default the one stored in ``g.meta['cfg']``.
    t : float, time passed to callable port inputs.
    stats : optional dict; ``stats['recon_floor']`` and ``stats['state_floor']``
        are incremented by the number of floor trips.

    Returns
    -------
    (dU, dTw) : (n, 3) and (n,) arrays (dTw zeros when cfg.wall_ht is False).
    """
    if cfg is None:
        cfg = g.meta.get("cfg") if isinstance(g.meta, dict) else None
    if cfg is None:
        cfg = TDConfig()
    gamma = float(g.gamma)
    gm1 = gamma - 1.0
    n = g.n
    p_min = cfg.p_floor_frac * g.p_amb
    rho_min = cfg.rho_floor_frac * float(ph.density(g.p_amb, g.T_amb))

    # ---- primitive state (floored) ---------------------------------------
    rho_raw = U[:, 0]
    trip_r = rho_raw < rho_min
    rho = np.maximum(rho_raw, rho_min)
    u = U[:, 1] / rho
    p_raw = gm1 * (U[:, 2] - 0.5 * rho * u * u)
    trip_p = p_raw < p_min
    p = np.maximum(p_raw, p_min)
    if stats is not None:
        stats["state_floor"] = stats.get("state_floor", 0) + int(
            np.count_nonzero(trip_r | trip_p))

    # ---- MUSCL/minmod reconstruction in (rho, u, p) ----------------------
    if cfg.order >= 2:
        inr = (g.l >= 0) & (g.r >= 0)
        s_rho = np.where(inr, _minmod(rho - rho[g.lc], rho[g.rc] - rho), 0.0)
        s_u = np.where(inr, _minmod(u - u[g.lc], u[g.rc] - u), 0.0)
        s_p = np.where(inr, _minmod(p - p[g.lc], p[g.rc] - p), 0.0)
    else:
        s_rho = np.zeros(n)
        s_u = np.zeros(n)
        s_p = np.zeros(n)
    # _L: value at the cell's LEFT face; _R: at its RIGHT face
    rho_L = rho - 0.5 * s_rho
    rho_R = rho + 0.5 * s_rho
    u_L = u - 0.5 * s_u
    u_R = u + 0.5 * s_u
    p_L = p - 0.5 * s_p
    p_R = p + 0.5 * s_p
    tr = (rho_L < rho_min) | (rho_R < rho_min)
    tp = (p_L < p_min) | (p_R < p_min)
    rho_L = np.maximum(rho_L, rho_min)
    rho_R = np.maximum(rho_R, rho_min)
    p_L = np.maximum(p_L, p_min)
    p_R = np.maximum(p_R, p_min)
    if stats is not None:
        stats["recon_floor"] = stats.get("recon_floor", 0) + int(
            np.count_nonzero(tr | tp))

    FL = np.zeros((n, 3))
    FR = np.zeros((n, 3))

    # ---- interior faces ---------------------------------------------------
    iL = g.int_l
    iR = g.int_r
    if iL.size:
        Fm, Fp, Fe = _hllc(rho_R[iL], u_R[iL], p_R[iL],
                           rho_L[iR], u_L[iR], p_L[iR], gamma)
        FR[iL, 0] = Fm
        FR[iL, 1] = Fp
        FR[iL, 2] = Fe
        FL[iR, 0] = Fm
        FL[iR, 1] = Fp
        FL[iR, 2] = Fe

    # ---- closed walls: u = 0, flux [0, p, 0] ------------------------------
    if g.wall_cell.size:
        c = g.wall_cell
        _assign_faces(FL, FR, c, g.wall_side, np.zeros(c.size), p[c], np.zeros(c.size))

    # ---- transmissive ends: interior-state flux ---------------------------
    if g.open_cell.size:
        c = g.open_cell
        Fm, Fp, Fe = _flux3(rho[c], u[c], p[c], gamma)
        _assign_faces(FL, FR, c, g.open_side, Fm, Fp, Fe)

    # ---- valve faces: prescribed mass flux + stagnation enthalpy ----------
    if g.v_cell.size:
        nv = g.v_cell.size
        md = _port_values(mdot_ports, t, g.n_src, default=0.0)
        Tv = _port_values(T_ports, t, g.n_src, default=None)
        m = md[g.v_src]
        T0 = g.v_T if Tv is None else np.maximum(Tv[g.v_src], 1.0)
        vc = g.v_cell
        A_f = np.where(g.v_side < 0, g.Afl[vc], g.Afr[vc])
        rhoc = rho[vc]
        uc = u[vc]
        pc = np.maximum(p[vc], p_min)
        mflux = m / A_f                     # kg/(m^2 s), positive into duct
        Rgas = ph.R_AIR
        cp = gamma * Rgas / gm1
        inflow = mflux >= 0.0
        # static T = T0 - u^2/(2 cp), rho = p/(R T), m = rho u:
        # b u^2 + u - a = 0 with a = m R T0/p, b = m R/(2 cp p)
        b = mflux * Rgas / (2.0 * cp * pc)
        a = mflux * Rgas * T0 / pc
        uf = 2.0 * a / (1.0 + np.sqrt(1.0 + 4.0 * a * b))
        Fm_in = mflux
        Fp_in = mflux * uf + pc
        Fe_in = mflux * cp * T0
        Fm_tr, Fp_tr, Fe_tr = _flux3(rhoc, uc, pc, gamma)
        Fm = np.where(inflow, Fm_in, Fm_tr)
        Fp = np.where(inflow, Fp_in, Fp_tr)
        Fe = np.where(inflow, Fe_in, Fe_tr)
        _assign_faces(FL, FR, vc, g.v_side, Fm, Fp, Fe)

    # ---- radiating tail ends ----------------------------------------------
    if g.t_cell.size:
        rhof, uf, pf = tail_face_state(g, rho, u, p, p_min=p_min)
        Fm, Fp, Fe = _flux3(rhof, uf, pf, gamma)
        _assign_faces(FL, FR, g.t_cell, g.t_side, Fm, Fp, Fe)

    # ---- 0-D junction nodes (linearised characteristics) -------------------
    pJ_n = None
    dS = None
    if g.jn_cell.size:
        jc = g.jn_cell
        js = g.jn_side
        rhoj = rho[jc]
        uj = u[jc]
        pj = p[jc]
        cj = np.sqrt(gamma * pj / rhoj)
        un = js * uj
        w = un + pj / (rhoj * cj)
        Aj = np.where(js < 0, g.Afl[jc], g.Afr[jc])
        num = np.zeros(g.n_nodes)
        den = np.zeros(g.n_nodes)
        np.add.at(num, g.jn_node, Aj * rhoj * w)
        np.add.at(den, g.jn_node, Aj / cj)
        if g.n_lump:
            # Lumped ODE branches draw/supply mass at their junction nodes.
            # S = sum_j A_j rho_j u_f,j = num - p den is the net mass flow
            # from the duct faces *into* the node, so continuity reads
            # S - rho_node*qnet = 0 (qnet = net volume flow out of the node
            # into lumped branches: +Q at a, -Q at b for a series branch).
            S_ = g.lump_S0 if S is None else np.asarray(S, float)
            Q_ = S_[:, 0]
            qnet = np.zeros(g.n_nodes)
            np.add.at(qnet, g.lump_node_a, Q_)
            ser = g.lump_node_b >= 0
            if np.any(ser):
                np.add.at(qnet, g.lump_node_b[ser], -Q_[ser])
            rnum = np.zeros(g.n_nodes)
            rden = np.zeros(g.n_nodes)
            np.add.at(rnum, g.jn_node, Aj * rhoj)
            np.add.at(rden, g.jn_node, Aj)
            rho_ref = float(ph.density(g.p_amb, g.T_amb))
            rho_n = np.where(rden > 0.0, rnum / np.maximum(rden, 1e-300),
                             rho_ref)
            pJ_n = np.where(den > 0.0,
                            (num - rho_n * qnet) / np.maximum(den, 1e-300),
                            g.p_amb)
        else:
            pJ_n = np.where(den > 0.0, num / np.maximum(den, 1e-300), g.p_amb)
        pJ_n = np.maximum(pJ_n, p_min)
        pJ = pJ_n[g.jn_node]
        un_f = w - pJ / (rhoj * cj)
        u_f = js * un_f
        Fm = rhoj * u_f
        Fp = rhoj * u_f * u_f + pJ
        # Energy: a 0-D node cannot store energy, so the net stagnation-enthalpy
        # flux over its faces must vanish.  Use a common mixing stagnation
        # temperature (mass-weighted over the branches flowing into the node)
        # for every branch; with sum_j A_j Fm_j = 0 this gives
        # sum_j A_j Fe_j = cp T_mix sum_j A_j Fm_j = 0 to round-off.
        h0j = (gamma / gm1) * pj / rhoj + 0.5 * uj * uj
        T0j = h0j / (gamma * ph.R_AIR / gm1)
        mf = Aj * Fm
        pos = mf > 0.0
        mp = np.zeros(g.n_nodes)
        ep = np.zeros(g.n_nodes)
        np.add.at(mp, g.jn_node, np.where(pos, mf, 0.0))
        np.add.at(ep, g.jn_node, np.where(pos, mf * T0j, 0.0))
        # fallback for a node with no inflow: mass-flux-weighted mean T0
        ma = np.zeros(g.n_nodes)
        ea = np.zeros(g.n_nodes)
        np.add.at(ma, g.jn_node, np.abs(mf))
        np.add.at(ea, g.jn_node, np.abs(mf) * T0j)
        Tmix = np.where(mp > 0.0, ep / np.maximum(mp, 1e-300),
                        np.where(ma > 0.0, ea / np.maximum(ma, 1e-300),
                                 (gamma * ph.R_AIR / gm1) * 1.0))
        Fe = Fm * (gamma * ph.R_AIR / gm1) * Tmix[g.jn_node]
        _assign_faces(FL, FR, jc, js, Fm, Fp, Fe)

        # ---- lumped ODE branch derivatives (advanced inside RK2) ----------
        if g.n_lump:
            dS = np.zeros_like(S_)
            pa = pJ_n[g.lump_node_a]
            v1 = S_[:, 1]
            drive = pa - v1
            if np.any(ser):
                pb = pJ_n[g.lump_node_b[ser]]
                drive = drive.copy()
                drive[ser] = pa[ser] - pb - v1[ser]
            dS[:, 0] = (drive - g.lump_R * Q_) / g.lump_M
            fin = np.isfinite(g.lump_C)
            if np.any(fin):
                dS[fin, 1] = Q_[fin] / g.lump_C[fin]

    # ---- cell update ------------------------------------------------------
    A = g.A
    dx = g.dx
    vol = A * dx
    dU = -(g.Afr[:, None] * FR - g.Afl[:, None] * FL) / vol[:, None]
    # pressure-area source (uses the same face areas -> well balanced)
    dU[:, 1] += p * (g.Afr - g.Afl) / vol
    # linear damping: wall/diaphragm part acts on the full momentum rho*u;
    # absorber packing attenuation is a liner loss that in the FD network acts
    # on acoustic waves only, not as a drag on the mean flow, so it is applied
    # to the momentum perturbation (rho*u - mdot_ref/A).  mdot_ref is the
    # operating-point mean flow scaled by the instantaneous total valve
    # inflow fraction, so a shut-off state (mdot_ports = 0 / None) has
    # mdot_ref = 0 and a static uniform state is exactly well balanced
    # (dU = 0) while a running engine keeps its mean momentum undamped.
    if np.any(g.r_lin != 0.0):
        mom = rho * u
        if (cfg.damp_pack_on_perturbation and g.r_pack is not None
                and g.r_wall is not None and g.mdot_mean is not None):
            factor = 0.0
            if mdot_ports is not None and g.v_cell.size:
                md_all = _port_values(mdot_ports, t, g.n_src, default=0.0)
                mean_total = float(np.sum(g.mdot_mean[g.v_cell]))
                if mean_total > 0.0 and np.sum(md_all[g.v_src]) > 0.0:
                    factor = 1.0
            mean_mom = factor * g.mdot_mean / A
            if cfg.loss_split and g.p_mean is not None:
                # Dispersion-exact loss split.  With a momentum drag r and a
                # pressure sink s acting on the perturbation about the
                # operating point the linear wave equation is
                #   p_tt - c^2 p_xx + (r+s) p_t + r s p = 0,
                # whose dispersion is k c = w - i c alpha with wave impedance
                # rho c exactly when r = s = c*alpha = r_lin/2.  That is the
                # network's transmission line (k = w/c - i alpha, Z = rho c:
                # see network._seg_matrix).  A momentum drag alone instead
                # gives k c = sqrt(w^2 - i w r) and Z = i w rho/(i w + r/2):
                # once r/w ~ 1 (the packed sections, r ~ w at 150-300 Hz) the
                # phase runs fast, the impedance drops, and junction/boundary
                # reflections are wrong.
                # The operating-point friction is kept *unchanged* (it is the
                # part that holds the mean state): only half of r_lin is
                # taken out of the momentum perturbation and put into the
                # pressure sink, both of which vanish at mom = mom_ref and
                # p = p_mean.
                mom_ref = g.mom_mean if g.mom_mean is not None else mean_mom
                dU[:, 1] -= (g.r_wall * mom + g.r_pack * (mom - mean_mom)
                             - 0.5 * g.r_lin * (mom - mom_ref))
                dU[:, 2] -= 0.5 * g.r_lin * (p - g.p_mean) / (gamma - 1.0)
            else:
                dU[:, 1] -= (g.r_wall * mom
                             + g.r_pack * (mom - mean_mom))
        else:
            if cfg.loss_split and g.p_mean is not None:
                mom_ref = g.mom_mean if g.mom_mean is not None else np.zeros(n)
                dU[:, 1] -= (g.r_lin * mom
                             - 0.5 * g.r_lin * (mom - mom_ref))
                dU[:, 2] -= 0.5 * g.r_lin * (p - g.p_mean) / (gamma - 1.0)
            else:
                dU[:, 1] -= g.r_lin * mom
    # optional relaxation drag toward the operating-point mean momentum (used
    # only by steady_operating_point): it vanishes identically when the local
    # momentum equals the grid's mean-flow field, so it does not change the
    # stationary solution of the plain rhs, it only damps acoustic transients.
    if cfg.extra_drag and g.mdot_mean is not None:
        dU[:, 1] -= cfg.extra_drag * (rho * u - g.mdot_mean / A)
    # quadratic Darcy friction
    if np.any(g.r_darcy != 0.0):
        Tgas = p / (rho * ph.R_AIR)
        mu = ph.dynamic_viscosity(Tgas)
        Re = rho * np.abs(u) * g.d / np.maximum(mu, 1e-30)
        fD = np.where(Re < 2300.0, 64.0 / np.maximum(Re, 1e-12),
                      _haaland(Re, cfg.darcy_rel_rough))
        dU[:, 1] -= g.r_darcy * fD * rho * np.abs(u) * u

    # ---- wall heat transfer -----------------------------------------------
    dTw = np.zeros(n)
    if cfg.wall_ht:
        if Tw is None:
            Tw = g.Tw if g.Tw is not None else g.Tw0
        Tgas = p / (rho * ph.R_AIR)
        mu = ph.dynamic_viscosity(Tgas)
        cp = gamma * ph.R_AIR / gm1
        kg = mu * cp / ph.PR
        Re = rho * np.abs(u) * g.d / np.maximum(mu, 1e-30)
        Nu = np.maximum(0.023 * np.power(Re, 0.8) * ph.PR ** 0.4, 3.66)
        h = Nu * kg / g.d
        q = h * (Tgas - Tw)                       # W/m^2, gas -> wall
        PA = g.P / A
        dU[:, 2] -= PA * q
        dTw = (g.P * dx * (q + cfg.h_o * (g.T_amb - Tw))) / np.maximum(g.cw, 1e-30)
    if return_lump:
        if dS is None:
            dS = np.zeros((g.n_lump, 2))
        return dU, dTw, dS
    return dU, dTw


# ---------------------------------------------------------------------------
# time integration
# ---------------------------------------------------------------------------
def enforce_floors(U, gamma, rho_min, p_min):
    """Clip cell rho/p to the floors; return (U, n_rho_trips, n_p_trips)."""
    rho_raw = U[:, 0]
    trip_r = rho_raw < rho_min
    rho = np.maximum(rho_raw, rho_min)
    u = U[:, 1] / rho
    p_raw = (gamma - 1.0) * (U[:, 2] - 0.5 * rho * u * u)
    trip_p = p_raw < p_min
    p = np.maximum(p_raw, p_min)
    nr = int(np.count_nonzero(trip_r))
    np_ = int(np.count_nonzero(trip_p))
    if nr or np_:
        Un = U.copy()
        Un[:, 0] = rho
        Un[:, 2] = p / (gamma - 1.0) + 0.5 * rho * u * u
        return Un, nr, np_
    return U, 0, 0


def _lump_junction_info(g, U, cfg):
    """Junction pressure/weights used by the lumped-branch integrator.

    Returns ``(p0, wa, wb, rate)`` where ``p0`` is the duct-only 0-D junction
    pressure (qnet = 0), ``wa``/``wb`` are rho_n/den at the a/b endpoints and
    ``rate`` is the linear relaxation rate of each branch.  den = sum A/c is
    the characteristic admittance of the duct faces meeting at a node.
    """
    gamma = float(g.gamma)
    rho, u, p = primitives(U, gamma, 0.0, 3e-12)
    jc = g.jn_cell
    js = g.jn_side
    rj = rho[jc]
    pj = np.maximum(p[jc], cfg.p_floor_frac * g.p_amb)
    cj = np.sqrt(gamma * pj / np.maximum(rj, 1e-30))
    Aj = np.where(js < 0, g.Afl[jc], g.Afr[jc])
    num = np.zeros(g.n_nodes)
    den = np.zeros(g.n_nodes)
    np.add.at(num, g.jn_node, Aj * rj * (js * u[jc] + pj / (rj * cj)))
    np.add.at(den, g.jn_node, Aj / cj)
    p0 = np.where(den > 0.0, num / np.maximum(den, 1e-300), g.p_amb)
    rnum = np.zeros(g.n_nodes)
    rden = np.zeros(g.n_nodes)
    np.add.at(rnum, g.jn_node, Aj * rj)
    np.add.at(rden, g.jn_node, Aj)
    rho_ref = float(ph.density(g.p_amb, g.T_amb))
    rho_n = np.where(rden > 0.0, rnum / np.maximum(rden, 1e-300), rho_ref)
    ia = g.lump_node_a
    wa = np.where(den[ia] > 0.0,
                  rho_n[ia] / np.maximum(den[ia], 1e-300), 0.0)
    nb = g.lump_node_b
    ser = nb >= 0
    wb = np.zeros(g.n_lump)
    if np.any(ser):
        ib = nb[ser]
        wb[ser] = np.where(den[ib] > 0.0,
                           rho_n[ib] / np.maximum(den[ib], 1e-300), 0.0)
    rate = (g.lump_R + wa + wb) / np.maximum(g.lump_M, 1e-30)
    return p0, wa, wb, rate


def _lump_cn_solve(S, n_nodes, na, nb, M, R, C, p0, wa, wb, dt_vec):
    """Core Crank-Nicolson lumped-state solve on local node indices.

    ``dt_vec`` is a scalar or a per-branch (per-lump) array; batch_step passes
    one dt per frame block.  Extracted so both the single-frame step() and the
    stacked multi-frame batch_step() use the same algebra.
    """
    nl = len(M)
    idx = np.arange(nl)
    ser = np.asarray(nb) >= 0
    L = np.zeros((int(n_nodes), nl))
    ai = np.asarray(na, int)
    bi = np.where(ser, np.asarray(nb, int), 0)
    L[ai, idx] += 1.0
    if np.any(ser):
        L[bi[ser], idx[ser]] -= 1.0
    B = np.asarray(wa)[:, None] * L[ai, :]
    if np.any(ser):
        B -= np.asarray(wb)[:, None] * L[bi, :]
    P0 = np.asarray(p0)[ai].copy()
    if np.any(ser):
        P0[ser] -= np.asarray(p0)[bi[ser]]
    M = np.asarray(M, float)
    C = np.asarray(C, float)
    R = np.asarray(R, float)
    dt = np.broadcast_to(np.asarray(dt_vec, float), (nl,))
    fin = np.isfinite(C) & (C > 0.0)
    Qo = S[:, 0]
    pc_o = S[:, 1]
    A = np.diag(M / dt + 0.5 * R) + 0.5 * B
    if np.any(fin):
        fi = idx[fin]
        A[fi, fi] += 0.25 * dt[fin] / C[fin]
    rhs = (M / dt) * Qo - 0.5 * R * Qo - 0.5 * (B @ Qo) + P0
    if np.any(fin):
        rhs[fin] -= pc_o[fin] + 0.25 * dt[fin] * Qo[fin] / C[fin]
    Qn = np.linalg.solve(A, rhs)
    Sn = S.copy()
    Sn[:, 0] = Qn
    if np.any(fin):
        Sn[fin, 1] = pc_o[fin] + 0.5 * dt[fin] * (Qo[fin] + Qn[fin]) / C[fin]
    return Sn


def _lump_implicit_stage(S, g, dt, p0, wa, wb):
    """Crank-Nicolson update of all lumped-branch states on grid ``g``.

    The junction feedback matrix B[i,j] = wa_i L[a_i,j] - wb_i L[b_i,j]
    enforces p_node = p0 - rho_n qnet / den exactly at the end of the step,
    which is what makes the stiff series perforate branches (M ~ 0.4,
    R ~ 180, rho_n/den ~ 4e4) stable at the acoustic CFL dt ~ 1e-5 s.
    """
    return _lump_cn_solve(S, g.n_nodes, g.lump_node_a, g.lump_node_b,
                          g.lump_M, g.lump_R, g.lump_C, p0, wa, wb, dt)


def step(U, Tw, dt, g, mdot_ports=None, T_ports=None, cfg=None, t=0.0,
         stats=None, S=None, return_lump=False):
    """One SSP-RK2 (Heun) step of the coupled (U, Tw[, S]) system.

    Returns (U_new, Tw_new, info) where info counts floor trips:
    ``state_floor``, ``recon_floor``, ``update_floor``.  With
    ``return_lump=True`` also returns the updated lumped-branch state S.
    """
    if cfg is None:
        cfg = g.meta.get("cfg") if isinstance(g.meta, dict) else None
    if cfg is None:
        cfg = TDConfig()
    if Tw is None:
        Tw = g.Tw if g.Tw is not None else g.Tw0
    info = {"state_floor": 0, "recon_floor": 0, "update_floor": 0}
    gamma = float(g.gamma)
    p_min = cfg.p_floor_frac * g.p_amb
    rho_min = cfg.rho_floor_frac * float(ph.density(g.p_amb, g.T_amb))

    if g.n_lump or return_lump:
        if S is None:
            S = g.lump_S0
        S = np.asarray(S, float)
        stiff_lump = False
        if g.n_lump and g.jn_cell.size:
            _p0, _wa, _wb, _rate = _lump_junction_info(g, U, cfg)
            # SSP-RK2 explicit real-axis stability margin; when the stiff
            # junction coupling would exceed it, integrate the lumped states
            # with the implicit Euler stage and hold them at the stage value
            # during the two acoustic RK2 sub-stages.  Non-stiff grids
            # (pure Helmholtz/lumped shunt, graph stubs) keep the original
            # explicit Heun update bit-for-bit.
            stiff_lump = bool(np.max(_rate) * dt > 0.25)
        if stiff_lump:
            S_imp = _lump_implicit_stage(S, g, dt, _p0, _wa, _wb)
            dU1, dTw1, _dS1 = rhs(U, g, mdot_ports, T_ports, Tw, cfg, t=t,
                                  stats=info, S=S_imp, return_lump=True)
            U1 = U + dt * dU1
            Tw1 = Tw + dt * dTw1
            U1, nr, np_ = enforce_floors(U1, gamma, rho_min, p_min)
            dU2, dTw2, _dS2 = rhs(U1, g, mdot_ports, T_ports, Tw1, cfg,
                                  t=t + dt, stats=info, S=S_imp,
                                  return_lump=True)
            U2 = 0.5 * (U + U1 + dt * dU2)
            Tw2 = 0.5 * (Tw + Tw1 + dt * dTw2)
            S2 = S_imp
            U2, nr2, np2 = enforce_floors(U2, gamma, rho_min, p_min)
            info["update_floor"] = nr + np_ + nr2 + np2
            if stats is not None:
                for k, v in info.items():
                    stats[k] = stats.get(k, 0) + v
                stats["steps"] = stats.get("steps", 0) + 1
            if return_lump:
                return U2, Tw2, info, S2
            return U2, Tw2, info
        dU1, dTw1, dS1 = rhs(U, g, mdot_ports, T_ports, Tw, cfg, t=t,
                             stats=info, S=S, return_lump=True)
        U1 = U + dt * dU1
        Tw1 = Tw + dt * dTw1
        U1, nr, np_ = enforce_floors(U1, gamma, rho_min, p_min)
        S1 = S + dt * dS1
        dU2, dTw2, dS2 = rhs(U1, g, mdot_ports, T_ports, Tw1, cfg, t=t + dt,
                             stats=info, S=S1, return_lump=True)
        U2 = 0.5 * (U + U1 + dt * dU2)
        Tw2 = 0.5 * (Tw + Tw1 + dt * dTw2)
        S2 = 0.5 * (S + S1 + dt * dS2)
        U2, nr2, np2 = enforce_floors(U2, gamma, rho_min, p_min)
        info["update_floor"] = nr + np_ + nr2 + np2
        if stats is not None:
            for k, v in info.items():
                stats[k] = stats.get(k, 0) + v
            stats["steps"] = stats.get("steps", 0) + 1
        if return_lump:
            return U2, Tw2, info, S2
        return U2, Tw2, info

    dU1, dTw1 = rhs(U, g, mdot_ports, T_ports, Tw, cfg, t=t, stats=info)
    U1 = U + dt * dU1
    Tw1 = Tw + dt * dTw1
    U1, nr, np_ = enforce_floors(U1, gamma, rho_min, p_min)
    dU2, dTw2 = rhs(U1, g, mdot_ports, T_ports, Tw1, cfg, t=t + dt, stats=info)
    U2 = 0.5 * (U + U1 + dt * dU2)
    Tw2 = 0.5 * (Tw + Tw1 + dt * dTw2)
    U2, nr2, np2 = enforce_floors(U2, gamma, rho_min, p_min)
    info["update_floor"] = nr + np_ + nr2 + np2
    if stats is not None:
        for k, v in info.items():
            stats[k] = stats.get(k, 0) + v
        stats["steps"] = stats.get("steps", 0) + 1
    if return_lump:
        return U2, Tw2, info, g.lump_S0.copy()
    return U2, Tw2, info


def dt_cfl(g, U=None, cfl=None, cfg=None):
    """CFL time step of the grid-local maximum wave speed.

    With U=None the sound speed from the grid's initial temperature profile is
    used (u = 0).
    """
    if cfg is None:
        cfg = g.meta.get("cfg") if isinstance(g.meta, dict) else None
    if cfg is None:
        cfg = TDConfig()
    cfl = cfg.cfl if cfl is None else float(cfl)
    if U is not None:
        rho, u, p = primitives(U, g.gamma, 0.0, 3e-12)
        c = np.sqrt(g.gamma * np.maximum(p, 0.0) / np.maximum(rho, 1e-30))
        lam = np.abs(u) + c
    else:
        rho = None
        c = np.sqrt(g.gamma * ph.R_AIR * g.T0)
        lam = c
    dt = float(np.min(cfl * g.dx / np.maximum(lam, 1e-12)))
    # Lumped ODE branches are integrated implicitly inside step() when their
    # junction relaxation rate (R + rho_n/den_a [+ rho_n/den_b])/M times dt
    # exceeds the explicit SSP-RK2 real-axis stability margin, so dt_cfl is
    # the acoustic CFL only (no lumped stiffness cap here).
    return dt


def substeps(dt_sample, dt_max):
    """Smallest integer n with dt_sample/n <= dt_max."""
    return int(max(1, np.ceil(float(dt_sample) / max(float(dt_max), 1e-30) - 1e-12)))


def advance(U, Tw, g, dt, n_steps, mdot_ports=None, T_ports=None, cfg=None,
            t0=0.0, stats=None, S=None, return_lump=False):
    """Fixed-dt loop of :func:`step`; returns (U, Tw, t, stats[, S])."""
    if stats is None:
        stats = {}
    t = float(t0)
    if g.n_lump or return_lump:
        if S is None:
            S = g.lump_S0.copy()
        S = np.asarray(S, float)
        for _ in range(int(n_steps)):
            U, Tw, _info, S = step(U, Tw, dt, g, mdot_ports, T_ports, cfg,
                                   t=t, stats=stats, S=S, return_lump=True)
            t += dt
        if return_lump:
            return U, Tw, t, stats, S
        return U, Tw, t, stats
    for _ in range(int(n_steps)):
        U, Tw, _info = step(U, Tw, dt, g, mdot_ports, T_ports, cfg, t=t,
                            stats=stats)
        t += dt
    if return_lump:
        return U, Tw, t, stats, S
    return U, Tw, t, stats


# ---------------------------------------------------------------------------
# diagnostics: grid sanity
# ---------------------------------------------------------------------------
def grid_stats(g):
    """Structural summary / sanity checks of a TDGrid."""
    n = g.n
    bfaces = []
    for cells, sides in ((g.v_cell, g.v_side), (g.t_cell, g.t_side),
                         (g.jn_cell, g.jn_side), (g.wall_cell, g.wall_side),
                         (g.open_cell, g.open_side)):
        for c, s in zip(np.asarray(cells, int), np.asarray(sides, int)):
            bfaces.append((int(c), int(s)))
    dup = len(bfaces) - len(set(bfaces))
    # union-find connectivity over cells: interior links + junction node groups
    par = list(range(n))

    def find(i):
        while par[i] != i:
            par[i] = par[par[i]]
            i = par[i]
        return i

    def union(i, j):
        a, b = find(i), find(j)
        if a != b:
            par[b] = a

    for i in range(n):
        if g.r[i] >= 0:
            union(i, int(g.r[i]))
    if g.jn_cell.size:
        for node in np.unique(g.jn_node):
            cells = g.jn_cell[g.jn_node == node]
            for c in cells[1:]:
                union(int(cells[0]), int(c))
    if getattr(g, "n_lump", 0) and g.jn_cell.size:
        # cells on opposite sides of a lumped branch are flow-connected through
        # that branch even though no duct face links them
        ncell = {}
        for node, c in zip(g.jn_node, g.jn_cell):
            ncell.setdefault(int(node), int(c))
        for a, b in zip(g.lump_node_a, g.lump_node_b):
            a, b = int(a), int(b)
            if a in ncell and b in ncell:
                union(ncell[a], ncell[b])
    comps = len({find(i) for i in range(n)})
    return {
        "n_cells": int(n),
        "n_nodes": int(g.n_nodes),
        "n_valve": int(g.v_cell.size),
        "n_tail": int(g.t_cell.size),
        "n_junction_faces": int(g.jn_cell.size),
        "n_junction_nodes": int(len(np.unique(g.jn_node))) if g.jn_cell.size else 0,
        "n_wall": int(g.wall_cell.size),
        "n_open": int(g.open_cell.size),
        "n_interior_faces": int(g.int_l.size),
        "dx_min": float(g.dx.min()),
        "dx_max": float(g.dx.max()),
        "n_src": int(g.n_src),
        "duplicate_boundary_faces": int(dup),
        "n_components": int(comps),
        "connected": bool(comps == 1),
    }


# ---------------------------------------------------------------------------
# tail probes / harmonic extraction
# ---------------------------------------------------------------------------
def tail_state(g, U):
    """Tail-cell probe: returns (p_tail, Um_tail), both shape (n_tail,)."""
    if g.t_cell.size == 0:
        return np.zeros(0), np.zeros(0)
    cfg = g.meta.get("cfg", TDConfig()) if isinstance(g.meta, dict) else TDConfig()
    p_floor = cfg.p_floor_frac * g.p_amb
    # p_min is the pressure floor; the density floor stays tiny so the probe does
    # not clamp physical densities (the old positional call put p_floor into rho_min
    # and biased p_tail by +0.16 %).
    rho, u, p = primitives(U, g.gamma, p_min=p_floor, rho_min=1e-9)
    c = g.t_cell
    return p[c], rho[c] * u[c] * g.A[c]


def extract_harmonics(x, t, f_cycle, n_max):
    """Project a periodic signal onto orders n = 0..n_max at f_cycle.

    x : (..., N) samples at times t (N,) covering one cycle.
    Returns complex (..., n_max + 1) peak amplitudes:
    A_n = 2/N sum_k x(t_k) exp(-i n 2 pi f_cycle t_k)  for n >= 1;
    A_0 is the cycle mean (1/N sum x), not 2/N of it.
    """
    x = np.asarray(x, float)
    t = np.asarray(t, float)
    N = t.size
    n = np.arange(n_max + 1)
    E = np.exp(-1j * 2.0 * np.pi * f_cycle * np.outer(n, t))    # (n_max+1, N)
    A = (2.0 / N) * (x @ E.T)
    A[..., 0] = x.mean(axis=-1)
    return A


def periodicity_residual(p_prev, p_cur):
    """max|p(t+T)-p(t)| / p'_rms for consecutive cycles.

    p_prev, p_cur : (..., N) samples of two consecutive cycles. Returns
    array shaped (...,) (scalar for a 1-D input).
    """
    p_prev = np.asarray(p_prev, float)
    p_cur = np.asarray(p_cur, float)
    dp = np.max(np.abs(p_cur - p_prev), axis=-1)
    ac = p_cur - p_cur.mean(axis=-1, keepdims=True)
    rms = np.sqrt(np.mean(ac * ac, axis=-1))
    return dp / np.maximum(rms, 1e-30)


# ---------------------------------------------------------------------------
# Sod shock tube (same rhs/step code path)
# ---------------------------------------------------------------------------
def _sod_pstar(gamma, rhoL, pL, uL, rhoR, pR, uR):
    cL = np.sqrt(gamma * pL / rhoL)
    cR = np.sqrt(gamma * pR / rhoR)

    def fk(p, rho, pK, cK):
        if p > pK:
            A = 2.0 / ((gamma + 1.0) * rho)
            B = (gamma - 1.0) / (gamma + 1.0) * pK
            return (p - pK) * np.sqrt(A / (p + B))
        return 2.0 * cK / (gamma - 1.0) * ((p / pK) ** ((gamma - 1.0) / (2.0 * gamma)) - 1.0)

    def F(p):
        return fk(p, rhoL, pL, cL) + fk(p, rhoR, pR, cR) + uR - uL

    lo, hi = 1e-8, 1e3 * max(pL, pR)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if F(mid) > 0.0:
            hi = mid
        else:
            lo = mid
    p = 0.5 * (lo + hi)
    u = 0.5 * (uL + uR) + 0.5 * (fk(p, rhoR, pR, cR) - fk(p, rhoL, pL, cL))
    return p, u, cL, cR


def sod_exact(x, t, gamma=1.4, left=(1.0, 1.0, 0.0), right=(0.125, 0.1, 0.0),
              x0=0.5):
    """Exact Sod Riemann solution at time t (Toro, ch. 4)."""
    rhoL, pL, uL = left
    rhoR, pR, uR = right
    x = np.asarray(x, float)
    p_star, u_star, cL, cR = _sod_pstar(gamma, rhoL, pL, uL, rhoR, pR, uR)
    rho_sL = rhoL * (p_star / pL) ** (1.0 / gamma)
    rho_sR = rhoR * ((p_star / pR + (gamma - 1.0) / (gamma + 1.0))
                     / ((gamma - 1.0) / (gamma + 1.0) * p_star / pR + 1.0))
    c_sL = cL * (p_star / pL) ** ((gamma - 1.0) / (2.0 * gamma))
    S_head = uL - cL
    S_tail = u_star - c_sL
    S_shock = uR + cR * np.sqrt((gamma + 1.0) / (2.0 * gamma) * p_star / pR
                                + (gamma - 1.0) / (2.0 * gamma))
    xi = (x - x0) / t
    rho = np.empty_like(x)
    u = np.empty_like(x)
    p = np.empty_like(x)
    # left rarefaction / star-left / star-right / right state
    for i, s in enumerate(xi):
        if s <= u_star:
            if s <= S_head:
                rho[i], u[i], p[i] = rhoL, uL, pL
            elif s <= S_tail:
                # centered rarefaction: lambda_1 = u - c = s, and
                # u + 2c/(gamma-1) = 2 cL/(gamma-1)
                cc = (2.0 * cL - (gamma - 1.0) * s) / (gamma + 1.0)
                uu = s + cc
                u[i] = uu
                rho[i] = rhoL * (cc / cL) ** (2.0 / (gamma - 1.0))
                p[i] = pL * (cc / cL) ** (2.0 * gamma / (gamma - 1.0))
            else:
                rho[i], u[i], p[i] = rho_sL, u_star, p_star
        else:
            if s >= S_shock:
                rho[i], u[i], p[i] = rhoR, uR, pR
            else:
                rho[i], u[i], p[i] = rho_sR, u_star, p_star
    return rho, u, p, {"p_star": p_star, "u_star": u_star, "rho_sL": rho_sL,
                       "rho_sR": rho_sR, "S_head": S_head, "S_tail": S_tail,
                       "S_shock": S_shock}


def sod_tube_test(n=400, order=2, t_end=0.2, cfl=0.4, gamma=1.4, length=1.0,
                  diam=0.05, left=(1.0, 1.0, 0.0), right=(0.125, 0.1, 0.0),
                  cfg=None, plateau_margin=5):
    """Run the Sod shock tube with make_uniform_grid + rhs/step.

    Returns a dict with cell-centre arrays, exact solution, L1 errors,
    plateau overshoot, positivity and floor-trip counts.

    ``overshoot_frac`` is the largest |rho - rho_exact| on the four constant
    plateaus (left, star-left, star-right, right) divided by the initial
    density jump, excluding a transition band around each wave (rarefaction
    head/tail, contact, shock) of width ``max(plateau_margin * dx, 0.02 *
    length)`` so the finite width of the smeared contact/shock does not count
    as overshoot (the 2 % floor makes the metric resolution independent);
    ``post_shock_osc`` is the peak-to-peak density variation on the star-right
    (post-shock) plateau.
    """
    cfg = cfg or TDConfig(order=order, wall_ht=False, cfl=cfl, darcy=0.0)
    cfg.order = int(order)
    cfg.wall_ht = False
    cfg.cfl = float(cfl)
    g = make_uniform_grid(n=n, length=length, diam=diam, gamma=gamma,
                          bc="open", T0=1.0, p0=left[1], r_lin=0.0, cfg=cfg)
    x = (np.arange(n) + 0.5) * (length / n)
    rho0 = np.where(x < 0.5, left[0], right[0])
    u0 = np.where(x < 0.5, left[2], right[2])
    p0 = np.where(x < 0.5, left[1], right[1])
    U = conserve(rho0, u0, p0, gamma)
    Tw = g.Tw0.copy()
    stats = {}
    t = 0.0
    while t < t_end - 1e-12:
        dt = dt_cfl(g, U, cfl, cfg)
        if t + dt > t_end:
            dt = t_end - t
        U, Tw, _info = step(U, Tw, dt, g, None, None, cfg, t=t, stats=stats)
        t += dt
    rho, u, p = primitives(U, gamma, 0.0, 1e-12)
    re, ue, pe, ex = sod_exact(x, t_end, gamma, left, right)
    l1_rho = float(np.mean(np.abs(rho - re)))
    l1_p = float(np.mean(np.abs(p - pe)))
    # plateau overshoot: deviation from the exact constant-state plateaus;
    # exclude a margin around every wave (rarefaction head/tail, contact,
    # shock) so the diffused contact transition is not counted as overshoot.
    dxc = length / n
    xc = 0.5 + ex["u_star"] * t_end
    xsh = 0.5 + ex["S_shock"] * t_end
    xhd = 0.5 + ex["S_head"] * t_end
    xtail = 0.5 + ex["S_tail"] * t_end
    margin = max(plateau_margin * dxc, 0.02 * length)
    plats = {
        "left": x < xhd - margin,
        "star_left": (x > xtail + margin) & (x < xc - margin),
        "star_right": (x > xc + margin) & (x < xsh - margin),
        "right": x > xsh + margin,
    }
    jump = abs(left[0] - right[0])
    over = 0.0
    over_p = 0.0
    for pm in plats.values():
        if np.any(pm):
            over = max(over, float(np.max(np.abs(rho[pm] - re[pm])) / jump))
            over_p = max(over_p, float(np.max(np.abs(p[pm] - pe[pm])) / ex["p_star"]))
    osc = 0.0
    if np.any(plats["star_right"]):
        sr = rho[plats["star_right"]]
        osc = float((sr.max() - sr.min()) / jump)
    return {"x": x, "rho": rho, "u": u, "p": p, "rho_exact": re, "u_exact": ue,
            "p_exact": pe, "l1_rho": l1_rho, "l1_p": l1_p,
            "overshoot_frac": over, "overshoot_p_frac": over_p,
            "post_shock_osc": osc,
            "min_rho": float(rho.min()), "min_p": float(p.min()),
            "floors": dict(stats), "n_steps": int(stats.get("steps", 0)),
            "exact": ex}


def sod_l1_order(ns=(100, 200, 400), order=2, key="l1_rho", **kw):
    """Measured L1 convergence order of the Sod test (returns errors+order)."""
    errs = []
    for n in ns:
        out = sod_tube_test(n=n, order=order, **kw)
        errs.append(out[key])
    ns = np.asarray(ns, float)
    orders = [float(np.log(errs[i] / errs[i + 1]) / np.log(ns[i + 1] / ns[i]))
              for i in range(len(errs) - 1)]
    return errs, orders


def smooth_acoustic_test(ns=(200, 400, 800), order=2, amp=1e-5, width=0.10,
                         x0=0.35, t_end=0.15, cfl=0.3, gamma=1.4,
                         rho0=1.0, p0=1.0, length=1.0, diam=0.05):
    """Smooth right-going acoustic packet convergence test.

    A Gaussian pressure/density/velocity packet of relative amplitude ``amp``
    on a uniform duct at rest is evolved with the same rhs/step code on
    ``make_uniform_grid`` (transmissive ends, order 1/2).  Because the pulse
    is small and stays far from the ends, the exact solution is the linear
    translation ``rho(x - c0 t)``; cell averages of the initial and exact
    profiles are evaluated with 6-point Gauss-Legendre quadrature.  Returns a
    dict with L1 errors of rho, p, u and their measured orders.
    """
    cfg = TDConfig(order=int(order), wall_ht=False, cfl=float(cfl), darcy=0.0)
    c0 = float(np.sqrt(gamma * p0 / rho0))
    xi, wi = np.polynomial.legendre.leggauss(6)

    def prof(x):
        return amp * rho0 * np.exp(-((x - x0) / width) ** 2)

    def cell_avg(xs):
        return 0.5 * np.sum(wi[None, :] * prof(xs), axis=1)

    err_r, err_p, err_u = [], [], []
    for n in ns:
        n = int(n)
        h = length / n
        xc = (np.arange(n) + 0.5) * h
        xs = xc[:, None] + 0.5 * h * xi[None, :]
        dr = cell_avg(xs)
        rho = rho0 + dr
        p = p0 + c0 * c0 * dr
        u = c0 * dr / rho0
        g = make_uniform_grid(n=n, length=length, diam=diam, gamma=gamma,
                              bc="open", T0=p0 / (ph.R_AIR * rho0), p0=p0,
                              r_lin=0.0, cfg=cfg)
        U = conserve(rho, u, p, gamma)
        Tw = g.Tw0.copy()
        stats = {}
        t = 0.0
        while t < t_end - 1e-14:
            dt = dt_cfl(g, U, cfl, cfg)
            if t + dt > t_end:
                dt = t_end - t
            U, Tw, _info = step(U, Tw, dt, g, None, None, cfg, t=t, stats=stats)
            t += dt
        rr, uu, pp = primitives(U, gamma, 0.0, 1e-12)
        dr_e = cell_avg(xs - c0 * t_end)
        re = rho0 + dr_e
        pe = p0 + c0 * c0 * dr_e
        ue = c0 * dr_e / rho0
        err_r.append(float(np.mean(np.abs(rr - re))))
        err_p.append(float(np.mean(np.abs(pp - pe))))
        err_u.append(float(np.mean(np.abs(uu - ue))))

    def _order(errs):
        ns_a = np.asarray(ns, float)
        return [float(np.log(errs[i] / errs[i + 1]) / np.log(ns_a[i + 1] / ns_a[i]))
                for i in range(len(errs) - 1)]

    return {"ns": tuple(int(v) for v in ns), "err_rho": err_r, "err_p": err_p,
            "err_u": err_u, "order_rho": _order(err_r), "order_p": _order(err_p),
            "order_u": _order(err_u)}


# ---------------------------------------------------------------------------
# Branch 4 pipeline glue
#   * warm start from the linear harmonic field (network.field_at_cells)
#   * valve mass-flow waveform built from source.bank_source
#   * whole-cycle harvesting to the periodic state
#   * far-field projection of the tail mouth harmonics
# ---------------------------------------------------------------------------
def _field_parts(field, g):
    """Normalise a field_at_cells() result to per-bank parts.

    ``field`` may be one dict (as returned by ``network.field_at_cells``) or a
    sequence of such dicts (one per bank, concatenated in grid cell order).
    ``p`` and ``u`` are complex peak phasors (n_ord, n_cells).
    """
    if isinstance(field, dict):
        parts = [field]
    else:
        parts = list(field)
    if not parts:
        raise ValueError("init_from_field: empty field")
    out = []
    tot = 0
    for d in parts:
        p = np.atleast_2d(np.asarray(d["p"], complex))
        nc = p.shape[1]
        u = np.atleast_2d(np.asarray(d["u"], complex))
        if u.shape != p.shape:
            raise ValueError(f"init_from_field: p {p.shape} and u {u.shape} differ")
        orders = np.asarray(d.get("orders", np.arange(p.shape[0])), float).ravel()
        if orders.size != p.shape[0]:
            raise ValueError(f"init_from_field: orders ({orders.size}) vs p ({p.shape[0]})")
        um = d.get("u_mean", None)
        if um is None:
            um = np.zeros(nc)
        um = np.asarray(um, float).ravel()
        if um.size != nc:
            raise ValueError(f"init_from_field: u_mean ({um.size}) vs cells ({nc})")
        out.append((orders, p, u, um))
        tot += nc
    if tot != g.n:
        raise ValueError(f"init_from_field: field has {tot} cells, grid has {g.n}")
    return out


def _runner_mask(g, labels):
    """Cells of the exhaust runner: primary pipes + collector (+ the lumped
    R_ac cells adjoining them).  Grown through unlabelled (zero-length) cells."""
    n = g.n
    lab = [str(s or "") for s in labels]
    if len(lab) != n or not any(lab):
        return np.zeros(n, bool)
    mask = np.array([s.startswith("primary") or s == "collector" for s in lab], bool)
    if not mask.any():
        return mask
    nbr = [[] for _ in range(n)]
    for i in range(n):
        if g.l[i] >= 0:
            nbr[i].append(int(g.l[i]))
        if g.r[i] >= 0:
            nbr[i].append(int(g.r[i]))
    if g.jn_cell.size:
        by_node = {}
        for c, nd in zip(g.jn_cell, g.jn_node):
            by_node.setdefault(int(nd), []).append(int(c))
        for cells in by_node.values():
            for a in cells:
                for b in cells:
                    if a != b:
                        nbr[a].append(b)
    stack = list(np.nonzero(mask)[0])
    while stack:
        c = stack.pop()
        for nb in nbr[c]:
            if not mask[nb] and lab[nb] == "":
                mask[nb] = True
                stack.append(nb)
    return mask


def steady_operating_point(g, mdot_ports=None, T_ports=None, cfg=None, *,
                           extra_drag=None, n_steps=None, tol=1e-9,
                           check_every=100, stats=None):
    """Stationary operating-point state (U, Tw) of the plain rhs at constant
    valve flow.

    The mean state satisfies the steady quasi-1-D equations with the grid's own
    linear damping: the pressure rises above p_amb in the runner to push the
    mean flow through the wall losses, and the dynamic head shifts p at area
    changes (at 6000 rpm WOT the mean pressure is ~7 kPa above ambient).  A
    plain :func:`steady_state` start is therefore ~7 kPa away from equilibrium
    and the acoustic ring-down of that mismatch takes many cycles to decay
    (measured: still 2 % of the acoustic rms after 3 cycles), which would
    dominate any harvest.

    This function removes that transient with an artificial relaxation drag
    ``cfg.extra_drag`` on the momentum perturbation about the operating-point
    mean momentum ``mdot_mean/A`` (see :class:`TDConfig`): the drag vanishes at
    the mean flow, so it does not move the stationary state, but it damps all
    acoustic waves at ~extra_drag/2 1/s.  The march is explicit (SSP-RK2, CFL
    dt) and stops when the state is stationary to ``tol`` (relative to p_amb
    for p and to the mean flow for rho u).

    ``mdot_ports`` defaults to the valve mean flows of the grid
    (``mdot_mean[v_cell]``, i.e. ``mdot_bank / n_prim`` per valve), ``T_ports``
    to the grid's default port temperature (``g.v_T``).  Returns
    (U, Tw, info); info has n_steps, wall_s, rel (final stationarity), converged.
    """
    import time as _time
    if cfg is None:
        cfg = g.meta.get("cfg") if isinstance(g.meta, dict) else None
    if cfg is None:
        cfg = TDConfig()
    if mdot_ports is None:
        mp = np.zeros(int(g.n_src))
        if g.v_src.size and g.mdot_mean is not None:
            np.add.at(mp, g.v_src, g.mdot_mean[g.v_cell])
        mdot_ports = mp
    if stats is None:
        stats = {}
    g.p_mean = None
    g.mom_mean = None
    U = steady_state(g)
    Tw = np.array(g.Tw0, float, copy=True)
    gamma = float(g.gamma)
    U_prev = U.copy()
    t0 = _time.perf_counter()
    dt = dt_cfl(g, U, cfg=cfg)
    drag = float(extra_drag) if extra_drag is not None else 0.35 / max(dt, 1e-12)
    cfg_d = TDConfig(**{**cfg.__dict__, "extra_drag": drag}) if drag > 0.0 else cfg
    if n_steps is None:
        # advective flush time estimate plus margin, capped
        L = float(np.sum(g.dx[g.l < 0]))
        n_steps = int(min(200000, max(4000, 4.0 * 0.05 / max(dt, 1e-12))))
    rel = 1.0
    converged = False
    n = 0
    t = 0.0
    while n < int(n_steps):
        for _ in range(int(check_every)):
            U, Tw, _info = step(U, Tw, dt, g, mdot_ports, T_ports, cfg_d, t=t, stats=None)
            t += dt
            n += 1
        rho, u, p = primitives(U, gamma)
        rho0, u0, p0 = primitives(U_prev, gamma)
        scale_u = max(float(np.max(np.abs(g.mdot_mean / (rho * g.A)))) if g.mdot_mean is not None else 0.0, 1.0)
        rel = max(float(np.max(np.abs(p - p0))) / max(abs(g.p_amb), 1.0),
                  float(np.max(np.abs(u - u0))) / scale_u,
                  float(np.max(np.abs(rho - rho0))) / max(float(np.mean(rho)), 1e-30))
        U_prev = U.copy()
        if n % 1000 < check_every and n >= 1000:
            dt = dt_cfl(g, U, cfg=cfg)
            if drag > 0.0:
                cfg_d = TDConfig(**{**cfg.__dict__, "extra_drag": drag})
        if rel <= tol:
            converged = True
            break
    g.p_mean = np.array(p, float, copy=True)
    g.mom_mean = np.array(rho * u, float, copy=True)
    info = {"n_steps": int(n), "wall_s": float(_time.perf_counter() - t0),
            "rel": float(rel), "converged": bool(converged),
            "p_mean": float(np.mean(p)), "p_min": float(np.min(p)),
            "p_max": float(np.max(p)), "extra_drag": float(drag),
            "u_max": float(np.max(np.abs(u))), "mdot_ports": np.asarray(mdot_ports, float)}
    return U, Tw, info


def init_from_field(g, field, op=None, *, theta0=0.0, mach_cap=0.65,
                    p_floor_frac=0.5, fallback=True, base=None, stats=None):
    """Warm-start state U from a linear harmonic field.

    ``field`` is the output of ``network.field_at_cells`` (one dict, or a list
    of per-bank dicts in grid cell order).  ``base`` is the stationary
    operating point about which the acoustic field is added:

      * ``None``: :func:`steady_state` (p = p_amb everywhere, T = g.T0) -- use
        only for the linear-limit check, the result is ~7 kPa off equilibrium
        at 6000 rpm WOT;
      * ``(U_eq, Tw_eq)`` from :func:`steady_operating_point` (recommended:
        carries the mean pressure field, temperature and wall temperature of
        the operating point), or just ``U_eq``.

    At each grid cell the state is

        p = p_base(x) + Re sum_{n>0} p_n exp(i n theta0)
        u = u_base(x) + Re sum_{n>0} u_n exp(i n theta0)
        T = T_base(x)

    with the acoustic phasors ``p_n, u_n`` from the field (peak, e^{+iwt});
    the field's own ``u_mean`` is used only if ``base is None``.  ``theta0``
    is the phase of the engine cycle in radians (0 = start of the 720 deg
    cycle, matching source.bank_source and :func:`valve_mass_flow`).

    Finite-amplitude robustness.  At full load the linear response can exceed
    M = 1 in the 37 mm primaries (and the linear p can dip below zero), so a
    direct evaluation is inadmissible.  Two regimes:

    * admissible (max|u|/c <= mach_cap and min p >= p_floor_frac*p_amb over
      the whole grid): the raw linear field is used everywhere; the result is
      the exact linearisation about the base state and is used as is in the
      linear-limit parity tests;
    * otherwise (``fallback=True``): the runner (primary pipes + collector and
      their lumped R_ac cells, from ``g.cell_label``) is reset to the base
      state and only the downstream acoustic field (muffler, h-pipe, tailpipes)
      is kept, with p clipped at ``p_floor_frac*p_amb`` and the velocity
      perturbation limited so that |u| <= mach_cap*c locally.  With no labels
      on the grid (e.g. make_uniform_grid) the same per-cell limiters are
      applied everywhere.

    Returns U (n,3).  When ``stats`` is a dict it is filled with the
    diagnostics (max_M_raw, min_p_raw, fallback, n_runner, n_limited, max_M,
    min_p, ...).
    """
    gamma = float(g.gamma)
    parts = _field_parts(field, g)
    if base is None:
        U_b = steady_state(g)
        Tw_b = g.Tw0
    elif isinstance(base, tuple):
        U_b, Tw_b = base
    else:
        U_b = base
        Tw_b = g.Tw0
    U_b = np.asarray(U_b, float)
    if U_b.shape != (g.n, 3):
        raise ValueError(f"init_from_field: base state has shape {U_b.shape}, expected ({g.n}, 3)")
    rho_b, u_b, p_b = primitives(U_b, gamma)
    T_b = np.maximum(p_b / np.maximum(rho_b * ph.R_AIR, 1e-30), 1.0)
    p_amb = float(g.p_amb)
    p_ac = np.zeros(g.n)
    u_ac = np.zeros(g.n)
    th = float(theta0)
    off = 0
    for orders, p, u, um in parts:
        nc = p.shape[1]
        act = np.flatnonzero(orders > 0)
        if act.size:
            ph_n = np.exp(1j * orders[act] * th)
            p_ac[off:off + nc] = np.real(p[act].T @ ph_n)
            u_ac[off:off + nc] = np.real(u[act].T @ ph_n)
        off += nc
    if base is None and not np.any(u_b):
        md = g.mdot_mean if g.mdot_mean is not None else np.zeros(g.n)
        u_b = md / (ph.density(p_amb, T_b) * g.A)
    p_raw = p_b + p_ac
    u_raw = u_b + u_ac
    c_ref = np.sqrt(gamma * p_b / rho_b)
    p_floor = float(p_floor_frac) * p_amb
    with np.errstate(invalid="ignore", divide="ignore"):
        M_raw = np.abs(u_raw) / c_ref
    finite = bool(np.all(np.isfinite(p_raw)) and np.all(np.isfinite(u_raw)))
    max_M_raw = float(np.nanmax(M_raw)) if np.all(np.isfinite(M_raw)) else float("inf")
    min_p_raw = float(np.min(p_raw)) if finite else float("nan")
    admissible = finite and max_M_raw <= mach_cap and min_p_raw >= p_floor

    st = {"max_M_raw": max_M_raw, "min_p_raw": min_p_raw,
          "fallback": False, "n_runner": 0, "n_limited": 0,
          "mach_cap": float(mach_cap), "p_floor_frac": float(p_floor_frac),
          "base": "none" if base is None else "operating_point"}
    if not finite:
        p = p_b.copy()
        u = u_b.copy()
        st["fallback"] = True
    elif admissible or not fallback:
        p = p_raw
        u = u_raw
    else:
        runner = _runner_mask(g, getattr(g, "cell_label", []) or [])
        p = np.where(runner, p_b, np.maximum(p_raw, p_floor))
        c_loc = np.sqrt(gamma * p / np.maximum(ph.density(p, T_b), 1e-12))
        u_cap = float(mach_cap) * c_loc
        pert = u_raw - u_b
        allow = np.maximum(u_cap - np.abs(u_b), 0.0)
        over = np.abs(pert) > allow
        lim = np.where(over, allow / np.maximum(np.abs(pert), 1e-30), 1.0)
        u = np.where(runner, u_b, u_b + pert * lim)
        st["fallback"] = True
        st["n_runner"] = int(np.count_nonzero(runner))
        st["n_limited"] = int(np.count_nonzero(over & ~runner))
    rho = p / (ph.R_AIR * T_b)
    U = conserve(rho, u, p, gamma)
    st["max_M"] = float(np.max(np.abs(u) / np.sqrt(gamma * p / np.maximum(rho, 1e-12))))
    st["min_p"] = float(np.min(p))
    if stats is not None:
        stats.update(st)
    return U

def _phase_interp(tab, phase_deg, dphi):
    """Periodic linear interpolation of a 720 deg table at phase_deg (deg)."""
    N = tab.size
    x = np.mod(np.asarray(phase_deg, float), 720.0) / float(dphi)
    i0 = np.floor(x).astype(int) % N
    fr = x - np.floor(x)
    return tab[i0] * (1.0 - fr) + tab[(i0 + 1) % N] * fr


def valve_mass_flow(g, src, fs=48000.0, *, amplitude_scale=None, oversample=2,
                    f_cycle=None):
    """Per-valve exhaust mass-flow waveform over one 720 deg cycle.

    Reuses the pulse waveform of ``source.bank_source`` (``src["mdot_cycle"]``,
    the single-cylinder port mass flow placed at its own firing TDC, kg/s) with
    the real firing phases ``tdc_deg`` / ``tdc_b_deg`` and per-cylinder
    amplitudes ``cyl_amp`` / ``cyl_amp_b``; no new source model is introduced.

    Two scaling modes:

    * ``amplitude_scale is None`` (default, used by the CLI): the rectified
      waveform is kept non-negative and scaled by one factor per bank so that
      the cycle-mean mass flow of each valve equals ``mdot_bank / n_prim``
      (the operating-point mean of the grid).  At 6000 rpm WOT the factor is
      1.0 (the source's own mass_cycle already matches mdot_bank); at part
      load / idle the rectified pulse carries a larger mean than the net flow
      (backflow), so the waveform is scaled down by that ratio.  This is the
      physically consistent TD inlet ("clip" semantics: no reverse flow through
      the valve face).
    * ``amplitude_scale = eps`` (float, e.g. 0.01 for the linear-limit parity
      test): each valve gets the operating-point mean plus ``eps`` times the
      zero-mean linear source pulsation, so the harmonic content equals
      ``eps`` times the linear network source exactly (the waveform may go
      slightly negative; the TD valve BC then lets the face act as an outflow).

    Returns a dict with
      mdot : (n_src, n_s) table at t_k = k/(f_cycle*n_s), n_s ~ fs/f_cycle
      mdot_fn(t) -> (n_src,) array, T_ports (n_src,), T_fn(t) -> scalar
      scale, mode, f_cycle, n_s, mdot_mean (per valve), phase_deg, ...
    """
    N = int(src["N"])
    dphi = float(src["dphi"])
    n_prim = int(len(src["tdc_deg"]))
    m_ac = np.asarray(src["mdot_cycle"], float)
    if m_ac.size != N:
        raise ValueError("valve_mass_flow: mdot_cycle length does not match N")
    mean_ac = float(m_ac.mean())
    banks = list(g.meta.get("banks", ["A", "B"])) if isinstance(g.meta, dict) else ["A", "B"]
    n_src = int(g.n_src)
    md_bank = float(src["mdot_bank"])
    T_port = float(src["T_port"])
    v_bank = []
    v_ci = []
    for j in range(n_src):
        b = j // n_prim
        bname = banks[b] if b < len(banks) else ("A" if b == 0 else "B")
        v_bank.append(bname)
        v_ci.append(j % n_prim)
    tdc_map = {"A": src["tdc_deg"], "B": src["tdc_b_deg"]}
    amp_map = {"A": src["cyl_amp"], "B": src["cyl_amp_b"]}
    if f_cycle is None:
        op = g.meta.get("op") if isinstance(g.meta, dict) else None
        f_cycle = float(op.rpm) / 120.0 if op is not None else 50.0
    f_cycle = float(f_cycle)
    n_prim_f = float(n_prim)
    n_s = int(max(4, round(float(fs) / f_cycle)))

    def _table(deg):
        tab = np.zeros((n_src, deg.size))
        sc = []
        for j in range(n_src):
            bname = v_bank[j]
            ci = v_ci[j]
            tdc = float(tdc_map[bname][ci])
            amp = float(amp_map[bname][ci])
            val = amp * _phase_interp(m_ac, deg - tdc, dphi)
            m_target = md_bank / n_prim_f
            if amplitude_scale is None:
                s = m_target * n_prim_f / max(mean_ac * float(np.sum(amp_map[bname])), 1e-30)
                tab[j] = s * val
            else:
                s = float(amplitude_scale)
                tab[j] = m_target + s * (val - m_target)
            sc.append(s)
        return tab, sc

    deg = 720.0 * np.arange(n_s) / n_s
    mdot, scales = _table(deg)
    n_os = int(n_s) * int(max(1, oversample))
    deg_os = 720.0 * np.arange(n_os) / n_os
    tab_os, _ = _table(deg_os)

    def mdot_fn(t):
        x = np.mod(np.asarray(t, float) * f_cycle, 1.0) * n_os
        i0 = np.floor(x).astype(int) % n_os
        fr = x - np.floor(x)
        return tab_os[:, i0] * (1.0 - fr) + tab_os[:, (i0 + 1) % n_os] * fr

    def T_fn(t):
        return T_port

    return {"mdot": mdot, "mdot_fn": mdot_fn, "T_ports": np.full(n_src, T_port),
            "T_fn": T_fn, "T_port": T_port, "scale": float(np.mean(scales)),
            "scales": scales,
            "mode": "mean" if amplitude_scale is None else "perturbation",
            "amplitude_scale": None if amplitude_scale is None else float(amplitude_scale),
            "f_cycle": f_cycle, "n_s": n_s, "fs": float(fs),
            "mdot_mean": mdot.mean(axis=1), "mdot_bank_mean": float(mdot.sum(axis=0).mean()),
            "mdot_bank_target": md_bank, "phase_deg": deg}


def harvest_cycle(g, U, Tw, mdot_fn=None, T_fn=None, n_per_cycle=128,
                  n_cycles=None, *, f_cycle=50.0, n_max=None, cfg=None, t0=0.0,
                  min_cycles=2, tol=None, stats=None, verbose=False, S0=None):
    """Advance whole 720 deg cycles and project the tail state onto orders.

    One "sample" is a time slice of ``1/(f_cycle*n_per_cycle)``; each slice is
    advanced with ``substeps(dt_slice, dt_cfl(g, U))`` equal SSP-RK2 steps of
    :func:`step`, with the CFL step re-evaluated at every slice.  The tail
    pressure, tail mass flow ``Um`` (= rho*u*A at the tail cell, the second
    return of :func:`tail_state`), mouth volume velocity ``u*A`` and the valve
    cell pressures are recorded at the start of every slice, so the recorded
    sequence is the trajectory of the state at t = t_cyc + k dt.

    After each cycle the harmonics are formed with :func:`extract_harmonics`
    and the periodicity residual :func:`periodicity_residual` is evaluated
    between the last two cycles (tail pressure and valve pressure).

    Parameters
    ----------
    mdot_fn : callable t -> (n_src,) [kg/s] or array/None (passed to rhs)
    T_fn    : callable t -> scalar/array [K] or scalar/None
    n_cycles: int -> run exactly this many cycles (no early stop);
              None -> run until converged (min_cycles .. cfg.cycles_max)
    tol     : convergence tolerance for both the periodicity residual and the
              relative cycle-to-cycle change of the Um harmonics (cfg.tol)
    stats   : dict for floor/step counters (updated in place)

    Returns (U, Tw, A, info) with A the complex tail mass-flow harmonics
    (n_tail, n_max+1) [kg/s, order 0 = mean].  info carries
      A_p, A_uvol, A_valve_p : same projection of tail pressure [Pa], mouth
              volume velocity [m^3/s] and valve-cell pressure [Pa]
      res, res_valve : periodicity residuals of the last two cycles
      dA_rel (n_tail, n_max+1), dA_max : relative change of Um harmonics
              |A_k - A_{k-1}| / max(|A_k|, 1e-4*max|A_k|) between the last two
              cycles; dA_max is the maximum over orders 1..n_max and tails
      cycles_run, converged, tol, steps, floors, wall_s, cycle_history,
      p_cycle, m_cycle, uv_cycle, pv_cycle, t_cycle (last cycle samples)
    """
    import time as _time
    if cfg is None:
        cfg = g.meta.get("cfg") if isinstance(g.meta, dict) else None
    if cfg is None:
        cfg = TDConfig()
    if tol is None:
        tol = float(cfg.tol)
    f_cycle = float(f_cycle)
    T = 1.0 / f_cycle
    n_per_cycle = int(n_per_cycle)
    if n_per_cycle < 4:
        raise ValueError("harvest_cycle: n_per_cycle must be >= 4")
    dt_sl = T / n_per_cycle
    nm = (n_per_cycle // 2) if n_max is None else min(int(n_max), n_per_cycle // 2)
    Tw = np.array(g.Tw0 if Tw is None else Tw, float, copy=True)
    S = None
    if g.n_lump:
        S = np.array(g.lump_S0 if S0 is None else S0, float, copy=True)
    p_s = np.empty((n_per_cycle, g.n_tail))
    m_s = np.empty((n_per_cycle, g.n_tail))
    uv_s = np.empty((n_per_cycle, g.n_tail))
    pv_s = np.empty((n_per_cycle, g.n_src))
    if stats is None:
        stats = {}
    for kk in ("state_floor", "recon_floor", "update_floor", "steps"):
        stats.setdefault(kk, 0)
    if n_cycles is None:
        k_max = max(int(cfg.cycles_max), int(min_cycles), 2)
    else:
        k_max = max(1, int(n_cycles))
    prev_p = prev_pv = prev_A = None
    res = res_v = None
    dA_rel = np.full((g.n_tail, nm + 1), np.nan)
    dA_max = float("nan")
    converged = False
    hist = []
    # loss-split references: the acoustic pressure/momentum sinks of rhs act on
    # (p - p_mean) and (rho u - mom_mean).  With cfg.loss_split they are the
    # running cycle means of the state itself (started from the initial state),
    # so at a periodic state the mean loss is exactly the plain friction and the
    # stationary mean state is untouched; only the acoustic perturbation is
    # damped.  The cycle means are always returned in info['p_mean_cycle'] and
    # info['mom_mean_cycle'].
    track = bool(cfg.loss_split)
    if track and (g.p_mean is None or g.mom_mean is None):
        _r0, _u0, _p0 = primitives(U, g.gamma)
        if g.p_mean is None:
            g.p_mean = np.array(_p0, float, copy=True)
        if g.mom_mean is None:
            g.mom_mean = np.array(_r0 * _u0, float, copy=True)
    p_acc = np.zeros(g.n)
    m_acc = np.zeros(g.n)
    steps = 0
    t_wall0 = _time.perf_counter()
    t_end = float(t0)
    k = 0
    t_arr = None
    A_um = A_p = A_uv = A_pv = None
    for k in range(1, k_max + 1):
        t_cyc = float(t0) + (k - 1) * T
        cyc_steps = 0
        a_tail = np.where(g.t_side < 0, g.Afl[g.t_cell], g.Afr[g.t_cell]) if g.t_cell.size else np.zeros(0)
        for j in range(n_per_cycle):
            rho, u, p = primitives(U, g.gamma)
            p_acc += p
            m_acc += rho * u
            p_s[j] = p[g.t_cell]
            if g.t_cell.size:
                _rf, uf, _pf = tail_face_state(g, rho, u, p, p_min=cfg.p_floor_frac * g.p_amb)
                uv_s[j] = uf * a_tail
                m_s[j] = _rf * uv_s[j]
            else:
                uv_s[j] = 0.0
                m_s[j] = 0.0
            pv_s[j] = p[g.v_cell]
            dt_max = dt_cfl(g, U, cfg=cfg)
            kk = substeps(dt_sl, dt_max)
            if g.n_lump:
                U, Tw, t_end, _, S = advance(
                    U, Tw, g, dt_sl / kk, kk, mdot_ports=mdot_fn,
                    T_ports=T_fn, cfg=cfg, t0=t_cyc + j * dt_sl, stats=stats,
                    S=S, return_lump=True)
            else:
                U, Tw, t_end, _ = advance(U, Tw, g, dt_sl / kk, kk,
                                          mdot_ports=mdot_fn, T_ports=T_fn,
                                          cfg=cfg, t0=t_cyc + j * dt_sl, stats=stats)
            cyc_steps += kk
        steps += cyc_steps
        t_arr = t_cyc + np.arange(n_per_cycle) * dt_sl
        p_cyc = p_acc / n_per_cycle
        m_cyc = m_acc / n_per_cycle
        p_acc = np.zeros(g.n)
        m_acc = np.zeros(g.n)
        if track:
            g.p_mean = p_cyc.copy()
            g.mom_mean = m_cyc.copy()
        A_um = extract_harmonics(m_s.T, t_arr, f_cycle, nm)
        A_p = extract_harmonics(p_s.T, t_arr, f_cycle, nm)
        A_uv = extract_harmonics(uv_s.T, t_arr, f_cycle, nm)
        A_pv = extract_harmonics(pv_s.T, t_arr, f_cycle, nm)
        rec = {"cycle": k, "steps": cyc_steps}
        if prev_p is not None:
            res = periodicity_residual(prev_p.T, p_s.T)
            res_v = periodicity_residual(prev_pv.T, pv_s.T)
            scale = max(float(np.max(np.abs(A_um[:, 1:]))), 1e-30)
            den = np.maximum(np.abs(A_um[:, 1:]), 1e-4 * scale)
            dA_rel = np.full((g.n_tail, nm + 1), 0.0)
            dA_rel[:, 1:] = np.abs(A_um[:, 1:] - prev_A[:, 1:]) / den
            dA_max = float(np.max(dA_rel[:, 1:])) if nm >= 1 else 0.0
            rec["res_max"] = float(np.max(res))
            rec["res_valve_max"] = float(np.max(res_v))
            rec["dA_max"] = dA_max
            converged = bool(rec["res_max"] <= tol and dA_max <= tol)
        hist.append(rec)
        prev_p, prev_pv, prev_A = p_s.copy(), pv_s.copy(), A_um.copy()
        if verbose:
            msg = f"  cycle {k:2d}: steps={cyc_steps}"
            if "res_max" in rec:
                msg += (f" res={rec['res_max']:.3e} res_v={rec['res_valve_max']:.3e}"
                        f" dA={dA_max:.3e}")
            else:
                msg += " (first)"
            print(msg)
        if n_cycles is None and k >= max(int(min_cycles), 2) and converged:
            break
    info = {"A_p": A_p, "A_uvol": A_uv, "A_valve_p": A_pv,
            "res": res, "res_valve": res_v, "dA_rel": dA_rel, "dA_max": dA_max,
            "cycles_run": int(k), "converged": bool(converged), "tol": float(tol),
            "steps": int(steps), "wall_s": float(_time.perf_counter() - t_wall0),
            "f_cycle": f_cycle, "n_per_cycle": n_per_cycle, "n_max": int(nm),
            "t_end": float(t_end), "cycle_history": hist,
            "floors": {kk: int(stats.get(kk, 0)) for kk in
                       ("state_floor", "recon_floor", "update_floor")},
            "p_cycle": p_s, "m_cycle": m_s, "uv_cycle": uv_s,
            "pv_cycle": pv_s, "t_cycle": t_arr,
            "p_mean_cycle": p_cyc, "mom_mean_cycle": m_cyc}
    if S is not None:
        info["S"] = S
    return U, Tw, A_um, info


def tail_far_field_factors(freqs, g, sim=None, p_amb=None, T_amb=None,
                           gamma=None):
    """Far-field factors H (nf, n_tail): p_far(f) = sum_j H_j(f) U_vol_j(f).

    Monopole radiation of the mouth volume velocity harmonics with the same
    convention as ``network.tail_far_field_factor`` (peak phasors, e^{+iwt}
    intrinsic, far field e^{-i k r}/r, exterior.tail_factor when ``sim`` is
    given):  H = i w rho_amb/(4 pi) exp(-i k_amb r_j)/r_j * ext_j(f).
    The linear model's complex radiation impedance is replaced by the tail BC
    of the TD grid (real R at cfg.f_ref), so H is evaluated for the *actual*
    mouth U of the TD solution rather than assuming U = Y_rad p_node.
    """
    from . import exterior as _ext
    p_amb = float(g.p_amb if p_amb is None else p_amb)
    T_amb = float(g.T_amb if T_amb is None else T_amb)
    gamma = float(g.gamma if gamma is None else gamma)
    f = np.atleast_1d(np.asarray(freqs, float))
    c_amb = float(ph.c_sound(T_amb, gamma))
    rho_amb = float(ph.density(p_amb, T_amb))
    k_amb = 2.0 * np.pi * f / c_amb
    w = 2.0 * np.pi * f
    H = np.zeros((f.size, g.n_tail), complex)
    for j in range(g.n_tail):
        tg = g.t_geom[j]
        r = float(tg["r"])
        hj = 1j * w * rho_amb / (4.0 * np.pi) * np.exp(-1j * k_amb * r) / r
        if sim:
            hj = hj * _ext.tail_factor(f, tg, sim, c_amb)
        H[:, j] = hj
    return H


def td_direct_cycle_waveform(g, uv_cycle, f_cycle, fs=48000.0, sim=None,
                             p_amb=None, T_amb=None, gamma=None):
    """Far-field microphone waveform for one periodic cycle, directly from the
    last-cycle tail-mouth volume-velocity samples ``uv_cycle`` (n_per, n_tail)
    of :func:`harvest_cycle`.

    Unlike the harmonic path this keeps every harmonic the TD sampling rate
    resolved, i.e. orders 0..n_per_cycle//2 (Nyquist), and band-limits to that
    Nyquist rather than to ``--fmax`` (so at 6000 rpm / n_per_cycle=256 the raw
    band edge is 128*50 = 6.4 kHz).  The one-sided spectrum is zero-padded to
    ``fs`` and inverse-transformed over the same cycle duration, then the
    ambient-air monopole factor ``p = rho_amb (dQ/dt)/(4 pi r)`` (plus the
    exterior/tail directivity factor, see :func:`tail_far_field_factors`) is
    applied per harmonic before the inverse transform.  Returns
    ``(waveform_one_cycle, band_edge_hz)``.
    """
    uv = np.asarray(uv_cycle, float)
    if uv.ndim != 2 or uv.shape[0] < 4:
        raise ValueError("td_direct_cycle_waveform: uv_cycle must be (n_per>=4, n_tail)")
    N = uv.shape[0]
    f_cycle = float(f_cycle)
    X = np.fft.rfft(uv, axis=0)
    freqs = np.arange(X.shape[0]) * f_cycle
    H = tail_far_field_factors(freqs, g, sim=sim, p_amb=p_amb, T_amb=T_amb,
                               gamma=gamma)
    if H.shape[1] != uv.shape[1]:
        raise ValueError(f"uv_cycle has {uv.shape[1]} tails, grid has {g.n_tail}")
    Xf = np.sum(H * X, axis=1)
    Xf[0] = 0.0
    T = 1.0 / max(f_cycle, 1e-9)
    M = max(8, int(round(float(fs) * T)))
    out = np.fft.irfft(Xf, n=M) * (M / float(N))
    return out, float(freqs[-1])


def tail_far_field_harmonics(g, A_uvol, f_cycle, n_max=None, sim=None,
                             p_amb=None, T_amb=None, gamma=None):
    """Complex far-field mic pressure harmonics (n_max+1,) [Pa peak] from the
    tail mouth volume-velocity harmonics A_uvol (n_tail, n_orders)."""
    A_uvol = np.atleast_2d(np.asarray(A_uvol, complex))
    if n_max is None:
        n_max = A_uvol.shape[1] - 1
    n_max = int(n_max)
    freqs = np.arange(n_max + 1) * float(f_cycle)
    H = tail_far_field_factors(freqs, g, sim=sim, p_amb=p_amb, T_amb=T_amb,
                               gamma=gamma)
    if H.shape[1] != A_uvol.shape[0]:
        raise ValueError(f"A_uvol has {A_uvol.shape[0]} tails, grid has {g.n_tail}")
    m = min(A_uvol.shape[1], n_max + 1)
    out = np.zeros(n_max + 1, complex)
    out[:m] = np.sum(H[:m].T * A_uvol[:, :m], axis=0)
    out[0] = 0.0
    return out


# ---------------------------------------------------------------------------
# Batched multi-frame march (Branch 4/5 scope addition A)
# ---------------------------------------------------------------------------
def batch_grid(grids):
    """Stack F topologically identical TDGrids into one disjoint super-grid.

    Cells, faces, junctions, valves, tails and lumped branches of frame f are
    shifted by f*n0 / f*n_nodes0 etc., with no faces linking two frames, so the
    ordinary :func:`rhs` evaluates all frames in one vectorised call.  Per-frame
    thermophysical fields (r_lin, r_wall, r_pack, T0/Tw0, mdot_mean, lump
    states) are concatenated along the cell/branch axis.  Geometry arrays and
    index arrays must match exactly; otherwise ValueError tells the caller to
    fall back to the per-frame march.
    """
    import copy
    if not grids:
        raise ValueError("batch_grid: empty grid list")
    g0 = grids[0]
    F = len(grids)
    n0 = int(g0.n)
    nn0 = int(g0.n_nodes)
    ns0 = int(g0.n_src)
    nt0 = int(g0.n_tail)
    nl0 = int(g0.n_lump)
    for i, g in enumerate(grids):
        if (g.n != n0 or g.n_nodes != nn0 or g.n_src != ns0 or
                g.n_tail != nt0 or g.n_lump != nl0):
            raise ValueError(f"batch_grid: frame {i} layout differs "
                             f"({g.n},{g.n_nodes},{g.n_src},{g.n_tail},{g.n_lump})")
        if not (np.array_equal(g.l, g0.l) and np.array_equal(g.r, g0.r) and
                np.array_equal(g.jn_node, g0.jn_node) and
                np.array_equal(g.jn_cell, g0.jn_cell) and
                np.array_equal(g.v_cell, g0.v_cell) and
                np.array_equal(g.v_src, g0.v_src) and
                np.array_equal(g.t_cell, g0.t_cell) and
                np.array_equal(g.wall_cell, g0.wall_cell) and
                np.array_equal(g.open_cell, g0.open_cell) and
                np.array_equal(g.lump_node_a, g0.lump_node_a) and
                np.array_equal(g.lump_node_b, g0.lump_node_b)):
            raise ValueError(f"batch_grid: frame {i} topology differs from frame 0")
        if not np.allclose(g.A, g0.A, rtol=0, atol=1e-15):
            raise ValueError(f"batch_grid: frame {i} A differ from frame 0")
        # Cell lengths dx may differ slightly between frames (the grid builder
        # rescales end/edge corrections with the local gas state); batch_grid
        # stores each frame's own dx in the stacked array, and rhs/finalize
        # use the per-cell dx, so only topology + area must match.

    def tile(a):
        return np.concatenate([np.asarray(x, float) for x in a], axis=0)

    def shift_idx(a, off):
        out = np.concatenate([np.asarray(x, int) for x in a], axis=0).copy()
        out[out >= 0] += off
        return out

    g = copy.copy(g0)
    g.n = F * n0
    g.n_nodes = F * nn0
    g.n_lump = F * nl0
    g.l = shift_idx([x.l for x in grids], 0)  # offset per frame below
    l = np.concatenate([np.where(x.l >= 0, x.l + f * n0, -1)
                        for f, x in enumerate(grids)]).astype(int)
    r = np.concatenate([np.where(x.r >= 0, x.r + f * n0, -1)
                        for f, x in enumerate(grids)]).astype(int)
    g.l, g.r = l, r
    g.A = tile([x.A for x in grids])
    g.dx = tile([x.dx for x in grids])
    g.d = tile([x.d for x in grids])
    g.r_lin = tile([x.r_lin for x in grids])
    g.r_wall = tile([x.r_wall for x in grids])
    g.r_pack = tile([x.r_pack for x in grids])
    g.r_darcy = tile([x.r_darcy for x in grids])
    g.T0 = tile([x.T0 for x in grids])
    g.Tw0 = tile([x.Tw0 for x in grids])
    g.cw = tile([x.cw for x in grids])
    g.mdot_mean = tile([x.mdot_mean for x in grids]) if g0.mdot_mean is not None else None
    if g0.p_mean is not None and all(x.p_mean is not None for x in grids):
        g.p_mean = tile([x.p_mean for x in grids])
    if g0.mom_mean is not None and all(x.mom_mean is not None for x in grids):
        g.mom_mean = tile([x.mom_mean for x in grids])
    g.cell_edge = np.concatenate([np.asarray(x.cell_edge, int) for x in grids])
    g.cell_xi = tile([x.cell_xi for x in grids])
    g.cell_bank = np.concatenate([np.asarray(x.cell_bank, int) for x in grids])
    g.cell_label = [s for x in grids for s in x.cell_label]
    g.jn_cell = np.concatenate([x.jn_cell + f * n0 for f, x in enumerate(grids)]).astype(int)
    g.jn_side = np.concatenate([np.asarray(x.jn_side, int) for x in grids])
    g.jn_node = np.concatenate([x.jn_node + f * nn0 for f, x in enumerate(grids)]).astype(int)
    g.v_cell = np.concatenate([x.v_cell + f * n0 for f, x in enumerate(grids)]).astype(int)
    g.v_side = np.concatenate([np.asarray(x.v_side, int) for x in grids])
    g.v_src = np.concatenate([x.v_src + f * ns0 for f, x in enumerate(grids)]).astype(int)
    g.v_rho = tile([x.v_rho for x in grids])
    g.v_p = tile([x.v_p for x in grids])
    g.v_T = tile([x.v_T for x in grids])
    g.t_cell = np.concatenate([x.t_cell + f * n0 for f, x in enumerate(grids)]).astype(int)
    g.t_side = np.concatenate([np.asarray(x.t_side, int) for x in grids])
    g.t_diam = tile([x.t_diam for x in grids])
    g.t_umean = tile([x.t_umean for x in grids])
    g.t_R = tile([x.t_R for x in grids])
    g.t_geom = [d for x in grids for d in x.t_geom]
    g.wall_cell = np.concatenate([x.wall_cell + f * n0 for f, x in enumerate(grids)]).astype(int)
    g.wall_side = np.concatenate([np.asarray(x.wall_side, int) for x in grids])
    g.open_cell = np.concatenate([x.open_cell + f * n0 for f, x in enumerate(grids)]).astype(int)
    g.open_side = np.concatenate([np.asarray(x.open_side, int) for x in grids])
    if nl0:
        g.lump_M = tile([x.lump_M for x in grids])
        g.lump_R = tile([x.lump_R for x in grids])
        g.lump_C = tile([x.lump_C for x in grids])
        g.lump_kind = [s for x in grids for s in x.lump_kind]
        g.lump_node_a = np.concatenate([x.lump_node_a + f * nn0 for f, x in enumerate(grids)]).astype(int)
        g.lump_node_b = np.concatenate([np.where(x.lump_node_b >= 0,
                                                  x.lump_node_b + f * nn0, -1)
                                        for f, x in enumerate(grids)]).astype(int)
        g.lump_label = [s for x in grids for s in x.lump_label]
        g.lump_S0 = np.concatenate([np.asarray(x.lump_S0, float).reshape(-1, 2)
                                    for x in grids], axis=0)
        g.lump_info = [d for x in grids for d in x.lump_info]
    g.meta = dict(g0.meta) if isinstance(g0.meta, dict) else {}
    g.meta["batch_frames"] = F
    g.Tw = None
    g.finalize()
    return g


def _batch_ports(fns, ts, n_src_f, default=0.0):
    rows = []
    for f, fn in enumerate(fns):
        if fn is None:
            rows.append(np.full(n_src_f, float(default)))
        else:
            a = np.asarray(fn(float(ts[f])), float)
            if a.ndim == 0:
                rows.append(np.full(n_src_f, float(a)))
            else:
                rows.append(a.reshape(n_src_f))
    return np.concatenate(rows)


def batch_step(U, Tw, S, g, dt_vec_f, mdot1, T1, mdot2, T2, cfg, stats=None,
               n0=None, n_lump0=None):
    """One Heun step of the stacked super-grid with a per-frame dt vector.

    Frames with ``dt_vec_f[f] == 0`` are frozen (converged or past their slice
    substep count).  The FK stage arrays mdot1/T1 and mdot2/T2 are evaluated by
    the caller at each frame's own physical time, because the frames have
    different firing periods and are not synchronised in physical time.
    """
    if n0 is None:
        raise ValueError("batch_step: n0 (cells per frame) required")
    if cfg is None:
        cfg = TDConfig()
    gamma = float(g.gamma)
    p_min = cfg.p_floor_frac * g.p_amb
    rho_min = cfg.rho_floor_frac * float(ph.density(g.p_amb, g.T_amb))
    info = {"state_floor": 0, "recon_floor": 0, "update_floor": 0}
    F = len(dt_vec_f)
    dt_cell = np.repeat(np.asarray(dt_vec_f, float), n0)
    dt_col = dt_cell[:, None]
    has_lump = g.n_lump > 0
    if has_lump and S is None:
        S = g.lump_S0
    dt_l = (np.repeat(np.asarray(dt_vec_f, float), n_lump0)
            if has_lump else np.zeros(0))
    stiff_lump = False
    if has_lump and g.jn_cell.size:
        _p0, _wa, _wb, _rate = _lump_junction_info(g, U, cfg)
        stiff_lump = bool(np.max(_rate * dt_l) > 0.25)
    if stiff_lump:
        F = len(dt_vec_f)
        nn0 = g.n_nodes // F
        nl0 = n_lump0
        parts = []
        for f in range(F):
            sl = slice(f * nl0, (f + 1) * nl0)
            if dt_vec_f[f] <= 0.0:
                parts.append(S[sl].copy())
                continue
            nn = slice(f * nn0, (f + 1) * nn0)
            nb_f = np.where(g.lump_node_b[sl] >= 0,
                            g.lump_node_b[sl] - f * nn0, -1)
            parts.append(_lump_cn_solve(
                S[sl], nn0, g.lump_node_a[sl] - f * nn0, nb_f,
                g.lump_M[sl], g.lump_R[sl], g.lump_C[sl], _p0[nn],
                _wa[sl], _wb[sl], dt_vec_f[f]))
        S_imp = np.concatenate(parts, axis=0)
        dU1, dTw1, _dS1 = rhs(U, g, mdot1, T1, Tw, cfg, t=0.0, stats=info,
                              S=S_imp, return_lump=True)
        U1 = U + dt_col * dU1
        Tw1 = Tw + dt_cell * dTw1
        U1, nr, np_ = enforce_floors(U1, gamma, rho_min, p_min)
        dU2, dTw2, _dS2 = rhs(U1, g, mdot2, T2, Tw1, cfg, t=0.0, stats=info,
                              S=S_imp, return_lump=True)
        U2 = 0.5 * (U + U1 + dt_col * dU2)
        Tw2 = 0.5 * (Tw + Tw1 + dt_cell * dTw2)
        S2 = S_imp
        U2, nr2, np2 = enforce_floors(U2, gamma, rho_min, p_min)
    else:
        dU1, dTw1, dS1 = rhs(U, g, mdot1, T1, Tw, cfg, t=0.0, stats=info,
                             S=S, return_lump=True)
        U1 = U + dt_col * dU1
        Tw1 = Tw + dt_cell * dTw1
        U1, nr, np_ = enforce_floors(U1, gamma, rho_min, p_min)
        S1 = S + dt_l[:, None] * dS1 if has_lump else S
        dU2, dTw2, dS2 = rhs(U1, g, mdot2, T2, Tw1, cfg, t=0.0, stats=info,
                             S=S1, return_lump=True)
        U2 = 0.5 * (U + U1 + dt_col * dU2)
        Tw2 = 0.5 * (Tw + Tw1 + dt_cell * dTw2)
        U2, nr2, np2 = enforce_floors(U2, gamma, rho_min, p_min)
        S2 = 0.5 * (S + S1 + dt_l[:, None] * dS2) if has_lump else S
    info["update_floor"] = nr + np_ + nr2 + np2
    if stats is not None:
        for k, v in info.items():
            stats[k] = stats.get(k, 0) + v
        stats["steps"] = stats.get("steps", 0) + 1
    return U2, Tw2, S2, info


def harvest_cycle_batch(grids, U0s, Tw0s, mdot_fns, T_fns, f_cycles, n_per_cycle=256,
                        n_max=None, cfg=None, min_cycles=3, tol=None, S0s=None,
                        verbose=False, stats=None):
    """Per-frame periodic harvest with all frames marched together.

    Frames share the grid topology but have their own firing period T_f and
    their own CFL time step dt_f.  All frames take one harvest slice per outer
    iteration on their own clock; within a slice frame f advances
    ``k_f = ceil(dt_sl_f / dt_cfl_f)`` substeps of ``dt_sl_f / k_f`` and frames
    that need fewer substeps are frozen (dt=0) for the remainder of that
    slice.  This is the per-frame substep-mask option: it keeps every frame at
    its own CFL limit (cost = max_f k_f rhs calls per slice, versus sum_f k_f
    for sequential marching); frames that converge early are frozen for good
    and keep their converged result.  Returns a list of per-frame info dicts
    with the same keys harvest_cycle provides for the fields used by
    td_frame/sweep.
    """
    import time as _time
    F = len(grids)
    if F == 0:
        raise ValueError("harvest_cycle_batch: no frames")
    if cfg is None:
        cfg = TDConfig()
    if tol is None:
        tol = float(cfg.tol)
    N = int(n_per_cycle)
    if N < 4:
        raise ValueError("harvest_cycle_batch: n_per_cycle must be >= 4")
    g0 = grids[0]
    n0, nt0, ns0, nl0 = int(g0.n), int(g0.n_tail), int(g0.n_src), int(g0.n_lump)
    f_cycles = np.asarray(f_cycles, float)
    dt_sl_f = 1.0 / f_cycles / N
    T_f = 1.0 / f_cycles
    nm = (N // 2) if n_max is None else min(int(n_max), N // 2)
    gl = batch_grid(grids)
    U = np.concatenate([np.asarray(u, float) for u in U0s], axis=0)
    Tw = np.concatenate([np.asarray(t, float) for t in Tw0s], axis=0)
    S = None
    if nl0:
        S = np.concatenate([np.asarray(g.lump_S0 if s is None else s, float).reshape(-1, 2)
                            for g, s in zip(grids, (S0s or [None] * F))], axis=0)
    if stats is None:
        stats = {}
    for kk in ("state_floor", "recon_floor", "update_floor", "steps"):
        stats.setdefault(kk, 0)
    k_max = max(int(cfg.cycles_max), int(min_cycles), 2)
    p_s = np.empty((F, N, nt0))
    m_s = np.empty((F, N, nt0))
    uv_s = np.empty((F, N, nt0))
    pv_s = np.empty((F, N, ns0))
    a_tail = np.where(gl.t_side < 0, gl.Afl[gl.t_cell], gl.Afr[gl.t_cell])
    active = np.ones(F, bool)
    results = [None] * F
    prev_p = [None] * F
    prev_pv = [None] * F
    prev_A = [None] * F
    hist = [[] for _ in range(F)]
    steps_f = np.zeros(F, int)
    t_wall0 = _time.perf_counter()
    for k in range(1, k_max + 1):
        for j in range(N):
            if not active.any():
                break
            rho, u, p = primitives(U, gl.gamma)
            _rf, uf, _pf = tail_face_state(gl, rho, u, p,
                                           p_min=cfg.p_floor_frac * gl.p_amb)
            p_all = p[gl.t_cell].reshape(F, nt0)
            uv_all = (uf * a_tail).reshape(F, nt0)
            m_all = rho[gl.t_cell].reshape(F, nt0) * uv_all
            pv_all = p[gl.v_cell].reshape(F, ns0)
            lam = np.abs(u) + np.sqrt(gl.gamma * np.maximum(p, 0.0) /
                                      np.maximum(rho, 1e-30))
            lam_f = lam.reshape(F, n0)
            dx_f = gl.dx.reshape(F, n0)
            dt_max_f = np.min(cfg.cfl * dx_f / np.maximum(lam_f, 1e-12), axis=1)
            kk_f = np.ceil(dt_sl_f / np.maximum(dt_max_f, 1e-30)).astype(int)
            kk_f = np.maximum(kk_f, 1)
            kk_f = np.where(active, kk_f, 1)
            dt_step_f = dt_sl_f / kk_f
            kk_max = int(kk_f.max())
            t_sl = (k - 1) * T_f + j * dt_sl_f
            for f in range(F):
                if active[f]:
                    p_s[f, j] = p_all[f]
                    uv_s[f, j] = uv_all[f]
                    m_s[f, j] = m_all[f]
                    pv_s[f, j] = pv_all[f]
            for ss in range(kk_max):
                mask = active & (ss < kk_f)
                if not mask.any():
                    break
                dt_vec = np.where(mask, dt_step_f, 0.0)
                t1 = t_sl + ss * dt_step_f
                t2 = t1 + dt_step_f
                md1 = _batch_ports(mdot_fns, t1, ns0, default=0.0)
                T1 = _batch_ports(T_fns, t1, ns0, default=float(gl.T_amb))
                md2 = _batch_ports(mdot_fns, t2, ns0, default=0.0)
                T2 = _batch_ports(T_fns, t2, ns0, default=float(gl.T_amb))
                U, Tw, S, _inf = batch_step(U, Tw, S, gl, dt_vec, md1, T1,
                                            md2, T2, cfg, stats=stats,
                                            n0=n0, n_lump0=nl0)
            steps_f[active] += kk_f[active]
        t_arr = np.empty((F, N))
        for f in range(F):
            t_arr[f] = (k - 1) * T_f[f] + np.arange(N) * dt_sl_f[f]
        any_active = False
        for f in range(F):
            if not active[f]:
                continue
            rho, u, p = primitives(U, gl.gamma)
            A_um = extract_harmonics(m_s[f].T, t_arr[f], f_cycles[f], nm)
            A_p = extract_harmonics(p_s[f].T, t_arr[f], f_cycles[f], nm)
            A_uv = extract_harmonics(uv_s[f].T, t_arr[f], f_cycles[f], nm)
            A_pv = extract_harmonics(pv_s[f].T, t_arr[f], f_cycles[f], nm)
            rec = {"cycle": k, "steps": int(steps_f[f])}
            res = res_v = None
            dA_rel = np.full((nt0, nm + 1), np.nan)
            dA_max = float("nan")
            conv = False
            if prev_p[f] is not None:
                res = periodicity_residual(prev_p[f].T, p_s[f].T)
                res_v = periodicity_residual(prev_pv[f].T, pv_s[f].T)
                scale = max(float(np.max(np.abs(prev_A[f][:, 1:]))), 1e-30)
                den = np.maximum(np.abs(A_um[:, 1:]), 1e-4 * scale)
                dA_rel = np.full((nt0, nm + 1), 0.0)
                dA_rel[:, 1:] = np.abs(A_um[:, 1:] - prev_A[f][:, 1:]) / den
                dA_max = float(np.max(dA_rel[:, 1:])) if nm >= 1 else 0.0
                rec["res_max"] = float(np.max(res))
                rec["res_valve_max"] = float(np.max(res_v))
                rec["dA_max"] = dA_max
                conv = bool(rec["res_max"] <= tol and dA_max <= tol)
            hist[f].append(rec)
            prev_p[f], prev_pv[f], prev_A[f] = p_s[f].copy(), pv_s[f].copy(), A_um.copy()
            done_now = conv and k >= max(int(min_cycles), 2)
            if done_now:
                active[f] = False
            if done_now or k == k_max or active[f]:
                results[f] = {
                    "U": U[f * n0:(f + 1) * n0].copy(),
                    "Tw": Tw[f * n0:(f + 1) * n0].copy(),
                    "S": (S[f * nl0:(f + 1) * nl0].copy() if S is not None else None),
                    "A_p": A_p, "A_uvol": A_uv, "A_valve_p": A_pv,
                    "res": res, "res_valve": res_v, "dA_rel": dA_rel,
                    "dA_max": dA_max, "cycles_run": int(k),
                    "converged": bool(conv), "tol": float(tol),
                    "steps": int(steps_f[f]), "wall_s": float(_time.perf_counter() - t_wall0),
                    "f_cycle": float(f_cycles[f]), "n_per_cycle": N,
                    "n_max": int(nm), "cycle_history": hist[f],
                    "floors": {kk: int(stats.get(kk, 0)) for kk in
                               ("state_floor", "recon_floor", "update_floor")},
                    "p_cycle": p_s[f].copy(), "m_cycle": m_s[f].copy(),
                    "uv_cycle": uv_s[f].copy(), "pv_cycle": pv_s[f].copy(),
                    "t_cycle": t_arr[f].copy(),
                }
            if active[f]:
                any_active = True
        if verbose:
            print(f"  batch cycle {k:2d}: active={int(active.sum())}/{F} "
                  f"steps={int(steps_f.sum())}")
        if not any_active:
            break
    # frames that never activated/ran? (should not happen) fill last
    for f in range(F):
        if results[f] is None:
            results[f] = {"converged": False, "cycles_run": 0, "steps": 0,
                          "f_cycle": float(f_cycles[f]), "n_per_cycle": N,
                          "n_max": int(nm), "wall_s": float(_time.perf_counter() - t_wall0)}
    return results

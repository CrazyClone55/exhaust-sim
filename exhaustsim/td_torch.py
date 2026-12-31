"""PyTorch mirror of the Branch 4 nonlinear TD solver (:mod:`exhaustsim.td`).

The numpy reference in :mod:`exhaustsim.td` is the definition of the numerics;
this module reproduces :func:`td.rhs`, :func:`td.step` and :func:`td.dt_cfl`
element-for-element in ``torch.float64`` so the same scheme runs on a CUDA
device (or on CPU tensors as a fallback).  Every operation is vectorised over
cells; the only gathers/scatters are the static junction / boundary-face index
arrays prepared once in :func:`to_device`.

Public API (mirrors td.py, same argument meanings):

    to_device(g, device=None, use_cache=True) -> TorchGrid
    rhs(U, g, mdot_ports=None, T_ports=None, Tw=None, cfg=None, t=0.0,
        stats=None, device=None) -> (dU, dTw)
    step(U, Tw, dt, g, mdot_ports=None, T_ports=None, cfg=None, t=0.0,
         stats=None, device=None) -> (U_new, Tw_new, info)
    dt_cfl(g, U=None, cfl=None, cfg=None, device=None) -> float
    advance(U, Tw, g, dt, n_steps, ..., t0=0.0, stats=None) -> (U, Tw, t, stats)

``g`` may be a :class:`exhaustsim.td.TDGrid` (converted on first use and cached
by object identity + device) or an already-built :class:`TorchGrid`.  ``U``,
``Tw``, ``mdot_ports`` and ``T_ports`` may be numpy arrays, Python scalars or
torch tensors; results are always torch tensors on the grid's device.

Numerics parity
---------------
The scheme is copied from td.py unchanged: same floors, minmod reconstruction,
HLLC flux with Einfeldt/Davis speeds, valve stagnation-enthalpy inflow, 0-D
junction characteristic coupling + mixing stagnation temperature, radiating
tail with real radiation resistance, linear damping split into wall/diaphragm
and packing-on-perturbation parts, Darcy friction, Dittus-Boelter wall heat
transfer, SSP-RK2 (Heun) with the same floor-enforcement points.

Places where torch rounding can differ from numpy (all at the level of a few
ULPs, float64, no algorithmic change):

* ``torch.log10`` (Haaland friction factor, only when ``cfg.darcy != 0``) and
  ``torch.pow(x, y)`` (``T**1.5`` in Sutherland viscosity, ``Re**0.8`` and
  ``(pf/pc)**(1/gamma)``) are not guaranteed to be the same libm call as
  numpy's; differences are ~1e-16 relative.
* Reductions (``sum`` in the packing damping factor and the ``index_add``
  junction accumulation) may use a different summation order than numpy's;
  on CUDA ``index_add_`` is atomic and therefore run-to-run non-deterministic
  at the last-bit level.  All sums contain few terms, so this stays at the
  round-off floor.
* ``torch.sqrt`` is correctly rounded on the CPU and on CUDA double precision;
  ``np.sqrt`` is the libm sqrt, so these agree bit-for-bit in practice.

The module imports cleanly without torch installed; the missing dependency is
reported only when one of the public functions is called.

Performance note (measured on the 968-cell stock grid, CPU only): numpy rhs
~0.9-1.0 ms, torch-CPU rhs ~2.2-3.0 ms (speedup ~0.35-0.45x).  With ~1000
cells the torch-CPU path is pure per-op launch overhead (~70 small kernels);
it is not expected to beat numpy single-threaded.  If the CPU torch path is
used, ``torch.set_num_threads(1)`` (or 2) measurably helps (13 threads costs
~20 % more); the win of this module is on CUDA and/or with batching.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import physics as ph
from . import td

try:  # guarded: the main package must not gain a hard torch dependency
    import torch
except Exception:  # pragma: no cover - exercised via subprocess in the tests
    torch = None


_EXAMPLE_MSG = ("exhaustsim.td_torch requires PyTorch (>= 1.10) but 'import torch' "
                "failed; install torch or use exhaustsim.td (numpy)")


def _require_torch():
    if torch is None:
        raise RuntimeError(_EXAMPLE_MSG)


def default_device():
    """CUDA if available, else CPU."""
    _require_torch()
    return torch.device("cuda" if torch.cuda.is_available() else "cpu")


_DTYPE = "float64"


# ---------------------------------------------------------------------------
# device-resident grid
# ---------------------------------------------------------------------------
@dataclass
class _SideSplit:
    """Pre-split (cell, position-in-group) indices for left/right faces."""
    cL: object
    posL: object
    cR: object
    posR: object
    nL: int
    nR: int


def _side_split(cells, sides, device):
    cells = np.asarray(cells, int)
    sides = np.asarray(sides, int)
    ml = sides < 0
    ip = np.nonzero(ml)[0]
    im = np.nonzero(~ml)[0]
    t = lambda a: torch.as_tensor(a, dtype=torch.long, device=device)
    return _SideSplit(cL=t(cells[ip]), posL=t(ip), cR=t(cells[im]),
                      posR=t(im), nL=int(ip.size), nR=int(im.size))


class TorchGrid:
    """Device-resident copy of a :class:`~exhaustsim.td.TDGrid`.

    Built by :func:`to_device`; all floating arrays are ``torch.float64``.
    """

    def __init__(self, g: "td.TDGrid", device):
        self.device = torch.device(device)
        self.dtype = torch.float64
        self.source = g                      # host TDGrid (for re-device/cache)
        self.gamma = float(g.gamma)
        self.n = int(g.n)
        self.p_amb = float(g.p_amb)
        self.T_amb = float(g.T_amb)
        self.n_nodes = int(g.n_nodes)
        self.n_src = int(g.n_src)
        self.n_tail = int(g.t_cell.size)
        self.n_valve = int(g.v_cell.size)
        self.cfg = (g.meta.get("cfg") if isinstance(g.meta, dict) else None) or td.TDConfig()

        dev = self.device
        f = lambda a: torch.as_tensor(np.asarray(a, float), dtype=torch.float64, device=dev)
        i = lambda a: torch.as_tensor(np.asarray(a, int), dtype=torch.long, device=dev)

        A = np.asarray(g.A, float)
        dx = np.asarray(g.dx, float)
        self.A = f(A)
        self.dx = f(dx)
        self.vol = f(A * dx)
        self.d = f(g.d)
        self.P = f(g.P)
        self.PA = f(g.P / A)
        self.cw = f(np.maximum(g.cw, 1e-30))
        self.r_lin = f(g.r_lin)
        self.r_wall = None if g.r_wall is None else f(g.r_wall)
        self.r_pack = None if g.r_pack is None else f(g.r_pack)
        self.r_darcy = f(g.r_darcy)
        self.mdot_mean = None if g.mdot_mean is None else f(g.mdot_mean)
        self.has_r_lin = bool(np.any(np.asarray(g.r_lin) != 0.0))
        self.has_r_darcy = bool(np.any(np.asarray(g.r_darcy) != 0.0))

        self.T0 = f(g.T0)
        self.Tw0 = f(g.Tw0)
        self.tw_default = f(g.Tw if g.Tw is not None else g.Tw0)

        self.l = i(g.l)
        self.r = i(g.r)
        self.lc = i(g.lc)
        self.rc = i(g.rc)
        self.inr = (self.l >= 0) & (self.r >= 0)
        self.Afl = f(g.Afl)
        self.Afr = f(g.Afr)
        self.int_l = i(g.int_l)
        self.int_r = i(g.int_r)
        self.has_int = bool(g.int_l.size)

        # junction faces
        self.jn_cell = i(g.jn_cell)
        self.jn_side = f(g.jn_side)
        self.jn_node = i(g.jn_node)
        self.has_jn = bool(g.jn_cell.size)
        self.jn_split = (_side_split(g.jn_cell, g.jn_side, dev)
                         if self.has_jn else None)

        # valve faces
        self.v_cell = i(g.v_cell)
        self.v_side = f(g.v_side)
        self.v_src = i(g.v_src)
        self.v_rho = f(g.v_rho)
        self.v_p = f(g.v_p)
        self.v_T = f(g.v_T)
        self.has_v = bool(g.v_cell.size)
        self.v_split = (_side_split(g.v_cell, g.v_side, dev)
                        if self.has_v else None)

        # radiating tails
        self.t_cell = i(g.t_cell)
        self.t_side = f(g.t_side)
        self.t_R = f(g.t_R)
        self.has_t = bool(g.t_cell.size)
        self.t_split = (_side_split(g.t_cell, g.t_side, dev)
                        if self.has_t else None)

        # closed walls / transmissive ends
        self.wall_cell = i(g.wall_cell)
        self.wall_side = f(g.wall_side)
        self.has_wall = bool(g.wall_cell.size)
        self.wall_split = (_side_split(g.wall_cell, g.wall_side, dev)
                           if self.has_wall else None)
        self.open_cell = i(g.open_cell)
        self.open_side = f(g.open_side)
        self.has_open = bool(g.open_cell.size)
        self.open_split = (_side_split(g.open_cell, g.open_side, dev)
                           if self.has_open else None)

        # Branch 5 lumped ODE branches (empty arrays when g.n_lump == 0)
        self.n_lump = int(getattr(g, "n_lump", 0) or 0)
        self.has_lump = self.n_lump > 0
        if self.has_lump:
            self.lump_M = f(g.lump_M)
            self.lump_R = f(g.lump_R)
            self.lump_C = f(g.lump_C)
            self.lump_Cfin = torch.isfinite(self.lump_C)
            self.lump_Csafe = torch.where(
                self.lump_Cfin, self.lump_C,
                torch.full_like(self.lump_C, 1.0))
            self.lump_na = i(g.lump_node_a)
            nb = np.asarray(g.lump_node_b, int)
            self.lump_ser = i(nb >= 0)
            self.has_lump_ser = bool(np.any(nb >= 0))
            self.lump_nb = i(np.where(nb >= 0, nb, 0))
            self.lump_ser_idx = i(np.nonzero(nb >= 0)[0])
            self.lump_S0 = f(g.lump_S0)
        else:
            self.lump_M = self.lump_R = self.lump_C = None
            self.lump_Cfin = self.lump_Csafe = None
            self.lump_na = self.lump_nb = self.lump_ser_idx = None
            self.lump_ser = None
            self.has_lump_ser = False
            self.lump_S0 = None

        # face areas of valve faces (static)
        if self.has_v:
            sel = torch.where(self.v_side < 0, self.Afl[self.v_cell],
                              self.Afr[self.v_cell])
            self.v_Aface = sel
        else:
            self.v_Aface = None

    def __repr__(self):
        return (f"TorchGrid(n={self.n}, device={self.device}, dtype={self.dtype}, "
                f"valve={self.n_valve}, tail={self.n_tail}, "
                f"jn_faces={int(self.jn_cell.numel())})")


_CACHE: dict[int, tuple[object, dict[str, "TorchGrid"]]] = {}


def to_device(g, device=None, use_cache: bool = True) -> TorchGrid:
    """Return a cached :class:`TorchGrid` for a host TDGrid on ``device``.

    ``device`` defaults to CUDA if available, else CPU.  Passing an existing
    :class:`TorchGrid` either returns it (same device) or rebuilds it on the
    requested device from its host source grid.
    """
    _require_torch()
    if isinstance(g, TorchGrid):
        dev = default_device() if device is None else torch.device(device)
        if dev == g.device:
            return g
        return to_device(g.source, dev, use_cache=use_cache)
    dev = default_device() if device is None else torch.device(device)
    key = str(dev)
    if use_cache:
        ent = _CACHE.get(id(g))
        if ent is not None and ent[0] is g and key in ent[1]:
            return ent[1][key]
    tg = TorchGrid(g, dev)
    if use_cache:
        ent = _CACHE.get(id(g))
        if ent is None or ent[0] is not g:
            ent = (g, {})
            _CACHE[id(g)] = ent
        ent[1][key] = tg
    return tg


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def _state_tensor(x, tg: TorchGrid):
    if torch.is_tensor(x):
        return x.to(device=tg.device, dtype=tg.dtype)
    return torch.as_tensor(np.asarray(x, float), dtype=tg.dtype, device=tg.device)


def _port_values(x, t, n_src, tg: TorchGrid, default=None):
    if x is None:
        if default is None:
            return None
        return torch.full((n_src,), float(default), dtype=tg.dtype,
                          device=tg.device)
    if callable(x):
        x = x(t)
    if torch.is_tensor(x):
        a = x.detach().to(device=tg.device, dtype=tg.dtype)
    else:
        a = torch.as_tensor(np.asarray(x, float), dtype=tg.dtype,
                            device=tg.device)
    if a.ndim == 0:
        return a.expand(n_src).clone()
    if a.numel() != n_src:
        raise ValueError(f"port array has {int(a.numel())} entries, "
                         f"expected {n_src}")
    return a.reshape(n_src)


def _resolve_cfg(cfg, g, tg: TorchGrid):
    if cfg is None:
        cfg = tg.cfg
    if cfg is None:
        cfg = td.TDConfig()
    return cfg


def _assign(FL, FR, split: _SideSplit, Fm, Fp, Fe):
    if split.nL:
        c = split.cL
        p = split.posL
        FL[c, 0] = Fm[p]
        FL[c, 1] = Fp[p]
        FL[c, 2] = Fe[p]
    if split.nR:
        c = split.cR
        p = split.posR
        FR[c, 0] = Fm[p]
        FR[c, 1] = Fp[p]
        FR[c, 2] = Fe[p]


def _flux3(rho, u, p, gamma):
    gm1 = gamma - 1.0
    m = rho * u
    Fp = m * u + p
    Fe = u * (p / gm1 + 0.5 * rho * u * u + p)
    return m, Fp, Fe


def _hllc(rL, uL, pL, rR, uR, pR, gamma):
    """HLLC flux per unit area (Toro ch. 10), torch mirror of td._hllc."""
    gm1 = gamma - 1.0
    cL = torch.sqrt(gamma * pL / rL)
    cR = torch.sqrt(gamma * pR / rR)
    EL = pL / gm1 + 0.5 * rL * uL * uL
    ER = pR / gm1 + 0.5 * rR * uR * uR

    FLm = rL * uL
    FLp = rL * uL * uL + pL
    FLe = uL * (EL + pL)
    FRm = rR * uR
    FRp = rR * uR * uR + pR
    FRe = uR * (ER + pR)

    SL = torch.minimum(uL - cL, uR - cR)
    SR = torch.maximum(uL + cL, uR + cR)

    tiny = 1e-30
    den = rL * (SL - uL) - rR * (SR - uR)
    den = torch.where(den.abs() < tiny, torch.full_like(den, tiny), den)
    Ss = (pR - pL + rL * uL * (SL - uL) - rR * uR * (SR - uR)) / den

    dL = SL - Ss
    dR = SR - Ss
    dL = torch.where(dL.abs() < tiny, torch.full_like(dL, tiny), dL)
    dR = torch.where(dR.abs() < tiny, torch.full_like(dR, tiny), dR)
    aL = rL * (SL - uL)
    aR = rR * (SR - uR)
    fL = aL / dL
    fR = aR / dR
    gL = torch.where(aL.abs() < tiny, torch.full_like(aL, tiny), aL)
    gR = torch.where(aR.abs() < tiny, torch.full_like(aR, tiny), aR)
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

    Fm = torch.where(left, FLm, torch.where(right, FRm,
                                            torch.where(starL, FL_A_m, FR_A_m)))
    Fp = torch.where(left, FLp, torch.where(right, FRp,
                                            torch.where(starL, FL_A_p, FR_A_p)))
    Fe = torch.where(left, FLe, torch.where(right, FRe,
                                            torch.where(starL, FL_A_e, FR_A_e)))
    return Fm, Fp, Fe


def _minmod(a, b):
    s = torch.sign(a)
    return torch.where(s == torch.sign(b),
                       s * torch.minimum(a.abs(), b.abs()),
                       torch.zeros_like(a))


def _haaland(Re, rel_rough):
    Re = torch.clamp(Re, min=1e-12)
    arg = (rel_rough / 3.7) ** 1.11 + 6.9 / Re
    return 1.0 / (1.8 * torch.log10(torch.clamp(arg, min=1e-30))) ** 2


def _dynamic_viscosity(T):
    return 1.458e-6 * torch.pow(T, 1.5) / (T + 110.4)


def primitives(U, gamma, p_min=1.0, rho_min=1e-9):
    """Torch mirror of :func:`exhaustsim.td.primitives`."""
    _require_torch()
    rho = torch.clamp(U[:, 0], min=rho_min)
    u = U[:, 1] / rho
    p = (gamma - 1.0) * (U[:, 2] - 0.5 * rho * u * u)
    p = torch.clamp(p, min=p_min)
    return rho, u, p


def conserve(rho, u, p, gamma):
    """Torch mirror of :func:`exhaustsim.td.conserve`."""
    _require_torch()
    rho, u, p = (torch.as_tensor(x, dtype=torch.float64) for x in (rho, u, p))
    U = torch.empty((rho.numel(), 3), dtype=torch.float64)
    U[:, 0] = rho
    U[:, 1] = rho * u
    U[:, 2] = p / (gamma - 1.0) + 0.5 * rho * u * u
    return U


# ---------------------------------------------------------------------------
# right-hand side
# ---------------------------------------------------------------------------
def rhs(U, g, mdot_ports=None, T_ports=None, Tw=None, cfg=None, t=0.0,
        stats=None, device=None, S=None, return_lump=False):
    """Semi-discrete dU/dt (and dTw/dt); torch mirror of :func:`td.rhs`.

    Same argument meanings as td.rhs.  ``U``, ``Tw``, ``mdot_ports``,
    ``T_ports`` may be numpy arrays, scalars, callables(t) or torch tensors.
    Returns ``(dU, dTw)`` as torch.float64 tensors on the grid device.
    """
    _require_torch()
    tg = to_device(g, device=device)
    cfg = _resolve_cfg(cfg, g, tg)
    gamma = tg.gamma
    gm1 = gamma - 1.0
    n = tg.n
    dev = tg.device
    dt_ = tg.dtype
    p_min = float(cfg.p_floor_frac * tg.p_amb)
    rho_min = float(cfg.rho_floor_frac * float(ph.density(tg.p_amb, tg.T_amb)))

    U = _state_tensor(U, tg)
    if U.shape != (n, 3):
        raise ValueError(f"U has shape {tuple(U.shape)}, expected ({n}, 3)")

    # ---- primitive state (floored) ---------------------------------------
    rho_raw = U[:, 0]
    trip_r = rho_raw < rho_min
    rho = torch.clamp(rho_raw, min=rho_min)
    u = U[:, 1] / rho
    p_raw = gm1 * (U[:, 2] - 0.5 * rho * u * u)
    trip_p = p_raw < p_min
    p = torch.clamp(p_raw, min=p_min)
    if stats is not None:
        stats["state_floor"] = stats.get("state_floor", 0) + int(
            (trip_r | trip_p).sum().item())

    # ---- MUSCL/minmod reconstruction in (rho, u, p) ----------------------
    if cfg.order >= 2:
        zero = torch.zeros(n, dtype=dt_, device=dev)
        inr = tg.inr
        s_rho = torch.where(inr, _minmod(rho - rho[tg.lc], rho[tg.rc] - rho), zero)
        s_u = torch.where(inr, _minmod(u - u[tg.lc], u[tg.rc] - u), zero)
        s_p = torch.where(inr, _minmod(p - p[tg.lc], p[tg.rc] - p), zero)
    else:
        s_rho = torch.zeros(n, dtype=dt_, device=dev)
        s_u = torch.zeros(n, dtype=dt_, device=dev)
        s_p = torch.zeros(n, dtype=dt_, device=dev)
    rho_L = rho - 0.5 * s_rho
    rho_R = rho + 0.5 * s_rho
    u_L = u - 0.5 * s_u
    u_R = u + 0.5 * s_u
    p_L = p - 0.5 * s_p
    p_R = p + 0.5 * s_p
    tr = (rho_L < rho_min) | (rho_R < rho_min)
    tp = (p_L < p_min) | (p_R < p_min)
    rho_L = torch.clamp(rho_L, min=rho_min)
    rho_R = torch.clamp(rho_R, min=rho_min)
    p_L = torch.clamp(p_L, min=p_min)
    p_R = torch.clamp(p_R, min=p_min)
    if stats is not None:
        stats["recon_floor"] = stats.get("recon_floor", 0) + int(
            (tr | tp).sum().item())

    FL = torch.zeros((n, 3), dtype=dt_, device=dev)
    FR = torch.zeros((n, 3), dtype=dt_, device=dev)

    # ---- interior faces ---------------------------------------------------
    if tg.has_int:
        iL = tg.int_l
        iR = tg.int_r
        Fm, Fp, Fe = _hllc(rho_R[iL], u_R[iL], p_R[iL],
                           rho_L[iR], u_L[iR], p_L[iR], gamma)
        FR[iL, 0] = Fm
        FR[iL, 1] = Fp
        FR[iL, 2] = Fe
        FL[iR, 0] = Fm
        FL[iR, 1] = Fp
        FL[iR, 2] = Fe

    # ---- closed walls -----------------------------------------------------
    if tg.has_wall:
        c = tg.wall_cell
        z = torch.zeros(c.numel(), dtype=dt_, device=dev)
        _assign(FL, FR, tg.wall_split, z, p[c], z)

    # ---- transmissive ends ------------------------------------------------
    if tg.has_open:
        c = tg.open_cell
        Fm, Fp, Fe = _flux3(rho[c], u[c], p[c], gamma)
        _assign(FL, FR, tg.open_split, Fm, Fp, Fe)

    # ---- valve faces ------------------------------------------------------
    if tg.has_v:
        md = _port_values(mdot_ports, t, tg.n_src, tg, default=0.0)
        Tv = _port_values(T_ports, t, tg.n_src, tg, default=None)
        m = md[tg.v_src]
        T0 = tg.v_T if Tv is None else torch.clamp(Tv[tg.v_src], min=1.0)
        vc = tg.v_cell
        A_f = tg.v_Aface
        rhoc = rho[vc]
        uc = u[vc]
        pc = torch.clamp(p[vc], min=p_min)
        mflux = m / A_f
        Rgas = ph.R_AIR
        cp = gamma * Rgas / gm1
        inflow = mflux >= 0.0
        b = mflux * Rgas / (2.0 * cp * pc)
        a = mflux * Rgas * T0 / pc
        uf = 2.0 * a / (1.0 + torch.sqrt(1.0 + 4.0 * a * b))
        Fm_in = mflux
        Fp_in = mflux * uf + pc
        Fe_in = mflux * cp * T0
        Fm_tr, Fp_tr, Fe_tr = _flux3(rhoc, uc, pc, gamma)
        Fm = torch.where(inflow, Fm_in, Fm_tr)
        Fp = torch.where(inflow, Fp_in, Fp_tr)
        Fe = torch.where(inflow, Fe_in, Fe_tr)
        _assign(FL, FR, tg.v_split, Fm, Fp, Fe)

    # ---- radiating tails --------------------------------------------------
    if tg.has_t:
        tc = tg.t_cell
        rc = rho[tc]
        uc = u[tc]
        pc = torch.clamp(p[tc], min=p_min)
        cc = torch.sqrt(gamma * pc / rc)
        Jp = uc + (pc - tg.p_amb) / (rc * cc)
        R = tg.t_R
        uf = Jp / (1.0 + R)
        pf = torch.clamp(tg.p_amb + R * rc * cc * uf, min=p_min)
        rhof = rc * torch.pow(torch.clamp(pf / pc, min=1e-12), 1.0 / gamma)
        Fm, Fp, Fe = _flux3(rhof, uf, pf, gamma)
        _assign(FL, FR, tg.t_split, Fm, Fp, Fe)

    # ---- 0-D junction nodes ----------------------------------------------
    dS = None
    if tg.has_jn:
        jc = tg.jn_cell
        js = tg.jn_side
        rhoj = rho[jc]
        uj = u[jc]
        pj = p[jc]
        cj = torch.sqrt(gamma * pj / rhoj)
        un = js * uj
        w = un + pj / (rhoj * cj)
        Aj = torch.where(js < 0, tg.Afl[jc], tg.Afr[jc])
        num = torch.zeros(tg.n_nodes, dtype=dt_, device=dev)
        den = torch.zeros(tg.n_nodes, dtype=dt_, device=dev)
        num.index_add_(0, tg.jn_node, Aj * rhoj * w)
        den.index_add_(0, tg.jn_node, Aj / cj)
        if tg.has_lump:
            S_ = (tg.lump_S0 if S is None else _state_tensor(S, tg))
            Q_ = S_[:, 0]
            qnet = torch.zeros(tg.n_nodes, dtype=dt_, device=dev)
            qnet.index_add_(0, tg.lump_na, Q_)
            if tg.has_lump_ser:
                si = tg.lump_ser_idx
                qnet.index_add_(0, tg.lump_nb[si], -Q_[si])
            rnum = torch.zeros(tg.n_nodes, dtype=dt_, device=dev)
            rden = torch.zeros(tg.n_nodes, dtype=dt_, device=dev)
            rnum.index_add_(0, tg.jn_node, Aj * rhoj)
            rden.index_add_(0, tg.jn_node, Aj)
            rho_ref = float(ph.density(tg.p_amb, tg.T_amb))
            rho_n = torch.where(
                rden > 0.0, rnum / torch.clamp(rden, min=1e-300),
                torch.full_like(rden, rho_ref))
            pJ_n = torch.where(
                den > 0.0, (num - rho_n * qnet) / torch.clamp(den, min=1e-300),
                torch.full_like(den, tg.p_amb))
        else:
            pJ_n = torch.where(den > 0.0,
                               num / torch.clamp(den, min=1e-300),
                               torch.full_like(den, tg.p_amb))
        pJ_n = torch.clamp(pJ_n, min=p_min)
        pJ = pJ_n[tg.jn_node]
        un_f = w - pJ / (rhoj * cj)
        u_f = js * un_f
        Fm = rhoj * u_f
        Fp = rhoj * u_f * u_f + pJ
        h0j = (gamma / gm1) * pj / rhoj + 0.5 * uj * uj
        T0j = h0j / (gamma * ph.R_AIR / gm1)
        mf = Aj * Fm
        pos = mf > 0.0
        zf = torch.zeros_like(mf)
        mp = torch.zeros(tg.n_nodes, dtype=dt_, device=dev)
        ep = torch.zeros(tg.n_nodes, dtype=dt_, device=dev)
        mp.index_add_(0, tg.jn_node, torch.where(pos, mf, zf))
        ep.index_add_(0, tg.jn_node, torch.where(pos, mf * T0j, zf))
        ma = torch.zeros(tg.n_nodes, dtype=dt_, device=dev)
        ea = torch.zeros(tg.n_nodes, dtype=dt_, device=dev)
        am = mf.abs()
        ma.index_add_(0, tg.jn_node, am)
        ea.index_add_(0, tg.jn_node, am * T0j)
        Tbase = (gamma * ph.R_AIR / gm1) * 1.0
        Tmix = torch.where(mp > 0.0, ep / torch.clamp(mp, min=1e-300),
                           torch.where(ma > 0.0, ea / torch.clamp(ma, min=1e-300),
                                       torch.full_like(mp, Tbase)))
        Fe = Fm * (gamma * ph.R_AIR / gm1) * Tmix[tg.jn_node]
        _assign(FL, FR, tg.jn_split, Fm, Fp, Fe)

        if tg.has_lump:
            dS = torch.zeros_like(S_)
            pa = pJ_n[tg.lump_na]
            v1 = S_[:, 1]
            drive = pa - v1
            if tg.has_lump_ser:
                si = tg.lump_ser_idx
                pb = pJ_n[tg.lump_nb[si]]
                drive = drive.clone()
                drive[si] = pa[si] - pb - v1[si]
            dS[:, 0] = (drive - tg.lump_R * Q_) / tg.lump_M
            if bool(tg.lump_Cfin.any().item()):
                dS[:, 1] = torch.where(tg.lump_Cfin, Q_ / tg.lump_Csafe,
                                       torch.zeros_like(Q_))

    # ---- cell update ------------------------------------------------------
    A = tg.A
    vol = tg.vol
    dU = -(tg.Afr[:, None] * FR - tg.Afl[:, None] * FL) / vol[:, None]
    dU[:, 1] += p * (tg.Afr - tg.Afl) / vol

    mcur = rho * u  # rho*u from the floored primitive state
    if cfg.loss_split:
        raise NotImplementedError(
            "td_torch: cfg.loss_split is not implemented in the Torch kernel "
            "(the NumPy kernel's pressure-sink split); use loss_split=False")
    if tg.has_r_lin:
        if (cfg.damp_pack_on_perturbation and tg.r_pack is not None
                and tg.r_wall is not None and tg.mdot_mean is not None):
            # same gate as td.rhs: the packing loss acts on the perturbation
            # about the operating-point momentum whenever the valves are open
            # (factor = 1); the old clip-ratio ramp diverged from the NumPy
            # kernel.
            factor = 0.0
            if mdot_ports is not None and tg.has_v:
                md_all = _port_values(mdot_ports, t, tg.n_src, tg, default=0.0)
                mean_total = float(tg.mdot_mean[tg.v_cell].sum().item())
                if mean_total > 0.0 and float(md_all[tg.v_src].sum().item()) > 0.0:
                    factor = 1.0
            dU[:, 1] = dU[:, 1] - (
                tg.r_wall * mcur
                + tg.r_pack * (mcur - factor * tg.mdot_mean / A))
        else:
            dU[:, 1] = dU[:, 1] - tg.r_lin * mcur
    if tg.has_r_darcy:
        Tgas = p / (rho * ph.R_AIR)
        mu = _dynamic_viscosity(Tgas)
        Re = rho * u.abs() * tg.d / torch.clamp(mu, min=1e-30)
        fD = torch.where(Re < 2300.0,
                         64.0 / torch.clamp(Re, min=1e-12),
                         _haaland(Re, cfg.darcy_rel_rough))
        dU[:, 1] = dU[:, 1] - tg.r_darcy * fD * rho * u.abs() * u

    # ---- wall heat transfer ----------------------------------------------
    dTw = torch.zeros(n, dtype=dt_, device=dev)
    if cfg.wall_ht:
        if Tw is None:
            Tw = tg.tw_default
        else:
            Tw = _state_tensor(Tw, tg)
        Tgas = p / (rho * ph.R_AIR)
        mu = _dynamic_viscosity(Tgas)
        cp = gamma * ph.R_AIR / gm1
        kg = mu * cp / ph.PR
        Re = rho * u.abs() * tg.d / torch.clamp(mu, min=1e-30)
        Nu = torch.clamp(0.023 * torch.pow(Re, 0.8) * ph.PR ** 0.4, min=3.66)
        h = Nu * kg / tg.d
        q = h * (Tgas - Tw)
        dU[:, 2] = dU[:, 2] - tg.PA * q
        dTw = (tg.P * tg.dx * (q + cfg.h_o * (tg.T_amb - Tw))) / tg.cw
    if return_lump:
        if dS is None:
            dS = torch.zeros((tg.n_lump, 2), dtype=dt_, device=dev)
        return dU, dTw, dS
    return dU, dTw


# ---------------------------------------------------------------------------
# time integration
# ---------------------------------------------------------------------------
def enforce_floors(U, gamma, rho_min, p_min):
    """Torch mirror of :func:`td.enforce_floors`."""
    _require_torch()
    U = torch.as_tensor(U, dtype=torch.float64)
    rho_raw = U[:, 0]
    trip_r = rho_raw < rho_min
    rho = torch.clamp(rho_raw, min=rho_min)
    u = U[:, 1] / rho
    p_raw = (gamma - 1.0) * (U[:, 2] - 0.5 * rho * u * u)
    trip_p = p_raw < p_min
    p = torch.clamp(p_raw, min=p_min)
    nr = int(trip_r.sum().item())
    np_ = int(trip_p.sum().item())
    if nr or np_:
        Un = U.clone()
        Un[:, 0] = rho
        Un[:, 2] = p / (gamma - 1.0) + 0.5 * rho * u * u
        return Un, nr, np_
    return U, 0, 0


def _lump_junction_info(U, tg, cfg):
    """Torch mirror of td._lump_junction_info: p0, wa, wb, rate."""
    gamma = tg.gamma
    rho, u, p = primitives(U, gamma, p_min=cfg.p_floor_frac * tg.p_amb)
    jc, js = tg.jn_cell, tg.jn_side
    rj = rho[jc]
    pj = torch.clamp(p[jc], min=cfg.p_floor_frac * tg.p_amb)
    cj = torch.sqrt(gamma * pj / torch.clamp(rj, min=1e-30))
    Aj = torch.where(js < 0, tg.Afl[jc], tg.Afr[jc])
    w = js * u[jc] + pj / (rj * cj)
    num = torch.zeros(tg.n_nodes, dtype=tg.dtype, device=tg.device)
    den = torch.zeros(tg.n_nodes, dtype=tg.dtype, device=tg.device)
    num.index_add_(0, tg.jn_node, Aj * rj * w)
    den.index_add_(0, tg.jn_node, Aj / torch.clamp(cj, min=1e-30))
    p0 = torch.where(den > 0.0, num / torch.clamp(den, min=1e-300),
                     torch.full_like(den, tg.p_amb))
    rnum = torch.zeros(tg.n_nodes, dtype=tg.dtype, device=tg.device)
    rden = torch.zeros(tg.n_nodes, dtype=tg.dtype, device=tg.device)
    rnum.index_add_(0, tg.jn_node, Aj * rj)
    rden.index_add_(0, tg.jn_node, Aj)
    rho_ref = float(ph.density(tg.p_amb, tg.T_amb))
    rho_n = torch.where(rden > 0.0, rnum / torch.clamp(rden, min=1e-300),
                        torch.full_like(rden, rho_ref))
    ia = tg.lump_na
    wa = torch.where(den[ia] > 0.0,
                     rho_n[ia] / torch.clamp(den[ia], min=1e-300),
                     torch.zeros_like(den[ia]))
    wb = torch.zeros(tg.n_lump, dtype=tg.dtype, device=tg.device)
    if tg.has_lump_ser:
        si = tg.lump_ser_idx
        ib = tg.lump_nb[si]
        wb[si] = torch.where(den[ib] > 0.0,
                             rho_n[ib] / torch.clamp(den[ib], min=1e-300),
                             torch.zeros_like(den[ib]))
    rate = (tg.lump_R + wa + wb) / torch.clamp(tg.lump_M, min=1e-30)
    return p0, wa, wb, rate


def _lump_cn_solve(S, tg, dt, p0, wa, wb):
    """Torch mirror of td._lump_cn_solve (Crank-Nicolson lumped states)."""
    nl = tg.n_lump
    idx = torch.arange(nl, dtype=torch.long, device=tg.device)
    na = tg.lump_na
    L = torch.zeros((tg.n_nodes, nl), dtype=tg.dtype, device=tg.device)
    L.index_put_((na, idx), torch.ones_like(idx, dtype=tg.dtype), accumulate=True)
    if tg.has_lump_ser:
        si = tg.lump_ser_idx
        L.index_put_((tg.lump_nb[si], si),
                     torch.full_like(si, -1.0, dtype=tg.dtype), accumulate=True)
    bi = tg.lump_nb
    B = wa[:, None] * L[na, :] - wb[:, None] * L[bi, :]
    P0 = p0[na].clone()
    if tg.has_lump_ser:
        si = tg.lump_ser_idx
        P0[si] = P0[si] - p0[bi[si]]
    M = tg.lump_M
    R = tg.lump_R
    C = tg.lump_Csafe
    fin = tg.lump_Cfin
    Qo = S[:, 0]
    pc_o = S[:, 1]
    dtv = torch.full_like(M, float(dt))
    A = torch.diag(M / dtv + 0.5 * R) + 0.5 * B
    if bool(fin.any().item()):
        fi = torch.nonzero(fin, as_tuple=False).reshape(-1)
        A[fi, fi] = A[fi, fi] + 0.25 * dt / C[fi]
    rhs = (M / dtv) * Qo - 0.5 * R * Qo - 0.5 * (B @ Qo) + P0
    if bool(fin.any().item()):
        rhs = rhs - torch.where(fin, pc_o + 0.25 * dt * Qo / C,
                                torch.zeros_like(rhs))
    Qn = torch.linalg.solve(A, rhs)
    Sn = S.clone()
    Sn[:, 0] = Qn
    if bool(fin.any().item()):
        pc_new = pc_o + 0.5 * dt * (Qo + Qn) / C
        Sn[:, 1] = torch.where(fin, pc_new, pc_o)
    return Sn


def step(U, Tw, dt, g, mdot_ports=None, T_ports=None, cfg=None, t=0.0,
         stats=None, device=None, S=None, return_lump=False):
    """One SSP-RK2 (Heun) step; torch mirror of :func:`td.step`."""
    _require_torch()
    tg = to_device(g, device=device)
    cfg = _resolve_cfg(cfg, g, tg)
    if Tw is None:
        Tw = tg.tw_default
    else:
        Tw = _state_tensor(Tw, tg)
    U = _state_tensor(U, tg)
    info = {"state_floor": 0, "recon_floor": 0, "update_floor": 0}
    gamma = tg.gamma
    p_min = float(cfg.p_floor_frac * tg.p_amb)
    rho_min = float(cfg.rho_floor_frac * float(ph.density(tg.p_amb, tg.T_amb)))
    dt = float(dt)

    if tg.has_lump or return_lump:
        if S is None:
            S = tg.lump_S0
        S = _state_tensor(S, tg)
        stiff_lump = False
        if tg.has_lump and tg.has_jn:
            _p0, _wa, _wb, _rate = _lump_junction_info(U, tg, cfg)
            stiff_lump = bool(float(torch.max(_rate).item()) * dt > 0.25)
        if stiff_lump:
            S_imp = _lump_cn_solve(S, tg, dt, _p0, _wa, _wb)
            dU1, dTw1, _dS1 = rhs(U, tg, mdot_ports, T_ports, Tw, cfg, t=t,
                                  stats=info, S=S_imp, return_lump=True)
            U1 = U + dt * dU1
            Tw1 = Tw + dt * dTw1
            U1, nr, np_ = enforce_floors(U1, gamma, rho_min, p_min)
            dU2, dTw2, _dS2 = rhs(U1, tg, mdot_ports, T_ports, Tw1, cfg,
                                  t=t + dt, stats=info, S=S_imp,
                                  return_lump=True)
            U2 = 0.5 * (U + U1 + dt * dU2)
            Tw2 = 0.5 * (Tw + Tw1 + dt * dTw2)
            S2 = S_imp
            U2, nr2, np2 = enforce_floors(U2, gamma, rho_min, p_min)
        else:
            dU1, dTw1, dS1 = rhs(U, tg, mdot_ports, T_ports, Tw, cfg, t=t,
                                 stats=info, S=S, return_lump=True)
            U1 = U + dt * dU1
            Tw1 = Tw + dt * dTw1
            U1, nr, np_ = enforce_floors(U1, gamma, rho_min, p_min)
            S1 = S + dt * dS1
            dU2, dTw2, dS2 = rhs(U1, tg, mdot_ports, T_ports, Tw1, cfg,
                                 t=t + dt, stats=info, S=S1, return_lump=True)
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

    dU1, dTw1 = rhs(U, tg, mdot_ports, T_ports, Tw, cfg, t=t, stats=info)
    U1 = U + dt * dU1
    Tw1 = Tw + dt * dTw1
    U1, nr, np_ = enforce_floors(U1, gamma, rho_min, p_min)

    dU2, dTw2 = rhs(U1, tg, mdot_ports, T_ports, Tw1, cfg, t=t + dt, stats=info)
    U2 = 0.5 * (U + U1 + dt * dU2)
    Tw2 = 0.5 * (Tw + Tw1 + dt * dTw2)
    U2, nr2, np2 = enforce_floors(U2, gamma, rho_min, p_min)
    info["update_floor"] = nr + np_ + nr2 + np2
    if stats is not None:
        for k, v in info.items():
            stats[k] = stats.get(k, 0) + v
        stats["steps"] = stats.get("steps", 0) + 1
    if return_lump:
        return U2, Tw2, info, (tg.lump_S0.clone() if tg.has_lump else
                               torch.zeros((0, 2), dtype=tg.dtype,
                                           device=tg.device))
    return U2, Tw2, info


def _batch_step_t(U, Tw, S, tg, F, n0, nl0, dt_vec_f, mdot1, T1,
                  mdot2, T2, cfg, stats):
    """Torch mirror of :func:`td.batch_step` on a stacked super-grid.

    ``U`` (F*n0, 3), ``Tw`` (F*n0,), ``S`` (F*nl0, 2) or None, and the port
    arrays (F*n_src,) are flat super-grid arrays; ``dt_vec_f`` is the per-frame
    step (frames with dt == 0 are frozen).  Returns (U2, Tw2, S2, info).
    """
    dev = tg.device
    dt_ = tg.dtype
    gamma = tg.gamma
    p_min = float(cfg.p_floor_frac * tg.p_amb)
    rho_min = float(cfg.rho_floor_frac * float(ph.density(tg.p_amb, tg.T_amb)))
    info = {"state_floor": 0, "recon_floor": 0, "update_floor": 0}

    dt_vec_f = np.asarray(dt_vec_f, float)
    dt_cell = torch.as_tensor(np.repeat(dt_vec_f, n0), dtype=dt_,
                              device=dev)                 # (F*n0,)
    dt_col = dt_cell[:, None]
    has_lump = bool(tg.has_lump)
    if has_lump and S is None:
        S = tg.lump_S0
    if has_lump and not torch.is_tensor(S):
        S = _state_tensor(S, tg)
    dt_l = (torch.as_tensor(np.repeat(dt_vec_f, nl0), dtype=dt_, device=dev)
            if has_lump else torch.zeros(0, dtype=dt_, device=dev))

    stiff_lump = False
    if has_lump and tg.has_jn:
        _p0, _wa, _wb, _rate = _lump_junction_info(U, tg, cfg)
        stiff_lump = bool(float(torch.max(_rate * dt_l).item()) > 0.25) if dt_l.numel() else False

    if stiff_lump:
        # Crank-Nicolson per frame with that frame's dt (the implicit matrix
        # is dt-dependent, so it cannot be shared across frames).
        nn0 = tg.n_nodes // F
        parts = []
        for f in range(F):
            sl = slice(f * nl0, (f + 1) * nl0)
            if dt_vec_f[f] <= 0.0:
                parts.append(S[sl].clone())
                continue
            nn = slice(f * nn0, (f + 1) * nn0)
            ser = tg.lump_ser[sl].bool()
            nb_f = torch.where(ser, tg.lump_nb[sl] - f * nn0,
                               torch.full_like(tg.lump_nb[sl], -1))
            # Build a lightweight per-frame view of the lumped arrays.
            class _FrameGrid:
                pass
            fg = _FrameGrid()
            idx_a = tg.lump_na[sl] - f * nn0
            fg.n_lump = nl0
            fg.n_nodes = nn0
            fg.device = dev
            fg.dtype = dt_
            fg.lump_na = idx_a
            fg.lump_nb = torch.where(ser, nb_f, torch.zeros_like(nb_f))
            fg.lump_ser_idx = torch.nonzero(ser, as_tuple=False).reshape(-1)
            fg.has_lump_ser = bool(ser.any().item())
            fg.lump_M = tg.lump_M[sl]
            fg.lump_R = tg.lump_R[sl]
            fg.lump_C = tg.lump_C[sl]
            fg.lump_Cfin = tg.lump_Cfin[sl]
            fg.lump_Csafe = tg.lump_Csafe[sl]
            parts.append(_lump_cn_solve(
                S[sl], fg, float(dt_vec_f[f]), _p0[nn],
                _wa[sl], _wb[sl]))
        S_imp = torch.cat(parts, dim=0) if parts else S
        dU1, dTw1, _dS1 = rhs(U, tg, mdot1, T1, Tw, cfg, t=0.0,
                              stats=info, S=S_imp, return_lump=True)
        U1 = U + dt_col * dU1
        Tw1 = Tw + dt_cell * dTw1
        U1, nr, np_ = enforce_floors(U1, gamma, rho_min, p_min)
        dU2, dTw2, _dS2 = rhs(U1, tg, mdot2, T2, Tw1, cfg, t=0.0,
                              stats=info, S=S_imp, return_lump=True)
        U2 = 0.5 * (U + U1 + dt_col * dU2)
        Tw2 = 0.5 * (Tw + Tw1 + dt_cell * dTw2)
        S2 = S_imp
        U2, nr2, np2 = enforce_floors(U2, gamma, rho_min, p_min)
    else:
        dU1, dTw1, dS1 = rhs(U, tg, mdot1, T1, Tw, cfg, t=0.0,
                             stats=info, S=S, return_lump=True)
        U1 = U + dt_col * dU1
        Tw1 = Tw + dt_cell * dTw1
        U1, nr, np_ = enforce_floors(U1, gamma, rho_min, p_min)
        S1 = S + dt_l[:, None] * dS1 if has_lump else S
        dU2, dTw2, dS2 = rhs(U1, tg, mdot2, T2, Tw1, cfg, t=0.0,
                             stats=info, S=S1, return_lump=True)
        U2 = 0.5 * (U + U1 + dt_col * dU2)
        Tw2 = 0.5 * (Tw + Tw1 + dt_cell * dTw2)
        U2, nr2, np2 = enforce_floors(U2, gamma, rho_min, p_min)
        S2 = (0.5 * (S + S1 + dt_l[:, None] * dS2)) if has_lump else S
    info["update_floor"] = nr + np_ + nr2 + np2
    if stats is not None:
        for k, v in info.items():
            stats[k] = stats.get(k, 0) + v
        stats["steps"] = stats.get("steps", 0) + 1
    return U2, Tw2, S2, info


def advance_batch(U, Tw, S, grids, dt_vec_f, mdot1, T1, mdot2, T2,
                  cfg=None, stats=None, device=None, T0=None, gamma=None,
                  stacked=None, torch_grid=None):
    """Batched Heun step over F frames on the same grid topology (torch).

    Per-frame state layout (matching :func:`exhaustsim.td.harvest_cycle_batch`
    and :func:`exhaustsim.td.batch_step` semantics):

    ``U``        [F, n_cells, 3] mass/momentum/energy, frame-major
    ``Tw``       [F, n_cells] wall temperatures
    ``S``        [F, n_lump, 2] lumped branch (Q, p_c) states (None when the
                 topology has no lumped branches)
    ``grids``    list of F TDGrids with identical topology + area
                 (``td.batch_grid`` rules; per-frame T0/dx/props may differ)
    ``dt_vec_f`` [F] per-frame substep dt; a frame with dt == 0 is frozen
    ``mdot1/T1``, ``mdot2/T2``  [F, n_src] valve boundary values at the two
                 Heun stages, evaluated by the caller at each frame's own
                 physical substep time (frames are not synchronised in time)
    ``T0``       optional [F, n_cells] override of the stacked cell temperatures
    ``gamma``    optional [F] per-frame ratio of specific heats; must be equal
                 for all frames (td.batch_step also uses one scalar gamma for
                 the batch) -- a varying array raises ValueError and the caller
                 should march the frames separately.

    All frames are stacked into one disjoint super-grid with
    :func:`exhaustsim.td.batch_grid` (so x, junction, valve, tail, wall and
    lumped index arrays are shared) and advanced in a single torch kernel
    launch sequence on ``device`` (default CUDA if available else CPU).  The
    result is returned as numpy arrays in the same per-frame layout; use
    :func:`exhaustsim.backend.td_advance_batch` for the automatic
    torch-or-numpy dispatch.
    """
    _require_torch()
    F = len(grids)
    if F == 0:
        raise ValueError("advance_batch: no frames")
    if cfg is None:
        cfg = td.TDConfig()
    g0 = grids[0]
    n0, nl0 = int(g0.n), int(g0.n_lump)
    gl = td.batch_grid(grids)
    if stacked is not None:
        gl = stacked
    if T0 is not None:
        T0a = np.asarray(T0, float)
        if T0a.size != F * n0:
            raise ValueError(f"advance_batch: T0 has {T0a.size} entries, "
                             f"expected {F * n0}")
        gl.T0 = T0a.reshape(-1)
    if gamma is not None:
        ga = np.asarray(gamma, float).reshape(-1)
        if ga.size == 1:
            ga = np.full(F, float(ga[0]))
        if ga.size != F:
            raise ValueError(f"advance_batch: gamma has {ga.size} entries, "
                             f"expected {F} or 1")
        if not np.allclose(ga, float(g0.gamma), rtol=0, atol=1e-12):
            raise ValueError("advance_batch: per-frame gamma differs; "
                             "td.batch_step requires one gamma for the batch")
    tg = torch_grid if torch_grid is not None else to_device(gl, device=device)
    dt_vec_f = np.asarray(dt_vec_f, float).reshape(F)

    def flat(x, shapefn):
        if x is None:
            return None
        a = x.detach().cpu().numpy() if torch.is_tensor(x) else np.asarray(x, float)
        return torch.as_tensor(np.asarray(a, float).reshape(-1),
                               dtype=torch.float64, device=tg.device)

    Uf = flat(U, None)
    if Uf.numel() != F * n0 * 3:
        raise ValueError(f"advance_batch: U has {Uf.numel()} entries, "
                         f"expected {F * n0 * 3}")
    Uf = Uf.reshape(F * n0, 3)
    Twf = flat(Tw, None).reshape(F * n0)
    Sf = flat(S, None) if (nl0 and S is not None) else None
    if Sf is not None:
        if Sf.numel() != F * nl0 * 2:
            raise ValueError(f"advance_batch: S has {Sf.numel()} entries, "
                             f"expected {F * nl0 * 2}")
        Sf = Sf.reshape(F * nl0, 2)

    def ports(x):
        if x is None:
            return None
        a = x.detach().cpu().numpy() if torch.is_tensor(x) else np.asarray(x, float)
        return torch.as_tensor(np.asarray(a, float).reshape(-1),
                               dtype=torch.float64, device=tg.device)

    U2, Tw2, S2, _info = _batch_step_t(
        Uf, Twf, Sf, tg, F, n0, nl0, dt_vec_f,
        ports(mdot1), ports(T1), ports(mdot2), ports(T2), cfg, stats)
    Uo = U2.detach().cpu().numpy().reshape(F, n0, 3)
    Two = Tw2.detach().cpu().numpy().reshape(F, n0)
    So = (S2.detach().cpu().numpy().reshape(F, nl0, 2)
          if (nl0 and S2 is not None) else None)
    return Uo, Two, So


def dt_cfl(g, U=None, cfl=None, cfg=None, device=None):
    """CFL time step; torch mirror of :func:`td.dt_cfl` (returns a float)."""
    _require_torch()
    tg = to_device(g, device=device)
    cfg = _resolve_cfg(cfg, g, tg)
    cfl = cfg.cfl if cfl is None else float(cfl)
    if U is not None:
        U = _state_tensor(U, tg)
        rho = torch.clamp(U[:, 0], min=3e-12)
        u = U[:, 1] / rho
        p = (tg.gamma - 1.0) * (U[:, 2] - 0.5 * rho * u * u)
        p = torch.clamp(p, min=0.0)
        c = torch.sqrt(tg.gamma * p / torch.clamp(rho, min=1e-30))
        lam = u.abs() + c
    else:
        lam = torch.sqrt(tg.gamma * ph.R_AIR * tg.T0)
    dtv = cfl * tg.dx / torch.clamp(lam, min=1e-12)
    return float(dtv.min().item())


def advance(U, Tw, g, dt, n_steps, mdot_ports=None, T_ports=None, cfg=None,
            t0=0.0, stats=None, device=None, S=None, return_lump=False):
    """Fixed-dt loop of :func:`step`; returns (U, Tw, t, stats[, S])."""
    _require_torch()
    tg = to_device(g, device=device)
    if stats is None:
        stats = {}
    U = _state_tensor(U, tg)
    Tw = tg.tw_default if Tw is None else _state_tensor(Tw, tg)
    t = float(t0)
    if tg.has_lump or return_lump:
        S = tg.lump_S0 if S is None else _state_tensor(S, tg)
        for _ in range(int(n_steps)):
            U, Tw, _info, S = step(U, Tw, dt, tg, mdot_ports, T_ports, cfg,
                                   t=t, stats=stats, S=S, return_lump=True)
            t += float(dt)
        if return_lump:
            return U, Tw, t, stats, S
        return U, Tw, t, stats
    for _ in range(int(n_steps)):
        U, Tw, _info = step(U, Tw, dt, tg, mdot_ports, T_ports, cfg, t=t,
                            stats=stats)
        t += float(dt)
    return U, Tw, t, stats

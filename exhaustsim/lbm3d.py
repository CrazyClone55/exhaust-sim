"""Branch 7 Phase 1a -- D3Q19 TRT + WALE lattice-Boltzmann core on voxel masks.

Pure NumPy kernel (float32 or float64) with an optional PyTorch mirror behind a
flag (``backend="torch"`` / ``EXHAUSTSIM_BACKEND``; see :func:`lbm_backend`),
following the ``exhaustsim/backend.py`` selection pattern.  No new dependency.

Nondimensionalisation (lattice units everywhere inside the kernel)
------------------------------------------------------------------
    dx_lat = 1, dt_lat = 1, c_s = 1/sqrt(3), rho0_lat = 1

    physical cell size        dx      = 4 mm default
    physical speed of sound   c       = sqrt(gamma R T)          [m/s]
    time step                 dt      = dx / (sqrt(3) c)         [s]
    velocity scale            U0      = dx / dt = sqrt(3) c      [m/s]
    density scale             rho0    = p0 / (R T)               [kg/m3]
    pressure perturbation     p'      = rho0 c^2 (rho_lat - 1) = gamma p0 (rho_lat - 1)
    kinematic viscosity       nu_lat  = nu_SI dt / dx^2
    lattice velocity          u_lat   = u_SI / U0 = Ma / sqrt(3)
    lattice frequency         f_lat   = f_SI * dt

At dx = 4 mm, T = 551 K, gamma = 1.35 (c = 462.1 m/s): dt = 5.00 us, U0 =
800.4 m/s, Ma 0.15 -> u_lat = 0.0866, 60 000 steps per 0.3 s of physical time,
40 kHz output = every 5th step (spec section 2.3).  Kinematic viscosity from
Sutherland's law at 551 K, p0: nu_SI = 4.45e-5 m^2/s -> nu_lat = 1.39e-5.

Solver
------
* D3Q19 lattice, TRT collision with magic parameter Lambda = 3/16 [literature],
  shear relaxation rate from the (molecular + SGS) viscosity:
      tau_+ = 1/2 + 3 nu_eff,   tau_- = 1/2 + (tau_+ - 1/2) / Lambda
  (ratio convention for the magic parameter: Lambda = (tau_+ - 1/2)/(tau_- - 1/2))
* WALE sub-grid model, C_w = 0.325 [literature], Delta = 1 (lattice);
  Smagorinsky optional, C_s = 0.17 [literature].
* Halfway bounce-back no-slip on the voxel mask walls (``mask == False`` is
  solid; the domain bounding-box faces are handled by the inlet/outlet BCs).
* Inlet: pressure (pulsating density) or velocity Dirichlet with non-equilibrium
  extrapolation of the outgoing population, plus a prescribed mean velocity
  (mean Mach).
* Outlet: pressure Dirichlet (rho = 1) with velocity extrapolation, plus
  optional absorbing sponge layer (damps toward the target equilibrium).
* Point probes: rho(t) and u(t) in lattice units at chosen cells.
* Optional Guo body force (used for the Poiseuille validation).

All constants are tagged: [literature] standard LBM/CFD values, [estimated]
numerical guards introduced here.
"""
from __future__ import annotations

import math
import os

import numpy as np

# --------------------------------------------------------------------------- #
# physical constants (same values as exhaustsim/physics.py)                    #
# --------------------------------------------------------------------------- #
R_AIR = 287.05           # [literature] J/(kg K) specific gas constant
GAMMA_DEFAULT = 1.35     # [literature] hot exhaust gas (physics.GAMMA)
P_ATM = 101325.0         # [literature] Pa
SUTH_MU = 1.458e-6       # [literature] Sutherland constant, kg/(m s K^0.5)
SUTH_T = 110.4           # [literature] Sutherland temperature, K

# --------------------------------------------------------------------------- #
# lattice constants                                                            #
# --------------------------------------------------------------------------- #
# D3Q19 direction ordering: 0 rest; 1..6 axis; 7..10 xy; 11..14 xz; 15..18 yz
_C_LIST = [
    (0, 0, 0),
    (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1),
    (1, 1, 0), (-1, -1, 0), (1, -1, 0), (-1, 1, 0),
    (1, 0, 1), (-1, 0, -1), (1, 0, -1), (-1, 0, 1),
    (0, 1, 1), (0, -1, -1), (0, 1, -1), (0, -1, 1),
]
C = np.array(_C_LIST, dtype=np.int64)                      # (19, 3)
CX, CY, CZ = C[:, 0], C[:, 1], C[:, 2]
OPP = np.array([0, 2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 12, 11, 14, 13, 16, 15, 18, 17],
               dtype=np.int64)
W = np.array([1.0 / 3.0] + [1.0 / 18.0] * 6 + [1.0 / 36.0] * 12, dtype=np.float64)
W0, W1, W2 = 1.0 / 3.0, 1.0 / 18.0, 1.0 / 36.0
PAIRS = [(1, 2), (3, 4), (5, 6), (7, 8), (9, 10), (11, 12), (13, 14), (15, 16),
         (17, 18)]
CS2 = 1.0 / 3.0                  # [literature] c_s^2
LAMBDA_TRT = 3.0 / 16.0          # [literature] TRT magic parameter (spec section 2.1)
CW_WALE = 0.325                  # [literature] WALE coefficient (Nicoud & Ducros 1999)
CS_SMAG = 0.17                   # [literature] Smagorinsky coefficient
INF = float("inf")

_PX = (1, 7, 9, 11, 13)
_NX = (2, 8, 10, 12, 14)
_PY = (3, 7, 10, 15, 17)
_NY = (4, 8, 9, 16, 18)
_PZ = (5, 11, 14, 15, 18)
_NZ = (6, 12, 13, 16, 17)


# --------------------------------------------------------------------------- #
# SI <-> lattice scales                                                        #
# --------------------------------------------------------------------------- #
def sutherland_mu(T):
    """Dynamic viscosity, Sutherland's law [kg/(m s)] [literature]."""
    return SUTH_MU * T ** 1.5 / (T + SUTH_T)


def si_scales(dx_m=4.0e-3, T=551.0, gamma=GAMMA_DEFAULT, p0=P_ATM,
              nu_SI=None, u_SI=None):
    """Scale factors between lattice and SI units at the chosen dx / T.

    Returns a dict with the lattice-unit definitions documented in the module
    docstring.  ``nu_SI`` defaults to Sutherland's law at T, p0; ``u_SI`` is an
    optional physical velocity whose lattice value is reported as ``u_lat``.
    """
    c = math.sqrt(gamma * R_AIR * T)
    dt = dx_m / (math.sqrt(3.0) * c)
    U0 = dx_m / dt
    rho0 = p0 / (R_AIR * T)
    if nu_SI is None:
        nu_SI = sutherland_mu(T) / rho0
    nu_lat = nu_SI * dt / dx_m ** 2
    out = {
        "dx_m": float(dx_m), "T_K": float(T), "gamma": float(gamma),
        "p0_Pa": float(p0), "c_s_SI": c, "dt_s": dt, "U0_mps": U0,
        "rho0_SI": rho0, "nu_SI": float(nu_SI), "nu_lat": nu_lat,
        "tau_plus": 0.5 + 3.0 * nu_lat,
        "pressure_scale_Pa": rho0 * c * c,      # = gamma p0
        "density_scale": rho0,
        "steps_per_s": 1.0 / dt,
    }
    if u_SI is not None:
        out["u_lat"] = float(u_SI) / U0
        out["Mach"] = float(u_SI) / c
    return out


# --------------------------------------------------------------------------- #
# small helpers                                                                #
# --------------------------------------------------------------------------- #
def _shift3(arr, c):
    """out[x] = arr[x - c] with zero fill outside the domain (c in {-1,0,1}^3)."""
    out = np.zeros_like(arr)
    ds, ss = [], []
    for ax in range(3):
        cc = int(c[ax])
        if cc == 1:
            ds.append(slice(1, None)); ss.append(slice(None, -1))
        elif cc == -1:
            ds.append(slice(None, -1)); ss.append(slice(1, None))
        else:
            ds.append(slice(None)); ss.append(slice(None))
    out[tuple(ds)] = arr[tuple(ss)]
    return out


def equilibrium(rho, ux=0.0, uy=0.0, uz=0.0, dtype=np.float32):
    """Equilibrium populations for scalar or array rho, u (lattice units).

    Returns array shape (19, ...) with the shape of the broadcast inputs.
    """
    rho = np.asarray(rho, dtype=dtype)
    ux = np.asarray(ux, dtype=dtype) + 0.0 * rho
    uy = np.asarray(uy, dtype=dtype) + 0.0 * rho
    uz = np.asarray(uz, dtype=dtype) + 0.0 * rho
    usq = ux * ux + uy * uy + uz * uz
    base = 1.0 - 1.5 * usq
    out = np.empty((19,) + rho.shape, dtype=dtype)
    for d in range(19):
        cu = CX[d] * ux + CY[d] * uy + CZ[d] * uz
        out[d] = (W[d] * rho) * (base + 4.5 * cu * cu + 3.0 * cu)
    return out


def linear_dispersion(k, nu, Lambda=LAMBDA_TRT):
    """Exact linear dispersion of the D3Q19 TRT scheme, plane wave along x.

    Linearises streaming + TRT collision about the rest state and solves the
    19x19 eigenvalue problem for the acoustic mode (lambda closest to
    exp(-i k c_s)).  Returns ``(c_phase, alpha)`` in lattice units where the
    mode behaves as exp(i (k x - omega t)), omega = c_phase k - i alpha.
    ``sgs=False`` (molecular viscosity only); no walls, no mean flow.
    """
    k = np.atleast_1d(np.asarray(k, dtype=float))
    tau_p = 0.5 + 3.0 * nu
    if tau_p <= 0.5:
        raise ValueError("nu must be > 0")
    tau_m = 0.5 + (tau_p - 0.5) / Lambda
    sp = 1.0 / tau_p
    sm = 1.0 / tau_m
    meq = W[:, None] * (1.0 + 3.0 * (C @ C.T))        # (19,19)
    S = np.zeros((19, 19))
    for i in range(19):
        S[i, i] += 0.5 * (sp + sm)
        S[i, OPP[i]] += 0.5 * (sp - sm)
    A0 = np.eye(19) - S + S @ meq
    out_c = np.empty_like(k)
    out_a = np.empty_like(k)
    for j, kk in enumerate(k):
        ph = np.exp(-1j * kk * CX.astype(float))
        A = ph[:, None] * A0
        lam = np.linalg.eigvals(A)
        ref = np.exp(-1j * kk / math.sqrt(3.0))
        lam = lam[np.argmin(np.abs(lam - ref))]
        w = 1j * np.log(lam)
        out_c[j] = w.real / kk
        out_a[j] = -w.imag
    return out_c, out_a


def _shift_axis(a, ax, cc, periodic):
    """Shift a along axis ax by cc (out[x] = a[x - cc]), periodic or zero fill."""
    if cc == 0:
        return a
    if periodic:
        return np.roll(a, int(cc), axis=ax)
    out = np.zeros_like(a)
    sl_d = [slice(None)] * 3
    sl_s = [slice(None)] * 3
    if cc > 0:
        sl_d[ax] = slice(1, None); sl_s[ax] = slice(None, -1)
    else:
        sl_d[ax] = slice(None, -1); sl_s[ax] = slice(1, None)
    out[tuple(sl_d)] = a[tuple(sl_s)]
    return out


def duct_mask(nx, ny, nz, wall=1):
    """Straight duct mask: fluid over all x, interior in y and z.

    Cross-section is (ny - 2*wall) x (nz - 2*wall) fluid cells; if
    ``wall == 0`` the mask is fully fluid (periodic / no walls).
    """
    m = np.zeros((nx, ny, nz), dtype=bool)
    if wall > 0:
        m[:, wall:ny - wall, wall:nz - wall] = True
    else:
        m[...] = True
    return m


def lbm_backend(want=None):
    """Kernel backend: ("numpy","cpu") or ("torch","cuda"|"cpu").

    Same selection rule as ``backend.td_backend``: ``auto`` picks torch only
    when a CUDA device is present (CPU torch is slower than NumPy); ``torch``
    forces torch (CUDA if available else CPU); ``numpy`` forces NumPy.  The
    env var EXHAUSTSIM_BACKEND overrides ``want=None``.
    """
    if want is None:
        want = os.environ.get("EXHAUSTSIM_BACKEND", "auto")
    want = str(want).lower()
    if want in ("numpy", "cpu"):
        return ("numpy", "cpu")
    try:
        import torch
    except Exception:
        return ("numpy", "cpu")
    if torch.cuda.is_available():
        return ("torch", "cuda")
    if want == "torch":
        return ("torch", "cpu")
    return ("numpy", "cpu")


# --------------------------------------------------------------------------- #
# solver                                                                       #
# --------------------------------------------------------------------------- #
class LBM3D:
    """D3Q19 TRT + (WALE | Smagorinsky) LBM on a boolean fluid mask.

    Parameters
    ----------
    mask : (nx, ny, nz) bool, True = fluid cell.  Walls (False) get halfway
        bounce-back no-slip.
    dx_m, T, gamma, p0 : SI mapping (see :func:`si_scales`).
    nu_SI : physical kinematic viscosity; default Sutherland at T, p0.
    nu : lattice kinematic viscosity; overrides nu_SI.
    Lambda : TRT magic parameter (default 3/16).
    sgs : "wale" (default), "smagorinsky" or None.
    Cw, Cs : SGS coefficients (0.325, 0.17).
    nu_min : lattice viscosity floor [estimated] guarding tau_+ - 1/2 == 0.
    dtype : np.float32 (default) or np.float64.
    backend : None/"auto"/"numpy"/"torch".
    """

    def __init__(self, mask, *, dx_m=4.0e-3, T=551.0, gamma=GAMMA_DEFAULT,
                 p0=P_ATM, nu_SI=None, nu=None, Lambda=LAMBDA_TRT, sgs="wale",
                 Cw=CW_WALE, Cs=CS_SMAG, nu_min=1.0e-6, dtype=np.float32,
                 backend=None, u_SI=None, periodic=(False, False, False)):
        mask = np.asarray(mask, dtype=bool)
        if mask.ndim != 3:
            raise ValueError("mask must be a 3-D bool array")
        if not mask.any():
            raise ValueError("mask has no fluid cells")
        self.mask = mask
        self.periodic = tuple(bool(v) for v in periodic)
        self.shape = tuple(int(v) for v in mask.shape)
        self.n_cells = int(mask.size)
        self.n_fluid = int(mask.sum())
        self.dtype = np.dtype(dtype).type
        self.dx_m = float(dx_m)
        self.T = float(T)
        self.gamma = float(gamma)
        self.p0 = float(p0)

        self.scales = si_scales(dx_m, T, gamma, p0, nu_SI=nu_SI, u_SI=u_SI)
        self.c_s_SI = self.scales["c_s_SI"]
        self.dt_s = self.scales["dt_s"]
        self.U0 = self.scales["U0_mps"]
        self.rho0_SI = self.scales["rho0_SI"]
        if nu is not None:
            self.nu = float(nu)
            self.nu_SI = self.nu * dx_m ** 2 / self.dt_s
        else:
            self.nu_SI = float(self.scales["nu_SI"])
            self.nu = float(self.scales["nu_lat"])
        self.Lambda = float(Lambda)
        self.sgs = None if sgs in (None, "none", "off", False) else str(sgs).lower()
        if self.sgs not in (None, "wale", "smagorinsky"):
            raise ValueError("sgs must be 'wale', 'smagorinsky' or None")
        self.Cw = float(Cw)
        self.Cs = float(Cs)
        self.nu_min = float(nu_min)

        name, dev = backend if isinstance(backend, (tuple, list)) else lbm_backend(backend)
        self.backend = (str(name), str(dev))
        if self.sgs is not None and self.nu < self.nu_min:
            pass  # nu_eff is floored per call in _relaxation

        dt = self.dtype
        shp = self.shape
        # populations: (19, nx, ny, nz), contiguous per direction
        self.f = np.empty((19,) + shp, dtype=dt)
        self.f[:] = W.astype(dt)[:, None, None, None]
        self.f_post = np.empty_like(self.f)
        self._mf = self.mask.astype(dt)

        # streaming: destination/source slices and bounce-back masks
        self._slice_d = []
        self.wall = []
        for d in range(19):
            ds, ss = [], []
            for ax in range(3):
                cc = int(C[d, ax])
                if cc == 1:
                    ds.append(slice(1, None)); ss.append(slice(None, -1))
                elif cc == -1:
                    ds.append(slice(None, -1)); ss.append(slice(1, None))
                else:
                    ds.append(slice(None)); ss.append(slice(None))
            self._slice_d.append((tuple(ds), tuple(ss)))
            sh = self.mask
            for ax in range(3):
                sh = _shift_axis(sh, ax, int(C[d, ax]), self.periodic[ax])
            self.wall.append(~(self.mask & sh))

        # scratch
        self._rho = np.empty(shp, dtype=dt)
        self._ux = np.empty(shp, dtype=dt)
        self._uy = np.empty(shp, dtype=dt)
        self._uz = np.empty(shp, dtype=dt)
        self._usq = np.empty(shp, dtype=dt)
        self._inv = np.empty(shp, dtype=dt)
        self._base = np.empty(shp, dtype=dt)
        self._rw18 = np.empty(shp, dtype=dt)
        self._rw36 = np.empty(shp, dtype=dt)
        self._t1 = np.empty(shp, dtype=dt)
        self._t2 = np.empty(shp, dtype=dt)
        self._t3 = np.empty(shp, dtype=dt)
        self._t4 = np.empty(shp, dtype=dt)
        self._t5 = np.empty(shp, dtype=dt)
        self._cu = np.empty(shp, dtype=dt)
        self._ua = np.empty(shp, dtype=dt)
        self._nut = np.empty(shp, dtype=dt)
        self._nu_eff = np.empty(shp, dtype=dt)
        self._tau_p = np.empty(shp, dtype=dt)
        self._tau_m = np.empty(shp, dtype=dt)
        if self.sgs is None:
            self._splus = 1.0 / (0.5 + 3.0 * self.nu)
            self._sminus = 1.0 / (0.5 + 3.0 * self.nu / self.Lambda)
        else:
            # per-cell relaxation rates (eddy viscosity varies in space)
            self._splus = np.empty(shp, dtype=dt)
            self._sminus = np.empty(shp, dtype=dt)
        self._grad = [np.empty(shp, dtype=dt) for _ in range(9)]
        self._tmp = np.empty(shp, dtype=dt)

        self.clock = 0
        self.body_force = None
        self.inlet = None
        self.outlet = None
        self.sponge = None
        self.probes = []
        self._probe_idx = np.zeros(0, dtype=np.int64)
        self._CT = C.T.astype(dt)

        if self.backend[0] == "torch":
            self._init_torch()

    # ------------------------------------------------------------------ #
    # unit conversion helpers
    # ------------------------------------------------------------------ #
    _SI_FACTOR = {
        "length": "dx_m", "time": "dt_s", "velocity": "U0_mps",
        "frequency": "steps_per_s", "density": "density_scale",
        "pressure": "pressure_scale_Pa",
    }

    def to_SI(self, value, kind):
        """Convert a lattice-unit value to SI ("length", "time", "velocity",
        "frequency", "density", "pressure")."""
        if kind == "viscosity":
            return value * self.dx_m ** 2 / self.dt_s
        return value * self.scales[self._SI_FACTOR[kind]]

    def from_SI(self, value, kind):
        if kind == "viscosity":
            return value * self.dt_s / self.dx_m ** 2
        return value / self.scales[self._SI_FACTOR[kind]]

    # ------------------------------------------------------------------ #
    # initial state / probes / diagnostics
    # ------------------------------------------------------------------ #
    def set_equilibrium(self, rho=1.0, u=(0.0, 0.0, 0.0)):
        """Set f = feq(rho, u).  rho may be an array (e.g. an acoustic pulse)."""
        dt = self.dtype
        rho = np.broadcast_to(np.asarray(rho, dtype=dt), self.shape)
        ux = np.broadcast_to(np.asarray(u[0], dtype=dt), self.shape)
        uy = np.broadcast_to(np.asarray(u[1], dtype=dt), self.shape)
        uz = np.broadcast_to(np.asarray(u[2], dtype=dt), self.shape)
        feq = equilibrium(rho, ux, uy, uz, dtype=dt)
        self.f[...] = feq
        self.f[:, ~self.mask] = W.astype(dt)[:, None]
        if self.backend[0] == "torch":
            self._init_torch()          # mirror the new initial state

    def set_body_force(self, ax=0.0, ay=0.0, az=0.0):
        """Guo body force: acceleration (lattice units, force per unit mass)."""
        if ax == 0.0 and ay == 0.0 and az == 0.0:
            self.body_force = None
        else:
            self.body_force = (float(ax), float(ay), float(az))

    def add_probe(self, i, j, k, name=None):
        i, j, k = int(i), int(j), int(k)
        if not (0 <= i < self.shape[0] and 0 <= j < self.shape[1]
                and 0 <= k < self.shape[2]):
            raise ValueError("probe outside grid")
        if not self.mask[i, j, k]:
            raise ValueError("probe not in a fluid cell")
        self.probes.append({"ijk": (i, j, k), "name": name or f"p{len(self.probes)}"})
        self._probe_idx = np.array(
            [np.ravel_multi_index(p["ijk"], self.shape) for p in self.probes],
            dtype=np.int64)

    def _face_index(self, axis, side):
        pos = 0 if side < 0 else self.shape[axis] - 1
        sl = [slice(None)] * 3
        sl[axis] = pos
        sub = self.mask[tuple(sl)]
        if not sub.any():
            raise ValueError("no fluid cells on that face")
        other = [a for a in range(3) if a != axis]
        flat = np.flatnonzero(sub.reshape(-1))
        ii, jj = np.unravel_index(flat, sub.shape)
        coords = [None, None, None]
        coords[other[0]] = ii
        coords[other[1]] = jj
        coords[axis] = np.full(ii.shape, pos, dtype=np.int64)
        return np.ravel_multi_index(tuple(coords), self.shape)

    def set_inlet(self, axis=0, side=-1, u=(0.0, 0.0, 0.0), rho=1.0,
                  rho_amp=0.0, freq=0.0, phase=0.0, kind="pressure"):
        """Inlet BC on a domain face.

        kind="pressure": rho_b(t) = rho (1 + rho_amp cos(2 pi freq t + phase)),
            u_b = mean velocity ``u`` (lattice units) -> pulsating pressure +
            mean Mach.  kind="velocity": u_b = u (1 + rho_amp cos(...)),
            density extrapolated from the interior.  Incoming populations get
            feq(rho_b, u_b) + (f_opp^post - feq_opp(rho_local, u_local)).
        """
        self.inlet = self._face_cfg(axis, side, u=u, rho=rho, rho_amp=rho_amp,
                                    freq=freq, phase=phase, kind=kind + "_inlet")
        return self.inlet

    def set_outlet(self, axis=0, side=1, rho=1.0):
        """Pressure outlet (rho fixed) with velocity extrapolated."""
        self.outlet = self._face_cfg(axis, side, u=(0.0, 0.0, 0.0), rho=rho,
                                     rho_amp=0.0, freq=0.0, phase=0.0,
                                     kind="pressure_outlet")
        return self.outlet

    def _face_cfg(self, axis, side, u, rho, rho_amp, freq, phase, kind):
        axis = int(axis)
        side = -1 if side < 0 else 1
        idx = self._face_index(axis, side)
        ca = C[:, axis]
        dirs = [int(d) for d in range(1, 19) if (ca[d] > 0 if side < 0 else ca[d] < 0)]
        return {"axis": axis, "side": side, "idx": idx, "dirs": dirs, "kind": kind,
                "u": tuple(float(v) for v in u), "rho": float(rho),
                "rho_amp": float(rho_amp), "freq": float(freq),
                "phase": float(phase)}

    def add_sponge(self, axis=0, side=1, thickness=12, sigma_max=0.2, power=2.0,
                   u=(0.0, 0.0, 0.0), rho=1.0):
        """Absorbing layer of ``thickness`` cells: f <- f + sigma (feq0 - f).

        sigma ramps as sigma_max (d/thickness)^power from the inner edge
        (sigma = 0) to the domain face (sigma_max).  [estimated] sigma_max.
        """
        n = self.shape[int(axis)]
        th = int(min(max(int(thickness), 1), n))
        sl = [slice(None)] * 3
        ramp = np.arange(th, dtype=np.float64)
        if side > 0:
            sl[axis] = slice(n - th, n)
            ramp = (ramp + 1.0) / th
        else:
            sl[axis] = slice(0, th)
            ramp = (th - ramp) / th
        sig_shape = [1, 1, 1]
        sig_shape[axis] = th
        sigma = (sigma_max * ramp ** power).astype(self.dtype).reshape(sig_shape)
        feq0 = np.asarray(equilibrium(rho, u[0], u[1], u[2], dtype=self.dtype)).reshape(19)
        self.sponge = {"slice": tuple(sl), "sigma": sigma, "feq0": feq0}
        return self.sponge

    # ------------------------------------------------------------------ #
    # NumPy kernel
    # ------------------------------------------------------------------ #
    def _macro(self):
        f = self.f
        rho = self._rho
        np.add(f[0], f[1], out=rho)
        for d in range(2, 19):
            rho += f[d]
        ux, uy, uz = self._ux, self._uy, self._uz
        np.subtract(f[1], f[2], out=ux)
        for d in _PX[1:]:
            ux += f[d]
        for d in _NX[1:]:
            ux -= f[d]
        np.subtract(f[3], f[4], out=uy)
        for d in _PY[1:]:
            uy += f[d]
        for d in _NY[1:]:
            uy -= f[d]
        np.subtract(f[5], f[6], out=uz)
        for d in _PZ[1:]:
            uz += f[d]
        for d in _NZ[1:]:
            uz -= f[d]
        inv = self._inv
        np.maximum(rho, 1e-12, out=inv)
        np.divide(1.0, inv, out=inv)
        inv *= self._mf
        ux *= inv
        uy *= inv
        uz *= inv
        if self.body_force is not None:
            ax, ay, az = self.body_force
            ux += 0.5 * ax
            uy += 0.5 * ay
            uz += 0.5 * az
            ux *= self._mf
            uy *= self._mf
            uz *= self._mf
        usq = self._usq
        np.multiply(ux, ux, out=usq)
        np.multiply(uy, uy, out=self._t1)
        usq += self._t1
        np.multiply(uz, uz, out=self._t1)
        usq += self._t1

    def _central_diff(self, a, ax, out):
        n = a.shape[ax]
        out[...] = 0.0
        if n < 2:
            return
        if n >= 3:
            dst = [slice(None)] * 3
            sp_ = [slice(None)] * 3
            sm_ = [slice(None)] * 3
            dst[ax] = slice(1, n - 1)
            sp_[ax] = slice(2, n)
            sm_[ax] = slice(0, n - 2)
            np.subtract(a[tuple(sp_)], a[tuple(sm_)], out=out[tuple(dst)])
            out[tuple(dst)] *= 0.5
        e0 = [slice(None)] * 3
        e1 = [slice(None)] * 3
        e0[ax] = 0
        e1[ax] = 1
        np.subtract(a[tuple(e1)], a[tuple(e0)], out=out[tuple(e0)])
        el = [slice(None)] * 3
        pl = [slice(None)] * 3
        el[ax] = n - 1
        pl[ax] = n - 2
        np.subtract(a[tuple(el)], a[tuple(pl)], out=out[tuple(el)])

    def _eddy_viscosity(self):
        g = self._grad
        for i, comp in enumerate((self._ux, self._uy, self._uz)):
            for j in range(3):
                self._central_diff(comp, j, g[3 * i + j])
        g0, g1, g2, g3, g4, g5, g6, g7, g8 = g
        if self.sgs == "wale":
            # S_ij S_ij (symmetric part of the velocity gradient)
            s00, s11, s22 = g0, g4, g8
            s01 = 0.5 * (g1 + g3)
            s02 = 0.5 * (g2 + g6)
            s12 = 0.5 * (g5 + g7)
            ss = (s00 * s00 + s11 * s11 + s22 * s22
                  + 2.0 * (s01 * s01 + s02 * s02 + s12 * s12))
            # g^2 = g @ g, then S^d_ij = sym(g^2)_ij - (1/3) delta_ij tr(g^2)
            g00 = g0 * g0 + g1 * g3 + g2 * g6
            g01 = g0 * g1 + g1 * g4 + g2 * g7
            g02 = g0 * g2 + g1 * g5 + g2 * g8
            g10 = g3 * g0 + g4 * g3 + g5 * g6
            g11 = g3 * g1 + g4 * g4 + g5 * g7
            g12 = g3 * g2 + g4 * g5 + g5 * g8
            g20 = g6 * g0 + g7 * g3 + g8 * g6
            g21 = g6 * g1 + g7 * g4 + g8 * g7
            g22 = g6 * g2 + g7 * g5 + g8 * g8
            tr3 = (g00 + g11 + g22) / 3.0
            d00 = g00 - tr3
            d11 = g11 - tr3
            d22 = g22 - tr3
            d01 = 0.5 * (g01 + g10)
            d02 = 0.5 * (g02 + g20)
            d12 = 0.5 * (g12 + g21)
            sdsd = (d00 * d00 + d11 * d11 + d22 * d22
                    + 2.0 * (d01 * d01 + d02 * d02 + d12 * d12))
            ss = np.maximum(ss, 0.0)
            sdsd = np.maximum(sdsd, 0.0)
            nut = ((self.Cw ** 2) * sdsd ** 1.5
                   / (ss ** 2.5 + sdsd ** 1.25 + 1e-30))
        else:  # smagorinsky: nu_t = (Cs Delta)^2 |S|, |S| = sqrt(2 S_ij S_ij)
            s01 = 0.5 * (g1 + g3)
            s02 = 0.5 * (g2 + g6)
            s12 = 0.5 * (g5 + g7)
            ss = (g0 * g0 + g4 * g4 + g8 * g8
                  + 2.0 * (s01 * s01 + s02 * s02 + s12 * s12))
            nut = (self.Cs ** 2) * np.sqrt(2.0 * np.maximum(ss, 0.0))
        self._nut[...] = nut.astype(self.dtype, copy=False)

    def _relaxation(self):
        if self.sgs is not None:
            self._eddy_viscosity()
            ne = self._nu_eff
            np.add(self._nut, self.nu, out=ne)
            np.maximum(ne, self.nu_min, out=ne)
            tp = self._tau_p
            np.multiply(ne, 3.0, out=tp)
            tp += 0.5
            np.divide(1.0, tp, out=self._splus)
            tm = self._tau_m
            np.subtract(tp, 0.5, out=tm)
            np.divide(tm, self.Lambda, out=tm)
            tm += 0.5
            np.divide(1.0, tm, out=self._sminus)
        else:
            ne = max(self.nu, self.nu_min)
            self._splus = 1.0 / (0.5 + 3.0 * ne)
            self._sminus = 1.0 / (0.5 + 3.0 * ne / self.Lambda)

    def _collide(self):
        f = self.f
        fp = self.f_post
        rho = self._rho
        ux, uy, uz = self._ux, self._uy, self._uz
        sp, sm = self._splus, self._sminus
        base = self._base
        np.multiply(self._usq, -1.5, out=base)
        base += 1.0
        rw18, rw36 = self._rw18, self._rw36
        np.multiply(rho, W1, out=rw18)
        np.multiply(rho, W2, out=rw36)
        t1, t2, t3, t4 = self._t1, self._t2, self._t3, self._t4
        cu = self._cu

        force = self.body_force
        if force is not None:
            ax, ay, az = force
            ua = self._ua
            np.multiply(ux, ax, out=ua)
            np.multiply(uy, ay, out=t1)
            ua += t1
            np.multiply(uz, az, out=t1)
            ua += t1
            # TRT-consistent Guo prefactor: the momentum shift u = M/rho + a/2
            # makes the collision relax M toward M + a/2 at rate s_minus, so the
            # explicit force term must inject (1 - s_minus/2) a for the step to
            # add exactly a to the momentum (BGK: s_minus = s_plus).
            fac = self._t5
            np.multiply(sm, -0.5, out=fac)
            fac += 1.0

        # rest direction
        np.multiply(base, rho, out=t1)
        t1 *= W0
        np.subtract(f[0], t1, out=t2)
        t2 *= sp
        np.subtract(f[0], t2, out=fp[0])
        if force is not None:
            # w0 * fac * (-3 ua)
            np.multiply(ua, fac, out=t1)
            t1 *= (-3.0 * W0)
            fp[0] += t1

        for (d, e) in PAIRS:
            cxd, cyd, czd = int(CX[d]), int(CY[d]), int(CZ[d])
            if cxd != 0:
                if cxd > 0:
                    np.copyto(cu, ux)
                else:
                    np.negative(ux, out=cu)
                if cyd > 0:
                    cu += uy
                elif cyd < 0:
                    cu -= uy
                if czd > 0:
                    cu += uz
                elif czd < 0:
                    cu -= uz
            elif cyd != 0:
                if cyd > 0:
                    np.copyto(cu, uy)
                    if czd > 0:
                        cu += uz
                    elif czd < 0:
                        cu -= uz
                else:
                    np.negative(uy, out=cu)
                    if czd > 0:
                        cu += uz
                    elif czd < 0:
                        cu -= uz
            else:
                if czd > 0:
                    np.copyto(cu, uz)
                else:
                    np.negative(uz, out=cu)
            rw = rw18 if d <= 6 else rw36
            # a = w rho (1 + 4.5 cu^2 - 1.5 u^2), b = 3 w rho cu
            np.multiply(cu, cu, out=t1)
            t1 *= 4.5
            t1 += base
            t1 *= rw                      # a
            np.multiply(cu, rw, out=t2)
            t2 *= 3.0                     # b
            np.add(f[d], f[e], out=t3)
            t3 *= 0.5
            t3 -= t1                      # f+ - a
            t3 *= sp
            np.subtract(f[d], f[e], out=t4)
            t4 *= 0.5
            t4 -= t2                      # f- - b
            t4 *= sm
            np.subtract(f[d], t3, out=fp[d])
            fp[d] -= t4
            np.subtract(f[e], t3, out=fp[e])
            fp[e] += t4
            if force is not None:
                k = cxd * ax + cyd * ay + czd * az
                w = W1 if d <= 6 else W2
                # comm = w fac (9 cu k - 3 ua);  +- 3 w fac k
                np.multiply(cu, 9.0 * k, out=t1)
                t1 -= 3.0 * ua
                t1 *= fac
                t1 *= w
                fp[d] += t1
                fp[e] += t1
                if k != 0.0:
                    np.multiply(fac, 3.0 * w * k, out=t2)
                    fp[d] += t2
                    fp[e] -= t2

    def _shift3(self, src, out, tmp, cx, cy, cz):
        """``out[x] = src[x - c]`` on all three axes (wrap if periodic, else 0).

        Face directions need one full copy, diagonals two (through ``tmp``).
        """
        per = self.periodic
        axes = [(ax, cc) for ax, cc in ((0, cx), (1, cy), (2, cz)) if cc]
        cur = src
        last = len(axes) - 1
        for i, (ax, cc) in enumerate(axes):
            tgt = out if i == last else tmp
            ds = [slice(None)] * 3
            ss = [slice(None)] * 3
            if cc > 0:
                ds[ax] = slice(1, None)
                ss[ax] = slice(None, -1)
            else:
                ds[ax] = slice(None, -1)
                ss[ax] = slice(1, None)
            tgt[tuple(ds)] = cur[tuple(ss)]
            fd = [slice(None)] * 3
            if per[ax]:
                fs = [slice(None)] * 3
                fd[ax] = 0 if cc > 0 else -1
                fs[ax] = -1 if cc > 0 else 0
                tgt[tuple(fd)] = cur[tuple(fs)]
            else:
                fd[ax] = 0 if cc > 0 else -1
                tgt[tuple(fd)] = 0.0
            cur = tgt
        if not axes:
            out[...] = src

    def _stream(self):
        """Streaming ``f_d(x) = f_post_d(x - c_d)`` plus halfway bounce-back.

        Solid neighbours bounce the post-collision population back at the same
        node (``f_d(x) = f_post_opp(d)(x)`` where ``x - c_d`` is solid).
        """
        f = self.f
        fp = self.f_post
        tmp = self._tmp
        np.copyto(f[0], fp[0])          # rest population: zero displacement
        for d in range(1, 19):
            dst = f[d]
            self._shift3(fp[d], dst, tmp, int(CX[d]), int(CY[d]), int(CZ[d]))
            np.copyto(dst, fp[OPP[d]], where=self.wall[d])

    def _apply_sponge(self):
        sp = self.sponge
        if sp is None:
            return
        sl = sp["slice"]
        sig = sp["sigma"]
        feq0 = sp["feq0"]
        for d in range(19):
            s = self.f[d][sl]
            s += sig * (feq0[d] - s)

    def _apply_face_bc(self):
        for cfg in (self.inlet, self.outlet):
            if cfg is None:
                continue
            idx = cfg["idx"]
            fi = self.f.reshape(19, -1)
            fpo = self.f_post.reshape(19, -1)
            rho_l = self._rho.reshape(-1)[idx].astype(np.float64)
            ux_l = self._ux.reshape(-1)[idx].astype(np.float64)
            uy_l = self._uy.reshape(-1)[idx].astype(np.float64)
            uz_l = self._uz.reshape(-1)[idx].astype(np.float64)
            usq_l = ux_l ** 2 + uy_l ** 2 + uz_l ** 2
            cu_l = (CX[:, None] * ux_l[None, :] + CY[:, None] * uy_l[None, :]
                    + CZ[:, None] * uz_l[None, :])
            feq_l = W[:, None] * rho_l[None, :] * (
                1.0 + 3.0 * cu_l + 4.5 * cu_l ** 2 - 1.5 * usq_l[None, :])
            kind = cfg["kind"]
            mod = 1.0
            if cfg["freq"] != 0.0:
                mod = math.cos(2.0 * math.pi * cfg["freq"] * self.clock + cfg["phase"])
            if kind == "pressure_inlet":
                rho_b = cfg["rho"] * (1.0 + cfg["rho_amp"] * mod)
                ux_b, uy_b, uz_b = cfg["u"]
            elif kind == "velocity_inlet":
                fac = 1.0 + cfg["rho_amp"] * mod
                ux_b = cfg["u"][0] * fac
                uy_b = cfg["u"][1] * fac
                uz_b = cfg["u"][2] * fac
                rho_b = rho_l
            else:  # pressure_outlet
                rho_b = cfg["rho"]
                ux_b, uy_b, uz_b = ux_l, uy_l, uz_l
            usq_b = ux_b ** 2 + uy_b ** 2 + uz_b ** 2
            cu_b = (CX[:, None] * ux_b + CY[:, None] * uy_b + CZ[:, None] * uz_b)
            feq_b = W[:, None] * rho_b * (
                1.0 + 3.0 * cu_b + 4.5 * cu_b ** 2 - 1.5 * usq_b)
            for d in cfg["dirs"]:
                e = OPP[d]
                fi[d, idx] = (feq_b[d] + fpo[e, idx] - feq_l[e]).astype(self.dtype)

    def _step_numpy(self):
        self._macro()
        self._relaxation()
        self._collide()
        self._stream()
        self._apply_sponge()
        self._apply_face_bc()
        self.clock += 1

    # ------------------------------------------------------------------ #
    # public stepping / recording
    # ------------------------------------------------------------------ #
    def step(self, n=1):
        if self.backend[0] == "torch":
            for _ in range(int(n)):
                self._step_torch()
            return
        for _ in range(int(n)):
            self._step_numpy()

    def run(self, n_steps, record=True):
        """Advance ``n_steps``; return probe traces in lattice units.

        {"t": (n_rec,) lattice step, "rho": (n_rec, n_probe),
         "u": (n_rec, n_probe, 3)}
        """
        idx = self._probe_idx
        ts, rhos, us = [], [], []
        for _ in range(int(n_steps)):
            self.step()
            if record and idx.size:
                if self.backend[0] == "torch":
                    fs = (self.ft.reshape(19, -1)[:, idx].detach().cpu().numpy()
                          .astype(np.float64))
                else:
                    fs = self.f.reshape(19, -1)[:, idx]
                rhos.append(fs.sum(axis=0))
                us.append((self._CT @ fs).T)
                ts.append(self.clock)
        npb = int(idx.size)
        nt = len(ts)
        return {
            "t": np.asarray(ts, dtype=np.int64),
            "rho": (np.asarray(rhos, dtype=np.float64).reshape(nt, npb)
                    if nt and npb else np.zeros((nt, npb))),
            "u": (np.asarray(us, dtype=np.float64).reshape(nt, npb, 3)
                  if nt and npb else np.zeros((nt, npb, 3))),
        }

    def macroscopic(self):
        """(rho, ux, uy, uz) copies in lattice units (u = 0 in solid cells)."""
        if self.backend[0] == "torch":
            self._sync_from_torch()
        self._macro()
        return (self._rho.copy(), self._ux.copy(), self._uy.copy(),
                self._uz.copy())

    def diagnostics(self):
        rho, ux, uy, uz = self.macroscopic()
        m = self.mask
        usq = ux * ux + uy * uy + uz * uz
        mass = float(rho[m].sum())
        mom = [float((rho * ux)[m].sum()), float((rho * uy)[m].sum()),
               float((rho * uz)[m].sum())]
        ke = 0.5 * float((rho * usq)[m].sum())
        umax = float(np.sqrt(usq[m].max()))
        return {
            "mass": mass, "momentum": mom, "ke": ke, "u_max": umax,
            "rho_min": float(rho[m].min()), "rho_max": float(rho[m].max()),
            "finite": bool(np.isfinite(rho[m]).all() and np.isfinite(usq[m]).all()),
        }

    # ------------------------------------------------------------------ #
    # optional PyTorch mirror (parity with the NumPy kernel)
    # ------------------------------------------------------------------ #
    def _init_torch(self):
        import torch
        self._torch = torch
        dev = torch.device(self.backend[1])
        self._tdev = dev
        tdt = torch.float32 if self.dtype == np.float32 else torch.float64
        self._tdt = tdt
        self.ft = torch.as_tensor(self.f.copy(), dtype=tdt, device=dev)
        self._twall = [torch.as_tensor(w, dtype=torch.bool, device=dev)
                       for w in self.wall]
        self._tmf = torch.as_tensor(self.mask.astype(np.float32), dtype=tdt, device=dev)
        self._tC = torch.as_tensor(C, dtype=tdt, device=dev)          # (19, 3)
        self._tW = torch.as_tensor(W, dtype=tdt, device=dev)          # (19,)
        self._tOPP = torch.as_tensor(OPP, dtype=torch.long, device=dev)

    def _sync_from_torch(self):
        self.f[...] = self.ft.detach().cpu().numpy().astype(self.dtype)

    def _step_torch(self):
        """One lattice step, same operator order as :meth:`_step_numpy`."""
        if self.body_force is not None:
            raise NotImplementedError(
                "torch backend: body force is implemented in the NumPy kernel only")
        torch, dev, tdt = self._torch, self._tdev, self._tdt
        f = self.ft                                  # (19, nx, ny, nz)
        tC = self._tC.to(tdt)
        tW = self._tW.to(tdt)
        cx = tC[:, 0].view(19, 1, 1, 1)
        cy = tC[:, 1].view(19, 1, 1, 1)
        cz = tC[:, 2].view(19, 1, 1, 1)

        rho = f.sum(0)
        inv = torch.clamp(rho, min=1e-12).reciprocal() * self._tmf
        ux = (f * cx).sum(0) * inv
        uy = (f * cy).sum(0) * inv
        uz = (f * cz).sum(0) * inv
        usq = ux * ux + uy * uy + uz * uz
        cu = cx * ux.unsqueeze(0) + cy * uy.unsqueeze(0) + cz * uz.unsqueeze(0)
        feq = tW.view(19, 1, 1, 1) * rho.unsqueeze(0) * (
            1.0 + 3.0 * cu + 4.5 * cu * cu - 1.5 * usq.unsqueeze(0))

        # ---- relaxation rates (TRT: tau_+ = 0.5+3 nu, tau_- = 0.5 + (tau_+-0.5)/Lambda)
        if self.sgs is not None:
            g = []
            for comp in (ux, uy, uz):
                for j in range(3):
                    d = 0.5 * (torch.roll(comp, -1, dims=j) - torch.roll(comp, 1, dims=j))
                    e0 = [slice(None)] * 3; e1 = [slice(None)] * 3
                    e0[j] = 0; e1[j] = 1
                    d[tuple(e0)] = comp[tuple(e1)] - comp[tuple(e0)]
                    el = [slice(None)] * 3; pl = [slice(None)] * 3
                    el[j] = -1; pl[j] = -2
                    d[tuple(el)] = comp[tuple(el)] - comp[tuple(pl)]
                    g.append(d)
            g0, g1, g2, g3, g4, g5, g6, g7, g8 = g
            s01 = 0.5 * (g1 + g3); s02 = 0.5 * (g2 + g6); s12 = 0.5 * (g5 + g7)
            ss = (g0 * g0 + g4 * g4 + g8 * g8
                  + 2.0 * (s01 * s01 + s02 * s02 + s12 * s12)).clamp(min=0.0)
            if self.sgs == "wale":
                g00 = g0 * g0 + g1 * g3 + g2 * g6
                g01 = g0 * g1 + g1 * g4 + g2 * g7
                g02 = g0 * g2 + g1 * g5 + g2 * g8
                g10 = g3 * g0 + g4 * g3 + g5 * g6
                g11 = g3 * g1 + g4 * g4 + g5 * g7
                g12 = g3 * g2 + g4 * g5 + g5 * g8
                g20 = g6 * g0 + g7 * g3 + g8 * g6
                g21 = g6 * g1 + g7 * g4 + g8 * g7
                g22 = g6 * g2 + g7 * g5 + g8 * g8
                tr3 = (g00 + g11 + g22) / 3.0
                d00 = g00 - tr3; d11 = g11 - tr3; d22 = g22 - tr3
                d01 = 0.5 * (g01 + g10); d02 = 0.5 * (g02 + g20); d12 = 0.5 * (g12 + g21)
                sdsd = (d00 * d00 + d11 * d11 + d22 * d22
                        + 2.0 * (d01 * d01 + d02 * d02 + d12 * d12)).clamp(min=0.0)
                nut = (self.Cw ** 2) * sdsd.pow(1.5) / (
                    ss.pow(2.5) + sdsd.pow(1.25) + 1e-30)
            else:
                nut = (self.Cs ** 2) * torch.sqrt(2.0 * ss)
            ne = (nut + self.nu).clamp(min=self.nu_min)
            tp = 0.5 + 3.0 * ne
            sp = tp.reciprocal()
            sm = (0.5 + (tp - 0.5) / self.Lambda).reciprocal()
        else:
            ne = max(self.nu, self.nu_min)
            sp = 1.0 / (0.5 + 3.0 * ne)
            sm = 1.0 / (0.5 + 3.0 * ne / self.Lambda)

        # ---- TRT collision, pair form (d, OPP[d])
        fo = f[self._tOPP]
        feo = feq[self._tOPP]
        spb = sp.unsqueeze(0) if torch.is_tensor(sp) else sp
        smb = sm.unsqueeze(0) if torch.is_tensor(sm) else sm
        fpost = (f
                 - spb * (0.5 * (f + fo) - 0.5 * (feq + feo))
                 - smb * (0.5 * (f - fo) - 0.5 * (feq - feo)))

        # ---- streaming + halfway bounce-back
        fnew = torch.empty_like(f)
        per = self.periodic
        for d in range(19):
            ccx, ccy, ccz = int(CX[d]), int(CY[d]), int(CZ[d])
            rolled = torch.roll(fpost[d], shifts=(ccx, ccy, ccz), dims=(0, 1, 2))
            for ax, cc in ((0, ccx), (1, ccy), (2, ccz)):
                if cc == 0 or per[ax]:
                    continue
                sl = [slice(None)] * 3
                sl[ax] = slice(0, 1) if cc > 0 else slice(self.shape[ax] - 1, None)
                rolled[tuple(sl)] = 0.0
            fnew[d] = torch.where(self._twall[d], fpost[OPP[d]], rolled)

        # ---- sponge
        if self.sponge is not None:
            sl = tuple(self.sponge["slice"])
            sig = torch.as_tensor(self.sponge["sigma"], dtype=tdt, device=dev)
            feq0 = torch.as_tensor(self.sponge["feq0"], dtype=tdt, device=dev)
            for d in range(19):
                s = fnew[d][sl]
                fnew[d][sl] = s + sig * (feq0[d] - s)

        # ---- face BCs (inlet / outlet): non-equilibrium extrapolation
        for cfg in (self.inlet, self.outlet):
            if cfg is None:
                continue
            idx = torch.as_tensor(cfg["idx"], dtype=torch.long, device=dev)
            fr = fnew.reshape(19, -1)
            fpr = fpost.reshape(19, -1)
            rho_l = rho.reshape(-1)[idx]
            ux_l = ux.reshape(-1)[idx]
            uy_l = uy.reshape(-1)[idx]
            uz_l = uz.reshape(-1)[idx]
            usq_l = ux_l ** 2 + uy_l ** 2 + uz_l ** 2
            cu_l = (tC[:, :1] * ux_l[None, :] + tC[:, 1:2] * uy_l[None, :]
                    + tC[:, 2:3] * uz_l[None, :])
            feq_l = tW[:, None] * rho_l[None, :] * (
                1.0 + 3.0 * cu_l + 4.5 * cu_l ** 2 - 1.5 * usq_l[None, :])
            kind = cfg["kind"]
            mod = 1.0
            if cfg["freq"] != 0.0:
                mod = math.cos(2.0 * math.pi * cfg["freq"] * self.clock + cfg["phase"])
            if kind == "pressure_inlet":
                rho_b = cfg["rho"] * (1.0 + cfg["rho_amp"] * mod)
                ux_b, uy_b, uz_b = cfg["u"]
            elif kind == "velocity_inlet":
                fac = 1.0 + cfg["rho_amp"] * mod
                ux_b = cfg["u"][0] * fac
                uy_b = cfg["u"][1] * fac
                uz_b = cfg["u"][2] * fac
                rho_b = rho_l
            else:
                rho_b = cfg["rho"]
                ux_b, uy_b, uz_b = ux_l, uy_l, uz_l
            nb = int(idx.numel())

            def _expand(v):
                v = torch.as_tensor(v, dtype=tdt, device=dev)
                return v.reshape(1).expand(nb) if v.ndim == 0 else v

            rho_b = _expand(rho_b)
            ux_b = _expand(ux_b)
            uy_b = _expand(uy_b)
            uz_b = _expand(uz_b)
            usq_b = ux_b ** 2 + uy_b ** 2 + uz_b ** 2
            cu_b = (tC[:, :1] * ux_b + tC[:, 1:2] * uy_b + tC[:, 2:3] * uz_b)
            feq_b = tW[:, None] * rho_b[None, :] * (
                1.0 + 3.0 * cu_b + 4.5 * cu_b ** 2 - 1.5 * usq_b[None, :])
            for d in cfg["dirs"]:
                e = OPP[d]
                fr[d, idx] = feq_b[d] + fpr[e, idx] - feq_l[e]

        self.ft = fnew
        self.clock += 1

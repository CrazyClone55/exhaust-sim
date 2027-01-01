"""Narrow-channel (ceramic monolith) acoustic element for the 1-D network.

The stock E46 M3 catalyst bricks are modelled as a bundle of parallel square
channels.  Each channel is represented by the circular-capillary
viscous-thermal solution of Kirchhoff/Tijdeman (Ingard & Ising; Tijdeman 1975;
Zwikker & Kosten), using the hydraulic diameter of the square cell as the
equivalent circular diameter.  The brick 2-port is the parallel combination of
the channels: the specific impedance z_eff of one channel divided by the total
open area phi * S_brick.  This gives, without any fitted parameter:

* the narrow-channel viscous-thermal attenuation alpha(f) and phase speed,
* the face reflection from the open-area contraction (Z0_brick != Z0_duct),
* the face end correction (Rayleigh/Sullivan-Crocker, 0.85 a per face),
* mean-flow convection in the open channels (mdot / (rho phi S_brick)).

All constants are [literature]; the preset geometry is labelled separately in
docs/research/catalyst_monolith_notes.md.
"""
from __future__ import annotations

import numpy as np

from . import physics as ph

MM = 1.0e-3
END_CORR_COEFF = 0.85   # per face, in units of the equivalent channel radius
                        # (Rayleigh / Sullivan & Crocker; [literature])


def monolith_geometry(cat: dict) -> dict:
    """Geometry of one brick from the preset ``exhaust.cat`` block (SI units)."""
    cpsi = float(cat.get("cell_density_cpsi", 400.0))
    if cpsi <= 0.0:
        raise ValueError("cat.cell_density_cpsi must be > 0")
    pitch = 0.0254 / np.sqrt(cpsi)            # square cell pitch [m]
    wall = float(cat.get("wall_mm", 0.165)) * MM
    if wall <= 0.0 or wall >= pitch:
        raise ValueError(f"cat.wall_mm={wall * 1e3:g} incompatible with cell pitch "
                         f"{pitch * 1e3:.3f} mm at {cpsi:g} cpsi")
    ofa_calc = (1.0 - wall / pitch) ** 2
    ofa = float(cat.get("open_area_ratio", ofa_calc))
    if not 0.0 < ofa < 1.0:
        raise ValueError(f"cat.open_area_ratio={ofa} must be in (0, 1)")
    if abs(ofa - ofa_calc) > 0.01:
        raise ValueError(
            f"cat.open_area_ratio={ofa:.3f} disagrees with the cpsi/wall geometry "
            f"({ofa_calc:.3f}); fix one of them")
    channel = pitch * np.sqrt(ofa)            # square channel side [m]
    d_h = channel                             # hydraulic diameter of a square
    brick_d = float(cat.get("brick_d", 110.0)) * MM
    if brick_d <= 0.0:
        raise ValueError("cat.brick_d must be > 0")
    S_brick = np.pi * brick_d ** 2 / 4.0
    S_open = ofa * S_brick
    end_corr = 2.0 * END_CORR_COEFF * (0.5 * d_h)   # both faces, total [m]
    return {
        "cpsi": cpsi, "pitch_m": float(pitch), "wall_m": wall,
        "open_area_ratio": ofa, "channel_m": float(channel),
        "d_h_m": float(d_h), "a_eq_m": float(0.5 * d_h),
        "brick_d_m": brick_d, "S_brick_m2": float(S_brick),
        "S_open_m2": float(S_open), "end_corr_m": float(end_corr),
    }


def _j0_j1(z):
    """Complex J0, J1 by their power series (identical to the JS mirror)."""
    z = np.asarray(z, complex)
    z2 = z * z
    j0 = np.ones_like(z)
    j1 = 0.5 * z
    t0 = np.ones_like(z)
    t1 = 0.5 * z
    for m in range(1, 80):
        t0 = t0 * (-z2 / 4.0) / (m * m)
        j0 = j0 + t0
        t1 = t1 * (-z2 / 4.0) / (m * (m + 1))
        j1 = j1 + t1
    return j0, j1


def narrow_channel(f, T, a_eq, p=ph.P_ATM, gamma: float = ph.GAMMA):
    """Viscous-thermal plane-wave properties of a circular capillary.

    Returns ``(k, z, rho, c, nu)`` where ``k`` is the complex propagation
    constant with the model's ``e^{+j w t}`` convention (``Im k < 0`` for a
    passive medium, i.e. ``alpha = -Im k``), ``z`` is the specific acoustic
    impedance [Pa s/m] of one channel, and the last three are gas properties.

    Circular-capillary Kirchhoff/Tijdeman solution (Tijdeman 1975; Zwikker &
    Kosten 1949; Ingard & Ising 1967), evaluated with the complex shear and
    thermal wavenumbers ``k_v^2 = -j w rho / mu`` and
    ``k_t^2 = -j w / (nu / Pr)``.
    """
    f = np.asarray(f, float)
    w = 2.0 * np.pi * f
    rho = float(ph.density(p, T))
    c = float(ph.c_sound(T, gamma))
    mu = float(ph.dynamic_viscosity(T))
    nu = mu / rho
    a = float(a_eq)
    ws = np.where(w > 0.0, w, 1.0)
    xv = a * np.sqrt((-1j) * ws / nu)
    xt = xv * np.sqrt(ph.PR)
    j0v, j1v = _j0_j1(xv)
    j0t, j1t = _j0_j1(xt)
    Fv = 2.0 * j1v / (xv * j0v)
    Ft = 2.0 * j1t / (xt * j0t)
    rho_eff = rho / (1.0 - Fv)
    C_eff = (1.0 / (rho * c * c)) * (1.0 + (gamma - 1.0) * Ft)
    k = w * np.sqrt(rho_eff * C_eff)
    z = np.sqrt(rho_eff / C_eff)
    k = np.where(w > 0.0, k, 0.0j)
    z = np.where(w > 0.0, z, rho * c)
    return k, z, rho, c, nu


def monolith_matrix(e, f, p=ph.P_ATM, gamma: float = ph.GAMMA):
    """2-port transfer matrix of one monolith brick (ports = can duct area)."""
    f = np.asarray(f, float)
    g = monolith_geometry(e.Z_params or {})
    T = 0.5 * (float(e.T_in) + float(e.T_out))
    k, z, rho, c, _ = narrow_channel(f, T, g["a_eq_m"], p, gamma)
    # port impedances and channel bundle in parallel
    Z0 = z / g["S_open_m2"]                     # [Pa s/m^3]
    u = float(e.mdot) / (rho * g["S_open_m2"])  # mean channel velocity
    kp = k * (c / (c + u))
    km = k * (c / (c - u))
    L = float(e.length) + float(e.end_corr)
    a = np.exp(-1j * kp * L)
    b = np.exp(+1j * km * L)
    inv_a = 1.0 / a
    inv_b = 1.0 / b
    A = 0.5 * (inv_a + inv_b)
    B = 0.5 * Z0 * (inv_a - inv_b)
    nf = f.size
    Mx = np.empty((nf, 2, 2), complex)
    Mx[:, 0, 0] = A
    Mx[:, 0, 1] = B
    Mx[:, 1, 0] = B / (Z0 * Z0)
    Mx[:, 1, 1] = A
    return Mx


def monolith_alpha(f, T, e_or_geom, p=ph.P_ATM, gamma: float = ph.GAMMA):
    """Narrow-channel attenuation alpha(f) [Np/m] (for the TD fallback)."""
    g = e_or_geom if isinstance(e_or_geom, dict) else monolith_geometry(e_or_geom.Z_params or {})
    k, *_ = narrow_channel(np.atleast_1d(f), T, g["a_eq_m"], p, gamma)
    out = -np.imag(k)
    return out if np.ndim(f) else float(out[0])


def monolith_field(e, f, xi, p_a, p_b, p=ph.P_ATM, gamma: float = ph.GAMMA):
    """Pressure and volume velocity at fraction ``xi`` along a monolith brick.

    Uniform-temperature approximation (the brick is short and the gas
    temperature gradient is small); the suffix matrix uses the same channel
    parameters over ``(1 - xi) * (length + end_corr)``.
    """
    f = np.asarray(f, float)
    nf = f.size
    p_a = np.asarray(p_a, complex).reshape(nf, -1)
    p_b = np.asarray(p_b, complex).reshape(nf, -1)
    if xi < 0.0 or xi > 1.0:
        raise ValueError(f"xi must lie in [0, 1], got {xi}")
    g = monolith_geometry(e.Z_params or {})
    T = 0.5 * (float(e.T_in) + float(e.T_out))
    k, z, rho, c, _ = narrow_channel(f, T, g["a_eq_m"], p, gamma)
    Z0 = z / g["S_open_m2"]
    u = float(e.mdot) / (rho * g["S_open_m2"])
    kp = k * (c / (c + u))
    km = k * (c / (c - u))
    L = float(e.length) + float(e.end_corr)
    def mat(length):
        aa = np.exp(-1j * kp * length)
        bb = np.exp(+1j * km * length)
        ia, ib = 1.0 / aa, 1.0 / bb
        A = 0.5 * (ia + ib)
        B = 0.5 * Z0 * (ia - ib)
        return A, B, B / (Z0 * Z0), A
    A, B, C, D = mat(L)
    U_b = (p_a - A[:, None] * p_b) / B[:, None]
    As, Bs, Cs, Ds = mat((1.0 - xi) * L)
    p_xi = As[:, None] * p_b + Bs[:, None] * U_b
    U_xi = Cs[:, None] * p_b + Ds[:, None] * U_b
    return p_xi, U_xi

"""1-D plane-wave duct network solved in the frequency domain (nodal admittance).

The network is a graph of nodes (junctions, ports, stub ends) and edges
(duct segments).  Each edge carries its own diameter, temperature profile and
mean mass flow.  For a set of frequencies the global admittance matrix is
assembled from the 2x2 transfer matrices of the edges; sources are prescribed
volume velocities injected at nodes, open tailpipe ends get the unflanged
radiation admittance.  Solving gives the complex pressure at every node per
unit source volume velocity, from which the far-field radiated pressure is
computed with the monopole formula.

All arrays are vectorised over frequency (nf, ...) with numpy.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np

from . import physics as ph


@dataclass
class Edge:
    a: str
    b: str
    length: float                 # m
    diam: float                   # m
    T_in: float = 600.0           # K at end a
    T_out: float = 500.0          # K at end b
    mdot: float = 0.0             # kg/s, + from a to b
    loss_a: float = 0.0           # extra attenuation Np/m at 1 kHz (packing, perforate...)
    loss_p: float = 1.5           # exponent: alpha(f) = loss_a * (f/1000)^loss_p
    end_corr: float = 0.0         # m added to the length (discontinuity inertance)
    nseg: int = 4
    label: str = ""
    R_ac: float = 0.0             # series acoustic resistance [Pa s/m^3] (length 0)
    R_ser: float = 0.0            # lumped series resistance at mid-length [Pa s/m^3]
                                  # (mean-flow dissipation on a duct with length > 0)
    # --- Branch 5 lumped elements / catalyst monolith ------------------------
    kind: str = "duct"            # "duct" | "lumped_shunt" | "lumped_series" | "monolith"
    Z_model: str = ""             # "helmholtz" | "perforate_seg" | "resistance" | "narrow_channel"
    Z_params: dict = field(default_factory=dict)

    @property
    def area(self):
        return np.pi * self.diam ** 2 / 4.0


class AcousticNetwork:
    def __init__(self):
        self.node_names: list[str] = []
        self.node_index: dict[str, int] = {}
        self.edges: list[Edge] = []

    def node(self, name: str) -> int:
        if name not in self.node_index:
            self.node_index[name] = len(self.node_names)
            self.node_names.append(name)
        return self.node_index[name]

    def add(self, e: Edge):
        self.node(e.a)
        if e.b:                     # one-port lumped shunt has no second node
            self.node(e.b)
        self.edges.append(e)

    @property
    def n_nodes(self) -> int:
        return len(self.node_names)

    def edge_index(self) -> list[tuple[int, int]]:
        return [(self.node_index[e.a],
                 self.node_index[e.b] if e.b else self.node_index[e.a])
                for e in self.edges]


def _seg_matrix(T, d, mdot, f, L, loss_a, loss_p, p, gamma):
    """Transfer matrix of one uniform sub-segment: [p_a,U_a] = M [p_b,U_b]."""
    S = np.pi * d * d / 4.0
    c = float(ph.c_sound(T, gamma))
    rho = float(ph.density(p, T))
    u = mdot / (rho * S)
    Z0 = rho * c / S
    w = 2 * np.pi * f
    alpha = ph.alpha_viscothermal(f, T, d, p, gamma)
    if loss_a:
        alpha = alpha + ph.packing_attenuation(f, loss_a, loss_p)
    kp = w / (c + u) - 1j * alpha
    km = w / (c - u) - 1j * alpha
    a = np.exp(-1j * kp * L)
    b = np.exp(+1j * km * L)
    inv_a = 1.0 / a
    inv_b = 1.0 / b
    A = 0.5 * (inv_a + inv_b)
    B = 0.5 * Z0 * (inv_a - inv_b)
    nf = f.size
    M = np.empty((nf, 2, 2), complex)
    M[:, 0, 0] = A
    M[:, 0, 1] = B
    M[:, 1, 0] = B / (Z0 * Z0)
    M[:, 1, 1] = A
    return M


def _series_resistance_matrix(f, R_ser):
    """Lumped series resistance: [p_a, U_a] = [[1, R], [0, 1]] [p_b, U_b]."""
    MR = np.zeros((f.size, 2, 2), complex)
    MR[:, 0, 0] = 1.0
    MR[:, 1, 1] = 1.0
    MR[:, 0, 1] = float(R_ser)
    return MR


def _edge_segments(e: Edge, f, p=ph.P_ATM, gamma=ph.GAMMA):
    """Sub-segment chain of an edge's 2-port model.

    The edge is ``nseg = max(1, e.nseg)`` uniform sub-segments of length
    ``Ls = (length + end_corr)/nseg``, each with the temperature at its centre
    ``T_in + (T_out - T_in)*(k+0.5)/nseg``; an optional lumped ``R_ser`` sits at
    the left face of sub-segment ``R_idx = nseg//2``.

    Returns a dict with ``nseg``, ``Ls``, ``Ltot``, ``Tk`` (nseg,), ``R_idx``
    (-1 when absent) and ``M`` (list of (nf,2,2) sub-segment matrices).
    :func:`edge_transfer_matrix` is the chain product of ``M`` (with the lumped
    resistance inserted), and :func:`edge_field` reuses the same objects to
    evaluate the field inside the edge.
    """
    nseg = max(1, int(e.nseg))
    Ltot = e.length + e.end_corr
    Ls = Ltot / nseg
    Tk = np.empty(nseg)
    Ms = []
    for k in range(nseg):
        frac = (k + 0.5) / nseg
        Tk[k] = e.T_in + (e.T_out - e.T_in) * frac
        Ms.append(_seg_matrix(Tk[k], e.diam, e.mdot, f, Ls, e.loss_a, e.loss_p,
                              p, gamma))
    R_idx = nseg // 2 if e.R_ser else -1
    return {"nseg": nseg, "Ls": Ls, "Ltot": Ltot, "Tk": Tk, "R_idx": R_idx,
            "M": Ms}


def lumped_impedance(e: Edge, f, p=ph.P_ATM, gamma=ph.GAMMA):
    """Complex series impedance Z(f) [Pa s/m^3] of a Branch 5 lumped edge.

    Supported ``e.Z_model`` values:
      * ``"helmholtz"``    -- :func:`exhaustsim.physics.helmholtz_impedance`,
                              params neck_L, neck_d, volume_L, loss (SI).
      * ``"perforate_seg"``-- :func:`exhaustsim.physics.perforate_segment_impedance`,
                              params d_core, seg_len, porosity, hole_d, wall_m, loss.
      * ``"resistance"``   -- frequency-independent linear resistance R [Pa s/m^3]
                              (baffle-turn / junction loss, params R).

    The local gas temperature is ``e.T_in`` (lumped elements are isothermal at
    their node/branch temperature).  Returns a complex array shaped like ``f``.
    """
    f = np.asarray(f, float)
    pr = e.Z_params or {}
    T = float(e.T_in)
    if e.Z_model == "helmholtz":
        return ph.helmholtz_impedance(
            f, T, neck_L=pr["neck_L"], neck_d=pr["neck_d"],
            volume_L=pr["volume_L"], loss=float(pr.get("loss", 0.0)),
            p=p, gamma=gamma)
    if e.Z_model == "perforate_seg":
        return ph.perforate_segment_impedance(
            f, T, d_core=pr["d_core"], seg_len=pr["seg_len"],
            porosity=pr["porosity"], hole_d=pr["hole_d"], wall_m=pr["wall_m"],
            loss=float(pr.get("loss", 0.0)), p=p, gamma=gamma)
    if e.Z_model == "resistance":
        Z = np.full(f.shape, complex(float(pr["R"]), 0.0))
        return Z
    raise ValueError(f"unknown lumped Z_model {e.Z_model!r} (edge {e.label or e.a!r})")


def _series_impedance_matrix(f, Z):
    """Two-port of a series impedance: [p_a, U_a] = [[1, Z], [0, 1]] [p_b, U_b]."""
    M = np.zeros((f.size, 2, 2), complex)
    M[:, 0, 0] = 1.0
    M[:, 1, 1] = 1.0
    M[:, 0, 1] = Z
    return M


def edge_transfer_matrix(e: Edge, f, p=ph.P_ATM, gamma=ph.GAMMA):
    nf = f.size
    if e.kind in ("lumped_shunt", "lumped_series"):
        return _series_impedance_matrix(f, lumped_impedance(e, f, p, gamma))
    if e.kind == "monolith":
        from .monolith import monolith_matrix
        return monolith_matrix(e, f, p, gamma)
    seg = _edge_segments(e, f, p, gamma)
    T = np.zeros((nf, 2, 2), complex)
    T[:, 0, 0] = 1.0
    T[:, 1, 1] = 1.0
    MR = _series_resistance_matrix(f, e.R_ser) if e.R_ser else None
    for k in range(seg["nseg"]):
        if MR is not None and k == seg["R_idx"]:
            T = T @ MR
        T = T @ seg["M"][k]
    return T


def edge_admittance(e: Edge, f, p=ph.P_ATM, gamma=ph.GAMMA):
    """Y (nf,2,2): [U_a; U_b] = Y [p_a; p_b], U positive leaving the nodes."""
    nf = f.size
    if e.kind in ("lumped_shunt", "lumped_series"):
        Z = lumped_impedance(e, f, p, gamma)
        Y = np.zeros((nf, 2, 2), complex)
        g = 1.0 / Z
        if e.kind == "lumped_series":
            # two-terminal series impedance between nodes a and b
            Y[:, 0, 0] = g
            Y[:, 0, 1] = -g
            Y[:, 1, 0] = -g
            Y[:, 1, 1] = g
        else:
            # one-port shunt to the pressure reference p = 0; the nodal
            # assembly adds only Y[0,0] at node a (b is empty / unused).
            Y[:, 0, 0] = g
        return Y
    if e.R_ac > 0 and e.length <= 1e-6:
        # pure acoustic resistance (flow loss at a junction): linearised
        # dp = K*rho*U*u  ->  R_ac = K*mdot/S^2   [Pa s / m^3]
        Y = np.empty((nf, 2, 2), complex)
        g = 1.0 / e.R_ac
        Y[:, 0, 0] = g
        Y[:, 0, 1] = -g
        Y[:, 1, 0] = -g
        Y[:, 1, 1] = g
        return Y
    T = edge_transfer_matrix(e, f, p, gamma)
    t11 = T[:, 0, 0]
    t12 = T[:, 0, 1]
    t21 = T[:, 1, 0]
    t22 = T[:, 1, 1]
    Y = np.empty_like(T)
    # [U_a; U_b] = Y [p_a; p_b] with both U positive towards +x, i.e. U_b points
    # INTO node b.  The nodal assembly needs the currents LEAVING each node, so
    # row 1 must be negated: [U_a; -U_b] = Y_node [p_a; p_b].  (Without the flip
    # the assembled Y is antisymmetric off-diagonal -> non-passive, non-reciprocal:
    # it lets a lossless expansion chamber show 30+ dB of gain.)
    Y[:, 0, 0] = t22 / t12
    Y[:, 0, 1] = (t21 * t12 - t22 * t11) / t12
    Y[:, 1, 0] = -1.0 / t12
    Y[:, 1, 1] = t11 / t12
    return Y


def tail_far_field_factor(f, tails, p_amb=ph.P_ATM, T_amb=ph.T_AMB,
                          gamma=ph.GAMMA, sim=None):
    """Far-field pressure factor per tail (nf, n_tail), complex.

    The far-field radiated pressure of a tail whose node pressure is ``p_node``
    is ``p_far = p_node * factor``, with

        factor = i w rho_amb/(4 pi) * Y_rad * exp(-i k_amb r)/r
                 (* exterior.tail_factor when ``sim`` is given)

    i.e. the monopole radiation of the mouth volume velocity
    ``U = Y_rad * p_node``.  This is the factor :func:`compute_response`
    multiplies the solved node pressures by; the time-domain far field
    (Branch 4) uses the same factor on the mouth harmonics.
    """
    f = np.asarray(f, float)
    c_amb = float(ph.c_sound(T_amb, gamma))
    rho_amb = float(ph.density(p_amb, T_amb))
    k_amb = 2 * np.pi * f / c_amb
    w = 2 * np.pi * f
    fac = np.zeros((f.size, len(tails)), complex)
    for j, t in enumerate(tails):
        if t.get("shell") is not None:      # Branch 6 shell column, no mouth
            continue
        S = np.pi * t["diam"] ** 2 / 4.0
        R, X = ph.radiation_impedance_norm(f, t["diam"], c_amb)
        Yrad = (S / (rho_amb * c_amb)) / (R + 1j * X)
        fj = 1j * w * rho_amb / (4 * np.pi) * Yrad * np.exp(-1j * k_amb * t["r"]) / t["r"]
        if sim:
            from . import exterior as ext
            fj = fj * ext.tail_factor(f, t, sim, c_amb)
        fac[:, j] = fj
    return fac


def _network_admittance(net: AcousticNetwork, f, tails, grounded=None,
                        p_amb=ph.P_ATM, T_amb=ph.T_AMB, gamma=ph.GAMMA,
                        sim=None):
    """Assembled nodal admittance Y (nf,nn,nn) plus tail far-field factors."""
    nf = f.size
    nn = net.n_nodes
    Y = np.zeros((nf, nn, nn), complex)
    for e, (ia, ib) in zip(net.edges, net.edge_index()):
        Ye = edge_admittance(e, f, p_amb, gamma)
        Y[:, ia, ia] += Ye[:, 0, 0]
        Y[:, ia, ib] += Ye[:, 0, 1]
        Y[:, ib, ia] += Ye[:, 1, 0]
        Y[:, ib, ib] += Ye[:, 1, 1]

    if grounded:
        dscale = np.mean(np.abs(np.diagonal(Y, axis1=1, axis2=2)).real) + 1e-12
        for g in grounded:
            gi = net.node_index[g] if isinstance(g, str) else g
            Y[:, gi, gi] += 1000.0 * dscale

    tail_fac = tail_far_field_factor(f, tails, p_amb, T_amb, gamma, sim)
    c_amb = float(ph.c_sound(T_amb, gamma))
    rho_amb = float(ph.density(p_amb, T_amb))
    for t in tails:
        if t.get("shell") is not None:      # Branch 6 shell column, no mouth
            continue
        S = np.pi * t["diam"] ** 2 / 4.0
        R, X = ph.radiation_impedance_norm(f, t["diam"], c_amb)
        Yrad = (S / (rho_amb * c_amb)) / (R + 1j * X)
        if t.get("rad", True):
            Y[:, t["node"], t["node"]] += Yrad
    return Y, tail_fac


def solve_node_pressures(net: AcousticNetwork, freqs, src_nodes=(),
                         tails=(), grounded=None, p_amb=ph.P_ATM,
                         T_amb=ph.T_AMB, gamma=ph.GAMMA, sim=None, Q=None):
    """Complex acoustic pressure at every node for a prescribed injection.

    The nodal solve behind :func:`compute_response`, exposed so callers can
    reconstruct the *field* inside the network (FD warm start, Branch 4) or
    inject an arbitrary harmonic source vector.  All arguments have the same
    meaning as in :func:`compute_response`; the radiating tails must still be
    listed because they load the network (pass ``tails=()`` only for a network
    with no radiating end).

    Parameters
    ----------
    Q : optional complex array (nf, n_nodes, ns) or (nf, n_nodes) of injected
        volume velocity [m^3/s] into each node.  When ``None`` a unit volume
        velocity is injected at each node of ``src_nodes`` (as
        :func:`compute_response` does), giving ``ns = len(src_nodes)``.

    Returns
    -------
    P : (nf, n_nodes, ns) complex node pressures [Pa].
    fac : (nf, n_tail) complex far-field factors,
          ``p_far = P[:, tail_node, :] * fac[:, j]``.
    """
    f = np.asarray(freqs, float)
    nf = f.size
    nn = net.n_nodes
    Y, fac = _network_admittance(net, f, tails, grounded, p_amb, T_amb, gamma,
                                 sim)
    if Q is None:
        ns = len(src_nodes)
        Q = np.zeros((nf, nn, ns), complex)
        for i, s in enumerate(src_nodes):
            Q[:, s, i] = 1.0
    else:
        Q = np.asarray(Q, complex)
        if Q.ndim == 2:
            Q = Q[:, :, None]
        if Q.shape[0] != nf or Q.shape[1] != nn:
            raise ValueError(f"Q must be (nf={nf}, n_nodes={nn}, ns), got {Q.shape}")
    P = np.linalg.solve(Y, Q)
    return P, fac


def compute_response(net: AcousticNetwork, freqs, src_nodes, tails,
                     grounded=None, p_amb=ph.P_ATM, T_amb=ph.T_AMB, gamma=ph.GAMMA,
                     sim=None):
    """Radiated far-field pressure transfer function.

    Parameters
    ----------
    freqs : (nf,) array
    src_nodes : list of node indices with prescribed injected volume velocity
    tails : list of dicts {"node": idx, "diam": d, "r": observer distance (m),
            "rad": bool} -- rad=True tails get the radiation admittance added to
            the network; rad=False tails are "ghosts" that only evaluate the
            far field at another observer distance for the same node.  Optional
            keys r2 / cos_g / cos_d1 / cos_d2 (geometry.build_network) carry the
            image-source and mouth-directivity angles.
    grounded : optional list of node indices forced to p = 0 (pressure node).
    sim : optional preset ``sim`` dict.  When given, each tail's far-field
            factor is multiplied by ``exterior.tail_factor`` (half-space ground
            reflection + frequency-dependent mouth directivity); without it the
            response stays the free-field monopole.

    Returns
    -------
    H : (nf, n_src, n_tail) complex, Pa per m^3/s (peak) at the observer.
    """
    f = np.asarray(freqs, float)
    ns = len(src_nodes)
    P, fac = solve_node_pressures(net, f, src_nodes, tails, grounded=grounded,
                                  p_amb=p_amb, T_amb=T_amb, gamma=gamma, sim=sim)
    H = np.zeros((f.size, ns, len(tails)), complex)
    for j, t in enumerate(tails):
        if t.get("shell") is not None:
            # Branch 6: shell transfer column (P-22) instead of a mouth term
            from . import shell_vib as _sv
            H[:, :, j] = _sv.column(t, P, f, sim or {})
            continue
        H[:, :, j] = P[:, t["node"], :] * fac[:, j][:, None]
    return H


# ---------------------------------------------------------------------------
# Harmonic field inside the edges (Branch 4 FD warm start)
# ---------------------------------------------------------------------------
def edge_field(e: Edge, f, xi, p_a, p_b, p=ph.P_ATM, gamma=ph.GAMMA, seg=None):
    """Complex pressure and volume velocity at fractional position ``xi`` in an edge.

    Evaluates the edge's own 2-port model (the one :func:`edge_admittance` /
    :func:`edge_transfer_matrix` use: ``nseg`` uniform sub-segments with
    piecewise-constant temperature at their centres, lumped ``R_ser`` at
    mid-length) at fraction ``xi`` of the effective length
    ``L = e.length + e.end_corr`` (0 = node ``a``, 1 = node ``b``), given the
    complex pressures ``p_a``, ``p_b`` at the edge's two nodes.  Because the
    sub-segment matrices are exact, ``p`` and ``U`` are continuous across the
    sub-segment faces (only ``T`` jumps there), so any ``xi`` is well defined
    and ``xi=0`` / ``xi=1`` reproduce the node pressures exactly.

    A lumped acoustic resistance (``R_ac > 0`` and ``length <= 1e-6``) has no
    interior: it is returned as the linear interpolation
    ``p(xi) = p_a + xi (p_b - p_a)`` with constant volume velocity
    ``U = (p_a - p_b)/R_ac``.

    Parameters
    ----------
    f : (nf,) frequencies [Hz], > 0.
    xi : float in [0, 1].
    p_a, p_b : complex arrays (nf,) or (nf, k).
    seg : optional cached :func:`_edge_segments` result for this edge and ``f``.

    Returns
    -------
    p_xi, U_xi : complex arrays shaped like ``p_a``; pressure [Pa] and volume
        velocity [m^3/s], positive from ``a`` to ``b``.
    """
    f = np.asarray(f, float)
    nf = f.size
    p_a = np.asarray(p_a, complex).reshape(nf, -1)
    p_b = np.asarray(p_b, complex).reshape(nf, -1)
    if xi < 0.0 or xi > 1.0:
        raise ValueError(f"xi must lie in [0, 1], got {xi}")
    if e.kind in ("lumped_shunt", "lumped_series"):
        # A lumped impedance has no duct interior; interpolate pressure and
        # return the constant series volume velocity (shunt: far end at p=0).
        Z = lumped_impedance(e, f, p, gamma)[:, None]
        if e.kind == "lumped_shunt":
            p_xi = p_a * (1.0 - xi)
            U_xi = p_a / Z
        else:
            p_xi = p_a + xi * (p_b - p_a)
            U_xi = (p_a - p_b) / Z
        return p_xi, U_xi
    if e.R_ac > 0 and e.length <= 1e-6:
        p_xi = p_a + xi * (p_b - p_a)
        U_xi = (p_a - p_b) / e.R_ac
        return p_xi, U_xi
    if e.kind == "monolith":
        from .monolith import monolith_field
        return monolith_field(e, f, xi, p_a, p_b, p, gamma)
    if seg is None:
        seg = _edge_segments(e, f, p, gamma)
    nseg = seg["nseg"]
    Ls = seg["Ls"]
    MR = _series_resistance_matrix(f, e.R_ser) if e.R_ser else None
    # [p_a; U_a] = T [p_b; U_b] with U positive a -> b
    T = np.zeros((nf, 2, 2), complex)
    T[:, 0, 0] = 1.0
    T[:, 1, 1] = 1.0
    for k in range(nseg):
        if MR is not None and k == seg["R_idx"]:
            T = T @ MR
        T = T @ seg["M"][k]
    U_b = (p_a - T[:, 0, 0][:, None] * p_b) / T[:, 0, 1][:, None]
    # suffix transfer matrix from xi to b (segment k containing xi, partially)
    pos = xi * nseg
    k = min(int(np.floor(pos)), nseg - 1)
    s = pos - k
    T_s = _seg_matrix(seg["Tk"][k], e.diam, e.mdot, f, Ls * (1.0 - s),
                      e.loss_a, e.loss_p, p, gamma)
    for j in range(k + 1, nseg):
        # the lumped R_ser sits at the LEFT face of segment R_idx: it belongs
        # to the suffix only when R_idx > k
        if MR is not None and j == seg["R_idx"]:
            T_s = T_s @ MR
        T_s = T_s @ seg["M"][j]
    p_xi = T_s[:, 0, 0][:, None] * p_b + T_s[:, 0, 1][:, None] * U_b
    U_xi = T_s[:, 1, 0][:, None] * p_b + T_s[:, 1, 1][:, None] * U_b
    return p_xi, U_xi


def _resolve_edge_index(net: AcousticNetwork, ref):
    """Edge index for a cell descriptor's ``edge`` entry (object or index)."""
    if isinstance(ref, (int, np.integer)):
        i = int(ref)
        if i < 0:
            i += len(net.edges)
        if not 0 <= i < len(net.edges):
            raise IndexError(f"cell edge index {ref} out of range for {len(net.edges)} edges")
        return i
    for i, e in enumerate(net.edges):
        if e is ref:
            return i
    # accept a field-equal Edge from an equivalent build_network call
    hits = [i for i, e in enumerate(net.edges) if e == ref]
    if len(hits) == 1:
        return hits[0]
    if len(hits) > 1:
        raise ValueError("cell edge object matches several network edges; pass the index")
    raise ValueError("cell edge object is not an edge of the network built for this "
                     "operating point (use the edge index)")


def field_at_cells(params, op, cells, order_list=None, *, n_max=40,
                   mode="both", bank="A", source=None, p_amb=ph.P_ATM,
                   T_amb=ph.T_AMB, gamma=ph.GAMMA, waveform=False, fs=48000.0):
    """Harmonic field (p, u) of the linear network at arbitrary duct cells.

    Branch 4 FD warm start: reconstructs the frequency-domain harmonic solution
    of the preset network at the *cell centres* of a finite-volume grid, not
    only at the tail (which is all :func:`compute_response` returns).  Pure
    read-only: nothing in ``params``, ``op`` or the built networks is modified,
    and :func:`compute_response` is untouched.

    Parameters
    ----------
    params : preset dict (``data/*.json``), only read.
    op : :class:`exhaustsim.geometry.OpPoint` (rpm, load, T_port, mdot_bank,
         T_amb, L_cool, wall_frac).
    cells : sequence of cell descriptors, each a dict
        ``{"edge": Edge or int index into net.edges,
           "xi": fraction along the edge (0 = node a, 1 = node b),
           "A": optional cell area [m^2] (default edge.area),
           "T0": optional cell temperature [K] (default linear in xi),
           "mdot": optional mean mass flow [kg/s] (default edge.mdot)}``.
        ``xi`` is measured along the edge's effective length
        ``length + end_corr``, matching :func:`edge_field`.  The default keys
        reproduce what the TD grid builder (``td.build_td_grid``) stores per
        cell (``xi = (k+0.5)/n`` with ``n = ceil((length+end_corr)/dx)``,
        ``A = pi d^2/4``, ``T0 = T_in + (T_out-T_in) xi``) except for the
        zero-length lumped-``R_ac`` elements: the TD grid fills their ``T0``
        from the neighbouring duct (~1100 K at WOT) while the default here is
        ``(T_in+T_out)/2`` of the connector edge (550 K); pass ``T0``
        explicitly for those cells (or take it from the grid).

        Branch 5 lumped elements (``Edge.kind`` = ``lumped_shunt`` /
        ``lumped_series``: Helmholtz, perforate coupling, baffle loss) have
        no 1-D duct interior and are **skipped**: their requested cells keep
        ``p = U = u = 0``.  They are ODE states in the TD grid, not cells.
    order_list : optional int array of harmonic orders n.  Order 0 is accepted
        and returned as zero (the linear model drops the DC source).  Default:
        ``0..n_max``.
    n_max : highest order when ``order_list`` is omitted (default 40).
    mode : ``"sym"`` | ``"anti"`` | ``"both"`` (default).
        The network is :func:`exhaustsim.geometry.build_network` in the given
        mode.  ``"sym"``/``"anti"`` inject the requested bank's cylinder
        source phasors directly into the half model (closed / grounded h-stub).
        ``"both"`` returns the *physical* two-bank field in one bank:
        ``p = 0.5 (p_sym(qA+qB) + p_anti(qA-qB))`` for ``bank="A"`` and with
        the anti part negated for ``bank="B"``; this is the combination
        ``sweep._frame_transfer_single`` uses with ``w_sym``/``w_anti`` and is
        what a full two-bank TD grid needs.  (The three primaries of the half
        model are identical, so a source is injected at each of them.)
    bank : ``"A"`` or ``"B"`` -- which bank's source phasors / which bank's
        coordinates (``"both"`` only) are used.
    source : optional dict as returned by :func:`exhaustsim.source.bank_source`
        (needs ``U_single``, ``tdc_deg`` and optionally ``cyl_amp``,
        ``tdc_b_deg``, ``cyl_amp_b``).  Default: computed from
        ``params["engine"]`` at ``op.rpm`` / ``op.load``.
    p_amb, T_amb, gamma : as in :func:`compute_response`.
    waveform : if True also return the first 720 deg cycle sampled at ``fs``.
    fs : audio sample rate [Hz].

    Phase convention
    ----------------
    Peak-value phasors with ``e^{+j w t}`` time dependence, exactly as
    :mod:`exhaustsim.physics` / :mod:`exhaustsim.source` / :mod:`exhaustsim.sweep`
    use them.  Harmonic order ``n`` has frequency ``n * f_cycle``,
    ``f_cycle = rpm/120``.  A field quantity is
    ``x(theta) = Re sum_n X_n exp(+j n Omega t)`` with ``Omega = 2 pi f_cycle``,
    and ``t = 0`` is crank angle ``theta = 0`` (the reference of
    ``bank_source["tdc_deg"]``, i.e. firing TDC of the first cylinder in the
    firing order), so the cylinder source phasors carry
    ``exp(-j 2 pi n tdc_deg/720)``.  This is the same convention as
    ``sweep.synthesize`` (``Re(env * exp(1j n Phi))`` with ``Phi(0) = 0``).

    Returns
    -------
    dict with
      ``orders`` (n_ord,) int, ``freqs`` (n_ord,) Hz, ``f_cycle`` float,
      ``edge`` (n_cells,) int, ``xi`` (n_cells,) float,
      ``A``, ``T0``, ``mdot`` (n_cells,) float,
      ``p`` (n_ord, n_cells) complex peak pressure *perturbation* [Pa],
      ``u`` (n_ord, n_cells) complex peak particle-velocity perturbation [m/s]
          (``U / A``; positive from edge ``a`` to ``b``, i.e. downstream),
      ``U`` (n_ord, n_cells) complex volume velocity perturbation [m^3/s],
      ``p0`` (n_cells,) static pressure [Pa] -- ``p_amb`` everywhere, the
          linear model carries no mean pressure gradient,
      ``rho0`` (n_cells,) mean density ``rho(p_amb, T0)`` [kg/m^3],
      ``u_mean`` (n_cells,) mean flow velocity ``mdot/(rho0 A)`` [m/s],
      ``mode``, ``bank`` strings,
      if ``waveform``: ``t`` (n_s,) sample times [s],
          ``p_td``, ``u_td`` (n_s, n_cells) real total fields
          ``p0 + Re sum p_n e^{j n Omega t}`` and
          ``u_mean + Re sum u_n e^{j n Omega t}`` over the requested orders,
          with ``n_s = round(120 fs / rpm)`` samples ``t = k/fs`` covering one
          720 deg cycle (960 at 6000 rpm, 6621 at 870 rpm, fs=48 kHz; the block
          is exact when ``120 fs / rpm`` is integral, at 870 rpm it is 0.005 %
          longer than the cycle).
    """
    from .geometry import build_network

    if mode not in ("sym", "anti", "both"):
        raise ValueError(f"mode must be 'sym', 'anti' or 'both', got {mode!r}")
    if bank not in ("A", "B"):
        raise ValueError(f"bank must be 'A' or 'B', got {bank!r}")
    rpm = float(op.rpm)
    f_cycle = rpm / 120.0
    if order_list is None:
        orders = np.arange(0, int(n_max) + 1, dtype=int)
    else:
        orders = np.asarray(order_list, dtype=int).ravel()
    if orders.size and np.any(orders < 0):
        raise ValueError("harmonic orders must be >= 0")

    # ---- network(s) from the same preset geometry the solver uses ---------
    modes = ("sym", "anti") if mode == "both" else (mode,)
    nets = {md: build_network(params, op, mode=md) for md in modes}
    net, src_nodes, tails, meta = nets[modes[0]]
    for md in modes[1:]:
        net_m = nets[md][0]
        if len(net_m.edges) != len(net.edges) or any(
                (e1.a, e1.b, e1.length, e1.diam) != (e2.a, e2.b, e2.length, e2.diam)
                for e1, e2 in zip(net.edges, net_m.edges)):
            raise RuntimeError("sym/anti networks have different edge lists")

    # ---- sources ----------------------------------------------------------
    if source is None:
        from .source import bank_source
        from .sweep import engine_from_dict
        src = bank_source(engine_from_dict(params["engine"]), rpm, float(op.load))
    else:
        src = source
    U_single = np.asarray(src["U_single"], complex)
    n_src = len(src_nodes)

    def _bank_phasors(tdc, amp):
        tdc = np.asarray(tdc, float).ravel()
        if tdc.size == 1 and n_src > 1:
            tdc = np.full(n_src, tdc[0])
        if tdc.size != n_src:
            raise ValueError(f"source tdc list has {tdc.size} entries, network has "
                             f"{n_src} source nodes")
        a = np.ones(n_src) if amp is None else np.asarray(amp, float).ravel()
        if a.size == 1 and n_src > 1:
            a = np.full(n_src, a[0])
        if a.size != n_src:
            raise ValueError(f"source amp list has {a.size} entries, network has "
                             f"{n_src} source nodes")
        return tdc, a

    tdc_a, amp_a = _bank_phasors(src["tdc_deg"], src.get("cyl_amp"))
    if src.get("tdc_b_deg") is not None:
        tdc_b, amp_b = _bank_phasors(src["tdc_b_deg"],
                                     src.get("cyl_amp_b", src.get("cyl_amp")))
    else:
        # same fallback as sweep._frame_transfer_single: bank B is half a firing
        # interval (720/(2 n_cyl) = 120 deg) from bank A
        tdc_b, amp_b = tdc_a + 720.0 / (2.0 * n_src), amp_a
    if orders.size and int(orders.max()) >= U_single.size:
        raise ValueError(f"order {int(orders.max())} exceeds the source spectrum "
                         f"(max {U_single.size - 1})")

    # ---- cell descriptors -------------------------------------------------
    n_cells = len(cells)
    e_idx = np.empty(n_cells, int)
    xis = np.empty(n_cells)
    As = np.empty(n_cells)
    T0s = np.empty(n_cells)
    mdots = np.empty(n_cells)
    is_lumped = np.zeros(n_cells, bool)
    for c, cd in enumerate(cells):
        ei = _resolve_edge_index(net, cd["edge"])
        e = net.edges[ei]
        xi = float(cd.get("xi", 0.5))
        if not 0.0 <= xi <= 1.0:
            raise ValueError(f"cell xi must lie in [0, 1], got {xi}")
        e_idx[c] = ei
        xis[c] = xi
        As[c] = float(cd.get("A", e.area))
        T0s[c] = float(cd.get("T0", e.T_in + (e.T_out - e.T_in) * xi))
        mdots[c] = float(cd.get("mdot", e.mdot))
        is_lumped[c] = e.kind != "duct"

    # ---- harmonic source vectors and node pressures ------------------------
    act_idx = np.flatnonzero(orders > 0)
    n_act = act_idx.size
    nn = net.n_nodes
    p_h = np.zeros((orders.size, n_cells), complex)
    U_h = np.zeros((orders.size, n_cells), complex)
    if n_act:
        n_arr = orders[act_idx].astype(float)
        f_act = n_arr * f_cycle
        u_n = U_single[orders[act_idx]]
        qa = u_n[:, None] * np.exp(-1j * 2.0 * np.pi * np.outer(n_arr, tdc_a) / 720.0) * amp_a[None, :]
        qb = u_n[:, None] * np.exp(-1j * 2.0 * np.pi * np.outer(n_arr, tdc_b) / 720.0) * amp_b[None, :]
        P_act = np.zeros((n_act, nn), complex)
        for md in modes:
            net_m, src_m, tails_m, meta_m = nets[md]
            Q = np.zeros((n_act, nn, 1), complex)
            if mode == "both":
                qi = 0.5 * (qa + qb) if md == "sym" else 0.5 * (qa - qb)
            else:
                qi = qa if bank == "A" else qb
            for i, s in enumerate(src_m):
                Q[:, s, 0] += qi[:, i]
            P_m, _ = solve_node_pressures(net_m, f_act, src_m, tails_m,
                                          grounded=meta_m["grounded"],
                                          p_amb=p_amb, T_amb=T_amb, gamma=gamma,
                                          sim=None, Q=Q)
            sign = -1.0 if (mode == "both" and bank == "B" and md == "anti") else 1.0
            P_act += sign * P_m[:, :, 0]

        # ---- sample the field at the cells, grouped per edge ---------------
        by_edge: dict[int, list[int]] = {}
        for c in range(n_cells):
            if not is_lumped[c]:
                by_edge.setdefault(int(e_idx[c]), []).append(c)
        for ei, clist in by_edge.items():
            e = net.edges[ei]
            ia = net.node_index[e.a]
            ib = net.node_index[e.b]
            p_a = P_act[:, ia][:, None]
            p_b = P_act[:, ib][:, None]
            seg = _edge_segments(e, f_act, p_amb, gamma)
            for c in clist:
                p_xi, U_xi = edge_field(e, f_act, xis[c], p_a, p_b, p=p_amb,
                                        gamma=gamma, seg=seg)
                p_h[act_idx, c] = p_xi[:, 0]
                U_h[act_idx, c] = U_xi[:, 0]

    u_h = U_h / As[None, :]
    p0 = np.full(n_cells, float(p_amb))
    rho0 = np.asarray(ph.density(p_amb, T0s), float)
    u_mean = mdots / (rho0 * As)

    out = {
        "orders": orders,
        "freqs": orders.astype(float) * f_cycle,
        "f_cycle": f_cycle,
        "edge": e_idx,
        "xi": xis,
        "A": As,
        "T0": T0s,
        "mdot": mdots,
        "p": p_h,
        "u": u_h,
        "U": U_h,
        "p0": p0,
        "rho0": rho0,
        "u_mean": u_mean,
        "mode": mode,
        "bank": bank,
    }

    if waveform:
        n_s = max(1, int(round(120.0 * float(fs) / rpm)))
        t = np.arange(n_s, dtype=float) / float(fs)
        p_td = np.tile(p0, (n_s, 1))
        u_td = np.tile(u_mean, (n_s, 1))
        om = 2.0 * np.pi * f_cycle
        for i in act_idx:
            ph_t = np.exp(1j * om * float(orders[i]) * t)
            p_td += np.real(ph_t[:, None] * p_h[i][None, :])
            u_td += np.real(ph_t[:, None] * u_h[i][None, :])
        out["t"] = t
        out["p_td"] = p_td
        out["u_td"] = u_td
    return out

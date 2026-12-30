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
        self.node(e.b)
        self.edges.append(e)

    @property
    def n_nodes(self) -> int:
        return len(self.node_names)

    def edge_index(self) -> list[tuple[int, int]]:
        return [(self.node_index[e.a], self.node_index[e.b]) for e in self.edges]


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


def edge_transfer_matrix(e: Edge, f, p=ph.P_ATM, gamma=ph.GAMMA):
    nf = f.size
    nseg = max(1, int(e.nseg))
    Ltot = e.length + e.end_corr
    Ls = Ltot / nseg
    T = np.zeros((nf, 2, 2), complex)
    T[:, 0, 0] = 1.0
    T[:, 1, 1] = 1.0
    for k in range(nseg):
        frac = (k + 0.5) / nseg
        Tk = e.T_in + (e.T_out - e.T_in) * frac
        if e.R_ser and k == nseg // 2:
            # lumped series resistance [p_a, U_a] = [[1, R], [0, 1]] [p_b, U_b]
            MR = np.zeros((f.size, 2, 2), complex)
            MR[:, 0, 0] = 1.0
            MR[:, 1, 1] = 1.0
            MR[:, 0, 1] = float(e.R_ser)
            T = T @ MR
        M = _seg_matrix(Tk, e.diam, e.mdot, f, Ls, e.loss_a, e.loss_p, p, gamma)
        T = T @ M
    return T


def edge_admittance(e: Edge, f, p=ph.P_ATM, gamma=ph.GAMMA):
    """Y (nf,2,2): [U_a; U_b] = Y [p_a; p_b], U positive leaving the nodes."""
    nf = f.size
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
    nf = f.size
    nn = net.n_nodes
    Y = np.zeros((nf, nn, nn), complex)
    for e, (ia, ib) in zip(net.edges, net.edge_index()):
        Ye = edge_admittance(e, f, p_amb, gamma)
        Y[:, ia, ia] += Ye[:, 0, 0]
        Y[:, ia, ib] += Ye[:, 0, 1]
        Y[:, ib, ia] += Ye[:, 1, 0]
        Y[:, ib, ib] += Ye[:, 1, 1]

    c_amb = float(ph.c_sound(T_amb, gamma))
    rho_amb = float(ph.density(p_amb, T_amb))
    k_amb = 2 * np.pi * f / c_amb
    w = 2 * np.pi * f

    if grounded:
        dscale = np.mean(np.abs(np.diagonal(Y, axis1=1, axis2=2)).real) + 1e-12
        for g in grounded:
            gi = net.node_index[g] if isinstance(g, str) else g
            Y[:, gi, gi] += 1000.0 * dscale

    tail_fac = []
    for t in tails:
        S = np.pi * t["diam"] ** 2 / 4.0
        R, X = ph.radiation_impedance_norm(f, t["diam"], c_amb)
        Yrad = (S / (rho_amb * c_amb)) / (R + 1j * X)
        if t.get("rad", True):
            Y[:, t["node"], t["node"]] += Yrad
        fac = 1j * w * rho_amb / (4 * np.pi) * Yrad * np.exp(-1j * k_amb * t["r"]) / t["r"]
        if sim:
            from . import exterior as ext
            fac = fac * ext.tail_factor(f, t, sim, c_amb)
        tail_fac.append(fac)

    ns = len(src_nodes)
    B = np.zeros((nf, nn, ns), complex)
    for i, s in enumerate(src_nodes):
        B[:, s, i] = 1.0
    P = np.linalg.solve(Y, B)                       # (nf, nn, ns)

    H = np.zeros((nf, ns, len(tails)), complex)
    for j, t in enumerate(tails):
        H[:, :, j] = P[:, t["node"], :] * tail_fac[j][:, None]
    return H

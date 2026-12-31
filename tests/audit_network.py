"""Independent frequency-domain verification of the full stock network.

No time-domain solver here (see tests/fdtd_crosscheck.py for that); instead the
nodal system is rebuilt from scratch -- own segment matrix, own 2-port -> Y
conversion, own assembly -- and compare_response is checked for

  * residual  ||Y P - B||                     (linear solve consistency)
  * reciprocity  max|Y - Y^T|/max|Y|          (symmetric loss profile)
  * passivity    P^H (Y + Y^H) P >= 0         (for the physical source vector)
  * independence: LU vs QR, and a Schur-complement elimination of every
    degree-2 node (a different algorithm on the same data).

Run:  python3 tests/audit_network.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from exhaustsim import physics as ph  # noqa: E402
from exhaustsim.geometry import OpPoint, build_network, load_params  # noqa: E402
from exhaustsim.network import AcousticNetwork, Edge, compute_response  # noqa: E402


# ---------------------------------------------------------------------------
# own 2-port: [p_a, U_a] = M [p_b, U_b] built from the travelling waves
# ---------------------------------------------------------------------------
def my_seg(T, d, mdot, f, L, loss_a, loss_p, pamb=ph.P_ATM, gamma=ph.GAMMA):
    S = np.pi * d * d / 4.0
    c = float(ph.c_sound(T, gamma))
    rho = float(ph.density(pamb, T))
    u = mdot / (rho * S)
    Z0 = rho * c / S
    w = 2 * np.pi * f
    al = ph.alpha_viscothermal(f, T, d, pamb, gamma)
    if loss_a:
        al = al + ph.packing_attenuation(f, loss_a, loss_p)
    # waves: p = p+ e^{-ik+x} + p- e^{+ik-x},  U = (p+ e^{-ik+x} - p- e^{+ik-x})/Z0
    kp = w / (c + u) - 1j * al
    km = w / (c - u) - 1j * al
    # p_a = p+ + p-, U_a = (p+ - p-)/Z0 ; p_b = p+ e^{-ikpL} + p- e^{+ikmL}
    e1 = np.exp(-1j * kp * L)
    e2 = np.exp(+1j * km * L)
    # U_b = (p+ e1 - p- e2)/Z0
    # express (p+, p-) from (p_a, U_a): p+ = (p_a + Z0 U_a)/2, p- = (p_a - Z0 U_a)/2
    # p_b = p+ e1 + p- e2 = p_a (e1+e2)/2 + Z0 U_a (e1-e2)/2
    # U_b = (p+ e1 - p- e2)/Z0 = p_a (e1-e2)/(2 Z0) + U_a (e1+e2)/2
    M = np.empty((f.size, 2, 2), complex)
    M[:, 0, 0] = 0.5 * (e1 + e2)
    M[:, 0, 1] = 0.5 * Z0 * (e1 - e2)
    M[:, 1, 0] = 0.5 * (e1 - e2) / Z0
    M[:, 1, 1] = 0.5 * (e1 + e2)
    return M


def my_edge_M(e: Edge, f):
    nseg = max(1, int(e.nseg))
    Lt = e.length + e.end_corr
    Ls = Lt / nseg
    M = np.zeros((f.size, 2, 2), complex)
    M[:, 0, 0] = 1.0
    M[:, 1, 1] = 1.0
    for k in range(nseg):
        Tk = e.T_in + (e.T_out - e.T_in) * (k + 0.5) / nseg
        Mk = my_seg(Tk, e.diam, e.mdot, f, Ls, e.loss_a, e.loss_p)
        M = Mk @ M          # segments ordered a -> b
    return M


def my_lumped_Z(e: Edge, f, p=ph.P_ATM, gamma=ph.GAMMA):
    """Own reimplementation of the Branch 5 lumped impedances Z(f).

    Independent of ``exhaustsim.network.lumped_impedance``: Helmholtz side
    branch (Rayleigh/Kinsler & Frey, 1.7 a end correction, Kirchhoff
    boundary-layer resistance), perforate wall segment (Sullivan & Crocker,
    0.85 d end correction, 1/phi normalisation) and a pure baffle-turn
    resistance.  The analytic limits of these formulas are checked in
    ``tests/test_muffler_graph.py``.
    """
    w = 2.0 * np.pi * np.asarray(f, float)
    T = float(e.T_in)
    rho = float(ph.density(p, T))
    c = float(ph.c_sound(T, gamma))
    mu = float(ph.dynamic_viscosity(T))
    pr = e.Z_params or {}
    if e.Z_model == "helmholtz":
        a = 0.5 * float(pr["neck_d"])
        S = np.pi * a * a
        Le = float(pr["neck_L"]) + 1.7 * a
        C = float(pr["volume_L"]) / (rho * c * c)
        R = np.sqrt(2.0 * rho * mu * w) * Le / (S * a) + float(pr.get("loss", 0.0)) * rho * c / S
        return R + 1j * w * rho * Le / S + 1.0 / (1j * w * C)
    if e.Z_model == "perforate_seg":
        a_h = 0.5 * float(pr["hole_d"])
        Le = float(pr["wall_m"]) + 0.85 * float(pr["hole_d"])
        R = np.sqrt(2.0 * rho * mu * w) * Le / a_h + float(pr.get("loss", 0.0)) * rho * c
        z_p = (1.0 / float(pr["porosity"])) * (R + 1j * w * rho * Le)
        return z_p / (np.pi * float(pr["d_core"]) * float(pr["seg_len"]))
    if e.Z_model == "resistance":
        return np.full(w.shape, complex(float(pr["R"]), 0.0))
    raise ValueError(f"audit: unknown lumped Z_model {e.Z_model!r}")


def my_edge_Y(e: Edge, f):
    """Y with U positive leaving each node."""
    if e.kind in ("lumped_shunt", "lumped_series"):
        # Branch 5 lumped edges: series impedance between a and b, or a
        # one-port shunt to the p = 0 reference on node a (b empty).
        g = 1.0 / my_lumped_Z(e, f)
        Y = np.zeros((f.size, 2, 2), complex)
        if e.kind == "lumped_series":
            Y[:, 0, 0] = g
            Y[:, 0, 1] = -g
            Y[:, 1, 0] = -g
            Y[:, 1, 1] = g
        else:
            Y[:, 0, 0] = g
        return Y
    if e.R_ac > 0 and e.length <= 1e-6:
        g = np.ones(f.size) / e.R_ac
        Y = np.empty((f.size, 2, 2), complex)
        Y[:, 0, 0] = g
        Y[:, 0, 1] = -g
        Y[:, 1, 0] = -g
        Y[:, 1, 1] = g
        return Y
    M = my_edge_M(e, f)          # [p_b,U_b] = M [p_a,U_a]
    A, B, C, D = M[:, 0, 0], M[:, 0, 1], M[:, 1, 0], M[:, 1, 1]
    Y = np.empty_like(M)
    Y[:, 0, 0] = -A / B
    Y[:, 0, 1] = 1.0 / B
    Y[:, 1, 0] = -C + D * A / B
    Y[:, 1, 1] = -D / B
    return Y


def my_fac(f, tails, node):
    """own far-field factor for the tail(s) attached to `node`."""
    c_amb = float(ph.c_sound(ph.T_AMB))
    rho_amb = float(ph.density(ph.P_ATM, ph.T_AMB))
    w = 2 * np.pi * f
    out = np.zeros(f.size, complex)
    for t in tails:
        if t["node"] != node:
            continue
        S = np.pi * t["diam"] ** 2 / 4.0
        R, X = ph.radiation_impedance_norm(f, t["diam"], c_amb)
        Yrad = (S / (rho_amb * c_amb)) / (R + 1j * X)
        out = out + 1j * w * rho_amb / (4.0 * np.pi) * Yrad \
            * np.exp(-1j * w / c_amb * t["r"]) / t["r"]
    return out


def my_assemble(net: AcousticNetwork, f, tails=None, grounded=None):
    nf = f.size
    nn = net.n_nodes
    Y = np.zeros((nf, nn, nn), complex)
    for e, (ia, ib) in zip(net.edges, net.edge_index()):
        Ye = my_edge_Y(e, f)
        Y[:, ia, ia] += Ye[:, 0, 0]
        Y[:, ia, ib] += Ye[:, 0, 1]
        Y[:, ib, ia] += Ye[:, 1, 0]
        Y[:, ib, ib] += Ye[:, 1, 1]
    c_amb = float(ph.c_sound(ph.T_AMB))
    rho_amb = float(ph.density(ph.P_ATM, ph.T_AMB))
    if tails:
        for t in tails:
            if t.get("rad", True):
                S = np.pi * t["diam"] ** 2 / 4.0
                R, X = ph.radiation_impedance_norm(f, t["diam"], c_amb)
                Y[:, t["node"], t["node"]] += (S / (rho_amb * c_amb)) / (R + 1j * X)
    if grounded:
        dscale = np.mean(np.abs(np.diagonal(Y, axis1=1, axis2=2)).real) + 1e-12
        for g in grounded:
            gi = net.node_index[g] if isinstance(g, str) else g
            Y[:, gi, gi] += 1000.0 * dscale
    return Y


def schur_solve(Y, b, elim):
    """Sequential Schur-complement elimination of a set of nodes (a different
    algorithm from a dense LU, and it exposes the fill-in structure).  For a
    degree-2 node that is exactly the 'eliminate a series chain' reduction."""
    A = Y.copy()
    bb = b.copy()
    idx = list(range(Y.shape[0]))
    stored = []
    for j in elim:
        kj = idx.index(j)
        dj = A[kj, kj]
        row = A[kj].copy()
        bj = bb[kj]
        stored.append((j, list(idx), row, bj, dj))
        nbmask = np.ones(len(idx), bool)
        nbmask[kj] = False
        nb = np.where(nbmask & (np.abs(row) > 0))[0]
        col = A[:, kj].copy()
        A = A - np.outer(col, row) / dj
        bb = bb - np.outer(col, bj) / dj
        keep = [i for i in range(len(idx)) if i != kj]
        A = A[np.ix_(keep, keep)]
        bb = bb[keep]
        idx = [idx[i] for i in keep]
    pr = np.linalg.solve(A, bb)
    nsrc = b.shape[1]
    p = np.full((Y.shape[0], nsrc), np.nan + 0j)
    for i, ii in enumerate(idx):
        p[ii] = pr[i]
    for (j, idxk, row, bj, dj) in reversed(stored):
        acc = np.zeros(nsrc, complex)
        for i, ii in enumerate(idxk):
            if ii == j:
                continue
            if row[i] != 0:
                acc = acc + row[i] * p[ii]
        p[j] = (bj - acc) / dj
    return p


def analyse(mode="sym", freqs=None, verbose=True, op=None, params=None):
    if params is None:
        params = load_params(ROOT / "data" / "e46m3_stock.json")
    if op is None:
        op = OpPoint()
    net, src_nodes, tails, meta = build_network(params, op, mode=mode)
    if freqs is None:
        freqs = np.arange(100.0, 1201.0, 50.0)
    f = np.asarray(freqs, float)
    nf = f.size
    nn = net.n_nodes
    out = dict(mode=mode, f=f, n_nodes=nn, n_edges=len(net.edges))
    # reference from the shipped solver
    H = compute_response(net, f, src_nodes, tails, grounded=meta["grounded"])
    Y = my_assemble(net, f, tails, meta["grounded"])
    B = np.zeros((nf, nn, len(src_nodes)), complex)
    for i, s in enumerate(src_nodes):
        B[:, s, i] = 1.0
    P = np.empty_like(B)
    for k in range(nf):
        P[k] = np.linalg.solve(Y[k], B[k])
    res = np.array([np.linalg.norm(Y[k] @ P[k] - B[k]) / np.linalg.norm(B[k]) for k in range(nf)])
    sym = np.array([np.max(np.abs(Y[k] - Y[k].T)) / np.max(np.abs(Y[k])) for k in range(nf)])
    # passivity for the physical source vector: Q = P^H (Y + Y^H) P
    Q = np.array([np.vdot(P[k], (Y[k] + Y[k].conj().T) @ P[k]) for k in range(nf)])
    # independence: QR solve
    Pq = np.empty_like(B)
    for k in range(nf):
        Qm, Rm = np.linalg.qr(Y[k])
        Pq[k] = np.linalg.solve(Rm, Qm.conj().T @ B[k])
    # degree-2 elimination
    deg2 = []
    for j in range(nn):
        nb = [i for i in range(nn) if i != j and Y[0, j, i] != 0.0]
        if len(nb) == 2 and j not in meta["grounded"]:
            deg2.append(j)
    Ps = np.empty_like(B)
    for k in range(nf):
        Ps[k] = schur_solve(Y[k], B[k], deg2)
    out["resid"] = res
    out["recip"] = sym
    out["Q"] = Q
    out["qr_diff"] = np.array([np.max(np.abs(P[k] - Pq[k])) / np.max(np.abs(P[k]))
                               for k in range(nf)])
    out["schur_diff"] = np.array([np.max(np.abs(P[k] - Ps[k])) / np.max(np.abs(P[k]))
                                  for k in range(nf)])
    out["n_deg2"] = len(deg2)
    out["P"] = P
    # response: my own assembly + my own far-field factor vs compute_response
    Hm = np.zeros_like(H)
    for j, t in enumerate(tails):
        Hm[:, :, j] = P[:, t["node"], :] * my_fac(f, [t], t["node"])[:, None]
    out["H_diff"] = float(np.max(np.abs(H - Hm)) / np.max(np.abs(H)))
    if verbose:
        print(f"=== mode {mode}: {nn} nodes, {len(net.edges)} edges, "
              f"{len(src_nodes)} sources, {len(deg2)} degree-2 nodes")
        print(f"  max residual ||YP-B||/||B|| : {res.max():.3e}")
        print(f"  max reciprocity |Y-Y^T|/|Y|: 100*{sym.max():.3e} = {100*sym.max():.3f} %"
              f"  (at f={f[sym.argmax()]:.0f} Hz)")
        print(f"  passivity Q = P^H(Y+Y^H)P   : min real {Q.real.min():.4e}, "
              f"min |Q|/|Qmax| {np.abs(Q).min()/np.abs(Q).max():.4f}")
        print(f"  LU vs QR  max rel diff      : {out['qr_diff'].max():.3e}")
        print(f"  LU vs Schur max rel diff    : {out['schur_diff'].max():.3e}")
        print(f"  |G| my assembly vs API      : {out['H_diff']:.3e}")
    return out, net, f, H, P, Y, B, meta, src_nodes, tails


if __name__ == "__main__":
    for mode in ("sym", "anti"):
        o, *_ = analyse(mode)
        print()

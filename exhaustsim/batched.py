"""Batched evaluation of the frequency-domain exhaust network.

The scalar reference path (``network.compute_response`` + ``sweep._frame_transfer``)
loops over frames in Python and only batches over frequency.  Here the nodal
admittance matrices are assembled and solved for the whole batch at once:
``Y`` has shape (num_frames, num_harmonics, num_nodes, num_nodes) and a single
``np.linalg.solve`` (or ``torch.linalg.solve`` on CUDA, see :mod:`backend`)
returns every node pressure.  Frames are grouped by network topology and by a
harmonic-count ladder so each group is one dense tensor block.

The tensor code is written against a tiny ops shim (:class:`_NumpyOps` /
:class:`_TorchOps`) that maps the same formula onto numpy arrays or torch
tensors, so the torch path moves the assembly AND the solve to the device.
tests/test_batch_parity.py pins the difference to < 0.01 dB.
"""
from __future__ import annotations

import numpy as np

from . import physics as ph
from . import backend as bk
from .geometry import OpPoint, build_network, cooling_length


# ---------------------------------------------------------------------------
# Ops shim: the same math over numpy arrays or torch tensors
# ---------------------------------------------------------------------------
class _NumpyOps:
    name = "numpy"
    I = 1j
    pi = float(np.pi)

    def asarray(self, x):
        return np.asarray(x, float)

    def asarray_c(self, x):
        return np.asarray(x, np.complex128)

    def zeros(self, shape):
        return np.zeros(shape, float)

    def zeros_c(self, shape):
        return np.zeros(shape, np.complex128)

    def empty_c(self, shape):
        return np.empty(shape, np.complex128)

    def arange(self, n):
        return np.arange(n, dtype=float)

    def exp(self, x):
        return np.exp(x)

    def sqrt(self, x):
        return np.sqrt(x)

    def abs(self, x):
        return np.abs(x)

    def where(self, c, a, b):
        return np.where(c, a, b)

    def minimum(self, a, b):
        return np.minimum(a, b)

    def maximum(self, a, b):
        return np.maximum(a, b)

    def mean(self, x, axes):
        return x.mean(axis=axes)

    def diag(self, Y):
        return np.diagonal(Y, axis1=2, axis2=3)

    def solve(self, Y, b):
        return np.linalg.solve(Y, b[..., None])[..., 0]

    def solve_many(self, Y, B4):
        """Solve Y (..., n, n) against several RHS columns B4 (..., n, k)."""
        return np.linalg.solve(Y, B4)

    def to_numpy(self, x):
        return np.asarray(x)

    def reshape(self, x, shape):
        return np.reshape(x, shape)

    def expand(self, x, shape):
        return np.broadcast_to(x, shape)

    def flat_view(self, Y):
        """(B, nf, n, n) -> (B, nf, n*n) view sharing storage with Y."""
        return Y.reshape(Y.shape[0], Y.shape[1], -1)

    def pack4(self, y00, y01, y10, y11):
        """(B, E, nf) x 4 -> (B, nf, E*4), interleaved per edge."""
        return np.stack([y00, y01, y10, y11], axis=-1).transpose(0, 2, 1, 3).reshape(
            y00.shape[0], y00.shape[2], -1)

    def index_add(self, Yf, idx, val):
        np.add.at(Yf, (slice(None), slice(None), np.asarray(idx, int)), val)

    # -- physics helpers (delegate to the reference implementation) --------
    def c_sound(self, T, gamma):
        return ph.c_sound(T, gamma)

    def density(self, p, T):
        return ph.density(p, T)

    def viscous(self, T):
        return ph.dynamic_viscosity(T)

    def alpha(self, f, T, d, p, gamma):
        return ph.alpha_viscothermal(f, T, d, p, gamma)

    def packing(self, f, loss_a, loss_p):
        return ph.packing_attenuation(f, loss_a, loss_p)

    def radimp(self, f, d, c):
        return ph.radiation_impedance_norm(f, d, c)


class _TorchOps(_NumpyOps):
    name = "torch"

    def __init__(self, device="cpu"):
        import torch
        self.torch = torch
        self.device = device
        self.I = torch.tensor(1j, dtype=torch.complex128, device=device)
        self.pi = float(np.pi)

    def asarray(self, x):
        if isinstance(x, self.torch.Tensor):
            return x
        return self.torch.as_tensor(np.asarray(x, float), dtype=self.torch.float64,
                                    device=self.device)

    def asarray_c(self, x):
        if isinstance(x, self.torch.Tensor):
            return x
        return self.torch.as_tensor(np.asarray(x, np.complex128),
                                    dtype=self.torch.complex128, device=self.device)

    def zeros(self, shape):
        return self.torch.zeros(shape, dtype=self.torch.float64, device=self.device)

    def zeros_c(self, shape):
        return self.torch.zeros(shape, dtype=self.torch.complex128, device=self.device)

    def empty_c(self, shape):
        return self.torch.empty(shape, dtype=self.torch.complex128, device=self.device)

    def arange(self, n):
        return self.torch.arange(n, dtype=self.torch.float64, device=self.device)

    def exp(self, x):
        return self.torch.exp(x)

    def sqrt(self, x):
        return self.torch.sqrt(x)

    def abs(self, x):
        return self.torch.abs(x)

    def where(self, c, a, b):
        return self.torch.where(c, a, b)

    def minimum(self, a, b):
        return self.torch.minimum(a, b)

    def maximum(self, a, b):
        return self.torch.maximum(a, b)

    def mean(self, x, axes):
        return x.mean(dim=axes)

    def diag(self, Y):
        return self.torch.diagonal(Y, dim1=2, dim2=3)

    def solve(self, Y, b):
        return self.torch.linalg.solve(Y, b.unsqueeze(-1)).squeeze(-1)

    def solve_many(self, Y, B4):
        return self.torch.linalg.solve(Y, B4)

    def to_numpy(self, x):
        return x.detach().cpu().numpy()

    def reshape(self, x, shape):
        return x.reshape(shape)

    def expand(self, x, shape):
        return x.expand(shape)

    def flat_view(self, Y):
        return Y.view(Y.shape[0], Y.shape[1], -1)

    def pack4(self, y00, y01, y10, y11):
        t = self.torch
        return t.stack([y00, y01, y10, y11], dim=-1).permute(0, 2, 1, 3).reshape(
            y00.shape[0], y00.shape[2], -1)

    def index_add(self, Yf, idx, val):
        idx_t = self.torch.as_tensor(np.asarray(idx, int), dtype=self.torch.long,
                                     device=self.device)
        Yf.index_add_(2, idx_t, val)

    # -- physics helpers (torch ports of the same closed forms) ------------
    def c_sound(self, T, gamma):
        return self.torch.sqrt(gamma * ph.R_AIR * T)

    def density(self, p, T):
        return p / (ph.R_AIR * T)

    def viscous(self, T):
        return 1.458e-6 * T ** 1.5 / (T + 110.4)

    def alpha(self, f, T, d, p, gamma):
        a = 0.5 * d
        c = self.c_sound(T, gamma)
        nu = self.viscous(T) / self.density(p, T)
        return (1.0 / (a * c)) * self.torch.sqrt(self.pi * f * nu) * (
            1.0 + (gamma - 1.0) / float(np.sqrt(ph.PR)))

    def packing(self, f, loss_a, loss_p):
        # Mirrors ph.packing_attenuation: Delany-Bazley plane-wave f^p_hi above
        # the knee, lumped DB sleeve resistance x compliance below it.
        f = self.asarray(f)
        t = self.torch
        db = loss_a * (f / 1000.0) ** ph.LOSS_P_HI
        fk = ph.LOSS_KNEE_LF_HZ
        lo = loss_a * (fk / 1000.0) ** ph.LOSS_P_HI * \
            (self._sleeve_x(f) * f) / (self._sleeve_x(t.as_tensor(fk)) * fk)
        return t.where(f < fk, lo, db)

    def _sleeve_x(self, f):
        t = self.torch
        X = t.clamp(f * (ph.PACK_X_1K / 1000.0), min=1e-12)
        nr = 1.0 + 0.0571 * X ** -0.754
        ni = -0.087 * X ** -0.732
        dr = 1.0 + 0.0978 * X ** -0.700
        di = -0.189 * X ** -0.595
        y = t.clamp((ni * dr - nr * di) / (dr * dr + di * di), min=0.0)
        return (1.0 - t.sqrt(t.clamp(1.0 - 4.0 * y * y, min=0.0))) / (2.0 * t.clamp(y, min=1e-30))

    def radimp(self, f, d, c):
        ka = 2.0 * self.pi * f / c * (d / 2.0)
        ka = self.torch.clamp(ka, min=1e-9)
        R = 0.25 * ka ** 2 / (1.0 + 0.25 * ka ** 2)
        X = 0.6133 * ka / (1.0 + 0.75 * ka ** 2)
        return R, X


_OPS_CACHE = {}


def ops_for(backend=None):
    """Return the ops shim for a (library, device) backend tuple."""
    backend = backend or bk.BACKEND
    key = tuple(backend)
    hit = _OPS_CACHE.get(key)
    if hit is not None:
        return hit
    X = _NumpyOps() if key[0] == "numpy" else _TorchOps(key[1])
    _OPS_CACHE[key] = X
    return X


# ---------------------------------------------------------------------------
# Segment transfer matrix, batched
# ---------------------------------------------------------------------------
def _seg_matrix_batched(X, T, d, mdot, f, L, loss_a, loss_p,
                        p=ph.P_ATM, gamma=ph.GAMMA):
    """Batched uniform-duct transfer matrix.

    T, d, mdot, L, loss_a, loss_p : (B, E, 1)
    f                             : (B, 1, nf)
    returns M : (B, E, nf, 2, 2)
    """
    S = np.pi * d * d / 4.0
    c = X.sqrt(gamma * ph.R_AIR * T)
    rho = p / (ph.R_AIR * T)
    u = mdot / (rho * S)
    Z0 = rho * c / S
    w = 2.0 * X.pi * f
    # Kirchhoff viscothermal attenuation, reusing c and rho (same expression
    # as physics.alpha_viscothermal / ops.alpha, fewer ops per segment)
    a_half = 0.5 * d
    nu = X.viscous(T) / rho
    alpha = ((1.0 / (a_half * c)) * X.sqrt(X.pi * f * nu)
             * (1.0 + (gamma - 1.0) / float(np.sqrt(ph.PR)))
             + X.packing(f, loss_a, loss_p))
    kp = w / (c + u) - X.I * alpha
    km = w / (c - u) - X.I * alpha
    a = X.exp(-X.I * kp * L)
    b = X.exp(X.I * km * L)
    inv_a = 1.0 / a
    inv_b = 1.0 / b
    A = 0.5 * (inv_a + inv_b)
    B = 0.5 * Z0 * (inv_a - inv_b)
    M = X.empty_c(tuple(A.shape) + (2, 2))
    M[..., 0, 0] = A
    M[..., 0, 1] = B
    M[..., 1, 0] = B / (Z0 * Z0)
    M[..., 1, 1] = A
    return M


# ---------------------------------------------------------------------------
# Grouping helpers
# ---------------------------------------------------------------------------
def _ext_key(sim):
    """Hashable key for the exterior propagation config (ground/directivity)."""
    if not sim:
        return ()
    out = []
    for name in ("ground", "directivity"):
        blk = sim.get(name) or {}
        out.append((name, tuple(sorted((str(k), repr(v)) for k, v in blk.items()))))
    return tuple(out)


def _signature(net, src_nodes, tails, grounded, sim=None):
    return (
        net.n_nodes,
        tuple(int(s) for s in src_nodes),
        tuple((e.a, e.b, str(e.kind), str(e.Z_model),
               tuple(sorted((str(k), float(v)) for k, v in (e.Z_params or {}).items())),
               int(max(1, e.nseg)),
               bool(e.R_ac > 0 and e.length <= 1e-6)) for e in net.edges),
        tuple(str(g) for g in (grounded or ())),
        tuple((int(t["node"]), float(t["diam"]), float(t["r"]),
               float(t.get("r2", 0.0)), float(t.get("cos_g", 0.0)),
               float(t.get("cos_d1", 1.0)), float(t.get("cos_d2", 1.0)),
               bool(t.get("rad", True)), float(t.get("side", 1.0))) for t in tails),
        _ext_key(sim),
    )


def _nf_bucket(nf: int, ladder: float = 1.6) -> int:
    k = int(np.ceil(np.log(max(int(nf), 1)) / np.log(ladder)))
    return int(np.ceil(ladder ** k))


# ---------------------------------------------------------------------------
# One topology-consistent batch of frames in one mode
# ---------------------------------------------------------------------------
def _lumped_z_batched(X, edges, js, T_all, fB, p=ph.P_ATM, gamma=ph.GAMMA):
    """Complex series impedance Z(f) of Branch 5 lumped edges, batched.

    ``js``     : indices into ``edges`` (all with kind lumped_shunt/series)
    ``T_all``  : (B, n_edges) local gas temperature (``Edge.T_in``)
    ``fB``     : (B, 1, nf) harmonic frequencies
    returns Z  : (B, len(js), nf) complex, same closed forms as
                 :func:`network.lumped_impedance` / physics helpers.
    """
    B = int(T_all.shape[0])
    nf = int(fB.shape[2])
    Z = X.zeros_c((B, len(js), nf))
    groups = {}
    for q, j in enumerate(js):
        e = edges[j]
        key = (str(e.Z_model),
               tuple(sorted((str(k), float(v))
                            for k, v in (e.Z_params or {}).items())))
        groups.setdefault(key, []).append(q)
    w = 2.0 * X.pi * fB                                   # (B, 1, nf)
    w_safe = X.where(w > 0.0, w, 1.0)
    for (model, pkey), qs in groups.items():
        pr = dict(pkey)
        # per-frame temperature of the edges in this parameter group: (B,G,1)
        Tq = X.reshape(T_all[:, [int(js[q]) for q in qs]], (B, len(qs), 1))
        if model == "resistance":
            Zg = X.zeros_c((B, len(qs), nf)) + float(pr["R"])
        else:
            rho = X.density(p, Tq)
            c = X.c_sound(Tq, gamma)
            mu = X.viscous(Tq)
            if model == "helmholtz":
                a_n = 0.5 * float(pr["neck_d"])
                S_n = X.pi * a_n * a_n
                L_eff = float(pr["neck_L"]) + ph.HELMHOLTZ_END_CORR * a_n
                M = rho * L_eff / S_n
                C = float(pr["volume_L"]) / (rho * c * c)
                R = (X.sqrt(2.0 * rho * mu * w) * L_eff / (S_n * a_n)
                     + float(pr.get("loss", 0.0)) * rho * c / S_n)
                Zg = R + X.I * w * M + 1.0 / (X.I * w_safe * C)
            elif model == "perforate_seg":
                a_h = 0.5 * float(pr["hole_d"])
                L_eff = (float(pr["wall_m"])
                         + ph.PERFORATE_END_CORR * float(pr["hole_d"]))
                R = (X.sqrt(2.0 * rho * mu * w) * L_eff / a_h
                     + float(pr.get("loss", 0.0)) * rho * c)
                z_p = (R + X.I * w * rho * L_eff) / float(pr["porosity"])
                Zg = z_p / (X.pi * float(pr["d_core"]) * float(pr["seg_len"]))
            else:
                raise ValueError(f"unknown lumped Z_model {model!r}")
            # f = 0 is not solved; mirror lumped_impedance's open limit
            Zg = X.where(w > 0.0, Zg, X.zeros_c((B, len(qs), nf)) + 1e30)
        for q in qs:
            Z[:, q, :] = Zg[:, qs.index(q), :]
    return Z


def _eval_group(nets, src_nodes, tails, grounded, freqs, backend=None, mode="sym",
                sim=None, per_source=False):
    """Radiated transfer G (B, nf) for a group of frames sharing a topology.

    ``freqs`` : (B, nf) -- each frame carries its own harmonic frequencies.
    ``G``     : (B, nf) -- Pa at the mic per m^3/s of *single-cylinder* volume
                velocity, including the bank-modal tail signs (sym: +1, anti:
                side), exactly as ``sweep._frame_transfer_single`` sums it.
    """
    X = ops_for(backend)
    B, nf = freqs.shape
    net0 = nets[0]
    nn = net0.n_nodes
    ne = len(net0.edges)
    ia = np.array([net0.node_index[e.a] for e in net0.edges], int)
    # Branch 5: a one-port lumped shunt (e.b == "") has no second node; its
    # far end is the pressure reference (ground), so the b index is the node
    # itself and only the (a, a) diagonal stamp is applied below.
    ib = np.array([net0.node_index[e.b] if e.b else net0.node_index[e.a]
                   for e in net0.edges], int)
    kind = [str(e.kind) for e in net0.edges]
    is_lump_shunt = np.array([k == "lumped_shunt" for k in kind])
    is_lump_series = np.array([k == "lumped_series" for k in kind])
    is_lump = is_lump_shunt | is_lump_series
    nseg = np.array([int(max(1, e.nseg)) for e in net0.edges], int)
    is_res = np.array([bool((not is_lump[j]) and e.R_ac > 0 and e.length <= 1e-6)
                       for j, e in enumerate(net0.edges)])

    # one host->device block for all per-edge attributes: (B, E, 8)
    attr = np.empty((B, ne, 8), float)
    for i, net in enumerate(nets):
        for j, e in enumerate(net.edges):
            attr[i, j] = (e.length + e.end_corr, e.diam, e.T_in, e.T_out,
                          e.mdot, e.loss_a, e.loss_p, e.R_ac)
    A = X.asarray(attr)
    length = A[:, :, 0:1]
    diam = A[:, :, 1:2]
    T_in = A[:, :, 2:3]
    T_out = A[:, :, 3:4]
    mdot = A[:, :, 4:5]
    loss_a = A[:, :, 5:6]
    loss_p = A[:, :, 6:7]
    R_ac = A[:, :, 7:8]

    Y = X.zeros_c((B, nf, nn, nn))
    Yf = X.flat_view(Y)

    # lumped series resistances (zero-length junction loss edges)
    for j in np.where(is_res)[0]:
        g = 1.0 / R_ac[:, j:j + 1, 0]                    # (B, 1)
        a, b = int(ia[j]), int(ib[j])
        Y[:, :, a, a] += g
        Y[:, :, a, b] -= g
        Y[:, :, b, a] -= g
        Y[:, :, b, b] += g

    fB = X.asarray(freqs)[:, None, :]                    # (B, 1, nf)

    # Branch 5 lumped one-port shunts (Helmholtz side branches) and two-port
    # series impedances (perforate wall coupling, baffle/bend resistance).
    # Z(f) is evaluated for every frame of the batch (per-frame local gas
    # temperature) and every harmonic at once, then stamped:
    #   series: [[g, -g], [-g, g]] on nodes (a, b)
    #   shunt : g on (a, a) only (far end closed / p = 0 reference)
    lump_js = list(np.where(is_lump)[0])
    if lump_js:
        T_all = X.reshape(A[:, :, 2], (B, ne))
        Zl = _lumped_z_batched(X, net0.edges, lump_js, T_all, fB)
        for q, j in enumerate(lump_js):
            g = 1.0 / Zl[:, q, :]                        # (B, nf)
            a = int(ia[j])
            Y[:, :, a, a] += g
            if is_lump_series[j]:
                b = int(ib[j])
                Y[:, :, a, b] -= g
                Y[:, :, b, a] -= g
                Y[:, :, b, b] += g

    duct = np.where((~is_res) & (~is_lump))[0]
    for mseg in np.unique(nseg[duct]):
        idxs = duct[nseg[duct] == mseg]
        Eg = len(idxs)
        K = int(mseg)
        # per-edge parameters, all broadcast over the K sub-segments:
        # Tk varies along k, the rest are constant per edge
        L_e = (length[:, idxs] / float(K))[:, :, None]       # (B, Eg, 1, 1)
        d_e = diam[:, idxs][:, :, None]
        Ti = T_in[:, idxs][:, :, None]
        To = T_out[:, idxs][:, :, None]
        md = mdot[:, idxs][:, :, None]
        la = loss_a[:, idxs][:, :, None]
        lp = loss_p[:, idxs][:, :, None]
        frac = X.reshape(X.asarray((np.arange(K) + 0.5) / float(K)), (1, 1, K, 1))
        shape4 = (B, Eg, K, 1)
        Tk = Ti + (To - Ti) * frac
        dB = X.expand(d_e, shape4)
        mdB = X.expand(md, shape4)
        LB = X.expand(L_e, shape4)
        laB = X.expand(la, shape4)
        lpB = X.expand(lp, shape4)

        def flat(a):
            return X.reshape(a, (B, Eg * K, 1))

        Mk = _seg_matrix_batched(X, flat(Tk), flat(dB), flat(mdB), fB, flat(LB),
                                 flat(laB), flat(lpB))
        Mk = X.reshape(Mk, (B, Eg, K, nf, 2, 2))

        # 2x2 matmul chain over the K sub-segments, done with explicit
        # element-wise complex ops: torch's batched `@` on tiny complex128
        # matrices hits an extremely slow cutlass path (~6 ms per call on GPU),
        # while component-wise multiply/add is bandwidth-bound and near-free.
        def comps(M, k):
            return (M[:, :, k, :, 0, 0], M[:, :, k, :, 0, 1],
                    M[:, :, k, :, 1, 0], M[:, :, k, :, 1, 1])

        t00, t01, t10, t11 = comps(Mk, 0)
        for k in range(1, K):
            b00, b01, b10, b11 = comps(Mk, k)
            t00, t01, t10, t11 = (t00 * b00 + t01 * b10,
                                  t00 * b01 + t01 * b11,
                                  t10 * b00 + t11 * b10,
                                  t10 * b01 + t11 * b11)
        y00 = t11 / t01
        y01 = (t10 * t01 - t11 * t00) / t01
        y10 = -1.0 / t01
        y11 = t00 / t01
        # scatter every edge's 2x2 admittance block into Y in one indexed add
        idx = np.empty(Eg * 4, int)
        for q, j in enumerate(idxs):
            a, b = int(ia[j]), int(ib[j])
            idx[q * 4:q * 4 + 4] = [a * nn + a, a * nn + b, b * nn + a, b * nn + b]
        X.index_add(Yf, idx, X.pack4(y00, y01, y10, y11))

    p_amb = ph.P_ATM
    gamma = ph.GAMMA
    T_amb = ph.T_AMB
    c_amb = float(ph.c_sound(T_amb, gamma))
    rho_amb = float(ph.density(p_amb, T_amb))
    f_t = X.asarray(freqs)
    k_amb = 2.0 * X.pi * f_t / c_amb
    w = 2.0 * X.pi * f_t

    if grounded:
        # same dscale definition as network.compute_response: mean |diag(Y)|
        # over nodes, taken BEFORE the radiation admittance is added.
        dg = X.abs(X.diag(Y)).real
        # compute_response takes one scalar per frequency; since it then uses
        # only the mean over all (f, node) entries, the scalar is identical for
        # every frame in the batch and is replicated here as (B, 1).
        dscale = X.mean(dg, (1, 2)) + 1e-12               # (B,)
        for g in grounded:
            gi = net0.node_index[g] if isinstance(g, str) else int(g)
            Y[:, :, gi, gi] += (1000.0 * dscale)[:, None]

    tail_fac = []
    for t in tails:
        S = np.pi * t["diam"] ** 2 / 4.0
        R, Xi = X.radimp(f_t, t["diam"], c_amb)
        Yrad = (S / (rho_amb * c_amb)) / (R + X.I * Xi)
        if t.get("rad", True):
            Y[:, :, t["node"], t["node"]] += Yrad
        fac = (X.I * w * rho_amb / (4.0 * X.pi) * Yrad
               * X.exp(-X.I * k_amb * t["r"]) / t["r"])
        if sim:
            from . import exterior as ext
            # freqs is (B, nf): every frame has its own fundamental, so the
            # exterior factor is evaluated on the flattened grid and reshaped
            fq = np.asarray(freqs, float)
            ext_np = ext.tail_factor(fq.reshape(-1), t, sim, c_amb).reshape(fq.shape)
            fac = fac * X.asarray_c(ext_np)
        tail_fac.append(fac)

    ns = len(src_nodes)
    if per_source:
        # One RHS column per primary source: asymmetric headers make the
        # per-primary transfer differ, so the bank/modal weights must be
        # applied AFTER the tail sum per primary (same as sweep._frame_transfer).
        rhs = X.zeros_c((B, nf, nn, ns))
        for s, sn in enumerate(src_nodes):
            rhs[:, :, int(sn), s] = 1.0
        P = X.solve_many(Y, rhs)                          # (B, nf, nn, ns)
    else:
        rhs = X.zeros_c((B, nf, nn))
        rhs[:, :, list(src_nodes)] = 1.0 / ns
        P = X.solve(Y, rhs)                               # (B, nf, nn)

    G = X.zeros_c((B, nf, ns)) if per_source else X.zeros_c((B, nf))
    for j, t in enumerate(tails):
        # sym mode: both banks radiate in phase, every tail counts +1.
        # anti mode: bank B radiates in antiphase, so each tail is weighted by
        # its bank side (identical to _frame_transfer_single).
        sign = 1.0 if mode == "sym" else float(t.get("side", 1.0))
        if per_source:
            G = G + sign * tail_fac[j][:, :, None] * P[:, :, t["node"], :]
        else:
            G = G + sign * tail_fac[j] * P[:, :, t["node"]]
    return X.to_numpy(G)


# ---------------------------------------------------------------------------
# Public entry point
# ---------------------------------------------------------------------------
def transfer_batch(params, eng, rpms, loads, n_maxs, src, backend=None, verbose=False):
    """Harmonic pressure amplitudes for a batch of operating points.

    rpms, loads : (P,) arrays; n_maxs : (P,) int harmonic cutoffs
    src         : dict from ``source.bank_source_batch`` for the same points
    returns list of P complex arrays, each length n_max+1 (index 0 = 0)
    """
    P = len(rpms)
    sim = params.get("sim", {})
    T_amb = float(sim.get("T_amb_K", ph.T_AMB))
    wall_frac = float(sim.get("T_wall_frac", 0.0))
    backend = backend or bk.BACKEND

    specs = []
    for i in range(P):
        L_cool = cooling_length(sim, float(src["mdot_bank"][i]))
        op = OpPoint(rpm=float(rpms[i]), load=float(loads[i]),
                     mdot_bank=float(src["mdot_bank"][i]),
                     T_port=float(src["T_port"][i]), T_amb=T_amb,
                     L_cool=L_cool, wall_frac=wall_frac)
        modes = {}
        for mode in ("sym", "anti"):
            net, src_nodes, tails, meta = build_network(params, op, mode=mode)
            modes[mode] = (net, list(src_nodes), tails, list(meta.get("grounded") or []))
        specs.append(modes)

    # harmonic weights (bank phasor sums) for every needed harmonic count
    from .source import bank_tdc
    tdc, amp, tdc_b, amp_b = bank_tdc(eng)
    w_cache = {}

    def weights(nf):
        hit = w_cache.get(nf)
        if hit is not None:
            return hit
        ns = np.arange(1, nf + 1, dtype=float)
        ph_a = np.exp(-1j * 2 * np.pi * np.outer(ns, np.asarray(tdc, float)) / 720.0)
        if amp is not None:
            ph_a = ph_a * np.asarray(amp, float)[None, :]
        tdc_b_ = tdc_b if tdc_b is not None else [float(t) + 720.0 / (2.0 * len(tdc)) for t in tdc]
        amp_b_ = amp_b if amp_b is not None else amp
        ph_b = np.exp(-1j * 2 * np.pi * np.outer(ns, np.asarray(tdc_b_, float)) / 720.0)
        if amp_b_ is not None:
            ph_b = ph_b * np.asarray(amp_b_, float)[None, :]
        # Per-primary modal weights (nf, ns): symmetric primaries give the
        # same column everywhere, which reduces to the old sum-over-sources
        # formula; asymmetric headers need the per-primary columns separately.
        out = (0.5 * (ph_a + ph_b), 0.5 * (ph_a - ph_b))
        w_cache[nf] = out
        return out

    # group frames by (topology, topology, harmonic ladder bucket)
    groups = {}
    for i in range(P):
        nf = int(n_maxs[i])
        key = (_signature(*specs[i]["sym"], sim=sim),
               _signature(*specs[i]["anti"], sim=sim), _nf_bucket(nf))
        groups.setdefault(key, []).append(i)

    out = [None] * P
    U = np.asarray(src["U"])
    max_coef = U.shape[1] - 1

    for key, idxs in groups.items():
        nf_g = int(key[2])
        nn = key[0][0]
        # cap the dense (B, nf, nn, nn) tensor at ~96 MB of complex128 on the
        # CPU / numpy path, ~768 MB on CUDA (the GPU has the VRAM to spare and
        # fewer, larger batches mean far fewer kernel launches)
        cap = 96e6 if backend[0] == "numpy" else 768e6
        max_B = max(1, int(cap / (nf_g * nn * nn * 16)))
        for c0 in range(0, len(idxs), max_B):
            chunk = idxs[c0:c0 + max_B]
            rp = np.asarray(rpms, float)[chunk]
            freqs = (rp / 120.0)[:, None] * np.arange(1, nf_g + 1, dtype=float)[None, :]
            Gs = _eval_group([specs[i]["sym"][0] for i in chunk],
                             specs[chunk[0]]["sym"][1], specs[chunk[0]]["sym"][2],
                             specs[chunk[0]]["sym"][3], freqs, backend=backend, mode="sym",
                             sim=sim, per_source=True)
            Ga = _eval_group([specs[i]["anti"][0] for i in chunk],
                             specs[chunk[0]]["anti"][1], specs[chunk[0]]["anti"][2],
                             specs[chunk[0]]["anti"][3], freqs, backend=backend, mode="anti",
                             sim=sim, per_source=True)
            w_sym, w_anti = weights(nf_g)
            if verbose and c0 == 0:
                print(f"  batch: {len(idxs)} frames, {nf_g} harmonics, {nn} nodes "
                      f"({backend[0]}-{backend[1]})")
            for q, i in enumerate(chunk):
                avail = min(int(n_maxs[i]), max_coef)
                A = np.zeros(int(n_maxs[i]) + 1, complex)
                if avail > 0:
                    g_sym = (w_sym[:avail] * Gs[q, :avail, :]).sum(axis=1)
                    g_anti = (w_anti[:avail] * Ga[q, :avail, :]).sum(axis=1)
                    A[1:avail + 1] = U[i, 1:avail + 1] * (g_sym + g_anti)
                out[i] = A
    # intake tract: coherent sum at the mic (zeros when ``sim.intake.on`` is off)
    if ((sim.get("intake") or {}).get("on", False)):
        from .sweep import _intake_frame
        for i in range(P):
            sp = {"U_single": src["U"][i], "mdot_bank": float(src["mdot_bank"][i]),
                  "T_port": float(src["T_port"][i]), "p_port": float(src["p_port"][i]),
                  "tdc_deg": src["tdc_deg"], "tdc_b_deg": src["tdc_b_deg"],
                  "cyl_amp": src["cyl_amp"], "cyl_amp_b": src["cyl_amp_b"]}
            out[i] = out[i] + _intake_frame(params, eng, float(rpms[i]),
                                            float(loads[i]), int(n_maxs[i]), src=sp)
    # EngineLab Upgrade 3 slice 1: block/head structural radiation, summed in the
    # same complex harmonic domain as the exhaust/intake frames (default ON).
    from .sweep import _mech_frame, _mech_on, _x_total
    if _mech_on(params):
        from . import mechanics as _mx
        pulse = src.get("pulse")
        for i in range(P):
            cyc = _mx.cyc_at(pulse, i) if pulse is not None else None
            spi = {"mdot_bank": float(src["mdot_bank"][i]), "T_port": float(src["T_port"][i])}
            if cyc is not None:
                spi["pulse"] = cyc
            out[i] = out[i] + _mech_frame(params, eng, float(rpms[i]), float(loads[i]),
                                          int(n_maxs[i]), src=spi, x_total=_x_total(params, spi))
    return out

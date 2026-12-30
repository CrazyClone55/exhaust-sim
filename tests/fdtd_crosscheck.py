"""Independent 1-D time-domain cross-check of the frequency-domain network solver.

Nothing in exhaustsim/ is modified.  This file builds a finite-volume (ladder)
time-domain solver for a duct graph and compares its harmonic transfer function
with exhaustsim.network.compute_response for the same Edge objects.

Discretisation
--------------
Each duct cell of length dx is represented by a series acoustic inertance
L_e = rho*dx/S (plus a series resistance R_e = 2*alpha*rho*c*dx/S giving the
amplitude decay exp(-alpha*x)) between two nodes, and each node carries a shunt
compliance C = sum(S*dx/(rho*c^2)) from the adjacent half cells.  Stepping is
the symplectic (implicit-midpoint) leapfrog:

    U^{n+1} = [(1-a) U^n + (dt/L_e)(p_a - p_b)] / (1+a),   a = dt*R_e/(2 L_e)
    p^{n+1} = p^n + dt/C * (incidence*U^{n+1} - G p^n + U_src)

which is exactly the 2-port ladder T-section and converges to the same 2-port
transfer matrix as network._seg_matrix as dx -> 0 (phase error O((k dx)^2)).

Sources are prescribed volume velocity injected at a leaf node (the node has
zero compliance, exactly as in the FD nodal model).  Terminations supported:
anechoic (shunt conductance), unflanged radiation as a lumped R + jwM impedance
(R, M fitted at a reference frequency), and a Dirichlet p = 0 node.  Series
resistances (Edge.R_ac) are supported.  Optional uniform mean flow.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from exhaustsim import physics as ph  # noqa: E402
from exhaustsim.network import AcousticNetwork, Edge, compute_response  # noqa: E402


class TDLadder:
    """1-D time-domain ladder on an arbitrary graph of ducts."""

    def __init__(self, dx_max=0.004, p_amb=ph.P_ATM, flow=False, cfl=0.5):
        self.dx_max = dx_max
        self.p_amb = p_amb
        self.flow = flow
        self.cfl = cfl
        self.names = {}
        self.C = []
        self.G = []
        self.fixed = []
        self.ia = []
        self.ib = []
        self.Le = []
        self.Re = []
        self.u0 = []
        self.dx_ = []
        self.cc = []
        self.presc = []
        self.res = []
        self.rad = []
        self.node_marker = []

    # ---------------- topology helpers ----------------
    def node(self, name):
        if name not in self.names:
            self.names[name] = len(self.C)
            self.C.append(0.0)
            self.G.append(0.0)
            self.fixed.append(False)
        return self.names[name]

    def _new_node(self):
        self.C.append(0.0)
        self.G.append(0.0)
        self.fixed.append(False)
        return len(self.C) - 1

    def add_duct(self, a, b, length, diam, T_in, T_out, mdot=0.0, f_ref=300.0,
                 dx_max=None, nseg=1, alpha=True):
        """Add duct a->b; split into nseg sub-lengths with midpoint T (as
        network.edge_transfer_matrix).  f_ref: frequency at which the
        viscothermal attenuation is evaluated (constant in time)."""
        dx_max = dx_max or self.dx_max
        ia = self.node(a)
        Ls = length / nseg
        for k in range(nseg):
            T = T_in + (T_out - T_in) * (k + 0.5) / nseg
            c = float(ph.c_sound(T))
            rho = float(ph.density(self.p_amb, T))
            S = np.pi * diam ** 2 / 4.0
            ncell = max(1, int(np.ceil(Ls / dx_max)))
            dx = Ls / ncell
            al = float(ph.alpha_viscothermal(f_ref, T, diam)) if alpha else 0.0
            u = mdot / (rho * S)
            for j in range(ncell):
                last = (k == nseg - 1 and j == ncell - 1)
                nb = self.node(b) if last else self._new_node()
                self.ia.append(ia)
                self.ib.append(nb)
                self.Le.append(rho * dx / S)
                self.Re.append(2.0 * al * rho * c * dx / S)
                self.u0.append(u)
                self.dx_.append(dx)
                self.cc.append(c)
                self.presc.append(False)
                Cc = S * dx / (rho * c * c)
                self.C[ia] += 0.5 * Cc
                self.C[nb] += 0.5 * Cc
                ia = nb
        return self.node(b)

    def add_resistor(self, a, b, R):
        self.res.append((self.node(a), self.node(b), R))

    def add_ground(self, name, G):
        self.G[self.node(name)] += G

    def add_rad_rl(self, name, R, M):
        self.rad.append((self.node(name), R, M))

    def add_fixed(self, name):
        self.fixed[self.node(name)] = True

    def set_source(self, name, Le=1e-3):
        """Turn node `name` into a prescribed volume-velocity inflow point.

        The node's compliance is moved to a new node on the other side of a
        zero-compliance current-source edge, so the duct attached to it keeps
        its exact length and compliance (the FD node has no volume either).
        Must be called before finalize().
        """
        i = self.node(name)
        j = self._new_node()
        self.C[j] = self.C[i]
        self.C[i] = 0.0
        for e in range(len(self.ia)):
            if self.ia[e] == i:
                self.ia[e] = j
            if self.ib[e] == i:
                self.ib[e] = j
        self.ia.append(i)
        self.ib.append(j)
        self.Le.append(Le)
        self.Re.append(0.0)
        self.u0.append(0.0)
        self.dx_.append(1.0)
        self.cc.append(300.0)
        self.presc.append(True)
        return len(self.ia) - 1

    # ---------------- finalize / run ----------------
    def finalize(self):
        self.Nn = len(self.C)
        self.Ne = len(self.ia)
        self.ia = np.asarray(self.ia, int)
        self.ib = np.asarray(self.ib, int)
        self.Le = np.asarray(self.Le)
        self.Re = np.asarray(self.Re)
        self.u0 = np.asarray(self.u0)
        self.dx_ = np.asarray(self.dx_)
        self.cc = np.asarray(self.cc)
        self.presc = np.asarray(self.presc, bool)
        self.C = np.asarray(self.C)
        self.G = np.asarray(self.G)
        self.fixed = np.asarray(self.fixed, bool)
        rows = np.concatenate([self.ib, self.ia])
        cols = np.concatenate([np.arange(self.Ne), np.arange(self.Ne)])
        vals = np.concatenate([np.ones(self.Ne), -np.ones(self.Ne)])
        self.B = csr_matrix((vals, (rows, cols)), shape=(self.Nn, self.Ne))
        self.Br = None
        if self.res:
            ra = np.array([r[0] for r in self.res])
            rb = np.array([r[1] for r in self.res])
            rr = np.array([r[2] for r in self.res], float)
            self.ra, self.rb = ra, rb
            rows = np.concatenate([rb, ra])
            cols = np.concatenate([np.arange(rr.size)] * 2)
            vals = np.concatenate([1.0 / rr, -1.0 / rr])
            self.Br = csr_matrix((vals, (rows, cols)), shape=(self.Nn, rr.size))
        self.Cs = np.where(self.C > 0, self.C, 1.0)
        self.dt_max = self.cfl * float(np.min(self.dx_ / (self.cc + np.abs(self.u0))))

    def run(self, src, U_src, dt, probes, stride=1):
        """Integrate.  src: node name of the prescribed-flow source (or None);
        U_src: per-step injected volume velocity (length = n_steps)."""
        nsteps = U_src.size
        p = np.zeros(self.Nn)
        U = np.zeros(self.Ne)
        a = dt * self.Re / (2 * self.Le)
        inv = 1.0 / (1.0 + a)
        dtdL = dt / self.Le
        rad = self.rad
        if rad:
            rn = np.array([r[0] for r in rad])
            rR = np.array([r[1] for r in rad], float)
            rM = np.array([r[2] for r in rad], float)
            Ur = np.zeros(len(rad))
            ar = dt * rR / (2 * rM)
            invr = 1.0 / (1.0 + ar)
            dtdM = dt / rM
            B_rad = csr_matrix((np.ones(len(rad)), (rn, np.arange(len(rad)))),
                               shape=(self.Nn, len(rad)))
        src_e = None
        if src is not None:
            src_e = int(np.nonzero(self.presc)[0][0]) if self.presc.any() else None
        nrec = int(np.ceil(nsteps / stride)) + 1
        rec = {k: np.empty(nrec) for k in probes}
        probe_idx = {k: (self.node(k) if isinstance(k, str) else k) for k in probes}
        ip = 0
        s = np.zeros(self.Nn)
        src_i = self.node(src) if src is not None else None
        for n in range(nsteps):
            U[:] = ((1.0 - a) * U + dtdL * (p[self.ia] - p[self.ib])) * inv
            if src_e is not None:
                U[src_e] = U_src[n]
            rhs = self.B @ U
            if self.Br is not None:
                rhs = rhs + self.Br @ (p[self.ra] - p[self.rb])
            if rad:
                Ur[:] = ((1.0 - ar) * Ur + dtdM * p[rn]) * invr
                rhs = rhs - B_rad @ Ur
            p = p + dt * (rhs - self.G * p) / self.Cs
            p[self.fixed] = 0.0
            if n % stride == 0:
                for k in probes:
                    rec[k][ip] = p[probe_idx[k]]
                ip += 1
        for k in probes:
            rec[k] = rec[k][:ip]
        return rec, dt * stride


# --------------------------------------------------------------------------
# FD helpers
# --------------------------------------------------------------------------
def _ghost_fac(f, diam, r, T_amb=ph.T_AMB):
    c_amb = float(ph.c_sound(T_amb))
    rho_amb = float(ph.density(ph.P_ATM, T_amb))
    S = np.pi * diam ** 2 / 4.0
    R, X = ph.radiation_impedance_norm(f, diam, c_amb)
    Yrad = (S / (rho_amb * c_amb)) / (R + 1j * X)
    w = 2 * np.pi * f
    k = w / c_amb
    return 1j * w * rho_amb / (4 * np.pi) * Yrad * np.exp(-1j * k * r) / r


# --------------------------------------------------------------------------
# TD helpers
# --------------------------------------------------------------------------
def impulse_source(t, sigma=4e-5):
    t0 = 8.0 * sigma
    return np.exp(-0.5 * ((t - t0) / sigma) ** 2)


def td_transfer(td, src, probes, freqs, dt, sigma=4e-5, t_end=0.6, stride=None,
                U_src=None):
    """Run the TD solver with a Gaussian flow impulse and return the complex
    transfer p_probe/U_src at `freqs` (peak phasors, e^{+jwt})."""
    if stride is None:
        stride = max(1, int(round(2e-5 / dt)))
    n = int(round(t_end / dt))
    t = np.arange(n) * dt
    if U_src is None:
        U_src = impulse_source(t, sigma)
    rec, dt_out = td.run(src, U_src, dt, probes, stride=stride)
    u = U_src[::stride][: len(rec[probes[0]])]
    ff = np.fft.rfftfreq(len(u), dt_out)
    Fu = np.fft.rfft(u)
    out = {}
    for k in probes:
        Fp = np.fft.rfft(rec[k])
        H = (np.interp(freqs, ff, Fp.real) + 1j * np.interp(freqs, ff, Fp.imag))
        Hu = (np.interp(freqs, ff, Fu.real) + 1j * np.interp(freqs, ff, Fu.imag))
        out[k] = H / Hu
    return out, rec, dt_out


# --------------------------------------------------------------------------
# Minimal geometries: same Edge objects for both solvers
# --------------------------------------------------------------------------
def fd_node_pressure(net, freqs, src_names, node_name, grounded=None, T_amb=ph.T_AMB,
                     rad=False, diam=0.06):
    """(nf,) pressure at `node_name` per unit volume velocity at src_names[0],
    from compute_response with a rad=False ghost tail (Yrad not added)."""
    idx = net.node_index[node_name]
    tails = [{"node": idx, "diam": diam, "r": 1.0, "rad": bool(rad)}]
    srcs = [net.node_index[n] if isinstance(n, str) else n for n in src_names]
    H = compute_response(net, freqs, srcs, tails, grounded=grounded, T_amb=T_amb)
    fac = _ghost_fac(freqs, diam, 1.0, T_amb)
    return H[:, :, 0] / fac[:, None]


def net_straight(d, L, T=293.15, term="anechoic"):
    net = AcousticNetwork()
    net.add(Edge("src", "out", length=L, diam=d, T_in=T, T_out=T, nseg=1))
    grounded = None
    if term == "anechoic":
        Z0 = float(ph.density(ph.P_ATM, T) * ph.c_sound(T)) / (np.pi * d * d / 4)
        net.add(Edge("out", "gnd", length=0.0, diam=d, T_in=T, T_out=T, R_ac=Z0, nseg=1))
        grounded = ["gnd"]
    return net, grounded


def net_chamber(d1, d2, Lc, L1=0.3, L3=0.3, T=293.15, term="anechoic"):
    net = AcousticNetwork()
    net.add(Edge("src", "j1", length=L1, diam=d1, T_in=T, T_out=T, nseg=1))
    net.add(Edge("j1", "j2", length=Lc, diam=d2, T_in=T, T_out=T, nseg=1))
    net.add(Edge("j2", "out", length=L3, diam=d1, T_in=T, T_out=T, nseg=1))
    grounded = None
    if term == "anechoic":
        Z0 = float(ph.density(ph.P_ATM, T) * ph.c_sound(T)) / (np.pi * d1 * d1 / 4)
        net.add(Edge("out", "gnd", length=0.0, diam=d1, T_in=T, T_out=T, R_ac=Z0, nseg=1))
        grounded = ["gnd"]
    return net, grounded


def net_sidebranch(d, db, Lb, L1=0.3, L2=0.3, T=293.15):
    net = AcousticNetwork()
    net.add(Edge("src", "j", length=L1, diam=d, T_in=T, T_out=T, nseg=1))
    net.add(Edge("j", "out", length=L2, diam=d, T_in=T, T_out=T, nseg=1))
    net.add(Edge("j", "stub", length=Lb, diam=db, T_in=T, T_out=T, nseg=1))
    Z0 = float(ph.density(ph.P_ATM, T) * ph.c_sound(T)) / (np.pi * d * d / 4)
    net.add(Edge("out", "gnd", length=0.0, diam=d, T_in=T, T_out=T, R_ac=Z0, nseg=1))
    return net, ["gnd"]


def td_straight(d, L, T=293.15, term="anechoic", dx=0.004, f_ref=300.0, sigma=4e-5):
    td = TDLadder(dx_max=dx)
    td.add_duct("src", "out", L, d, T, T, nseg=1, f_ref=f_ref)
    if term == "anechoic":
        Z0 = float(ph.density(ph.P_ATM, T) * ph.c_sound(T)) / (np.pi * d * d / 4)
        td.add_ground("out", 1.0 / Z0)
    td.set_source("src")
    td.finalize()
    return td


def td_chamber(d1, d2, Lc, L1=0.3, L3=0.3, T=293.15, dx=0.004, f_ref=300.0):
    td = TDLadder(dx_max=dx)
    td.add_duct("src", "j1", L1, d1, T, T, nseg=1, f_ref=f_ref)
    td.add_duct("j1", "j2", Lc, d2, T, T, nseg=1, f_ref=f_ref)
    td.add_duct("j2", "out", L3, d1, T, T, nseg=1, f_ref=f_ref)
    Z0 = float(ph.density(ph.P_ATM, T) * ph.c_sound(T)) / (np.pi * d1 * d1 / 4)
    td.add_ground("out", 1.0 / Z0)
    td.set_source("src")
    td.finalize()
    return td


def td_sidebranch(d, db, Lb, L1=0.3, L2=0.3, T=293.15, dx=0.004, f_ref=300.0):
    td = TDLadder(dx_max=dx)
    td.add_duct("src", "j", L1, d, T, T, nseg=1, f_ref=f_ref)
    td.add_duct("j", "out", L2, d, T, T, nseg=1, f_ref=f_ref)
    td.add_duct("j", "stub", Lb, db, T, T, nseg=1, f_ref=f_ref)
    Z0 = float(ph.density(ph.P_ATM, T) * ph.c_sound(T)) / (np.pi * d * d / 4)
    td.add_ground("out", 1.0 / Z0)
    td.set_source("src")
    td.finalize()
    return td


FREQS = np.array([50.0, 100.0, 200.0, 300.0, 400.0, 600.0, 800.0, 1000.0, 1200.0, 1500.0])


def compare_case(name, td, net, grounded, node, freqs=FREQS, t_end=0.4, scale=1.0):
    Htd, rec, dt_out = td_transfer(td, "src", [node], freqs, td.dt_max,
                                   sigma=4e-5, t_end=t_end)
    Hfd = fd_node_pressure(net, freqs, ["src"], node, grounded=grounded)[:, 0]
    return dict(name=name, f=freqs, td=Htd[node], fd=Hfd, dt=td.dt_max,
                ncell=int(td.Re.size), rec=rec, dt_out=dt_out)


def _table(res, label="|p_out/U|"):
    f, td, fd = res["f"], res["td"], res["fd"]
    amp = 100 * (np.abs(td) / np.abs(fd) - 1.0)
    dph = np.degrees(np.angle(td / fd))
    print(f"--- {res['name']}  (dt={res['dt']:.3e} s, edges={res['ncell']})")
    print("  f/Hz   |FD|        |TD|       amp err %   phase err deg")
    for i in range(len(f)):
        print(f"  {f[i]:6.0f} {abs(fd[i]):12.6e} {abs(td[i]):12.6e} {amp[i]:10.3f} {dph[i]:12.3f}")
    return amp, dph


def td_rad(d, L, T=293.15, f0=300.0, dx=0.004, f_ref=300.0):
    """Straight pipe closed by the radiation impedance Zrad = R + j*X(f0),
    realised in the TD as a series R-L branch to ground (p = R*U + M*dU/dt)."""
    c_amb = float(ph.c_sound(T))
    rho_amb = float(ph.density(ph.P_ATM, T))
    S = np.pi * d * d / 4.0
    R, X = ph.radiation_impedance_norm(np.array([f0]), d, c_amb)
    Z0 = rho_amb * c_amb / S
    td = TDLadder(dx_max=dx)
    td.add_duct("src", "out", L, d, T, T, nseg=1, f_ref=f_ref)
    td.add_rad_rl("out", R[0] * Z0, X[0] * Z0 / (2 * np.pi * f0))
    td.set_source("src")
    td.finalize()
    return td, (R[0], X[0])


def net_rad(d, L, T=293.15, f0=300.0):
    net = AcousticNetwork()
    net.add(Edge("src", "out", length=L, diam=d, T_in=T, T_out=T, nseg=1))
    return net, None


def run_all(quick=False):
    T = 293.15
    f = np.array([50.0, 100.0, 200.0, 300.0, 400.0, 600.0, 800.0, 1000.0, 1200.0, 1500.0])
    if quick:
        f = np.array([100.0, 500.0, 1000.0])
    out = {}
    cases = []
    net, gr = net_straight(0.05, 0.4, T)
    cases.append(("straight, anechoic", net, gr, "out", td_straight(0.05, 0.4, T)))
    net, gr = net_straight(0.05, 0.4, T, term="closed")
    cases.append(("straight, closed end", net, gr, "out", td_straight(0.05, 0.4, T, term="closed")))
    net, gr = net_chamber(0.045, 0.12, 0.35)
    cases.append(("expansion chamber 45->120 mm", net, gr, "out", td_chamber(0.045, 0.12, 0.35)))
    net, gr = net_sidebranch(0.05, 0.03, 0.15)
    cases.append(("side branch, closed stub", net, gr, "out", td_sidebranch(0.05, 0.03, 0.15)))
    # The H-pipe half-model stub for the stock preset: 0.5*(77-60) + 57/3 = 27.5 mm.
    # The T-junction end correction is carried as extra duct length in the network,
    # so the same equivalent duct is what the time-domain ladder must see.
    net, gr = net_sidebranch(0.057, 0.057, 0.0275)
    cases.append(("side branch, H stub 27.5 mm", net, gr, "out",
                  td_sidebranch(0.057, 0.057, 0.0275)))
    for name, net, gr, node, td in cases:
        res = compare_case_sine(name, td, net, gr, node, freqs=f, n_meas=16, t_settle=0.35)
        amp, dph = _table(res)
        out[name] = dict(f=f.tolist(), amp_err=amp.tolist(), ph_err=dph.tolist(),
                         max_amp=float(np.max(np.abs(amp))), max_ph=float(np.max(np.abs(dph))))
    # radiation-terminated pipe at single frequencies
    for f0 in (300.0, 1000.0):
        td, Yrad = td_rad(0.05, 0.4, T, f0)
        net, gr = net_rad(0.05, 0.4, T, f0)
        Htd = td_phasor(td, "out", f0, n_meas=16, t_settle=0.35)
        Hfd = fd_node_pressure(net, np.array([f0]), ["src"], "out", rad=True,
                               diam=0.05)[0, 0]
        print(f"--- radiation load f0={f0:.0f} Hz: |FD|={abs(Hfd):.6e} |TD|={abs(Htd):.6e} "
              f"amp {100*(abs(Htd)/abs(Hfd)-1):+.2f}% phase {np.degrees(np.angle(Htd/Hfd)):+.2f} deg")
        out[f"radiation {f0:.0f}"] = dict(f=f0, amp_err=100*(abs(Htd)/abs(Hfd)-1),
                                         ph_err=float(np.degrees(np.angle(Htd/Hfd))))
    return out



def td_phasor(td, probe, f0, n_meas=16, t_settle=0.35, stride=None):
    """Steady-state complex pressure at `probe` for U_src = sin(2*pi*f0*t).

    Runs until t_settle (ring-down), then fits [sin, cos, const] over
    n_meas+1 whole periods and returns the phasor P/U (e^{+jwt})."""
    dt = td.dt_max
    n = int(round((t_settle + (n_meas + 1) / f0) / dt))
    t = np.arange(n) * dt
    Us = np.sin(2 * np.pi * f0 * t)
    if stride is None:
        stride = max(1, int(round((1.0 / f0 / 64.0) / dt)))
    Str, dt_out = td.run("src", Us, dt, [probe], stride=stride)
    u = Us[::stride][: len(Str[probe])]
    tt = np.arange(len(u)) * dt_out
    m = tt >= t_settle
    A = np.stack([np.sin(2 * np.pi * f0 * tt), np.cos(2 * np.pi * f0 * tt),
                  np.ones_like(tt)], axis=1)
    cp, *_ = np.linalg.lstsq(A[m], Str[probe][m], rcond=None)
    cu, *_ = np.linalg.lstsq(A[m], u[m], rcond=None)
    P = cp[1] - 1j * cp[0]
    U = cu[1] - 1j * cu[0]
    return P / U


def compare_case_sine(name, td, net, grounded, node, freqs=FREQS, n_meas=16,
                      t_settle=0.35):
    Hfd = fd_node_pressure(net, freqs, ["src"], node, grounded=grounded)[:, 0]
    Htd = np.array([td_phasor(td, node, f0, n_meas, t_settle) for f0 in freqs])
    print(f"--- {name}  (dt={td.dt_max:.3e} s, nodes={len(td.C)}, steps={int(round((t_settle+(n_meas+1)/freqs[0])/td.dt_max)):,})")
    res = dict(name=name, f=freqs, td=Htd, fd=Hfd, dt=td.dt_max,
               ncell=int(td.Re.size))
    return res


if __name__ == "__main__":
    quick = "--quick" in sys.argv
    res = run_all(quick=quick)
    print()
    for k, v in res.items():
        if "max_amp" in v:
            print(f"{k:32s} max |amp err| {v['max_amp']:.2f} %  max |phase err| {v['max_ph']:.2f} deg")
        else:
            print(f"{k:32s} amp {v['amp_err']:+.2f} %  phase {v['ph_err']:+.2f} deg")

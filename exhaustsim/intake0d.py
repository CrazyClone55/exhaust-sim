"""Lumped intake tract: plenum control volume, throttle, runner inertance.

EngineLab Upgrade 2, slice 1.  Replaces the static ``ve_curve`` charge of
:mod:`exhaustsim.cylinder0d` by an integrated intake event:

    ambient (P_ATM, T_AMB) --[throttle]--> plenum CV (m, T) --> runner column
        (inertance L/A, wall friction) --> intake valve (bidirectional
        compressible isentropic nozzle) --> cylinder

The trapped air mass is the net air that crossed the intake valve between IVO
and IVC, ``m_air = integral(mdot_valve dt)``, not ``ve_curve * V_d``.

Layout (``eng.itb``):
  * ``itb = True`` (S54: six individual throttle bodies): every cylinder owns
    one throttle and one intake CV of volume ``V_cv`` (the runner volume
    ``A_r L_r``); one intake event per cycle.
  * ``itb = False`` (single throttle): one shared plenum CV of volume
    ``eng.plenum_l`` fed by one throttle of the same total flow area
    (``n_cyl`` butterflies in parallel), drained by ``n_cyl`` events per cycle.

Two plenum solutions are provided:
  * :func:`solve_plenum` - the cycle-mean balance ``supply(P) = demand(P)``
    with the CV held at P during the event (constant-pressure reservoir);
    this is what the cylinder cycle uses for the charge, because it is the
    fixed point of the mean plenum state and converges in a few events.
  * :func:`periodic` - the dynamic CV: the event empties the CV, the
    closed-valve part of the cycle refills it through the throttle
    (:func:`fill_after`, analytic throttle integral); the fixed point gives
    the within-cycle dip (the intake suction pulse) and :func:`lift_off`
    marches the same map cycle by cycle after the throttle snaps shut.

Two-stage runner (``eng.flap``, Upgrade 2 slice 2): a DISA-style resonance
flap selects the long runner path (``eng.runner_len``) below
``eng.flap_close_rpm`` and the short one (``eng.runner_len_short``) at or
above ``eng.flap_open_rpm``; inside the band the state is held (hysteresis,
:func:`flap_state`).  The S54B32 has no such flap (fixed plenum, six
individual throttle bodies); the mechanism is available for engines that do
(M52TU/M54 DISA), with the geometry [estimated] - BMW does not publish the
two runner lengths.

All scalar ``math`` (fast enough for a converged residual loop).
"""
from __future__ import annotations

import math
from types import SimpleNamespace

import numpy as np

from . import physics as ph
from .source import cam_lift_fn

# ---------------------------------------------------------------------------
# constants
# ---------------------------------------------------------------------------
F_D_PIPE = 0.02            # [literature] smooth-pipe D'Arcy friction factor
ETA_INTAKE_CFL = 0.20      # [estimated] substep limit dt <= ETA / max(w_ac, w_damp)
NSUB_MAX = 200             # cap on substeps per output interval
SECANT_MAX = 24            # plenum balance iterations
PLENUM_HEAT_K = 0.0        # [estimated] plenum wall heating (K above T_AMB)
T_MIN_K = 60.0             # numerical temperature floor
DEG = math.pi / 180.0
P_MIN_PA = 500.0           # lower bracket of the plenum pressure search [estimated]
FLAP_OPEN_RPM = 4100.0     # [literature] DISA flap opens at 4100 rpm (Pelican Parts, M54 DISA)
FLAP_CLOSE_RPM = 3750.0    # [literature] DISA flap closes below 3750 rpm (same)


def _vol_dvol(eng, th_deg):
    """(V, dV/dtheta) at crank angle th_deg; dV in m^3/rad."""
    ap = math.pi * eng.bore * eng.bore / 4.0
    vd = ap * eng.stroke
    vc = vd / (eng.cr - 1.0)
    r = eng.stroke / 2.0
    l = eng.rod_ratio * eng.stroke
    th = math.radians(th_deg % 360.0)
    sn = math.sin(th)
    cs = math.cos(th)
    q = math.sqrt(l * l - (r * sn) ** 2)
    V = vc + ap * ((r + l) - (r * cs + q))
    ds = -r * sn - r * r * sn * cs / q
    return V, -ap * ds


def _psi(r, gamma):
    """Isentropic nozzle flow function psi(r), r = p_dn/p_up."""
    if r > 1.0:
        r = 1.0
    if r < 1e-6:
        r = 1e-6
    rcrit = (2.0 / (gamma + 1.0)) ** (gamma / (gamma - 1.0))
    if r <= rcrit:
        return math.sqrt(gamma) * (2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))
    return math.sqrt(2.0 * gamma / (gamma - 1.0) * (r ** (2.0 / gamma) - r ** ((gamma + 1.0) / gamma)))


def _nozzle(p_up, T_up, p_dn, A, gamma, R):
    """Compressible isentropic nozzle flow (kg/s); ``A`` already holds cd."""
    if A <= 0.0 or p_up <= 1.0:
        return 0.0
    return A * p_up / math.sqrt(R * T_up) * _psi(p_dn / p_up, gamma)


def iv_lift_fn(eng, dur=None):
    """Intake cam lift law: the exhaust cam law (:func:`source.cam_lift_fn`)
    evaluated with the intake lobe parameters -- one source of truth for the
    valve kinematics."""
    shim = SimpleNamespace(ev_lift=float(eng.iv_lift),
                           flank_v=float(eng.iv_flank_v),
                           flank_ramp_deg=float(eng.iv_flank_ramp_deg),
                           lift_power=float(eng.iv_lift_power))
    return cam_lift_fn(shim, float(eng.iv_dur if dur is None else dur))


def flap_state(eng, rpm, prev=None):
    """Resonance-flap state: 0 = long runner (closed), 1 = short runner (open).

    Hysteresis: the flap is open at ``rpm >= flap_open_rpm`` (4100 rpm
    [literature], M54 DISA), closed at ``rpm <= flap_close_rpm`` (3750 rpm
    [literature]).  Inside the band the previous state ``prev`` is held; with
    no history (``prev=None``, e.g. a single-point cycle evaluation) the long
    path is selected, which is the state a sweep rising from idle keeps until
    ``flap_open_rpm``.  ``eng.flap`` False always gives the long path.
    """
    if not bool(getattr(eng, "flap", False)):
        return 0
    lo = float(getattr(eng, "flap_close_rpm", FLAP_CLOSE_RPM))
    hi = float(getattr(eng, "flap_open_rpm", FLAP_OPEN_RPM))
    if lo > hi:
        lo, hi = hi, lo
    rpm = float(rpm)
    if rpm >= hi:
        return 1
    if rpm <= lo:
        return 0
    return 1 if prev == 1 else 0


class IntakeTract:
    """Geometry and tables of one cylinder's intake tract at one rpm."""

    def __init__(self, eng, rpm, dth=None, flap_prev=None):
        self.eng = eng
        self.rpm = rpm = float(rpm)
        self.gamma = gamma = float(eng.gamma)
        self.R = R = ph.R_AIR
        self.cv = R / (gamma - 1.0)
        self.cp = gamma * self.cv
        self.omega = rpm * 2.0 * math.pi / 60.0
        self.t_cycle = 120.0 / rpm
        self.phi_ivc = float(getattr(eng, "ivc_deg", 588.0))
        self.dur = float(eng.iv_dur)
        self.phi_iv = self.phi_ivc - self.dur
        fn = iv_lift_fn(eng, self.dur)
        nt = 400
        self.lift = [float(eng.iv_lift) * float(fn(k / nt)) for k in range(nt + 1)]
        self.lift = [max(v, 0.0) for v in self.lift]
        self.ntab = nt
        self.curtain = float(eng.n_iv) * math.pi * float(eng.iv_diam)
        self.port_area = math.pi * float(eng.iv_port_d) ** 2 / 4.0
        self.cd = float(eng.iv_cd)
        self.D_r = float(eng.runner_d)
        self.A_r = math.pi * self.D_r ** 2 / 4.0
        # two-stage runner: long path (flap closed) or short path (flap open)
        self.flap = flap_state(eng, rpm, flap_prev)
        self.L_r = float(eng.runner_len_short) if self.flap else float(eng.runner_len)
        self.A_L = self.A_r / self.L_r
        self.dth = float(getattr(eng, "intake_dth", 2.0) if dth is None else dth)
        self.nstep = max(int(math.ceil(self.dur / self.dth)), 8)
        self.dth = self.dur / self.nstep
        self.itb = bool(getattr(eng, "itb", True))
        self.T_pl0 = float(ph.T_AMB) + PLENUM_HEAT_K
        self.V_runner = self.A_r * self.L_r
        if self.itb:
            # one CV per cylinder: the runner volume, or 1/n_cyl of a shared
            # airbox plenum when ``eng.airbox_l`` > 0 (airbox total volume)
            box = float(getattr(eng, "airbox_l", 0.0))
            ncyl = max(int(getattr(eng, "n_cyl", 1) or 1), 1)
            self.V_cv = box / ncyl if box > 0.0 else self.V_runner
        else:
            self.V_cv = float(eng.plenum_l)
        self.airbox_l = float(getattr(eng, "airbox_l", 0.0))
        # crank-slider constants (inline volume in the substep loop)
        self._ap = math.pi * eng.bore * eng.bore / 4.0
        self._vd = self._ap * eng.stroke
        self._vc = self._vd / (eng.cr - 1.0)
        self._r = eng.stroke / 2.0
        self._l = eng.rod_ratio * eng.stroke
        self._l2 = self._l * self._l
        self._psi_ch = math.sqrt(gamma) * (2.0 / (gamma + 1.0)) ** (
            (gamma + 1.0) / (2.0 * (gamma - 1.0)))
        self._rcrit = (2.0 / (gamma + 1.0)) ** (gamma / (gamma - 1.0))
        self._fill_tab = None

    # -- geometry ----------------------------------------------------------
    def area(self, th):
        u = (th - self.phi_iv) / self.dur
        if u <= 0.0 or u >= 1.0:
            return 0.0
        x = u * self.ntab
        i = int(x)
        if i >= self.ntab:
            i = self.ntab - 1
        L = self.lift[i] + (x - i) * (self.lift[i + 1] - self.lift[i])
        a = self.curtain * L
        if a > self.port_area:
            a = self.port_area
        return a * self.cd

    def mss(self, p_p, T_p, p_c, T_c, A):
        """Signed steady valve flow (kg/s, + into the cylinder): the
        compressible isentropic nozzle, direction set by the pressures."""
        if A <= 1e-14:
            return 0.0
        if p_p >= p_c:
            return _nozzle(p_p, T_p, p_c, A, self.gamma, self.R)
        return -_nozzle(p_c, T_c, p_p, A, self.gamma, self.R)

    def throttle_flow(self, p_p, T_p, A_thr):
        """Signed throttle flow (+ into the plenum)."""
        if A_thr <= 0.0:
            return 0.0
        if ph.P_ATM >= p_p:
            return _nozzle(ph.P_ATM, ph.T_AMB + PLENUM_HEAT_K, p_p, A_thr, self.gamma, self.R)
        return -_nozzle(p_p, T_p, ph.P_ATM, A_thr, self.gamma, self.R)

    def momentum_step(self, mdot, p_p, T_p, p_c, T_c, A_v, dt):
        """Semi-implicit update of the runner column flow over ``dt``.

        Momentum of the column (mass rho A_r L_r, flow mdot):

            d(mdot)/dt = (A_r/L_r) (p_p - p_c) - kappa mdot |mdot| - (A_r/L_r) dp_f
            kappa      = (A_r/L_r) |p_p - p_c| / m_ss^2

        mdot = m_ss is the steady state (the compressible nozzle law); kappa is
        the nozzle's differential resistance (dm/d(dp) = 1/kappa, which for a
        small pressure difference tends to (A_r/L_r) R T / (2 A_v^2 p)).  The
        quadratic resistance is integrated implicitly (closed form), which is
        stable when the column is stiff (valve nearly shut) and reduces to the
        quasi-steady nozzle law in that limit.  Wall friction is explicit.
        """
        if A_v <= 1e-14:
            return 0.0
        m_ss = self.mss(p_p, T_p, p_c, T_c, A_v)
        dP = p_p - p_c
        s = 1.0 if dP >= 0.0 else -1.0
        amss = abs(m_ss)
        kap = self.A_L * abs(dP) / max(amss * amss, 1e-30)
        rho = max(p_p, 1.0) / (self.R * max(T_p, T_MIN_K))
        dP_f = F_D_PIPE * self.L_r * mdot * abs(mdot) / (
            2.0 * self.D_r * rho * self.A_r * self.A_r)
        q = s * mdot + dt * s * self.A_L * (dP - dP_f)
        if q >= 0.0:
            u = 2.0 * q / (1.0 + math.sqrt(1.0 + 4.0 * dt * kap * q))
        else:
            u = 2.0 * q / (1.0 + math.sqrt(1.0 - 4.0 * dt * kap * q))
        return s * u


# ---------------------------------------------------------------------------
# the intake event
# ---------------------------------------------------------------------------
def intake_event(g: IntakeTract, p_p0, T_p0, m_res, T_ivo, A_thr, V_cv,
                 sub_mult=1.0, trace=False, hold_p=False):
    """Integrate [IVO, IVC] of one cylinder with the lumped intake tract.

    States: cylinder (ma, mb, T), plenum CV (mp_a, mp_b, T_p) and the runner
    column flow ``mdot`` (+ into the cylinder).  Cylinder and plenum CV are
    advanced with RK2 (midpoint) using the column flux of the substep; the
    column flux is advanced with the semi-implicit momentum step of
    :meth:`IntakeTract.momentum_step`.  Energy: ideal-gas cv T internal energy,
    enthalpy fluxes upwinded, piston work -p dV/dt; the kinetic energy of the
    column is not carried in the energy equation (it is the momentum state).
    """
    R = g.R
    cv = g.cv
    cp = g.cp
    omega = g.omega
    T_amb = ph.T_AMB + PLENUM_HEAT_K
    h_amb = cp * T_amb
    ap, vc, r_c, l_c, l2 = g._ap, g._vc, g._r, g._l, g._l2
    A_L = g.A_L
    p_cv0 = max(p_p0, 1.0)

    ma = 0.0
    mb = float(m_res)
    T = float(T_ivo)
    T_p = float(T_p0)
    m_p = max(p_p0, 1.0) * V_cv / (R * T_p)
    mp_a = m_p
    mp_b = 0.0
    mdot = 0.0

    dm_thr = 0.0
    dm_val = 0.0
    dU_thr = 0.0
    dU_val = 0.0
    acc_t = 0.0
    p_p_min = p_cv0
    p_p_max = p_cv0
    rec = [] if trace else None

    n = g.nstep
    dth_i = g.dth
    dt_i = dth_i * DEG / omega

    for k in range(n):
        th = g.phi_iv + k * dth_i
        th_end = th + dth_i
        A_k = max(g.area(th), g.area(th_end), g.area(th + 0.5 * dth_i))

        # ---- substep count ------------------------------------------------
        thr = 0.5 * (th + th_end) * DEG
        sn = math.sin(thr)
        cs = math.cos(thr)
        V_m = vc + ap * ((r_c + l_c) - (r_c * cs + math.sqrt(l2 - (r_c * sn) ** 2)))
        m = ma + mb
        p_c = m * R * T / V_m
        w_ac2 = A_L * g.gamma * (max(p_c, 1.0) / V_m + p_cv0 / V_cv)
        w_ac = math.sqrt(w_ac2) if w_ac2 > 1e-6 else 1e-3
        m_ss = g.mss(p_cv0, T_p, p_c, T, A_k)
        rho = p_cv0 / (R * T_p)
        w_f = A_L * 4.0 * F_D_PIPE * g.L_r * max(abs(mdot), abs(m_ss)) / (
            2.0 * g.D_r * rho * g.A_r * g.A_r)
        nsub = int(math.ceil(dt_i * max(w_ac + w_f, 1.0) / (ETA_INTAKE_CFL * max(sub_mult, 1e-3))))
        if nsub < 1:
            nsub = 1
        elif nsub > NSUB_MAX:
            nsub = NSUB_MAX
        h = dth_i / nsub
        dt = h * DEG / omega
        hdt = 0.5 * dt

        for _ in range(nsub):
            thr = th * DEG
            sn = math.sin(thr)
            cs = math.cos(thr)
            q_ = math.sqrt(l2 - (r_c * sn) ** 2)
            V = vc + ap * ((r_c + l_c) - (r_c * cs + q_))
            dV = ap * (r_c * sn + r_c * r_c * sn * cs / q_)
            m = ma + mb
            if m < 1e-12:          # empty cylinder (residual seed 0)
                m = 1e-12
            p_c = m * R * T / V
            m_p = mp_a + mp_b
            if m_p < 1e-12:
                m_p = 1e-12
            p_p = m_p * R * T_p / V_cv
            A_v = g.area(th)
            # 1. column flow at the end of the substep (semi-implicit)
            mdot_new = g.momentum_step(mdot, p_p, T_p, p_c, T, A_v, dt)
            flux = 0.5 * (mdot + mdot_new)
            p_pu = p_cv0 if hold_p else p_p
            m_thr = g.throttle_flow(p_pu, T_p, A_thr)
            h_t = h_amb if m_thr >= 0.0 else cp * T_p

            # 2. RK2 (midpoint) on cylinder + plenum with the fixed flux -----
            if flux >= 0.0:
                h_up = cp * T_p
                xa = mp_a / m_p
                xb = mp_b / m_p
                h_v = h_up
                xca, xcb = xa, xb
            else:
                h_up = cp * T
                xa = ma / m
                xb = mb / m
                h_v = h_up
                xca, xcb = xa, xb
            dm_p = m_thr - flux
            dma = flux * xa
            dmb = flux * xb
            dT = (-p_c * dV * omega + (h_up - cv * T) * flux) / (m * cv)
            dTp = (h_t * m_thr - h_v * flux - cv * T_p * dm_p) / (m_p * cv)
            if flux >= 0.0:
                dpa = m_thr - flux * xca
                dpb = -flux * xcb
            else:
                dpa = m_thr - flux * xca
                dpb = -flux * xcb

            ma1 = ma + hdt * dma
            mb1 = mb + hdt * dmb
            T1 = T + hdt * dT
            if T1 < T_MIN_K:
                T1 = T_MIN_K
            pa1 = mp_a + hdt * dpa
            pb1 = mp_b + hdt * dpb
            Tp1 = T_p + hdt * dTp
            if Tp1 < T_MIN_K:
                Tp1 = T_MIN_K

            # stage 2 at the midpoint volume
            thr2 = (th + 0.5 * h) * DEG
            sn2 = math.sin(thr2)
            cs2 = math.cos(thr2)
            q_2 = math.sqrt(l2 - (r_c * sn2) ** 2)
            Vm = vc + ap * ((r_c + l_c) - (r_c * cs2 + q_2))
            dVm = ap * (r_c * sn2 + r_c * r_c * sn2 * cs2 / q_2)
            m1 = max(ma1 + mb1, 1e-12)
            p_c1 = m1 * R * T1 / Vm
            mp1 = max(pa1 + pb1, 1e-12)
            if flux >= 0.0:
                h_up1 = cp * Tp1
                h_v1 = h_up1
                xa1 = pa1 / mp1
                xb1 = pb1 / mp1
            else:
                h_up1 = cp * T1
                h_v1 = h_up1
                xa1 = ma1 / m1
                xb1 = mb1 / m1
            dm_p1 = m_thr - flux
            dT_1 = (-p_c1 * dVm * omega + (h_up1 - cv * T1) * flux) / (m1 * cv)
            dTp_1 = (h_t * m_thr - h_v1 * flux - cv * Tp1 * dm_p1) / (mp1 * cv)
            dpa1 = m_thr - flux * xa1
            dpb1 = -flux * xb1

            ma += dt * flux * xa1
            mb += dt * flux * xb1
            T += dt * dT_1
            if T < T_MIN_K:
                T = T_MIN_K
            mp_a += dt * dpa1
            mp_b += dt * dpb1
            T_p += dt * dTp_1
            if T_p < T_MIN_K:
                T_p = T_MIN_K
            mdot = mdot_new
            dm_thr += dt * m_thr
            dm_val += dt * flux
            dU_thr += dt * h_t * m_thr
            dU_val += dt * h_v * flux
            acc_t += dt
            th += h
            if not hold_p:
                pp_now = (mp_a + mp_b) * R * T_p / V_cv
                if pp_now < p_p_min:
                    p_p_min = pp_now
                if pp_now > p_p_max:
                    p_p_max = pp_now
            if trace:
                Vt, _ = _vol_dvol(g.eng, th)
                rec.append((th, mdot, ma + mb, ma, mb, T, mp_a + mp_b, T_p,
                            (ma + mb) * R * T / Vt,
                            (mp_a + mp_b) * R * T_p / V_cv, g.area(th)))
            if hold_p:
                m_h = p_p0 * V_cv / (R * T_p0)
                mp_a, mp_b, T_p = m_h, 0.0, T_p0
                p_p_min = p_p0
                p_p_max = p_p0

    V_ivc, _ = _vol_dvol(g.eng, g.phi_ivc)
    m_c = ma + mb
    m_pend = mp_a + mp_b
    out = {
        "m_air": ma, "m_burned": mb, "m_tot": m_c, "T_ivc": T,
        "p_ivc": m_c * R * T / V_ivc, "V_ivc": V_ivc,
        "mdot_end": mdot,
        "p_pl": m_pend * R * T_p / V_cv, "T_pl": T_p, "m_pl": m_pend,
        "p_pl_min": p_p_min, "p_pl_max": p_p_max,
        "p_pl0": p_p0, "T_pl0": T_p0, "m_pl0": p_p0 * V_cv / (R * T_p0),
        "dm_thr": dm_thr, "dm_val": dm_val, "dU_thr": dU_thr, "dU_val": dU_val,
        "t": acc_t, "V_cv": V_cv, "A_thr": A_thr,
    }
    if trace:
        out["trace"] = np.array(rec)
    return out


# ---------------------------------------------------------------------------
# plenum balance
# ---------------------------------------------------------------------------
def _supply(g: IntakeTract, p, T_p, A_thr, n_drain):
    """Throttle mass supplied to one plenum CV over one 720 deg cycle."""
    return g.throttle_flow(p, T_p, A_thr) * g.t_cycle * n_drain


def solve_plenum(g: IntakeTract, A_thr, V_cv, m_res, T_ivo, n_drain=1.0,
                 p_guess=None, sub_mult=1.0, hold_p=True, tol=1e-4,
                 tol_p=2e-4, maxit=SECANT_MAX, trace=False):
    """Cycle-mean plenum pressure of the lumped tract.

    Solves ``mdot_thr(P) * t_cycle = n_drain * m_air(P)`` for the plenum
    pressure at IVO; ``n_drain`` is the number of intake events one CV feeds
    per cycle (1 for an ITB runner, n_cyl for a shared plenum).  F(P) is
    strictly decreasing (the supply is choked below P_ATM*rcrit and falls to 0
    at P_ATM, the demand rises with P), so [P_MIN_PA, P_ATM] brackets the
    root; Illinois steps on log(P).  ``p_guess`` (typically the static
    speed-density manifold pressure) narrows the bracket first.
    """
    T_p0 = g.T_pl0
    hi = ph.P_ATM

    def ev_at(p, tr=False):
        return intake_event(g, p, T_p0, m_res, T_ivo, A_thr, V_cv,
                            sub_mult=sub_mult, hold_p=hold_p, trace=tr)

    def F(p):
        return _supply(g, p, T_p0, A_thr, n_drain) - n_drain * ev_at(p)["m_air"]

    lo = P_MIN_PA
    # F(lo) > 0 and F(hi) <= 0 by construction of the throttle law.
    flo = max(_supply(g, lo, T_p0, A_thr, n_drain), 1e-15)
    fhi = -n_drain * ev_at(hi)["m_air"] - 1e-15
    n_eval = 1
    p = None
    if p_guess is not None and lo < p_guess < hi:
        p = float(p_guess)
        f0 = F(p)
        n_eval += 1
        if f0 > 0.0:
            lo, flo = p, f0
        else:
            hi, fhi = p, f0
    if p is None:
        p = math.sqrt(lo * hi)
    n_it = 0
    f = 0.0
    for n_it in range(1, maxit + 1):
        f = F(p)
        n_eval += 1
        if abs(f) <= tol * max(abs(flo), 1e-12) or (hi - lo) <= tol_p * p:
            break
        if f > 0.0:
            lo, flo = p, f
            fhi *= 0.5
        else:
            hi, fhi = p, f
            flo *= 0.5
        den = flo - fhi
        if abs(den) < 1e-30:
            p = math.sqrt(lo * hi)
        else:
            p = math.exp(math.log(lo) + (math.log(hi) - math.log(lo)) * flo / den)
            if not (lo < p < hi):
                p = math.sqrt(lo * hi)
    ev = ev_at(p, tr=trace)
    out = {"p_pl": p, "x_man": p / ph.P_ATM, "n_it": n_it, "n_eval": n_eval,
           "ok": True, "res": f}
    out.update({k: v for k, v in ev.items() if k != "trace"})
    if trace:
        out["trace"] = ev["trace"]
    return out


def _fill_table(g: IntakeTract, n=600):
    """Quadrature table for the throttle refill of the closed-valve phase.

    With x = p/P_ATM and s = sqrt(1-x) the unchoked throttle fill time from x
    to 1 is  G(s)/K,  G(s) = int_0^s 2 s' / psi(1 - s'^2) ds',  K = A sqrt(R T)/V.
    """
    if g._fill_tab is not None:
        return g._fill_tab
    s_max = math.sqrt(max(1.0 - g._rcrit, 0.0))
    s_tab = np.linspace(0.0, s_max, n + 1)
    G = np.zeros(n + 1)
    prev = 0.0
    for i in range(1, n + 1):
        s = s_tab[i]
        val = 2.0 * s / _psi(1.0 - s * s, g.gamma)
        G[i] = G[i - 1] + 0.5 * (val + prev) * (s_tab[i] - s_tab[i - 1])
        prev = val
    g._fill_tab = (s_tab, G)
    return g._fill_tab


def fill_after(g: IntakeTract, p_end, T, A_thr, t_closed):
    """Plenum pressure after ``t_closed`` s of throttle-only inflow.

    Isothermal closed-phase model [estimated]: the CV is at rest at
    temperature ``T`` and refills through the throttle nozzle from ambient; the
    choked part is linear in time, the unchoked part is the analytic integral
    of dt = dx/(K psi(x)) tabulated in :func:`_fill_table`.  Non-stiff and
    exact for the isothermal CV, so the cycle map cannot blow up.
    """
    if t_closed <= 0.0 or A_thr <= 0.0:
        return p_end
    K = A_thr * math.sqrt(g.R * max(T, T_MIN_K)) / g.V_cv
    x = p_end / ph.P_ATM
    if x >= 1.0:
        return ph.P_ATM
    if x < g._rcrit:
        dt_ch = (g._rcrit - x) / (K * g._psi_ch)
        if t_closed >= dt_ch:
            t_closed -= dt_ch
            x = g._rcrit
        else:
            return (x + t_closed * K * g._psi_ch) * ph.P_ATM
    s_tab, G = _fill_table(g)
    s = math.sqrt(max(1.0 - x, 0.0))
    G_end = float(np.interp(s, s_tab, G))
    dG = K * t_closed
    if dG >= G_end:
        return ph.P_ATM
    s_new = float(np.interp(G_end - dG, G, s_tab))
    return (1.0 - s_new * s_new) * ph.P_ATM


def periodic(g: IntakeTract, A_thr, V_cv, m_res, T_ivo, n_drain=1.0,
             p0=None, n_iter=14, sub_mult=1.0, tol=1e-3, trace=False):
    """Periodic plenum state with the *dynamic* CV.

    One pass of the cycle map: the intake event empties the CV (hold_p=False),
    then the closed-valve part of the cycle refills it through the throttle
    (:func:`fill_after`).  Fixed point of ``p -> fill(p_end(p))`` by
    substitution with Aitken delta^2 acceleration; returns the last event dict
    plus the IVO pressure, the within-event dip (the intake suction pulse) and
    the cycle history.  ``t_closed`` is the part of the 720 deg cycle outside
    the intake event.
    """
    T0 = g.T_pl0
    if p0 is None:
        p0 = solve_plenum(g, A_thr, V_cv, m_res, T_ivo, n_drain=n_drain,
                          sub_mult=sub_mult, hold_p=True)["p_pl"]
    p0 = max(float(p0), P_MIN_PA)
    t_closed = max(g.t_cycle - g.dur / 720.0 * g.t_cycle, 0.0)
    hist = []
    ev = None
    prev_d = None
    for it in range(int(n_iter)):
        ev = intake_event(g, p0, T0, m_res, T_ivo, A_thr, V_cv,
                          sub_mult=sub_mult, hold_p=False, trace=trace)
        p_new = fill_after(g, ev["p_pl"], ev["T_pl"], A_thr, t_closed)
        hist.append(p_new)
        rel = abs(p_new - p0) / max(p0, 1.0)
        d = p_new - p0
        if rel < tol and it >= 1:
            p0 = p_new
            break
        if prev_d is not None and abs(d - prev_d) > 1e-12 and it >= 1:
            acc = p_new - d * d / (d - prev_d)
            if P_MIN_PA < acc < ph.P_ATM and abs(acc - p_new) < 4.0 * abs(d) + 1.0:
                p_new = acc
        prev_d = d
        p0 = p_new
    ev["p_pl_ivo_hist"] = hist
    ev["p_pl_ivo"] = p0
    ev["x_man"] = p0 / ph.P_ATM
    ev["n_periodic"] = len(hist)
    return ev


def lift_off(g: IntakeTract, A_thr, m_res, T_ivo, p_start=None, n_cycles=8,
             n_drain=1.0, sub_mult=1.0, trace=False):
    """Cycle-by-cycle plenum decay after the throttle snaps shut.

    Starts from the WOT plenum state ``p_start`` (default: the balance at the
    same A_thr) and steps the CV cycle map with the throttle area the power
    plant actually has after the snap (``A_thr``, e.g. the idle bypass area,
    which is what the load law gives at load 0).  Returns the IVO pressure
    history (Pa) and the deepest point of the suction pulse of the first
    cycles.
    """
    T0 = g.T_pl0
    if p_start is None:
        p_start = solve_plenum(g, g.eng_thr_area if hasattr(g, "eng_thr_area") else A_thr,
                               g.V_cv, m_res, T_ivo, n_drain=n_drain,
                               sub_mult=sub_mult)["p_pl"]
    t_closed = max(g.t_cycle - g.dur / 720.0 * g.t_cycle, 0.0)
    p = float(p_start)
    hist = []
    pmin = p
    ev = None
    for _ in range(int(n_cycles)):
        ev = intake_event(g, p, T0, m_res, T_ivo, A_thr, g.V_cv,
                          sub_mult=sub_mult, hold_p=False, trace=trace)
        pmin = min(pmin, ev["p_pl_min"])
        p = fill_after(g, ev["p_pl"], ev["T_pl"], A_thr, t_closed)
        hist.append(p)
    out = dict(ev or {})
    out["p_hist"] = hist
    out["p_min"] = pmin
    out["p_last"] = p
    out["n_cycles"] = len(hist)
    return out

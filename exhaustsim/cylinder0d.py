"""0-D finite cylinder chamber with bidirectional isentropic valve flow.

EngineLab Upgrade 1, first slice.  Replaces the placeholder EVO state
``p_evo = m0 R T_evo / V(phi_o)`` of :mod:`exhaustsim.source` by a full 720 deg
single-zone cycle of one cylinder:

    IVC (fresh charge + residual gas carried over)
      -> isentropic compression
      -> Wiebe combustion heat release
      -> expansion to EVO
      -> exhaust valve event: bidirectional compressible isentropic nozzle flow
         (subcritical + choked) between cylinder and port
      -> EVC -> IVC: isentropic closed recompression, residual carried into the
         next cycle (fixed point on the residual state)

Coupling: ONE-WAY.  The port sits at the mean port state of the operating point
(``p_port = P_ATM + p_back*load``, ``T_port`` = mass-flow-weighted temperature
of the gas that left the cylinder), never at a live network pressure; the
network solver architecture is untouched.  ``p_evo``, the blowdown / pumping /
reversion shape of the pulse, the port temperature and the residual fraction all
emerge from the cylinder state.

Energy: constant-gamma ideal gas, one ``cv`` for all species, ``u = cv T``,
``h = cp T``, ``p = m R T / V``.  Species are tracked as three masses (air,
fuel, burned products); combustion converts fuel + air (at the charge
``fuel_ratio``) into burned products so total mass is conserved exactly.

Constants, tagged:

  [measured]   prescribed by the preset / measured engine data
  [estimated]  derived or chosen here, not measured
  [literature] standard IC-engine value (Heywood, Internal Combustion Engine
               Fundamentals, 1988; Woschni, SAE 670931, 1967)
  [fitted]     calibrated to a named measured anchor

Deviations from the v2 guide worth knowing:

  * the induced fresh charge per cycle is the preset's measured volumetric-
    efficiency map (``m_fresh``), and the residual is added *on top* of it
    (``m_trap = m_fresh + m_res``) so the exhaust mass flow stays anchored to
    the measured flow.  A real intake would let residual displace fresh charge;
    a fully coupled intake can only make p_ivc lower, never higher.
  * ``p_ivc`` is therefore an output, not an input: it comes out ~1.26 bar at
    WOT (measured manifold ~1.0 bar) and ~0.35 bar at idle (measured ~0.35).
  * no heat transfer by default (``woschni=True`` adds the [literature] Woschni
    wall term); ``ETA_COMB`` lumps the missing dissociation and wall loss.
"""
from __future__ import annotations

import math

import numpy as np

from . import physics as ph
from .source import cam_lift_fn_array

# ---------------------------------------------------------------------------
# model constants
# ---------------------------------------------------------------------------
LHV_J_PER_KG = 43.0e6     # gasoline lower heating value [literature]
BURN_A = 5.0              # Wiebe form factor a [literature]
BURN_M = 2.0              # Wiebe exponent m [literature]
BURN_DUR_DEG = 55.0       # Wiebe 10-90 % burn duration, crank deg [literature]
SOC_DEG = 0.0             # start of combustion, deg ATDC firing [estimated]
THETA_IVC_DEG = 588.0     # intake valve closure (48 deg ABDC) [literature]
T_WALL_K = 500.0          # mean chamber wall temperature, K [literature]
WOSCHNI_C = 3.26          # Woschni coefficient ((m/s)^-0.8) [literature]
WOSCHNI_SPEED_K = 2.28    # gas-exchange velocity factor C1 [literature]
ETA_COMB = 0.38           # effective combustion efficiency [fitted]: reproduces
#                           the preset's measured T_evo_wot = 1150 K at 6000 rpm
#                           WOT (see docs/research/enginelab_upgrade1_notes.md)
ETA_CFL = 0.04            # substep limit dt <= ETA_CFL * tau, tau = V/(a A_eff)
#                           (0.12 left a 0.8 % residual-gas drift at idle; 0.04 is
#                           grid-independent between dphi 0.25 and 0.02)
NSUB_MAX = 400            # cap on substeps per output interval
N_CYCLE_MAX = 14          # residual-gas fixed-point iterations
RES_TOL = 2e-4            # residual convergence tolerance (fraction of m_fresh)
N_COMPRESS_DEG = 2.0      # closed-phase RK2 step, crank deg [estimated]
N_EXPAND = 80             # steps TDC -> EVO (fractional grid) [estimated]
N_LIFT_TAB = 801          # lift table resolution (u = 0..1)


# ---------------------------------------------------------------------------
# helpers (scalar, math-based: fast enough for a full converged cycle)
# ---------------------------------------------------------------------------
def _vd(eng):
    return math.pi * eng.bore ** 2 / 4.0 * eng.stroke


def cyl_vol(eng, theta_deg):
    """Cylinder volume (m^3) at crank angle theta (deg, 0 = TDC firing)."""
    ap = math.pi * eng.bore * eng.bore / 4.0
    vd = ap * eng.stroke
    vc = vd / (eng.cr - 1.0)
    r = eng.stroke / 2.0
    l = eng.rod_ratio * eng.stroke
    th = np.radians(np.mod(theta_deg, 360.0))
    s = r * np.cos(th) + np.sqrt(l * l - (r * np.sin(th)) ** 2)
    return vc + ap * ((r + l) - s)


def _ve_of(eng, rpm):
    r = np.array([p[0] for p in eng.ve_curve], float)
    v = np.array([p[1] for p in eng.ve_curve], float)
    return np.interp(rpm, r, v)


def valve_event(eng, rpm, load):
    """(phi_o, phi_c, dur) exhaust valve event, deg crank (0 = TDC firing).

    One-way blend of the Dual-VANOS schedule with load; ``phi`` is absolute
    crank angle, the same origin as :func:`cyl_vol`.
    """
    rpm = np.asarray(rpm, float)
    load = np.asarray(load, float)
    if eng.vanos_center and eng.dur_seat > 0:
        r = np.array([q[0] for q in eng.vanos_center], float)
        cc = np.array([q[1] for q in eng.vanos_center], float)
        centre = np.interp(rpm, r, cc)
        c0 = float(cc[0])
        rpm_blend = 0.85 * np.clip((rpm - 1200.0) / 3300.0, 0.0, 1.0)
        f_v = np.minimum(np.maximum(load * 1.25, rpm_blend), 1.0)
        centre = c0 + (centre - c0) * f_v
        return 360.0 - centre - 0.5 * eng.dur_seat, \
            360.0 - centre + 0.5 * eng.dur_seat, float(eng.dur_seat)
    phi_o = np.full(np.shape(rpm), 180.0 - eng.evo_btdc)
    phi_c = np.full(np.shape(rpm), 360.0 + eng.evc_atdc)
    return phi_o, phi_c, float(np.ravel(phi_c)[0] - np.ravel(phi_o)[0])


def critical_ratio(gamma):
    """Critical (choking) pressure ratio p_dn/p_up [analytic]."""
    return (2.0 / (gamma + 1.0)) ** (gamma / (gamma - 1.0))


def orifice_mdot(p_up, T_up, p_dn, area, gamma):
    """Isentropic nozzle mass flow (kg/s); ``area`` already holds cd.

    Choked above the critical ratio ``rcrit = (2/(g+1))^(g/(g-1))``, subcritical
    below it; both branches meet at r = rcrit with the same value.
    """
    p_up = np.maximum(p_up, 1.0)
    r = np.clip(p_dn / p_up, 1e-6, 1.0)
    rcrit = critical_ratio(gamma)
    psi_ch = math.sqrt(gamma) * (2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))
    psi_un = np.sqrt(2.0 * gamma / (gamma - 1.0) * (r ** (2.0 / gamma) - r ** ((gamma + 1.0) / gamma)))
    psi = np.where(r <= rcrit, psi_ch, psi_un)
    return area * p_up / np.sqrt(ph.R_AIR * T_up) * psi


def wiebe_xb(theta, soc=SOC_DEG, dur=BURN_DUR_DEG, a=BURN_A, m=BURN_M):
    """Cumulative Wiebe burned fraction x_b(theta) in 0..1."""
    z = np.maximum((theta - soc) / dur, 0.0)
    return np.where(z <= 0.0, 0.0, 1.0 - np.exp(-a * z ** (m + 1.0)))


def wiebe_dxb_dtheta(theta, soc=SOC_DEG, dur=BURN_DUR_DEG, a=BURN_A, m=BURN_M):
    """d(x_b)/d(theta) per crank degree."""
    z = max((theta - soc) / dur, 0.0)
    if z <= 0.0:
        return 0.0
    return a * (m + 1.0) * z ** m / dur * math.exp(-a * z ** (m + 1.0))


def woschni_h(p_pa, T, w, bore):
    """Woschni convective coefficient (W/m^2/K) [literature]."""
    return WOSCHNI_C * bore ** -0.2 * (max(p_pa, 1.0) / 1e3) ** 0.8 \
        * max(T, 50.0) ** -0.55 * w ** 0.8


# ---------------------------------------------------------------------------
# one 720 deg cycle of one operating point
# ---------------------------------------------------------------------------
def _cycle_one(eng, rpm, load, dphi=None, woschni=False, n_cycle=N_CYCLE_MAX,
               tol=RES_TOL, res_seed=None, return_hist=False):
    gamma = float(eng.gamma)
    R = ph.R_AIR
    cv = R / (gamma - 1.0)
    cp = gamma * cv
    rpm = max(float(rpm), 100.0)
    load = float(load)
    omega = rpm * 2.0 * math.pi / 60.0

    ap = math.pi * eng.bore ** 2 / 4.0
    vd = ap * eng.stroke
    vc = vd / (eng.cr - 1.0)
    r_c = eng.stroke / 2.0
    l_c = eng.rod_ratio * eng.stroke
    l2 = l_c * l_c

    ve = float(_ve_of(eng, rpm))
    p_port = ph.P_ATM + eng.p_back_bar * 1e5 * load
    fl = min(max(load, 0.0), 1.0)
    f_load = eng.idle_load_floor + (1.0 - eng.idle_load_floor) * fl ** 0.85
    m_fresh = f_load * ve * float(ph.density(ph.P_ATM, eng.T_intake)) * vd * eng.fuel_ratio
    fr = float(eng.fuel_ratio)
    da_per_fuel = 1.0 / (fr - 1.0)

    phi_o = float(np.ravel(valve_event(eng, rpm, load)[0])[0])
    phi_c = float(np.ravel(valve_event(eng, rpm, load)[1])[0])
    dur = float(np.ravel(valve_event(eng, rpm, load)[2])[0])
    dphi = float(eng.dphi if dphi is None else dphi)
    n_ev = int(math.ceil(dur / dphi)) + 1
    dphi_e = dur / (n_ev - 1)

    # lift / effective flow area table over u = (theta-phi_o)/dur
    lift_fn = cam_lift_fn_array(eng, dur)
    u_tab = np.linspace(0.0, 1.0, N_LIFT_TAB)
    lift_tab = list(eng.ev_lift * lift_fn(u_tab))
    curtain = eng.n_ev * math.pi * eng.ev_diam
    port_area = math.pi * eng.ev_port_d ** 2 / 4.0
    cd = float(eng.cd)
    NT1 = N_LIFT_TAB - 1

    def area_at(th):
        u = (th - phi_o) / dur
        if u <= 0.0 or u >= 1.0:
            return 0.0
        x = u * NT1
        i = int(x)
        if i >= NT1:
            i = NT1 - 1
        L = lift_tab[i] + (x - i) * (lift_tab[i + 1] - lift_tab[i])
        a = curtain * L
        if a > port_area:
            a = port_area
        return a * cd

    def vol_dvol(th_deg):
        th = math.radians(th_deg % 360.0)
        sn = math.sin(th)
        cs = math.cos(th)
        q = math.sqrt(l2 - (r_c * sn) ** 2)
        V = vc + ap * ((r_c + l_c) - (r_c * cs + q))
        ds = -r_c * sn - r_c * r_c * sn * cs / q
        return V, -ap * ds

    V_ivc, _ = vol_dvol(THETA_IVC_DEG)
    V_evc, _ = vol_dvol(phi_c)
    rcrit = critical_ratio(gamma)
    psi_ch = math.sqrt(gamma) * (2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))
    g_exp = (gamma - 1.0) / gamma
    w_gas = WOSCHNI_SPEED_K * 2.0 * eng.stroke * rpm / 60.0
    bore = eng.bore

    def noz(p_up, T_up, p_dn, A):
        r = p_dn / p_up
        if r < 1e-6:
            r = 1e-6
        elif r > 1.0:
            r = 1.0
        if r <= rcrit:
            psi = psi_ch
        else:
            psi = math.sqrt(2.0 * gamma / (gamma - 1.0)
                            * (r ** (2.0 / gamma) - r ** ((gamma + 1.0) / gamma)))
        return A * p_up / math.sqrt(R * T_up) * psi

    nA = max(int(math.ceil((720.0 - THETA_IVC_DEG) / N_COMPRESS_DEG)), 8)
    dA = (720.0 - THETA_IVC_DEG) / nA
    s_grid = [k / N_EXPAND for k in range(N_EXPAND + 1)]

    m_res = 0.0 if res_seed is None else float(res_seed[0])
    T_res = float(eng.T_intake) if res_seed is None else float(res_seed[1])
    hist = []
    n_iter = 0
    T_port = float(eng.T_intake)
    w_ev = dphi_e

    for it in range(int(n_cycle)):
        n_iter = it + 1
        m_trap = m_fresh + m_res
        ma = m_fresh / fr
        mf = m_fresh * (1.0 - 1.0 / fr)
        mb = m_res
        T = (m_fresh * eng.T_intake + m_res * T_res) / m_trap
        T_ivc = T

        # ---- closed: IVC -> TDC ------------------------------------------
        th = THETA_IVC_DEG
        for _ in range(nA):
            th_m = th + 0.5 * dA
            dt = math.radians(dA) / omega
            # stage 1 (no heat release)
            m = ma + mf + mb
            V, dV = vol_dvol(th)
            dU = -(m * R * T / V) * dV * omega
            if woschni:
                aw = 2.0 * ap + math.pi * bore * max((V - vc) / ap, 0.0)
                dU += woschni_h(m * R * T / V, T, w_gas, bore) * aw * (T_WALL_K - T)
            k1T = dU / (m * cv)
            T1 = T + 0.5 * dt * k1T
            # stage 2 (state at the midpoint; no species change yet)
            V, dV = vol_dvol(th_m)
            dU = -(m * R * T1 / V) * dV * omega
            if woschni:
                aw = 2.0 * ap + math.pi * bore * max((V - vc) / ap, 0.0)
                dU += woschni_h(m * R * T1 / V, T1, w_gas, bore) * aw * (T_WALL_K - T1)
            T = max(T + dt * dU / (m * cv), 80.0)
            th += dA

        # ---- closed: TDC -> EVO (combustion + expansion) ------------------
        mf_soc = mf
        q_tot = mf_soc * LHV_J_PER_KG * ETA_COMB
        fac = math.degrees(omega)
        th = 0.0
        for k in range(N_EXPAND):
            th_n = s_grid[k + 1] * phi_o
            dth = th_n - th
            dt = math.radians(dth) / omega
            th_m = 0.5 * (th + th_n)
            # stage 1
            m = ma + mf + mb
            V, dV = vol_dvol(th)
            p = m * R * T / V
            qr = wiebe_dxb_dtheta(th) * fac
            dU = -p * dV * omega + q_tot * qr
            if woschni:
                aw = 2.0 * ap + math.pi * bore * max((V - vc) / ap, 0.0)
                dU += woschni_h(p, T, w_gas, bore) * aw * (T_WALL_K - T)
            s_b = mf_soc * qr
            dma1 = -s_b * da_per_fuel
            dmf1 = -s_b
            dmb1 = s_b + s_b * da_per_fuel
            dT1 = (dU - cv * T * (dma1 + dmf1 + dmb1)) / (m * cv)
            # stage 2 at the midpoint
            ma_m = ma + 0.5 * dt * dma1
            mf_m = mf + 0.5 * dt * dmf1
            mb_m = mb + 0.5 * dt * dmb1
            T_m = max(T + 0.5 * dt * dT1, 80.0)
            m_m = ma_m + mf_m + mb_m
            V, dV = vol_dvol(th_m)
            p = m_m * R * T_m / V
            qr = wiebe_dxb_dtheta(th_m) * fac
            dU = -p * dV * omega + q_tot * qr
            if woschni:
                aw = 2.0 * ap + math.pi * bore * max((V - vc) / ap, 0.0)
                dU += woschni_h(p, T_m, w_gas, bore) * aw * (T_WALL_K - T_m)
            s_b = mf_soc * qr
            dma2 = -s_b * da_per_fuel
            dmf2 = -s_b
            dmb2 = s_b + s_b * da_per_fuel
            dT2 = (dU - cv * T_m * (dma2 + dmf2 + dmb2)) / (m_m * cv)
            ma += dt * dma2
            mf += dt * dmf2
            mb += dt * dmb2
            T = max(T + dt * dT2, 80.0)
            th = th_n

        m_evo = ma + mf + mb
        T_evo = T
        V_evo, _ = vol_dvol(phi_o)
        p_evo = m_evo * R * T_evo / V_evo
        fax = ma / m_evo
        ffx = mf / m_evo
        fbx = mb / m_evo

        # ---- exhaust valve event (bidirectional nozzle) -------------------
        mdot = [0.0] * n_ev
        mdot_out = [0.0] * n_ev
        mdot_in = [0.0] * n_ev
        T_cyl_o = [T] * n_ev
        p_cyl_o = [p_evo] * n_ev
        th = phi_o
        w_out_sum = 0.0
        T_port_sum = 0.0
        a_snd = math.sqrt(gamma * R * max(T, 200.0))

        for k in range(n_ev - 1):
            th_end = phi_o + (k + 1) * dphi_e
            A_k = max(area_at(th), area_at(th_end))
            if A_k > 1e-12:
                V_k, _ = vol_dvol(0.5 * (th + th_end))
                tau = V_k / (a_snd * A_k)
                nsub = int(math.ceil((math.radians(th_end - th) / omega) / (ETA_CFL * tau)))
                if nsub < 1:
                    nsub = 1
                elif nsub > NSUB_MAX:
                    nsub = NSUB_MAX
            else:
                nsub = 1
            dth = (th_end - th) / nsub
            dt = math.radians(dth) / omega
            acc_o = 0.0
            acc_i = 0.0
            acc_t = 0.0
            acc_mt = 0.0

            for _ in range(nsub):
                # stage 1
                m = ma + mf + mb
                V, dV = vol_dvol(th)
                p = m * R * T / V
                ma0, mf0, mb0, T0, p0 = ma, mf, mb, T, p
                A = area_at(th)
                if p > p_port:
                    md_o = noz(p, T, p_port, A) if A > 0.0 else 0.0
                    md_i = 0.0
                else:
                    md_o = 0.0
                    md_i = noz(p_port, T_port, p, A) if A > 0.0 else 0.0
                dU = -p * dV * omega + md_i * cp * T_port - md_o * cp * T
                r1 = -md_o / m
                a1 = md_i * fax + r1 * ma
                f1 = md_i * ffx + r1 * mf
                b1 = md_i * fbx + r1 * mb
                T1 = (dU - cv * T * (md_i - md_o)) / (m * cv)
                # stage 2 at the midpoint
                ma_m = ma + 0.5 * dt * a1
                mf_m = mf + 0.5 * dt * f1
                mb_m = mb + 0.5 * dt * b1
                T_m = max(T + 0.5 * dt * T1, 80.0)
                m_m = ma_m + mf_m + mb_m
                thm = th + 0.5 * dth
                V, dV = vol_dvol(thm)
                p = m_m * R * T_m / V
                A = area_at(thm)
                if p > p_port:
                    md_o = noz(p, T_m, p_port, A) if A > 0.0 else 0.0
                    md_i = 0.0
                else:
                    md_o = 0.0
                    md_i = noz(p_port, T_port, p, A) if A > 0.0 else 0.0
                dU = -p * dV * omega + md_i * cp * T_port - md_o * cp * T_m
                r2 = -md_o / m_m
                ma += dt * (md_i * fax + r2 * ma_m)
                mf += dt * (md_i * ffx + r2 * mf_m)
                mb += dt * (md_i * fbx + r2 * mb_m)
                T = max(T + dt * (dU - cv * T_m * (md_i - md_o)) / (m_m * cv), 80.0)
                th += dth
                # Pressure-limited exchange: the substep may not push the
                # cylinder across the port pressure.  Without this the nozzle
                # chatters around p_cyl = p_port (the piston keeps driving the
                # pressure across the port) and ``source_flow='clip'`` rectifies
                # the +/- ringing into a grid-dependent lobe at idle.  Scale the
                # exchange back so the substep ends exactly on p_port, keeping
                # the RK2 temperature/species path (fraction f of the step).
                if A_k > 1e-12:
                    V1, _ = vol_dvol(th)
                    m1 = ma + mf + mb
                    p1 = m1 * R * T / V1
                    m0 = ma0 + mf0 + mb0
                    crossed = (md_o > 0.0 and p1 < p_port) or (md_i > 0.0 and p1 > p_port)
                    if crossed and abs(p0 - p1) > 1e-9:
                        f = (p0 - p_port) / (p0 - p1)
                        if f < 0.0:
                            f = 0.0
                        elif f > 1.0:
                            f = 1.0
                        Tf = T0 + f * (T - T0)
                        mf_tot = m0 + f * (m1 - m0)
                        m_eq = p_port * V1 / (R * Tf)
                        sc = m_eq / mf_tot
                        ma = (ma0 + f * (ma - ma0)) * sc
                        mf = (mf0 + f * (mf - mf0)) * sc
                        mb = (mb0 + f * (mb - mb0)) * sc
                        T = Tf
                        net = m_eq - m0
                        if net >= 0.0:
                            md_i, md_o = net / dt, 0.0
                        else:
                            md_o, md_i = -net / dt, 0.0
                acc_o += md_o * dt
                acc_i += md_i * dt
                acc_t += dt
                acc_mt += md_o * dt * T
                a_snd = math.sqrt(gamma * R * max(T, 200.0))

            mdot[k + 1] = (acc_o - acc_i) / acc_t
            mdot_out[k + 1] = acc_o / acc_t
            mdot_in[k + 1] = acc_i / acc_t
            T_cyl_o[k + 1] = T
            p_cyl_o[k + 1] = (ma + mf + mb) * R * T / vol_dvol(th)[0]
            T_port_sum += acc_mt
            w_out_sum += acc_o
        for arr in (mdot, mdot_out, mdot_in, T_cyl_o, p_cyl_o):
            arr[0] = arr[1]
            arr[-1] = arr[-2]
        # Port gas temperature = the bulk EVO state (see module docstring:
        # the flow-weighted outlet temperature is kept as ``T_out`` but is
        # ~200 K colder than measured port gas without a wall-heat model).
        T_out = T_port_sum / w_out_sum if w_out_sum > 0.0 else T_evo
        T_port = T_evo

        # ---- EVC -> IVC: valves shut, isentropic recompression -----------
        m_res_new = ma + mf + mb
        T_res_new = T * (V_evc / V_ivc) ** (gamma - 1.0)
        hist.append((m_res_new, T_res_new))
        d_m = abs(m_res_new - m_res) / max(m_fresh, 1e-12)
        m_res = m_res_new
        T_res = T_res_new
        if it > 0 and d_m < tol:
            break
        # Aitken delta^2 acceleration: the (m_res, T_res) map is a contraction
        # with eigenvalue ~0.6 (T_res feeds back through T_ivc), so plain
        # substitution needs ~12 passes at idle; the extrapolation gets there in
        # 3-4.  Guarded: keep the accelerated value only if it stays close to
        # the last iterate and inside the physical range.
        if len(hist) >= 3:
            x0, x1, x2 = hist[-3], hist[-2], hist[-1]
            d1 = x1[0] - x0[0]
            d2 = x2[0] - x1[0]
            den = d2 - d1
            if abs(den) > 0.0:
                m_acc = x0[0] - d1 * d1 / den
                e1 = x1[1] - x0[1]
                e2 = x2[1] - x1[1]
                denT = e2 - e1
                T_acc = x0[1] - e1 * e1 / denT if abs(denT) > 1e-12 else x2[1]
                if (0.0 <= m_acc <= 0.5 * m_fresh
                        and 250.0 <= T_acc <= 1500.0
                        and abs(m_acc - x2[0]) <= 2.0 * abs(d2) + 1e-12
                        and abs(T_acc - x2[1]) <= 2.0 * abs(e2) + 1e-9):
                    m_res, T_res = m_acc, T_acc

    phi = phi_o + np.arange(n_ev, dtype=float) * dphi_e
    mdot_a = np.array(mdot)
    mdot_o = np.array(mdot_out)
    mdot_i = np.array(mdot_in)
    mass_cycle = float(np.sum(mdot_a) * math.radians(w_ev) / omega)
    rho_port = float(ph.density(p_port, T_port))
    mode = getattr(eng, "source_flow", "clip")
    if mode == "net":
        m_ac = mdot_a
    elif mode == "out":
        m_ac = mdot_o
    else:
        m_ac = np.maximum(mdot_a, 0.0)
    out = {
        "phi": phi, "mdot": mdot_a, "mdot_out": mdot_o, "mdot_in": mdot_i,
        "T_out": T_out,
        "udot": m_ac / rho_port, "mass_cycle": mass_cycle,
        "T_port": T_port, "p_port": p_port, "rho_port": rho_port, "ve": ve,
        "phi_o": phi_o, "phi_c": phi_c, "dphi": dphi_e, "n_ev": n_ev,
        "p_evo": p_evo, "T_evo": T_evo, "m_evo": m_evo,
        "m_fresh": m_fresh, "m_trap": m_trap, "m_res": m_res,
        "x_res": m_res / m_trap, "T_res": T_res, "T_ivc": T_ivc,
        "p_ivc": m_trap * R * T_ivc / V_ivc,
        "p_cyl": np.array(p_cyl_o), "T_cyl": np.array(T_cyl_o),
        "T_evc": T, "n_iter": n_iter, "m_fuel_soc": mf_soc, "q_tot": q_tot,
    }
    if return_hist:
        out["hist"] = hist
    return out


def cylinder_cycle(eng, rpm, load, dphi=None, woschni=False, n_cycle=N_CYCLE_MAX,
                   tol=RES_TOL, res_seed=None, return_hist=False):
    """Converged 720 deg cycle of the 0-D cylinder at one operating point."""
    return _cycle_one(eng, rpm, load, dphi=dphi, woschni=woschni, n_cycle=n_cycle,
                      tol=tol, res_seed=res_seed, return_hist=return_hist)


def cylinder_cycle_batch(eng, rpm, load, dphi=None, woschni=False,
                         n_cycle=N_CYCLE_MAX, tol=RES_TOL):
    """Same over a batch of points; outputs carry a leading axis B.

    The pulse arrays stack on a common sample index because the valve duration
    (hence ``n_ev``) is a property of the cam, not of rpm/load.
    """
    rpm = np.maximum(np.asarray(rpm, float).ravel(), 100.0)
    load = np.asarray(load, float).ravel()
    B = rpm.size
    rs = [cylinder_cycle(eng, rpm[b], load[b], dphi=dphi, woschni=woschni,
                         n_cycle=n_cycle, tol=tol) for b in range(B)]
    out = {}
    for k in rs[0]:
        v = rs[0][k]
        if isinstance(v, np.ndarray):
            out[k] = np.stack([r[k] for r in rs])
        else:
            out[k] = np.array([r[k] for r in rs])
    out["n_ev"] = rs[0]["n_ev"]
    out["dphi"] = rs[0]["dphi"]
    return out


def exhaust_pulse_cyl0d(eng, rpm, load):
    """Public entry mirroring :func:`exhaustsim.source.exhaust_pulse`."""
    return cylinder_cycle(eng, rpm, load)

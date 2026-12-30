"""Prototype: effect of the cam lift profile on the pulse spectrum."""
import json, sys, pathlib
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from exhaustsim import physics as ph
from exhaustsim.sweep import engine_from_dict
from exhaustsim.source import (EngineParams, ve_at, cylinder_volume, dv_dtheta,
                               orifice_mdot)

P = json.load(open(pathlib.Path(__file__).resolve().parents[1] / "data/e46m3_stock.json"))
ENG = engine_from_dict(P["engine"])


def make_lift(kind, p=1.5, ramp=0.0):
    def f(u, dur_deg=263.0):
        u = np.clip(u, 0.0, 1.0)
        if kind == "sin":
            return np.sin(np.pi * u) ** p
        if kind == "ramp":
            # linear opening/closing ramp of ramp_deg, main lobe sin^p between
            r = max(ramp / dur_deg, 1e-4)
            r = min(r, 0.49)
            lobe = np.sin(np.pi * np.clip((u - r) / (1 - 2 * r), 0, 1)) ** p
            rampv = np.minimum(np.minimum(u / r, (1 - u) / r), 1.0)
            # in the ramp region blend linearly up to the lobe edge value
            edge = np.sin(np.pi * r) ** p
            return np.where((u < r) | (u > 1 - r), rampv * edge, lobe)
        if kind == "sin2":
            # sin^2 opening ramp: lobe is sin^p but the first/last ramp fractions
            # use a sin^2 rise from 0 to the lobe edge
            r = max(ramp / dur_deg, 1e-4)
            r = min(r, 0.49)
            lobe = np.sin(np.pi * np.clip((u - r) / (1 - 2 * r), 0, 1)) ** p
            rampv = np.minimum(np.minimum(u / r, (1 - u) / r), 1.0)
            edge = np.sin(np.pi * r) ** p
            return np.where((u < r) | (u > 1 - r), np.sin(0.5 * np.pi * rampv) ** 2 * edge, lobe)
        if kind == "cammed":
            # piecewise cam: linear ramp to L1 then full sine to peak
            # lift = L1 * (u/r) for u<r, then L1 + (Lmax-L1)*sin^p over the rest
            r = max(ramp / dur_deg, 1e-4)
            r = min(r, 0.49)
            lobe = np.sin(np.pi * np.clip((u - r) / (1 - 2 * r), 0, 1)) ** p
            edge = np.sin(np.pi * r) ** p
            return np.where((u < r) | (u > 1 - r), np.minimum(np.minimum(u / r, (1 - u) / r), 1.0) * edge, lobe)
        raise ValueError(kind)
    return f


def pulse(eng, rpm, load, liftf):
    gamma = eng.gamma
    cv_ = ph.cv(gamma)
    rpm = max(float(rpm), 100.0)
    omega = rpm * 2 * np.pi / 60.0
    ve = ve_at(eng, rpm); ve_n = ve / max(eng.ve_peak, 1e-6)
    p_port = ph.P_ATM + eng.p_back_bar * 1e5 * load
    f_load = eng.idle_load_floor + (1.0 - eng.idle_load_floor) * min(max(load, 0.0), 1.0) ** 0.85
    vd = np.pi * eng.bore ** 2 / 4.0 * eng.stroke
    m0 = f_load * ve * ph.density(ph.P_ATM, eng.T_intake) * vd * eng.fuel_ratio
    T_part = eng.T_evo_part + eng.T_part_rpm_gain * ve_n * (eng.T_evo_wot - eng.T_evo_part)
    T_evo = T_part + load * ve_n * (eng.T_evo_wot - T_part)
    T_port = T_evo
    if eng.vanos_center and eng.dur_seat > 0:
        r = np.array([q[0] for q in eng.vanos_center], float)
        cc = np.array([q[1] for q in eng.vanos_center], float)
        centre = float(np.interp(rpm, r, cc)); c0 = cc[0]
        rpm_blend = 0.85 * min(max((rpm - 1200.0) / 3300.0, 0.0), 1.0)
        f_v = min(max(load * 1.25, rpm_blend), 1.0)
        centre = c0 + (centre - c0) * f_v
        phi_o = 360.0 - centre - 0.5 * eng.dur_seat
        dur = eng.dur_seat
    else:
        phi_o = 180.0 - eng.evo_btdc; phi_c = 360.0 + eng.evc_atdc; dur = phi_c - phi_o
    n = int(np.ceil(dur / eng.dphi)) + 1
    dphi = dur / (n - 1); dth = np.radians(dphi)
    phi = phi_o + dphi * np.arange(n)
    m = np.empty(n); T = np.empty(n); mdot = np.zeros(n)
    V0 = cylinder_volume(eng, phi[0]); p_evo = m0 * ph.R_AIR * T_evo / V0
    m[0] = m0; T[0] = T_evo
    port_area = np.pi * eng.ev_port_d ** 2 / 4.0

    def deriv(phk, mk, Tk):
        V = cylinder_volume(eng, phk); dVdth = dv_dtheta(eng, phk)
        p = mk * ph.R_AIR * Tk / V
        u = (phk - phi_o) / dur
        lift = eng.ev_lift * liftf(u, dur)
        area = min(eng.n_ev * np.pi * eng.ev_diam * lift, port_area) * eng.cd
        if p > p_port:
            md_o = orifice_mdot(p, Tk, p_port, area, 1.0, gamma); md_i = 0.0
        else:
            md_o = 0.0; md_i = orifice_mdot(p_port, T_port, p, area, 1.0, gamma)
        dVdt = dVdth * omega
        dUdt = -p * dVdt + md_i * ph.cp(gamma) * T_port - md_o * ph.cp(gamma) * Tk
        dmdt = md_i - md_o
        dTdt = (dUdt - cv_ * Tk * dmdt) / (mk * cv_)
        return dmdt, dTdt, md_o, md_i

    for k in range(n - 1):
        dm1, dT1, mo1, mi1 = deriv(phi[k], m[k], T[k])
        m_mid = m[k] + 0.5 * dth / omega * dm1
        T_mid = T[k] + 0.5 * dth / omega * dT1
        dm2, dT2, mo2, mi2 = deriv(phi[k] + 0.5 * dphi, max(m_mid, 1e-9), max(T_mid, 100.0))
        m[k + 1] = m[k] + dth / omega * dm2
        T[k + 1] = T[k] + dth / omega * dT2
        mdot[k] = mdot[k + 1] = mo2 - mi2
    dt = np.radians(dphi) / omega
    mass = float(np.sum(mdot * dt))
    rho = ph.density(p_port, T_port)
    return phi, np.maximum(mdot, 0) / rho, mass, rho


def analyse(liftf, rpm, label, dphi=0.25):
    eng = EngineParams(**{**ENG.__dict__, "dphi": dphi})
    phi, udot, mass, rho = pulse(eng, rpm, 1.0, liftf)
    N = int(round(720 / eng.dphi)); dphi2 = 720.0 / N
    U = np.zeros(N)
    idx = np.round(np.mod(phi, 720.0) / dphi2).astype(int) % N
    np.add.at(U, idx, udot)
    sp = np.fft.rfft(U) * 2.0 / N
    sp[0] = 0
    print(f"{label:28s} rpm {rpm}: mass {mass*1e3:.4f}g  |U6| {abs(sp[6]):.4f} "
          f"6->12 {20*np.log10(abs(sp[12])/abs(sp[6])):+6.1f} dB "
          f"6->24 {20*np.log10(abs(sp[24])/abs(sp[6])):+6.1f} dB")
    n = np.arange(6, 25)
    fit = np.polyfit(np.log(n), np.log(np.abs(sp[6:25])), 1)[0]
    print(f"    exponent {fit:.2f}  |U1| {abs(sp[1]):.4f} |U3| {abs(sp[3]):.4f} "
          f"|U9| {abs(sp[9]):.4f} |U18| {abs(sp[18]):.5f} |U36| {abs(sp[36]):.6f}")
    return sp


if __name__ == "__main__":
    variants = [
        ("baseline sin^1.5", make_lift("sin", p=1.5)),
        ("ramp 8deg sin^1.5", make_lift("ramp", p=1.5, ramp=8.0)),
        ("ramp 15deg sin^1.5", make_lift("ramp", p=1.5, ramp=15.0)),
        ("sin2 ramp 8deg", make_lift("sin2", p=1.5, ramp=8.0)),
        ("sin^0.5", make_lift("sin", p=0.5)),
        ("ramp 8deg sin^0.5", make_lift("ramp", p=0.5, ramp=8.0)),
        ("ramp 15deg sin^0.75", make_lift("ramp", p=0.75, ramp=15.0)),
    ]
    for rpm in (4000, 6000):
        for lab, f in variants:
            analyse(f, rpm, lab)
        print()

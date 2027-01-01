"""Engine exhaust source model.

For a single cylinder: quasi-steady emptying of the cylinder through the
exhaust valve (compressible orifice flow, blowdown + displacement), integrated
over the exhaust event as a function of crank angle.  The result is the
exhaust-port mass-flow pulse mdot(phi).  A bank of cylinders is the sum of
phase-shifted copies of that pulse; its Fourier coefficients are the acoustic
volume-velocity source used by the duct network.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np

from . import physics as ph


@dataclass
class EngineParams:
    n_cyl: int = 6
    bore: float = 0.087          # m
    stroke: float = 0.091        # m
    rod_ratio: float = 1.57      # rod length / stroke
    cr: float = 11.5
    firing_order: tuple = (1, 5, 3, 6, 2, 4)
    bank_a: tuple = (1, 2, 3)    # cylinders of the bank we model (1-indexed)
    idle_rpm: float = 850.0
    redline_rpm: float = 8000.0

    # exhaust valve event
    ev_lift: float = 0.0095      # m
    ev_diam: float = 0.033       # m
    ev_port_d: float = 0.038     # m  (cap on effective area)
    evo_btdc: float = 42.0       # deg before BDC (end of power stroke)
    evc_atdc: float = 18.0       # deg after TDC (end of exhaust stroke)
    cd: float = 0.62
    lift_power: float = 0.9      # shape of the lift curve: sin(pi u)^p
    n_ev: int = 2                # exhaust valves per cylinder (curtain area)
    # Cam-lobe kinematics.  flank_v > 0 selects the finite-velocity cam: the
    # lobe opens along a constant-velocity flank of `flank_v` mm of lift per
    # crank degree (after a sin^2 acceleration take-up over flank_ramp_deg) and
    # closes on a harmonic (cosine-velocity) nose.  A real valve cracks open
    # with a finite velocity, so the area step at EVO is a kink, not a centred
    # ramp: that kink is what puts |U_n| on the ~1/n^2 tail.  flank_v = 0
    # keeps the legacy sin(pi u)^lift_power lobe.
    flank_v: float = 0.22        # mm lift per crank degree
    flank_ramp_deg: float = 48.0  # crank deg over the take-up ramp
    dur_seat: float = 0.0        # >0: seat-to-seat duration used with vanos_center
    # exhaust cam centre angle vs rpm [(rpm, deg BTDC of gas-exchange TDC)];
    # when non-empty it overrides evo_btdc / evc_atdc (VANOS-shifted events)
    vanos_center: list = field(default_factory=list)

    # thermodynamics
    gamma: float = ph.GAMMA
    T_evo_wot: float = 1150.0    # K at EVO, WOT
    T_evo_part: float = 650.0    # K at EVO, closed throttle (hot residual)
    p_back_bar: float = 0.08     # mean exhaust port backpressure at WOT
    T_intake: float = 298.0      # K trapped-charge temperature at IVC
    fuel_ratio: float = 1.06     # exhaust mass / air mass
    idle_load_floor: float = 0.22  # residual charge fraction at zero load
    source_flow: str = "clip"
    # Exhaust source model: "cylinder0d" is the 0-D finite cylinder chamber
    # (EngineLab Upgrade 1: compression, combustion, blowdown/pumping pulse and
    # EVO pressure emerge from the cylinder state); "legacy" is the placeholder
    # one-way blowdown event with a load-scaled p_evo.
    source_model: str = "cylinder0d"
    T_part_rpm_gain: float = 0.0   # how much the part-load EGT floor rises with rpm
                                   # (crushing flow keeps the gas hot at high rpm)

    # volumetric efficiency vs rpm  [(rpm, ve)]
    ve_curve: list = field(default_factory=lambda: [(1000, 0.85), (4000, 1.0), (8000, 0.95)])
    ve_peak: float = 1.0

    # measured full-load torque curve [(rpm, Nm)]; drives the 0-D manifold
    # pressure law (Willans line, cylinder0d.throttle_manifold_ratio).  Empty ->
    # the 0-D model falls back to an [estimated] BMEP proportional to ve_curve.
    torque_nm: list = field(default_factory=list)

    # per-cylinder firing dispersion (half-widths, 0 = perfectly even firing).
    # A production bank is never even: the apparent firing angle and the pulse
    # strength differ cylinder to cylinder (the measured SwRI inline-6 shows
    # 27-54 % of its order energy on the half orders that a symmetric bank
    # cancels).  Timing is a crank-angle half-width in deg, amplitude a relative
    # half-width.  Both use a fixed, deterministic, zero-mean pattern
    # (:func:`dispersion_offsets`) so results are reproducible.
    firing_dispersion_deg: float = 0.0
    firing_dispersion_amp: float = 0.0

    dphi: float = 0.25           # crank-angle resolution, deg

    # ---- intake tract (EngineLab Upgrade 2, slice 1; exhaustsim/intake0d.py)
    # "static": trapped mass = x_man * ve_curve(rpm) * rho_amb * V_d (the
    # speed-density charge, bit-identical to the pre-Upgrade-2 model).
    # "lumped": ambient -> throttle -> plenum CV -> runner column -> intake
    # valve, trapped mass = integral(mdot_valve dt) over the intake event.
    intake_model: str = "static"
    itb: bool = True             # individual throttle body per cylinder
    plenum_l: float = 0.0        # shared-plenum volume (L) when itb is False
    runner_len: float = 0.30     # m  [estimated] intake runner length (long path)
    runner_d: float = 0.050      # m  [estimated] runner diameter
    # ---- two-stage variable intake (EngineLab Upgrade 2, slice 2) ---------
    # DISA-style resonance flap: long path below flap_close_rpm, short path
    # at/above flap_open_rpm, hysteresis band in between.  Provenance in
    # exhaustsim/intake0d.flap_state and docs/research/enginelab_upgrade2_notes.md.
    flap: bool = False           # off: the S54B32 has a fixed-plenum ITB intake
    runner_len_short: float = 0.25   # m  [estimated] short path (flap open)
    flap_open_rpm: float = 4100.0    # [literature] M54 DISA opens at 4100 rpm
    flap_close_rpm: float = 3750.0   # [literature] M54 DISA closes below 3750 rpm
    airbox_l: float = 0.0        # L shared airbox plenum for the ITB layout (0 = runner volume)
    iv_dur: float = 250.0        # deg seat-to-seat [estimated]
    iv_lift: float = 0.0105      # m  [estimated]
    iv_diam: float = 0.035       # m  intake valve diameter [estimated]
    iv_port_d: float = 0.045     # m  port diameter (area cap) [estimated]
    n_iv: int = 2                # intake valves per cylinder
    iv_cd: float = 0.62          # discharge coefficient
    iv_lift_power: float = 1.5    # legacy sin^p lobe shape (flank_v = 0)
    iv_flank_v: float = 0.22     # mm lift per crank deg (finite-velocity flank)
    iv_flank_ramp_deg: float = 48.0
    ivc_deg: float = 588.0       # deg ATDC firing (48 ABDC), matches cylinder0d


def dispersion_offsets(n: int, alpha: float):
    """Deterministic, zero-mean, unit-peak per-cylinder offset pattern.

    Low-discrepancy (Kronecker) sequence: reproducible, no RNG state, and
    mirrored exactly in the browser core.  Returns values in [-1, 1].
    """
    k = np.arange(int(n), dtype=float)
    x = np.mod((k + 1.0) * alpha, 1.0) * 2.0 - 1.0
    x = x - x.mean()
    m = float(np.max(np.abs(x))) if len(x) else 0.0
    return x / m if m > 0 else x


def ve_at(eng: EngineParams, rpm):
    r = np.array([p[0] for p in eng.ve_curve], float)
    v = np.array([p[1] for p in eng.ve_curve], float)
    return float(np.interp(rpm, r, v))


def cylinder_volume(eng: EngineParams, theta_deg):
    """Cylinder volume (m^3) vs crank angle theta (deg, 0 = TDC firing)."""
    b = eng.bore
    ap = np.pi * b * b / 4.0
    vd = ap * eng.stroke
    vc = vd / (eng.cr - 1.0)
    r = eng.stroke / 2.0
    l = eng.rod_ratio * eng.stroke
    th = np.radians(np.mod(theta_deg, 360.0))
    s = r * np.cos(th) + np.sqrt(l * l - (r * np.sin(th)) ** 2)
    x = (r + l) - s                        # piston distance from TDC
    return vc + ap * x


def dv_dtheta(eng: EngineParams, theta_deg):
    """dV/dtheta with theta in radians (m^3/rad)."""
    eps = 1e-3
    return (cylinder_volume(eng, theta_deg + eps) - cylinder_volume(eng, theta_deg - eps)) / np.radians(2 * eps)


def lift_profile(eng: EngineParams, u, dur):
    """Normalised exhaust-valve lift (0..1) vs event coordinate u in [0, 1].

    Two laws:
      * ``flank_v <= 0``: the legacy sine-power lobe ``sin(pi u)^lift_power``.
        Its slope vanishes at the seat (C1, curvature singular), so the curtain
        area opens like u^p and the flow pulse has no kink at EVO.
      * ``flank_v > 0``: a cam with a finite seating velocity.  Per half-lobe
        (t = crank degrees from the seat, half = dur/2):
          take-up  t < r0         v(t) = v * sin(pi t / 2 r0)     (sin^2 ramp)
          flank    t < half - w   v(t) = v                        (constant)
          nose     t <= half      v(t) = v * cos(pi (t - t_n)/2w) (harmonic)
        with the nose half-width w fixed by the lift and duration.
        ``v`` (mm/deg) is the only free parameter: a real poppet valve cracks
        open at finite velocity, which puts a slope discontinuity in the
        curtain-area waveform at EVO; the resulting 1/n^2 tail is the measured
        exhaust-comb decay.  If ``v`` is fast enough to reach full lift before
        the harmonic nose can absorb it (w < 0) the lobe gets a flat (dwell)
        nose.
    """
    u = np.clip(np.asarray(u, float), 0.0, 1.0)
    fn = cam_lift_fn(eng, dur)
    return np.array([fn(float(x)) for x in np.ravel(u)]).reshape(u.shape)


def cam_lift_fn(eng: EngineParams, dur):
    """Scalar lift law for one exhaust event, normalised to peak lift 1.

    Closed-form kinematics (see :func:`lift_profile`); the integration loop
    calls this once per RK stage, so it is written with plain floats.
    """
    p = float(eng.lift_power)
    v = float(eng.flank_v) * 1e-3            # m of lift per crank degree
    if v <= 0.0:
        return lambda u: np.sin(np.pi * min(max(u, 0.0), 1.0)) ** p
    L = max(float(eng.ev_lift), 1e-9)
    half = 0.5 * float(dur)
    r0 = float(min(max(eng.flank_ramp_deg, 1e-6), 0.6 * half))
    c = 1.0 - 2.0 / np.pi
    v = max(v, L / half * 1.0001)            # a flank must be able to reach L
    w = (half - L / v) / c - r0              # nose half-width (deg)
    l_take = v * r0 * (2.0 / np.pi)          # lift gained during the take-up
    if w <= 0.0 or w >= half - r0:
        # flank too slow for a nose, or fast enough to hit full lift before the
        # nose can absorb it: the lobe runs the flank into a flat-top (or
        # never quite reaches L) and is clipped at peak lift.
        def fn(u):
            t = min(u, 1.0 - u) * dur
            t = min(max(t, 0.0), half)
            if t < r0:
                lf = v * r0 * (2.0 / np.pi) * (1.0 - np.cos(0.5 * np.pi * t / r0))
            else:
                lf = l_take + v * (t - r0)
            return min(max(lf / L, 0.0), 1.0)
        return fn
    t_n = half - w
    l_n = l_take + v * (t_n - r0)
    k_nose = v * 2.0 * w / np.pi

    def fn(u):
        t = min(u, 1.0 - u) * dur
        t = min(max(t, 0.0), half)
        if t < r0:
            lf = v * r0 * (2.0 / np.pi) * (1.0 - np.cos(0.5 * np.pi * t / r0))
        elif t <= t_n:
            lf = l_take + v * (t - r0)
        else:
            lf = l_n + k_nose * np.sin(0.5 * np.pi * (t - t_n) / w)
        return min(max(lf / L, 0.0), 1.0)
    return fn


def orifice_mdot(p_up, T_up, p_dn, area, cd, gamma):
    """Compressible nozzle mass flow (kg/s) from stagnation p_up,T_up to p_dn."""
    p_up = np.maximum(p_up, 1.0)
    r = np.clip(p_dn / p_up, 1e-6, 1.0)
    rcrit = (2.0 / (gamma + 1.0)) ** (gamma / (gamma - 1.0))
    psi_choked = np.sqrt(gamma) * (2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))
    psi_unchoked = np.sqrt(2.0 * gamma / (gamma - 1.0) * (r ** (2.0 / gamma) - r ** ((gamma + 1.0) / gamma)))
    psi = np.where(r <= rcrit, psi_choked, psi_unchoked)
    return cd * area * p_up / np.sqrt(ph.R_AIR * T_up) * psi


def exhaust_pulse(eng: EngineParams, rpm: float, load: float):
    """Simulate one cylinder's exhaust event.

    Returns dict with
      phi : ndarray  crank angle (deg, 0=EVO) of the samples
      mdot : ndarray kg/s leaving the cylinder into the port
      mdot_mean_cycle : kg per 720 deg-cycle for one cylinder
      T_port, p_port : port conditions used

    With ``eng.source_model == "cylinder0d"`` the pulse comes from the 0-D
    finite cylinder chamber (:mod:`exhaustsim.cylinder0d`); its ``phi`` is
    absolute crank angle (0 = firing TDC) over the exhaust valve event.
    """
    if getattr(eng, "source_model", "legacy") == "cylinder0d":
        from . import cylinder0d
        return cylinder0d.cylinder_cycle(eng, rpm, load)
    gamma = eng.gamma
    cv_ = ph.cv(gamma)
    rpm = max(float(rpm), 100.0)
    omega = rpm * 2 * np.pi / 60.0            # rad/s
    ve = ve_at(eng, rpm)
    ve_n = ve / max(eng.ve_peak, 1e-6)

    p_port = ph.P_ATM + eng.p_back_bar * 1e5 * load
    # trapped charge: volumetric efficiency x throttle load (with an idle floor)
    f_load = eng.idle_load_floor + (1.0 - eng.idle_load_floor) * min(max(load, 0.0), 1.0) ** 0.85
    vd = np.pi * eng.bore ** 2 / 4.0 * eng.stroke
    m0 = f_load * ve * ph.density(ph.P_ATM, eng.T_intake) * vd * eng.fuel_ratio
    # Part-load exhaust temperature: at high rpm the gas flow is large, so even a
    # lightly loaded cylinder leaves hot gas in the port; at zero load the floor
    # rises with (ve_n * T_part_rpm_gain) towards the WOT temperature.
    T_part = eng.T_evo_part + eng.T_part_rpm_gain * ve_n * (eng.T_evo_wot - eng.T_evo_part)
    T_evo = T_part + load * ve_n * (eng.T_evo_wot - T_part)
    T_port = T_evo

    if eng.vanos_center and eng.dur_seat > 0:
        r = np.array([q[0] for q in eng.vanos_center], float)
        cc = np.array([q[1] for q in eng.vanos_center], float)
        centre = float(np.interp(rpm, r, cc))                      # deg BTDC, WOT schedule
        c0 = cc[0]                                                 # idle / home position
        # Dual-VANOS follows engine speed first and load second: at high rpm the
        # exhaust cam is advanced even on a trailing throttle (overrun), so the
        # blend must not collapse to the idle position as load -> 0.
        rpm_blend = 0.85 * min(max((rpm - 1200.0) / 3300.0, 0.0), 1.0)
        f_v = min(max(load * 1.25, rpm_blend), 1.0)
        centre = c0 + (centre - c0) * f_v
        phi_o = 360.0 - centre - 0.5 * eng.dur_seat
        phi_c = 360.0 - centre + 0.5 * eng.dur_seat
        dur = eng.dur_seat
    else:
        phi_o = 180.0 - eng.evo_btdc
        phi_c = 360.0 + eng.evc_atdc
        dur = phi_c - phi_o

    n = int(np.ceil(dur / eng.dphi)) + 1
    dphi = dur / (n - 1)
    dth = np.radians(dphi)
    phi = phi_o + dphi * np.arange(n)

    m = np.empty(n)
    T = np.empty(n)
    mdot = np.zeros(n)      # NET outward flow at the port (outflow - backflow)
    mdot_out = np.zeros(n)  # outward component only
    mdot_in = np.zeros(n)   # backflow into the cylinder

    V0 = cylinder_volume(eng, phi[0])
    p_evo = m0 * ph.R_AIR * T_evo / V0
    m[0] = m0
    T[0] = T_evo

    ap = np.pi * eng.bore ** 2 / 4.0
    port_area = np.pi * eng.ev_port_d ** 2 / 4.0
    lift_fn = cam_lift_fn(eng, dur)

    def deriv(phi_k, mk, Tk):
        V = cylinder_volume(eng, phi_k)
        dVdth = dv_dtheta(eng, phi_k)
        p = mk * ph.R_AIR * Tk / V
        u = (phi_k - phi_o) / dur
        lift = eng.ev_lift * lift_fn(u)
        area = min(eng.n_ev * np.pi * eng.ev_diam * lift, port_area) * eng.cd
        if p > p_port:
            md_o = orifice_mdot(p, Tk, p_port, area, 1.0, gamma)
            md_i = 0.0
        else:
            md_o = 0.0
            md_i = orifice_mdot(p_port, T_port, p, area, 1.0, gamma)
        dVdt = dVdth * omega
        dUdt = -p * dVdt + md_i * ph.cp(gamma) * T_port - md_o * ph.cp(gamma) * Tk
        dmdt = md_i - md_o
        dTdt = (dUdt - cv_ * Tk * dmdt) / (mk * cv_)
        return dmdt, dTdt, md_o, md_i

    for k in range(n - 1):
        # midpoint (RK2)
        dm1, dT1, mo1, mi1 = deriv(phi[k], m[k], T[k])
        m_mid = m[k] + 0.5 * dth / omega * dm1
        T_mid = T[k] + 0.5 * dth / omega * dT1
        dm2, dT2, mo2, mi2 = deriv(phi[k] + 0.5 * dphi, max(m_mid, 1e-9), max(T_mid, 100.0))
        m[k + 1] = m[k] + dth / omega * dm2
        T[k + 1] = T[k] + dth / omega * dT2
        mdot[k] = mo2 - mi2
        mdot[k + 1] = mo2 - mi2
        mdot_out[k] = mdot_out[k + 1] = mo2
        mdot_in[k] = mdot_in[k + 1] = mi2

    # integral mdot dt over the event: dt = dphi_deg/(360*rpm/60)
    dt = np.radians(dphi) / omega
    mass_cycle = float(np.sum(mdot * dt))
    rho_port = ph.density(p_port, T_port)
    # Acoustic source: what volume velocity appears at the port.  "clip" rectifies
    # the pulse (no flow reversal), "out" uses the outward component, "net" keeps
    # the bipolar net flow (overrun breathes in AND out).
    mode = getattr(eng, "source_flow", "clip")
    if mode == "net":
        m_ac = mdot
    elif mode == "out":
        m_ac = mdot_out
    else:
        m_ac = np.maximum(mdot, 0.0)
    udot = m_ac / rho_port           # volume velocity at port conditions

    return {
        "phi": phi, "mdot": mdot, "mdot_out": mdot_out, "mdot_in": mdot_in,
        "udot": udot, "mass_cycle": mass_cycle,
        "T_port": T_port, "p_port": p_port, "rho_port": rho_port, "ve": ve,
    }


def bank_tdc(eng: EngineParams):
    """Firing-TDC angles (deg, 0..720) and amplitudes of both banks.

    Per-cylinder firing dispersion is a deterministic, zero-mean timing and
    amplitude scatter keyed by the cylinder's position in the firing order.
    Exactly zero offsets and unit amplitudes when the two parameters are 0, so
    the symmetric bank is reproduced bit-for-bit.
    """
    order = list(eng.firing_order)
    d_deg = float(eng.firing_dispersion_deg)
    d_amp = float(eng.firing_dispersion_amp)
    pat_t = dispersion_offsets(eng.n_cyl, 0.6180339887498949) if d_deg else None
    pat_a = dispersion_offsets(eng.n_cyl, 0.7548776662466927) if d_amp else None
    tdc_deg = []
    cyl_amp = []
    for cyl in eng.bank_a:
        pos = order.index(cyl)
        t0 = pos * 720.0 / eng.n_cyl       # even firing assumption
        tdc_deg.append(t0 + (d_deg * pat_t[pos] if d_deg else 0.0))
        cyl_amp.append(1.0 + d_amp * pat_a[pos] if d_amp else 1.0)
    bank_b = [c for c in order if c not in eng.bank_a]
    tdc_b_deg = []
    cyl_amp_b = []
    for cyl in bank_b:
        pos = order.index(cyl)
        t0 = pos * 720.0 / eng.n_cyl
        tdc_b_deg.append(t0 + (d_deg * pat_t[pos] if d_deg else 0.0))
        cyl_amp_b.append(1.0 + d_amp * pat_a[pos] if d_amp else 1.0)
    return tdc_deg, cyl_amp, tdc_b_deg, cyl_amp_b


def _scatter_grid(phi, x, dphi, N, w=None):
    """Place a sampled pulse onto the uniform 720 deg grid (step ``dphi``).

    Area-conserving: every sample carries its own crank width ``w`` (default
    ``dphi``), so the value in a bin is ``sum(x*w)/dphi`` -- the mean of the
    pulse over that bin.  The result does not depend on the pulse grid: a
    legacy 0.25 deg pulse reproduces the old point-scatter exactly, and a
    converged (much finer) pulse is averaged instead of aliased/summed.
    """
    phi = np.asarray(phi, float)
    x = np.asarray(x, float)
    w = np.broadcast_to(np.asarray(dphi if w is None else w, float), x.shape)
    idx = np.floor(np.mod(phi, 720.0) / dphi + 1e-9).astype(int) % N
    num = np.zeros(N)
    np.add.at(num, idx, x * w)
    return num / dphi


def bank_source(eng: EngineParams, rpm: float, load: float):
    """Exhaust volume-velocity source of one cylinder bank.

    Returns dict:
      U_single : complex ndarray, peak Fourier coefficients of ONE cylinder's
                 port volume velocity over the 720 deg cycle (pulse placed at
                 its own firing TDC = 0 deg), n = 0..N/2 (n=1 -> rpm/120 Hz)
      tdc_deg  : firing TDC angles (deg, 0..720) of the bank's cylinders
      mdot_bank: kg/s mean mass flow of the bank
      T_port, pulse, udot_cycle (single-cylinder cycle waveform), ...
    """
    pulse = exhaust_pulse(eng, rpm, load)

    # uniform grid over 720 deg
    dphi = eng.dphi
    N = int(round(720.0 / dphi))
    phi = np.arange(N) * dphi
    w_p = pulse.get("dphi", dphi)
    udot = _scatter_grid(pulse["phi"], pulse["udot"], dphi, N, w_p)
    mdot = _scatter_grid(pulse["phi"], pulse["mdot"], dphi, N, w_p)

    # the other bank: same construction, its own firing-order positions.  With
    # d_deg = d_amp = 0 these sit exactly 120 deg crank (2 firing slots) from
    # bank A, so SB = exp(-j n pi/3) SA and the old single-bank blend is
    # recovered exactly.  With dispersion they do NOT: the residual
    # (SA + SB)/2 is what radiates the 1.5x family through the symmetric
    # (monopole) channel, and it can only do so if it is not assumed away.
    tdc_deg, cyl_amp, tdc_b_deg, cyl_amp_b = bank_tdc(eng)

    # Fourier coefficients (peak): U_n = 2/N * sum x_k exp(-j 2 pi n k / N)
    spec = np.fft.rfft(udot) * 2.0 / N
    spec[0] = 0.0                       # drop DC (mean flow)

    mdot_bank = pulse["mass_cycle"] * len(eng.bank_a) * (rpm / 120.0)
    return {
        "U_single": spec, "tdc_deg": tdc_deg, "cyl_amp": cyl_amp,
        "tdc_b_deg": tdc_b_deg, "cyl_amp_b": cyl_amp_b,
        "N": N, "dphi": dphi,
        "mdot_bank": mdot_bank, "T_port": pulse["T_port"], "p_port": pulse["p_port"],
        "pulse": pulse, "udot_cycle": udot, "mdot_cycle": mdot,
    }


# ---------------------------------------------------------------------------
# Batched (multi-operating-point) source evaluation
# ---------------------------------------------------------------------------
def _cyl_vol_array(eng: EngineParams, theta_deg):
    """Array version of cylinder_volume: theta may be any shape."""
    b = eng.bore
    ap = np.pi * b * b / 4.0
    vd = ap * eng.stroke
    vc = vd / (eng.cr - 1.0)
    r = eng.stroke / 2.0
    l = eng.rod_ratio * eng.stroke
    th = np.radians(np.mod(theta_deg, 360.0))
    s = r * np.cos(th) + np.sqrt(l * l - (r * np.sin(th)) ** 2)
    return vc + ap * ((r + l) - s)


def _dv_dtheta_array(eng: EngineParams, theta_deg):
    eps = 1e-3
    return ((_cyl_vol_array(eng, theta_deg + eps) - _cyl_vol_array(eng, theta_deg - eps))
            / np.radians(2 * eps))


def cam_lift_fn_array(eng: EngineParams, dur):
    """Array-valued twin of :func:`cam_lift_fn` (same piecewise law)."""
    p = float(eng.lift_power)
    v0 = float(eng.flank_v) * 1e-3
    if v0 <= 0.0:
        return lambda u: np.sin(np.pi * np.clip(u, 0.0, 1.0)) ** p
    L = max(float(eng.ev_lift), 1e-9)
    half = 0.5 * float(dur)
    r0 = float(min(max(eng.flank_ramp_deg, 1e-6), 0.6 * half))
    c = 1.0 - 2.0 / np.pi
    v = max(v0, L / half * 1.0001)
    w = (half - L / v) / c - r0
    l_take = v * r0 * (2.0 / np.pi)
    r0s = max(r0, 1e-12)

    def _takeup(t):
        return v * r0 * (2.0 / np.pi) * (1.0 - np.cos(0.5 * np.pi * t / r0s))

    if w <= 0.0 or w >= half - r0:
        def fn_flat(u):
            uc = np.clip(u, 0.0, 1.0)
            t = np.clip(np.minimum(uc, 1.0 - uc) * dur, 0.0, half)
            lf = np.where(t < r0, _takeup(t), l_take + v * (t - r0))
            return np.clip(lf / L, 0.0, 1.0)
        return fn_flat
    t_n = half - w
    l_n = l_take + v * (t_n - r0)
    k_nose = v * 2.0 * w / np.pi

    def fn(u):
        uc = np.clip(u, 0.0, 1.0)
        t = np.clip(np.minimum(uc, 1.0 - uc) * dur, 0.0, half)
        lf = np.where(t < r0, _takeup(t),
                      np.where(t <= t_n, l_take + v * (t - r0),
                               l_n + k_nose * np.sin(0.5 * np.pi * (t - t_n) / w)))
        return np.clip(lf / L, 0.0, 1.0)
    return fn


def exhaust_pulse_batch(eng: EngineParams, rpm, load):
    """Vectorised :func:`exhaust_pulse` over a batch of operating points.

    Every operating point shares the same event grid (the valve event duration
    depends only on the engine's cam timing, not on rpm/load), so the RK2
    integration runs once over arrays of shape (B,).  Returns a dict of arrays
    with leading axis B; keys mirror exhaust_pulse.
    """
    rpm = np.maximum(np.asarray(rpm, float).ravel(), 100.0)
    load = np.asarray(load, float).ravel()
    if getattr(eng, "source_model", "legacy") == "cylinder0d":
        from . import cylinder0d
        return cylinder0d.cylinder_cycle_batch(eng, rpm, load)
    B = rpm.size
    gamma = eng.gamma
    cv_ = ph.cv(gamma)
    cp_ = ph.cp(gamma)
    omega = rpm * 2.0 * np.pi / 60.0
    r_v = np.array([q[0] for q in eng.ve_curve], float)
    v_v = np.array([q[1] for q in eng.ve_curve], float)
    ve = np.interp(rpm, r_v, v_v)
    ve_n = ve / max(eng.ve_peak, 1e-6)
    p_port = ph.P_ATM + eng.p_back_bar * 1e5 * load
    f_load = eng.idle_load_floor + (1.0 - eng.idle_load_floor) * np.clip(load, 0.0, 1.0) ** 0.85
    vd = np.pi * eng.bore ** 2 / 4.0 * eng.stroke
    m0 = f_load * ve * ph.density(ph.P_ATM, eng.T_intake) * vd * eng.fuel_ratio
    T_part = eng.T_evo_part + eng.T_part_rpm_gain * ve_n * (eng.T_evo_wot - eng.T_evo_part)
    T_evo = T_part + load * ve_n * (eng.T_evo_wot - T_part)
    T_port = T_evo

    if eng.vanos_center and eng.dur_seat > 0:
        r = np.array([q[0] for q in eng.vanos_center], float)
        cc = np.array([q[1] for q in eng.vanos_center], float)
        centre = np.interp(rpm, r, cc)
        c0 = cc[0]
        rpm_blend = 0.85 * np.clip((rpm - 1200.0) / 3300.0, 0.0, 1.0)
        f_v = np.minimum(np.maximum(load * 1.25, rpm_blend), 1.0)
        centre = c0 + (centre - c0) * f_v
        phi_o = 360.0 - centre - 0.5 * eng.dur_seat
        phi_c = 360.0 - centre + 0.5 * eng.dur_seat
        dur = float(eng.dur_seat)
    else:
        phi_o = np.full(B, 180.0 - eng.evo_btdc)
        phi_c = np.full(B, 360.0 + eng.evc_atdc)
        dur = float(phi_c[0] - phi_o[0])

    n = int(np.ceil(dur / eng.dphi)) + 1
    dphi_e = dur / (n - 1)
    dth = np.radians(dphi_e)
    phi = phi_o[:, None] + np.arange(n, dtype=float)[None, :] * dphi_e

    m = np.empty((B, n))
    T = np.empty((B, n))
    mdot = np.zeros((B, n))
    mdot_out = np.zeros((B, n))
    mdot_in = np.zeros((B, n))
    m[:, 0] = m0
    T[:, 0] = T_evo

    port_area = np.pi * eng.ev_port_d ** 2 / 4.0
    lift_fn = cam_lift_fn_array(eng, dur)
    curtain = eng.n_ev * np.pi * eng.ev_diam
    dt_half = 0.5 * dth / omega

    def deriv(phi_k, mk, Tk):
        V = _cyl_vol_array(eng, phi_k)
        dVdth = _dv_dtheta_array(eng, phi_k)
        p = mk * ph.R_AIR * Tk / V
        u = (phi_k - phi_o) / dur
        lift = eng.ev_lift * lift_fn(u)
        area = np.minimum(curtain * lift, port_area) * eng.cd
        out_flow = p > p_port
        md_o = np.where(out_flow, orifice_mdot(p, Tk, p_port, area, 1.0, gamma), 0.0)
        md_i = np.where(out_flow, 0.0, orifice_mdot(p_port, T_port, p, area, 1.0, gamma))
        dVdt = dVdth * omega
        dUdt = -p * dVdt + md_i * cp_ * T_port - md_o * cp_ * Tk
        dmdt = md_i - md_o
        dTdt = (dUdt - cv_ * Tk * dmdt) / (mk * cv_)
        return dmdt, dTdt, md_o, md_i

    for k in range(n - 1):
        dm1, dT1, _, _ = deriv(phi[:, k], m[:, k], T[:, k])
        m_mid = m[:, k] + dt_half * dm1
        T_mid = T[:, k] + dt_half * dT1
        dm2, dT2, mo2, mi2 = deriv(phi[:, k] + 0.5 * dphi_e,
                                   np.maximum(m_mid, 1e-9), np.maximum(T_mid, 100.0))
        m[:, k + 1] = m[:, k] + dth / omega * dm2
        T[:, k + 1] = T[:, k] + dth / omega * dT2
        mdot[:, k] = mo2 - mi2
        mdot[:, k + 1] = mo2 - mi2
        mdot_out[:, k] = mo2
        mdot_out[:, k + 1] = mo2
        mdot_in[:, k] = mi2
        mdot_in[:, k + 1] = mi2

    dt = np.radians(dphi_e) / omega
    mass_cycle = np.sum(mdot * dt[:, None], axis=1)
    rho_port = ph.density(p_port, T_port)
    mode = getattr(eng, "source_flow", "clip")
    if mode == "net":
        m_ac = mdot
    elif mode == "out":
        m_ac = mdot_out
    else:
        m_ac = np.maximum(mdot, 0.0)
    udot = m_ac / rho_port[:, None]
    return {
        "phi": phi, "mdot": mdot, "mdot_out": mdot_out, "mdot_in": mdot_in,
        "udot": udot, "mass_cycle": mass_cycle,
        "T_port": T_port, "p_port": p_port, "rho_port": rho_port, "ve": ve,
        "phi_o": phi_o, "dphi": dphi_e, "n": n,
    }


def bank_source_batch(eng: EngineParams, rpm, load, pulse=None):
    """Vectorised :func:`bank_source` over a batch of operating points.

    Returns dict with 'U' (B, N/2+1) peak Fourier coefficients of the single
    cylinder port volume velocity, 'mdot_bank' (B,), 'T_port' (B,), plus the
    bank firing angles (identical for every point).
    """
    rpm = np.maximum(np.asarray(rpm, float).ravel(), 100.0)
    load = np.asarray(load, float).ravel()
    if pulse is None:
        pulse = exhaust_pulse_batch(eng, rpm, load)
    B = rpm.size
    dphi = eng.dphi
    N = int(round(720.0 / dphi))
    udot = np.zeros((B, N))
    mdot_g = np.zeros((B, N))
    w_p = pulse.get("dphi", dphi)
    for b in range(B):
        udot[b] = _scatter_grid(pulse["phi"][b], pulse["udot"][b], dphi, N, w_p)
        mdot_g[b] = _scatter_grid(pulse["phi"][b], pulse["mdot"][b], dphi, N, w_p)
    spec = np.fft.rfft(udot, axis=1) * 2.0 / N
    spec[:, 0] = 0.0
    tdc_deg, cyl_amp, tdc_b_deg, cyl_amp_b = bank_tdc(eng)
    mdot_bank = pulse["mass_cycle"] * len(eng.bank_a) * (rpm / 120.0)
    return {
        "U": spec, "N": N, "dphi": dphi, "mdot_bank": mdot_bank,
        "T_port": pulse["T_port"], "p_port": pulse["p_port"],
        "tdc_deg": tdc_deg, "cyl_amp": cyl_amp,
        "tdc_b_deg": tdc_b_deg, "cyl_amp_b": cyl_amp_b,
        "pulse": pulse, "udot_cycle": udot, "mdot_cycle": mdot_g,
    }


# ---------------------------------------------------------------------------
# Cycle-to-cycle stochasticity
# ---------------------------------------------------------------------------
def cycle_jitter(n_cycles: int, amp_half: float = 0.0, deg_half: float = 0.0,
                 seed: int = 7):
    """Per-cycle Gaussian jitter of the exhaust blowdown pulse.

    Consecutive firing cycles of a real engine never repeat exactly: residual
    gas fraction, mixture strength and scavenging vary from one 720 deg cycle to
    the next.  Each cycle therefore gets

    * a relative blowdown peak-pressure deviation (scales the whole pulse
      source -> all harmonics of that cycle), and
    * an exhaust-valve-opening timing deviation in crank degrees (phase-rotates
      the cycle's harmonics by exp(-j n 2 pi dtheta / 720)).

    Both are zero-mean Gaussians with sigma = half-width / 3 (the "+-3 sigma"
    convention), clipped to +-half-width, drawn from a seeded generator so a
    render is reproducible.

    Parameters
    ----------
    n_cycles : number of consecutive 720 deg cycles to draw.
    amp_half : half-width of the relative peak-pressure jitter (0.03 = +-3 %).
    deg_half : half-width of the EVO timing jitter in crank degrees (0.5).
    seed     : RNG seed.

    Returns
    -------
    (amp_dev, timing_deg) : float ndarrays of shape (n_cycles,)
    """
    rng = np.random.default_rng(int(seed))
    n = max(int(n_cycles), 1)
    if amp_half > 0.0:
        a = np.clip(rng.normal(0.0, amp_half / 3.0, n), -amp_half, amp_half)
    else:
        a = np.zeros(n)
    if deg_half > 0.0:
        d = np.clip(rng.normal(0.0, deg_half / 3.0, n), -deg_half, deg_half)
    else:
        d = np.zeros(n)
    return a, d

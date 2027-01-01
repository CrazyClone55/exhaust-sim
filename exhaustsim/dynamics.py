"""EngineLab Upgrade 4 slice 1 -- crankshaft angular-velocity dynamics.

The crank is one rigid inertia driven by the 0-D cylinder's gas torque:

    J_eff * domega/dt = sum_b T_gas(phi - phi_tdc,b ; rpm, load)
                        - T_fric(rpm) - T_load(omega, gear, ...)

    T_gas    per-cylinder gas torque (p - p_amb) dV/dtheta from
             ``mechanics.force_cycle`` on the 0-D cycle (``cylinder0d``), one
             720 deg trace per (rpm, load) operating point, summed over the
             firing TDC phases of ``source.bank_tdc`` (1-5-3-6-2-4, 120 deg).
    T_fric   Chen-Flynn FMEP(rpm) = (0.97 + 0.15 x + 0.05 x^2) bar, x = rpm/1000
             [estimated]; T_fric = FMEP * n_cyl * V_d / (4 pi), the same
             convention as the Upgrade 2 torque table (BMEP = IMEP_g - FMEP).
    T_load   dyno brake (speed-tracking up to a reference rpm(t), or a fixed
             brake torque) or the vehicle: aero + rolling + reflected inertia
             through gear ratio i_g, final drive i_f, tyre radius r, mass m.
    J_eff    J_flywheel + J_rotating (+ vehicle inertia reflected through the
             gear for the vehicle load model).

The integrator marches the crank in fixed *crank-angle* steps (0.25 deg,
midpoint torque), so the phase is exact and the cycle torque ripple is
resolved at every rpm.  The cycle torque trace is NOT re-solved per time step:
``GasTorqueMap`` tabulates it on an (rpm, load) grid, interpolates bilinearly
in (rpm, load) and periodically cubic in crank angle; the interpolation error
is measured by :func:`interpolation_error`.

``dynamic_schedule`` returns the standard frame schedule dict
``{"t", "rpm", "load", "gear"}`` that ``sweep.render`` / the web studio already
consume, so the JS side stays a pure consumer (no JS mirror of the integrator).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from . import mechanics
from . import cylinder0d
from .source import bank_tdc

# ---------------------------------------------------------------------------
# Constants and labels
# ---------------------------------------------------------------------------
# S54 dual-mass flywheel: 24.2 lb = 11.0 kg, 240 mm clutch [measured: motoiq
# "Project E46 M3 Part 13" / Turner Motorsport listing].  No published kg*m^2
# figure exists for the S54 part; the inertia is estimated from the mass at the
# rim and bracketed by published passenger-car DMF parameter sets (primary
# 0.075 + secondary 0.0125 kg*m^2, Chen 2021; 0.121 + 0.036, Chen 2019).
J_FLYWHEEL_DMF_KGM2 = 0.090    # [estimated] S54 stock dual-mass flywheel
J_ROTATING_KGM2 = 0.035        # [estimated] crank + rods/pistons + clutch disc
J_LIGHT_FLYWHEEL_KGM2 = 0.035  # [estimated] 5.3 kg single-mass (TTV Supalite)

FMEP_A_BAR, FMEP_B_BAR, FMEP_C_BAR = 0.97, 0.15, 0.05  # [estimated] Upgrade 2 law

# Vehicle defaults -- E46 M3 coupe (used only when the preset has no
# "vehicle" block; the stock preset has none).
MASS_KG = 1495.0          # [literature] E46 M3 EU kerb mass
CDA_M2 = 0.70             # [estimated] Cd 0.35 x frontal area 2.0 m^2
TYRE_RADIUS_M = 0.330     # [estimated] 255/40 R18 rear rolling radius
ROLL_COEFF = 0.011        # [literature] tyre rolling resistance, asphalt
DRIVETRAIN_EFF = 0.92     # [estimated] gearbox + final drive + driveshafts
WHEEL_INERTIA_KGM2 = 4.8  # [estimated] 4 wheels + brakes, total about the axle
RHO_AIR = 1.20
G_ACCEL = 9.81

PHI_STEP_DEG = 0.25     # integrator crank-angle step = torque-table grid
REFRESH_DEG = 5.0       # re-evaluate the (rpm, load) torque trace every N deg
REC_DT = 5e-5           # fine trace record interval [s]
GOV_HOLD = 1.0          # [estimated] idle/hold speed-hold gain on the dyno,
                        # N*m per rpm (20 kW power absorption per 100 rpm error
                        # at 3000 rpm) -- makes "idle" an active 870 rpm hold
DPHI_DEG = 0.25         # torque table grid [deg]

DEFAULT_RPMS = (750.0, 870.0, 1000.0, 1500.0, 2000.0, 3000.0, 4000.0, 5000.0,
                6000.0, 7000.0, 8000.0)
DEFAULT_LOADS = (0.0, 0.5, 1.0)


# ---------------------------------------------------------------------------
# Friction, inertia, preset helpers
# ---------------------------------------------------------------------------
def fmep_pa(rpm):
    """Chen-Flynn FMEP [Pa], the Upgrade 2 friction law (x = rpm / 1000)."""
    x = max(float(rpm), 0.0) / 1000.0
    return (FMEP_A_BAR + FMEP_B_BAR * x + FMEP_C_BAR * x * x) * 1e5


def displacement(eng):
    """Swept volume of one cylinder [m^3]."""
    return math.pi * eng.bore * eng.bore / 4.0 * eng.stroke


def torque_per_bar(eng):
    """N*m per bar of BMEP, whole engine: n_cyl * V_d / (4 pi)."""
    return eng.n_cyl * displacement(eng) / (4.0 * math.pi)


def friction_torque(eng, rpm):
    """Total crank friction torque [N*m] = FMEP * n_cyl * V_d / (4 pi)."""
    return fmep_pa(rpm) * torque_per_bar(eng)


def engine_inertia(params):
    """Crank inertia [kg*m^2] and its parts.

    Preset overrides (engine block): ``flywheel_inertia_kg_m2``,
    ``rotating_inertia_kg_m2`` or ``flywheel: "light"`` (single-mass 5.3 kg).
    """
    e = params.get("engine", {}) if isinstance(params, dict) else {}
    if "flywheel_inertia_kg_m2" in e:
        jf = float(e["flywheel_inertia_kg_m2"])
    elif str(e.get("flywheel", "")).lower() in ("light", "lw", "single_mass"):
        jf = J_LIGHT_FLYWHEEL_KGM2
    else:
        jf = J_FLYWHEEL_DMF_KGM2
    jr = float(e.get("rotating_inertia_kg_m2", J_ROTATING_KGM2))
    return jf + jr, {"flywheel_kgm2": jf, "rotating_kgm2": jr}


def vehicle_params(params):
    """Resolve the preset's vehicle block over the E46 M3 defaults."""
    v = params.get("vehicle", {}) if isinstance(params, dict) else {}
    return {"mass_kg": float(v.get("mass_kg", MASS_KG)),
            "cd_a_m2": float(v.get("cd_a_m2", CDA_M2)),
            "tyre_radius_m": float(v.get("tyre_radius_m", TYRE_RADIUS_M)),
            "roll_coeff": float(v.get("roll_coeff", ROLL_COEFF)),
            "drivetrain_eff": float(v.get("drivetrain_eff", DRIVETRAIN_EFF)),
            "wheel_inertia_kgm2": float(v.get("wheel_inertia_kgm2", WHEEL_INERTIA_KGM2))}


def gearbox(params):
    """(ratios, final_drive) from the preset; defaults = E46 M3 6MT."""
    g = params.get("gearbox", {}) if isinstance(params, dict) else {}
    ratios = [float(r) for r in g.get("ratios", [4.23, 2.53, 1.67, 1.23, 1.0, 0.83])]
    return ratios, float(g.get("final_drive", 3.62))


# ---------------------------------------------------------------------------
# Interpolation kernels
# ---------------------------------------------------------------------------
def _catmull(y0, y1, y2, y3, t):
    """Periodic Catmull-Rom value at fractional position t in [0, 1)."""
    return y1 + 0.5 * t * (y2 - y0 + t * (2.0 * y0 - 5.0 * y1 + 4.0 * y2 - y3
                                           + t * (3.0 * (y1 - y2) + y3 - y0)))


def _catmull_vec(tab, x):
    """Vectorised periodic Catmull-Rom on a uniform table, x in table bins."""
    n = tab.size
    i = np.floor(x).astype(int) % n
    t = x - np.floor(x)
    y0, y1 = tab[(i - 1) % n], tab[i]
    y2, y3 = tab[(i + 1) % n], tab[(i + 2) % n]
    return _catmull(y0, y1, y2, y3, t)


def _linear_vec(tab, x):
    """Vectorised periodic linear interpolation on a uniform table."""
    n = tab.size
    i = np.floor(x).astype(int) % n
    t = x - np.floor(x)
    return tab[i] + t * (tab[(i + 1) % n] - tab[i])


def _interp_row(grid, vals, x):
    """Linear interpolation of a pure-Python row with flat clamping."""
    n = len(grid)
    if x <= grid[0]:
        return vals[0]
    if x >= grid[-1]:
        return vals[-1]
    lo, hi = 0, n - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if grid[mid] <= x:
            lo = mid
        else:
            hi = mid
    return vals[lo] + (x - grid[lo]) / (grid[hi] - grid[lo]) * (vals[hi] - vals[lo])


# ---------------------------------------------------------------------------
# Cycle torque map
# ---------------------------------------------------------------------------
class GasTorqueMap:
    """Summed 720 deg gas torque trace of the engine on an (rpm, load) grid.

    One 0-D cycle (``cylinder0d.cylinder_cycle``) + ``mechanics.force_cycle``
    per grid node; each trace is summed over the firing TDC phases
    ``source.bank_tdc`` (fractional phases are cubic-resampled; exact for the
    even 120 deg firing of the default preset).  ``trace(rpm, load)`` returns
    the summed trace (N*m) by bilinear interpolation; ``mean_torque`` is the
    mean of that trace (exactly the bilinear interpolant of the node means).
    """

    def __init__(self, params, rpms=None, loads=None, dphi=DPHI_DEG, verbose=False):
        from .sweep import engine_from_dict
        self.params = params
        self.eng = engine_from_dict(params["engine"]) if isinstance(params, dict) else params
        self.dphi = float(dphi)
        self.N = int(round(720.0 / self.dphi))
        self.rpms = np.array(sorted(float(r) for r in
                                    (rpms if rpms is not None else DEFAULT_RPMS)))
        self.loads = np.array(sorted(float(l) for l in
                                     (loads if loads is not None else DEFAULT_LOADS)))
        if isinstance(params, dict):
            cfg = mechanics.config_from_params(params)
        else:
            cfg = mechanics.MechConfig(values=dict(mechanics.DEFAULTS))
        tdc = list(bank_tdc(self.eng)[0]) + list(bank_tdc(self.eng)[2])
        self.tdc_deg = [float(x) for x in tdc]
        self.S = np.zeros((len(self.rpms), len(self.loads), self.N))
        for i, rpm in enumerate(self.rpms):
            for j, load in enumerate(self.loads):
                cyc = cylinder0d.cylinder_cycle(self.eng, rpm, load)
                th, _fg, _fi, t_cyl = mechanics.force_cycle(self.eng, cyc, rpm, cfg,
                                                           dphi=self.dphi)
                if len(th) != self.N:  # pragma: no cover - defensive
                    raise RuntimeError(f"pressure_trace grid {len(th)} != {self.N}")
                self.S[i, j] = self._sum_cylinders(t_cyl, tdc, self.dphi)
                if verbose:
                    print(f"  torque map {rpm:.0f} rpm / load {load:.2f}: "
                          f"mean {self.S[i, j].mean():6.1f} N*m "
                          f"pp {self.S[i, j].max() - self.S[i, j].min():6.1f} N*m")
        self.mean = self.S.mean(axis=2)
        self.pp = self.S.max(axis=2) - self.S.min(axis=2)

    @staticmethod
    def _sum_cylinders(t_cyl, tdc, dphi):
        n = t_cyl.size
        out = np.zeros(n)
        for a in tdc:
            m = (float(a) / dphi) % n
            if abs(m - round(m)) < 1e-9:
                out += np.roll(t_cyl, int(round(m)) % n)
            else:
                out += _catmull_vec(t_cyl, (np.arange(n) - m) % n)
        return out

    def _bracket(self, grid, x):
        x = float(x)
        if x <= grid[0]:
            return 0, 0, 0.0
        if x >= grid[-1]:
            k = len(grid) - 1
            return k, k, 0.0
        i = int(np.searchsorted(grid, x, side="right")) - 1
        return i, i + 1, float((x - grid[i]) / (grid[i + 1] - grid[i]))

    def trace(self, rpm, load):
        """Summed gas torque trace (N,) on the 720 deg grid at (rpm, load)."""
        i0, i1, fr = self._bracket(self.rpms, rpm)
        j0, j1, fl = self._bracket(self.loads, load)
        return ((1 - fr) * (1 - fl) * self.S[i0, j0] + fr * (1 - fl) * self.S[i1, j0]
                + (1 - fr) * fl * self.S[i0, j1] + fr * fl * self.S[i1, j1])

    def mean_torque(self, rpm, load):
        """Mean indicated gas torque, whole engine [N*m], at (rpm, load)."""
        i0, i1, fr = self._bracket(self.rpms, rpm)
        j0, j1, fl = self._bracket(self.loads, load)
        return float((1 - fr) * (1 - fl) * self.mean[i0, j0]
                     + fr * (1 - fl) * self.mean[i1, j0]
                     + (1 - fr) * fl * self.mean[i0, j1]
                     + fr * fl * self.mean[i1, j1])

    def mean_row(self, load):
        """Pure-Python mean-torque row at fixed load for the inner loop.

        Returns ``(grid, values)``; linear interpolation reproduces
        :meth:`mean_torque` exactly for rows on the load grid.
        """
        j0, j1, fl = self._bracket(self.loads, load)
        row = [float((1.0 - fl) * self.mean[i, j0] + fl * self.mean[i, j1])
               for i in range(len(self.rpms))]
        return self.rpms.tolist(), row

    def torque_at(self, phi_deg, rpm, load):
        """Single-point gas torque [N*m] at crank phase ``phi_deg``."""
        tab = self.trace(rpm, load)
        x = (float(phi_deg) % 720.0) / self.dphi
        return float(_catmull_vec(tab, np.array([x]))[0])

    def ripple_peak_to_peak(self, rpm, load):
        """Peak-to-peak of the summed gas torque trace [N*m]."""
        tab = self.trace(rpm, load)
        return float(tab.max() - tab.min())


def interpolation_error(params, rpm, load, dphi=DPHI_DEG, dphi_ref=None):
    """Error of the cycle-torque interpolator against a finer trace.

    The table is built at ``dphi`` (the integrator grid); the reference trace is
    re-integrated at ``dphi_ref`` (default ``dphi / 4``) with the same 0-D
    cycle.  Returns RMS / max errors of the cubic and the linear interpolant
    relative to the reference, plus the mean error.
    """
    from .sweep import engine_from_dict
    dphi_ref = float(dphi_ref or dphi / 4.0)
    tm = GasTorqueMap(params, rpms=[rpm], loads=[load], dphi=dphi)
    eng = engine_from_dict(params["engine"]) if isinstance(params, dict) else params
    cyc = cylinder0d.cylinder_cycle(eng, rpm, load)
    cfg = mechanics.config_from_params(params) if isinstance(params, dict) \
        else mechanics.MechConfig(values=dict(mechanics.DEFAULTS))
    th, _fg, _fi, t_cyl = mechanics.force_cycle(eng, cyc, rpm, cfg, dphi=dphi_ref)
    ref = tm._sum_cylinders(t_cyl, tm.tdc_deg, dphi_ref)
    x = np.arange(ref.size) * (dphi_ref / dphi)
    tab = tm.trace(rpm, load)
    cub, lin = _catmull_vec(tab, x), _linear_vec(tab, x)
    pp = float(ref.max() - ref.min())
    out = {"rpm": float(rpm), "load": float(load), "dphi_deg": float(dphi),
           "dphi_ref_deg": dphi_ref, "peak_to_peak_nm": pp,
           "mean_ref_nm": float(ref.mean()), "mean_table_nm": float(tab.mean()),
           "mean_err_nm": float(abs(ref.mean() - tab.mean())),
           "cubic_rms_nm": float(np.sqrt(np.mean((cub - ref) ** 2))),
           "cubic_max_nm": float(np.max(np.abs(cub - ref))),
           "linear_rms_nm": float(np.sqrt(np.mean((lin - ref) ** 2))),
           "linear_max_nm": float(np.max(np.abs(lin - ref)))}
    out["cubic_rms_frac"] = out["cubic_rms_nm"] / max(pp, 1e-9)
    out["linear_rms_frac"] = out["linear_rms_nm"] / max(pp, 1e-9)
    return out


# ---------------------------------------------------------------------------
# Dynamic schedule events
# ---------------------------------------------------------------------------
# Event types (durations in s, angles in deg crank):
#   idle       throttle closed, dyno holds the idle rpm
#   hold       dyno speed-hold at ``rpm`` with throttle ``load``
#   pull       throttle ``load`` from the current rpm to ``rpm_to`` over ``dur``
#              with the dyno brake tracking a linear rpm ramp (default), or
#              ``load_model: "vehicle"``: fixed gear, aero + rolling + mass
#              reflected through the driveline (free acceleration)
#   lift       throttle to ``load`` (default 0 = overrun fuel cut), brake off:
#              the engine decelerates on its own friction/pumping
#   coast      free deceleration with throttle ``load`` and brake ``brake_nm``
#   upshift    ignition/torque cut for ``cut`` s with the clutch open
#              (freewheel), then the clutch pulls the rpm to the new gear's
#              wheel-matched speed over ``sync`` s, then a hold for the rest
#   downshift  clutch open, throttle blip ``blip`` (default 1.0) free-revving
#              the engine to ``rpm_to`` (default the new gear's wheel-matched
#              speed), then throttle closed and the rpm held at the target
EVENT_TYPES = ("idle", "hold", "pull", "lift", "coast", "upshift", "downshift")
_ALIASES = {"liftoff": "lift", "lift-off": "lift", "blip": "downshift",
            "revmatch": "downshift", "rev-match": "downshift"}


def normalize_events(events, params, gear=3, cut_ms=80.0, sync_ms=120.0):
    """Fill defaults and resolve gear ratios for a dynamic event list.

    Returns a new list of event dicts with ``t0``/``t1`` and the resolved
    throttle ``load``, gear and ratio fields.  Raises ValueError on an unknown
    type or a non-positive duration.
    """
    eng = params.get("engine", {}) if isinstance(params, dict) else {}
    idle_rpm = float(eng.get("idle_rpm", 870.0))
    redline = float(eng.get("redline_rpm", 8000.0))
    ratios, _final_drive = gearbox(params)

    def num(x, default):
        return default if x is None else float(x)

    out, t0, g = [], 0.0, int(gear)
    for raw in events:
        k = str(raw.get("type", "")).lower().replace("_", "-")
        k = _ALIASES.get(k, k)
        if k not in EVENT_TYPES:
            raise ValueError(f"unknown dynamic event {raw.get('type')!r}")
        ev = {"type": k, "gear_from": g}
        if k == "idle":
            ev.update(dur=num(raw.get("dur"), 2.0), rpm=num(raw.get("rpm"), idle_rpm),
                      load=num(raw.get("load"), 0.0), gear=g)
        elif k == "hold":
            ev.update(dur=num(raw.get("dur"), 1.0), rpm=num(raw.get("rpm"), 3000.0),
                      load=num(raw.get("load"), 0.3), gear=g)
        elif k == "pull":
            ev.update(dur=num(raw.get("dur"), 5.0), load=num(raw.get("load"), 1.0),
                      rpm_to=num(raw.get("rpm_to"), redline),
                      load_model=str(raw.get("load_model", raw.get("load-model", "dyno"))),
                      gear=int(raw.get("gear", g)))
        elif k in ("lift", "coast"):
            ev.update(dur=num(raw.get("dur"), 1.0), load=num(raw.get("load"), 0.0),
                      brake_nm=num(raw.get("brake_nm"), 0.0),
                      load_model=str(raw.get("load_model", "dyno")),
                      gear=int(raw.get("gear", g)))
        elif k == "upshift":
            cut, sync = num(raw.get("cut"), cut_ms / 1000.0), num(raw.get("sync"), sync_ms / 1000.0)
            dur = num(raw.get("dur"), cut + sync + 0.05)
            if dur < cut + sync - 1e-9:
                raise ValueError(f"upshift dur {dur} < cut {cut} + sync {sync}")
            gnew = int(raw.get("gear", g + 1))
            ev.update(dur=dur, cut=cut, sync=sync, gear=gnew, load=num(raw.get("load"), 0.0),
                      ratio_from=ratios[g - 1] if 1 <= g <= len(ratios) else 1.0,
                      ratio_to=ratios[gnew - 1] if 1 <= gnew <= len(ratios) else 1.0)
        elif k == "downshift":
            gnew = int(raw.get("gear", g - 1))
            ev.update(dur=num(raw.get("dur"), 0.45), cut=num(raw.get("cut"), 0.03), gear=gnew,
                      blip=num(raw.get("blip"), 1.0),
                      rpm_to=None if raw.get("rpm_to") is None else float(raw["rpm_to"]),
                      ratio_from=ratios[g - 1] if 1 <= g <= len(ratios) else 1.0,
                      ratio_to=ratios[gnew - 1] if 1 <= gnew <= len(ratios) else 1.0)
        if ev["dur"] <= 0:
            raise ValueError(f"dynamic event {k} has non-positive dur {ev['dur']}")
        ev["t0"], ev["t1"] = t0, t0 + ev["dur"]
        t0 += ev["dur"]
        if k != "lift" and k != "coast":
            g = ev["gear"]
        out.append(ev)
    return out


def sched_dynamic_pull(params, rpm0=None, rpm1=None, dur=6.0, load=1.0, gear=3,
                       idle_dur=0.0):
    """Dynamic dyno pull: optional idle hold, then a throttle ramp to ``rpm1``.

    The pull starts from whatever rpm the engine has at that moment (the idle
    rpm after an idle hold, or the integrator's initial ``rpm0``).
    """
    eng = params.get("engine", {})
    red = float(eng.get("redline_rpm", 8000.0))
    ev = []
    if idle_dur > 0:
        ev.append({"type": "idle", "dur": float(idle_dur), "load": 0.0})
    ev.append({"type": "pull", "dur": float(dur), "rpm_to": float(rpm1 or red),
               "load": float(load), "gear": int(gear)})
    return ev


def sched_dynamic_default(params, rpm0=None, rpm1=None, dur=5.0, load=1.0, gear=3,
                          idle_dur=1.0, lift_dur=0.8):
    """idle -> pull -> lift-off: the default ``--schedule dynamic`` script."""
    eng = params.get("engine", {})
    red, idle = float(eng.get("redline_rpm", 8000.0)), float(eng.get("idle_rpm", 870.0))
    r0 = float(rpm0) if rpm0 else idle
    ev = [{"type": "idle", "dur": float(idle_dur), "rpm": idle, "load": 0.0}]
    if abs(r0 - idle) > 1e-6:
        ev.append({"type": "pull", "dur": 0.4, "rpm_to": r0, "load": load, "gear": gear})
    ev.append({"type": "pull", "dur": float(dur), "rpm_to": float(rpm1 or red),
               "load": float(load), "gear": gear})
    if lift_dur > 0:
        ev.append({"type": "lift", "dur": float(lift_dur), "load": 0.0})
    return ev


# ---------------------------------------------------------------------------
# Integrator
# ---------------------------------------------------------------------------
@dataclass
class DynResult:
    """Fine integration trace + bookkeeping of one dynamic run."""
    t: np.ndarray
    omega: np.ndarray
    rpm: np.ndarray
    phase_deg: np.ndarray
    load: np.ndarray
    gear: np.ndarray
    t_ind: np.ndarray
    t_fric: np.ndarray
    t_load: np.ndarray
    j_eff: np.ndarray
    events: list = field(default_factory=list)
    meta: dict = field(default_factory=dict)

    def frames(self, frame_dt=0.02):
        """Standard frame schedule dict {"t","rpm","load","gear"} at ``frame_dt``.

        Same sampling convention as ``sweep.make_schedule``: frames at
        k*frame_dt for k = 0..N-1 plus a final sample at the exact end time.
        The frame rpm is the instantaneous (ripple-carrying) crank speed, so
        the ripple is present in the schedule (and thus in the synthesized
        audio) up to the frame-rate Nyquist limit.
        """
        t_end = float(self.t[-1])
        n = max(1, int(round(t_end / frame_dt)))
        tf = np.append(np.arange(n) * frame_dt, t_end)
        idx = np.clip(np.searchsorted(self.t, tf, side="right") - 1, 0, len(self.t) - 1)
        # frame rpm = mean of the instantaneous trace over the frame interval
        # (the ripple itself travels in ``fine`` so it is not aliased)
        I = np.concatenate([[0.0], np.cumsum(0.5 * (self.rpm[1:] + self.rpm[:-1])
                                            * np.diff(self.t))])
        i0 = np.searchsorted(self.t, tf, side="left")
        i1 = np.clip(np.searchsorted(self.t, tf[1:], side="left"), 1, len(self.t) - 1)
        rf = np.empty(tf.size)
        for k in range(n):
            dt_ = self.t[i1[k]] - self.t[i0[k]]
            rf[k] = (I[i1[k]] - I[i0[k]]) / dt_ if dt_ > 0 else self.rpm[i0[k]]
        rf[-1] = self.rpm[-1]
        return {"t": tf, "rpm": rf,
                "load": self.load[idx].astype(float),
                "gear": self.gear[idx].astype(int)}

    def fine_trace(self, dt=0.0005):
        """Instantaneous rpm trace on a uniform ``dt`` grid for the synth."""
        n = max(2, int(math.ceil(float(self.t[-1]) / dt)) + 1)
        tf = np.arange(n) * dt
        rf = np.interp(tf, self.t, self.rpm)
        return {"dt": float(dt), "rpm": [round(float(v), 2) for v in rf]}


class _March:
    """Mutable integrator state shared by the segment marches."""

    def __init__(self, tmap, eng, J, h_deg, refresh_deg, rec_dt, gov, rec, work):
        self.tmap, self.eng, self.J = tmap, eng, J
        self.h_deg, self.h_rad = float(h_deg), math.radians(h_deg)
        self.refresh_deg, self.rec_dt, self.gov = float(refresh_deg), float(rec_dt), float(gov)
        # N*m per bar of FMEP (the inner loop uses the bar polynomial)
        self.kf = torque_per_bar(eng) * 1e5
        self.rec, self.work = rec, work
        self.omega, self.phi, self.t = 0.0, 0.0, 0.0
        self.t_rec = -1.0

    def record(self, load, gear, ti, tf_, tb, je):
        r = self.rec
        r[0].append(self.t); r[1].append(self.omega); r[2].append(self.phi)
        r[3].append(load); r[4].append(gear); r[5].append(ti); r[6].append(tf_)
        r[7].append(tb); r[8].append(je); r[9].append(self.omega * 30.0 / math.pi)

    def segment(self, t_end, mode, load, gear, *, ra=0.0, rate=0.0, alpha_ref=0.0,
                brake_nm=0.0, stop_rpm=None, veh=None, tab=None, gov=None):
        """March one constant-law segment until ``t_end`` (or ``stop_rpm``).

        mode: "track"   dyno brake torque that tracks rpm_ref(t) = ra + rate*(t-t0)
                        (ra/rate in rpm, rpm/s), brake = T_mean(rpm_ref, load)
                        - T_fric(rpm_ref) - J*alpha_ref + gov*(rpm - rpm_ref)
              "fixed"   constant brake torque ``brake_nm``
              "vehicle" aero + rolling drag, reflected inertia in J
        """
        tmap, eng, J, kf = self.tmap, self.eng, self.J, self.kf
        h_deg, h_rad, dphi, N = self.h_deg, self.h_rad, tmap.dphi, tmap.N
        omega, phi, t, t_rec = self.omega, self.phi, self.t, self.t_rec
        t0 = t
        gov = self.gov if gov is None else float(gov)
        A, B, C = FMEP_A_BAR, FMEP_B_BAR, FMEP_C_BAR
        if tab is None:
            tab = tmap.trace(omega * 30.0 / math.pi, load).tolist()
        phi_next = phi
        tb0, r_ref = 0.0, ra
        row = None
        if mode == "track":
            row = tmap.mean_row(load)
        if mode == "vehicle":
            kv, kt, fa, fr, j_ev = veh
        else:
            j_ev = J
        rpm_lo = rpm_hi = omega * 30.0 / math.pi
        tb_lo = tb_hi = 0.0
        n = 0
        while t < t_end - 1e-12:
            rpm = omega * 30.0 / math.pi
            if phi >= phi_next:
                phi_next = phi + self.refresh_deg
                if mode != "vehicle":
                    tab = tmap.trace(rpm, load).tolist()
                if mode == "track":
                    r_ref = ra + rate * (t - t0)
                    tb0 = (_interp_row(row[0], row[1], r_ref)
                           - (A + B * r_ref / 1000.0 + C * (r_ref / 1000.0) ** 2) * kf
                           - J * alpha_ref)
            x = ((phi + 0.5 * h_deg) % 720.0) / dphi
            i0 = int(x) % N
            tp = x - int(x)
            ti = _catmull(tab[i0 - 1 if i0 else N - 1], tab[i0],
                          tab[i0 + 1 if i0 + 1 < N else 0],
                          tab[i0 + 2 if i0 + 2 < N else i0 + 2 - N], tp)
            xr = rpm / 1000.0
            tf_ = (A + B * xr + C * xr * xr) * kf
            if mode == "track":
                tb = tb0 + gov * (rpm - r_ref)
            elif mode == "fixed":
                tb = brake_nm
            else:
                v = omega * kv
                tb = (fa * v * abs(v) + fr) * kt
            alpha = (ti - tf_ - tb) / j_ev
            dt = h_rad / omega
            omega += alpha * dt
            if omega < 0.5:
                omega = 0.5
            phi += h_deg          # cumulative crank angle (unwrapped)
            t += dt
            n += 1
            self.work["ind"] += ti * h_rad
            self.work["fric"] += tf_ * h_rad
            self.work["load"] += tb * h_rad
            if t - t_rec >= self.rec_dt:
                t_rec = t
                self.t, self.omega = t, omega
                self.record(load, gear, ti, tf_, tb, j_ev)
            if rpm < rpm_lo:
                rpm_lo = rpm
            if rpm > rpm_hi:
                rpm_hi = rpm
            if tb < tb_lo:
                tb_lo = tb
            if tb > tb_hi:
                tb_hi = tb
            if stop_rpm is not None and omega * 30.0 / math.pi >= stop_rpm:
                break
        self.omega, self.phi, self.t, self.t_rec = omega, phi, t, t_rec
        return {"t0": t0, "t1": t, "steps": n, "rpm_min": rpm_lo, "rpm_max": rpm_hi,
                "rpm_end": omega * 30.0 / math.pi, "brake_min": tb_lo, "brake_max": tb_hi}


def integrate(params, events, rpm0=None, gear=3, tmap=None, j_scale=1.0,
              phi_step_deg=PHI_STEP_DEG, refresh_deg=REFRESH_DEG, rec_dt=REC_DT,
              gov=0.0, cut_ms=80.0, sync_ms=120.0, verbose=False):
    """March the crank speed through a list of dynamic events.

    Returns a :class:`DynResult` with the fine (t, rpm) trace and the energy
    bookkeeping (indicated / friction / load work, KE change).
    """
    from .sweep import engine_from_dict
    eng = engine_from_dict(params["engine"]) if isinstance(params, dict) else params
    idle = float(params.get("engine", {}).get("idle_rpm", 870.0)) if isinstance(params, dict) else 870.0
    if tmap is None:
        tmap = GasTorqueMap(params)
    j_eng, jparts = engine_inertia(params)
    J = j_eng * float(j_scale)
    evs = normalize_events(events, params, gear=gear, cut_ms=cut_ms, sync_ms=sync_ms)
    if rpm0 is None:
        first = evs[0]
        rpm0 = first.get("rpm", idle) if first["type"] in ("idle", "hold") else idle
    veh_p = vehicle_params(params)
    ratios, final_drive = gearbox(params)
    rec: list[list[float]] = [[] for _ in range(10)]
    work = {"ind": 0.0, "fric": 0.0, "load": 0.0}
    M = _March(tmap, eng, J, phi_step_deg, refresh_deg, rec_dt, gov, rec, work)
    M.omega = float(rpm0) * math.pi / 30.0
    M.t = 0.0
    ke0 = 0.5 * J * M.omega ** 2
    M.record(float(evs[0].get("load", 0.0)), evs[0]["gear_from"], 0.0, 0.0, 0.0, J)
    ev_info = []

    def veh_tuple(g):
        i_ratio = ratios[int(g) - 1] * final_drive
        r = veh_p["tyre_radius_m"]
        m_eff = veh_p["mass_kg"] + veh_p["wheel_inertia_kgm2"] / (r * r)
        j_veh = m_eff * r * r / (i_ratio * i_ratio * veh_p["drivetrain_eff"])
        kv = r / i_ratio
        kt = kv / veh_p["drivetrain_eff"]
        return (kv, kt, 0.5 * RHO_AIR * veh_p["cd_a_m2"],
                veh_p["roll_coeff"] * veh_p["mass_kg"] * G_ACCEL, J + j_veh)

    for ev in evs:
        kind, t_end = ev["type"], ev["t1"]
        segs = []
        rpm_ev_start = M.omega * 30.0 / math.pi
        if kind in ("idle", "hold"):
            segs.append(M.segment(t_end, "track", ev["load"], ev["gear"],
                                  ra=float(ev["rpm"]), rate=0.0, gov=GOV_HOLD,
                                  tab=tmap.trace(float(ev["rpm"]), ev["load"]).tolist()))
            note = f"hold {ev['rpm']:.0f} rpm load {ev['load']:.2f}"
        elif kind == "pull" and ev["load_model"] == "vehicle":
            segs.append(M.segment(t_end, "vehicle", ev["load"], ev["gear"],
                                  veh=veh_tuple(ev["gear"])))
            note = f"vehicle pull gear {ev['gear']} load {ev['load']:.2f}"
        elif kind == "pull":
            ra = M.omega * 30.0 / math.pi
            rate = (float(ev["rpm_to"]) - ra) / (ev["t1"] - M.t)
            segs.append(M.segment(t_end, "track", ev["load"], ev["gear"], ra=ra, rate=rate,
                                  alpha_ref=rate * math.pi / 30.0))
            note = f"pull {ra:.0f}->{ev['rpm_to']:.0f} rpm load {ev['load']:.2f}"
        elif kind in ("lift", "coast"):
            if ev["load_model"] == "vehicle":
                segs.append(M.segment(t_end, "vehicle", ev["load"], ev["gear"],
                                      veh=veh_tuple(ev["gear"])))
            else:
                segs.append(M.segment(t_end, "fixed", ev["load"], ev["gear"],
                                      brake_nm=ev["brake_nm"],
                                      tab=tmap.trace(M.omega * 30.0 / math.pi,
                                                     ev["load"]).tolist()))
            note = f"free decel load {ev['load']:.2f}"
        elif kind == "upshift":
            g_from, g_new = ev["gear_from"], ev["gear"]
            rpm_before = M.omega * 30.0 / math.pi
            rpm_target = rpm_before * ev["ratio_to"] / ev["ratio_from"]
            t_cut = M.t + ev["cut"]
            segs.append(M.segment(t_cut, "fixed", ev["load"], g_from, brake_nm=0.0,
                                  tab=tmap.trace(rpm_before, ev["load"]).tolist()))
            rpm_cut_end = M.omega * 30.0 / math.pi
            t_sync = min(t_cut + ev["sync"], t_end)
            if t_sync > M.t:
                sdur = t_sync - M.t
                rate = (rpm_target - rpm_cut_end) / sdur
                segs.append(M.segment(t_sync, "track", 0.0, g_new, ra=rpm_cut_end, rate=rate,
                                      alpha_ref=rate * math.pi / 30.0,
                                      tab=tmap.trace(rpm_cut_end, 0.0).tolist()))
            if t_end > M.t:
                segs.append(M.segment(t_end, "track", 0.0, g_new,
                                      ra=float(rpm_target), rate=0.0,
                                      tab=tmap.trace(rpm_target, 0.0).tolist()))
            note = (f"cut {ev['cut'] * 1000:.0f} ms gear {g_from}->{g_new}, "
                    f"sync {rpm_cut_end:.0f}->{rpm_target:.0f} rpm")
        elif kind == "downshift":
            g_from, g_new = ev["gear_from"], ev["gear"]
            rpm_before = M.omega * 30.0 / math.pi
            r_tgt = ev["rpm_to"] if ev["rpm_to"] is not None else \
                rpm_before * ev["ratio_to"] / ev["ratio_from"]
            r_tgt = float(r_tgt)
            t_blip_end = t_end - ev["cut"]
            s1 = M.segment(t_blip_end, "fixed", ev["blip"], g_from, brake_nm=0.0,
                           stop_rpm=r_tgt,
                           tab=tmap.trace(rpm_before, ev["blip"]).tolist())
            segs.append(s1)
            if t_end > M.t:
                segs.append(M.segment(t_end, "track", 0.0, g_new, ra=r_tgt, rate=0.0,
                                      tab=tmap.trace(r_tgt, 0.0).tolist()))
            note = (f"blip {rpm_before:.0f}->{r_tgt:.0f} rpm gear {g_from}->{g_new} "
                    f"({M.omega * 30.0 / math.pi:.0f} rpm at end of blip)")
        vi = lambda x, n=1: round(float(x), n)
        ev_info.append({"type": kind, "t0": vi(ev["t0"], 4), "t1": vi(M.t, 4),
                        "dur": vi(M.t - ev["t0"], 4), "load": vi(ev.get("load", 0.0), 3),
                        "gear_from": ev["gear_from"], "gear": ev["gear"],
                        "rpm_start": vi(rpm_ev_start), "rpm_end": vi(M.omega * 30.0 / math.pi),
                        "rpm_min": vi(min(s["rpm_min"] for s in segs)),
                        "rpm_max": vi(max(s["rpm_max"] for s in segs)),
                        "brake_min_nm": vi(min(s["brake_min"] for s in segs)),
                        "brake_max_nm": vi(max(s["brake_max"] for s in segs)),
                        "steps": int(sum(s["steps"] for s in segs)), "note": note})
        if verbose:
            e = ev_info[-1]
            print(f"  [{kind:9s}] {e['t0']:6.2f}-{e['t1']:6.2f}s  rpm "
                  f"{e['rpm_min']:6.0f}..{e['rpm_max']:6.0f} (end {e['rpm_end']:6.0f})  "
                  f"brake [{e['brake_min_nm']:6.0f},{e['brake_max_nm']:6.0f}] N*m  {note}")

    arr = [np.array(r, dtype=float) for r in rec]
    t_arr, omega_arr, phi_arr, load_arr, gear_arr, ti_arr, tf_arr, tb_arr, je_arr, rpm_arr = arr
    ke1 = 0.5 * J * M.omega ** 2
    meta = {
        "events": ev_info,
        "j_engine_kgm2": round(j_eng, 4), "j_parts": jparts, "j_scale": j_scale,
        "rpm_start": round(float(rpm_arr[0]), 2), "rpm_end": round(float(rpm_arr[-1]), 2),
        "rpm_min": round(float(rpm_arr.min()), 2), "rpm_max": round(float(rpm_arr.max()), 2),
        "duration_s": round(float(t_arr[-1]), 4),
        "work_ind_J": round(float(work["ind"]), 3),
        "work_fric_J": round(float(work["fric"]), 3),
        "work_load_J": round(float(work["load"]), 3),
        "ke_start_J": round(float(ke0), 3), "ke_end_J": round(float(ke1), 3),
        "energy_residual_J": round(float(ke1 - ke0 - (work["ind"] - work["fric"]
                                                      - work["load"])), 3),
    }
    return DynResult(t=t_arr, omega=omega_arr, rpm=rpm_arr, phase_deg=phi_arr,
                     load=load_arr, gear=gear_arr, t_ind=ti_arr, t_fric=tf_arr,
                     t_load=tb_arr, j_eff=je_arr, events=evs, meta=meta)


def dynamic_schedule(params, events, frame_dt=0.02, rpm0=None, gear=3, tmap=None,
                     j_scale=1.0, gov=0.0, cut_ms=80.0, sync_ms=120.0, verbose=False,
                     meta_out=None):
    """Integrate omega(t) and return the standard frame schedule dict.

    The returned dict has ``t``, ``rpm``, ``load``, ``gear`` (numpy arrays) plus
    ``"dynamic"`` = a JSON-safe summary (events, energy bookkeeping).  The frame
    schedule is exactly what ``sweep.render`` consumes for any other schedule
    kind, so no JS change is needed on the studio side.
    """
    res = integrate(params, events, rpm0=rpm0, gear=gear, tmap=tmap, j_scale=j_scale,
                    gov=gov, cut_ms=cut_ms, sync_ms=sync_ms, verbose=verbose)
    sched = res.frames(frame_dt)
    sched["fine"] = res.fine_trace()
    summary = {"mode": "dynamic", "frame_dt": frame_dt, **res.meta}
    rip = []
    for e in res.meta["events"]:
        if e["type"] in ("idle", "hold") and e["dur"] >= 0.2:
            w0 = e["t0"] + min(0.3, 0.25 * e["dur"])
            st = ripple_stats(res.t, res.rpm, win=(w0, e["t1"]))
            if st:
                rip.append({"event": e["type"], "t0": e["t0"], "t1": e["t1"], **st})
    summary["ripple"] = rip
    sched["dynamic"] = summary
    if meta_out is not None:
        meta_out.update(summary)
    return sched


# ---------------------------------------------------------------------------
# Ripple analysis (idle lope, firing-order jitter)
# ---------------------------------------------------------------------------
def ripple_stats(t, rpm, n_cyl=6, win=None):
    """Crank-speed ripple statistics of a (t, rpm) trace.

    Returns the peak-to-peak rpm, the rpm at the firing instants (one per
    720/n_cyl deg of crank), the per-firing swing (Delta rpm = max - min of
    the firing-instant speeds and the mean |step| between firings), the
    dominant modulation frequency of rpm(t), and the resulting instantaneous
    frequency modulation of the cycle frequency f_c = rpm/120 and of the
    firing harmonic (order n_cyl/2 per rev).
    """
    t = np.asarray(t, float)
    rpm = np.asarray(rpm, float)
    if win is not None:
        sel = (t >= win[0]) & (t <= win[1])
        t, rpm = t[sel], rpm[sel]
    if t.size < 8:
        return {}
    mean = float(rpm.mean())
    tu = np.linspace(t[0], t[-1], max(64, int((t[-1] - t[0]) * 2000)))
    ru = np.interp(tu, t, rpm) - mean
    n = ru.size
    w = np.hanning(n)
    F = np.abs(np.fft.rfft(ru * w)) * (2.0 / w.sum())
    f = np.fft.rfftfreq(n, tu[1] - tu[0])
    F[0] = 0.0
    k = int(np.argmax(F)) if n > 2 else 0
    f_dom = float(f[k]) if k else 0.0
    # firing-instant speeds: crank phase integrated from omega
    phi = np.concatenate([[0.0], np.cumsum(0.5 * (rpm[1:] + rpm[:-1]) * (t[1:] - t[:-1]))]) \
        * math.pi / 30.0 * 180.0 / math.pi
    step = 720.0 / n_cyl
    marks = np.arange(math.floor(phi[0] / step) * step, phi[-1], step)
    rpm_fire = np.interp(marks, phi, rpm)
    d_fire = np.diff(rpm_fire) if rpm_fire.size > 1 else np.array([0.0])
    # swing *inside* each firing interval (one 720/n_cyl bout of crank)
    wi = np.interp(marks, phi, t)
    pps = []
    for a_, b_ in zip(wi[:-1], wi[1:]):
        sel_ = (t >= a_) & (t <= b_)
        if sel_.sum() > 3:
            pps.append(rpm[sel_].max() - rpm[sel_].min())
    sw_pp = float(np.mean(pps)) if pps else 0.0
    pp = float(rpm.max() - rpm.min())
    f_c = mean / 120.0
    order_fire = float(n_cyl)             # firings per 720 deg cycle (n_cyl/2 per rev)
    top = np.argsort(-F)[:5]
    return {
        "mean_rpm": round(mean, 2),
        "rpm_pp": round(pp, 2),
        "rpm_rms": round(float(np.sqrt(np.mean(ru ** 2))), 2),
        "firing_instants": int(rpm_fire.size),
        "rpm_fire_pp": round(float(rpm_fire.max() - rpm_fire.min()) if rpm_fire.size else 0.0, 2),
        "firing_swing_mean_abs": round(float(np.mean(np.abs(d_fire))), 2),
        "firing_swing_max": round(float(np.max(np.abs(d_fire))), 2),
        "firing_swing_pp_mean": round(sw_pp, 2),
        "firing_swing_pp_max": round(float(np.max(pps)) if pps else 0.0, 2),
        "f_mod_hz": round(f_dom, 2),
        "f_cycle_hz": round(f_c, 2),
        "f_firing_hz": round(f_c * order_fire, 2),
        "df_cycle_hz": round(pp / 120.0, 3),
        "fire_per_rev": n_cyl / 2.0,
        "df_firing_hz": round(pp / 120.0 * order_fire, 3),
        "fm_index_firing": round((pp / 120.0 * order_fire) / max(f_dom, 1e-9), 3),
        "ripple_spectrum_top_hz": [round(float(f[i]), 2) for i in top],
        "ripple_spectrum_top_amp": [round(float(F[i]), 2) for i in top],
    }

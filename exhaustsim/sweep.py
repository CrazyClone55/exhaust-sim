"""Schedules (rpm/load vs time) and time-domain rendering of a sweep."""
from __future__ import annotations

from dataclasses import dataclass, field
import os
import sys as _sys
import time
import numpy as np

from . import physics as ph
from .source import EngineParams, bank_source, bank_source_batch, cycle_jitter
from .geometry import OpPoint, build_network, cooling_length
from .network import compute_response
from .batched import transfer_batch


# ----------------------------------------------------------------------------
# Engine params from the JSON preset
# ----------------------------------------------------------------------------
def engine_from_dict(d: dict) -> EngineParams:
    ev = d.get("ev", {})
    iv = d.get("intake", {})
    kw = dict(
        n_cyl=d.get("cylinders", 6),
        bore=d.get("bore_mm", 87.0) * 1e-3,
        stroke=d.get("stroke_mm", 91.0) * 1e-3,
        rod_ratio=d.get("rod_ratio", 1.57),
        cr=d.get("cr", 11.5),
        firing_order=tuple(d.get("firing_order", [1, 5, 3, 6, 2, 4])),
        bank_a=tuple(d.get("bank_a", [1, 2, 3])),
        idle_rpm=d.get("idle_rpm", 850),
        redline_rpm=d.get("redline_rpm", 8000),
        ev_lift=ev.get("lift_mm", 9.5) * 1e-3,
        ev_diam=ev.get("diam_mm", 33.0) * 1e-3,
        ev_port_d=ev.get("port_mm", 38.0) * 1e-3,
        evo_btdc=ev.get("evo_btdc", 42.0),
        evc_atdc=ev.get("evc_atdc", 18.0),
        cd=ev.get("cd", 0.62),
        lift_power=ev.get("lift_power", 0.9),
        n_ev=ev.get("n_valves", 2),
        flank_v=ev.get("flank_v", 0.22),
        flank_ramp_deg=ev.get("flank_ramp_deg", 48.0),
        dur_seat=ev.get("dur_seat", 0.0),
        vanos_center=[tuple(x) for x in ev.get("vanos_center_btdc", [])],
        T_intake=d.get("T_intake_K", 298.0),
        fuel_ratio=d.get("fuel_ratio", 1.06),
        idle_load_floor=d.get("idle_load_floor", 0.22),
        T_evo_wot=d.get("T_evo_wot_K", 1150.0),
        T_evo_part=d.get("T_evo_part_K", 650.0),
        T_part_rpm_gain=d.get("T_part_rpm_gain", 0.0),
        source_flow=d.get("source_flow", "clip"),
        source_model=d.get("source_model", "cylinder0d"),
        p_back_bar=d.get("p_back_bar", 0.08),
        ve_curve=[tuple(x) for x in d.get("ve_curve", [[1000, 0.85], [4000, 1.0], [8000, 0.95]])],
        ve_peak=d.get("ve_peak", 1.0),
        torque_nm=[tuple(x) for x in d.get("torque_nm", [])],
        firing_dispersion_deg=d.get("firing_dispersion_deg", 0.0),
        firing_dispersion_amp=d.get("firing_dispersion_amp", 0.0),
        dphi=d.get("dphi", 0.25),
        intake_model=d.get("intake_model", iv.get("model", "static")),
        itb=bool(iv.get("itb", True)),
        plenum_l=float(iv.get("plenum_l", 0.0)),
        runner_len=iv.get("runner_len_mm", 300.0) * 1e-3,
        runner_d=iv.get("runner_d_mm", 50.0) * 1e-3,
        flap=bool(iv.get("flap", False)),
        runner_len_short=iv.get("runner_len_short_mm", 250.0) * 1e-3,
        flap_open_rpm=float(iv.get("flap_open_rpm", 4100.0)),
        flap_close_rpm=float(iv.get("flap_close_rpm", 3750.0)),
        airbox_l=float(iv.get("airbox_l", 0.0)),
        iv_dur=iv.get("dur_deg", 250.0),
        iv_lift=iv.get("lift_mm", 10.5) * 1e-3,
        iv_diam=iv.get("diam_mm", 35.0) * 1e-3,
        iv_port_d=iv.get("port_mm", 45.0) * 1e-3,
        n_iv=int(iv.get("n_valves", 2)),
        iv_cd=iv.get("cd", 0.62),
        iv_lift_power=iv.get("lift_power", 1.5),
        iv_flank_v=iv.get("flank_v", 0.22),
        iv_flank_ramp_deg=iv.get("flank_ramp_deg", 48.0),
        ivc_deg=iv.get("ivc_deg", 588.0),
    )
    return EngineParams(**kw)


# ----------------------------------------------------------------------------
# Schedules
# ----------------------------------------------------------------------------
# Per-frame rpm-change guard for make_schedule (finding A, part 2).  Only
# very fast segments are subdivided: when |d rpm| / dur exceeds
# RAMP_RATE_LIMIT_RPM_S, the segment is resampled so that no frame changes
# rpm by more than RAMP_DRPM_MAX.  Both are ESTIMATED engineering limits
# (not fitted): 8000 rpm/s sits above the fastest stock gears shift
# (~7000 rpm/s) and every pull in out/, and 40 rpm/frame comes from the
# measured 8000->5300 rpm / 0.3 s interpolation error sweep (80-90 frames
# needed for < -25 dB up to 4 kHz; 68 frames gives ~ -32 dB).
RAMP_RATE_LIMIT_RPM_S = 8000.0
RAMP_DRPM_MAX = 40.0


def make_schedule(segments, frame_dt=0.02):
    """segments: list of {"dur": s, "rpm": (r0,r1) | r, "load": (l0,l1) | l,
    "gear": int (optional), "shape": "lin"} -> dict of frame arrays.

    Sample ``k`` of a segment sits at ``t0 + k * dur / n`` for ``k = 0..n-1``
    (``n = round(dur / frame_dt)``, at least 1); the closing sample of the whole
    schedule sits at the final ``t0 + dur`` and carries the last segment's end
    value (so a ramp reaches its target rpm instead of repeating its last
    interior sample).  Total duration and frame count are therefore unchanged
    from the legacy schedule; only the closing value and the sub-frame ramp
    values are evaluated over the full interval instead of stopping one frame
    short.
    """
    t, rpm, load, gear = [], [], [], []
    t0 = 0.0
    g_last = 1
    r_end, l_end = 0.0, 0.0
    for seg in segments:
        dur = float(seg.get("dur", 1.0))
        n = max(1, int(round(dur / frame_dt)))
        r = seg.get("rpm", 1000.0)
        r0, r1 = (r if isinstance(r, (list, tuple)) else (r, r))
        # rpm-rate guard: refine a fast segment so no frame changes rpm by more
        # than the estimated limit; unchanged for the stock schedules.
        if abs(r1 - r0) > 0.0 and abs(r1 - r0) / dur > RAMP_RATE_LIMIT_RPM_S:
            n = max(n, int(np.ceil(abs(r1 - r0) / RAMP_DRPM_MAX)))
        u = np.arange(n, dtype=float) / n
        l = seg.get("load", 1.0)
        l0, l1 = (l if isinstance(l, (list, tuple)) else (l, l))
        gv = int(seg.get("gear", g_last))
        gear.append(np.full(n, gv))
        g_last = gv
        rr = r0 + (r1 - r0) * u
        ll = l0 + (l1 - l0) * u
        if seg.get("shape") == "exp" and r0 > 0 and r1 > 0:
            rr = r0 * (r1 / r0) ** u
        t.append(t0 + u * dur)
        rpm.append(rr)
        load.append(ll)
        t0 += dur
        r_end, l_end = float(r1), float(l1)
    # closing sample at the end of the last segment: the endpoint value, not a
    # repeat of the last interior sample (k = n - 1 at t0 - dur/n).
    t.append(np.array([t0]))
    rpm.append(np.array([r_end]))
    load.append(np.array([l_end]))
    gear.append(np.array([g_last]))
    return {"t": np.concatenate(t), "rpm": np.concatenate(rpm),
            "load": np.concatenate(load), "gear": np.concatenate(gear)}


def sched_idle(dur=2.0, rpm=850.0, load=0.0):
    return [{"dur": dur, "rpm": rpm, "load": load}]


def sched_dyno(rpm0=1500, rpm1=8000, dur=5.0, load=1.0, gear=3):
    return [{"dur": dur, "rpm": (rpm0, rpm1), "load": load, "gear": gear}]


def sched_pull_shift(rpm0=2000, rpm1=8000, dur_pull=4.0, gear=3, next_gear=4,
                     shift_dur=0.35, ratio_next=0.78, dur_after=2.0):
    rpm_after = rpm1 * ratio_next
    return [
        {"dur": 0.8, "rpm": rpm0, "load": 0.0, "gear": gear},
        {"dur": 0.4, "rpm": (rpm0, rpm0 + 400), "load": (0.15, 1.0), "gear": gear},
        {"dur": dur_pull, "rpm": (rpm0 + 400, rpm1), "load": 1.0, "gear": gear},
        {"dur": shift_dur, "rpm": (rpm1, rpm_after), "load": (0.0, 0.0), "gear": next_gear},
        {"dur": dur_after, "rpm": (rpm_after + 150, rpm1), "load": 1.0, "gear": next_gear},
    ]


# ----------------------------------------------------------------------------
# Rendering
# ----------------------------------------------------------------------------
@dataclass
class FrameData:
    t: np.ndarray
    rpm: np.ndarray
    load: np.ndarray
    gear: np.ndarray
    A: np.ndarray            # (n_frames, n_harm) complex peak Pa at 1 m (both banks)
    n_orders: np.ndarray     # harmonic order n for each column
    f_cycle: np.ndarray      # rpm/120 per frame
    mdot_bank: np.ndarray    # kg/s mean flow per bank
    T_port: np.ndarray       # K gas temperature at the exhaust port
    # instantaneous exhaust mass-flow waveform over one firing interval
    # (720/n_cyl deg), normalised to mean 1, per frame; drives the
    # pulse-synchronous modulation of the broadband noise (noise.pulse_modulation)
    flow_pulse: np.ndarray = None
    flow_reps: float = 0.0   # firing intervals per 720 deg cycle (= n_cyl)
    # diagnostics of the time-domain solver path (solver="td"); None for linear
    td_info: dict = None
    # per-frame direct-audio data (solver="td" and TDOptions.direct_audio):
    # list of dicts with the far-field one-cycle waveform at fs and its band edge
    td_direct: list = None
    fine: tuple = None
    # port -> microphone acoustic delay of this render's mean operating point
    # [s], derived from the geometry and gas temperature by delay_tau(); 0.0 on
    # hand-built FrameData so synthetic tests keep their direct interpolation.
    tau_delay: float = 0.0


DELAY_QUAD_PTS = 2048   # quadrature points for the gas-path delay integral


def delay_tau(params, mdot_bank, T_port):
    """Port-to-microphone acoustic delay [s], derived from the network geometry.

    The delay is a physical path integral, not a fitted constant:

    * gas path: ``integral dx / c(T(x))`` over the primary runners from the
      valves to the collector plus ``meta['x_total']`` (collector, pipe,
      muffler, tailpipe; it starts at the collector inlet), with the cooled-gas
      profile ``T(x) = T_wall + (T_port - T_wall) exp(-x / L_cool)`` used by
      :func:`_frame_transfer_single`;
    * microphone distance: harmonic mean of the tail-tip-to-mic straight-line
      distances ``r`` in the network's ``tails`` list divided by the ambient
      sound speed.  The coherent far-field sum weights each tail by 1/r, so
      the amplitude-weighted mean arrival distance is n / sum(1/r) rather than
      the arithmetic mean.

    ``mdot_bank`` and ``T_port`` are arrays over frames (or scalars); the
    mean values select the cooling length and gas temperature for the single
    fixed delay used across the render.
    """
    mb = float(np.mean(mdot_bank))
    tp = float(np.mean(T_port))
    sim = params.get("sim", {}) or {}
    T_amb = float(sim.get("T_amb_K", ph.T_AMB))
    L_cool = float(cooling_length(sim, mb))
    op = OpPoint(rpm=0.0, load=1.0, mdot_bank=mb, T_port=tp, T_amb=T_amb,
                 L_cool=L_cool, wall_frac=float(sim.get("T_wall_frac", 0.0)))
    _net, _src_nodes, tails, meta = build_network(params, op, mode="sym")
    x_total = float(meta["x_total"])
    T_wall = T_amb + float(sim.get("T_wall_frac", 0.0)) * (tp - T_amb)
    # source nodes sit at the end of each primary runner; meta.x_total starts
    # at the collector inlet, so add the primary-runner path from the valve.
    hd = params.get("exhaust", {}).get("header", {})
    prim = hd.get("primary_L", 0.0)
    prim = list(prim) if isinstance(prim, (list, tuple)) else [prim]
    prim = [max(float(v), 0.0) * 1e-3 for v in prim] or [0.0]
    L_core = float(np.mean(prim))
    L_all = x_total + L_core
    xs = (np.arange(DELAY_QUAD_PTS) + 0.5) * (L_all / DELAY_QUAD_PTS)
    Tprof = T_wall + (tp - T_wall) * np.exp(-np.maximum(xs, 0.0) / max(L_cool, 0.1))
    cprof = np.sqrt(ph.GAMMA * ph.R_AIR * Tprof)
    tau_gas = float(np.sum((L_all / DELAY_QUAD_PTS) / cprof))
    rr = np.array([float(t["r"]) for t in tails], float)
    r_mic = float(len(rr) / np.sum(1.0 / np.maximum(rr, 1e-9))) if len(rr) else 0.0
    c_amb = float(np.sqrt(ph.GAMMA * ph.R_AIR * T_amb))
    return tau_gas + r_mic / c_amb


def _with_tau(fd: FrameData, params) -> FrameData:
    fd.tau_delay = float(delay_tau(params, fd.mdot_bank, fd.T_port))
    return fd


def _flow_pulse_from_cycle(mdot_cycle, n_cyl):
    """Normalised instantaneous exhaust mass flow over one firing interval.

    mdot_cycle : (B, N) single-cylinder exhaust-port mass flow on the 720 deg
                 cycle grid (source.bank_source's 'mdot_cycle'); backflow
                 samples are rectified to zero.
    n_cyl      : cylinders sharing the exhaust (even firing: one blowdown per
                 720/n_cyl deg, so summing the single-cylinder waveform over all
                 cylinder positions is periodic with that interval).
    Returns (B, Mp), Mp = N/n_cyl, each row normalised to mean 1.
    """
    m = np.atleast_2d(np.asarray(mdot_cycle, float))
    B, N = m.shape
    w = np.maximum(m, 0.0)
    nc = max(int(n_cyl), 1)
    step = max(N // nc, 1)
    blk = w[:, : nc * step].reshape(B, nc, step)
    p = blk.sum(axis=1)
    mean = p.mean(axis=1, keepdims=True)
    ok = mean[:, 0] > 1e-12
    out = np.ones_like(p)
    out[ok] = p[ok] / mean[ok]
    return out


def _intake_frame(params, eng, rpm, load, n_max, src=None):
    """Intake-tract mic harmonic pressure [Pa peak] for one frame, index 0 = 0.

    Zero (all orders) unless ``sim.intake.on`` is true, so existing presets are
    unchanged.  Delegates to :func:`exhaustsim.intake.intake_pressure`; returns
    the same (n_max+1,) complex layout as the exhaust transfer so the two sum
    coherently at the virtual microphone.
    """
    sim = (params or {}).get("sim", {}) or {}
    if not (sim.get("intake") or {}).get("on", False):
        return np.zeros(n_max + 1, complex)
    from .intake import intake_pressure
    return intake_pressure(params, eng, float(rpm), float(load), int(n_max), src=src)


def _mech_on(params) -> bool:
    """True when the Upgrade-3 block/head structural path is enabled.

    Default ON (``sim.mech_nvh`` absent or ``{"on": true}``); ``--no-mech-nvh``
    (or ``sim.mech_nvh.on = false`` in a preset) switches it off.
    """
    raw = ((params or {}).get("sim", {}) or {}).get("mech_nvh")
    if isinstance(raw, dict) and raw.get("on") is not None:
        return bool(raw["on"])
    return True


def _x_total(params, src) -> float:
    """Axial length [m] from the first primary to the tailpipe tips (geometry meta)."""
    from .geometry import build_network
    sim = (params or {}).get("sim", {}) or {}
    T_amb = sim.get("T_amb_K", ph.T_AMB)
    L_cool = cooling_length(sim, src["mdot_bank"])
    op = OpPoint(rpm=0.0, load=0.0, mdot_bank=float(src["mdot_bank"]),
                 T_port=float(src["T_port"]), T_amb=T_amb, L_cool=L_cool,
                 wall_frac=float(sim.get("T_wall_frac", 0.0)))
    return float(build_network(params, op, mode="sym")[3]["x_total"])


def _mech_frame(params, eng: EngineParams, rpm, load, n_max, src=None, x_total=None,
                force_scale: float = 1.0):
    """Block/head structural-radiation mic harmonic pressure [Pa peak], index 0 = 0.

    EngineLab Upgrade 3 slice 1 (:mod:`exhaustsim.mechanics`).  Zero (all orders)
    unless ``sim.mech_nvh.on`` is true (default ON), and exactly zero when the
    gas force is zero (overrun fuel cut is handled inside the 0-D cycle: no fuel
    -> no Wiebe release, but the compression pressure still loads the block, so
    "silent" means the *combustion* force is zero, not the pumping force).
    Returned in the same complex harmonic domain as the exhaust and intake terms
    so it sums phase-coherently, in Pa, before the synthesis/mastering stages.
    """
    if not _mech_on(params):
        return np.zeros(n_max + 1, complex)
    from . import mechanics
    cyc = (src or {}).get("pulse")
    if x_total is None:
        if src is None or "mdot_bank" not in src:
            src2 = bank_source(eng, rpm, load)
        else:
            src2 = src
        x_total = _x_total(params, src2)
    return mechanics.block_pressure(params, eng, float(rpm), float(load), int(n_max),
                                    x_total=x_total, cyc=cyc, force_scale=force_scale)


def _frame_transfer_single(params, eng: EngineParams, rpm, load, n_max):
    """One operating point: complex harmonic pressure (Pa peak at mic, both banks)."""
    src = bank_source(eng, rpm, load)
    U = src["U_single"]
    tdc = src["tdc_deg"]
    amp = src.get("cyl_amp", None)
    f_cycle = rpm / 120.0
    ns = np.arange(1, n_max + 1)
    freqs = ns * f_cycle
    sim = params.get("sim", {})
    T_amb = sim.get("T_amb_K", ph.T_AMB)
    L_cool = cooling_length(sim, src["mdot_bank"])
    op = OpPoint(rpm=rpm, load=load, mdot_bank=src["mdot_bank"], T_port=src["T_port"],
                 T_amb=T_amb, L_cool=L_cool,
                 wall_frac=float(sim.get("T_wall_frac", 0.0)))

    phasor = np.exp(-1j * 2 * np.pi * np.outer(ns, tdc) / 720.0)   # (nf, nsrc)
    if amp is not None:
        phasor = phasor * np.asarray(amp, float)[None, :]
    G = {}
    per_primary = False
    for mode in ("sym", "anti"):
        net, src_nodes, tails, meta = build_network(params, op, mode=mode)
        H = compute_response(net, freqs, src_nodes, tails, grounded=meta["grounded"],
                             sim=sim)
        if mode == "sym":
            signs = np.ones(len(tails))
            x_tot = float(meta.get("x_total", 0.0))
        else:
            signs = np.array([t["side"] for t in tails], float)
        # Keep the per-primary transfer H (nf, nsrc, ntail): each primary runner
        # carries its own source with its own firing phase, so the bank/modality
        # weights must be applied AFTER summing the tails, per primary, not to
        # the source-averaged response.  With symmetric primaries all columns of
        # G are identical and this reduces to the old mean(axis=1) formula, which
        # we keep bit-exact below (the legacy-only preset hash pins it).
        Ht = H.mean(axis=1)
        G_avg = (Ht * signs).sum(axis=1)
        Gp = np.einsum("fit,t->fi", H, signs)                    # (nf, nsrc)
        G[mode] = (G_avg, Gp)
        hm = meta.get("header", {})
        if hm.get("asym", False) or len(np.unique(hm.get("primary_L_mm", [1.0]))) > 1 \
                or len(np.unique(hm.get("primary_d_mm", [1.0]))) > 1:
            per_primary = True
        if amp is not None and len(np.unique(np.asarray(amp, float))) > 1:
            per_primary = True

    # modal source weights from the two bank phasors.  Bank B is the same
    # construction at its own firing-order positions (source.bank_source returns
    # them as tdc_b_deg/cyl_amp_b); it is 120 deg crank from bank A only when
    # the banks are perfect mirror images.  Falls back to +120 deg when the
    # caller did not supply bank B.  For asymmetric primaries the weights are
    # applied per source node, matching network.field_at_cells(mode="both"):
    # sym gets 0.5*(qa+qb), anti gets 0.5*(qa-qb), evaluated per source node.
    tdc_b = src.get("tdc_b_deg")
    if tdc_b is None:
        tdc_b = [float(t) + 720.0 / (2.0 * len(tdc)) for t in tdc]
    amp_b = src.get("cyl_amp_b", amp)
    phasor_b = np.exp(-1j * 2 * np.pi * np.outer(ns, tdc_b) / 720.0)
    if amp_b is not None:
        phasor_b = phasor_b * np.asarray(amp_b, float)[None, :]

    out = np.zeros(n_max + 1, complex)
    if not per_primary:
        SA = phasor.sum(axis=1)
        SB = phasor_b.sum(axis=1)
        w_sym = 0.5 * (SA + SB)
        w_anti = 0.5 * (SA - SB)
        out[1:] = U[1:n_max + 1] * (w_sym * G["sym"][0] + w_anti * G["anti"][0])
    else:
        n_src = G["sym"][1].shape[1]
        if phasor.shape[1] != n_src:
            raise ValueError(f"network has {n_src} primary source nodes but source "
                             f"model has {phasor.shape[1]} cylinder phasors")
        q_sym = 0.5 * (phasor + phasor_b)
        q_anti = 0.5 * (phasor - phasor_b)
        G_both = ((G["sym"][1] * q_sym).sum(axis=1)
                  + (G["anti"][1] * q_anti).sum(axis=1))            # (nf,)
        out[1:] = U[1:n_max + 1] * G_both
    intk = _intake_frame(params, eng, rpm, load, n_max, src=src)
    if np.any(intk):
        out = out + intk
    # EngineLab Upgrade 3 slice 1: block/head structural radiation, coherent in
    # the same complex harmonic domain (Pa peak at the mic, index 0 = 0).
    if _mech_on(params):
        out = out + _mech_frame(params, eng, rpm, load, n_max, src=src, x_total=x_tot)
    return out


def _frame_transfer(params, eng: EngineParams, rpm, load, n_max, cache):
    """Complex harmonic pressure amplitude (Pa peak at the mic, both banks
    included) per unit single-cylinder-cycle source spectrum; index n = 1..n_max.

    Cycle-to-cycle dispersion: a real engine never repeats its exhaust blowdown
    exactly, so each harmonic is spread over a band instead of being a pure line.
    We model that by power-averaging the response over rpm*(1 +- sim.dispersion),
    which smooths narrow network notches to the level a real spectrum shows.
    """
    key = (round(float(rpm), 1), round(float(load), 3))
    hit = cache.get(key)
    if hit is not None and len(hit) >= n_max + 1:
        return hit[: n_max + 1]

    disp = float(params.get("sim", {}).get("dispersion", 0.0))
    A0 = _frame_transfer_single(params, eng, rpm, load, n_max)
    if disp > 0.0:
        acc = np.abs(A0[1:]) ** 2
        n_s = 1
        for o in (-disp, +disp):
            A = _frame_transfer_single(params, eng, float(rpm) * (1.0 + o), load, n_max)
            acc = acc + np.abs(A[1:]) ** 2
            n_s += 1
        mag = np.sqrt(acc / n_s)
        ph = np.where(np.abs(A0[1:]) > 0.0, A0[1:] / np.maximum(np.abs(A0[1:]), 1e-30), 1.0 + 0j)
        out = np.zeros(n_max + 1, complex)
        out[1:] = mag * ph
    else:
        out = A0
    cache[key] = out
    return out


# ----------------------------------------------------------------------------
# Time-domain (nonlinear quasi-1-D) harmonic source: --solver td
# ----------------------------------------------------------------------------
@dataclass
class TDOptions:
    """Options of the time-domain solver path (``render(..., solver="td")``).

    The defaults are the "quick" grid (dx 60 mm, dx_dia 12 mm -> 182 cells,
    ~4.5 s per 720 deg cycle on one CPU core); ``--td-dx 0.010 --td-dx-dia
    0.002`` selects the stock 968-cell grid (~2.3e4 steps/cycle, ~4 min/cycle
    extrapolated from the measured per-cell-step cost).
    """
    dx: float = 0.06           # m target cell length
    dx_dia: float = 0.012      # m fictitious length of a 0-length R_ac element
    cfl: float = 0.45
    n_per_cycle: int = 256     # samples recorded per 720 deg cycle (Nyquist order 128)
    cycles: int = 8            # max 720 deg cycles harvested per operating point
    min_cycles: int = 3
    tol: float = 1e-3          # periodicity / harmonic-change tolerance
    warm: bool = True          # reuse the previous frame's state (same grid)
    # Damping model.  The TD carries ONE relaxation time per cell (r_lin), while
    # the linear network uses the thermo-viscous + packing alpha(f) of each
    # order; ``f_ref`` is the frequency at which r_lin is pinned.  None selects
    # the frequency of the dominant radiated order of a two-bank six-cylinder
    # engine (order 6, i.e. 6*f_cycle) -- the far-field orders 1,2,4,5 cancel
    # between the banks, so that is the tone that carries the radiated energy.
    f_ref: float | None = None
    # dispersion-exact loss split (td.TDConfig.loss_split): momentum relaxation
    # + acoustic pressure sink, which reproduces the network's k = w/c - i*alpha
    # with an unmodified characteristic impedance Z = rho*c exactly.  NOT the
    # default: its reference field (p_mean, mom_mean) is tracked cycle by cycle,
    # and that feedback makes the march oscillate (measured: 8 cycles, residual
    # 6.0, null orders ~0.19 Pa); with the reference frozen it converges, but
    # the parity at n=3 is then worse (+38.9 deg vs +16.8 deg for the drag form).
    loss_split: bool = False
    # direct-audio readout: store the full-band (TD Nyquist) last-cycle
    # far-field waveform per operating point instead of only n_max harmonics
    direct_audio: bool = False
    # extra broadband gain on the TD path only [dB]; the linear path never
    # uses this.  Fitted at 6000 rpm WOT (stock, default TD grid, 4 cycles):
    # TD tonal 100.8 dB SPL / 91.2 dBA vs linear tonal 107.5 dB SPL / 97.2 dBA,
    # while both add the same flow noise 94.7 dB SPL / 83.5 dBA.  The linear
    # path has noise 13.0 dB below its note; the TD path only 6.1 dB below, so
    # the TD jet hiss is 6.9 dB relatively too loud.  -6.9 dB matches the
    # linear tonal-to-noise ratio (before: total 101.7 dB SPL / 91.9 dBA;
    # after: noise 87.8 dB SPL / 76.6 dBA, total ~101.0 dB SPL / 91.0 dBA).
    noise_gain_db: float = -6.9
    # batch all unique operating points into one super-grid (multi-frame sweep);
    # False forces the legacy sequential per-frame march (used for benchmarks)
    batch: bool = True


def _dA_low_orders(hinfo, n_lo=6):
    """Relative cycle-to-cycle change of the Um harmonics, worst over tails and
    orders 1..n_lo (the acoustically dominant orders).  ``dA_max`` covers all
    recorded orders, including the numerically-small ones, so it can stay >> tol
    long after the dominant orders have settled."""
    d = hinfo.get("dA_rel")
    if d is None:
        return None
    d = np.asarray(d, float)[:, 1:n_lo + 1]
    d = d[np.isfinite(d)]
    return None if d.size == 0 else float(np.max(d))


def _dA_per_order(hinfo, n_ord=12):
    """per-order (1..n_ord) relative cycle-to-cycle change of the Um harmonics,
    worst over tails; None when unavailable."""
    d = hinfo.get("dA_rel")
    if d is None:
        return None
    d = np.asarray(d, float)[:, 1:n_ord + 1]
    out = []
    for j in range(d.shape[1]):
        col = d[:, j][np.isfinite(d[:, j])]
        out.append(None if col.size == 0 else float(np.max(col)))
    return out


# warm-state reuse limits for a consecutive frame (fraction of rpm, load units)
TD_WARM_DRPM = 0.25
TD_WARM_DLOAD = 0.35


def _td_grid_key(g):
    """Structural grid fingerprint: identical for all operating points that
    give the same cell layout (cell count, areas, lengths), so a state from a
    previous frame can be reused as the initial condition."""
    import hashlib
    h = hashlib.sha1()
    h.update(np.ascontiguousarray(np.rint(np.asarray(g.A, float) * 1e9).astype(np.int64)).tobytes())
    h.update(np.ascontiguousarray(np.rint(np.asarray(g.dx, float) * 1e9).astype(np.int64)).tobytes())
    return (int(g.n), h.hexdigest())


def td_frame(params, eng: EngineParams, rpm, load, n_max, tdopts=None, state=None,
             amplitude_scale=None, verbose=False):
    """One operating point with the nonlinear time-domain solver.

    Time-domain analog of :func:`_frame_transfer_single`: returns
    ``(A, state, info)`` with ``A`` the complex far-field microphone pressure
    harmonics ``(n_max+1,)`` [Pa peak, order 0 = 0] for both banks, computed by

      1. building the TD grid for the operating point (``td.build_td_grid``);
      2. warm-starting the state from ``state`` (previous frame, when the grid
         layout matches) or from the linear harmonic field of the same
         operating point (``network.field_at_cells`` -> ``td.init_from_field``);
      3. building the valve mass-flow waveform from the source's own pulse
         (``td.valve_mass_flow``, ``source.bank_source``);
      4. marching whole 720 deg cycles to the periodic state
         (``td.harvest_cycle``);
      5. projecting the tail mouth volume velocity onto orders and to the far
         field (``td.tail_far_field_harmonics``).

    ``amplitude_scale`` (float, optional) drives the valve waveform and the
    warm-start field at ``amplitude_scale`` times the operating-point
    pulsation -- used by the linear-limit parity test, not by the CLI.
    ``info`` records warm start kind, grid size, cycles run, convergence,
    step count, wall time and any floor trips.
    """
    from . import td, network
    opts = tdopts if tdopts is not None else TDOptions()
    src = bank_source(eng, rpm, load)
    sim = params.get("sim", {})
    T_amb = sim.get("T_amb_K", ph.T_AMB)
    L_cool = cooling_length(sim, src["mdot_bank"])
    op = OpPoint(rpm=float(rpm), load=float(load), mdot_bank=src["mdot_bank"],
                 T_port=src["T_port"], T_amb=T_amb, L_cool=L_cool,
                 wall_frac=float(sim.get("T_wall_frac", 0.0)))
    f_cycle = float(rpm) / 120.0
    f_ref = float(opts.f_ref) if opts.f_ref else 6.0 * f_cycle
    cfg = td.TDConfig(dx=float(opts.dx), dx_dia=float(opts.dx_dia),
                      cfl=float(opts.cfl), tol=float(opts.tol),
                      cycles_min=int(opts.min_cycles), cycles_max=int(opts.cycles),
                      f_ref=f_ref, loss_split=bool(opts.loss_split))
    g = td.build_td_grid(params, op, cfg=cfg, full=True)
    key = _td_grid_key(g)
    info = {"grid_n": int(g.n), "n_tail": int(g.n_tail), "dx": float(opts.dx),
            "dx_dia": float(opts.dx_dia), "f_cycle": f_cycle,
            "dt_cfl": float(td.dt_cfl(g, cfg=cfg))}
    if state is not None and opts.warm and state.get("key") == key:
        U0 = np.array(state["U"], float, copy=True)
        Tw0 = np.array(state["Tw"], float, copy=True)
        S0 = state.get("S")
        warm_from = "state"
    else:
        S0 = None
        src_s = dict(src)
        if amplitude_scale is not None:
            src_s["U_single"] = src["U_single"] * float(amplitude_scale)
        n_warm = int(min(max(int(n_max), 6), 24))
        orders = list(range(0, n_warm + 1))

        def _cells(idx):
            return [{"edge": int(g.cell_edge[i]), "xi": float(g.cell_xi[i]),
                     "A": float(g.A[i]), "T0": float(g.T0[i]),
                     "mdot": float(g.mdot_mean[i])} for i in idx]

        field = [network.field_at_cells(params, op, _cells(np.flatnonzero(g.cell_bank == 0)),
                                        order_list=orders, mode="both", bank="A",
                                        source=src_s, T_amb=T_amb),
                 network.field_at_cells(params, op, _cells(np.flatnonzero(g.cell_bank == 1)),
                                        order_list=orders, mode="both", bank="B",
                                        source=src_s, T_amb=T_amb)]
        wstats = {}
        U0 = td.init_from_field(g, field, op=op, stats=wstats)
        Tw0 = np.array(g.Tw0, float, copy=True)
        warm_from = "linear-field"
        info["warm"] = wstats
    w = td.valve_mass_flow(g, src, amplitude_scale=amplitude_scale, f_cycle=f_cycle)
    stats = {}
    U, Tw, _A_um, hinfo = td.harvest_cycle(g, U0, Tw0, w["mdot_fn"], w["T_fn"],
                                          int(opts.n_per_cycle), None, f_cycle=f_cycle,
                                          n_max=int(n_max), cfg=cfg,
                                          min_cycles=int(opts.min_cycles),
                                          tol=float(opts.tol), stats=stats,
                                          verbose=bool(verbose), S0=S0)
    A = td.tail_far_field_harmonics(g, hinfo["A_uvol"], f_cycle, int(n_max), sim=sim)
    # EngineLab Upgrade 3 slice 1: block/head structural radiation is a
    # harmonic-domain additive term driven by the same 0-D cylinder force, so it
    # rides along on the TD path too (same complex domain, same phases).
    if _mech_on(params):
        x_tot = None
        try:
            x_tot = float((g.meta.get("meta") or {}).get("x_total"))
        except Exception:            # noqa: BLE001 -- grid without geometry meta
            x_tot = None
        A = A + _mech_frame(params, eng, rpm, load, int(n_max), src=src, x_total=x_tot,
                            force_scale=(1.0 if amplitude_scale is None else float(amplitude_scale)))
    if getattr(opts, "direct_audio", False):
        wave, band_hz = td.td_direct_cycle_waveform(
            g, hinfo["uv_cycle"], f_cycle, fs=48000.0, sim=sim)
        info["direct"] = {"wave": wave, "f_cycle": f_cycle,
                          "band_hz": band_hz,
                          "sample_rate": float(len(wave)) / (1.0 / f_cycle)}
    info.update({"warm_from": warm_from,
                 "n_cycles": int(hinfo["cycles_run"]),
                 "converged": bool(hinfo["converged"]),
                 "steps": int(hinfo["steps"]),
                 "wall_s": float(hinfo["wall_s"]),
                 "res": None if hinfo["res"] is None else float(np.max(np.asarray(hinfo["res"], float))),
                 "res_valve": None if hinfo["res_valve"] is None else float(np.max(np.asarray(hinfo["res_valve"], float))),
                 "dA_max": None if hinfo["dA_max"] is None or not np.isfinite(hinfo["dA_max"]) else float(hinfo["dA_max"]),
                 "dA_lo": _dA_low_orders(hinfo, 6),
                 "dA_orders": _dA_per_order(hinfo, 12),
                 "floors": dict(hinfo["floors"]),
                 "mdot_scale": float(w["scale"])})
    state = {"U": U, "Tw": Tw, "key": key, "rpm": float(rpm), "load": float(load)}
    if "S" in hinfo:
        state["S"] = np.array(hinfo["S"], float, copy=True)
    return A, state, info




def _td_prep_point(params, eng: EngineParams, rpm, load, n_max, opts):
    """Build one frame's TD grid and linear-field warm start (no march).

    Shared by the batched multi-frame path; mirrors the preparation steps of
    :func:`td_frame`.
    """
    from . import td, network
    src = bank_source(eng, rpm, load)
    sim = params.get("sim", {})
    T_amb = sim.get("T_amb_K", ph.T_AMB)
    L_cool = cooling_length(sim, src["mdot_bank"])
    op = OpPoint(rpm=float(rpm), load=float(load), mdot_bank=src["mdot_bank"],
                 T_port=src["T_port"], T_amb=T_amb, L_cool=L_cool,
                 wall_frac=float(sim.get("T_wall_frac", 0.0)))
    f_cycle = float(rpm) / 120.0
    f_ref = float(opts.f_ref) if opts.f_ref else 6.0 * f_cycle
    cfg = td.TDConfig(dx=float(opts.dx), dx_dia=float(opts.dx_dia),
                      cfl=float(opts.cfl), tol=float(opts.tol),
                      cycles_min=int(opts.min_cycles), cycles_max=int(opts.cycles),
                      f_ref=f_ref, loss_split=bool(opts.loss_split))
    g = td.build_td_grid(params, op, cfg=cfg, full=True)
    n_warm = int(min(max(int(n_max), 6), 24))
    orders = list(range(0, n_warm + 1))

    def _cells(idx):
        return [{"edge": int(g.cell_edge[i]), "xi": float(g.cell_xi[i]),
                 "A": float(g.A[i]), "T0": float(g.T0[i]),
                 "mdot": float(g.mdot_mean[i])} for i in idx]

    field = [network.field_at_cells(params, op, _cells(np.flatnonzero(g.cell_bank == 0)),
                                    order_list=orders, mode="both", bank="A",
                                    source=src, T_amb=T_amb),
             network.field_at_cells(params, op, _cells(np.flatnonzero(g.cell_bank == 1)),
                                    order_list=orders, mode="both", bank="B",
                                    source=src, T_amb=T_amb)]
    wstats = {}
    U0 = td.init_from_field(g, field, op=op, stats=wstats)
    Tw0 = np.array(g.Tw0, float, copy=True)
    w = td.valve_mass_flow(g, src, f_cycle=f_cycle)
    return {"g": g, "cfg": cfg, "op": op, "src": src, "f_cycle": f_cycle,
            "U0": U0, "Tw0": Tw0, "S0": None, "w": w, "warm": wstats,
            "n_max": int(n_max)}


def _render_td_batch(params, eng: EngineParams, sched, f_max, tdopts, keys, pos,
                     pts, verbose=True):
    """Batched multi-frame TD render (scope addition A).

    All unique operating points are stacked into one disjoint super-grid (see
    :func:`td.batch_grid`) and marched together by
    :func:`td.harvest_cycle_batch`: one vectorised rhs per substep for all
    frames, each frame at its own CFL dt, frozen when it converges.  The
    single-frame path in :func:`_render_td` is untouched.
    """
    from . import td, backend as bk
    tf = sched["t"]
    rpm_f = sched["rpm"].astype(float)
    load_f = np.clip(sched["load"].astype(float), 0.0, 1.5)
    f_cycle_f = np.maximum(rpm_f, 100.0) / 120.0
    n_global = int(np.ceil(f_max / f_cycle_f.min())) + 1
    n_fr = len(tf)
    n_max_fr = np.minimum(n_global, np.floor(f_max / f_cycle_f).astype(int))
    n_cyl = int(getattr(eng, "n_cyl", 6))
    opts = tdopts if tdopts is not None else TDOptions()
    preps = [_td_prep_point(params, eng, pts[k][0], pts[k][1], pts[k][2], opts)
             for k in keys]
    nmax_b = int(max(p["n_max"] for p in preps))
    t0 = time.time()
    hinfos = td.harvest_cycle_batch(
        [p["g"] for p in preps], [p["U0"] for p in preps],
        [p["Tw0"] for p in preps], [p["w"]["mdot_fn"] for p in preps],
        [p["w"]["T_fn"] for p in preps],
        [p["f_cycle"] for p in preps], int(opts.n_per_cycle), n_max=nmax_b,
        cfg=preps[0]["cfg"], min_cycles=int(opts.min_cycles), tol=float(opts.tol),
        S0s=[p["S0"] for p in preps], verbose=False)
    wall_batch = time.time() - t0
    sim = params.get("sim", {})
    A_list = []
    st_list = []
    info_list = []
    for p, hi in zip(preps, hinfos):
        g = p["g"]
        nm = p["n_max"]
        A = td.tail_far_field_harmonics(g, hi["A_uvol"], p["f_cycle"], int(nm), sim=sim)
        inf = {"grid_n": int(g.n), "n_tail": int(g.n_tail), "dx": float(opts.dx),
               "dx_dia": float(opts.dx_dia), "f_cycle": p["f_cycle"],
               "dt_cfl": float(td.dt_cfl(g, cfg=p["cfg"])),
               "warm_from": "linear-field", "warm": p["warm"],
               "n_cycles": int(hi["cycles_run"]), "converged": bool(hi["converged"]),
               "steps": int(hi["steps"]), "wall_s": float(hi["wall_s"]),
               "res": None if hi.get("res") is None else float(np.max(np.asarray(hi["res"], float))),
               "res_valve": None if hi.get("res_valve") is None else float(np.max(np.asarray(hi["res_valve"], float))),
               "dA_max": None if hi.get("dA_max") is None or not np.isfinite(hi["dA_max"]) else float(hi["dA_max"]),
               "dA_lo": _dA_low_orders(hi, 6),
               "dA_orders": _dA_per_order(hi, 12),
               "floors": dict(hi.get("floors", {})), "mdot_scale": 1.0,
               "batch": True}
        if getattr(opts, "direct_audio", False):
            wave, band_hz = td.td_direct_cycle_waveform(
                g, hi["uv_cycle"], p["f_cycle"], fs=48000.0, sim=sim)
            inf["direct"] = {"wave": wave, "f_cycle": p["f_cycle"],
                             "band_hz": band_hz,
                             "sample_rate": float(len(wave)) / (1.0 / p["f_cycle"])}
        A_list.append(A)
        st_list.append({"U": hi["U"], "Tw": hi["Tw"],
                        "key": _td_grid_key(g), "rpm": float(p["op"].rpm),
                        "load": float(p["op"].load),
                        **({"S": hi["S"]} if hi.get("S") is not None else {})})
        info_list.append(inf)
    A = np.zeros((n_fr, n_global + 1), complex)
    mdot_b = np.zeros(n_fr)
    T_port_b = np.zeros(n_fr)
    flow_rows = []
    direct_rows = []
    per_frame = []
    # map frame -> point index using keys list order
    kpos = {k: j for j, k in enumerate(keys)}
    for i in range(n_fr):
        k = (round(float(rpm_f[i]), 1), round(float(load_f[i]), 3))
        j = kpos[k]
        nm = int(n_max_fr[i])
        A[i, :nm + 1] = A_list[j][:nm + 1]
        src = preps[j]["src"]
        mdot_b[i] = src["mdot_bank"]
        T_port_b[i] = src["T_port"]
        flow_rows.append(_flow_pulse_from_cycle(src["mdot_cycle"], n_cyl)[0])
        if "direct" in info_list[j]:
            direct_rows.append(info_list[j]["direct"])
        inf = info_list[j]
        if verbose:
            import sys as _sys
            res_txt = "None" if inf.get("res") is None else f"{inf['res']:.2e}"
            print(f"[td frame {i + 1}/{n_fr}] rpm={rpm_f[i]:.0f} load={load_f[i]:.2f}"
                  f" n={inf['grid_n']} cycles={inf['n_cycles']}"
                  f" residual={res_txt} conv={inf['converged']}"
                  f" elapsed={inf['wall_s']:.2f}s (batched)", file=_sys.stderr, flush=True)
    for j, k in enumerate(keys):
        inf = info_list[j]
        per_frame.append({"frame": j, "rpm": float(preps[j]["op"].rpm),
                          "load": float(preps[j]["op"].load),
                          "grid_n": inf["grid_n"], "n_cycles": inf["n_cycles"],
                          "steps": inf["steps"], "converged": inf["converged"],
                          "res": inf["res"], "res_valve": inf["res_valve"],
                          "dA_max": inf["dA_max"], "warm_from": inf["warm_from"],
                          "floors": inf["floors"], "wall_s": inf["wall_s"]})
    td_info = {"kernel": bk.td_backend_name(None), "batched": True,
               "batch_frames": len(keys), "wall_batch_s": float(wall_batch),
               "unique_points": len(keys), "wall_s": float(sum(i["wall_s"] for i in info_list)),
               "frames": n_fr, "points": per_frame,
               "cycles_max": int(opts.cycles), "tol": float(opts.tol)}
    return _with_tau(FrameData(t=tf, rpm=rpm_f, load=load_f, gear=sched["gear"], A=A,
                     n_orders=np.arange(n_global + 1), f_cycle=f_cycle_f,
                     mdot_bank=mdot_b, T_port=T_port_b,
                     flow_pulse=np.array(flow_rows), flow_reps=float(n_cyl),
                     td_info=td_info,
                     td_direct=(direct_rows if direct_rows else None)), params)


def _render_td(params, eng: EngineParams, sched, f_max, verbose=True, tdopts=None):
    """Render a schedule with ``solver="td"``: per frame a TD harvest.

    Frames are walked in time order.  Repeated operating points are solved
    once (cached), and the state of the last solved frame is offered to the
    next one as a warm start when the grid layout is unchanged AND the step is
    small: |d rpm|/rpm <= 0.25 and |d load| <= 0.35 (:data:`TD_WARM_DRPM`,
    :data:`TD_WARM_DLOAD`).  Otherwise the frame starts from the linear-field
    warm start.  This only changes how many cycles are needed -- every frame
    is still marched to its own periodic state.  ``sim.dispersion`` is not applied on this path:
    it power-averages the linear response over +-dispersion rpm, which a
    stateful TD march cannot reproduce; the tones are the pure-periodic TD
    harmonics.
    """
    tf = sched["t"]
    rpm_f = sched["rpm"].astype(float)
    load_f = np.clip(sched["load"].astype(float), 0.0, 1.5)
    f_cycle_f = np.maximum(rpm_f, 100.0) / 120.0
    n_global = int(np.ceil(f_max / f_cycle_f.min())) + 1
    n_fr = len(tf)
    n_max_fr = np.minimum(n_global, np.floor(f_max / f_cycle_f).astype(int))
    n_cyl = int(getattr(eng, "n_cyl", 6))
    opts_b = tdopts if tdopts is not None else TDOptions()
    if (n_fr > 1 and getattr(opts_b, "batch", True)
            and os.environ.get("EXHAUSTSIM_TD_BATCH", "1") != "0"):
        pts = {}
        for i in range(n_fr):
            k = (round(float(rpm_f[i]), 1), round(float(load_f[i]), 3))
            nm_i = int(n_max_fr[i])
            if k in pts:
                pts[k][2] = max(pts[k][2], nm_i)
            else:
                pts[k] = [float(rpm_f[i]), float(load_f[i]), nm_i]
        if len(pts) > 1:
            keys = list(pts)
            try:
                return _render_td_batch(params, eng, sched, f_max, tdopts,
                                        keys, None, pts, verbose=verbose)
            except ValueError as exc:
                if "batch_grid" not in str(exc):
                    raise
                import sys as _sys
                print(f"  td batch fallback to sequential: {exc}", file=_sys.stderr, flush=True)

    A = np.zeros((n_fr, n_global + 1), complex)
    mdot_b = np.zeros(n_fr)
    T_port_b = np.zeros(n_fr)
    flow_rows = []
    cache = {}
    state = None
    t_all = 0.0
    per_frame = []
    direct_by_key = {}
    direct_rows = []
    for i in range(n_fr):
        nm = int(n_max_fr[i])
        k = (round(float(rpm_f[i]), 1), round(float(load_f[i]), 3))
        if k in cache:
            A_i, st, inf = cache[k]
        else:
            st_use = None
            if state is not None:
                # warm state is only a good initial condition for a *small* step
                d_rpm = abs(rpm_f[i] - state["rpm"]) / max(state["rpm"], 100.0)
                if d_rpm <= TD_WARM_DRPM and abs(load_f[i] - state["load"]) <= TD_WARM_DLOAD:
                    st_use = state
            A_i, st, inf = td_frame(params, eng, rpm_f[i], load_f[i], nm, tdopts,
                                    state=st_use, verbose=False)
            cache[k] = (A_i, st, inf)
            if "direct" in inf:
                direct_by_key[k] = inf["direct"]
            state = st
            t_all += inf["wall_s"]
            per_frame.append({"frame": i, "rpm": float(rpm_f[i]),
                              "load": float(load_f[i]), "grid_n": inf["grid_n"],
                              "n_cycles": inf["n_cycles"], "steps": inf["steps"],
                              "converged": inf["converged"], "res": inf["res"],
                              "res_valve": inf["res_valve"], "dA_max": inf["dA_max"],
                              "warm_from": inf["warm_from"],
                              "floors": inf["floors"], "wall_s": inf["wall_s"]})
            if verbose:
                import sys as _sys
                import time as _time
                res_txt = "None" if inf.get("res") is None else f"{inf['res']:.2e}"
                print(f"[td frame {i + 1}/{n_fr}] rpm={rpm_f[i]:.0f} load={load_f[i]:.2f}"
                      f" n={inf['grid_n']} cycles={inf['n_cycles']}"
                      f" residual={res_txt} conv={inf['converged']}"
                      f" elapsed={inf['wall_s']:.2f}s", file=_sys.stderr, flush=True)
        A[i, :nm + 1] = A_i[:nm + 1]
        if direct_by_key:
            direct_rows.append(direct_by_key.get(k))
        src = bank_source(eng, rpm_f[i], load_f[i])
        mdot_b[i] = src["mdot_bank"]
        T_port_b[i] = src["T_port"]
        flow_rows.append(_flow_pulse_from_cycle(src["mdot_cycle"], n_cyl)[0])
    if verbose:
        print(f"  td: {len(cache)} unique point(s), {t_all:.1f}s in the TD march")
    from . import backend as bk
    td_info = {"kernel": bk.td_backend_name(None),
               "unique_points": len(cache), "wall_s": t_all,
               "frames": n_fr, "points": per_frame,
               "cycles_max": None if tdopts is None else int(tdopts.cycles),
               "tol": None if tdopts is None else float(tdopts.tol)}
    return _with_tau(FrameData(t=tf, rpm=rpm_f, load=load_f, gear=sched["gear"], A=A,
                     n_orders=np.arange(n_global + 1), f_cycle=f_cycle_f,
                     mdot_bank=mdot_b, T_port=T_port_b,
                     flow_pulse=np.array(flow_rows), flow_reps=float(n_cyl),
                     td_info=td_info,
                     td_direct=(direct_rows if direct_rows else None)), params)


def _render_batched(params, eng: EngineParams, sched, f_max, verbose=True):
    """Batched render: every unique operating point is evaluated once, with the
    sources and the whole network solve vectorised across points.

    Reproduces :func:`render`'s legacy loop exactly (same point keys, same
    dispersion power-averaging); see tests/test_batch_parity.py.
    """
    tf = sched["t"]
    rpm_f = sched["rpm"].astype(float)
    load_f = np.clip(sched["load"].astype(float), 0.0, 1.5)
    f_cycle_f = np.maximum(rpm_f, 100.0) / 120.0
    n_global = int(np.ceil(f_max / f_cycle_f.min())) + 1
    n_fr = len(tf)
    n_max_fr = np.minimum(n_global, np.floor(f_max / f_cycle_f).astype(int))
    disp = float(params.get("sim", {}).get("dispersion", 0.0))

    def key_of(r, l):
        return (round(float(r), 1), round(float(l), 3))

    pts = {}                        # key -> [rpm, load, n_max]
    sub_idx = []
    for i in range(n_fr):
        r, l, nm = float(rpm_f[i]), float(load_f[i]), int(n_max_fr[i])
        variants = [r]
        if disp > 0.0:
            variants += [r * (1.0 - disp), r * (1.0 + disp)]
        ks = []
        for rr in variants:
            k = key_of(rr, l)
            if k in pts:
                pts[k][2] = max(pts[k][2], nm)
            else:
                pts[k] = [float(rr), l, nm]
            ks.append(k)
        sub_idx.append(ks)

    keys = list(pts)
    rpms = np.array([pts[k][0] for k in keys], float)
    loads = np.array([pts[k][1] for k in keys], float)
    nmaxs = np.array([pts[k][2] for k in keys], int)
    if verbose:
        print(f"  batch: {len(keys)} unique points, {n_fr} frames")
    src = bank_source_batch(eng, rpms, loads)
    A_list = transfer_batch(params, eng, rpms, loads, nmaxs, src, verbose=verbose)
    pos = {k: i for i, k in enumerate(keys)}
    n_cyl = int(getattr(eng, "n_cyl", 6))
    flow_tab = _flow_pulse_from_cycle(src["mdot_cycle"], n_cyl)

    A = np.zeros((n_fr, n_global + 1), complex)
    mdot_b = np.zeros(n_fr)
    T_port_b = np.zeros(n_fr)
    flow_b = np.empty((n_fr, flow_tab.shape[1]))
    for i in range(n_fr):
        nm = int(n_max_fr[i])
        ks = sub_idx[i]
        j0 = pos[ks[0]]
        A0 = A_list[j0]
        if disp > 0.0:
            acc = np.abs(A0[1:nm + 1]) ** 2
            for k in ks[1:]:
                acc = acc + np.abs(A_list[pos[k]][1:nm + 1]) ** 2
            mag = np.sqrt(acc / len(ks))
            a0 = A0[1:nm + 1]
            phz = np.where(np.abs(a0) > 0.0, a0 / np.maximum(np.abs(a0), 1e-30), 1.0 + 0j)
            A[i, 1:nm + 1] = mag * phz
        else:
            A[i, :nm + 1] = A0[:nm + 1]
        mdot_b[i] = src["mdot_bank"][j0]
        T_port_b[i] = src["T_port"][j0]
        flow_b[i] = flow_tab[j0]

    return _with_tau(FrameData(t=tf, rpm=rpm_f, load=load_f, gear=sched["gear"], A=A,
                     n_orders=np.arange(n_global + 1), f_cycle=f_cycle_f,
                     mdot_bank=mdot_b, T_port=T_port_b,
                     flow_pulse=flow_b, flow_reps=float(n_cyl)), params)


def _attach_fine(fd, sched):
    """Attach a dynamic schedule's audio-rate rpm trace to ``fd.fine``."""
    fine = sched.get("fine") if isinstance(sched, dict) else None
    if fine:
        rf_ = np.asarray(fine["rpm"], float)
        tf_ = np.arange(rf_.size) * float(fine.get("dt", 5e-4))
        fd.fine = (tf_, np.maximum(rf_, 100.0) / 120.0)
    return fd


def render(params, schedule, fs=48000, frame_dt=0.02, f_max=7000.0, verbose=True,
           batch=None, solver="linear", tdopts=None):
    eng = engine_from_dict(params["engine"])
    sched = make_schedule(schedule, frame_dt) if isinstance(schedule, list) else schedule
    if solver == "td":
        return _attach_fine(_render_td(params, eng, sched, f_max, verbose=verbose,
                                       tdopts=tdopts), sched)
    if solver != "linear":
        raise ValueError(f"unknown solver {solver!r} (use 'linear' or 'td')")
    if batch is None:
        batch = os.environ.get("EXHAUSTSIM_BATCH", "1") != "0"
    if batch:
        return _attach_fine(_render_batched(params, eng, sched, f_max,
                                            verbose=verbose), sched)
    tf = sched["t"]
    rpm_f = sched["rpm"].astype(float)
    load_f = np.clip(sched["load"].astype(float), 0.0, 1.5)

    # harmonic order bookkeeping: n must cover f_max for the lowest cycle freq
    f_cycle_f = np.maximum(rpm_f, 100.0) / 120.0
    n_global = int(np.ceil(f_max / f_cycle_f.min())) + 1

    n_fr = len(tf)
    A = np.zeros((n_fr, n_global + 1), complex)
    mdot_b = np.zeros(n_fr)
    T_port_b = np.zeros(n_fr)
    cache = {}
    n_cyl = int(getattr(eng, "n_cyl", 6))
    flow_rows = []
    for i in range(n_fr):
        n_max = min(n_global, int(f_max / f_cycle_f[i]))
        A[i, : n_max + 1] = _frame_transfer(params, eng, rpm_f[i], load_f[i], n_max, cache)
        src = bank_source(eng, rpm_f[i], load_f[i])
        mdot_b[i] = src["mdot_bank"]
        T_port_b[i] = src["T_port"]
        flow_rows.append(_flow_pulse_from_cycle(src["mdot_cycle"], n_cyl)[0])
        if verbose and (i % 25 == 0 or i == n_fr - 1):
            print(f"  frame {i + 1}/{n_fr}: {rpm_f[i]:.0f} rpm, load {load_f[i]:.2f}")

    fd = FrameData(t=tf, rpm=rpm_f, load=load_f, gear=sched["gear"], A=A,
                   n_orders=np.arange(n_global + 1), f_cycle=f_cycle_f,
                   mdot_bank=mdot_b, T_port=T_port_b,
                   flow_pulse=np.array(flow_rows), flow_reps=float(n_cyl))
    fd = _attach_fine(fd, sched)
    return _with_tau(fd, params)


def synthesize(fd: FrameData, fs=48000, f_max=7000.0, prune_db=-90.0, verbose=True,
               params=None):
    """Additive synthesis with interpolated complex amplitudes and continuous
    (integrated) harmonic phase.  Returns float64 mono array.

    With ``params`` given and sim.cycle_jitter_amp / cycle_jitter_deg > 0 every
    720 deg firing cycle gets its own Gaussian blowdown-pressure and EVO-timing
    jitter (source.cycle_jitter; zero-mean, so the average level is unchanged);
    without params (or with the knobs at 0) the render is the deterministic
    steady-cycle model.
    """
    duration = float(fd.t[-1])
    n_samp = int(round(duration * fs)) + 1
    ts = np.arange(n_samp) / fs

    if fd.fine is not None:
        # dynamic schedule: audio-rate crank-speed trace (carries the cycle
        # ripple that the 20 ms frame grid would alias)
        fcyc = np.maximum(np.interp(ts, fd.fine[0], fd.fine[1]), 0.05)
    else:
        fcyc = np.interp(ts, fd.t, fd.f_cycle)
    # integrate phase: Phi(t) = 2 pi int f_cycle dt
    dt = 1.0 / fs
    Phi = 2 * np.pi * np.cumsum(fcyc) * dt
    Phi -= Phi[0]

    sim = (params or {}).get("sim", {}) if params is not None else {}
    jit_amp = float(sim.get("cycle_jitter_amp", 0.0))
    jit_deg = float(sim.get("cycle_jitter_deg", 0.0))
    jit_seed = int(sim.get("cycle_jitter_seed", 7))
    use_jit = (jit_amp > 0.0) or (jit_deg > 0.0)

    A = fd.A
    ref = np.max(np.abs(A))
    if ref <= 0:
        return np.zeros(n_samp)
    thresh = ref * 10 ** (prune_db / 20.0)
    keep = np.where(np.max(np.abs(A), axis=0) > thresh)[0]
    keep = keep[keep > 0]

    if use_jit:
        ph_cyc = Phi / (2.0 * np.pi)
        n_cyc = int(np.floor(ph_cyc[-1])) + 2
        amp_dev, tim_deg = cycle_jitter(n_cyc, jit_amp, jit_deg, jit_seed)
        cyc_idx = np.clip(np.floor(ph_cyc).astype(np.int64), 0, n_cyc - 1)
        amp_s = 1.0 + amp_dev[cyc_idx]
        # per-cycle EVO timing shift -> harmonic phase rotation exp(-j n dtheta 2pi/720)
        z_k = np.exp(-1j * (2.0 * np.pi / 720.0) * tim_deg)

    out = np.zeros(n_samp)
    # Acoustic-delay factor (review finding A): A_n(t) contains the port->mic
    # delay phase exp(-j 2 pi n f_cycle tau), which rotates quickly with rpm.
    # Factor it out before interpolating between frames and restore it at the
    # instantaneous cycle frequency.  tau comes from the geometry
    # (sweep.delay_tau -> FrameData.tau_delay), not a fitted constant.  A
    # steady render (constant f_cycle) skips the round trip and is bit-exact.
    tau = float(getattr(fd, "tau_delay", 0.0) or 0.0)
    use_delay = tau > 0.0 and float(np.ptp(fd.f_cycle)) > 0.0
    if verbose:
        print(f"  synthesizing {len(keep)} harmonics -> {n_samp} samples"
              + (f", delay tau={tau * 1e3:.2f} ms" if use_delay else ""))
    for n in keep:
        an = A[:, n]
        if use_delay:
            ang_f = 2.0 * np.pi * n * fd.f_cycle * tau
            b = an * np.exp(1j * ang_f)
            re = np.interp(ts, fd.t, b.real)
            im = np.interp(ts, fd.t, b.imag)
            env = (re + 1j * im) * np.exp(-1j * (2.0 * np.pi * n * tau) * fcyc)
        else:
            # drop samples beyond the frame's cutoff (already zero) - interpolate complex
            re = np.interp(ts, fd.t, an.real)
            im = np.interp(ts, fd.t, an.imag)
            env = re + 1j * im
        if n * fcyc.max() > f_max * 1.02:
            # harmonic enters/leaves band: mask where instantaneous freq too high
            mask = (n * fcyc) <= f_max
            env = env * mask
        if use_jit:
            env = env * amp_s * (z_k ** n)[cyc_idx]
        out += np.real(env * np.exp(1j * n * Phi))
    return out


def synthesize_direct(fd: FrameData, fs=48000, f_max=7000.0, verbose=False):
    """Assemble audio directly from the TD last-cycle tail-pressure waveforms.

    Each frame carries the far-field one-cycle waveform computed by
    :func:`td.td_direct_cycle_waveform` from the full TD harmonic content up to
    the simulation Nyquist (``n_per_cycle/2 * f_cycle``, e.g. 6.4 kHz at
    6000 rpm with n_per_cycle=256), already including the ambient-air monopole
    and exterior tail factors.  Frames are held as steady periodic waveforms
    selected piecewise-constant on the schedule frames and sampled with a
    continuous integrated cycle phase, so there is no harmonic-domain frame
    interpolation, no dispersion average and no order truncation below the TD
    Nyquist.  Above the TD Nyquist the waveform carries no energy; the output
    is written at ``fs`` so it shares the harmonic path's WAV format.
    """
    if fd.td_direct is None:
        raise ValueError("synthesize_direct: FrameData has no TD direct waveforms "
                         "(render with solver='td' and TDOptions.direct_audio=True)")
    duration = float(fd.t[-1])
    n_samp = int(round(duration * fs)) + 1
    ts = np.arange(n_samp) / fs
    fcyc = np.interp(ts, fd.t, fd.f_cycle)
    dt = 1.0 / fs
    Phi = 2.0 * np.pi * np.cumsum(fcyc) * dt
    Phi -= Phi[0]
    n_fr = len(fd.t)
    idx = np.clip(np.searchsorted(fd.t, ts, side="right") - 1, 0, n_fr - 1)
    Phi_fr = np.interp(fd.t, ts, Phi)
    out = np.zeros(n_samp)
    for i in range(n_fr):
        d = fd.td_direct[i] if i < len(fd.td_direct) else None
        if not d:
            continue
        m = idx == i
        if not np.any(m):
            continue
        wave = np.asarray(d["wave"], float)
        M = wave.size
        if M < 2:
            continue
        phase = (Phi[m] - Phi_fr[i]) / (2.0 * np.pi)
        pos = np.mod(phase, 1.0) * M
        j0 = np.floor(pos).astype(np.int64) % M
        j1 = (j0 + 1) % M
        w = pos - np.floor(pos)
        out[m] = wave[j0] * (1.0 - w) + wave[j1] * w
    if verbose:
        print(f"  direct TD audio: {n_samp} samples from {n_fr} frame cycle waveform(s)")
    return out

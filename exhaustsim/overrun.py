"""Overrun / afterfire pops and burbles.

When the throttle snaps shut at high rpm the cylinders keep pumping air (and a
little unburnt mixture) into an exhaust that is still hot.  Unburnt mixture
reaching the hot header / catalyst face re-ignites: discrete, randomly timed
secondary combustion impulses ("pops", "bangs", "burbles") at the header
primaries.  This module models them as stochastic pressure impulses injected at
the header nodes of the same 1-D duct network the firing pulses use, so every
pop inherits the instantaneous exhaust resonances (rpm / flow / temperature
dependent) and radiates from the tailpipes as a monopole.

Trigger: d(load)/dt < overrun_thresh (default -1.5 /s) while rpm > overrun_min_rpm
(default 3500).  The window lasts while the throttle stays shut (load <=
overrun_load_max) and the engine stays above overrun_min_rpm, capped at
overrun_max_dur seconds.  Inside a window the pops are a Poisson process at
overrun_pop_rate [1/s]; each pop's strength is lognormal around
overrun_pop_gain_db relative to the local tonal RMS (so a pop is a distinct
audible transient rather than a level shift), and the bank is chosen at random:
both banks in phase (symmetric channel, low "boom") or one bank only (half
symmetric + half antisymmetric, which excites the H-pipe out-of-phase mode).

All knobs live in the preset's ``sim`` block (see DEFAULTS below).
"""
from __future__ import annotations

import numpy as np

from . import physics as ph
from .geometry import OpPoint, build_network, cooling_length
from .network import compute_response
from .source import bank_source
from .sweep import engine_from_dict

DEFAULTS = dict(
    overrun_thresh=-1.5,        # d(load)/dt trigger [1/s]
    overrun_min_rpm=3500.0,     # trigger only above this rpm
    overrun_load_max=0.15,      # window continues while load <= this
    overrun_max_dur=1.5,        # cap on one overrun window [s]
    overrun_pop_rate=14.0,      # Poisson pop rate inside a window [1/s]
    overrun_pop_gain_db=12.0,   # median pop peak vs local tonal RMS [dB]
    overrun_pop_spread_db=5.0,  # lognormal sigma of the pop strength [dB]
    overrun_pop_fmax=6000.0,    # bandwidth ceiling of a pop [Hz]
    overrun_seed=7,             # RNG seed (reproducible renders)
)


def _cfg(params: dict) -> dict:
    sim = (params or {}).get("sim", {})
    return {k: float(sim.get(k, v)) for k, v in DEFAULTS.items()}


def detect_overrun_windows(t, rpm, load, thresh=-1.5, min_rpm=3500.0,
                           load_max=0.15, max_dur=1.5):
    """Overrun windows [(t0, t1), ...] of a schedule frame grid.

    A window opens on a frame with rpm > min_rpm and d(load)/dt < thresh
    (np.gradient of load over the frame grid) and stays open while the throttle
    is shut (load <= load_max) and rpm > min_rpm, at most max_dur seconds.
    """
    t = np.asarray(t, float)
    rpm = np.asarray(rpm, float)
    load = np.asarray(load, float)
    n = t.size
    if n < 2:
        return []
    dload = np.gradient(load, t)
    trig = (rpm > min_rpm) & (dload < thresh)
    windows = []
    i = 0
    while i < n:
        if not trig[i]:
            i += 1
            continue
        t0 = float(t[i])
        j = i + 1
        while j < n and rpm[j] > min_rpm and load[j] <= load_max and (t[j] - t0) <= max_dur:
            j += 1
        t1 = float(t[j - 1]) if j - 1 > i else float(t[min(i + 1, n - 1)])
        if t1 > t0:
            windows.append((t0, t1))
        i = max(j, i + 1)
    return windows


def pop_impulse_responses(params: dict, rpm: float, load: float, fs: int = 48000,
                          f_max: float = 6000.0, n_fft: int = 8192):
    """Radiated mic pressure [Pa] vs time for unit header mass-flow impulses.

    The header impulse is injected equally at the primary source nodes of each
    modal network (sym / anti) and the far-field response is evaluated on an
    rfft frequency grid, so the pop carries the exhaust's resonances at this
    operating point.  The combustion spike itself is a broadband source with a
    4th-order roll-off above f_max and a DC block below 30 Hz.  Each response
    is peak-normalised to 1 Pa and tapered over its last quarter (0.15 s long).
    """
    eng = engine_from_dict(params["engine"])
    src = bank_source(eng, float(rpm), float(load))
    sim = params.get("sim", {})
    T_amb = float(sim.get("T_amb_K", ph.T_AMB))
    op = OpPoint(rpm=float(rpm), load=float(load), mdot_bank=src["mdot_bank"],
                 T_port=src["T_port"], T_amb=T_amb,
                 L_cool=cooling_length(sim, src["mdot_bank"]),
                 wall_frac=float(sim.get("T_wall_frac", 0.0)))
    freqs = np.fft.rfftfreq(n_fft, 1.0 / fs)
    shape = 1.0 / (1.0 + (freqs / max(float(f_max), 100.0)) ** 4)
    shape = shape / (1.0 + (30.0 / np.maximum(freqs, 1.0)) ** 2)
    shape[0] = 0.0
    n_keep = min(n_fft, int(0.15 * fs))
    fade = max(n_keep // 4, 1)
    win = np.ones(n_keep)
    win[-fade:] = 0.5 * (1.0 + np.cos(np.linspace(0.0, np.pi, fade)))
    out = {}
    f_p = freqs[1:]                    # skip DC: the duct matrix is singular at f=0
    for mode in ("sym", "anti"):
        net, src_nodes, tails, meta = build_network(params, op, mode=mode)
        H = compute_response(net, f_p, src_nodes, tails, grounded=meta["grounded"],
                             sim=sim)
        Ht = H.mean(axis=1)
        if mode == "sym":
            signs = np.ones(len(tails))
        else:
            signs = np.array([t["side"] for t in tails], float)
        Gp = (Ht * signs).sum(axis=1)
        G = np.zeros(len(freqs), complex)
        G[1:] = np.nan_to_num(Gp, nan=0.0, posinf=0.0, neginf=0.0)
        h = np.fft.irfft(G * shape, n_fft)[:n_keep] * win
        pk = float(np.max(np.abs(h)))
        if pk > 0:
            h = h / pk
        out[mode] = h
    return out


def overrun_pops(fd, params: dict, tonal=None, fs: int = 48000, f_max: float = 7000.0,
                 seed=None, verbose: bool = False):
    """Render overrun afterfire pops for a rendered schedule.

    Parameters
    ----------
    fd    : FrameData (needs t, rpm, load, A and optionally f_cycle).
    params: preset dict (the ``sim`` block carries the overrun_* knobs).
    tonal : the synthesized tonal signal [Pa] (reference for pop strengths);
            falls back to the frame harmonic amplitudes when omitted.

    Returns (signal [Pa], info dict) with signal length round(fd.t[-1]*fs)+1
    (all zeros when the schedule has no overrun window).
    """
    sim = (params or {}).get("sim", {})
    n_samp = int(round(float(fd.t[-1]) * fs)) + 1
    sig = np.zeros(n_samp)
    info = {"windows": [], "pops": 0, "events": [], "peak_pa": 0.0, "rms_pa": 0.0}
    if not bool(sim.get("overrun_pops", True)):
        return sig, info
    cfg = _cfg(params)
    windows = detect_overrun_windows(fd.t, fd.rpm, fd.load,
                                     thresh=cfg["overrun_thresh"],
                                     min_rpm=cfg["overrun_min_rpm"],
                                     load_max=cfg["overrun_load_max"],
                                     max_dur=cfg["overrun_max_dur"])
    if not windows:
        return sig, info
    rng = np.random.default_rng(int(cfg["overrun_seed"] if seed is None else seed))
    cache = {}
    for (t0, t1) in windows:
        T = max(t1 - t0, 0.0)
        if T <= 0.0:
            continue
        tm = 0.5 * (t0 + t1)
        rpm_w = float(np.interp(tm, fd.t, fd.rpm))
        load_w = float(np.interp(tm, fd.t, fd.load))
        key = (int(round(rpm_w / 25.0)), round(load_w, 2))
        if key not in cache:
            cache[key] = pop_impulse_responses(
                params, rpm_w, load_w, fs=fs,
                f_max=min(cfg["overrun_pop_fmax"], float(f_max)))
        ir = cache[key]
        if tonal is not None:
            i0 = int(max(0, round(t0 * fs)))
            i1 = int(min(len(tonal), round(t1 * fs)))
            ref = float(np.sqrt(np.mean(tonal[i0:i1] ** 2))) if i1 > i0 else 0.0
        else:
            ref = 0.0
        if ref <= 1e-9:
            j = int(np.clip(round(tm / max(float(fd.t[-1]), 1e-9) * (len(fd.rpm) - 1)),
                            0, len(fd.rpm) - 1))
            ref = float(np.sqrt(0.5 * np.sum(np.abs(fd.A[j, :]) ** 2)))
        n_ev = max(1, int(rng.poisson(max(cfg["overrun_pop_rate"], 0.0) * T)))
        times = np.sort(t0 + rng.uniform(0.0, 1.0, n_ev) * T)
        info["windows"].append([round(float(t0), 3), round(float(t1), 3)])
        for tp in times:
            g_db = cfg["overrun_pop_gain_db"] + rng.normal(0.0, cfg["overrun_pop_spread_db"])
            if rng.random() < 0.30:          # soft burble
                g_db -= 10.0
            g_db = float(np.clip(g_db, -24.0, 18.0))
            amp = ref * 10.0 ** (g_db / 20.0)
            which = rng.random()
            if which < 0.40:
                h = ir["sym"]                        # both banks in phase
            elif which < 0.70:
                h = 0.5 * ir["sym"] + 0.5 * ir["anti"]   # bank A only
            else:
                h = 0.5 * ir["sym"] - 0.5 * ir["anti"]   # bank B only
            i0 = int(round(float(tp) * fs))
            if i0 >= n_samp:
                continue
            n_add = min(len(h), n_samp - i0)
            sig[i0:i0 + n_add] += amp * h[:n_add]
            info["events"].append({"t": round(float(tp), 4), "gain_db": round(g_db, 2)})
            info["pops"] += 1
    info["events"].sort(key=lambda e: e["t"])
    if info["pops"]:
        info["peak_pa"] = float(np.max(np.abs(sig)))
        info["rms_pa"] = float(np.sqrt(np.mean(sig ** 2)))
    if verbose:
        print(f"  overrun: {len(windows)} window(s), {info['pops']} pop(s)")
    return sig, info

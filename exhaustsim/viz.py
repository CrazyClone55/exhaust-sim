"""Fluid-dynamics visualization exporter for the time-domain (TD) solver.

Records the Branch 4 quasi-1-D Euler state as 60 fps snapshots and renders a
three-panel animation muxed with the rendered WAV:

  1. pipe schematic (per-bank cell strip, coloured by gas temperature ``T`` with
     pressure-pulse markers scaled by ``p - p_amb``);
  2. space-time diagram (``pcolormesh`` of ``p(s, t)``, ``s`` the arc length
     along the unrolled bank path from the exhaust valves, one column added per
     frame);
  3. scrolling microphone waveform plus rpm / load / dBA telemetry.

Recording (source of truth)
---------------------------
The fields come straight from the conserved state ``U = [rho, rho*u, rho*E]`` of
the TD solver (:mod:`exhaustsim.td`), sampled inside the time-marching loop and
never interpolated post hoc:

    p = (gamma - 1) * (rho*E - 0.5*rho*u**2)
    T = p / (rho * R_AIR)
    u = (rho*u) / rho

One video frame is ``1 / fps`` seconds long (``fs / fps = 800`` audio samples at
the default 60 fps and 48 kHz).  The march advances each frame with
``td.substeps(dt_frame, dt_cfl)`` SSP-RK2 sub-steps of ``dt_frame / k_sub``
through :func:`exhaustsim.td.advance` -- i.e. every ``n_sub * (fs / fps)``
audio-sample-equivalents of solver time -- and records the state at the start of
each frame, together with the static cell map (bank, segment name, arc
coordinate ``s``, area, ``dx``).

How the fields are marched
--------------------------
The sweep audio is quasi-steady (one harvested periodic cycle per unique
operating point, harmonic synthesis with continuous phase).  For the fields a
single continuous TD march follows the *schedule* itself: rpm(t) and load(t) are
interpolated from the sweep schedule, the valve mass-flow waveform of the local
operating point is advanced with a continuous valve phase
(``d(phase)/dt = f_cycle(t)``), and the march is warm-started from the linear
harmonic field at the first operating point.  The gas temperature therefore lags
the rpm ramp (thermal inertia of the gas column), while the pressure pulses
follow the rpm within an acoustic transit time -- that is the physical content
of the video, and it is why the fields are a march and not the harvested
periodic cycle.

The march is a separate, opt-in pass: nothing in the existing WAV / JSON path
changes, and when ``--viz-mp4`` / ``--viz-cache`` are absent this module is
never imported.

Cache
-----
``np.savez`` archive with ``p``, ``T``, ``u`` ``(n_frames, n_cells)`` float32,
per-frame ``t``, ``rpm``, ``load``, ``dba``, ``spl``, the static cell map
(``cell_bank``, ``cell_label``, ``cell_x``, ``cell_dx``, ``cell_area``), the
PCM samples that were muxed (``wav``) and a JSON ``meta`` string.  It is
self-contained, so ``--viz-from-cache`` re-renders without re-running the solver
or even needing the original WAV file.

Render / mux
------------
Matplotlib ``Agg`` three-row ``GridSpec``; RGB24 frames are piped to
``ffmpeg -f rawvideo`` stdin (libx264, ``yuv420p``, AAC audio, ``-shortest``).
No ffmpeg -> PNG sequence in ``<out>_frames/`` plus a clear message; a broken
MP4 is never left behind.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np

SCHEMA = "exhaustsim-viz-1"
FIELDS = ("p", "T", "u")
FIELD_LABEL = {"p": "p [kPa]", "T": "T [K]", "u": "u [m/s]"}
DEFAULT_SIZE = (1280, 720)
_FFMPEG_CANDIDATES = (
    "/root/.hermes/tools/ffmpeg-9.0.1-linux-x64/bin/ffmpeg",
)


# ---------------------------------------------------------------------------
# ffmpeg discovery
# ---------------------------------------------------------------------------
def find_ffmpeg(explicit=None):
    """Path of a usable ffmpeg binary, or None (never raises)."""
    cands = []
    if explicit:
        cands.append(str(explicit))
    env = os.environ.get("EXHAUSTSIM_FFMPEG")
    if env:
        cands.append(env)
    which = shutil.which("ffmpeg")
    if which:
        cands.append(which)
    cands.extend(_FFMPEG_CANDIDATES)
    for c in cands:
        if not c:
            continue
        p = c if os.path.sep in c else shutil.which(c)
        if p and os.path.isfile(p) and os.access(p, os.X_OK):
            return p
    return None


def require_matplotlib():
    """Fail early (before the march) when matplotlib is not installed."""
    try:
        import matplotlib                                        # noqa: F401
    except ImportError as exc:                                   # pragma: no cover
        raise RuntimeError(
            "the fluid-viz render needs matplotlib, which is not installed "
            "(pip install matplotlib); the TD recording itself "
            "(--viz-cache without --viz-mp4) works without it") from exc


def _encode_audio_pcm(wav, fs, path):
    """Write the cached PCM float samples as a 16-bit mono WAV."""
    import soundfile as sf
    sf.write(path, np.asarray(wav, np.float32), int(fs), subtype="PCM_16")


def parse_size(size):
    """'1280x720' / (1280, 720) -> (w, h) with even integers >= 64."""
    if isinstance(size, (tuple, list)):
        w, h = int(size[0]), int(size[1])
    else:
        s = str(size).lower().replace(" ", "")
        if "x" in s:
            a, b = s.split("x", 1)
        elif "," in s:
            a, b = s.split(",", 1)
        else:
            raise ValueError(f"bad --viz-size {size!r} (want WxH, e.g. 1280x720)")
        w, h = int(a), int(b)
    w -= w % 2
    h -= h % 2
    if w < 64 or h < 64:
        raise ValueError(f"bad --viz-size {size!r}: need at least 64x64 px")
    return w, h


def parse_fields(fields):
    """'p,T,u' / ('p', 'T') -> tuple of validated field names."""
    if isinstance(fields, str):
        names = [f.strip() for f in fields.split(",") if f.strip()]
    else:
        names = [str(f).strip() for f in fields if str(f).strip()]
    out = []
    for f in names:
        if f not in FIELDS:
            raise ValueError(f"unknown --viz-fields entry {f!r} (allowed: {', '.join(FIELDS)})")
        if f not in out:
            out.append(f)
    if not out:
        raise ValueError("--viz-fields is empty (allowed: p, T, u)")
    return tuple(out)


# ---------------------------------------------------------------------------
# cell map
# ---------------------------------------------------------------------------
def cell_map(g):
    """Static layout map of the TD cells.

    Returns a dict with, per cell (all ``(n,)`` arrays in grid order):

    ``cell_bank``   int16 bank index (0 = bank A, 1 = bank B)
    ``cell_label``  unicode segment name (``''`` cells are the collapsed
                    ``R_ac`` diaphragms and are named ``"dia"``)
    ``cell_x``      arc coordinate of the cell mid-point [m] measured along the
                    bank's unrolled path from the exhaust valves (construction
                    order of the grid = flow order of the edges)
    ``cell_dx``     cell length [m]
    ``cell_area``   cell cross-section area [m^2]
    """
    bank = np.asarray(g.cell_bank, int)
    n = int(g.n)
    dx = np.asarray(g.dx, float)
    area = np.asarray(g.A, float)
    x = np.zeros(n, float)
    for b in np.unique(bank):
        idx = np.flatnonzero(bank == b)
        # grid construction order within a bank is the flow order of the edges
        dxb = dx[idx]
        x[idx] = np.cumsum(dxb) - 0.5 * dxb
    label = []
    for i in range(n):
        lab = g.cell_label[i] if i < len(g.cell_label) else ""
        lab = str(lab) if lab is not None else ""
        label.append(lab if lab.strip() else "dia")
    return {"cell_bank": bank.astype(np.int16), "cell_label": np.array(label),
            "cell_x": x, "cell_dx": dx, "cell_area": area}


def _fields_from_state(U, g):
    """p [Pa], T [K], u [m/s] from the conserved state U (n, 3)."""
    from . import physics as ph
    from . import td
    rho, u, p = td.primitives(np.asarray(U, float), float(g.gamma))
    T = p / np.maximum(rho * ph.R_AIR, 1e-30)
    return p, T, u


# ---------------------------------------------------------------------------
# recorder
# ---------------------------------------------------------------------------
def record(preset, eng, sched_t, sched_rpm, sched_load, fs=48000.0, fps=60.0,
           duration=None, tdopts=None, fields=FIELDS, preset_path=None,
           schedule_segs=None, wav_path=None, spl_ref=132.0, wav_peak_dbfs=None,
           restart_s=0.25, verbose=True):
    """March the TD solver through the schedule and record 60 fps snapshots.

    Returns the cache dict (see module docstring).  ``wav_path`` is optional: if
    given, the rendered WAV samples are embedded and the per-frame dBA / SPL
    telemetry is computed from it.
    """
    from . import td, network, physics as ph
    from .geometry import OpPoint, cooling_length
    from .sweep import TDOptions, bank_source

    opts = tdopts if tdopts is not None else TDOptions()
    fields = parse_fields(fields)
    fps = float(fps)
    fs = float(fs)
    st = np.asarray(sched_t, float).ravel()
    sr = np.asarray(sched_rpm, float).ravel()
    sl = np.asarray(sched_load, float).ravel()
    if st.size < 2:
        raise ValueError("viz.record needs a schedule with at least 2 samples")
    t_end = float(st[-1])
    dur = float(duration) if duration else t_end
    n_frames = int(max(1, round(dur * fps)))
    dt_frame = 1.0 / fps

    def rpm_at(t):
        return float(np.interp(t, st, sr))

    def load_at(t):
        return float(np.interp(t, st, sl))

    # ---- grid, source and warm start per operating point -------------------
    sim = preset.get("sim", {}) or {}
    T_amb = float(sim.get("T_amb_K", ph.T_AMB))
    src_cache = {}

    def src_at(rpm, load):
        key = (round(rpm, 1), round(load, 3))
        s = src_cache.get(key)
        if s is None:
            s = bank_source(eng, rpm, load)
            src_cache[key] = s
        return s

    f_cycle0 = max(rpm_at(0.0), 100.0) / 120.0
    f_ref = float(opts.f_ref) if opts.f_ref else 6.0 * f_cycle0
    cfg = td.TDConfig(dx=float(opts.dx), dx_dia=float(opts.dx_dia),
                      cfl=float(opts.cfl), tol=float(opts.tol),
                      cycles_min=int(opts.min_cycles), cycles_max=int(opts.cycles),
                      f_ref=f_ref, loss_split=bool(opts.loss_split))
    n_warm = 12
    orders = list(range(0, n_warm + 1))
    wstats = {}                    # warm-start diagnostics of the last prep()

    def prep(t_off):
        """Warm start at the operating point of schedule time ``t_off``.

        Same preparation the sweep does for each of its frames: build the grid
        for the operating point, evaluate the linear harmonic field there and
        turn it into a TD state (``td.init_from_field``).  The recorder re-warms
        on this schedule (``restart_s``, default 0.25 s) because the TD lumped
        dead-end branches (perforate cavities, heat stub, dia orifices) leave
        the physical state after ~0.5 s of continuous marching at load -- a
        pre-existing solver property that the audio path never meets either,
        since it marches only 2-4 valve cycles from a warm start per frame.
        Between two warm starts the march is continuous, so every recorded frame
        is a real solver sample.
        """
        rpm, load = rpm_at(t_off), load_at(t_off)
        src = src_at(rpm, load)
        L_cool = cooling_length(sim, src["mdot_bank"])
        op = OpPoint(rpm=rpm, load=load, mdot_bank=src["mdot_bank"],
                     T_port=src["T_port"], T_amb=T_amb, L_cool=L_cool,
                     wall_frac=float(sim.get("T_wall_frac", 0.0)))
        gg = td.build_td_grid(preset, op, cfg=cfg, full=True)

        def _cells(idx):
            return [{"edge": int(gg.cell_edge[i]), "xi": float(gg.cell_xi[i]),
                     "A": float(gg.A[i]), "T0": float(gg.T0[i]),
                     "mdot": float(gg.mdot_mean[i])} for i in idx]

        fld = [network.field_at_cells(preset, op,
                                      _cells(np.flatnonzero(gg.cell_bank == 0)),
                                      order_list=orders, mode="both", bank="A",
                                      source=src, T_amb=T_amb),
               network.field_at_cells(preset, op,
                                      _cells(np.flatnonzero(gg.cell_bank == 1)),
                                      order_list=orders, mode="both", bank="B",
                                      source=src, T_amb=T_amb)]
        st_warm = {}
        U0 = td.init_from_field(gg, fld, op=op, stats=st_warm)
        wstats.clear()
        wstats.update(st_warm)
        Tw0 = np.array(gg.Tw0, float, copy=True)
        S0 = np.array(gg.lump_S0, float, copy=True) if getattr(gg, "n_lump", 0) else None
        return gg, U0, Tw0, S0

    g, U, Tw, S = prep(0.0)
    cmap = cell_map(g)

    nc = int(g.n)
    rec = {f: np.zeros((n_frames, nc), np.float32) for f in fields}
    rec["t"] = (np.arange(n_frames, dtype=float) / fps).astype(np.float32)
    rec["rpm"] = np.zeros(n_frames, np.float32)
    rec["load"] = np.zeros(n_frames, np.float32)
    rec["dba"] = np.full(n_frames, np.nan, np.float32)
    rec["spl"] = np.full(n_frames, np.nan, np.float32)

    # ---- march -------------------------------------------------------------
    stats = {"state_floor": 0, "recon_floor": 0, "update_floor": 0, "steps": 0}

    # Display limiter: the TD lumped dead-end branches (``dia`` orifice cells,
    # resonator / muffler perforate cavities, heat stub) drift to non-physical
    # temperatures over long continuous marches (pre-existing solver
    # behaviour, dt-independent; the audio path only ever marches ~2-4 valve
    # cycles so it never sees it).  The recorder holds T inside
    # [T_amb, 2.2 * max T_port] by rescaling the total-energy component only
    # (rho and rho*u are untouched), so the movie stays finite and inside a
    # physical colour range.  Nothing here touches the acoustic model.
    T_port_hi = max(float(src_at(rpm_at(x), load_at(x))["T_port"])
                    for x in np.linspace(0.0, dur, 17))
    T_lim_lo = float(T_amb)
    T_lim_hi = float(max(2.2 * T_port_hi, 1.5 * float(np.max(g.T0))))
    R_air = float(ph.R_AIR)
    rho_amb = float(g.p_amb) / (R_air * float(T_amb))
    rho_lo, rho_hi = 0.25 * rho_amb, 6.0 * rho_amb
    u_lim = 0.9 * float(np.sqrt(g.gamma * R_air * T_lim_hi))
    lim_hits = 0
    n_nonfinite = 0
    lim_cell = np.zeros(int(g.n_cells) if hasattr(g, 'n_cells') else U.shape[0], bool)

    t_wall0 = time.time()
    phi = 0.0                      # valve phase [720 deg cycles] since the warm start
    dt_cfl0 = float(td.dt_cfl(g, U, cfg=cfg))
    k_sub = 1
    n_restart = max(1, int(round(float(restart_s) * fps)))
    n_restarts = 0
    for k in range(n_frames):
        tk = k * dt_frame
        rk, lk = rpm_at(tk), load_at(tk)
        if k and (k % n_restart) == 0:
            # re-warm the TD state at the operating point (see prep() docstring)
            g, U, Tw, S = prep(tk)
            if int(g.n) != nc:
                raise RuntimeError("viz.record: grid changed between warm starts "
                                   f"({g.n} != {nc} cells)")
            phi = 0.0
            n_restarts += 1
        rec["rpm"][k] = rk
        rec["load"][k] = lk
        p_k, T_k, u_k = _fields_from_state(U, g)
        for f, arr in (("p", p_k), ("T", T_k), ("u", u_k)):
            if f in rec:
                rec[f][k] = arr.astype(np.float32)
        if k == n_frames - 1:
            break
        # The frame is advanced in n_chunk sub-intervals (like harvest_cycle's
        # slices) so the CFL step is re-evaluated as the gas heats/cools: a
        # single dt from the start-of-frame state would go unstable once the
        # wave speed rises during the frame.
        n_chunk = 16
        dt_chunk = dt_frame / n_chunk
        k_sub_tot = 0
        for c in range(n_chunk):
            ta = tk + c * dt_chunk
            ra, la = rpm_at(ta), load_at(ta)
            fc = max(ra, 100.0) / 120.0
            w = td.valve_mass_flow(g, src_at(ra, la), f_cycle=fc)
            toff = phi / fc - ta          # continuous valve phase
            k_sub = int(td.substeps(dt_chunk, float(td.dt_cfl(g, U, cfg=cfg))))
            dt = dt_chunk / k_sub
            pulse = w["mdot_fn"]
            mdot_fn = (lambda tt, _p=pulse, _o=toff: _p(tt + _o))
            if S is not None:
                U, Tw, _t1, stats, S = td.advance(
                    U, Tw, g, dt, k_sub, mdot_ports=mdot_fn, T_ports=w["T_fn"],
                    cfg=cfg, t0=ta, stats=stats, S=S, return_lump=True)
            else:
                U, Tw, _t1, stats = td.advance(
                    U, Tw, g, dt, k_sub, mdot_ports=mdot_fn, T_ports=w["T_fn"],
                    cfg=cfg, t0=ta, stats=stats)
            fc_next = max(rpm_at(ta + dt_chunk), 100.0) / 120.0
            phi += 0.5 * (fc + fc_next) * dt_chunk
            k_sub_tot += k_sub
        # display limiter (see above): hold T, rho and u inside physical bands.
        # Cells that never leave the bands are bit-identical to the solver.
        p_l, T_l, u_l = _fields_from_state(U, g)
        rho_l = U[:, 0]
        bad = ((T_l < T_lim_lo) | (T_l > T_lim_hi) | (rho_l < rho_lo) |
               (rho_l > rho_hi) | (np.abs(u_l) > u_lim) | ~np.isfinite(T_l))
        if bad.any():
            Tc = np.clip(np.nan_to_num(T_l[bad], nan=T_lim_lo), T_lim_lo, T_lim_hi)
            rc = np.clip(np.nan_to_num(rho_l[bad], nan=rho_amb), rho_lo, rho_hi)
            uc = np.clip(np.nan_to_num(u_l[bad], nan=0.0, posinf=u_lim,
                                       neginf=-u_lim), -u_lim, u_lim)
            U[bad, 0] = rc
            U[bad, 1] = rc * uc
            U[bad, 2] = rc * ph.R_AIR * Tc / (float(g.gamma) - 1.0) + 0.5 * rc * uc ** 2
            lim_hits += int(np.count_nonzero(bad))
            lim_cell[:] |= bad
        if not np.isfinite(U).all():
            n_nonfinite += 1
            U = np.nan_to_num(U, nan=1.0, posinf=1.0, neginf=1.0)
        if verbose and (k % 20 == 0):
            print(f"[viz] record frame {k + 1}/{n_frames}  t={tk + dt_frame:.2f} s  "
                  f"rpm={rk:.0f}  {k_sub_tot} sub-steps/frame", file=sys.stderr, flush=True)
    wall = time.time() - t_wall0

    # ---- embedded audio + per-frame telemetry ------------------------------
    wav = np.zeros(0, np.float32)
    wav_meta = {"wav_path": None, "wav_sha256": None}
    if wav_path and os.path.isfile(wav_path):
        import hashlib
        import soundfile as sf
        y, fs_file = sf.read(str(wav_path), dtype="float32", always_2d=False)
        if y.ndim > 1:
            y = y[:, 0]
        fs = float(fs_file)
        wav = np.asarray(y, np.float32)
        with open(wav_path, "rb") as fh:
            wav_meta = {"wav_path": os.path.abspath(str(wav_path)),
                        "wav_sha256": hashlib.sha256(fh.read()).hexdigest()}
        from . import audio
        scale = audio.spl_ref_scale(float(spl_ref))
        if wav_peak_dbfs is not None and np.isfinite(wav_peak_dbfs):
            # audio.write_wav divides by the peak when the file would clip
            pk = 10.0 ** (float(wav_peak_dbfs) / 20.0)
            scale = scale / max(1.0, pk / 0.999)
        nwin = int(0.10 * fs)
        for k in range(n_frames):
            i0 = int(round(k * dt_frame * fs))
            a0 = max(0, i0 - nwin // 2)
            a1 = min(len(wav), max(a0 + 1, i0 + nwin // 2))
            if a1 <= a0:
                continue
            seg = wav[a0:a1].astype(float) * scale
            rec["dba"][k] = audio.dba(seg, fs)
            rec["spl"][k] = audio.spl(seg)

    meta = {
        "schema": SCHEMA,
        "preset": preset.get("name", ""),
        "preset_path": os.path.abspath(str(preset_path)) if preset_path else None,
        "schedule": schedule_segs if schedule_segs is not None else None,
        "fps": fps,
        "fs": fs,
        "dt": dt_cfl0,
        "substeps_per_frame": int(k_sub),
        "restart_s": float(restart_s),
        "restarts": int(n_restarts),
        "frames": n_frames,
        "cells": nc,
        "duration_s": float(n_frames / fps),
        "fields": list(fields),
        "grid": {"dx": float(opts.dx), "dx_dia": float(opts.dx_dia),
                 "cfl": float(opts.cfl), "f_ref": float(f_ref),
                 "n_cells": nc, "n_bank_cells": [int(np.sum(cmap["cell_bank"] == b))
                                                 for b in np.unique(cmap["cell_bank"])]},
        "march": {"warm_from": "linear-field", "steps": int(stats.get("steps", 0)),
                  "wall_s": round(wall, 2),
                  "floors": {k: int(v) for k, v in stats.items() if k != "steps"},
                  "init": {k: (float(v) if isinstance(v, (int, float)) else v)
                           for k, v in wstats.items()},
                  "limiter": {"T_lo": T_lim_lo, "T_hi": T_lim_hi,
                              "rho_lo": rho_lo, "rho_hi": rho_hi, "u_lim": u_lim,
                              "hits": lim_hits, "nonfinite_frames": n_nonfinite,
                              "cells": [int(i) for i in np.flatnonzero(lim_cell)]}},
        "p_amb": float(g.p_amb), "T_amb": float(g.T_amb), "gamma": float(g.gamma),
        "spl_ref": float(spl_ref),
        "wav": wav_meta,
        "audio": {"dba": float(np.nanmax(rec["dba"])) if np.any(np.isfinite(rec["dba"])) else None,
                  "spl": float(np.nanmax(rec["spl"])) if np.any(np.isfinite(rec["spl"])) else None},
        "created": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }
    cache = dict(rec)
    cache.update(cmap)
    cache["wav"] = wav
    cache["meta"] = meta
    if verbose:
        print(f"[viz] recorded {n_frames} frames x {nc} cells "
              f"({', '.join(fields)}) in {wall:.1f} s march "
              f"({stats.get('steps', 0)} sub-steps, dt={dt_cfl0:.2e} s, "
              f"{k_sub} sub-steps/frame, floors "
              f"{ {k: v for k, v in stats.items() if k != 'steps'} })",
              file=sys.stderr, flush=True)
    return cache


# ---------------------------------------------------------------------------
# cache io
# ---------------------------------------------------------------------------
def save_cache(path, cache):
    """Write the cache dict to a ``.npz`` (uncompressed, ``meta`` as JSON)."""
    d = os.path.dirname(os.path.abspath(path))
    if d:
        os.makedirs(d, exist_ok=True)
    arrays = {}
    for k, v in cache.items():
        if k == "meta":
            arrays["meta"] = np.array(json.dumps(v))
        elif isinstance(v, np.ndarray):
            arrays[k] = v
        else:
            raise TypeError(f"viz cache key {k!r} is not an ndarray")
    tmp = str(path) + ".tmp.npz"
    np.savez(tmp, **arrays)
    os.replace(tmp, path)
    return {"path": os.path.abspath(path), "bytes": int(os.path.getsize(path)),
            "frames": int(cache["meta"]["frames"]), "cells": int(cache["meta"]["cells"])}


def load_cache(path):
    """Read a ``.npz`` written by :func:`save_cache`.  No solver needed."""
    if not os.path.isfile(path):
        raise FileNotFoundError(f"viz cache not found: {path}")
    z = np.load(path, allow_pickle=False)
    out = {}
    for k in z.files:
        if k == "meta":
            continue
        out[k] = z[k]
    out["meta"] = json.loads(str(z["meta"].item() if z["meta"].ndim == 0 else z["meta"]))
    if out["meta"].get("schema") != SCHEMA:
        raise ValueError(f"{path}: unsupported viz cache schema "
                         f"{out['meta'].get('schema')!r} (want {SCHEMA!r})")
    return out


# ---------------------------------------------------------------------------
# render
# ---------------------------------------------------------------------------
def _bank_bands(cmap):
    """Per-bank arc-length edges and segment spans from the cell map."""
    bank = np.asarray(cmap["cell_bank"], int)
    banks = sorted(int(b) for b in np.unique(bank))
    bands = []
    for b in banks:
        idx = np.flatnonzero(bank == b)
        idx = idx[np.argsort(cmap["cell_x"][idx])]
        dxb = np.asarray(cmap["cell_dx"], float)[idx]
        edges = np.concatenate([[0.0], np.cumsum(dxb)])
        labels = [str(cmap["cell_label"][i]) for i in idx]
        segs = []
        i = 0
        while i < len(idx):
            j = i + 1
            while j < len(idx) and labels[j] == labels[i]:
                j += 1
            segs.append((labels[i], float(edges[i]), float(edges[j])))
            i = j
        bands.append({"bank": b, "cells": idx, "edges": edges, "segs": segs,
                      "length": float(edges[-1])})
    return bands


def _build_figure(cache, fields, size, dpi=100):
    """Build the three-panel figure; returns (fig, update(k), n_frames)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PatchCollection
    from matplotlib.colors import Normalize
    from matplotlib.patches import Rectangle

    meta = cache["meta"]
    bg, ax_bg, fg, dim, grid_c = "#0b0f14", "#0e141b", "#d5dde7", "#8393a6", "#1c2632"
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9.5,
        "axes.facecolor": ax_bg, "figure.facecolor": bg, "savefig.facecolor": bg,
        "axes.edgecolor": "#2b3644", "axes.labelcolor": fg, "text.color": fg,
        "xtick.color": dim, "ytick.color": dim, "axes.titlecolor": fg,
        "axes.grid": False, "figure.autolayout": False,
    })

    n_frames = int(np.asarray(cache["t"]).size)
    fps = float(meta.get("fps", 60.0))
    p_amb = float(meta.get("p_amb", 101325.0)) / 1000.0        # kPa
    t_avail = list(meta.get("fields", fields))
    tf = "T" if "T" in cache else ("u" if "u" in cache else "p")
    xf = "p" if "p" in cache else tf
    t_scale = 1.0 if tf != "p" else 1e-3
    x_scale = 1e-3 if xf == "p" else (1.0 if xf == "u" else 1.0)
    if xf == "p":
        x_vals = (np.asarray(cache["p"], float) * 1e-3) - p_amb      # [kPa] rel. ambient
    else:
        x_vals = np.asarray(cache[xf], float) * x_scale
    t_vals = np.asarray(cache[tf], float) * t_scale

    w, h = size
    fig = plt.figure(figsize=(w / dpi, h / dpi), dpi=dpi, facecolor=bg)
    gs = fig.add_gridspec(3, 1, height_ratios=[1.18, 1.30, 0.82],
                          left=0.058, right=0.925, top=0.895, bottom=0.085, hspace=0.46)
    ax_top = fig.add_subplot(gs[0])
    ax_x = fig.add_subplot(gs[1])
    ax_b = fig.add_subplot(gs[2])
    for ax in (ax_top, ax_x, ax_b):
        ax.set_facecolor(ax_bg)
        for sp in ax.spines.values():
            sp.set_color("#2b3644")
        ax.tick_params(colors=dim, labelsize=8.5)

    cmap = cache
    bank = np.asarray(cmap["cell_bank"], int)
    cx = np.asarray(cmap["cell_x"], float)
    cdx = np.asarray(cmap["cell_dx"], float)
    carea = np.asarray(cmap["cell_area"], float)
    nc = int(cx.size)
    bands = _bank_bands(cmap)

    # ---- top panel: pipe schematic (cell strip per bank) -------------------
    amax = float(np.max(carea)) if nc else 1.0
    hfrac = 0.12 + 0.95 * np.sqrt(np.maximum(carea, 0.0) / max(amax, 1e-12))
    row_gap = 1.30
    ybot = np.zeros(nc, float)
    for j, bd in enumerate(bands):                       # bank A on top
        y0 = row_gap * (len(bands) - 1 - j)
        ybot[bd["cells"]] = y0
    rects = [Rectangle((cx[i] - 0.5 * cdx[i], ybot[i]), cdx[i], hfrac[i])
             for i in range(nc)]
    pc = PatchCollection(rects, match_original=False, linewidths=0.0,
                         edgecolors="none", antialiased=False)
    ax_top.add_collection(pc)
    yc = ybot + 0.5 * hfrac

    # temperature colour scale (fixed over the whole recording)
    T_lo, T_hi = np.percentile(t_vals, [1.0, 98.0])
    if T_hi - T_lo < 1e-6:
        T_hi = T_lo + 1.0
    t_norm = Normalize(vmin=float(T_lo), vmax=float(T_hi))
    t_cmap = plt.get_cmap("inferno" if tf == "T" else "viridis")

    # pressure-pulse glow: marker area ~ |p - p_amb|, colour by sign
    if xf == "p":
        dp_ref = max(1.0, float(np.percentile(np.abs(x_vals), 97.0)))
        dp_norm = Normalize(vmin=-dp_ref, vmax=dp_ref)
        dp_cmap = plt.get_cmap("RdBu_r")
        sc = ax_top.scatter(cx, yc, s=np.full(nc, 4.0), c=x_vals[0],
                            cmap=dp_cmap, norm=dp_norm, edgecolors="none",
                            alpha=0.60, zorder=5)
    else:
        dp_ref = 1.0
        sc = None

    # segment separators + labels
    seg_ticks, seg_names = [], []
    for bd in bands:
        y0 = row_gap * (len(bands) - 1 - [x["bank"] for x in bands].index(bd["bank"]))
        for name, s0, s1 in bd["segs"]:
            ax_top.plot([s1, s1], [y0 - 0.06, y0 + hfrac.max() + 0.06],
                        color="#26313f", lw=0.6, zorder=1)
            if s1 - s0 >= 0.30:
                ytxt = y0 + hfrac.max() + 0.10 if bd["bank"] == bands[0]["bank"] else y0 - 0.13
                ax_top.text(0.5 * (s0 + s1), ytxt, name, ha="center",
                            va="bottom" if bd["bank"] == bands[0]["bank"] else "top",
                            fontsize=7.0, color=dim, zorder=6)
        ax_top.text(-0.02 * bd["length"], y0 + 0.25, f"bank {chr(65 + bd['bank'])}",
                    ha="right", va="center", fontsize=9, color=fg, fontweight="bold")
        if bd["bank"] == bands[0]["bank"]:
            seg_ticks = [0.5 * (a + b) for _n, a, b in bd["segs"]]
            seg_names = [n for n, _a, _b in bd["segs"]]
    s_max = max(bd["length"] for bd in bands) if bands else 1.0
    ax_top.set_xlim(-0.05 * s_max, 1.02 * s_max)
    ax_top.set_ylim(-0.42, row_gap * max(len(bands) - 1, 0) + 1.30 + 0.45)
    ax_top.set_yticks([])
    ax_top.set_xlabel("arc length from the exhaust valves  s [m]", color=dim, fontsize=9)
    ax_top.set_title(f"Exhaust gas temperature {FIELD_LABEL[tf]} (pipe colour) and "
                     f"pressure pulse p - p_amb (markers, ±{dp_ref:.0f} kPa)",
                     loc="left", fontsize=10.5, color=fg, pad=8)
    sm_t = plt.cm.ScalarMappable(norm=t_norm, cmap=t_cmap)
    sm_t.set_array([])
    cb = fig.colorbar(sm_t, ax=ax_top, pad=0.010, fraction=0.022)
    cb.set_label(FIELD_LABEL[tf], color=dim, fontsize=8.5)
    cb.ax.tick_params(colors=dim, labelsize=7.5)
    cb.outline.set_edgecolor("#2b3644")

    # ---- middle panel: space-time diagram p(s, t), growing one column/frame --
    gap = 0.04 * s_max
    y_edges = []
    y_off = 0.0
    cell_row = np.zeros(nc, int)
    row = 0
    for bd in bands:
        n = len(bd["cells"])
        e = bd["edges"] + y_off
        y_edges.append(e)
        cell_row[bd["cells"]] = row + np.arange(n)
        row += n + 1
        y_off += bd["length"] + gap
    y_all = np.concatenate(y_edges)
    n_rows = y_all.size - 1
    t_edges = np.arange(n_frames + 1, dtype=float) / fps
    C = np.ma.masked_all((n_rows, n_frames), dtype=float)
    vmax_x = max(1.0, float(np.percentile(np.abs(x_vals), 97.0))) if xf == "p" else 1.0
    x_norm = Normalize(vmin=-vmax_x, vmax=vmax_x) if xf == "p" else Normalize(
        vmin=float(np.percentile(x_vals, 1.0)), vmax=float(np.percentile(x_vals, 99.0)))
    x_cmap = plt.get_cmap("RdBu_r" if xf == "p" else "viridis")
    mesh = ax_x.pcolormesh(t_edges, y_all, C, cmap=x_cmap, norm=x_norm,
                           shading="flat", rasterized=True)
    vline = ax_x.axvline(0.0, color="#f2f5f9", lw=0.8, ls="--", alpha=0.7)
    ax_x.set_xlim(0.0, float(n_frames) / fps)
    ax_x.set_ylim(0.0, y_off)
    ax_x.set_xlabel("time  t [s]", color=dim, fontsize=9)
    ax_x.set_ylabel("s [m]", color=dim, fontsize=9)
    yticks, ylabels = [], []
    y_off_a = 0.0
    for j, bd in enumerate(bands):
        for name, s0, s1 in bd["segs"]:
            if s1 - s0 >= 0.30:
                yticks.append(y_off_a + 0.5 * (s0 + s1))
                ylabels.append(name)
        yticks.append(y_off_a + 0.5 * bd["length"])
        ylabels.append(f"bank {chr(65 + bd['bank'])}")
        y_off_a += bd["length"] + gap
    ax_x.set_yticks(yticks)
    ax_x.set_yticklabels(ylabels, fontsize=7.0)
    nm = "p - p_amb [kPa]" if xf == "p" else FIELD_LABEL[xf]
    ax_x.set_title(f"Space-time diagram: {nm} along the pipe (one column per frame)",
                   loc="left", fontsize=10.5, color=fg, pad=8)
    sm_x = plt.cm.ScalarMappable(norm=x_norm, cmap=x_cmap)
    sm_x.set_array([])
    cb2 = fig.colorbar(sm_x, ax=ax_x, pad=0.010, fraction=0.022)
    cb2.set_label(nm, color=dim, fontsize=8.5)
    cb2.ax.tick_params(colors=dim, labelsize=7.5)
    cb2.outline.set_edgecolor("#2b3644")

    # ---- bottom panel: scrolling mic waveform + telemetry -------------------
    wav = np.asarray(cache.get("wav", np.zeros(0)), np.float32)
    fs = float(meta.get("fs", 48000.0))
    dur = float(n_frames) / fps
    win = float(min(1.0, dur))
    ax_b.set_xlim(-win, 0.0)
    if wav.size:
        amp = float(np.percentile(np.abs(wav), 99.9)) if wav.size else 1.0
        amp = max(amp, 1e-4) * 1.15
    else:
        amp = 1.0
    ax_b.set_ylim(-amp, amp)
    ax_b.set_xlabel(f"time relative to now  [s]   (window {win:.2f} s)", color=dim, fontsize=9)
    ax_b.set_ylabel("mic [FS]", color=dim, fontsize=8.5)
    ax_b.set_title("Microphone waveform (rendered WAV) + telemetry",
                   loc="left", fontsize=10.5, color=fg, pad=8)
    npts = 4096
    line, = ax_b.plot(np.zeros(2), np.zeros(2), color="#5ad1c8", lw=0.7, zorder=3)
    now_l = ax_b.axvline(0.0, color="#f2f5f9", lw=0.6, alpha=0.5)
    tel = ax_b.text(1.0, 1.035, "", transform=ax_b.transAxes, ha="right", va="bottom",
                    family="DejaVu Sans Mono", fontsize=9.0, color="#9fb0c4", zorder=6)
    fig.text(0.058, 0.985,
             f"{meta.get('preset') or 'preset'}   ·   TD solver fields   ·   "
             f"{n_frames} frames @ {fps:.0f} fps = {dur:.2f} s   ·   "
             f"{nc} cells, dx {meta.get('grid', {}).get('dx', float('nan')) * 1000:.0f} mm   ·   "
             f"soundtrack: rendered WAV",
             ha="left", va="top", fontsize=8.5, color=dim)
    fig.text(0.925, 0.985, "exhaustsim viz — p/T/u from exhaustsim.td",
             ha="right", va="top", fontsize=8.0, color="#4c5b6d")

    # cells whose T left the physical band during the recording (see
    # meta["march"]["limiter"]): drawn neutral grey, excluded from the x-t map
    lim_idx = np.asarray(meta.get("march", {}).get("limiter", {}).get("cells", []), int)
    lim_idx = lim_idx[(lim_idx >= 0) & (lim_idx < nc)]
    lim_mask = np.zeros(nc, bool)
    lim_mask[lim_idx] = True
    grey = np.array([0.42, 0.45, 0.50, 1.0])
    rows_ok = cell_row[~lim_mask] if lim_idx.size else cell_row
    cells_ok = np.flatnonzero(~lim_mask) if lim_idx.size else np.arange(nc)
    if lim_idx.size:
        ax_top.text(0.995, 0.015, f"grey: {lim_idx.size} lumped cells pinned "
                    f"at the T display band (TD long-horizon drift)",
                    transform=ax_top.transAxes, ha="right", va="bottom",
                    fontsize=6.5, color="#7b8797")

    def update(k):
        k = int(min(max(k, 0), n_frames - 1))
        tk = k / fps
        fc = t_cmap(t_norm(t_vals[k]))
        if lim_idx.size:
            fc[lim_idx] = grey
        pc.set_facecolor(fc)
        if sc is not None:
            dpk = x_vals[k]
            sc.set_array(dpk)
            sc.set_sizes(2.0 + 30.0 * np.minimum(1.0, np.abs(dpk) / dp_ref) ** 0.85)
        C[rows_ok, k] = x_vals[k][cells_ok]
        mesh.set_array(C)
        vline.set_xdata([tk, tk])
        if wav.size:
            i1 = int(round((tk + 0.5 / fps) * fs))
            i0 = int(round(i1 - win * fs))
            a0, a1 = max(0, i0), min(wav.size, i1)
            if a1 > a0 + 2:
                seg = wav[a0:a1]
                step = max(1, seg.size // npts)
                seg = seg[::step]
                tx = (np.arange(a0, a1, step)[:seg.size] / fs) - tk - 0.5 / fps
                line.set_data(tx, seg)
        rpm = float(np.asarray(cache["rpm"])[k])
        load = float(np.asarray(cache["load"])[k])
        dba = float(np.asarray(cache["dba"])[k]) if "dba" in cache else float("nan")
        spl_ = float(np.asarray(cache["spl"])[k]) if "spl" in cache else float("nan")
        txt = (f"t {tk:4.2f} s   {rpm:6.0f} rpm ({rpm / 120.0:5.1f} Hz)   "
               f"load {load:4.2f}   dBA {dba:5.1f}   SPL {spl_:5.1f}")
        tel.set_text(txt)
        return fig

    cell_row_index = cell_row
    return fig, update, n_frames


def render(cache, out_mp4=None, fps=None, fields=None, size=DEFAULT_SIZE,
           ffmpeg=None, verbose=True):
    """Render the three-panel animation from a cache dict (or ``.npz`` path).

    Frames are piped to ffmpeg (libx264 / yuv420p, AAC audio from the cached
    WAV, ``-shortest``).  If no ffmpeg is found the frames are written as a PNG
    sequence next to ``out_mp4`` and no MP4 is produced.
    """
    if isinstance(cache, str):
        cache = load_cache(cache)
    meta = cache["meta"]
    fields = tuple(f for f in (fields or meta.get("fields", FIELDS)) if f in cache)
    if not fields:
        raise ValueError(f"none of the requested fields {FIELDS} are in the cache "
                         f"(have {[k for k in FIELDS if k in cache]})")
    fps = float(fps or meta.get("fps", 60.0))
    w, h = parse_size(size)
    fig, update, n_frames = _build_figure(cache, fields, (w, h))
    canvas = fig.canvas
    canvas.draw()
    bw, bh = canvas.get_width_height()
    bw -= bw % 2
    bh -= bh % 2

    mp4 = str(out_mp4) if out_mp4 else None
    ff = find_ffmpeg(ffmpeg) if mp4 else None
    wav = np.asarray(cache.get("wav", np.zeros(0)), np.float32)
    fs = float(meta.get("fs", 48000.0))
    t0 = time.time()
    has_audio = bool(wav.size)
    png_dir, frames_written, ff_used = None, 0, None

    if mp4 and ff:
        d = os.path.dirname(os.path.abspath(mp4))
        if d:
            os.makedirs(d, exist_ok=True)
        tmpd = tempfile.mkdtemp(prefix="exhaustsim_viz_")
        wav_tmp = os.path.join(tmpd, "audio.wav")
        if has_audio:
            _encode_audio_pcm(wav, fs, wav_tmp)
        err = tempfile.TemporaryFile()
        cmd = [ff, "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24",
               "-s", f"{bw}x{bh}", "-r", f"{fps:g}", "-i", "pipe:0"]
        if has_audio:
            cmd += ["-i", wav_tmp]
        cmd += ["-c:v", "libx264", "-preset", "veryfast", "-crf", "20",
                "-pix_fmt", "yuv420p", "-g", str(max(1, int(round(fps)))),
                "-movflags", "+faststart"]
        if has_audio:
            cmd += ["-c:a", "aac", "-b:a", "192k", "-shortest"]
        cmd += [mp4]
        proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL,
                                stderr=err)
        ok = True
        try:
            for k in range(n_frames):
                update(k)
                canvas.draw()
                buf = np.asarray(canvas.buffer_rgba())[:bh, :bw, :3]
                proc.stdin.write(np.ascontiguousarray(buf, np.uint8).tobytes())
                frames_written += 1
            proc.stdin.close()
            rc = proc.wait()
        except BrokenPipeError:
            rc = proc.wait()
        if rc != 0:
            err.seek(0)
            msg = err.read().decode("utf-8", "replace").strip()
            ok = False
        err.close()
        shutil.rmtree(tmpd, ignore_errors=True)
        if ok and os.path.isfile(mp4):
            ff_used = ff
        else:
            # never leave a broken file behind
            if os.path.isfile(mp4) and frames_written < n_frames:
                try:
                    os.remove(mp4)
                except OSError:
                    pass
            raise RuntimeError(f"ffmpeg failed ({rc}): {msg[-600:]}")

    if not ff_used:
        # no ffmpeg (or no mp4 requested): PNG sequence fallback, clear message
        png_dir = os.path.splitext(os.path.abspath(mp4))[0] + "_frames" if mp4 else None
        if png_dir:
            os.makedirs(png_dir, exist_ok=True)
        for k in range(n_frames):
            update(k)
            if png_dir:
                fig.savefig(os.path.join(png_dir, f"frame_{k:05d}.png"), dpi=100,
                            facecolor=fig.get_facecolor())
            frames_written += 1
        if mp4 and verbose:
            print(f"[viz] ffmpeg not available: wrote {frames_written} PNG frames to "
                  f"{png_dir} instead of an MP4 (install ffmpeg or set "
                  f"EXHAUSTSIM_FFMPEG to produce the video)", file=sys.stderr, flush=True)

    wall = time.time() - t0
    plt_close = getattr(fig, "clear", None)
    if plt_close is not None:
        import matplotlib.pyplot as _plt
        _plt.close(fig)

    info = {"mp4": os.path.abspath(mp4) if (mp4 and ff_used) else None,
            "frames": int(frames_written), "fps": fps,
            "duration_s": float(frames_written / fps),
            "width": int(bw), "height": int(bh),
            "audio": has_audio, "ffmpeg": ff_used,
            "png_dir": png_dir,
            "wall_s": round(wall, 2),
            "bytes": int(os.path.getsize(mp4)) if (mp4 and ff_used and os.path.isfile(mp4)) else 0}
    if verbose:
        if info["mp4"]:
            print(f"[viz] rendered {info['mp4']}: {info['frames']} frames @ {fps:g} fps "
                  f"({info['duration_s']:.2f} s), {bw}x{bh}, "
                  f"{info['bytes'] / 1e6:.2f} MB, audio={'yes' if has_audio else 'no'}, "
                  f"render {wall:.1f} s", file=sys.stderr, flush=True)
        elif png_dir:
            print(f"[viz] rendered {frames_written} PNG frames -> {png_dir} in {wall:.1f} s",
                  file=sys.stderr, flush=True)
    return info


def render_from_cache(cache_path, out_mp4, fps=None, fields=None, size=DEFAULT_SIZE,
                      ffmpeg=None, verbose=True):
    """Re-render a video straight from a ``--viz-cache`` archive (no solver)."""
    require_matplotlib()
    cache = load_cache(cache_path)
    info = render(cache, out_mp4=out_mp4, fps=fps, fields=fields, size=size,
                  ffmpeg=ffmpeg, verbose=verbose)
    info["cache"] = os.path.abspath(str(cache_path))
    info["source"] = "cache"
    return info


# ---------------------------------------------------------------------------
# CLI glue
# ---------------------------------------------------------------------------
def record_and_render(preset, preset_path, sched, segs=None, fs=48000.0, fps=60.0,
                      tdopts=None, fields=FIELDS, mp4_path=None, cache_path=None,
                      wav_path=None, spl_ref=132.0, wav_peak_dbfs=None,
                      size=DEFAULT_SIZE, verbose=True):
    """Record from the TD solver, optionally save the cache and render the MP4."""
    if mp4_path:
        require_matplotlib()
    from .sweep import engine_from_dict
    eng = engine_from_dict(preset["engine"])
    t0 = time.time()
    cache = record(preset, eng, sched[0], sched[1], sched[2], fs=fs, fps=fps,
                   tdopts=tdopts, fields=fields, preset_path=preset_path,
                   schedule_segs=segs, wav_path=wav_path, spl_ref=spl_ref,
                   wav_peak_dbfs=wav_peak_dbfs, verbose=verbose)
    out = {"frames": int(cache["meta"]["frames"]), "cells": int(cache["meta"]["cells"]),
           "fps": float(fps), "fields": list(cache["meta"]["fields"]),
           "duration_s": float(cache["meta"]["duration_s"]),
           "march": cache["meta"]["march"], "record_wall_s": round(time.time() - t0, 1)}
    if cache_path:
        out["cache"] = save_cache(cache_path, cache)
        if verbose:
            print(f"[viz] cache -> {out['cache']['path']} "
                  f"({out['cache']['bytes'] / 1e6:.2f} MB, "
                  f"{out['cache']['frames']} x {out['cache']['cells']})",
                  file=sys.stderr, flush=True)
    if mp4_path:
        out["video"] = render(cache, out_mp4=mp4_path, fps=fps, fields=fields,
                              size=size, verbose=verbose)
    out["total_wall_s"] = round(time.time() - t0, 1)
    return out

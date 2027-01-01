"""Command line interface for the exhaust simulator.

Examples
--------
  python -m exhaustsim analyze --rpm 6000 --load 1.0
  python -m exhaustsim sweep --schedule idle --dur 3 --out out/idle.wav
  python -m exhaustsim sweep --schedule dyno --rpm 1500 8000 --dur 6 --out out/dyno.wav
  python -m exhaustsim sweep --schedule gears --gears 2,3,4 --out out/pull23.wav
  python -m exhaustsim sweep --schedule json --segments '[{"dur":2,"rpm":3000,"load":0.3}]'
  python -m exhaustsim sweep --schedule dynamic --dyno-pull --rpm 1500 8000 --dur 5
  python -m exhaustsim sweep --schedule dynamic --events '[{"type":"idle","dur":1},{"type":"pull","dur":4,"rpm_to":7800},{"type":"upshift","gear":4},{"type":"lift","dur":1}]'
  python -m exhaustsim sweep --preset mycar.json --no-noise --spl-ref 110
  python -m exhaustsim sweep --schedule dyno --dur 4 --out out/dyno.wav --csv out/dyno.csv
  python -m exhaustsim compare data/e46m3_stock.json other.json --out out/compare.csv
  python -m exhaustsim orders --rpm 6000 --load 1.0 --nmax 20
  python -m exhaustsim scan --loads 0,0.25,0.5,0.75,1 --rpms 1000,3000,6000,8000
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np

from . import audio, master, noise, overrun, report, stereo
from .sweep import (render, synthesize, synthesize_direct, sched_dyno, sched_idle,
                    engine_from_dict, TDOptions, td_frame)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEF_PRESET = os.path.join(ROOT, "data", "e46m3_stock.json")


# ----------------------------------------------------------------------------
def sched_gears(ratios, gears, rpm_top, dur_pull, load=1.0, shift_dur=0.30,
                start_rpm=1500.0, lead_in=0.5):
    """Full-throttle pull through the listed gears with shifts between them."""
    segs = []
    rpm = float(start_rpm)
    if lead_in > 0:
        segs.append({"dur": lead_in, "rpm": rpm, "load": 0.0, "gear": gears[0]})
    for k, g in enumerate(gears):
        segs.append({"dur": dur_pull, "rpm": (rpm, rpm_top), "load": load, "gear": g})
        if k + 1 < len(gears):
            nxt = rpm_top * ratios[gears[k + 1] - 1] / ratios[g - 1]
            segs.append({"dur": shift_dur, "rpm": (rpm_top, nxt), "load": 0.0,
                         "gear": gears[k + 1]})
            rpm = nxt
    return segs


def build_dynamic(a, preset):
    """Dynamic schedule dict (``dynamics.dynamic_schedule``) from the CLI flags.

    Profiles: ``--events JSON`` (explicit event list), ``--dyno-pull`` (one
    throttle pull from --rpm[0] to --rpm[1]), otherwise idle -> pull -> lift.
    """
    from . import dynamics as dy
    if getattr(a, "flywheel", None):
        preset.setdefault("engine", {})["flywheel"] = a.flywheel
    eng = preset["engine"]
    red = float(eng.get("redline_rpm", 8000.0))
    r = list(a.rpm) if a.rpm else []
    load = a.load if a.load is not None else 1.0
    rpm0 = None
    if getattr(a, "events", None):
        ev = json.loads(a.events)
    elif getattr(a, "dyno_pull", False):
        rpm0 = r[0] if r else 1500.0
        ev = dy.sched_dynamic_pull(preset, rpm1=(r[1] if len(r) > 1 else red),
                                   dur=a.dur, load=load, gear=a.gear)
    else:
        ev = dy.sched_dynamic_default(preset, rpm0=(r[0] if r else None),
                                      rpm1=(r[1] if len(r) > 1 else red),
                                      dur=a.dur, load=load, gear=a.gear)
    if rpm0 is None and r and ev and ev[0].get("type") not in ("idle", "hold"):
        rpm0 = r[0]
    quiet = bool(getattr(a, "quiet", False))
    print(f"dynamic: {len(ev)} event(s), building the 0-D torque map ...")
    fast = getattr(a, "dyn_fast", None)
    tmap = dy.GasTorqueMap(preset, rpms=fast, loads=([0.0, 1.0] if fast else None),
                           verbose=(not quiet))
    sched = dy.dynamic_schedule(preset, ev, frame_dt=a.frame_dt, rpm0=rpm0, gear=a.gear,
                                tmap=tmap, j_scale=float(getattr(a, "j_scale", 1.0) or 1.0),
                                cut_ms=float(getattr(a, "cut_ms", 80.0) or 80.0),
                                sync_ms=float(getattr(a, "sync_ms", 120.0) or 120.0),
                                verbose=(not quiet))
    return sched


def build_schedule(a, preset):
    eng = preset["engine"]
    redline = float(eng.get("redline_rpm", 8000.0))
    idle = float(eng.get("idle_rpm", 870.0))
    load = a.load if a.load is not None else (0.0 if a.schedule == "idle" else 1.0)
    a.load = load
    if a.schedule == "idle":
        r = a.rpm[0] if a.rpm else idle
        return sched_idle(a.dur, rpm=r, load=load)
    if a.schedule == "dyno":
        r = list(a.rpm) if a.rpm else [1500.0, redline]
        return sched_dyno(r[0], r[1] if len(r) > 1 else redline, a.dur, a.load, a.gear)
    if a.schedule == "gears":
        ratios = preset.get("gearbox", {}).get("ratios", [4.23, 2.53, 1.67, 1.23, 1.0, 0.83])
        gears = [int(g) for g in a.gears.split(",")]
        r_top = a.rpm[1] if (a.rpm and len(a.rpm) > 1) else redline
        r_lo = a.rpm[0] if (a.rpm and len(a.rpm) > 0) else 1500.0
        return sched_gears(ratios, gears, r_top, a.dur, a.load, start_rpm=r_lo)
    if a.schedule == "json":
        return json.loads(a.segments)
    raise SystemExit(f"unknown schedule {a.schedule!r}")


# ----------------------------------------------------------------------------
def _tdopts_from_args(a):
    """TDOptions from the --td-* CLI flags (missing flags keep the defaults)."""
    d = TDOptions()
    return TDOptions(dx=float(getattr(a, "td_dx", None) or d.dx),
                     dx_dia=float(getattr(a, "td_dx_dia", None) or d.dx_dia),
                     cfl=float(getattr(a, "td_cfl", None) or d.cfl),
                     n_per_cycle=int(getattr(a, "td_n_per", None) or d.n_per_cycle),
                     cycles=int(getattr(a, "td_cycles", None) or d.cycles),
                     min_cycles=int(getattr(a, "td_min_cycles", None) or d.min_cycles),
                     tol=float(getattr(a, "td_tol", None) or d.tol),
                     direct_audio=bool(getattr(a, "td_direct_audio", False)),
                     noise_gain_db=(d.noise_gain_db if getattr(a, "td_noise_gain_db", None) is None
                                    else float(a.td_noise_gain_db)))


# ----------------------------------------------------------------------------
def cmd_sweep(a):
    from . import backend as bk
    if getattr(a, "viz_from_cache", None):
        # re-render the animation straight from a --viz-cache .npz: no solver
        # run, no WAV, no preset needed
        from . import viz
        mp4 = a.viz_mp4 or (os.path.splitext(a.out)[0] + ".mp4")
        out = {"source": "cache", "cache": os.path.abspath(a.viz_from_cache)}
        out["viz"] = viz.render_from_cache(a.viz_from_cache, mp4,
                                           fps=a.viz_fps, fields=a.viz_fields,
                                           size=a.viz_size,
                                           verbose=(not bool(getattr(a, "quiet", False))))
        print(json.dumps(out, indent=2))
        return out
    if getattr(a, "backend", None):
        bk.BACKEND = bk.detect_backend(a.backend)
    preset = _apply_shell_flag(a, json.load(open(a.preset)))
    preset = _apply_intake_noise_flag(a, preset)
    dyn = (getattr(a, "schedule", None) == "dynamic")
    if dyn:
        sched_obj = build_dynamic(a, preset)
        segs = sched_obj
    else:
        segs = build_schedule(a, preset)
    t0 = time.time()
    if dyn:
        ne = len(sched_obj["dynamic"]["events"])
        print(f"sweeping dynamic schedule ({ne} event(s), "
              f"{sched_obj['dynamic']['duration_s']:.2f} s), "
              f"preset={preset.get('name', a.preset)}")
    else:
        print(f"sweeping {len(segs)} segment(s), preset={preset.get('name', a.preset)}")
    solver = getattr(a, "solver", "linear") or "linear"
    tdopts = _tdopts_from_args(a) if solver == "td" else None
    direct_audio = bool(solver == "td" and getattr(a, "td_direct_audio", False))
    # ---- Upgrade 5: mastering + dual-ear stereo observer (default ON) ------
    # Ordinary WAV renders are mastered and stereo.  The scientific path is
    # opted out with --raw-pa (raw Pascal, no master chain, no reverb) or
    # --mono; either flag forces master=off and stereo=off, and --raw-pa also
    # zeroes the reverb, so `--raw-pa --mono` is byte-identical to the
    # pre-Upgrade-5 output (pinned in tests/test_master.py).
    raw_pa = bool(getattr(a, "raw_pa", False))
    mono_flag = bool(getattr(a, "mono", False)) or raw_pa
    want_master = (not mono_flag) if getattr(a, "master", None) is None else bool(a.master)
    want_stereo = (not mono_flag) if getattr(a, "stereo", None) is None else bool(a.stereo)
    if mono_flag:
        want_master = False
        want_stereo = False
    if direct_audio:                       # TD direct audio is a mono waveform
        want_stereo = False
    wet = getattr(a, "reverb_wet", None)
    if wet is None:
        wet = preset.get("sim", {}).get("reverb_wet", master.REVERB_WET_DEFAULT)
    wet = float(wet)
    if raw_pa or not want_master:
        wet = 0.0
    spacing = getattr(a, "ear_spacing", None)
    spacing = stereo.EAR_SPACING_M if spacing is None else float(spacing)
    # Upgrade 5 slice 2: spherical-head shadow on the ears (default ON with
    # stereo; off on the scientific path, and inert when spacing == 0).
    want_hrtf = (not mono_flag) if getattr(a, "hrtf", None) is None else bool(a.hrtf)
    if mono_flag or direct_audio:
        want_hrtf = False
    quiet = bool(getattr(a, "quiet", False))
    if want_stereo:
        fds, plist = stereo.render_ears(
            preset, segs, fs=a.fs, frame_dt=a.frame_dt, f_max=a.fmax,
            verbose=(not quiet), solver=solver, tdopts=tdopts, spacing=spacing)
        fd = fds[0]
    else:
        fd = render(preset, segs, fs=a.fs, frame_dt=a.frame_dt, f_max=a.fmax,
                    verbose=(not quiet), solver=solver, tdopts=tdopts)
        fds, plist = [fd], [preset]
    if getattr(a, "csv", None):
        nrows = report.write_sweep_csv(a.csv, fd, fs=a.fs)
    else:
        nrows = 0
    gain_db = 0.0
    if solver == "td":
        gain_db = float(tdopts.noise_gain_db)
    sigs, cinfo, cparts = [], [], []
    for k in range(2 if want_stereo else 1):
        s_k, ci_k, cp_k = stereo.mix_channel(
            fds[k], plist[k], fs=a.fs, f_max=a.fmax, noise_on=bool(a.noise),
            overrun_on=bool(getattr(a, "overrun", True)), noise_gain_db=gain_db,
            direct_audio=direct_audio)
        sigs.append(s_k)
        cinfo.append(ci_k)
        cparts.append(cp_k)

    # ---- Upgrade 5 slice 2: spherical-head shadow per ear ------------------
    # Linear per-ear correction on the free-field ear waveforms (Brown & Duda
    # rigid-sphere head shadow + Woodworth arc delay).  Applied to the summed
    # ear signal and to each reported component (same linear filter, so the
    # component levels still add up to the file).  --no-hrtf skips it, which
    # makes the output bit-identical to slice 1; spacing == 0 has no head.
    hrtf_info = None
    if want_stereo and want_hrtf and spacing > 0.0:
        sigs, hrtf_info = stereo.apply_head_pair(sigs, preset, spacing, fs=a.fs)
        for k, cp in enumerate(cparts):
            e = hrtf_info["ears"]["left" if k == 0 else "right"]
            for key in ("tonal", "pops", "noise"):
                if cp.get(key) is not None:
                    cp[key] = stereo.apply_head_shadow(
                        cp[key], a.fs, e["theta_rad"], e["delay_corr_us"] * 1e-6)
    elif want_stereo and want_hrtf:
        hrtf_info = stereo.head_model(preset, spacing, a.fs)
        hrtf_info["requested"] = True
        hrtf_info["reason"] = "spacing == 0: no interaural baseline, no head"

    def _mid_part(key):
        """Mid-channel component across the rendered ears (None if absent)."""
        ps = [cp.get(key) for cp in cparts]
        if all(p is None for p in ps):
            return None
        ps = [p if p is not None else np.zeros_like(ps[0]) for p in ps]
        return ps[0] if len(ps) == 1 else 0.5 * (ps[0] + ps[1])

    # tonal = harmonics only; broadband = flow noise.  Both are reported (from
    # the mid signal when stereo), plus their power sum (the level of the file
    # that actually gets written).
    tonal_ref = _mid_part("tonal")
    tonal_spl = audio.spl(tonal_ref)
    tonal_dba = audio.dba(tonal_ref, a.fs)
    syn = sigs[0] if len(sigs) == 1 else 0.5 * (sigs[0] + sigs[1])
    info = {"tonal_spl_db": tonal_spl, "tonal_dba": tonal_dba}
    # overrun / afterfire pops: stochastic secondary-combustion impulses at the
    # header nodes during a rapid lift-off above 3500 rpm
    if getattr(a, "overrun", True):
        info["overrun"] = dict(cinfo[0].get("overrun", {}))
        pop_mid = _mid_part("pops")
        if pop_mid is not None:
            info["overrun"]["pop_spl_db"] = round(audio.spl(pop_mid), 1)
            info["overrun"]["pop_peak_pa"] = round(cinfo[0]["overrun"].get("pop_peak_pa", 0.0), 3)
    inz_mid = _mid_part("intake_noise")
    if inz_mid is not None:
        info["intake_noise_spl_db"] = audio.spl(inz_mid)
        info["intake_noise_dba"] = audio.dba(inz_mid, a.fs)
        info["intake_noise_rms_pa"] = (cinfo[0]["intake_noise_rms_pa"] if len(cparts) == 1
                                       else float(np.sqrt(np.mean(inz_mid ** 2))))
    noise_spl = noise_dba = float("-inf")
    if a.noise:
        nz_mid = _mid_part("noise")
        if nz_mid is not None:
            noise_spl = audio.spl(nz_mid)
            noise_dba = audio.dba(nz_mid, a.fs)
            info["noise_spl_db"] = noise_spl
            info["noise_dba"] = noise_dba
            info["noise_rms_pa"] = (cinfo[0]["noise_rms_pa"] if len(cparts) == 1
                                    else float(np.sqrt(np.mean(nz_mid ** 2))))
            if gain_db != 0.0:
                info["td_noise_gain_db"] = gain_db
    total_spl, total_dba = audio.total_levels(tonal_spl, tonal_dba, noise_spl, noise_dba)
    if want_stereo:
        sig_full = np.stack(sigs[:2], axis=1)
    else:
        sig_full = sigs[0]
    if want_master:
        sig_out, minfo = master.master(sig_full, fs=a.fs, spl_ref_db=a.spl_ref,
                                       reverb_wet=wet)
        info["mastered"] = True
        info["master"] = minfo
    else:
        sig_out = sig_full
        info["mastered"] = False
    if want_stereo:
        geo = stereo.ear_geometries(preset, spacing, fs=a.fs)
        info["stereo"] = {
            "enabled": True, "spacing_m": spacing, "channels": 2,
            "ear_y_m": {"left": geo["ears"]["left"]["y_m"],
                        "right": geo["ears"]["right"]["y_m"]},
            "nearest_tip": geo["nearest_tip"],
            "il_range_db_1_over_r": geo["il_range_db_1_over_r"],
            "itd_range_samples": geo["itd_range_samples"],
            **stereo.stereo_metrics(sig_out, a.fs),
            "hrtf": (hrtf_info if hrtf_info is not None
                     else {"enabled": False, "requested": False}),
            "geometries": geo,
        }
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    wr = audio.write_wav(a.out, sig_out, a.fs, a.spl_ref)
    info.update(wr)
    # spl_db / dba are the tonal figures (unchanged semantics); the mixture is
    # reported separately as total_*, so the old keys never mix the two.
    info["spl_db"], info["dba"] = tonal_spl, tonal_dba
    info["total_spl_db"], info["total_dba"] = total_spl, total_dba
    info["level_summary"] = audio.format_levels(tonal_spl, tonal_dba, noise_spl,
                                                noise_dba, total_spl, total_dba)
    if nrows:
        info["csv"] = {"path": a.csv, "rows": nrows}
    info["duration_s"] = float(len(syn) / a.fs)
    if direct_audio:
        info["td_direct_audio"] = True
    # ---- optional fluid-dynamics visualization exporter (--solver td only) --
    if getattr(a, "viz_mp4", None) or getattr(a, "viz_cache", None):
        if solver != "td":
            raise SystemExit("--viz-mp4 / --viz-cache need --solver td "
                             "(the p/T/u fields come from the TD solver state)")
        from . import viz
        info["viz"] = viz.record_and_render(
            preset, a.preset, sched=(fd.t, fd.rpm, fd.load), segs=segs,
            fs=a.fs, fps=float(getattr(a, "viz_fps", None) or 60.0),
            tdopts=_tdopts_from_args(a), fields=a.viz_fields,
            mp4_path=a.viz_mp4, cache_path=a.viz_cache, wav_path=a.out,
            spl_ref=a.spl_ref, wav_peak_dbfs=wr.get("peak_dbfs"),
            size=a.viz_size, verbose=(not bool(getattr(a, "quiet", False))))
    info["elapsed_s"] = round(time.time() - t0, 1)
    info["solver"] = bk.backend_name()
    if fd.td_info is not None:
        info["wave_solver"] = "td"
        info["td"] = fd.td_info
    if dyn:
        info["schedule"] = sched_obj["dynamic"]["events"]   # event table = rpm trace
        info["dynamic"] = sched_obj["dynamic"]
        sj = getattr(a, "schedule_json", None)
        if sj:
            js = {"t": [round(float(x), 4) for x in sched_obj["t"]],
                  "rpm": [round(float(x), 2) for x in sched_obj["rpm"]],
                  "load": [round(float(x), 3) for x in sched_obj["load"]],
                  "gear": [int(x) for x in sched_obj["gear"]],
                  "dynamic": sched_obj["dynamic"], "fine": sched_obj["fine"]}
            os.makedirs(os.path.dirname(os.path.abspath(sj)), exist_ok=True)
            json.dump(js, open(sj, "w"))
            info["schedule_json"] = sj
    else:
        info["schedule"] = segs
    print(info["level_summary"])
    print(json.dumps(info, indent=2))
    return info


def _apply_shell_flag(a, preset):
    """``--shell`` forces the Branch-6 shell model on (spec 3.7, 5.4)."""
    if getattr(a, "shell", False):
        preset.setdefault("sim", {})["shell"] = preset["sim"].get("shell") or {}
    return preset


def _apply_intake_noise_flag(a, preset):
    """``--intake-noise/--no-intake-noise`` overrides ``sim.intake_noise.on``."""
    v = getattr(a, "intake_noise", None)
    if v is not None:
        sim = preset.setdefault("sim", {})
        blk = sim.get("intake_noise")
        blk = dict(blk) if isinstance(blk, dict) else {}
        blk["on"] = bool(v)
        sim["intake_noise"] = blk
    return preset


def cmd_analyze(a):
    preset = _apply_shell_flag(a, json.load(open(a.preset)))
    preset = _apply_intake_noise_flag(a, preset)
    if getattr(a, "mic_offset", None) is not None:
        preset.setdefault("sim", {}).setdefault("mic", {})["offset"] = a.mic_offset
    if getattr(a, "mic_dist", None) is not None:
        preset.setdefault("sim", {}).setdefault("mic", {})["dist"] = a.mic_dist
    from .sweep import _frame_transfer
    from .audio import P_REF, a_weight
    eng = engine_from_dict(preset["engine"])
    n_max = int(a.fmax / max(a.rpm / 120.0, 1.0))
    solver = getattr(a, "solver", "linear") or "linear"
    if solver == "td":
        g, _st, tdi = td_frame(preset, eng, a.rpm, a.load, n_max, _tdopts_from_args(a))
    else:
        g = _frame_transfer(preset, eng, a.rpm, a.load, n_max, {})
    f = np.arange(1, len(g)) * (a.rpm / 120.0)
    rms = float(np.sqrt(np.sum(np.abs(g[1:]) ** 2) / 2.0))
    lwa = float(np.sum(np.abs(g[1:]) ** 2 / 2.0 * 10 ** (a_weight(f) / 10.0)))
    out = {"rpm": a.rpm, "load": a.load, "orders_considered": int(len(g) - 1),
           "spl_db": round(20 * np.log10(max(rms, 1e-12) / P_REF), 1),
           "dba": round(10 * np.log10(max(lwa, 1e-30) / P_REF ** 2), 1),
           "top_orders": []}
    # broadband flow noise at the same operating point (broadband_at_point uses
    # the same flow_state scaling as noise.flow_noise), then the power sum
    nspl, ndba, f_pk = audio.broadband_at_point(preset, a.rpm, a.load)
    if solver == "td":
        _g = float(_tdopts_from_args(a).noise_gain_db)
        if _g != 0.0:
            nspl = float(nspl + _g)
            ndba = float(ndba + _g)
            out["td_noise_gain_db"] = _g
    tspl, tdba = audio.total_levels(out["spl_db"], out["dba"], nspl, ndba)
    out["noise_spl_db"] = round(nspl, 1)
    out["noise_dba"] = round(ndba, 1)
    out["noise_f_pk_hz"] = round(f_pk, 1)
    out["total_spl_db"] = round(tspl, 1)
    out["total_dba"] = round(tdba, 1)
    out["level_summary"] = audio.format_levels(out["spl_db"], out["dba"], nspl, ndba,
                                               tspl, tdba)
    from . import intake_noise as _inz
    _iz = _inz.at_point(preset, a.rpm, a.load)
    if _iz is not None:
        out["intake_noise"] = {
            "spl_db": round(_iz["spl_db"], 1), "dba": round(_iz["dba"], 1),
            "f_pk_hz": round(_iz["f_pk"], 1), "U_m_s": round(_iz["U"], 2),
            "mdot_air_kg_s": round(_iz["mdot_air"], 4),
            "f_helmholtz_hz": round(_iz["f_helmholtz"], 1),
            "f_runner_qw_hz": round(_iz["f_runner_qw"], 1),
            "gain_db": _iz["gain_db"]}
    idx = np.argsort(-np.abs(g[1:]))[:a.top]
    for j in idx:
        n = j + 1
        out["top_orders"].append({"order": int(n), "hz": round(float(n * a.rpm / 120.0), 1),
                                  "db_peak": round(float(20 * np.log10(max(abs(g[n]), 1e-15) / P_REF)), 1)})
    # octave bands
    bands = []
    for fc in (63, 125, 250, 500, 1000, 2000, 4000, 8000):
        m = (f >= fc / np.sqrt(2)) & (f < fc * np.sqrt(2))
        if np.any(m):
            bands.append({"f": fc, "db": round(float(10 * np.log10(
                max(np.sum(np.abs(g[1:][m]) ** 2 / 2.0), 1e-30) / P_REF ** 2)), 1)})
    out["octave_bands_db"] = bands
    if solver == "td":
        out["wave_solver"] = "td"
        out["td"] = tdi
    if ((preset.get("sim") or {}).get("shell")) is not None:
        # Branch 6: shell-borne (wall-vibration) broadband at the same point
        from . import shell_vib as _sv
        lv = _sv.preset_shell_report(preset, a.rpm, a.load)
        out["shell"] = {k: (round(v, 2) if isinstance(v, float) else v)
                        for k, v in lv.items() if k != "sections"}
        out["shell"]["sections_4_8k"] = [
            {"label": r["label"], "sec": r["sec"], "band_4_8k": round(r["band_4_8k"], 2)}
            for r in lv["sections"][:6]]
    print(json.dumps(out, indent=2))
    return out


def cmd_presets(a):
    d = os.path.join(ROOT, "data")
    for fn in sorted(os.listdir(d)):
        if fn.endswith(".json"):
            try:
                p = json.load(open(os.path.join(d, fn)))
                print(f"{fn:28s} {p.get('name', '')}")
            except Exception as e:  # noqa: BLE001
                print(f"{fn:28s} (unreadable: {e})")


def _preset_mech_off(preset_path):
    """Write a copy of the preset with ``sim.mech_nvh.on = false``; return its path.

    Implements ``--no-mech-nvh`` for every subcommand that takes ``--preset``
    without touching the on-disk preset.
    """
    import tempfile
    d = json.load(open(preset_path))
    d.setdefault("sim", {}).setdefault("mech_nvh", {})["on"] = False
    tmp = tempfile.NamedTemporaryFile("w", suffix=".json", prefix="preset_nomech_", delete=False)
    json.dump(d, tmp)
    tmp.close()
    return tmp.name


def main(argv=None):
    ap = argparse.ArgumentParser(prog="exhaustsim", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p, fmax=7000.0, fmax_help="highest harmonic [Hz]"):
        p.add_argument("--preset", default=DEF_PRESET, help="vehicle preset JSON")
        p.add_argument("--fmax", type=float, default=fmax, help=fmax_help)
        p.add_argument("--mech-nvh", dest="mech_nvh", action="store_true", default=True,
                       help="add the engine block / cylinder-head structural-radiation path "
                            "(EngineLab Upgrade 3 slice 1; default ON)")
        p.add_argument("--no-mech-nvh", dest="mech_nvh", action="store_false",
                       help="disable the block/head structural-radiation path")

    def td_flags(p):
        p.add_argument("--solver", choices=["linear", "td"], default="linear",
                       help="wave solver: 'linear' (frequency-domain harmonic network, default) "
                            "or 'td' (nonlinear quasi-1-D time-domain march, harvested to the "
                            "periodic state per operating point)")
        p.add_argument("--td-dx", type=float, default=None, metavar="M",
                       help="TD: target cell length [m] (default 0.06)")
        p.add_argument("--td-dx-dia", type=float, default=None, metavar="M",
                       help="TD: fictitious length of a zero-length R_ac element [m] (default 0.012)")
        p.add_argument("--td-cfl", type=float, default=None,
                       help="TD: CFL number (default 0.45)")
        p.add_argument("--td-cycles", type=int, default=None,
                       help="TD: max 720 deg cycles harvested per operating point (default 8)")
        p.add_argument("--td-min-cycles", type=int, default=None,
                       help="TD: min cycles before the convergence test may stop the march (default 3)")
        p.add_argument("--td-tol", type=float, default=None,
                       help="TD: periodicity / harmonic-change tolerance (default 1e-3)")
        p.add_argument("--td-n-per", type=int, default=None,
                       help="TD: samples recorded per 720 deg cycle (default 256; Nyquist order 128)")
        p.add_argument("--td-direct-audio", action="store_true", default=False,
                       help="TD sweep: build the WAV directly from the last-cycle tail-pressure "
                            "waveform (full TD Nyquist band) instead of harmonic synthesis")
        p.add_argument("--td-noise-gain-db", type=float, default=None, metavar="DB",
                       help="TD sweep: broadband flow-noise gain [dB] applied on the TD path only "
                            "(default from TDOptions.noise_gain_db; linear path unchanged)")
        p.add_argument("--quiet", action="store_true", default=False,
                       help="suppress TD progress logging on stderr")

    s = sub.add_parser("sweep", help="render a schedule to WAV")
    common(s)
    td_flags(s)
    s.add_argument("--schedule", default="dyno",
                   choices=["idle", "dyno", "gears", "json", "dynamic"])
    s.add_argument("--rpm", type=float, nargs="+", default=None)
    s.add_argument("--dur", type=float, default=5.0, help="seconds per segment")
    s.add_argument("--load", type=float, default=None, help="0..1 (default 1.0, 0.0 for idle)")
    s.add_argument("--gear", type=int, default=3)
    s.add_argument("--gears", default="2,3", help="gear list for --schedule gears")
    s.add_argument("--segments", default="[]", help="JSON segment list")
    s.add_argument("--dyno-pull", action="store_true", default=False,
                   help="dynamic schedule: single dyno throttle pull only")
    s.add_argument("--events", default=None,
                   help="dynamic schedule: JSON event list (idle/hold/pull/lift/coast/upshift/downshift)")
    s.add_argument("--cut-ms", type=float, default=80.0,
                   help="dynamic upshift ignition/torque cut duration [ms] (default 80)")
    s.add_argument("--sync-ms", type=float, default=120.0,
                   help="dynamic upshift clutch speed-sync duration [ms] (default 120)")
    s.add_argument("--flywheel", choices=["stock", "light"], default=None,
                   help="dynamic: override the preset flywheel (stock DMF / 5.3 kg single-mass)")
    s.add_argument("--j-scale", type=float, default=1.0,
                   help="dynamic: scale the crank inertia (sensitivity tests)")
    s.add_argument("--dyn-fast", type=float, nargs="+", default=None, metavar="RPM",
                   help="dynamic: coarse torque-map rpm grid (e.g. 870 2000 4000 6000 8000)")
    s.add_argument("--schedule-json", default=None, metavar="FILE",
                   help="dynamic: write the emitted frame schedule JSON (t/rpm/load/gear + fine)")
    s.add_argument("--fs", type=int, default=48000)
    s.add_argument("--frame-dt", type=float, default=0.02)
    s.add_argument("--out", default="out/sweep.wav", help="output WAV path")
    s.add_argument("--csv", default=None, metavar="FILE",
                   help="also write a per-frame CSV (time, rpm, load, gear, dba, spl)")
    s.add_argument("--spl-ref", type=float, default=132.0,
                   help="dB SPL that maps to 0 dBFS in the WAV (132 = the model's own 20 uPa scale; the EU static-test anchor is a no-load test, see docs/validation.md)")
    s.add_argument("--noise", dest="noise", action="store_true", default=True)
    s.add_argument("--no-noise", dest="noise", action="store_false")
    s.add_argument("--overrun", dest="overrun", action="store_true", default=True,
                   help="model overrun afterfire pops on rapid lift-off (default on)")
    s.add_argument("--no-overrun", dest="overrun", action="store_false",
                   help="disable the overrun afterfire pop model")
    # ---- Upgrade 5: mastered / stereo WAV (default ON) --------------------
    s.add_argument("--master", dest="master", action="store_true", default=None,
                   help="run the mastering chain (shelf + capsule saturation + 50 ms compressor + reverb); default ON")
    s.add_argument("--no-master", dest="master", action="store_false",
                   help="skip the mastering chain (raw Pascal * spl_ref, mono or stereo)")
    s.add_argument("--stereo", dest="stereo", action="store_true", default=None,
                   help="true dual-ear stereo observer, 0.18 m ear spacing; default ON")
    s.add_argument("--no-stereo", dest="stereo", action="store_false",
                   help="single observer (mono)")
    s.add_argument("--raw-pa", dest="raw_pa", action="store_true", default=False,
                   help="scientific path: raw Pascal mono, no master chain, no reverb (byte-identical to pre-Upgrade-5); implies --no-master --no-stereo")
    s.add_argument("--mono", dest="mono", action="store_true", default=False,
                   help="single observer, no master chain (same as --raw-pa for the audio path)")
    s.add_argument("--reverb-wet", dest="reverb_wet", type=float, default=None, metavar="W",
                   help="outdoor/asphalt early-reflection reverb mix 0..1 (default: sim.reverb_wet of the preset, else 0.12); 0 = bypass")
    s.add_argument("--ear-spacing", dest="ear_spacing", type=float, default=None, metavar="M",
                   help="interaural spacing of the stereo observer in metres (default 0.18; 0 makes the two channels identical)")
    s.add_argument("--hrtf", dest="hrtf", action="store_true", default=None,
                   help="spherical-head shadow + Woodworth delay on the stereo ears "
                        "(Brown & Duda 1998; default ON with --stereo)")
    s.add_argument("--no-hrtf", dest="hrtf", action="store_false",
                   help="slice-1 free-field ears only: the two channels differ by "
                        "geometry (r/c, 1/r, directivity, ground) and nothing else")
    s.add_argument("--backend", choices=["auto", "numpy", "torch"], default=None,
                   help="batched solver backend (default: auto -> torch+CUDA if available, else numpy)")
    # ---- fluid-dynamics visualization exporter (TD solver only) ------------
    s.add_argument("--viz-mp4", default=None, metavar="PATH",
                   help="record the TD fields at --viz-fps and render a 3-panel MP4 "
                        "(pipe schematic / space-time diagram / mic waveform) muxed with "
                        "the rendered WAV; requires --solver td, opt-in")
    s.add_argument("--viz-cache", default=None, metavar="NPZ",
                   help="save the recorded per-frame p/T/u snapshots and the cell map to "
                        "an .npz cache (with --viz-mp4 this is in addition to the video)")
    s.add_argument("--viz-from-cache", default=None, metavar="NPZ",
                   help="re-render the MP4 from a --viz-cache .npz without running the solver "
                        "(uses --viz-mp4 or, if absent, the --out path with .mp4)")
    s.add_argument("--viz-fps", type=float, default=None,
                   help="recording / video frame rate (default 60 -> fs/60 = 800 samples/frame)")
    s.add_argument("--viz-fields", default="p,T,u",
                   help="comma list of fields to record and render: p, T, u (default p,T,u)")
    s.add_argument("--viz-size", default="1280x720", metavar="WxH",
                   help="video size in pixels (default 1280x720; must be even)")
    s.add_argument("--shell", action="store_true", default=False,
                   help="force the Branch-6 vibroacoustic shell model on (sim.shell = {})")
    s.add_argument("--intake-noise", dest="intake_noise", action="store_true", default=None,
                   help="force the S54 induction (intake broadband) noise source on "
                        "(sim.intake_noise.on = true; stock preset default: off)")
    s.add_argument("--no-intake-noise", dest="intake_noise", action="store_false",
                   help="force the induction noise source off (overrides the preset)")
    s.set_defaults(func=cmd_sweep)

    a = sub.add_parser("analyze", help="order spectrum at one operating point")
    common(a)
    td_flags(a)
    a.add_argument("--rpm", type=float, default=6000.0)
    a.add_argument("--load", type=float, default=1.0)
    a.add_argument("--top", type=int, default=10)
    a.add_argument("--mic-dist", type=float, default=None)
    a.add_argument("--mic-offset", type=float, default=None)
    a.add_argument("--shell", action="store_true", default=False,
                   help="force the Branch-6 vibroacoustic shell model on (sim.shell = {})")
    a.add_argument("--intake-noise", dest="intake_noise", action="store_true", default=None,
                   help="force the S54 induction (intake broadband) noise source on "
                        "(sim.intake_noise.on = true; stock preset default: off)")
    a.add_argument("--no-intake-noise", dest="intake_noise", action="store_false",
                   help="force the induction noise source off (overrides the preset)")
    a.set_defaults(func=cmd_analyze)

    p = sub.add_parser("presets", help="list bundled vehicle presets")
    p.set_defaults(func=cmd_presets)

    # ---- compare two presets over a shared operating-point grid ------------
    c = sub.add_parser(
        "compare", help="compare two presets over a shared rpm / load grid",
        description="Evaluate two presets at the same operating points (idle, an rpm "
                    "grid at full load and an rpm x load grid) and print/CSV the "
                    "levels with delta columns (B - A) against the first preset.")
    c.add_argument("preset_a", metavar="A.json", help="reference preset JSON")
    c.add_argument("preset_b", metavar="B.json", help="preset to compare against A")
    c.add_argument("--out", default="out/compare.csv", metavar="FILE",
                   help="output CSV path (default: out/compare.csv)")
    c.add_argument("--fmax", type=float, default=7000.0,
                   help="highest harmonic evaluated [Hz] (default: 7000)")
    c.add_argument("--rpm-min", type=float, default=1000.0,
                   help="first rpm of the full-load grid (default: 1000)")
    c.add_argument("--rpm-max", type=float, default=8000.0,
                   help="last rpm of the full-load grid (default: 8000)")
    c.add_argument("--rpm-step", type=float, default=500.0,
                   help="rpm step of the full-load grid (default: 500)")
    c.add_argument("--loads", default="0,0.25,0.5,0.75,1",
                   help="comma-separated loads for the load grid (default: 0,0.25,0.5,0.75,1)")
    c.add_argument("--load-rpms", default="3000,6000,8000",
                   help="comma-separated rpms for the load grid (default: 3000,6000,8000)")
    c.add_argument("--idle-rpm", type=float, default=None,
                   help="rpm of the idle point at load 0 (default: preset idle_rpm)")
    c.set_defaults(func=report.cmd_compare)

    # ---- harmonic order structure at one operating point -------------------
    o = sub.add_parser(
        "orders", help="harmonic order table and third-octave band energy",
        description="List the harmonic orders at one operating point (amplitude in "
                    "dB SPL, A-weighted contribution, phase), sorted by level, plus "
                    "1/3-octave-ish band energies.")
    common(o)
    o.add_argument("--rpm", type=float, default=6000.0, help="engine speed [rpm]")
    o.add_argument("--load", type=float, default=1.0, help="throttle load 0..1")
    o.add_argument("--nmax", type=int, default=20,
                   help="number of top orders to list (default: 20)")
    o.set_defaults(func=report.cmd_orders)

    # ---- rpm x load matrix --------------------------------------------------
    sc = sub.add_parser(
        "scan", help="rpm x load matrix of dB SPL / dBA (harmonics up to 3 kHz)",
        description="Evaluate a grid of operating points and print the rpm x load "
                    "matrix of dB SPL and dBA.  Only harmonics up to --fmax (3 kHz by "
                    "default) are evaluated to keep this fast.")
    common(sc, fmax=3000.0,
           fmax_help="highest harmonic evaluated [Hz] (default: 3000, keeps the scan fast)")
    sc.add_argument("--rpms", default="1000,3000,6000,8000",
                    help="comma-separated engine speeds [rpm] (default: 1000,3000,6000,8000)")
    sc.add_argument("--loads", default="0,0.25,0.5,0.75,1",
                    help="comma-separated loads (default: 0,0.25,0.5,0.75,1)")
    sc.add_argument("--out", default=None, metavar="FILE",
                    help="optional CSV output path for the scanned points")
    sc.set_defaults(func=report.cmd_scan)

    args = ap.parse_args(argv)
    if getattr(args, "mech_nvh", True) is False:
        args.preset = _preset_mech_off(args.preset)
    args.func(args)


if __name__ == "__main__":
    main()

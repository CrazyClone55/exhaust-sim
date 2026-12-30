"""Comparison and machine-readable reporting for the exhaust simulator.

Everything here is evaluated from the same harmonic transfer function the
renderer uses (``sweep._frame_transfer``), so the levels match
``exhaustsim analyze`` without synthesising audio.

Subcommands that live on top of this module:

* ``compare A.json B.json``  - operating-point table of two presets + deltas
* ``orders``                 - harmonic order table and 1/3-octave band energy
* ``scan``                   - rpm x load matrix of SPL / dBA (harmonics <= 3 kHz)
* ``sweep --csv FILE``       - per-frame CSV of a rendered sweep (FrameData)
"""
from __future__ import annotations

import csv
import json
import os
import sys

import numpy as np

from . import audio
from .audio import P_REF, a_weight
from .sweep import _frame_transfer, engine_from_dict
from .source import bank_source


# ----------------------------------------------------------------------------
# Small utilities
# ----------------------------------------------------------------------------
def fail(msg: str):
    """Print a CLI error and exit with a non-zero status (argparse convention: 2)."""
    print(f"exhaustsim: error: {msg}", file=sys.stderr)
    raise SystemExit(2)


def read_preset(path: str) -> dict:
    if not os.path.isfile(path):
        fail(f"preset file not found: {path}")
    try:
        with open(path) as fh:
            p = json.load(fh)
    except (OSError, ValueError) as e:  # noqa: BLE001
        fail(f"cannot read preset {path}: {e}")
    if not isinstance(p, dict) or "engine" not in p or "exhaust" not in p:
        fail(f"{path}: not a preset (needs 'engine' and 'exhaust' sections)")
    return p


def parse_floats(text: str, what: str):
    """Parse a comma-separated list of floats, exiting with status 2 on garbage."""
    parts = [s.strip() for s in str(text).split(",") if s.strip() != ""]
    if not parts:
        fail(f"{what}: empty list")
    try:
        return [float(s) for s in parts]
    except ValueError:
        fail(f"{what}: expected comma-separated numbers, got {text!r}")


def check_rpm(rpm, what="rpm"):
    if not np.isfinite(rpm) or rpm <= 0:
        fail(f"{what} must be > 0 (got {rpm})")


def check_load(load, what="load"):
    if not np.isfinite(load) or load < 0.0 or load > 1.5:
        fail(f"{what} must be in 0..1.5 (got {load})")


def _table(headers, rows, aligns=None) -> str:
    """Render an aligned plain-text table."""
    n = len(headers)
    aligns = aligns or (["<"] + [">"] * (n - 1))
    cells = [[str(c) for c in row] for row in rows]
    widths = [max([len(str(headers[i]))] + [len(r[i]) for r in cells]) for i in range(n)]

    def line(vals):
        return "  ".join(f"{v:{aligns[i]}{widths[i]}}" for i, v in enumerate(vals)).rstrip()

    out = [line(headers), line(["-" * w for w in widths])]
    out += [line(r) for r in cells]
    return "\n".join(out)


def _ensure_dir(path: str):
    d = os.path.dirname(os.path.abspath(path))
    if d:
        os.makedirs(d, exist_ok=True)


def write_csv(path: str, header, rows):
    """Write a CSV, turning any filesystem error into a clean CLI error (exit 2)."""
    try:
        _ensure_dir(path)
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(header)
            w.writerows(rows)
    except OSError as e:
        fail(f"cannot write {path}: {e}")


def _signed(x: float, spec: str) -> str:
    """Format a delta with an explicit sign; exact zeros render as '0'."""
    if abs(x) < 1e-15:
        return "0"
    return format(x, "+" + spec)


# ----------------------------------------------------------------------------
# Operating-point evaluation
# ----------------------------------------------------------------------------
def harmonics(preset: dict, eng, rpm: float, load: float, fmax: float = 7000.0,
              cache: dict | None = None, f_cap: float | None = None):
    """Harmonic pressure spectrum at one operating point.

    Returns (f_cycle Hz, n_max, g) where g[n] is the complex peak pressure
    amplitude (Pa at the mic, both banks) of order n, n = 1..n_max.
    Only harmonics up to ``min(fmax, f_cap)`` Hz are evaluated.
    """
    fc = max(float(rpm) / 120.0, 1e-9)
    top = fmax if f_cap is None else min(fmax, f_cap)
    n_max = max(1, int(np.floor(top / fc)))
    g = _frame_transfer(preset, eng, float(rpm), float(load), n_max,
                        cache if cache is not None else {})
    return fc, n_max, np.asarray(g[: n_max + 1])


def levels_from_spectrum(g: np.ndarray, fc: float):
    """(spl_db, dba) of a harmonic spectrum g (g[0] ignored)."""
    a = np.asarray(g)[1:]
    if len(a) == 0:
        return -np.inf, -np.inf
    f = np.arange(1, len(a) + 1) * fc
    p2 = np.abs(a) ** 2 / 2.0
    spl_db = float(10 * np.log10(max(float(np.sum(p2)), 1e-300) / P_REF ** 2))
    lwa = float(np.sum(p2 * 10 ** (a_weight(f) / 10.0)))
    dba = float(10 * np.log10(max(lwa, 1e-300) / P_REF ** 2))
    return spl_db, dba


def fill_flow(eng, rpm: float, load: float):
    """(mdot_total kg/s, T_port K, sum |U_single,n|^2) for one operating point."""
    src = bank_source(eng, float(rpm), float(load))
    n_banks = max(eng.n_cyl / max(len(eng.bank_a), 1), 1.0)
    return src["mdot_bank"] * n_banks, float(src["T_port"]), src


def operating_point(preset: dict, eng, rpm: float, load: float, fmax: float = 7000.0,
                    cache: dict | None = None, f_cap: float | None = None) -> dict:
    fc, n_max, g = harmonics(preset, eng, rpm, load, fmax=fmax, cache=cache, f_cap=f_cap)
    spl_db, dba = levels_from_spectrum(g, fc)
    mdot, T_port, src = fill_flow(eng, rpm, load)
    U = np.asarray(src["U_single"])[1: n_max + 1]
    # broadband flow noise at the same point, then the power sum (total = what
    # you hear / export; spl_db and spl_dba stay tonal-only)
    nspl, ndba, f_pk = audio.broadband_from_flow(preset, src["mdot_bank"], T_port)
    tspl, tdba = audio.total_levels(spl_db, dba, nspl, ndba)
    return {
        "rpm": float(rpm),
        "load": float(load),
        "spl_db": spl_db,
        "spl_dba": dba,
        "noise_spl_db": float(nspl),
        "noise_dba": float(ndba),
        "noise_f_pk_hz": float(f_pk),
        "total_spl_db": float(tspl),
        "total_dba": float(tdba),
        "mdot_kg_s": float(mdot),
        "T_port_K": T_port,
        "sum_U2": float(np.sum(np.abs(U) ** 2)),
        "orders_considered": int(n_max),
    }


# ----------------------------------------------------------------------------
# 1. compare
# ----------------------------------------------------------------------------
def _compare_points(idle_rpm: float, rpm_min: float, rpm_max: float, rpm_step: float,
                    loads, load_rpms):
    """Shared operating-point list: idle, rpm grid at load 1.0, rpm x load grid."""
    pts = [(float(idle_rpm), 0.0)]
    n = max(1, int(round((rpm_max - rpm_min) / rpm_step)) + 1)
    for rpm in np.linspace(rpm_min, rpm_max, n):
        pts.append((float(rpm), 1.0))
    for rpm in load_rpms:
        for load in loads:
            pts.append((float(rpm), float(load)))
    # de-duplicate preserving order (idle can coincide with a load-grid point)
    seen, uniq = set(), []
    for rpm, load in pts:
        key = (round(rpm, 1), round(load, 3))
        if key not in seen:
            seen.add(key)
            uniq.append((rpm, load))
    return uniq


def cmd_compare(a) -> dict:
    pa = read_preset(a.preset_a)
    pb = read_preset(a.preset_b)
    if a.rpm_step <= 0:
        fail("--rpm-step must be > 0")
    if a.rpm_max < a.rpm_min:
        fail("--rpm-max must be >= --rpm-min")
    check_rpm(a.rpm_min, "--rpm-min")
    check_rpm(a.rpm_max, "--rpm-max")
    loads = parse_floats(a.loads, "--loads")
    for ld in loads:
        check_load(ld, "--loads entry")
    load_rpms = parse_floats(a.load_rpms, "--load-rpms")
    for r in load_rpms:
        check_rpm(r, "--load-rpms entry")
    idle_rpm = a.idle_rpm
    if idle_rpm is None:
        idle_rpm = float(pa["engine"].get("idle_rpm", 850.0))
    check_rpm(idle_rpm, "idle rpm")

    la = os.path.splitext(os.path.basename(a.preset_a))[0]
    lb = os.path.splitext(os.path.basename(a.preset_b))[0]
    if la == lb:
        la, lb = la + "_A", lb + "_B"

    eng_a = engine_from_dict(pa["engine"])
    eng_b = engine_from_dict(pb["engine"])
    cache_a: dict = {}
    cache_b: dict = {}
    points = _compare_points(idle_rpm, a.rpm_min, a.rpm_max, a.rpm_step, loads, load_rpms)

    rows, recs = [], []
    for rpm, load in points:
        ra = operating_point(pa, eng_a, rpm, load, fmax=a.fmax, cache=cache_a)
        rb = operating_point(pb, eng_b, rpm, load, fmax=a.fmax, cache=cache_b)
        for label, r, base, first in ((la, ra, ra, True), (lb, rb, ra, False)):
            d = {
                "preset": label,
                "rpm": r["rpm"],
                "load": r["load"],
                "spl_db": r["spl_db"],
                "spl_dba": r["spl_dba"],
                "mdot_kg_s": r["mdot_kg_s"],
                "T_port_K": r["T_port_K"],
                "sum_U2": r["sum_U2"],
                "d_spl_db": 0.0 if first else r["spl_db"] - base["spl_db"],
                "d_spl_dba": 0.0 if first else r["spl_dba"] - base["spl_dba"],
                "d_mdot_kg_s": 0.0 if first else r["mdot_kg_s"] - base["mdot_kg_s"],
                "d_T_port_K": 0.0 if first else r["T_port_K"] - base["T_port_K"],
                "d_sum_U2": 0.0 if first else r["sum_U2"] - base["sum_U2"],
            }
            recs.append(d)
            rows.append([
                label,
                f"{d['rpm']:.0f}",
                f"{d['load']:.2f}",
                f"{d['spl_db']:.2f}",
                f"{d['spl_dba']:.2f}",
                f"{d['mdot_kg_s']:.4f}",
                f"{d['T_port_K']:.1f}",
                f"{d['sum_U2']:.4g}",
                _signed(d["d_spl_db"], ".2f"),
                _signed(d["d_spl_dba"], ".2f"),
                _signed(d["d_mdot_kg_s"], ".4f"),
                _signed(d["d_T_port_K"], ".1f"),
                _signed(d["d_sum_U2"], ".4g"),
            ])

    print(f"A: {la}  ({pa.get('name', a.preset_a)})")
    print(f"B: {lb}  ({pb.get('name', a.preset_b)})")
    print(f"grid: idle {idle_rpm:.0f} rpm @ load 0, "
          f"{a.rpm_min:.0f}..{a.rpm_max:.0f} step {a.rpm_step:.0f} @ load 1.0, "
          f"loads {', '.join(f'{x:g}' for x in loads)} at rpm "
          f"{', '.join(f'{x:g}' for x in load_rpms)}; fmax {a.fmax:g} Hz")
    print("d_* columns are B - A (zero on A rows); sum_U2 = sum_n |U_single,n|^2; "
          "mdot_kg_s = both banks")
    print()
    print(_table(
        ["preset", "rpm", "load", "spl_db", "spl_dba", "mdot_kg_s", "T_port_K", "sum_U2",
         "d_spl_db", "d_spl_dba", "d_mdot", "d_T_port", "d_sum_U2"],
        rows, aligns=["<"] + [">"] * 12))

    if a.out:
        cols = ["preset", "rpm", "load", "spl_db", "spl_dba", "mdot_kg_s", "T_port_K",
                "sum_U2", "d_spl_db", "d_spl_dba", "d_mdot_kg_s", "d_T_port_K", "d_sum_U2"]
        out_rows = [[
            d["preset"], f"{d['rpm']:.1f}", f"{d['load']:.3f}",
            f"{d['spl_db']:.3f}", f"{d['spl_dba']:.3f}",
            f"{d['mdot_kg_s']:.6f}", f"{d['T_port_K']:.2f}", f"{d['sum_U2']:.6g}",
            f"{d['d_spl_db']:.3f}", f"{d['d_spl_dba']:.3f}",
            f"{d['d_mdot_kg_s']:.6f}", f"{d['d_T_port_K']:.2f}", f"{d['d_sum_U2']:.6g}",
        ] for d in recs]
        write_csv(a.out, cols, out_rows)
        print(f"\nwrote {a.out} ({len(recs)} rows, {len(points)} operating points)")
    return {"rows": recs, "points": len(points)}


# ----------------------------------------------------------------------------
# 2. sweep --csv
# ----------------------------------------------------------------------------
def write_sweep_csv(path: str, fd, fs: int = 48000) -> int:
    """Write per-frame levels of a rendered sweep (FrameData) to CSV.

    Columns: time [s], rpm, load, gear, dba, spl.  Levels are the per-frame
    harmonic levels from ``audio.frame_levels`` (the same A-weighted estimate
    used elsewhere), computed from FrameData.A over the harmonics that were
    rendered (fd.A already stops at the f_max cutoff).
    """
    lv = audio.frame_levels(fd, fs)
    gear = np.asarray(fd.gear).astype(int)
    if len(gear) != len(lv):
        gear = np.resize(gear, len(lv))
    rows = [[f"{row['t']:.4f}", f"{row['rpm']:.1f}", f"{row['load']:.4f}", int(g),
             f"{row['dba']:.2f}", f"{row['spl']:.2f}"] for row, g in zip(lv, gear)]
    write_csv(path, ["time", "rpm", "load", "gear", "dba", "spl"], rows)
    return len(lv)


# ----------------------------------------------------------------------------
# 3. orders
# ----------------------------------------------------------------------------
def _third_octave_centers(f_lo: float, f_hi: float):
    """Nominal 1/3-octave centre frequencies spanning f_lo..f_hi."""
    nominal = [20, 25, 31.5, 40, 50, 63, 80, 100, 125, 160, 200, 250, 315, 400, 500, 630,
               800, 1000, 1250, 1600, 2000, 2500, 3150, 4000, 5000, 6300, 8000, 10000,
               12500, 16000, 20000]
    return [float(f) for f in nominal if f_lo <= f <= f_hi]


def cmd_orders(a) -> dict:
    preset = read_preset(a.preset)
    check_rpm(a.rpm, "--rpm")
    check_load(a.load, "--load")
    if a.nmax < 1:
        fail("--nmax must be >= 1")
    if a.fmax <= 0:
        fail("--fmax must be > 0")
    eng = engine_from_dict(preset["engine"])
    fc, n_max, g = harmonics(preset, eng, a.rpm, a.load, fmax=a.fmax)
    spl_db, dba = levels_from_spectrum(g, fc)

    amp = np.abs(g[1: n_max + 1])
    ns = np.arange(1, n_max + 1)
    freqs = ns * fc
    p2 = amp ** 2 / 2.0
    with np.errstate(divide="ignore"):
        spl_n = 10 * np.log10(np.maximum(p2, 1e-300) / P_REF ** 2)
        dba_n = 10 * np.log10(np.maximum(p2 * 10 ** (a_weight(freqs) / 10.0), 1e-300) / P_REF ** 2)
    phase = np.degrees(np.angle(g[1: n_max + 1]))

    order_idx = np.argsort(-amp)[: min(a.nmax, n_max)]
    rows = []
    for j in order_idx:
        rows.append([
            f"{int(ns[j])}",
            f"{freqs[j]:.1f}",
            f"{spl_n[j]:.1f}",
            f"{dba_n[j]:.1f}",
            f"{phase[j]:+.1f}",
        ])

    print(f"preset: {preset.get('name', a.preset)}")
    print(f"operating point: rpm {a.rpm:g}, load {a.load:g}; "
          f"cycle freq {fc:.3f} Hz, {n_max} harmonics up to {a.fmax:g} Hz")
    print(f"overall: spl_db {spl_db:.2f}, spl_dba {dba:.2f} "
          "(all harmonics; dba = A-weighted energy sum)")
    print(f"\norders (sorted by amplitude; dB SPL is peak amplitude / p_ref):")
    print(_table(["n", "f_hz", "spl_db", "dba_contrib", "phase_deg"], rows))
    print("\nphase_deg = atan2(Im, Re) of the complex peak amplitude A_n, referenced to "
          "crank angle 0 of the 720 deg cycle")

    # 1/3-octave-ish band energies
    centers = _third_octave_centers(max(fc * 0.4, 15.0), freqs.max() if n_max else 0.0)
    brows, bands = [], []
    for fc_b in centers:
        lo, hi = fc_b * 2 ** (-1.0 / 6.0), fc_b * 2 ** (1.0 / 6.0)
        m = (freqs >= lo) & (freqs < hi)
        if not np.any(m):
            continue
        e_db = 10 * np.log10(max(float(np.sum(p2[m])), 1e-300) / P_REF ** 2)
        ea_db = 10 * np.log10(max(float(np.sum(p2[m] * 10 ** (a_weight(freqs[m]) / 10.0))),
                                  1e-300) / P_REF ** 2)
        orders_in = [int(ns[i]) for i in np.where(m)[0]]
        brows.append([f"{fc_b:g}", f"{lo:.0f}-{hi:.0f}",
                      f"{e_db:.1f}", f"{ea_db:.1f}",
                      f"{len(orders_in)}", ",".join(str(x) for x in orders_in[:8])
                      + ("..." if len(orders_in) > 8 else "")])
        bands.append({"f_center": fc_b, "f_lo": lo, "f_hi": hi, "spl_db": e_db,
                      "dba": ea_db, "orders": orders_in})
    print("\nthird-octave-ish band energy (only bands that contain harmonics):")
    print(_table(["f_center", "band_hz", "spl_db", "spl_dba", "n_orders", "orders"],
                 brows, aligns=["<", "<", ">", ">", ">", "<"]))
    return {"spl_db": spl_db, "dba": dba, "orders": rows, "bands": bands}


# ----------------------------------------------------------------------------
# 4. scan
# ----------------------------------------------------------------------------
def cmd_scan(a) -> dict:
    preset = read_preset(a.preset)
    rpms = parse_floats(a.rpms, "--rpms")
    loads = parse_floats(a.loads, "--loads")
    for r in rpms:
        check_rpm(r, "--rpms entry")
    for ld in loads:
        check_load(ld, "--loads entry")
    if a.fmax <= 0:
        fail("--fmax must be > 0")

    eng = engine_from_dict(preset["engine"])
    cache: dict = {}
    spl = np.zeros((len(rpms), len(loads)))
    dba = np.zeros((len(rpms), len(loads)))
    nspl = np.zeros((len(rpms), len(loads)))
    ndba = np.zeros((len(rpms), len(loads)))
    tspl = np.zeros((len(rpms), len(loads)))
    tdba = np.zeros((len(rpms), len(loads)))
    recs = []
    for i, rpm in enumerate(rpms):
        for j, load in enumerate(loads):
            r = operating_point(preset, eng, rpm, load, fmax=a.fmax, cache=cache, f_cap=a.fmax)
            spl[i, j] = r["spl_db"]
            dba[i, j] = r["spl_dba"]
            nspl[i, j] = r["noise_spl_db"]
            ndba[i, j] = r["noise_dba"]
            tspl[i, j] = r["total_spl_db"]
            tdba[i, j] = r["total_dba"]
            recs.append(r)

    print(f"preset: {preset.get('name', a.preset)}")
    print(f"rpm x load scan, harmonics <= {a.fmax:g} Hz "
          f"(n_max per point = floor({a.fmax:g} / (rpm/120)))")
    print("spl_db / dba are the tonal (harmonics) level; total_* add the broadband "
          "flow noise (power sum)")
    print()
    hdr = ["rpm \\ load"] + [f"{ld:g}" for ld in loads]
    print("dB SPL (tonal):")
    print(_table(hdr, [[f"{rpms[i]:.0f}"] + [f"{spl[i, j]:.1f}" for j in range(len(loads))]
                       for i in range(len(rpms))]))
    print("\ndBA (tonal):")
    print(_table(hdr, [[f"{rpms[i]:.0f}"] + [f"{dba[i, j]:.1f}" for j in range(len(loads))]
                       for i in range(len(rpms))]))
    print("\nnoise dB SPL (broadband, est):")
    print(_table(hdr, [[f"{rpms[i]:.0f}"] + [f"{nspl[i, j]:.1f}" for j in range(len(loads))]
                       for i in range(len(rpms))]))
    print("\ntotal dB SPL (tonal + broadband):")
    print(_table(hdr, [[f"{rpms[i]:.0f}"] + [f"{tspl[i, j]:.1f}" for j in range(len(loads))]
                       for i in range(len(rpms))]))
    print("\ntotal dBA (tonal + broadband):")
    print(_table(hdr, [[f"{rpms[i]:.0f}"] + [f"{tdba[i, j]:.1f}" for j in range(len(loads))]
                       for i in range(len(rpms))]))

    if a.out:
        out_rows = [[f"{r['rpm']:.1f}", f"{r['load']:.3f}", f"{r['spl_db']:.3f}",
                     f"{r['spl_dba']:.3f}", f"{r['mdot_kg_s']:.6f}", f"{r['T_port_K']:.2f}",
                     f"{r['sum_U2']:.6g}", r["orders_considered"],
                     f"{r['noise_spl_db']:.3f}", f"{r['noise_dba']:.3f}",
                     f"{r['total_spl_db']:.3f}", f"{r['total_dba']:.3f}"] for r in recs]
        write_csv(a.out, ["rpm", "load", "spl_db", "spl_dba", "mdot_kg_s", "T_port_K",
                          "sum_U2", "orders_considered", "noise_spl_db", "noise_dba",
                          "total_spl_db", "total_dba"], out_rows)
        print(f"\nwrote {a.out} ({len(recs)} rows)")
    return {"rpms": rpms, "loads": loads, "spl": spl, "dba": dba,
            "noise_spl_db": nspl, "noise_dba": ndba,
            "total_spl_db": tspl, "total_dba": tdba, "points": recs}

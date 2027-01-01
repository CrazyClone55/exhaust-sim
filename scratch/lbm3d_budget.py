#!/usr/bin/env python3
"""Measured CPU compute budget for the Branch 7 Phase 1a LBM core (lbm3d.py).

Runs the Phase-0 voxel masks of the two Phase-1 rigs

    manifold module  (4 mm)   -> the Phase 1 (flow / merge-collector) rig
    muffler module   (4 mm)   -> the spec's reference budget case (0.9 M cells)

for a fixed number of steps on this CPU and reports

    steps/s, MLUPS (million lattice updates per second, total cells),
    MLUPS_fluid (fluid cells only),
    seconds of wall clock per 0.3 s of physical time at 6000 rpm (15 cycles),
    and the extrapolation to the RTX 5070 Laptop budget of
    docs/research/branch7_aeroacoustic_cfd_fem.md §2.4.

The extrapolation is an EXTRAPOLATION, not a measurement: it reuses the spec's
own throughput columns (50 / 200 / 2000 MLUPS) and its byte-per-cell
arithmetic, and is labelled as such in the output.

Usage
-----
    cd /root/projects/exhaust-sim-b7 && OMP_NUM_THREADS=1 PYTHONPATH=. \
        python3 scratch/lbm3d_budget.py [--steps 20] [--no-muffler] [--json out.json]
"""
from __future__ import annotations

import argparse
import json
import os
import resource
import time

import numpy as np

from exhaustsim import lbm3d as L
from exhaustsim import mesh3d as M

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PRESET = os.path.join(ROOT, "data", "e46m3_stock.json")

# spec §2.4 (docs/research/branch7_aeroacoustic_cfd_fem.md):
SPEC_LUPS_PER_03S = {"muffler": 5.7e10}      # [literature] spec table, 946 k cells
SPEC_LAPTOP_MLUPS = {"pytorch_est": 200.0, "tuned_kernel": 2000.0}
SPEC_LAPTOP_LOW_MLUPS = 50.0
SPEC_B_PER_CELL = 168.0                      # two-population D3Q19 fp32, spec §2.4


def rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def bench(mask, dx_mm, nu, sgs, n_steps, dtype=np.float32, warmup=2):
    """Time n_steps on a mask; returns a dict of measured numbers."""
    shape = mask.shape
    cells = int(mask.size)
    fluid = int(mask.sum())
    s = L.LBM3D(mask, nu=nu, sgs=sgs, dtype=dtype)
    s.run(warmup, record=False)              # allocate + warm every temporary
    t0 = time.perf_counter()
    s.run(n_steps, record=False)
    el = time.perf_counter() - t0
    steps_s = n_steps / el
    mlups = cells * steps_s / 1e6
    mlups_f = fluid * steps_s / 1e6
    sc = L.si_scales(dx_mm * 1e-3, 551.0)
    steps_per_03 = 0.3 / sc["dt_s"]
    return {
        "shape": list(shape), "cells": cells, "fluid": fluid,
        "dx_mm": dx_mm, "sgs": sgs, "dtype": np.dtype(dtype).name,
        "n_steps": n_steps, "wall_s": el,
        "ms_per_step": 1e3 * el / n_steps, "steps_per_s": steps_s,
        "MLUPS": mlups, "MLUPS_fluid": mlups_f,
        "lu_per_03s": cells * steps_per_03, "steps_per_03s": steps_per_03,
        "s_per_03s": steps_per_03 / steps_s,
        "h_per_03s": steps_per_03 / steps_s / 3600.0,
        "GB_per_s_168B": mlups * SPEC_B_PER_CELL / 1e3,
        "rss_MB": rss_mb(),
    }


def extrapolate(lu_per_03s):
    """Spec §2.4 laptop extrapolation: wall clock = LU / throughput. EXTRAPOLATION."""
    out = {}
    for k, m in SPEC_LAPTOP_MLUPS.items():
        out[k] = lu_per_03s / (m * 1e6)
    out["pytorch_low"] = lu_per_03s / (SPEC_LAPTOP_LOW_MLUPS * 1e6)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=20)
    ap.add_argument("--dx", type=float, default=4.0)
    ap.add_argument("--no-muffler", action="store_true")
    ap.add_argument("--json", default=os.path.join(ROOT, "scratch", "lbm3d_budget.json"))
    ap.add_argument("--n-sides", type=int, default=32)
    args = ap.parse_args()

    preset = json.load(open(PRESET))
    sc = L.si_scales(args.dx * 1e-3, 551.0)
    nu = sc["nu_lat"]
    print(f"dx = {args.dx} mm  T = 551 K  c = {sc['c_s_SI']:.1f} m/s  "
          f"dt = {sc['dt_s']:.3e} s  nu_lat = {nu:.3e} (tau+ = {sc['tau_plus']:.4f})")
    print(f"steps per 0.3 s of physical time: {0.3 / sc['dt_s']:.0f}")
    print(f"numpy {np.__version__}, threads OMP_NUM_THREADS={os.environ.get('OMP_NUM_THREADS')}, "
          f"cpu_count={os.cpu_count()}, rss={rss_mb():.0f} MB\n")

    results = []
    for kind, flag in (("manifold", True), ("muffler", not args.no_muffler)):
        if not flag:
            continue
        t0 = time.perf_counter()
        scene = M.build_module_scene(preset, kind=kind, n_sides=args.n_sides)
        mask, meta = M.voxelize(scene, args.dx)
        t_mesh = time.perf_counter() - t0
        print(f"[mesh3d] {kind}: shape {mask.shape}  cells {mask.size/1e6:.3f} M  "
              f"fluid {int(mask.sum())}  budget {meta['budget_cells']:.0f}  "
              f"build+voxelize {t_mesh:.2f} s  rss {rss_mb():.0f} MB")
        for sgs in ("wale", None):
            try:
                rec = bench(mask, args.dx, nu, sgs, args.steps)
            except MemoryError:
                print(f"  {kind} sgs={sgs}: MemoryError, skipped")
                continue
            rec["case"] = kind
            rec["mesh_s"] = t_mesh
            results.append(rec)
            print(f"  sgs={str(sgs):5s} {rec['n_steps']} steps: {rec['ms_per_step']:.1f} ms/step, "
                  f"{rec['steps_per_s']:.2f} steps/s, {rec['MLUPS']:.2f} MLUPS "
                  f"({rec['MLUPS_fluid']:.2f} fluid), "
                  f"{rec['s_per_03s']:.0f} s per 0.3 s = {rec['h_per_03s']:.1f} h, "
                  f"rss {rec['rss_MB']:.0f} MB")
        del mask, scene

    # ---- summary table ------------------------------------------------------
    print("\n== measured (this CPU, 1 numpy thread) ==")
    hdr = f"{'case':9s} {'sgs':5s} {'cells':>9s} {'fluid':>8s} {'ms/step':>9s} {'steps/s':>9s} " \
          f"{'MLUPS':>7s} {'s/0.3s':>9s} {'h/0.3s':>8s}"
    print(hdr)
    for r in results:
        print(f"{r['case']:9s} {str(r['sgs']):5s} {r['cells']:9d} {r['fluid']:8d} "
              f"{r['ms_per_step']:9.1f} {r['steps_per_s']:9.2f} {r['MLUPS']:7.2f} "
              f"{r['s_per_03s']:9.0f} {r['h_per_03s']:8.1f}")

    # ---- extrapolation (NOT a measurement) ---------------------------------
    print("\n== EXTRAPOLATION to RTX 5070 Laptop 8 GB (spec §2.4 throughput columns) ==")
    print("  spec: 946 k cells (muffler, 4 mm) = 5.7e10 lattice updates per 0.3 s;")
    print("        bandwidth 384 GB/s, 168 B/cell two-population fp32 -> 2000 MLUPS ceiling,")
    print("        200 (PyTorch eager, [estimated]) and 50 MLUPS [estimated] columns.")
    print(f"  this kernel achieves {max(r['GB_per_s_168B'] for r in results):.2f} GB/s of the 168 B/cell")
    print("  two-population traffic -> it is compute/temporary-bound in numpy, so the")
    print("  laptop numbers below are throughput columns, not a bandwidth scaling.\n")
    for r in results:
        if r["sgs"] != "wale":
            continue
        e = extrapolate(r["lu_per_03s"])
        print(f"  {r['case']:9s} ({r['cells']/1e6:.3f} M cells, {r['lu_per_03s']:.2e} LU/0.3 s): "
              f"2000 MLUPS {e['tuned_kernel']:.1f} s | 200 MLUPS {e['pytorch_est']:.0f} s | "
              f"50 MLUPS {e['pytorch_low']:.0f} s")
        r["extrap_s_per_03s"] = e
    print("  spec's own claim (muffler, 946 k cells, 2000 MLUPS) = 28 s per 0.3 s [estimated].")

    out = {"dx_mm": args.dx, "T_K": 551.0, "si": sc,
           "measured": results, "spec_claim": {"muffler_4mm_lu_per_03s": SPEC_LUPS_PER_03S["muffler"],
                                              "muffler_2000MLUPS_s": 28.0}}
    os.makedirs(os.path.dirname(args.json), exist_ok=True)
    json.dump(out, open(args.json, "w"), indent=1, default=float)
    print(f"\nwrote {args.json}")


if __name__ == "__main__":
    main()

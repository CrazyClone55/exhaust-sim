#!/usr/bin/env python3
"""Summarise the dynamic (omega(t)) renders: out/dynamic_summary.csv + stdout table.

Reads the frame schedules written by
``python3 tests/render_all.py --only dynamic_pull dynamic_shifts``
(``out/dynamic_*.json``: 20 ms frames + 0.5 ms fine crank-speed trace).
CSV columns: render,t,rpm_mean,rpm_min,rpm_max,load,gear (10 ms blocks; the
min/max columns are the crank-speed ripple envelope inside the block).
"""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "out"
FILES = [("dynamic_pull", OUT / "dynamic_pull.json"), ("dynamic_shifts", OUT / "dynamic_shifts.json")]


def main():
    rows = ["render,t,rpm_mean,rpm_min,rpm_max,load,gear"]
    for name, fp in FILES:
        d = json.loads(fp.read_text())
        t_f = np.array(d["t"])
        fine = np.array(d["fine"]["rpm"])
        dt = float(d["fine"]["dt"])
        tf = np.arange(fine.size) * dt
        print(f"\n=== {name}  ({t_f[-1]:.2f} s, {len(t_f)} frames, J={d['dynamic']['j_engine_kgm2']} kg m^2)")
        m = d["dynamic"]
        print(f"  rpm start {m['rpm_start']:.0f}  peak {m['rpm_max']:.0f}  min {m['rpm_min']:.0f}"
              f"  end {m['rpm_end']:.0f}   energy residual {m['energy_residual_J']:.1f} J")
        for e in m["events"]:
            print(f"  {e['t0']:5.2f}-{e['t1']:5.2f} s  {e['type']:<9} g{e['gear_from']}->{e['gear']}"
                  f"  rpm {e['rpm_start']:6.0f} -> {e['rpm_end']:6.0f}"
                  f"  [{e['rpm_min']:6.0f},{e['rpm_max']:6.0f}]  brake {e['brake_min_nm']:7.1f}/{e['brake_max_nm']:6.1f} Nm  {e['note']}")
        for r in m.get("ripple", []):
            print(f"  idle ripple {r['t0']:.1f}-{r['t1']:.1f} s: mean {r['mean_rpm']:.1f} rpm,"
                  f" {r['rpm_pp']:.1f} rpm p-p per firing interval, f_mod {r['f_mod_hz']:.1f} Hz,"
                  f" FM index {r['fm_index_firing']:.3f}")
        for t0 in np.arange(0.0, t_f[-1], 0.01):
            sel = (tf >= t0) & (tf < t0 + 0.01)
            if not sel.any():
                continue
            i = min(int(np.searchsorted(t_f, t0)), len(t_f) - 1)
            rows.append(f"{name},{t0:.2f},{fine[sel].mean():.1f},{fine[sel].min():.1f},"
                        f"{fine[sel].max():.1f},{d['load'][i]:.2f},{d['gear'][i]}")
    dst = OUT / "dynamic_summary.csv"
    dst.write_text("\n".join(rows) + "\n")
    print(f"\nwrote {dst} ({len(rows)-1} rows)")


if __name__ == "__main__":
    sys.exit(main())

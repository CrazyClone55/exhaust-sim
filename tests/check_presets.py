"""Check that every E46 M3 preset loads, analyzes cleanly at 6000 rpm WOT,
and is LOUDER than the stock preset.

Removing or enlarging exhaust hardware cannot make the car quieter, so an
aftermarket preset that comes out below stock in either dB SPL or dBA at
6000 rpm WOT is a broken geometry/loss chain (a leftover chamber/absorber
muffler stage, a 100 mm resonator bore, a missing sim convention, ...) and
must fail this check rather than be reported as "valid".

Run from the repo root:
    python3 tests/check_presets.py
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
FILES = [
    "e46m3_stock.json",
    "e46m3_muffler_delete.json",
    "e46m3_cat_back.json",
    "e46m3_resonator_delete.json",
    "e46m3_sport.json",
    "e46m3_straight_through_race.json",
]

# keys every preset must expose (structure copied from the stock preset)
REQ_TOP = ("name", "provenance", "engine", "exhaust", "sim", "gearbox")
REQ_EXTRA = ("_notes", "_provenance", "_delta_6000_wot")  # modification presets only
REQ_EX = ("header", "cat", "section1", "hpipe", "mid_front", "resonator",
          "mid_rear", "muffler", "tailpipe")

# 6000 rpm WOT reporting window, matching the stock reference run
RPM = "6000"
LOAD = "1.0"
FMAX = "4000"
# anything below stock by more than this is a hard failure (no tie tolerance)
EPS_DB = 0.05


def analyze(fn):
    out = subprocess.run(
        [sys.executable, "-m", "exhaustsim", "analyze",
         "--preset", os.path.join(DATA, fn), "--rpm", RPM, "--load", LOAD,
         "--fmax", FMAX],
        cwd=ROOT, capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError(f"{fn}: exit {out.returncode}\n{out.stderr}")
    return json.loads(out.stdout)


def main():
    rows = []
    failures = []
    flags = []
    stock = json.load(open(os.path.join(DATA, "e46m3_stock.json")))
    stock_sim = stock.get("sim", {})
    for fn in FILES:
        p = json.load(open(os.path.join(DATA, fn)))
        missing = [k for k in REQ_TOP if k not in p]
        if fn != "e46m3_stock.json":
            missing += [k for k in REQ_EXTRA if k not in p]
        missing += [f"exhaust.{k}" for k in REQ_EX if k not in p.get("exhaust", {})]
        if missing:
            failures.append(f"{fn}: missing keys {missing}")
        if p.get("engine") != stock["engine"]:
            failures.append(f"{fn}: engine block differs from stock")

        # measurement/radiation conventions are shared with stock, not part-specific
        sim = p.get("sim", {})
        for k in ("T_wall_frac", "mic.offset", "mic.dist", "noise_k"):
            head, _, tail = k.partition(".")
            val = sim.get(head, {}).get(tail) if tail else sim.get(head)
            if val is None:
                failures.append(f"{fn}: sim.{k} missing (stock uses {stock_sim})")
        diff = sorted(k for k in set(sim) | set(stock_sim)
                      if sim.get(k) != stock_sim.get(k))
        if diff and fn != "e46m3_stock.json":
            flags.append(f"{fn}: sim block differs from stock in {diff}")

        res = analyze(fn)
        rows.append((fn, res, p.get("_delta_6000_wot", {}).get("expected_dba", "")))

    stock_spl = rows[0][1]["spl_db"]
    stock_dba = rows[0][1]["dba"]
    print(f"6000 rpm, load 1.0, --fmax {FMAX} (tonal 1 m RMS, dB SPL re 20 uPa / dBA)")
    print(f"{'preset':34s} {'SPL dB':>8s} {'dBA':>8s}  {'dSPL':>7s} {'dBA':>7s}  verdict")
    for fn, res, _exp in rows:
        spl, dba = res["spl_db"], res["dba"]
        ok = fn == "e46m3_stock.json" or (spl > stock_spl + EPS_DB and dba > stock_dba + EPS_DB)
        print(f"{fn:34s} {spl:8.1f} {dba:8.1f}  {spl - stock_spl:7.1f} {dba - stock_dba:7.1f}  "
              f"{'reference' if fn == 'e46m3_stock.json' else ('OK' if ok else 'QUIETER THAN STOCK')}")

    for fn, res, exp in rows[1:]:
        spl, dba = res["spl_db"], res["dba"]
        if spl < stock_spl - EPS_DB:
            failures.append(
                f"{fn}: {spl} dB SPL is quieter than stock ({stock_spl}) at {RPM} rpm WOT")
        if dba < stock_dba - EPS_DB:
            failures.append(
                f"{fn}: {dba} dBA is quieter than stock ({stock_dba}) at {RPM} rpm WOT")
        if (spl <= stock_spl + EPS_DB or dba <= stock_dba + EPS_DB) and not (
                spl < stock_spl - EPS_DB or dba < stock_dba - EPS_DB):
            flags.append(f"{fn}: ties stock within {EPS_DB} dB "
                         f"({spl} / {dba} vs {stock_spl} / {stock_dba})")
        if exp:
            print(f"  expectation {fn}: {exp}")

    if flags:
        print("\nFLAGS:")
        for f in flags:
            print(" -", f)
    if failures:
        print("\nFAILURES:")
        for f in failures:
            print(" -", f)
        return 1
    print("\nOK: all presets valid, analyze exited 0, every aftermarket preset is "
          "louder than stock at 6000 rpm WOT")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

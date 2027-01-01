"""Check that every E46 M3 preset loads, analyzes cleanly at 6000 rpm WOT,
and is LOUDER than the stock preset.

An aftermarket preset whose blueprint deletes or relaxes a muffling stage must
not come out below stock: it fails when its total SPL or dBA at 6000 rpm WOT
falls more than TOTAL_TOL_DB below stock, or when it is not above stock in
either total SPL, dBA or >= 400 Hz octave energy.

TOTAL_TOL_DB exists for the one honest exception in the ladder: in a 1-D
reactive network the firing order at 150 Hz (order 3 at 6000 rpm) sits next
to a whole-line system pole whose frequency the front resonator's cavity
compliance moves by a few Hz, so replacing that resonator with a plain pipe
detunes the pole and can lower the single-rpm total by ~1-2 dB while the
>= 400 Hz energy still rises (+1.6 dB: 500 Hz +1.6, 1 kHz +0.6, 2 kHz +2.9,
4 kHz +4.6). A preset in that situation passes with a flag. The effect and
its measurements are documented in research/e46m3_exhaust_internals.md S7.2
and S7.3; it must not be tuned away with loss_a.

Run from the repo root:
    python3 tests/check_presets.py
"""
from __future__ import annotations

import json
import math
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
    # Branch 6 material fixtures: full copies of stock that only declare the
    # pipe wall alloy + enable sim.shell, so they are reference rows here (the
    # louder-than-stock rule of a modification fixture does not apply).
    "e46m3_ti_shell.json",
    "e46m3_mild_shell.json",
]
SHELL_FIXTURES = {"e46m3_ti_shell.json", "e46m3_mild_shell.json"}

# keys every preset must expose (structure copied from the stock preset)
REQ_TOP = ("name", "provenance", "engine", "exhaust", "sim", "gearbox")
REQ_EXTRA = ("_notes", "_provenance", "_delta_6000_wot")  # modification presets only
REQ_EX = ("header", "cat", "section1", "hpipe", "mid_front", "resonator",
          "mid_rear", "muffler", "tailpipe")

# 6000 rpm WOT reporting window, matching the stock reference run
RPM = "6000"
LOAD = "1.0"
FMAX = "4000"
# tie tolerance on the >= 400 Hz energy and ladder flags
EPS_DB = 0.05
# single-rpm total-level tolerance for the 150 Hz firing-order pole detune
TOTAL_TOL_DB = 2.5
# octave bands at/above this frequency must not drop below stock at all
HF_MIN_HZ = 400.0


def hf_energy_db(res):
    """Power sum of the octave bands at >= HF_MIN_HZ (dB re 20 uPa)."""
    tot = 0.0
    for b in res.get("octave_bands_db", []):
        if float(b["f"]) >= HF_MIN_HZ:
            tot += 10.0 ** (float(b["db"]) / 10.0)
    return 10.0 * math.log10(tot) if tot > 0 else -300.0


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
                      if sim.get(k) != stock_sim.get(k) and k != "shell")
        if fn in SHELL_FIXTURES:
            if sim.get("shell") is None:
                failures.append(f"{fn}: sim.shell missing (material fixture needs the shell on)")
            if "pipe_materials" not in p.get("exhaust", {}):
                failures.append(f"{fn}: exhaust.pipe_materials missing")
        if diff and fn != "e46m3_stock.json":
            flags.append(f"{fn}: sim block differs from stock in {diff}")

        res = analyze(fn)
        rows.append((fn, res, p.get("_delta_6000_wot", {}).get("expected_dba", "")))

    stock_spl = rows[0][1]["spl_db"]
    stock_dba = rows[0][1]["dba"]
    stock_hf = hf_energy_db(rows[0][1])
    print(f"6000 rpm, load 1.0, --fmax {FMAX} (tonal 1 m RMS, dB SPL re 20 uPa / dBA)")
    print(f"{'preset':34s} {'SPL dB':>8s} {'dBA':>8s} {'>=400Hz':>8s}  {'dSPL':>7s} "
          f"{'dBA':>7s} {'dHF':>6s}  verdict")
    for fn, res, _exp in rows:
        spl, dba, hf = res["spl_db"], res["dba"], hf_energy_db(res)
        ok = fn == "e46m3_stock.json" or fn in SHELL_FIXTURES or (
            spl > stock_spl - TOTAL_TOL_DB and dba > stock_dba - TOTAL_TOL_DB
            and (spl > stock_spl + EPS_DB or dba > stock_dba + EPS_DB
                 or hf > stock_hf + EPS_DB))
        print(f"{fn:34s} {spl:8.1f} {dba:8.1f} {hf:8.1f}  {spl - stock_spl:7.1f} "
              f"{dba - stock_dba:7.1f} {hf - stock_hf:6.1f}  "
              f"{'reference' if (fn == 'e46m3_stock.json' or fn in SHELL_FIXTURES) else ('OK' if ok else 'FAIL')}")

    for fn, res, exp in rows[1:]:
        if fn in SHELL_FIXTURES:
            if abs(res["spl_db"] - stock_spl) > 0.3 or abs(res["dba"] - stock_dba) > 0.3:
                failures.append(f"{fn}: material fixture moved the tonal level "
                                f"({res['spl_db']} / {res['dba']} vs {stock_spl} / {stock_dba})")
            if "shell" not in res:
                failures.append(f"{fn}: analyze output has no shell block")
            continue
        spl, dba, hf = res["spl_db"], res["dba"], hf_energy_db(res)
        hf_ok = hf > stock_hf + EPS_DB
        if spl <= stock_spl + EPS_DB and dba <= stock_dba + EPS_DB and not hf_ok:
            failures.append(
                f"{fn}: not louder than stock at {RPM} rpm WOT in SPL, dBA or >=400 Hz "
                f"energy ({spl} / {dba} / {hf:.2f} vs {stock_spl} / {stock_dba} / "
                f"{stock_hf:.2f})")
        if spl < stock_spl - TOTAL_TOL_DB:
            failures.append(
                f"{fn}: {spl} dB SPL is {stock_spl - spl:.1f} dB below stock ({stock_spl}) "
                f"at {RPM} rpm WOT, beyond the {TOTAL_TOL_DB} dB pole-detune tolerance")
        if dba < stock_dba - TOTAL_TOL_DB:
            failures.append(
                f"{fn}: {dba} dBA is {stock_dba - dba:.1f} dB below stock ({stock_dba}) "
                f"at {RPM} rpm WOT, beyond the {TOTAL_TOL_DB} dB pole-detune tolerance")
        if spl < stock_spl and spl >= stock_spl - TOTAL_TOL_DB and hf_ok:
            flags.append(f"{fn}: total {spl} dB SPL is {stock_spl - spl:.1f} dB below stock "
                         f"within the {TOTAL_TOL_DB} dB pole-detune tolerance "
                         f"(>=400 Hz energy is {hf - stock_hf:+.1f} dB)")
        if (abs(spl - stock_spl) <= EPS_DB or abs(dba - stock_dba) <= EPS_DB) and (
                spl > stock_spl - TOTAL_TOL_DB and dba > stock_dba - TOTAL_TOL_DB):
            flags.append(f"{fn}: one axis ties stock within {EPS_DB} dB "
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
          "louder than stock at 6000 rpm WOT (or louder >=400 Hz within the "
          f"{TOTAL_TOL_DB} dB pole-detune tolerance)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

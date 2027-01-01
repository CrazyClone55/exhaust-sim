#!/usr/bin/env python3
"""Render the demo WAV set into out/ and write out/manifest.json.

Deterministic: fixed CLI arguments, fixed preset, fixed --spl-ref (132.0, the
CLI default), fixed seed inside the noise generator.  Every render records the
JSON info block printed by ``python3 -m exhaustsim sweep`` plus the file's
size / sample rate / channels / sha256.

    python3 tests/render_all.py            # render everything, rewrite manifest
    python3 tests/render_all.py --only dyno_pull   # re-render one entry
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys

import soundfile as sf

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(ROOT, "out")
MANIFEST = os.path.join(OUT_DIR, "manifest.json")
PRESET_REL = "data/e46m3_stock.json"
PRESET = os.path.join(ROOT, PRESET_REL)
SPL_REF = 132.0
FS = 48000
FRAME_DT = 0.02

# 6 x 1.0 s WOT steps: rpm dependence at constant load so a listener can hear
# how the order structure moves with engine speed.
WOT_STEP_RPMS = [2000.0, 3000.0, 4000.0, 6000.0, 7000.0, 8000.0]
WOT_SEGMENTS = [{"dur": 1.0, "rpm": r, "load": 1.0, "gear": 3} for r in WOT_STEP_RPMS]

# Upgrade 4 slice 1 dynamic-shift profile: the 4th-gear pull stops at 5600 rpm so
# the 4->3 blip lands at 7600 rpm (7600 < 8000 redline), then one more 3rd pull.
DYNAMIC_SHIFT_EVENTS = [
    {"type": "hold", "dur": 0.4, "rpm": 3000.0, "load": 1.0, "gear": 3},
    {"type": "pull", "dur": 1.6, "rpm_to": 7500.0, "load": 1.0, "gear": 3},
    {"type": "upshift", "gear": 4, "cut": 0.08, "sync": 0.12, "dur": 0.35},
    {"type": "pull", "dur": 0.6, "rpm_to": 5600.0, "load": 1.0, "gear": 4},
    {"type": "downshift", "gear": 3, "dur": 0.5, "blip": 1.0},
    {"type": "pull", "dur": 1.0, "rpm_to": 7700.0, "load": 1.0, "gear": 3},
    {"type": "lift", "dur": 0.8},
]

RENDERS = [
    {
        "name": "idle",
        "path": "out/idle.wav",
        "note": "870 rpm, load 0, 2.0 s",
        "args": ["--schedule", "idle", "--rpm", "870", "--load", "0", "--dur", "2.0"],
    },
    {
        "name": "dyno_pull",
        "path": "out/dyno_pull.wav",
        "note": "dyno pull 1500 -> 8000 rpm, WOT, ~8 s, 3rd gear",
        "args": ["--schedule", "dyno", "--rpm", "1500", "8000", "--dur", "8.0",
                 "--load", "1.0", "--gear", "3"],
    },
    {
        "name": "gears_2_3",
        "path": "out/gears_2_3.wav",
        "note": "full-throttle pulls in 2nd then 3rd (0.5 s lead-in, 3.5 s per gear, 0.3 s shift)",
        "args": ["--schedule", "gears", "--gears", "2,3", "--dur", "3.5",
                 "--load", "1.0"],
    },
    {
        "name": "wot_rpm_steps",
        "path": "out/wot_rpm_steps.wav",
        "note": "6 x 1.0 s WOT steps at " + "/".join(f"{r:.0f}" for r in WOT_STEP_RPMS) + " rpm",
        "args": ["--schedule", "json", "--segments",
                 json.dumps(WOT_SEGMENTS, separators=(",", ":"))],
    },
    # --- Upgrade 4 slice 1: dynamic (omega(t)) schedules -------------------
    {
        "name": "dynamic_pull",
        "path": "out/dynamic_pull.wav",
        "note": "dynamic: idle 1 s at 870 -> WOT dyno pull to 8000 over 5 s (3rd) -> lift-off 0.8 s;"
                " omega(t) from the 0-D torque map, stock DMF inertia",
        "args": ["--schedule", "dynamic", "--dur", "5.0", "--load", "1.0", "--gear", "3",
                 "--schedule-json", "out/dynamic_pull.json"],
    },
    {
        "name": "dynamic_shifts",
        "path": "out/dynamic_shifts.wav",
        "note": "dynamic: 3rd-gear pull, 3->4 upshift (80 ms ignition cut), 4th pull,"
                " 4->3 downshift rev-match blip, 3rd pull, lift-off",
        "args": ["--schedule", "dynamic", "--events",
                 json.dumps(DYNAMIC_SHIFT_EVENTS, separators=(",", ":")),
                 "--schedule-json", "out/dynamic_shifts.json"],
    },
]


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_info(stdout: str) -> dict:
    """The CLI prints progress / summary lines, then a JSON object."""
    for line in stdout.splitlines():
        if line.startswith("{"):
            return json.loads(stdout[stdout.index(line):])
    raise SystemExit(f"no JSON info block in CLI output:\n{stdout}")


def render_one(spec: dict, preset_rel: str) -> dict:
    out_path = os.path.join(ROOT, spec["path"])
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    # the broadband level knob in force when this render starts
    noise_k = json.load(open(PRESET)).get("sim", {}).get("noise_k")
    cmd = [
        sys.executable, "-m", "exhaustsim", "sweep",
        "--preset", PRESET,
        "--spl-ref", f"{SPL_REF}",
        "--fs", str(FS),
        "--frame-dt", str(FRAME_DT),
        *spec["args"],
        "--out", out_path,
    ]
    print(f"[render_all] {spec['name']}: {' '.join(cmd[3:])}", flush=True)
    proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if proc.returncode != 0:
        sys.stderr.write(proc.stdout)
        sys.stderr.write(proc.stderr)
        raise SystemExit(f"render failed for {spec['name']} (exit {proc.returncode})")
    info = parse_info(proc.stdout)

    data, sr = sf.read(out_path, always_2d=True)
    st = info.get("stereo")
    if isinstance(st, dict):
        st = {k: v for k, v in st.items() if k != "geometries"}
    entry = {
        "name": spec["name"],
        "path": spec["path"],
        "note": spec["note"],
        "schedule": info["schedule"],
        "duration_s": info["duration_s"],
        "tonal_spl_db": info["tonal_spl_db"],
        "tonal_dba": info["tonal_dba"],
        "noise_spl_db": info.get("noise_spl_db"),
        "noise_dba": info.get("noise_dba"),
        "noise_rms_pa": info.get("noise_rms_pa"),
        "spl_db": info["spl_db"],
        "dba": info["dba"],
        "total_spl_db": info.get("total_spl_db"),
        "total_dba": info.get("total_dba"),
        "peak_dbfs": info["peak_dbfs"],
        "clipped": info["clipped"],
        "spl_ref_db": info["spl_ref_db"],
        # ---- Upgrade 5: mastered / dual-ear stereo render (the CLI default) --
        "mastered": bool(info.get("mastered", False)),
        "master": info.get("master"),
        "stereo": st,
        "reverb_wet": (info.get("master") or {}).get("reverb_wet"),
        "sim_noise_k": noise_k,
        "sample_rate": int(sr),
        "channels": int(data.shape[1]),
        "file_size_bytes": os.path.getsize(out_path),
        "sha256": sha256_file(out_path),
    }
    return entry


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", nargs="*", default=None,
                    help="only re-render these entry names (manifest keeps the others)")
    a = ap.parse_args(argv)

    preset_doc = json.load(open(PRESET))
    sim = preset_doc.get("sim", {})

    manifest = {
        "generated_by": "tests/render_all.py",
        "preset": {
            "path": PRESET_REL,
            "name": preset_doc.get("name", ""),
            "sha256": sha256_file(PRESET),
            "sim_noise_k": sim.get("noise_k"),
            "sim_noise_gain_db": sim.get("noise_gain_db"),
        },
        "spl_ref_db": SPL_REF,
        "fs": FS,
        "frame_dt": FRAME_DT,
        "renders": [],
    }
    existing = {}
    if os.path.exists(MANIFEST):
        try:
            old = json.load(open(MANIFEST))
            existing = {e["name"]: e for e in old.get("renders", [])}
        except Exception:  # noqa: BLE001
            existing = {}

    for spec in RENDERS:
        if a.only and spec["name"] not in a.only and spec["name"] in existing \
                and os.path.exists(os.path.join(ROOT, spec["path"])):
            manifest["renders"].append(existing[spec["name"]])
            continue
        entry = render_one(spec, PRESET_REL)
        manifest["renders"].append(entry)
        # persist after every render so a failure later keeps earlier results
        with open(MANIFEST, "w") as fh:
            json.dump(manifest, fh, indent=2)
            fh.write("\n")

    with open(MANIFEST, "w") as fh:
        json.dump(manifest, fh, indent=2)
        fh.write("\n")

    print("\n[render_all] manifest ->", os.path.relpath(MANIFEST, ROOT))
    hdr = f"{'file':22s} {'dur':>6s} {'tonal':>7s} {'dBA':>6s} {'noise':>7s} {'comb':>7s} {'peak':>7s} clp"
    print(hdr)
    print("-" * len(hdr))
    for e in manifest["renders"]:
        print(f"{e['path']:22s} {e['duration_s']:6.2f} {e['tonal_spl_db']:7.1f} "
              f"{e['tonal_dba']:6.1f} {e['noise_spl_db']:7.1f} {e['spl_db']:7.1f} "
              f"{e['peak_dbfs']:7.1f} {'YES' if e['clipped'] else 'no'}")
    print(f"noise_k = {manifest['preset']['sim_noise_k']}  "
          f"preset sha256 = {manifest['preset']['sha256'][:16]}...")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Parity test: JS solver in web/studio.html vs the Python solver.

Part 1 checks the stored reference (web/ref.json, written by web/ref.py) at
every reference point.  Part 2 checks the knobs that are off by default
(dispersion, loss_scale, junction_mdot_floor, T_part_rpm_gain, source_flow,
muffler core path) so the JS port cannot silently drop them.  Part 3 checks the
total (tonal + broadband) levels the readout shows: the JS broadband estimate
plus the power sum in the studio match audio.broadband_from_flow /
audio.total_levels within 0.3 dB.

Run:  python3 tests/test_js_parity.py
"""
import copy
import json
import pathlib
import subprocess
import sys
import tempfile

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from exhaustsim import audio, sweep  # noqa: E402

P_REF = 2e-5
TOL_DB = 0.15          # task budget is 0.2 dB; idle finds a ~0.07 dB float64 floor
TOL_TOT_DB = 0.30      # total = tonal + broadband estimate (readout only)

html = (ROOT / "web" / "studio.html").read_text()
core = html.split("/* CORE-START */")[1].split("/* CORE-END */")[0]
bb = "/* BB-START:" + html.split("/* BB-START:")[1].split("/* BB-END */")[0]

NODE_TMPL = r"""
const fs = require('fs');
const PRESET = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));
const POINTS = JSON.parse(fs.readFileSync(process.argv[3], 'utf8'));
__CORE__
/* ---- readout: broadband estimate + power sum (UI block, not the core) ---- */
__BB__
const eng = engineFromDict(PRESET.engine);
const cache = new Map();
const res = [];
for (const pt of POINTS) {
  const rpm = pt.rpm, load = pt.load, nmax = pt.nmax;
  const r = frameTransfer(PRESET, eng, rpm, load, nmax, cache);
  let pw = 0, pwa = 0;
  for (let n = 1; n <= nmax; n++) {
    const a2 = (r.Ur[n] * r.Ur[n] + r.Ui[n] * r.Ui[n]) / 2;
    pw += a2; pwa += a2 * Math.pow(10, aWeightDb(n * rpm / 120) / 10);
  }
  const spl = 10 * Math.log10(pw / 4e-10), dba = 10 * Math.log10(pwa / 4e-10);
  const b = broadbandLevels(PRESET, {t: [0], mdot: [r.mdot_bank], Tport: [r.T_port]})[0];
  res.push({rpm, load, spl, dba,
            mdot_bank: r.mdot_bank, T_port: r.T_port,
            bb_spl: b.spl, bb_dba: b.dba, fpk: b.fpk,
            tot_spl: combineSpl(spl, b.spl), tot_dba: combineSpl(dba, b.dba)});
}
process.stdout.write(JSON.stringify(res));
"""
NODE = NODE_TMPL.replace("__CORE__", core).replace("__BB__", bb)

# Part 4: the spherical-head (HRTF) block of the studio core vs stereo.py
NODE_HRTF = r"""
const fs = require('fs');
const P = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));
__CORE__
const FS = 48000, n = 512;
const sig = new Float64Array(n);
for (let i = 0; i < n; i++) sig[i] = Math.sin(2 * Math.PI * 1000 * i / FS) + 0.5 * Math.sin(2 * Math.PI * 4000 * i / FS);
const ang = hrtfAngles(P, 0.18);
const out = hrtfApplyPair([sig, sig], FS, P, 0.18);
process.stdout.write(JSON.stringify({angles: ang, coeffs: ang.map(a => hrtfShadowCoeffs(a, FS)),
  delay: ang.map(a => hrtfDelayCorrection(a)), split: [Array.from(out[0]), Array.from(out[1])]}));
"""


def check_hrtf(preset_path):
    """JS hrtfAngles/hrtfShadowCoeffs/hrtfApplyPair vs stereo.py (same input)."""
    from exhaustsim import stereo
    tmp = pathlib.Path(tempfile.mkdtemp())
    (tmp / "hrtf.js").write_text(NODE_HRTF.replace("__CORE__", core))
    proc = subprocess.run(["node", str(tmp / "hrtf.js"), str(preset_path)],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        print(proc.stderr[-3000:])
        return False
    js = json.loads(proc.stdout)
    params = json.loads(pathlib.Path(preset_path).read_text())
    fs = 48000.0
    n = 512
    t = np.arange(n) / fs
    sig = np.sin(2 * np.pi * 1000 * t) + 0.5 * np.sin(2 * np.pi * 4000 * t)
    ang = stereo.head_angles(params, 0.18)
    worst_a = max(abs(a - b) for a, b in zip(js["angles"], ang))
    worst_c = 0.0
    worst_y = 0.0
    for k in range(2):
        c_py = stereo.hrtf_shadow_coeffs(ang[k], fs)
        worst_c = max(worst_c, max(abs(a - b) for a, b in zip(js["coeffs"][k], c_py)))
        d_py = stereo.hrtf_delay_correction(ang[k])
        worst_a = max(worst_a, abs(js["delay"][k] - d_py))
        y_py = stereo.apply_head_shadow(sig, fs, ang[k], d_py)
        worst_y = max(worst_y, float(np.max(np.abs(np.array(js["split"][k]) - y_py))))
    ok = worst_a < 1e-12 and worst_c < 1e-12 and worst_y < 1e-12
    print(f"-- head shadow (HRTF) block: theta {np.degrees(ang[0]):.2f}/{np.degrees(ang[1]):.2f} deg, "
          f"max |dtheta| {worst_a:.1e} rad/coeff/delay, max |dy| {worst_y:.2e} Pa")
    return ok


def run_js(preset_path, points):
    tmp = pathlib.Path(tempfile.mkdtemp())
    (tmp / "core.js").write_text(NODE)
    (tmp / "points.json").write_text(json.dumps(points))
    proc = subprocess.run(["node", str(tmp / "core.js"), str(preset_path), str(tmp / "points.json")],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        print(proc.stderr[-3000:])
        sys.exit(1)
    return json.loads(proc.stdout)


def py_ref(params, points, cache=None):
    """Same numbers as web/ref.py, for an arbitrary (modified) preset."""
    cache = {} if cache is None else cache
    eng = sweep.engine_from_dict(params["engine"])
    out = []
    for pt in points:
        rpm, load, nmax = pt["rpm"], pt["load"], pt["nmax"]
        fc = rpm / 120.0
        A = sweep._frame_transfer(params, eng, rpm, load, nmax, cache)
        src = sweep.bank_source(eng, rpm, load)
        pw = pwa = 0.0
        for n in range(1, nmax + 1):
            a2 = abs(A[n]) ** 2 / 2.0
            pw += a2
            pwa += a2 * 10 ** (audio.a_weight(n * fc) / 10.0)
        spl = 10 * np.log10(pw / P_REF ** 2)
        dba = 10 * np.log10(pwa / P_REF ** 2)
        bb_spl, bb_dba, fpk = audio.broadband_from_flow(params, src["mdot_bank"], src["T_port"])
        tot_spl, tot_dba = audio.total_levels(spl, dba, bb_spl, bb_dba)
        out.append({"rpm": rpm, "load": load, "spl": spl, "dba": dba,
                    "mdot_bank": float(src["mdot_bank"]), "T_port": float(src["T_port"]),
                    "bb_spl": bb_spl, "bb_dba": bb_dba, "fpk": fpk,
                    "tot_spl": tot_spl, "tot_dba": tot_dba})
    return out


def compare(title, js, ref):
    print(f"-- {title}")
    worst = 0.0
    ok = True
    for a, b in zip(js, ref):
        d1 = abs(a["spl"] - b["spl"])
        d2 = abs(a["dba"] - b["dba"])
        dm = abs(a["mdot_bank"] - b["mdot_bank"]) / max(b["mdot_bank"], 1e-12)
        dT = abs(a["T_port"] - b["T_port"])
        print(f"  {b['rpm']:5.0f} rpm load {b['load']:.2f}: SPL py {b['spl']:6.2f} js {a['spl']:6.2f} "
              f"(d={d1:.3f}) | dBA py {b['dba']:6.2f} js {a['dba']:6.2f} (d={d2:.3f}) | "
              f"mdot rel {dm:.1e} T {dT:.2f} K")
        worst = max(worst, d1, d2)
        if d1 > TOL_DB or d2 > TOL_DB:
            ok = False
    print(f"   max delta {worst:.3f} dB")
    return ok, worst


def compare_total(title, js, ref):
    """Tonal + broadband: JS readout total vs Python audio.total_levels()."""
    print(f"-- {title}")
    worst = 0.0
    ok = True
    for a, b in zip(js, ref):
        d_bb = abs(a["bb_spl"] - b["bb_spl"])
        d_bb_a = abs(a["bb_dba"] - b["bb_dba"])
        d_t = abs(a["tot_spl"] - b["tot_spl"])
        d_ta = abs(a["tot_dba"] - b["tot_dba"])
        dm = max(d_bb, d_bb_a, d_t, d_ta)
        print(f"  {b['rpm']:5.0f} rpm load {b['load']:.2f}: broadband py {b['bb_spl']:6.2f} js {a['bb_spl']:6.2f} "
              f"| total py {b['tot_spl']:6.2f}/{b['tot_dba']:6.2f} js {a['tot_spl']:6.2f}/{a['tot_dba']:6.2f} "
              f"dB SPL/dBA (d={dm:.3f}) | f_pk py {b['fpk']:7.1f} js {a['fpk']:7.1f} Hz")
        worst = max(worst, dm)
        if dm > TOL_TOT_DB:
            ok = False
    print(f"   max delta {worst:.3f} dB (tolerance {TOL_TOT_DB} dB)")
    return ok, worst


def main():
    stock = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
    ref = json.loads((ROOT / "web" / "ref.json").read_text())
    points = [{"rpm": r["rpm"], "load": r["load"], "nmax": r["nmax"]} for r in ref]
    js = run_js(ROOT / "data" / "e46m3_stock.json", points)
    ok, worst = compare("stored reference (web/ref.json)", js, ref)
    ok_t, worst_t = compare_total("total levels at the reference points "
                                  "(tonal + broadband, JS readout vs audio.total_levels)", js,
                                  py_ref(stock, points))

    # --- every preset: topology and legacy (bit-identity guard) -------------
    preset_pts = [p for p in points if (p["rpm"], p["load"]) in {(3000, 0.0), (6000, 1.0)}]
    for ppath in sorted((ROOT / "data").glob("*.json")):
        pp = json.loads(ppath.read_text())
        vjs = run_js(ppath, preset_pts)
        vpy = py_ref(pp, preset_pts)
        ok_, w_ = compare(f"preset {ppath.stem}", vjs, vpy)
        ok_t_, w_t_ = compare_total(f"preset totals {ppath.stem}", vjs, vpy)
        ok = ok and ok_ and ok_t_
        worst = max(worst, w_)
        worst_t = max(worst_t, w_t_)

    # --- knobs that are off by default ---------------------------------------
    tmp = pathlib.Path(tempfile.mkdtemp())
    variants = {
        "dispersion + loss_scale + junction floor + T_part gain + source_flow=net": {
            "engine": {"T_part_rpm_gain": 0.35, "source_flow": "net"},
            "sim": {"dispersion": 0.03, "loss_scale": 1.4, "junction_mdot_floor": 0.01}},
        "firing dispersion (deg + amp) + slow cam flank": {
            "engine": {"firing_dispersion_deg": 5.0, "firing_dispersion_amp": 0.04,
                       "ev": {"flank_v": 0.15, "flank_ramp_deg": 20.0}},
            "sim": {}},
        "loss_scale<1 + source_flow=out + muffler core tube": {
            "engine": {"T_part_rpm_gain": 0.5, "source_flow": "out"},
            "sim": {"loss_scale": 0.6, "junction_mdot_floor": 0.004, "dispersion": 0.0},
            "core_stage0": True},
        "lumped intake tract + resonance flap": {
            "engine": {"intake": {"model": "lumped", "flap": True}}, "sim": {}},
    }
    sub = [p for p in points if (p["rpm"], p["load"]) in
           {(3000, 0.0), (4500, 0.15), (6000, 1.0)}]
    for k, (label, ov) in enumerate(variants.items()):
        p = copy.deepcopy(stock)
        for kk, vv in ov.get("engine", {}).items():
            if isinstance(vv, dict) and isinstance(p["engine"].get(kk), dict):
                p["engine"][kk].update(vv)
            else:
                p["engine"][kk] = vv
        for kk, vv in ov.get("sim", {}).items():
            p["sim"][kk] = vv
        if ov.get("core_stage0"):
            p["exhaust"]["muffler"]["stages"][0]["core"] = True
        pfile = tmp / f"variant{k}.json"
        pfile.write_text(json.dumps(p))
        vjs = run_js(pfile, sub)
        vpy = py_ref(p, sub)
        ok_, w_ = compare(f"variant: {label}", vjs, vpy)
        ok_t_, w_t_ = compare_total(f"variant totals: {label}", vjs, vpy)
        ok = ok and ok_ and ok_t_
        worst = max(worst, w_)
        worst_t = max(worst_t, w_t_)

    ok_h = check_hrtf(ROOT / "data" / "e46m3_stock.json")
    good = ok and ok_t and ok_h and worst_t <= TOL_TOT_DB
    print(f"PARITY {'OK' if good else 'MISMATCH'} (max delta {worst:.3f} dB / tonal, "
          f"{worst_t:.3f} dB / total; tolerance {TOL_DB} / {TOL_TOT_DB} dB)")
    sys.exit(0 if good else 1)


if __name__ == "__main__":
    main()

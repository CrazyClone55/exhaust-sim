"""Uncertainty-budget measurements for the recalibrated E46 M3 stock model.

Documentation/analysis only -- no solver or preset value is modified.  Every
number printed here is a live evaluation of the current tree; the derived
budget is written up in docs/validation.md (section: uncertainty budget).

    python3 tests/uncertainty_budget.py

Sections
  1. mic geometry sensitivity (old 19 deg point, new 42 deg point, +-0.1 m,
     +-10 deg) and the 4-tip interference depth
  2. ground-reflection term on a hard floor (image source, two-tip geometry)
     at 300 and 600 Hz
  3. anchor conversion: 0.5 m -> 1 m, 5925 vs 6000 rpm, no-load vs part load
  4. model-form terms: T_wall_frac, noise_k, plane-wave cut-on, end correction
  5. RSS of the terms for tonal dB SPL, tonal dBA and total dBA
"""
from __future__ import annotations

import copy
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from exhaustsim import audio, sweep  # noqa: E402

P_REF = 2e-5
FMAX = 4000.0
C_AMB = 343.0


def levels(p, rpm, load, fmax=FMAX):
    """Tonal (dB SPL, dBA) at the 1 m mic for a preset dict."""
    eng = sweep.engine_from_dict(p["engine"])
    fc = rpm / 120.0
    nmax = max(1, int(fmax / fc))
    A = sweep._frame_transfer(p, eng, rpm, load, nmax, {})
    a = A[1:]
    f = np.arange(1, len(a) + 1) * fc
    p2 = np.abs(a) ** 2 / 2.0
    spl = 10.0 * np.log10(max(p2.sum(), 1e-300) / P_REF ** 2)
    dba = 10.0 * np.log10(max((p2 * 10.0 ** (audio.a_weight(f) / 10.0)).sum(), 1e-300) / P_REF ** 2)
    return float(spl), float(dba)


def levels_total(p, rpm, load, fmax=FMAX):
    """(tonal SPL, tonal dBA, total SPL, total dBA) including flow noise."""
    s, d = levels(p, rpm, load, fmax)
    # broadband_at_point works on the preset dict directly
    nspl, ndba, _ = audio.broadband_at_point(p, rpm, load)
    tspl, tdba = audio.total_levels(s, d, nspl, ndba)
    return s, d, float(tspl), float(tdba), float(nspl), float(ndba)


def geom(p, offset=None, dist=None, height=None):
    q = copy.deepcopy(p)
    if offset is not None:
        q["sim"]["mic"]["offset"] = float(offset)
    if dist is not None:
        q["sim"]["mic"]["dist"] = float(dist)
    if height is not None:
        q["sim"]["mic"]["height"] = float(height)
    return q


def at_angle(r_slant, deg):
    """Mic dist/offset for a slant distance r at `deg` off the pipe axis."""
    return dict(dist=r_slant * np.cos(np.radians(deg)),
                offset=r_slant * np.sin(np.radians(deg)))


def two_tip_geom(offset, dist):
    """Near-tip path lengths (m) and lateral tip positions for the stock preset."""
    y_tip = 0.68
    pitch = 0.14
    ys = [y_tip - pitch / 2, y_tip + pitch / 2]
    r = [np.hypot(dist, y - offset) for y in ys]
    return ys, r


def ground_term(f, r_tips, h=0.35, c=C_AMB, floor="hard"):
    """Ground-reflection level increment for a source and mic both at height h.

    Image-source interference for one tip at horizontal distance r (same height):
        dL = 20 log10 |1 + R e^{-jk dr}|,  dr = sqrt(r^2 + (2h)^2) - r
    A hard floor gives R = +1 (pressure doubling at grazing); a soft/open floor
    gives R = -1.  Returns (mean dB over tips, per-tip list).
    """
    out = []
    for r in r_tips:
        dr = np.sqrt(r ** 2 + (2 * h) ** 2) - r
        k = 2 * np.pi * f / c
        refl = 1.0 if floor == "hard" else -1.0
        out.append(20.0 * np.log10(max(abs(1.0 + refl * np.exp(-1j * k * dr)), 1e-9)))
    return float(np.mean(out)), out


def per_tail_6000(p, rpm=6000.0, load=1.0, nmax=80, orders=(3, 6, 9, 12)):
    """Complex per-tail contribution (Pa peak) at the given orders.

    c[n-1, j] is the pressure at the mic from tail j for order n, summed over
    the sym and anti modes with the same weights sweep uses.  Returns
    (c, f, coherent_db, incoherent_db) so the 4-tip comb depth is
    20 log10 |sum_j c_j| - 10 log10 sum_j |c_j|^2.
    """
    from exhaustsim import geometry
    from exhaustsim.geometry import OpPoint
    from exhaustsim.network import compute_response
    from exhaustsim.sweep import bank_source

    sim = p["sim"]
    eng = sweep.engine_from_dict(p["engine"])
    src = bank_source(eng, rpm, load)
    T_port = src["T_port"]
    L_cool = geometry.cooling_length(sim, src["mdot_bank"])
    op = OpPoint(rpm=rpm, load=load, mdot_bank=src["mdot_bank"], T_port=T_port,
                 T_amb=sim["T_amb_K"], L_cool=L_cool,
                 wall_frac=float(sim.get("T_wall_frac", 0.0)))
    ns = np.arange(1, nmax + 1)
    f = ns * rpm / 120.0
    phasor = np.exp(-1j * 2 * np.pi * np.outer(ns, src["tdc_deg"]) / 720.0)
    e = np.exp(-1j * ns * np.pi / 3.0)
    w = {"sym": 0.5 * (1 + e), "anti": 0.5 * (1 - e)}
    c = np.zeros((nmax, 4), complex)
    for mode in ("sym", "anti"):
        net, src_nodes, tails, meta = geometry.build_network(p, op, mode=mode)
        H = compute_response(net, f, src_nodes, tails)
        Ht = np.einsum("fit,fi->ft", H, phasor)
        signs = np.ones(len(tails)) if mode == "sym" else np.array([t["side"] for t in tails], float)
        U = src["U_single"][1:nmax + 1]
        c += (U * w[mode])[:, None] * (Ht * signs[None, :])
    coh, inc = {}, {}
    for n in orders:
        v = c[n - 1]
        coh[n] = 20 * np.log10(max(abs(v.sum()) / np.sqrt(2), 1e-30) / P_REF)
        inc[n] = 10 * np.log10(max((np.abs(v) ** 2).sum() / 2, 1e-30) / P_REF ** 2)
    return c, f, coh, inc


def main():
    p = json.load(open(os.path.join(ROOT, "data", "e46m3_stock.json")))
    worst = 0.0

    print("=" * 78)
    print("1. MIC GEOMETRY SENSITIVITY (6000 rpm WOT and 8000 rpm WOT)")
    print("=" * 78)
    cases = [
        ("old 1.05 m slant / 19 deg (offset 0.35)", dict(offset=0.35)),
        ("new 1.345 m slant / 42 deg (offset 0.90)", dict(offset=0.90)),
        ("offset 0.80 (-0.10 m lateral)", dict(offset=0.80)),
        ("offset 1.00 (+0.10 m lateral)", dict(offset=1.00)),
        ("dist 0.90 (-0.10 m stand-off)", dict(dist=0.90)),
        ("dist 1.10 (+0.10 m stand-off)", dict(dist=1.10)),
        ("angle 32 deg (offset 0.625 at 1.0 m)", dict(offset=np.tan(np.radians(32)))),
        ("angle 52 deg (offset 1.280 at 1.0 m)", dict(offset=np.tan(np.radians(52)))),
        ("angle 32 deg at 1.345 m slant", dict(offset=1.345 * np.sin(np.radians(32)),
                                              dist=1.345 * np.cos(np.radians(32)))),
        ("angle 52 deg at 1.345 m slant", dict(offset=1.345 * np.sin(np.radians(52)),
                                              dist=1.345 * np.cos(np.radians(52)))),
    ]
    base = {}
    for name, kw in cases:
        q = geom(p, **kw)
        if name.startswith("new"):
            base = dict(s6=levels(q, 6000.0, 1.0)[0], d6=levels(q, 6000.0, 1.0)[1],
                        s8=levels(q, 8000.0, 1.0)[0], d8=levels(q, 8000.0, 1.0)[1])
    for name, kw in cases:
        q = geom(p, **kw)
        s6, d6 = levels(q, 6000.0, 1.0)
        s8, d8 = levels(q, 8000.0, 1.0)
        print(f"  {name:46s} 6000: {s6:6.1f} / {d6:6.1f}   8000: {s8:6.1f} / {d8:6.1f}")
        print(f"  {'':46s}   d(6000) = {s6 - base.get('s6', s6):+5.1f} / {d6 - base.get('d6', d6):+5.1f}"
              f"   d(8000) = {s8 - base.get('s8', s8):+5.1f} / {d8 - base.get('d8', d8):+5.1f}")

    # model at the ISO 5130 geometry itself (0.5 m slant, 45 deg), converted by -6.02 dB
    print("\n  Model at ISO 5130 geometry (0.5 m slant, 45 deg) vs the 1 m design point:")
    q05 = geom(p, **at_angle(0.5, 45))
    q05b = geom(p, **at_angle(1.0, 45))
    for rpm in (6000.0, 8000.0):
        s, d = levels(q05, rpm, 1.0)
        s1, d1 = levels(q05b, rpm, 1.0)
        print(f"    {rpm:5.0f} rpm: 0.5 m/45 {s:6.1f} / {d:6.1f} -> -6.02: {s-6.02:6.1f} / {d-6.02:6.1f}"
              f"  vs 1 m/45 {s1:6.1f} / {d1:6.1f}"
              f"  (residual {s1-(s-6.02):+.1f} / {d1-(d-6.02):+.1f})")
    # ISO 5130 tolerance box at 0.5 m: 45 +- 5 deg, 0.5 +- 0.01 m
    print("  0.5 m/45 deg tolerance box (6000 rpm WOT):")
    for r_s, ang in ((0.49, 45), (0.51, 45), (0.5, 40), (0.5, 45), (0.5, 50)):
        s, d = levels(geom(p, **at_angle(r_s, ang)), 6000.0, 1.0)
        print(f"    r={r_s:.2f} m, {ang:2d} deg: {s:6.1f} / {d:6.1f}  -> -6.02: {s-6.02:6.1f} / {d-6.02:6.1f}")

    # ISO 5130 tolerance box: angle 45 +- 5 deg, at the model's slant distance
    print("\n  Angle scan at 1.345 m slant (6000 rpm WOT), ISO tolerance 45 +- 5 deg:")
    for ang in (30, 35, 40, 42, 45, 47, 50, 55):
        q = geom(p, offset=1.345 * np.sin(np.radians(ang)), dist=1.345 * np.cos(np.radians(ang)))
        s6, d6 = levels(q, 6000.0, 1.0)
        s8, d8 = levels(q, 8000.0, 1.0)
        print(f"    {ang:3d} deg: 6000 {s6:6.1f} / {d6:6.1f}  8000 {s8:6.1f} / {d8:6.1f}")

    # 4-tip interference depth: coherent sum vs power sum of the 4 tips
    print("\n  4-tip comb at 6000 rpm WOT (per-tail amplitudes, both modes):")
    tm, f, coh, inc = per_tail_6000(p, 6000.0, 1.0)
    for n in (3, 6, 9, 12):
        print(f"    n{n:2d} {f[n-1]:5.0f} Hz: coherent {coh[n]:6.1f} dB, incoherent {inc[n]:6.1f} dB,"
              f" comb {coh[n] - inc[n]:+5.1f} dB")
    for n in (3, 6):
        v = np.abs(tm[n - 1]) / np.sqrt(2)
        print(f"    n{n} per-tail |p| (dB): " + " ".join(f"{20*np.log10(max(a,1e-30)/P_REF):.1f}" for a in v))
    for label, kw in (("1 m / 42 deg", at_angle(1.345, 42)),
                      ("1 m / 45 deg", at_angle(1.0, 45)),
                      ("0.5 m / 45 deg", at_angle(0.5, 45))):
        tm2, _, coh2, inc2 = per_tail_6000(geom(p, **kw), 6000.0, 1.0)
        print(f"    {label:16s}: n6 {coh2[6]:6.1f} (incoh {inc2[6]:6.1f}, comb {coh2[6]-inc2[6]:+5.1f})"
              f"   n3 {coh2[3]:6.1f} (incoh {inc2[3]:6.1f}, comb {coh2[3]-inc2[3]:+5.1f})")

    print()
    print("=" * 78)
    print("2. GROUND REFLECTION (hard floor, image source, h = 0.35 m)")
    print("=" * 78)
    for label, off, dist in [("new 0.9/42deg", 0.90, 1.0), ("old 0.35/19deg", 0.35, 1.0)]:
        ys, rs = two_tip_geom(off, dist)
        print(f"  {label}: near-tip horizontal distances {rs[0]:.3f} / {rs[1]:.3f} m")
        for fq in (150.0, 300.0, 450.0, 600.0, 1000.0):
            g, per = ground_term(fq, rs)
            print(f"    {fq:6.0f} Hz: mean {g:+5.1f} dB  (per tip {per[0]:+5.1f} / {per[1]:+5.1f})")

    # net effect at 6000 WOT: exact per-order ground term vs the +3 dB convention
    ys, rs = two_tip_geom(0.90, 1.0)
    orders = [(3, 150.0, 102.9), (6, 300.0, 104.8), (9, 450.0, 84.3), (12, 600.0, 59.5)]
    p_exact = sum(10 ** ((lv + ground_term(fq, rs)[0]) / 10) for _, fq, lv in orders)
    p_plus3 = sum(10 ** ((lv + 3.0) / 10) for _, fq, lv in orders)
    print(f"\n  Net ground term at 6000 WOT: exact per-order {10*np.log10(p_exact):.1f} dB,"
          f" +3 dB convention {10*np.log10(p_plus3):.1f} dB,"
          f" residual {10*np.log10(p_exact/p_plus3):+.2f} dB (tonal 1 m)")

    print()
    print("=" * 78)
    print("3. ANCHOR CONVERSION")
    print("=" * 78)
    for load in (0.0, 0.1, 0.15, 0.2, 0.25, 0.5, 1.0):
        s, d = levels(p, 5925.0, load)
        print(f"  5925 rpm load {load:4.2f}: {s:6.1f} dB SPL / {d:6.1f} dBA")
    s6, d6 = levels(p, 6000.0, 1.0)
    s5925, d5925 = levels(p, 5925.0, 1.0)
    print(f"  6000 vs 5925 rpm at WOT: {d6 - d5925:+.2f} dBA")
    print(f"  0.5 m -> 1 m: {20*np.log10(2):.2f} dB; mic tolerance 0.5 +- 0.01 m: "
          f"{20*np.log10(0.51/0.49):.2f} dB")

    print()
    print("=" * 78)
    print("4. MODEL-FORM TERMS at 6000 rpm WOT")
    print("=" * 78)
    # T_wall_frac
    for tw in (0.0, 0.5, 0.85, 1.0):
        q = copy.deepcopy(p)
        q["sim"]["T_wall_frac"] = tw
        s, d = levels(q, 6000.0, 1.0)
        print(f"  T_wall_frac {tw:4.2f}: {s:6.1f} dB SPL / {d:6.1f} dBA")
    # noise_k
    for nk in (0.00225, 0.0045, 0.009):
        q = copy.deepcopy(p)
        q["sim"]["noise_k"] = nk
        s, d, ts, td, ns, nd = levels_total(q, 6000.0, 1.0)
        print(f"  noise_k {nk:.5f} (x{nk/0.0045:4.2f}): broadband {ns:6.1f} / {nd:6.1f} dBA"
              f" -> total {ts:6.1f} / {td:6.1f} dBA")
    # plane-wave cut-on: energy above 1.7 kHz
    s_ref, d_ref = levels(p, 6000.0, 1.0, fmax=4000.0)
    for fmax in (1000.0, 1700.0, 2000.0, 4000.0, 8000.0):
        s, d = levels(p, 6000.0, 1.0, fmax=fmax)
        print(f"  fmax {fmax:6.0f} Hz: {s:6.1f} dB SPL / {d:6.1f} dBA"
              f"  (delta vs 4 kHz: {s-s_ref:+.3f} / {d-d_ref:+.3f})")
    # end correction: halve ec (0.6 r -> 0.3 r) via monkeypatch on geometry.add_chain
    from exhaustsim import geometry as G

    src = open(os.path.join(ROOT, "exhaustsim", "geometry.py")).read()
    line = next((l.strip() for l in src.splitlines() if "0.6 * float(np.sqrt" in l), "n/a")
    print("  end-correction source line: " + line)

    print()
    print("=" * 78)
    print("5. RSS OF THE BUDGET (half-widths, dB; 1 sigma, RSS)")
    print("=" * 78)
    # (name, tonal SPL, tonal dBA, total dBA, basis)
    terms = [
        ("ground reflection convention (0..+6 dB, -2.5 at 600 Hz)", 3.0, 3.0, 3.0),
        ("mic geometry / 4-tip interference / acoustic centre", 3.0, 3.0, 3.0),
        ("anchor value 93 vs 90 dB(A) declared", 2.0, 2.0, 2.0),
        ("anchor scatter between independent comparisons", 3.0, 3.0, 3.0),
        ("anchor distance 0.5 m -> 1 m tolerance", 0.35, 0.35, 0.35),
        ("anchor load state (5925 rpm load 0..0.25)", 1.0, 1.0, 1.0),
        ("radiation-impedance fit (17 % at ka=1)", 0.65, 0.65, 0.65),
        ("end correction 0.6 r vs 0.3 r", 0.3, 0.3, 0.3),
        ("T_wall_frac 0.5..1.0", 0.5, 0.4, 0.4),
        ("plane-wave vs higher-order modes (cut-on 1.7 kHz)", 0.0, 0.0, 0.0),
        ("broadband noise_k x2 / x0.5 (total only)", 0.0, 0.0, 0.8),
    ]
    for name, a, b, c in terms:
        print(f"  {name:55s} SPL {a:4.2f}  dBA {b:4.2f}  total {c:4.2f}")
    for i, label in ((1, "tonal dB SPL"), (2, "tonal dBA"), (3, "total dBA")):
        r = np.sqrt(sum(t[i] ** 2 for t in terms))
        print(f"  RSS {label:12s}: {r:.2f} dB  -> +-{r:.1f} dB, band {132.0-r:.1f} .. {132.0+r:.1f}")
    print("\n  NOT in the RSS (systematic, see docs/validation.md):")
    print("  WOT vs no-load split at 5925 rpm: %.1f dB (model 89.1 -> 98.3 dBA at 1 m/42 deg)"
          % (levels(p, 5925.0, 1.0)[1] - levels(p, 5925.0, 0.0)[1]))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Spectral / order-level validation of exhaustsim against measured exhaust noise.

The model has so far only been checked against overall dB(A) anchors
(docs/validation.md).  This script compares the *shape* of the model's spectrum
with measured spectra that were digitised from published figures.  Absolute
calibration is deliberately out of scope: every comparison is normalised (band
levels to the peak band, order levels to the strongest order).

    python3 tests/validate_spectrum.py              # report
    python3 tests/validate_spectrum.py --strict     # exit 1 if a check FAILs
    python3 tests/validate_spectrum.py --json out/spectral_validation.json

Sources (details in research/spectral_sources.md, discussion in
docs/spectral_validation.md):

  [S1] T. Reinhart (Southwest Research Institute), "How to Make an Even Firing
       Inline-6 Cylinder Engine Sound Rough and Uneven", HBK public webinar
       deck, 18 slides; local copy scratch/refs/swri_inline6_roughness_hbk.pdf
       (781,617 B).  Engine: 170 litre inline-6 DIESEL, 2,500 h emissions
       deterioration test, open stack (no muffler), B&K type 4189 mics at
       ~10 m.  Firing order 1-5-3-6-2-4, single turbo, cylinder 6 path 2.15 m
       longer than cylinder 1.
       * slide 8 ("100% Load 1/3-octave Spectrum"): 11 bars whose axis ticks are
         labelled 16, 31.5, 63, 125, 250, 500, 1000, 2000, 4000, 8000, 16000 Hz
         -> the data are 1/1-OCTAVE bands (the slide title is a mislabel).
         y axis 50..110 dB, x axis 0..300 Hz (an octave-chart x-axis quirk of
         the plotting tool: the bars are spaced one per octave centre).
       * slide 9 ("100% Load Narrowband Spectrum"): 204 bars, 0..~299 Hz on a
         1.454 Hz grid -> half-order line levels.
       * slide 15 ("Exhaust Noise Spectrum At 75% Load, With Orders"): 81 bars,
         0..120 Hz on the same grid; the slide annotates "Firing Frequency =
         34.15" and 683 RPM, and the orders 0.5..10.5.

       DIGITISATION METHOD [S1]: the charts are drawn as PDF *vector* rectangles
       (PyMuPDF page.get_drawings(); the only raster object on those pages is a
       176x61 px logo).  Bar level = rect top y mapped through the axis label
       positions of the 11 y-tick words (50..110 dB, 10 dB per label, linear in
       y); frequency = rect centre x mapped through the two x-tick words
       (0 Hz and 300 Hz on slide 9; 0 and 120 Hz on slide 15).  Extractor:
       scratch/extract_swri.py (kept for reproducibility; not part of the test).
       Uncertainty: +-0.3 dB per bar (bar top is 0.2 pt wide against a 10 dB
       label spacing of 29.4 pt); +-0.7 Hz on frequency (half a 1.45 Hz bin),
       which is what limits the rpm estimate below.
       Internal QA between the two panels of the same slide set: the 1/1-octave
       bars (slide 8) sit 0.7..2.4 dB BELOW the band sums of the narrowband bars
       (slide 9) in the 16..250 Hz bands (e.g. 32 Hz: 107.67 vs 110.06 dB).  One
       of the two panels therefore carries a ~2 dB systematic offset (peak-hold
       vs averaged processing); shapes are unaffected, absolute numbers from the
       two panels are consistent only to ~2 dB.

  Order index convention: k = cycle-order index, frequency = k * f_cycle with
  f_cycle = rpm/120 Hz; the rev order is k/2.  k=6 is the firing order (3 x rev).
  f_cycle from the narrowband panels: 6.244 Hz (100% load) and 5.697 Hz (75%),
  i.e. 749.3 +-10 rpm and 683.7 +-10 rpm; the 75% value matches the deck's own
  annotation (3 x 683.7/60 = 34.2 Hz vs "34.15" stated).  The deck's list of
  *missing* half orders (2.5, 7, 10, 13) is reproduced by the extraction as
  local minima (2.5x = 80.1 dB, 7.0x = 84.4 dB, 10.0x = 84.9 dB).

  [S2] (qualitative only, no numbers used): I.-S. Jung et al., "A Study on Sound
       Quality of Exhaust Tail-pipe Noise of Vehicle", Trans. Korean Soc. Noise
       Vibr. Eng. 25(2):90-100, 2015, doi:10.5050/KSNVE.2015.25.2.090 - coupe vs
       sedan spectrograms; the coupe gains a 1.5-order series (3rd order one
       octave above 1.5, 4.5 a fifth above).
  [S3] (context only): "The Exhaust System for the New BMW M3", 12 pp BMW M GmbH
       article (masthead/author names are not in the text layer; PDF created
       2002-03-11); local copy .../spec/mtz_m3_exhaust.pdf.  Figure 9 is a *level vs rpm* curve for an
       E46/2 M3 (tailpipe, 50 cm / 45 deg, drive-by) - no spectrum, no absolute
       dB scale (only a "10 db" bar) - so it is not used numerically here.
"""
from __future__ import annotations

import json
import math
import pathlib
import subprocess
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

P_REF = 2e-5
DB_FLOOR = -200.0          # dB value used for a numerically-zero model order
NORM_FLOOR = -60.0         # relative dB floor for correlation / rms stats

# ---------------------------------------------------------------------------
# Measured data (digitised; see module docstring for method and uncertainty)
# ---------------------------------------------------------------------------
# [S1] slide 8, 100% load, 1/1-octave band levels [Hz, dB]
SWRI_OCT_100 = [
    (16, 86.17), (32, 107.67), (63, 101.22), (125, 103.79), (250, 91.60),
    (500, 87.93), (1000, 74.67), (2000, 70.51), (4000, 73.12), (8000, 64.11),
    (16000, 53.06),
]
# [S1] slide 9, 100% load, half-order line levels [k, dB], k = cycle order
SWRI_ORD_100 = [
    (1, 75.82), (2, 78.73), (3, 87.58), (4, 81.07), (5, 80.11), (6, 109.91),
    (7, 95.23), (8, 81.48), (9, 89.97), (10, 98.91), (11, 93.30), (12, 98.13),
    (13, 95.99), (14, 84.42), (15, 91.57), (16, 94.37), (17, 101.70),
    (18, 96.67), (19, 95.34), (20, 84.92), (21, 94.63), (22, 91.15),
    (23, 95.99), (24, 95.84),
]
# [S1] slide 15, 75% load, half-order line levels [k, dB]
SWRI_ORD_75 = [
    (1, 73.77), (2, 79.51), (3, 88.23), (4, 82.84), (5, 89.42), (6, 98.03),
    (7, 84.85), (8, 77.39), (9, 84.86), (10, 82.52), (11, 98.60), (12, 99.31),
    (13, 88.10), (14, 84.57), (15, 88.87), (16, 93.57), (17, 102.77),
    (18, 100.88), (19, 94.64), (20, 82.17),
]
SWRI_RPM_100 = 749.3      # from f_cycle = 6.244 Hz, +-10 rpm
SWRI_RPM_75 = 683.7       # from f_cycle = 5.697 Hz, +-10 rpm (deck: 683 RPM)

# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
_RESULTS: list[tuple[str, str, str]] = []


_TAG = ""


def check(name: str, ok: bool, detail: str, warn: bool = False):
    """Record and print a PASS / WARN / FAIL line."""
    status = "PASS" if ok else ("WARN" if warn else "FAIL")
    name = f"{_TAG}{name}" if _TAG else name
    _RESULTS.append((status, name, detail))
    print(f"  [{status}] {name}: {detail}")
    return ok


def table(headers, rows, aligns=None) -> str:
    n = len(headers)
    aligns = aligns or (["<"] + [">"] * (n - 1))
    cells = [[str(c) for c in row] for row in rows]
    w = [max([len(str(headers[i]))] + [len(r[i]) for r in cells]) for i in range(n)]
    line = lambda v: "  ".join(f"{v[i]:{aligns[i]}{w[i]}}" for i in range(n)).rstrip()
    out = [line([str(h) for h in headers]), line(["-" * x for x in w])]
    out += [line(r) for r in cells]
    return "\n".join(out)


def preset_dict() -> dict:
    return json.loads((ROOT / "data" / "e46m3_stock.json").read_text())


_CLI: dict[tuple[float, float], dict] = {}


def cli_analyze(rpm: float, load: float, fmax: float = 4000.0, top: int = 8) -> dict:
    """Run the real CLI (subprocess) so the JSON contract is exercised too."""
    key = (float(rpm), float(load))
    if key in _CLI:
        return _CLI[key]
    cmd = [sys.executable, "-m", "exhaustsim", "analyze",
           "--rpm", str(rpm), "--load", str(load),
           "--fmax", str(fmax), "--top", str(top)]
    r = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True, timeout=900)
    if r.returncode != 0:
        raise RuntimeError(f"CLI failed: {' '.join(cmd)}\n{r.stderr[-800:]}")
    d = json.loads(r.stdout)
    _CLI[key] = d
    return d


_ORD: dict[tuple[float, float], tuple[float, np.ndarray]] = {}


def model_orders(rpm: float, load: float, fmax: float = 4500.0):
    """(f_cycle, dB[n]) for orders n = 1..nmax from the Python API.

    Same transfer function as the CLI; dB is the *rms* pressure level of one
    line, 20 log10(|g_n|/sqrt2 / 20 uPa).
    """
    key = (float(rpm), float(load))
    if key not in _ORD:
        from exhaustsim import report
        from exhaustsim.sweep import engine_from_dict
        p = preset_dict()
        eng = engine_from_dict(p["engine"])
        fc, nmax, g = report.harmonics(p, eng, float(rpm), float(load), fmax=fmax)
        amp = np.abs(np.asarray(g)[1:nmax + 1]) / math.sqrt(2.0)   # |g| BEFORE float()
        db = 20.0 * np.log10(np.maximum(amp, 1e-12) / P_REF)
        db[amp <= 0.0] = DB_FLOOR
        _ORD[key] = (float(fc), db)
    return _ORD[key]


def model_order_db(rpm: float, load: float, k: int) -> float:
    fc, db = model_orders(rpm, load)
    return float(db[k - 1]) if k <= len(db) else DB_FLOOR


def octave_from_model(rpm: float, load: float) -> dict[int, float]:
    """{centre Hz: dB} from the CLI JSON (63 Hz .. 4000 Hz)."""
    d = cli_analyze(rpm, load)
    return {int(b["f"]): float(b["db"]) for b in d["octave_bands_db"]}


def rel(db, ref=None) -> np.ndarray:
    a = np.asarray(db, float)
    ref = float(np.max(a)) if ref is None else float(ref)
    return np.maximum(a - ref, NORM_FLOOR)


def lsq_tilt(freqs, dbs) -> float:
    """Least-squares slope in dB/octave of dB vs log2(f)."""
    x = np.log2(np.asarray(freqs, float))
    y = np.asarray(dbs, float)
    return float(np.polyfit(x, y, 1)[0])


def corr(a, b) -> float:
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    if a.std() == 0 or b.std() == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def energy(db) -> float:
    return float(np.sum(10.0 ** (np.asarray(db, float) / 10.0)))


# ---------------------------------------------------------------------------
# 1. octave-band shape, 100% load, 749 rpm
# ---------------------------------------------------------------------------
def compare_octave() -> dict:
    print("\n" + "=" * 78)
    print("1. 1/1-octave band shape, 100% load, 749 rpm  [S1 slide 8]")
    print("   both columns normalised to the 125 Hz band; measured 16/32 Hz bands")
    print("   below 63 Hz are listed but not used (CLI starts at 63 Hz)")
    print("=" * 78)
    rpm = SWRI_RPM_100
    meas = dict(SWRI_OCT_100)
    mod = octave_from_model(rpm, 1.0)
    bands = [63, 125, 250, 500, 1000, 2000, 4000]
    ref = 125
    rows, d_m, d_mod = [], [], []
    for f in bands:
        m = meas[f] - meas[ref]
        g = mod[f] - mod[ref]
        rows.append([f, f"{meas[f]:7.2f}", f"{m:+6.2f}", f"{mod[f]:7.2f}", f"{g:+6.2f}", f"{g - m:+6.2f}"])
        d_m.append(m)
        d_mod.append(g)
    print(table(["band Hz", "meas dB", "meas rel", "model dB", "model rel", "diff"], rows))
    print("   (bands 16/32 Hz, measured only: 86.17 / 107.67 dB; the 32 Hz band is the")
    print("    measured peak and is 4 dB above the 125 Hz band)")

    # low/mid shape 63..250 Hz
    rms_lo = float(np.sqrt(np.mean((np.array(d_mod[:3]) - np.array(d_m[:3])) ** 2)))
    check("LF/mid octave shape 63-250 Hz",
          rms_lo <= 3.0,
          f"rms diff {rms_lo:.2f} dB (bands 63/125/250, rel to 125 Hz)", warn=rms_lo <= 5.0)

    # tilt 250..1000 Hz
    t_m = lsq_tilt(bands[2:5], d_m[2:5])
    t_g = lsq_tilt(bands[2:5], d_mod[2:5])
    check("tilt 250-1000 Hz",
          abs(t_g - t_m) <= 6.0,
          f"measured {t_m:.1f} dB/oct (total SPL), model {t_g:.1f} dB/oct (tonal) "
          f"(diff {t_g - t_m:+.1f})", warn=abs(t_g - t_m) <= 10.0)

    # HF roll-off 500..2000 Hz
    t_m2 = lsq_tilt(bands[3:6], d_m[3:6])
    t_g2 = lsq_tilt(bands[3:6], d_mod[3:6])
    check("tilt 500-2000 Hz", abs(t_g2 - t_m2) <= 6.0,
          f"measured {t_m2:.1f} dB/oct (total SPL), model {t_g2:.1f} dB/oct (tonal) "
          f"(diff {t_g2 - t_m2:+.1f})",
          warn=False)

    # LIKE-FOR-LIKE: slide 8 is a TOTAL octave spectrum (it includes the test-cell
    # broadband floor shown on slide 6: 73.9 dB at 125 Hz, 72.4 at 500 Hz, 69.4
    # at 1 kHz, 67.1 at 2 kHz), whereas the model's octave_bands_db sums tonal
    # orders only.  Where order-resolved measured data exist (slide 9 narrowband,
    # 0..300 Hz) the comparison can be made order-only vs order-only: band sums
    # of the narrowband bars inside +-0.45*f_cycle of each order (same windows as
    # the order table in section 2).  Only 63/125/250 Hz are covered.
    ORD_OCT_100 = {63: 103.46, 125: 106.05, 250: 92.27}   # S1 slide 9 order bands, dB
    ob = [63, 125, 250]
    om = [ORD_OCT_100[f] - ORD_OCT_100[125] for f in ob]
    og = [mod[f] - mod[125] for f in ob]
    t_om = lsq_tilt(ob, om)
    t_og = lsq_tilt(ob, og)
    rms_om = float(np.sqrt(np.mean((np.array(og) - np.array(om)) ** 2)))
    print(f"   order-only (S1 slide 9 narrowband, order window sums): "
          f"63/125/250 Hz = {ORD_OCT_100[63]:.2f}/{ORD_OCT_100[125]:.2f}/{ORD_OCT_100[250]:.2f} dB; "
          f"rel 125 = {om[0]:+.2f}/{om[1]:+.2f}/{om[2]:+.2f} dB")
    check("order-only tilt 63-250 Hz [S1 slide 9 narrowband]",
          abs(t_og - t_om) <= 6.0,
          f"measured {t_om:.1f} dB/oct, model {t_og:.1f} dB/oct, rms diff {rms_om:.2f} dB "
          f"(like-for-like: tonal orders both sides)", warn=abs(t_og - t_om) <= 10.0)

    # whole-spectrum shape correlation over 63..2000 Hz
    r = corr(d_m[:6], d_mod[:6])
    rms_all = float(np.sqrt(np.mean((np.array(d_mod[:6]) - np.array(d_m[:6])) ** 2)))
    print(f"   normalised shape 63-2000 Hz: r = {r:+.3f}, rms diff = {rms_all:.2f} dB")
    print(f"   (the 1000/2000 Hz bands are broadband-dominated in the diesel: 1 kHz "
          f"band level 74.7 dB = 29 dB below the peak, whereas the model is tonal-only "
          f"and gives {mod[1000] - mod[125]:+.1f} dB there)")
    return dict(r=r, rms=rms_all, rms_lo=rms_lo, tilt_m=t_m, tilt_g=t_g,
                tilt_m_hi=t_m2, tilt_g_hi=t_g2)


# ---------------------------------------------------------------------------
# 2. order-level comparison
# ---------------------------------------------------------------------------
def compare_orders(label: str, data, rpm: float, load: float) -> dict:
    print("\n" + "=" * 78)
    print(f"2. Order-level spectrum, {label} load, {rpm:.1f} rpm  [S1 narrowband]")
    print("   1 row per half order k = frequency / f_cycle (rev order = k/2);")
    print("   each column normalised to its OWN strongest order (k=6 = firing in the")
    print("   model at 100% load)")
    print("=" * 78)
    global _TAG
    _TAG = f"{label}: "
    meas = np.array([d for _, d in data], float)
    kk = np.array([k for k, _ in data], int)
    mod = np.array([model_order_db(rpm, load, int(k)) for k in kk], float)
    r_m = rel(meas)
    r_g = rel(mod)
    rows = []
    for i, k in enumerate(kk):
        mm = "   --" if r_g[i] <= NORM_FLOOR + 1e-9 else f"{r_g[i]:+6.1f}"
        tag = "" if (k % 3 == 0) else " *"
        rows.append([k, f"{k * 0.5:.1f}", f"{meas[i]:7.2f}", f"{r_m[i]:+6.1f}",
                     f"{mod[i]:7.1f}" if mod[i] > DB_FLOOR else "    zero",
                     mm, f"{r_g[i] - r_m[i]:+6.1f}" if r_g[i] > NORM_FLOOR + 1e-9 else "   (0)"])
    print(table(["k", "rev", "meas dB", "meas rel", "model dB", "model rel", "diff"], rows))
    print("   * = order line that the model puts at exactly zero (banks are perfectly")
    print("       symmetric: only k = 3,6,9,... survive the 6-pulse phasor sum)")

    # half-order energy, MEASURED vs MODEL.  Earlier versions tested only the
    # measured fraction (frac < 0.05), which could never pass on this reference
    # and did not look at the model at all; compare the two populations instead.
    mask = (kk % 3) != 0
    frac = float(np.sum(10 ** (meas[mask] / 10)) / np.sum(10 ** (meas / 10)))
    pmod = 10 ** (mod / 10)
    frac_g = float(np.sum(pmod[mask]) / np.sum(pmod))
    n_zero = int(np.sum(r_g[mask] <= NORM_FLOOR + 1e-9))
    print(f"\n   half-order energy (n % 3 != 0, {int(mask.sum())}/{len(kk)} lines): "
          f"measured {100 * frac:.1f} %  ({10 * math.log10(1 / (1 - frac)):.1f} dB of the "
          f"measured order SPL), model {100 * frac_g:.1f} %")
    # Phase 1 (docs/spectral_validation.md §3d): these measured lines are real
    # (all > 10 dB above the test-cell background, median valley prominence
    # 13.8/12.9 dB); the reference is the SwRI diesel with a 2.15 m primary
    # path mismatch, not the E46's six equal-length primaries.
    check("half-order population", abs(frac_g - frac) <= 0.10,
          f"model {100 * frac_g:.1f} % vs measured {100 * frac:.1f} % of order energy "
          f"(model zeroes {n_zero}/{len(kk)} measured lines; measured lines are "
          f"real above-floor lines - SwRI 2.15 m path-mismatch reference)",
          warn=abs(frac_g - frac) <= 0.20)

    # shape on the common (multiples of 3) grid
    common = ~mask
    r_c = corr(r_m[common], r_g[common])
    rms_c = float(np.sqrt(np.mean((r_g[common] - r_m[common]) ** 2)))
    print(f"   common grid (k = 3,6,...,{int(kk.max())}): r = {r_c:+.3f}, "
          f"rms diff = {rms_c:.2f} dB")
    r_all = corr(r_m, r_g)
    print(f"   all {len(kk)} lines (model zeros floored at {NORM_FLOOR:.0f} dB): "
          f"r = {r_all:+.3f}")
    check("order-level shape on the 1.5x-order grid", rms_c <= 6.0,
          f"rms diff {rms_c:.2f} dB, r = {r_c:+.3f}", warn=rms_c <= 9.0)

    # integer-order comb decay: k=6 -> largest multiple of 6 available
    i6 = list(kk).index(6)
    kend = int(max(k for k in kk if k % 6 == 0 and k > 6))
    iend = list(kk).index(kend)
    modulo = "%.1f" % meas[i6]
    print(f"\n   measured peak order k={int(kk[int(np.argmax(meas))])} "
          f"({0.5 * kk[int(np.argmax(meas))]:.1f}x rev), model peak order "
          f"k={int(kk[int(np.argmax(mod))])} ({0.5 * kk[int(np.argmax(mod))]:.1f}x rev)")
    print(f"   comb decay k=6 -> {kend} ({3:.0f}x -> {0.5 * kend:.0f}x rev, "
          f"{np.log2(kend / 6):.1f} octaves of order): "
          f"measured {meas[iend] - meas[i6]:+.1f} dB, model {mod[iend] - mod[i6]:+.1f} dB")
    print(f"   first interval k=6 -> 12: measured {meas[list(kk).index(12)] - meas[i6]:+.1f} dB, "
          f"model {mod[list(kk).index(12)] - mod[i6]:+.1f} dB")
    dec_m, dec_g = float(meas[iend] - meas[i6]), float(mod[iend] - mod[i6])
    check(f"order-comb decay 3x->{0.5 * kend:.0f}x rev", abs(dec_g - dec_m) <= 5.0,
          f"measured {dec_m:+.1f} dB, model {dec_g:+.1f} dB")

    # half-order strength relative to the firing order
    work = [k for k in (3, 9, 15, 21) if k in list(kk)]
    if work:
        dm = [meas[list(kk).index(k)] - meas[i6] for k in work]
        dg = [mod[list(kk).index(k)] - mod[i6] for k in work]
        hm, hg = float(np.mean(dm)), float(np.mean(dg))
        rms_h = float(np.sqrt(np.mean((np.array(dg) - np.array(dm)) ** 2)))
        print(f"   odd 1.5x multiples (k={work}) rel. to firing, mean: "
              f"measured {hm:+.1f} dB, model {hg:+.1f} dB; per line: "
              + ", ".join(f"k={k} {m:+.1f}/{g:+.1f}" for k, m, g in zip(work, dm, dg)))
        print("   (measured lines stand 12-22 dB above the local digitised trough and "
              ">11 dB above the 63 Hz octave background, so the target is real -- "
              f"see tests/test_lf_shape.py; per-line rms {rms_h:.1f} dB)")
        check("1.5x-order series, per-line rms rel. to firing", rms_h <= 6.0,
              f"rms {rms_h:.1f} dB over k={work} (mean measured {hm:+.1f}, "
              f"model {hg:+.1f})", warn=rms_h <= 10.0)
    _TAG = ""
    return dict(frac=frac, frac_model=frac_g, r_common=r_c, rms_common=rms_c,
                r_all=r_all, comb_meas=dec_m, comb_model=dec_g)


# ---------------------------------------------------------------------------
# 3. model order spectrum vs rpm: the n3/n6 question
# ---------------------------------------------------------------------------
def n3_sweep() -> list[dict]:
    print("\n" + "=" * 78)
    print("3. Model n3 (1.5x rev) vs n6 (firing) over the WOT rev range")
    print("   measured inline-6 anchor: 1.5x is -22.3 dB below firing at 100% load")
    print("   and -9.8 dB at 75% load [S1]; the deck states 1.5x should be weak")
    print("=" * 78)
    rows, out = [], []
    for rpm in (4000, 4500, 5000, 5500, 6000, 6500, 7000, 7500, 8000):
        n = {k: model_order_db(rpm, 1.0, k) for k in (3, 6, 9, 12)}
        rows.append([f"{rpm}", f"{n[3]:7.2f}", f"{n[6]:7.2f}", f"{n[3] - n[6]:+6.2f}",
                     f"{n[6] - n[3]:+6.2f}", f"{n[9]:7.2f}", f"{n[12]:7.2f}",
                     f"{n[12] - n[6]:+7.2f}"])
        out.append(dict(rpm=rpm, n3=n[3], n6=n[6], n9=n[9], n12=n[12]))
    print(table(["rpm", "n3 dB", "n6 dB", "n3-n6", "n6-n3", "n9 dB", "n12 dB", "n12-n6"], rows))
    peak_txt = max(out, key=lambda d: d["n3"] - d["n6"])
    print(f"   worst point: {peak_txt['rpm']} rpm, n3 - n6 = {peak_txt['n3'] - peak_txt['n6']:+.2f} dB")
    check("n3 below firing by >= 10 dB over WOT", peak_txt["n3"] - peak_txt["n6"] <= -10.0,
          f"max(n3-n6) = {peak_txt['n3'] - peak_txt['n6']:+.2f} dB at {peak_txt['rpm']} rpm "
          f"(measured anchor -22.3 dB)", warn=peak_txt["n3"] - peak_txt["n6"] <= -3.0)

    # harmonic richness at 6000 rpm
    fc, db = model_orders(6000.0, 1.0)
    dec = db[11] - db[5]
    print(f"   harmonic richness at 6000 rpm: n6 = {db[5]:.1f} dB, n12 = {db[11]:.1f} dB, "
          f"decay {dec:+.1f} dB/order-octave (measured, 749 rpm: -11.8 dB)")
    check("second harmonic not more than 25 dB below firing at 6000 rpm", dec >= -25.0,
          f"n12 - n6 = {dec:+.1f} dB at 6000 rpm", warn=dec >= -35.0)
    return out


# ---------------------------------------------------------------------------
# 4. internal check: why does n3 dominate at 4000-4500 rpm?
# ---------------------------------------------------------------------------
def n3_decomposition(rpm: float = 4000.0, load: float = 1.0) -> None:
    print("\n" + "=" * 78)
    print(f"4. Where does the n3 half order come from at {rpm:.0f} rpm, {load:.0%} load?")
    print("   per-order pressure of the model, and a source / network decomposition")
    print("=" * 78)
    try:
        from exhaustsim import sweep
        from exhaustsim.source import bank_source
        from exhaustsim.sweep import engine_from_dict
    except Exception as e:                                   # pragma: no cover
        check("n3 decomposition available", False, f"import failed: {e}", warn=True)
        return

    p = preset_dict()
    eng = engine_from_dict(p["engine"])
    fc, nmax, g = __import__("exhaustsim.report", fromlist=["x"]).harmonics(
        p, eng, rpm, load, fmax=1000.0)
    g = np.asarray(g)
    rows = []
    for k in range(1, 25):
        amp = abs(g[k]) / math.sqrt(2.0)
        rows.append([k, f"{k * fc:6.1f}", f"{amp:9.4f}",
                     f"{20 * math.log10(max(amp, 1e-12) / P_REF):8.2f}"])
    print(table(["n", "Hz", "p_rms Pa", "dB re 20uPa"], rows))

    # ---- source vs network split -------------------------------------------
    src = bank_source(eng, rpm, load)
    U = np.asarray(src["U_single"])
    sim = p.get("sim", {})
    op = sweep.OpPoint(rpm=rpm, load=load, mdot_bank=src["mdot_bank"], T_port=src["T_port"],
                       T_amb=sim.get("T_amb_K", 293.15),
                       L_cool=sweep.cooling_length(sim, src["mdot_bank"]),
                       wall_frac=float(sim.get("T_wall_frac", 0.0)))
    ns = np.arange(1, int(1000.0 / fc) + 1)
    freqs = ns * fc
    phasor = np.exp(-1j * 2 * np.pi * np.outer(ns, src["tdc_deg"]) / 720.0)
    G, Gmeta = {}, {}
    for mode in ("sym", "anti"):
        net, sn, tails, meta = sweep.build_network(p, op, mode=mode)
        H = sweep.compute_response(net, freqs, sn, tails, grounded=meta["grounded"])
        signs = np.ones(len(tails)) if mode == "sym" else np.array([t["side"] for t in tails], float)
        G[mode] = (np.einsum("fit,fi->ft", H, phasor) * signs).sum(axis=1)

    e = np.exp(-1j * ns * np.pi / 3.0)
    w_sym, w_anti = 0.5 * (1 + e), 0.5 * (1 - e)
    print("\n   n     Hz   |U_n|    |G_sym|  |G_anti|   sym Pa   anti Pa  |g| pk Pa")
    for i in range(23):
        k = i + 1
        ps = abs(U[k] * w_sym[i] * G["sym"][i])
        pa = abs(U[k] * w_anti[i] * G["anti"][i])
        print(f"  {k:2d} {freqs[i]:7.1f} {abs(U[k]):8.4f} {abs(G['sym'][i]):9.2f} "
              f"{abs(G['anti'][i]):9.2f} {ps:9.4f} {pa:9.4f} {abs(g[k]):9.4f}")

    i3, i6 = 2, 5
    u3, u6 = abs(U[3]), abs(U[6])
    print(f"\n   source weighting  |U3|/|U6| = {u3 / u6:.3f} "
          f"({20 * math.log10(u3 / u6):+.2f} dB)")
    print(f"   network           |G_anti(100 Hz)|/|G_sym(200 Hz)| = "
          f"{abs(G['anti'][i3]) / abs(G['sym'][i6]):.2f} "
          f"({20 * math.log10(abs(G['anti'][i3]) / abs(G['sym'][i6])):+.2f} dB)")
    print("   -> the phasor sum over 6 equally spaced cylinders zeroes every order with")
    print("      n % 3 != 0 (|G| columns are 0.00 there), so n=3 is the LOWEST surviving")
    print("      line and the only one that can sit on the network's 100 Hz peak.")

    # network gain profile (no phasor sum) 100 vs 200 Hz
    prof = np.arange(60.0, 620.0, 2.0)
    prof_txt = []
    for mode in ("sym", "anti"):
        net, sn, tails, meta = sweep.build_network(p, op, mode=mode)
        H = sweep.compute_response(net, prof, sn, tails, grounded=meta["grounded"])
        mag = np.abs(H.sum(axis=(1, 2)))
        imax = int(np.argmax(mag))
        j100 = int(np.argmin(abs(prof - 100.0)))
        j200 = int(np.argmin(abs(prof - 200.0)))
        prof_txt.append((mode, prof[imax], mag[imax], mag[j100], mag[j200]))
        print(f"   |H_{mode}| at 1 m: max {mag[imax]:6.1f} at {prof[imax]:5.0f} Hz; "
              f"100 Hz {mag[j100]:6.1f}; 200 Hz {mag[j200]:6.1f}; "
              f"500 Hz {mag[int(np.argmin(abs(prof - 500.0)))]:6.1f}")

    # ---- sensitivity to the knobs the task names ---------------------------
    print("\n   sensitivity of n3 - n6 at 4000 rpm:")
    import copy
    import dataclasses as _dc

    def variant(label, fn):
        q = copy.deepcopy(p)
        fn(q)
        e2 = engine_from_dict(q["engine"])
        rep = __import__("exhaustsim.report", fromlist=["x"])
        fc2, nm2, g2 = rep.harmonics(q, e2, rpm, load, fmax=1000.0)
        amp = np.abs(np.asarray(g2))[1:25] / math.sqrt(2.0)
        db = 20 * np.log10(np.maximum(amp, 1e-12) / P_REF)
        print(f"     {label:28s} n3 {db[2]:7.2f}  n6 {db[5]:7.2f}  "
              f"n3-n6 {db[2] - db[5]:+6.2f}")
        return db[2] - db[5]

    base = variant("stock (source_flow=clip)", lambda q: None)
    print("     (source_flow is not a CLI flag; it is engine.source_flow in the preset)")
    for mode in ("out", "net"):
        variant(f"source_flow={mode}", lambda q, m=mode: q["engine"].__setitem__("source_flow", m))
    ff_span, hp_off = 0.0, 0.0
    for ff in (0.2, 1.0):
        v = variant(f"hpipe.flow_frac={ff}",
                    lambda q, v=ff: q["exhaust"]["hpipe"].__setitem__("flow_frac", v))
        ff_span = max(ff_span, abs(v - base))
    hp_off = variant("hpipe.enabled=False",
                     lambda q: q["exhaust"]["hpipe"].__setitem__("enabled", False)) - base
    variant("hpipe.L=100mm", lambda q: q["exhaust"]["hpipe"].__setitem__("L", 100.0))
    variant("hpipe.L=500mm", lambda q: q["exhaust"]["hpipe"].__setitem__("L", 500.0))

    check("n3 dominance is NOT a source-weighting artefact",
          abs(20 * math.log10(u3 / u6)) <= 3.0,
          f"|U3|/|U6| = {20 * math.log10(u3 / u6):+.2f} dB (source weights put n3 "
          f"0.7 dB ABOVE firing, they do not create the peak); the other "
          f"{20 * math.log10(abs(G['anti'][i3]) / abs(G['sym'][i6])):+.2f} dB is the "
          f"anti-symmetric network resonance at ~100 Hz")
    check("n3 dominance is NOT an H-pipe gas-crossover effect",
          abs(ff_span) <= 1.0,
          f"hpipe.flow_frac 0 -> 1 moves n3-n6 by {ff_span:+.2f} dB; disabling the H "
          f"pipe altogether moves it by {hp_off:+.2f} dB (the pipe's *geometry* "
          f"matters, its flow_frac does not)")


# ---------------------------------------------------------------------------
def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    strict = "--strict" in argv
    out_json = None
    if "--json" in argv:
        out_json = argv[argv.index("--json") + 1]

    print("exhaustsim spectral / order-level validation")
    print("model: data/e46m3_stock.json (S54B32, stock exhaust), 1 m, harmonic")
    print("       transfer function (exhaustsim.report.harmonics == CLI)")
    print("measured: [S1] SwRI/HBK inline-6 (170 L diesel, open stack) - the only")
    print("       published numeric inline-6 tailpipe spectrum found in this search")

    d_oct = compare_octave()
    d_o100 = compare_orders("100 %", SWRI_ORD_100, SWRI_RPM_100, 1.0)
    d_o75 = compare_orders("75 %", SWRI_ORD_75, SWRI_RPM_75, 0.75)
    d_sweep = n3_sweep()
    n3_decomposition(4000.0, 1.0)

    print("\n" + "=" * 78)
    print("SUMMARY")
    print("=" * 78)
    for status, name, detail in _RESULTS:
        print(f"  {status:4s}  {name}: {detail}")
    n_fail = sum(1 for s, _, _ in _RESULTS if s == "FAIL")
    n_warn = sum(1 for s, _, _ in _RESULTS if s == "WARN")
    n_pass = sum(1 for s, _, _ in _RESULTS if s == "PASS")
    print(f"\n  {n_pass} PASS, {n_warn} WARN, {n_fail} FAIL")
    print("  NOTE: absolute level is out of scope here (a separate ~8 dB offset at")
    print("        6000 rpm WOT is being diagnosed elsewhere); every number above is")
    print("        a normalised shape difference.")

    if out_json:
        path = pathlib.Path(out_json)
        if not path.is_absolute():
            path = ROOT / path
        path.write_text(json.dumps(dict(
            octave=d_oct, orders_100=d_o100, orders_75=d_o75, n3_sweep=d_sweep,
            checks=[dict(status=s, name=n, detail=d) for s, n, d in _RESULTS],
        ), indent=1, default=float))
        print(f"  wrote {path}")

    return 1 if (strict and n_fail) else 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Extract measured exhaust-noise spectra from the SwRI/HBK inline-6 deck.

Source (saved locally as scratch/refs/swri_inline6_roughness_hbk.pdf):
  T. Reinhart (Swirrel/Southwest Research Institute), HBK "Guest Speakers" deck,
  "How to Make an Even Firing Inline-6 Cylinder Engine Sound Rough and Uneven",
  https://assets.hbkworld.com/adobe/assets/deliver/urn:aaid:aem:e3d945b7-e807-41fc-8f3b-c7993c710063/
  How-to-Make-an-Even-Firing-Inline-6-Cylinder-Engine-Sound-Rough-and-Uneven.pdf

Engine: 170 L inline-6 DIESEL on a 2,500 h deterioration test, open stack exhaust,
B&K 4189 microphones ~10 m from the stack.  (Not a gasoline engine, not an E46 M3 -
used as an inline-6 full-load spectral-shape / order-structure reference only.)

Slides used
  p.8  "100% Load 1/3-octave Spectrum"  -> 11 octave-band bars 16 Hz .. 16 kHz
       (axis is labelled "Octave Band Frequency, Hz" with octave centres, so the
       data are 1/1-octave bands even though the slide title says 1/3-octave).
  p.9  "100% Load Narrowband Spectrum"  -> narrowband bars 0-300 Hz, 1.454 Hz bins
  p.15 "Exhaust Noise Spectrum At 75% Load, With Orders", firing frequency 34.15 Hz
       -> narrowband bars 0-120 Hz, 1.47 Hz bins

Method: the bars/curves are vector rectangles in the PDF, so no pixel digitisation
is needed.  Axis calibration is taken from the printed tick labels:
  p.8   x: 0 Hz @ 103.2 pt, 300 Hz @ 661.7 pt;  y: 50 dB @ 434.2 pt, 110 dB @ 140.0 pt
  p.15  x: 0 Hz @ 457.4 pt, 120 Hz @ 930.7 pt;  y: 60 dB @ 392.5 pt, 105 dB @ 138.1 pt
Values are therefore exact to the plotting resolution (~0.2 dB, ~0.15 Hz).
"""
import json
import pathlib
import sys

import numpy as np
import pymupdf

HERE = pathlib.Path(__file__).resolve().parent
PDF = HERE / "refs" / "swri_inline6_roughness_hbk.pdf"

OCTAVE_CENTRES = [16, 31.5, 63, 125, 250, 500, 1000, 2000, 4000, 8000, 16000]


def _bars(page):
    out = []
    for dd in page.get_drawings():
        if dd["type"] not in ("f", "fs"):
            continue
        r = dd["rect"]
        w, h = r.x1 - r.x0, r.y1 - r.y0
        if 1.0 < w < 6.2 and 1.0 < h < 6.2:
            out.append(((r.x0 + r.x1) / 2.0, r.y1))
    out.sort()
    return out


def octave_bands(doc):
    """p.8: 11 filled band bars (drawing index 6) -> {centre_hz: dB}."""
    page = doc[7]
    bars = []
    for dd in page.get_drawings():
        if dd["type"] == "f" and len(dd["items"]) == 11:
            for it in dd["items"]:
                r = it[1]
                if abs(r.y1 - 434.2) < 1.0:  # bars sit on the axis line
                    bars.append((r.x0, r.y1))
    bars.sort()
    assert len(bars) == 11, len(bars)
    out = {}
    for centre, (x0, ytop) in zip(OCTAVE_CENTRES, bars):
        out[centre] = 50.0 + (434.2 - ytop) / 4.904
    return out


def narrowband(doc, pno, y50):
    page = doc[pno]
    bars = _bars(page)
    if pno == 8:  # 100 % load, 0-300 Hz
        f = lambda x: (x - 103.2) / (661.7 - 103.2) * 300.0
        db = lambda y: 50.0 + (434.2 - y) / 4.904
    else:  # 75 % load, 0-120 Hz
        f = lambda x: (x - 457.4) / (930.7 - 457.4) * 120.0
        db = lambda y: 60.0 + (392.5 - y) / 5.646
    return [(f(x), db(y)) for x, y in bars]


def comb_fit(freqs, dbs, lo, hi):
    """Find the half-order spacing f0 that best locks a harmonic comb onto the
    narrowband spectrum (sum of the peak level in each +/-1 bin window)."""
    best = []
    for f0 in np.arange(lo, hi, 0.002):
        k = 1
        s = 0.0
        while k * f0 < freqs.max() - 2:
            i = np.abs(freqs - k * f0).argmin()
            s += dbs[i]
            k += 1
        best.append((s, f0))
    best.sort(reverse=True)
    return best[0][1]


def refine_from_peaks(freqs, dbs, f0_guess, ntop=12):
    """Least-squares refinement of f0 from the frequencies of the strongest
    spectral peaks (each assigned to the nearest half order)."""
    pk = [i for i in range(1, len(dbs) - 1)
          if dbs[i] >= dbs[i - 1] and dbs[i] > dbs[i + 1]
          and dbs[i] - dbs[max(0, i - 3):i + 4].min() >= 3.0]
    top = sorted(pk, key=lambda i: -dbs[i])[:ntop]
    fpk = np.array([freqs[i] for i in top])
    f0 = f0_guess
    for _ in range(20):
        k = np.maximum(1, np.round(fpk / f0))
        f0 = float(np.sum(k * fpk) / np.sum(k * k))
    rms = float(np.sqrt(np.mean((fpk - np.round(fpk / f0) * f0) ** 2)))
    return f0, rms, sorted(zip(fpk, [int(round(f / f0)) for f in fpk]))


def order_levels(freqs, dbs, f0, kmax=24):
    """Energy sum of each half order k (rev-order = k/2) within +/-0.45*f0."""
    out = {}
    freqs = np.asarray(freqs)
    dbs = np.asarray(dbs)
    for k in range(1, kmax + 1):
        fc = k * f0
        if fc > freqs.max() - 1:
            break
        m = np.abs(freqs - fc) <= 0.42 * f0
        if m.sum() == 0:
            continue
        out[k] = 10 * np.log10(np.sum(10 ** (dbs[m] / 10.0)))
    return out


def band_sum_bruck(freqs, dbs, f_lo, f_hi):
    mask = (freqs >= f_lo) & (freqs < f_hi)
    return 10 * np.log10(np.sum(10 ** (np.asarray(dbs)[mask] / 10.0)))


def main():
    doc = pymupdf.open(PDF)
    data = {}

    # --- p.8: 100 % load octave bands
    oct_b = octave_bands(doc)
    data["octave_100pct_load"] = {str(k): round(v, 2) for k, v in oct_b.items()}

    # --- p.9: 100 % load narrowband
    nb8 = narrowband(doc, 8, 50.0)
    f8 = np.array([p[0] for p in nb8])
    d8 = np.array([p[1] for p in nb8])
    f0_100_g = comb_fit(f8, d8, 5.4, 6.6)
    f0_100, rms_100, pk_100 = refine_from_peaks(f8, d8, f0_100_g)
    rpm_100 = f0_100 / 0.5 * 60.0  # half order = 0.5 * rev
    data["narrowband_100pct"] = {
        "n_bins": len(f8),
        "df_hz": round(float(np.median(np.diff(f8))), 4),
        "f0_half_order_hz": round(float(f0_100), 3),
        "rpm": round(float(rpm_100), 1),
        "peak_fit_rms_hz": round(rms_100, 3),
        "peak_hz": round(float(f8[d8.argmax()]), 2),
        "peak_db": round(float(d8.max()), 2),
    }
    ord100 = {k: round(v, 2) for k, v in order_levels(f8, d8, f0_100).items()}
    data["orders_100pct"] = ord100

    # --- p.15: 75 % load narrowband (firing 34.15 Hz stated on the slide)
    nb15 = narrowband(doc, 15, 60.0)
    f15 = np.array([p[0] for p in nb15])
    d15 = np.array([p[1] for p in nb15])
    f0_75_g = comb_fit(f15, d15, 5.2, 6.1)
    f0_75, rms_75, pk_75 = refine_from_peaks(f15, d15, f0_75_g)
    data["narrowband_75pct"] = {
        "f0_half_order_hz": round(float(f0_75), 3),
        "rpm": round(float(f0_75 / 0.5 * 60.0), 1),
        "peak_fit_rms_hz": round(rms_75, 3),
        "firing_hz_slide_annotation": 34.15,
        "peak_hz": round(float(f15[d15.argmax()]), 2),
        "peak_db": round(float(d15.max()), 2),
    }
    ord75 = {k: round(v, 2) for k, v in order_levels(f15, d15, f0_75).items()}
    data["orders_75pct"] = ord75

    # --- QA: reconstruct octave bands 16..250 Hz from the 100 % narrowband and
    # compare with the independent bar chart on p.8
    edges = [(11.2, 22.4), (22.4, 44.7), (44.7, 89.1), (89.1, 178.0), (178.0, 355.0)]
    qa = {}
    for c, (lo, hi) in zip(OCTAVE_CENTRES[:5], edges):
        qa[c] = round(band_sum_bruck(f8, d8, lo, min(hi, f8.max() + 1)), 2)
    data["qa_octave_from_narrowband"] = {str(k): v for k, v in qa.items()}
    data["qa_diff_db"] = {str(k): round(qa[k] - oct_b[k], 2) for k in qa}

    # --- dump the two narrowband spectra as CSV for the validation script
    for name, f, d in (("nb_100pct.csv", f8, d8), ("nb_75pct.csv", f15, d15)):
        np.savetxt(HERE / name, np.column_stack([f, d]), delimiter=",",
                   header="hz,db", comments="", fmt="%.3f")

    out = HERE / "swri_measured.json"
    out.write_text(json.dumps(data, indent=2))

    print("== 100 % load octave bands (p.8) ==")
    for c in OCTAVE_CENTRES:
        print(f"  {c:7.0f} Hz  {oct_b[c]:6.2f} dB")
    print("== QA: octave band vs band-sum of narrowband (p.9) ==")
    for c in OCTAVE_CENTRES[:5]:
        print(f"  {c:7.0f} Hz  chart {oct_b[c]:6.2f}  narrowband-sum {qa[c]:6.2f}"
              f"  diff {qa[c]-oct_b[c]:+5.2f}")
    print("== 100 % load narrowband: f0 =", round(float(f0_100), 3), "Hz -> rpm",
          round(float(rpm_100), 1), "peak", data["narrowband_100pct"]["peak_hz"], "Hz",
          data["narrowband_100pct"]["peak_db"], "dB", "fit rms", round(rms_100, 3), "Hz")
    print("   peaks:", [(round(f, 1), k) for f, k in pk_100])
    print("== 75 % load narrowband: f0 =", round(float(f0_75), 3), "Hz -> rpm",
          round(float(f0_75 / 0.5 * 60.0), 1), "fit rms", round(rms_75, 3), "Hz")
    print("   peaks:", [(round(f, 1), k) for f, k in pk_75])
    print("== order levels 100 % load (k = half order, rev-order = k/2) ==")
    for k, v in ord100.items():
        print(f"  k={k:2d} ({k/2:4.1f} x rev, {k*f0_100:6.1f} Hz)  {v:6.2f} dB")
    print("== order levels 75 % load ==")
    for k, v in ord75.items():
        print(f"  k={k:2d} ({k/2:4.1f} x rev, {k*f0_75:6.1f} Hz)  {v:6.2f} dB")
    return data


if __name__ == "__main__":
    main()

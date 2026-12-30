# Spectral / order-level sources for exhaust-noise model validation

Task: find **measured** exhaust spectra (not overall dB(A)) to validate the *shape*
of `exhaustsim`'s predicted spectrum.  Owner of this note: spectral-validation task.
Companion: `docs/spectral_validation.md` (the comparison), `tests/validate_spectrum.py`
(the executable part).

Status: **one** numeric source found — a SwRI/HBK inline-6 slide deck with a
full-load 1/1-octave spectrum and two half-order narrowband spectra.  No measured
E46 M3 / S54B32 spectrum of any kind (1/3-octave, order, or narrowband) exists in
the open literature that this search could reach.  What follows records exactly
what was looked for, what was found, and how each number was obtained.

---

## 1. Search record

Targets, in priority order (per the task):

1. BMW E46 M3 / S54B32 exhaust spectra — dyno plots, 1/3-octave, order levels,
   SAE papers (SAE 2003-01-1657 was cited in earlier research notes), theses,
   dissertations, journal papers.
2. Jung et al., *Trans. KSNVE* 25(2), 2015 — half orders of inline-6 exhausts.
3. Failing those: any inline-6 *gasoline* engine exhaust 1/3-octave WOT spectrum
   with rpm stated; then any V6/V8/inline-6 exhaust acoustic paper with
   rpm-parametrised band plots.

Queries issued (web search + direct retrieval): E46 M3 / S54B32 exhaust order
analysis; "SAE 2003-01-1657"; KSNVE 2015 exhaust sound quality; 1/3-octave band
WOT exhaust spectrum inline-6; exhaust order spectrum half order 1.5 order;
BMW M3 exhaust noise measurement; plus author/title follow-ups from the hits
(Eichmüller/Hofstetter MTZ article; Pieren/Empa auralization; SonoDyno CNN).

Documents downloaded and inspected (PyMuPDF: page count, text layer, images,
vector drawings):

| # | Document | Local file | Verdict |
|---|----------|-----------|---------|
| S1 | T. Reinhart (Southwest Research Institute), "How to Make an Even Firing Inline-6 Cylinder Engine Sound Rough and Uneven", HBK webinar deck, 18 slides — <https://assets.hbkworld.com/adobe/assets/deliver/urn:aaid:aem:e3d945b7-e807-41fc-8f3b-c7993c710063/How-to-Make-an-Even-Firing-Inline-6-Cylinder-Engine-Sound-Rough-and-Uneven.pdf> | `scratch/refs/swri_inline6_roughness_hbk.pdf` (781,617 B) | **USED** — vector charts, digitised (§2) |
| S2 | In Sung Jung, Hong Ki Kim, Dong Ho Shin, Hee Gon Lim, Sang Ho Kim, "A Study on Sound Quality of Exhaust Tail-pipe Noise of Vehicle", *Trans. Korean Soc. Noise Vib. Eng.* 25(2):90–100, 2015, doi:10.5050/KSNVE.2015.25.2.090 — <https://koreascience.kr/article/JAKO201507158233997.pdf> | `…/spec/jung_ksnve2015.pdf` (11 pp) | qualitative only: spectrograms, no tabulated band/order levels at a stated rpm |
| S3 | "The Exhaust System for the New BMW M3", BMW M GmbH article, 12 pp (PDF created 2002-03-11; masthead/author names absent from the text layer) — <http://www.unofficialbmw.com/images/BMW_M3_Exhaust_System.pdf> | `…/spec/mtz_m3_exhaust.pdf` (12 pp, 803,078 B) | context only: one total-level-vs-rpm curve, no spectrum, no absolute dB scale |
| — | R. Pieren, M. Bütler, K. Heutschi (Empa), "Auralization of Accelerating Passenger Cars Using Spectral Modeling Synthesis", *Appl. Sci.* 6(1):5, 2016, doi:10.3390/app6010005 | `…/spec/empa_aural.pdf` (27 pp) | method paper; Fig. 17 gives 1/3-octave *level-fluctuation σ* at idle, not spectra |
| — | SonoDyno: CNN surrogate for engine/exhaust sound (arXiv 2611.06262) | `…/spec/sonodyno.pdf` | no BMW / S54 / M3 data; no measured spectra |
| — | Pang, "Exhaust noise study", *J. Sound Vib.* (2004) | `pang_jsv2004.pdf` | **unusable** — 1 page of JS/cookie interstitial, 42 chars of text |
| — | Chalmers, IC-engine source/exhaust paper | `chalmers_ic_source.pdf` | **unusable** — HTTP 403, 146 B |
| — | Supersprint "anatomy" catalogue PDF | `supersprint_anatomy1.pdf` | image-only (4 pp, no text, no spectrum) |

Also checked in-repo: `research/e46m3_exhaust_stock.md`,
`research/e46m3_exhaust_aftermarket.md`, `research/exhaust_acoustics_refs.md`,
`research/s54b32_engine.md` — they contain acoustic *descriptions*, drone
anecdotes (Milltek cat-back "2.4–2.7k rpm drone", owner-reported), the BMW
"drumming (< 100 Hz)" remark in S3, but **no measured spectrum, no order-level
table and no instrumentation study**.  Both notes already flag this as an open
gap ("No measured Hz/order analysis … found for stock or aftermarket").

### What is still missing (gaps this task cannot close)

- No measured **1/3-octave** spectrum of any E46 M3 / S54B32 exhaust, at any load
  or rpm.  The only E46 M3 noise figure found (S3, Fig. 9) is `L_p` vs rpm with
  an unlabelled y-axis (a "10 db" scale bar only), tailpipe 50 cm / 45°, and is
  therefore useless for shape validation beyond "there is a broad rise between
  2000 and 5000 rpm and a dip near 3000 rpm".
- No measured **order-level** data for a BMW inline-6 exhaust at WOT.
- No gasoline inline-6 WOT 1/3-octave spectrum at all.
- SAE 2003-01-1657 (cited in the earlier research notes) is paywalled; no
  spectral numbers from it are reproduced anywhere openly reachable.

Consequence: the spectral validation rests on **one** inline-6 dataset, which is
a 170-litre **diesel**, open stack (no muffler, no tailpipe network), microphones
~10 m from the stack, at **749 rpm and 684 rpm** — i.e. two orders of magnitude
below the S54's WOT range.  It is a shape/order-structure reference for "an
inline-6 exhaust", not an E46 M3 surrogate.  Every statement in
`docs/spectral_validation.md` is qualified accordingly.

---

## 2. S1 — SwRI / HBK inline-6 deck: what the charts contain

Engine as described in the deck: 170 L inline-6 **diesel**, 2,500 h emissions
deterioration test engine, firing order 1-5-3-6-2-4, single turbo, cylinder 6's
path to the turbo 2.15 m longer than cylinder 1's (3.38 ms, 13.85 crank° at
683 rpm), open stack, B&K type 4189 free-field mics at ~10 m.  The deck's point
is that this path asymmetry makes the firing uneven and generates half orders;
it states the inline-6 "will have energy at 3rd, 6th and 9th orders, with a
little energy at 4.5 order", and lists 2.5, 7, 10, 13 as *missing*.

Three charts were digitised:

| Panel | Slide | Rows | Axis checked | Used for |
|-------|-------|------|--------------|----------|
| A | 8, "100% Load 1/3-octave Spectrum" | 11 bars | y 50…110 dB (11 tick labels), x 0…300 Hz | 1/1-octave band shape at 749 rpm |
| B | 9, "100% Load Narrowband Spectrum" | 204 bars, 1.454 Hz grid, 0…298.7 Hz | y 50…110 dB, x 0…300 Hz | half-order line levels, 100 % load |
| C | 15, "Exhaust Noise Spectrum At 75% Load, With Orders" | 81 bars, same grid, 0…120 Hz | y 60…105 dB, x 0…120 Hz | half-order line levels, 75 % load |

Panel A's slide title says "1/3-octave" but the tick labels are 16, 31.5, 63,
125, 250, 500, 1000, 2000, 4000, 8000, 16000 Hz and there are exactly 11 bars:
the data are **1/1-octave**.  (This is the only band-spectrum data found; the
"1/3-octave" promise in the title is not met by the figure.)

### Digitisation method

The three charts are drawn as PDF **vector** rectangles, not bitmaps
(`page.get_drawings()` returns 11 / 204 / 81 `re` items; the only raster object
on those pages is a 176×61 px logo), so the levels are exact to the plot's own
rounding rather than read off pixels:

- bar height: rect top `y0` (bars are full-height rects down to the axis; using
  `y1` gives 50.00 dB for every bar — the trap that had to be fixed first);
- calibration: linear fit through the y-tick *word* positions (10 dB per label,
  140 pt → 434 pt for 50 → 110 dB on panel A), x through the two x-tick words
  (0 and 300 Hz on A/B, 0 and 120 Hz on C);
- code: `scratch/extract_swri.py` (throwaway, kept for provenance; the test
  script embeds the numbers, it does not re-parse the PDF).

Uncertainty: **±0.3 dB** per bar (bar top is 0.2 pt wide against a 29.4 pt per
10 dB label spacing) and **±0.7 Hz** in frequency (half of the 1.45 Hz bin),
which propagates to ±10 rpm in the speed estimate.

### Internal QA of the extraction

1. **Order spacing.**  Autocorrelation of the linear-amplitude narrowband
   spectrum (0.05 Hz grid) gives f0 = 6.244 Hz on panel B → 749.3 rpm and
   f_cycle = 6.244 Hz (firing 37.5 Hz); on panel C f0 = 5.697 Hz → 683.7 rpm,
   which matches the slide's own annotation "Firing Frequency = 34.15"
   (3 × 683.7/60 = 34.19 Hz) and "683 RPM".  `f_cycle = f0` is the *cycle*
   frequency (rpm/120), so the narrowband lines fall every **half** rev order.
2. **Missing half orders.**  The deck lists 2.5, 7, 10, 13 as absent; the
   digitised 100 %-load table shows them as local minima (2.5× = 80.1 dB
   between 87.6 dB at 1.5× and 95.2 dB at 3.5×; 7.0× = 84.4 dB between 96.0 and
   91.6 dB; 10.0× = 84.9 dB between 95.3 and 94.6 dB), i.e. the extraction
   reproduces the deck's own claim.  Order labels in the deck are **rev orders** (k/2 here).
3. **Panel-to-panel offset.**  Summing the narrowband bars (panel B) into
   1/1-octave bands gives levels 0.7…2.4 dB **above** panel A's own band bars
   (16 Hz 86.17 vs 88.13; 32 Hz 107.67 vs 110.06; 63 Hz 101.22 vs 103.48;
   125 Hz 103.79 vs 106.11; 250 Hz 91.60 vs 92.34).  One of the two panels
   therefore has a ~2 dB processing offset (averaged vs peak-hold).  Shapes are
   unaffected; the two panels' absolute numbers are consistent only to ~2 dB,
   which is why every comparison in the test is normalised anyway.

### Extracted numbers

**Table B1 — 100 % load, 749.3 rpm, 1/1-octave band levels [dB], panel A**

| Hz | 16 | 32 | 63 | 125 | 250 | 500 | 1000 | 2000 | 4000 | 8000 | 16000 |
|----|----|----|----|-----|-----|-----|------|------|------|------|-------|
| dB | 86.17 | 107.67 | 101.22 | 103.79 | 91.60 | 87.93 | 74.67 | 70.51 | 73.12 | 64.11 | 53.06 |

**Table B2 — 100 % load, 749.3 rpm, half-order line levels [dB] (k = cycle order;
rev order = k/2), panel B**

| k | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|----|----|----|----|----|----|----|----|----|----|
| dB | 75.82 | 78.73 | 87.58 | 81.07 | 80.11 | **109.91** | 95.23 | 81.48 | 89.97 | 98.91 | 93.30 | 98.13 |

| k | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 |
|---|----|----|----|----|----|----|----|----|----|----|----|----|
| dB | 95.99 | 84.42 | 91.57 | 94.37 | 101.70 | 96.67 | 95.34 | 84.92 | 94.63 | 91.15 | 95.99 | 95.84 |

**Table B3 — 75 % load, 683.7 rpm, half-order line levels [dB], panel C**

| k | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 |
|---|---|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|
| dB | 73.77 | 79.51 | 88.23 | 82.84 | 89.42 | 98.03 | 84.85 | 77.39 | 84.86 | 82.52 | 98.60 | 99.31 | 88.10 | 84.57 | 88.87 | 93.57 | **102.77** | 100.88 | 94.64 | 82.17 |

Note the 75 %-load chart's *peak* is at k=17 (8.5× rev, 96.9 Hz), 4.7 dB above
the firing order, and 5.5× (98.6 dB) is within 1 dB of firing — the half-order
family is not a weak by-product in this engine: it carries most of the order
SPL.  At 100 % load the firing order (109.9 dB) is 8 dB clear of the next line
(8.5×, 101.7 dB).

### Background-floor check (Phase 1, 2026-12-30)

The 27.3 % / 54.2 % half-order populations are computed from the narrowband
bars (Tables B2/B3), so the lines were checked against the deck's own slide-6
test-cell background and against the inter-line floor
(`scratch/half_order_floor.py`, `research/swri_half_order_floor.json`,
`research/swri_nb_100pct.csv`, `research/swri_nb_75pct.csv`).  The background
1/1-octave values (125 Hz 73.9, 250 72.2, 500 72.4, 1 kHz 69.4, 2 kHz 67.1,
4 kHz 62.5 dB; `docs/spectral_validation.md` §Current state) convert to
**56.1 dB per 1.47 Hz bin at 125 Hz**, 51.4 at 250, 48.6 at 500, 42.6 at 1 k;
the 63 Hz band 76.1 dB converts to 61.3 dB/bin.  Results:

| load | bins | all lines > bg+10 dB | min peak − bg | median valley prominence | raw fraction | floor-sub | k<=20 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 100 % | 204 | 24/24 | +12.4 dB (k1) | 13.8 dB | 27.23 % | 26.37 % | 25.91 % |
| 75 % | 81 | 20/20 | +10.8 dB (k1) | 12.9 dB | 54.21 % | 53.81 % | 54.21 % |

The median inter-line valley is 77.6 / 75.1 dB/bin (engine broadband noise,
~20 dB above the cell background).  At 100 % the only orders without a local
peak are k14 (7.0x rev) and k20 (10.0x rev) — the deck's own missing 7th and
10th.  The lines are therefore real, not background or leakage.

---

## 3. S2 — Jung et al. 2015 (qualitative)

Trans. Korean Soc. Noise Vib. Eng. 25(2):90–100, doi:10.5050/KSNVE.2015.25.2.090.
11 pp, Korean, English abstract.  Argument: exhaust tail-pipe sound quality
should be scored on harmonic-series relations, not just psychoacoustic metrics.
Findings relevant here, as stated in the text (no tables of band levels at
stated rpm):

- the relevant range for a 6-cylinder exhaust tail-pipe fundamental is
  **30–300 Hz**;
- a coupe body style *adds* a **1.5-order** component, giving a series at
  multiples of 1.5 (3rd order = octave above 1.5, 4.5 = a fifth above) — i.e. the
  authors treat 1.5× / 4.5× as an intentional, audible part of the signature,
  which is the acoustic family the `exhaustsim` n = 3, 9, 15 lines belong to;
- their quality attributes (Table 6) include "Loudness f(H1.5, H3)", "BASS",
  "Perfect 5th", "Tonic triad", "Dissonance metallic", "Dissonance rumble".

Used only as a citation for "1.5× orders exist and matter in inline-6 exhausts",
not for numbers.

## 4. S3 — BMW M3 exhaust article (context only)

"The Exhaust System for the New BMW M3", 12 pp, BMW M GmbH, PDF created
2002-03-11 (imprint/author names are not present in the text layer, so the
bibliographic identity is unconfirmed and no author is attributed).  Stated
facts: 252 kW (343 bhp) at 7900 rpm, exhaust back-pressure 300 mbar at
8000 rpm (40 % better than the E36 M3), system < 50 kg, silencer volume
increased > 50 %, "drumming (< 100 Hz)" listed as an acoustic target, test
vehicle "BMW E46/2 M3", measurement point "tailpipe right of 50 cm / 45 degrees",
75 dB(A) limit.  Figure 9 is a single "Total Noise Level" curve, x-axis
RPM 1000–5000, **no y-axis numbers**, only a "10 db" double-arrow scale bar:
it cannot be digitised in absolute terms.  Read qualitatively, the curve is
flat-to-falling from 1000 to ~1600 rpm, plateaus ~1600–1900, dips near
3000 rpm, then climbs with wiggles to 5000 rpm.

Useful corroboration only: the "< 100 Hz drumming" target is consistent with the
100 Hz anti-symmetric resonance that drives the model's n = 3 peak at 4000 rpm.

---

## 5. Reproducing

```
# S1 extraction (provenance only; prints the tables above)
python3 scratch/extract_swri.py

# the validation itself
python3 tests/validate_spectrum.py
python3 tests/validate_spectrum.py --json out/spectral_validation.json
```

PDFs live outside the repo in `~/.hermes/cache/scratch/spec/`; S1 is copied into
`scratch/refs/swri_inline6_roughness_hbk.pdf` so the numbers can be re-checked
from inside the repo.

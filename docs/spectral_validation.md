# Spectral / order-level validation

Scope: does `exhaustsim`'s predicted **spectrum** look like a measured exhaust
spectrum?  Up to now the model had only been checked against overall dB(A)
anchors (`docs/validation.md`).  This note adds the shape comparison: 1/1-octave
band levels, half-order line levels, spectral tilt, the n3/n6 question, and the
internal decomposition that explains it.

Absolute calibration is deliberately **out of scope**: the ~8 dB offset at
6000 rpm WOT is being diagnosed separately, and every number below is a
normalised shape difference.  Nothing in `exhaustsim/` or `data/` was changed by
the validation work itself — the recommendations in §6 are proposals only.

Reproduce:

```
python3 tests/validate_spectrum.py                # tables + PASS/WARN/FAIL
python3 tests/validate_spectrum.py --strict       # exit 1 on any FAIL
python3 tests/validate_spectrum.py --json scratch/spectral_validation.json
```

The measured data are embedded in `tests/validate_spectrum.py` (module
docstring documents the digitisation); the sourcing is in
`research/spectral_sources.md`.

---

## Current state (2026-12-28, merged: Delany-Bazley packing law + H-pipe tee)

`python3 tests/validate_spectrum.py` on today's model: **7 PASS, 3 WARN, 6 FAIL**.

* Passing: both spectral tilts (250–1000 Hz: measured −8.5 dB/oct, model
  **−10.1**; 500–2000 Hz: measured −8.7, model **−13.5**), the like-for-like
  order-only 63–250 Hz tilt (measured −5.6, model **−5.4**, rms 4.64 dB), both
  order-comb decays (100 %: −14.1 measured / **−14.8** model; 75 %: +2.8 / +2.2),
  `|U3|/|U6| = −0.20 dB`, and the H-pipe `flow_frac 0→1` test (+0.17 dB).
* Warning: LF/mid octave shape 63–250 Hz (rms **4.01 dB**); n3 vs n6 (max n3−n6
  now **−5.31 dB** at 4500 rpm, target −5…−15, measured anchor −22.3 dB);
  n12−n6 = **−26.2 dB** at 6000 rpm.
* Failing: half-order population (model **0.0 %** against measured **27.3 %** at
  100 % load and **54.2 %** at 75 %); the 1.5×-order per-line series (rms
  **21.1 dB** / **30.2 dB**); the order-level shape on the surviving lines (rms
  **15.80 dB**, r = +0.760 at 100 %; **20.79 dB**, r = +0.829 at 75 %).

Both 2026-12-28 physics fixes are in these numbers and in every model number
below:

1. **Packing loss law** (`exhaustsim/physics.py::packing_attenuation`, §2a): the
   calibrated power law `loss_a·(f/1000)^loss_p` is kept up to a 400 Hz knee,
   above which the loss follows the Delany–Bazley fibrous-absorber scaling
   f^0.4 (stock can: 4.8 → **2.30 Np/m** at 1 kHz, 11.0 → **3.04** at 2 kHz).  JS
   `packAlpha` is identical.  This is what removed the two tilt failures.
2. **H-pipe tee junction** (`exhaustsim/geometry.py`, §4/§4b): the fitted 250 mm
   crossing pipe was replaced by the sourced 77 mm centre-to-centre bank-pipe
   spacing and a sharp-T branch end correction `D_side/3`, i.e. a 27.5 mm stub.
   This is what removed the n3-dominance failure (n3 is now below firing over
   the whole WOT range).

Also already in: the finite-velocity cam-lift source law (R1,
`docs/pulse_shape.md`), which fixed the order-comb decay.

> **Half-order audit (2026-12-30): real lines, negative model result.**  The
> six FAILs below are unchanged (7 PASS / 3 WARN / 6 FAIL; no model or preset
> change).  Phase 1: the measured half orders are **not** background or leakage —
> all 24 (100 %) / 20 (75 %) lines sit above the test-cell background converted
> to a 1.47 Hz bin (minimum line margin **+12.4 / +10.8 dB**, all lines
> > bg + 10 dB; median prominence over the adjacent valley **13.8 / 12.9 dB**;
> subtracting the local floor moves the fractions only 27.23 → 26.37 % and
> 54.21 → 53.81 %; 100 % with k ≤ 20 is 25.91 %).  Phase 2: an amplitude
> (trapped-mass/VE) imbalance would need a per-cylinder amplitude CV of
> **43.3 %** at 100 % and **76.6 %** at 75 % (`f = 2V/(M²+2V)`), versus the
> 1–5 % measured engine CCV/imbalance; the model's `amp=0.05` gives only
> 0.10 / 0.11 %.  A physical path-length timing scatter needs 6.5°/10° — the
> SwRI deck's 2.15 m cylinder-6 path mismatch gives 13.85° at 683 rpm, so it
> explains the **reference diesel**, not the E46's six equal 316 mm primaries.
> No defensible load-dependent imbalance fits both loads; details in §3d and
> `docs/physics.md` §5a.  `scratch/half_order_floor.py` +
> `research/swri_half_order_floor.json` reproduce the Phase 1 numbers.

**The corrected tilt criteria.**  The measured 1/1-octave bars on S1 slide 8 are
a **total** spectrum, and from 500 Hz up they rest on the test-cell background:
the deck's own background chart (slide 6) puts the 1 kHz band at 69.4 dB and
2 kHz at 67.1 dB, i.e. the measured bands (74.67 / 70.51 dB) sit only **5.3 /
3.4 dB** above the digitised cell noise floor.  So a total-vs-tonal tilt
comparison at 500–2000 Hz is not like-for-like, and the gate is now:

* `tilt 250–1000 Hz` and `tilt 500–2000 Hz`: measured total vs model tonal,
  PASS when within 6 dB/oct, with the caveat printed by the script (above 500 Hz
  the measured term is broadband-dominated);
* `order-only tilt 63–250 Hz`: both sides **order-only** — S1 panel B (slide 9
  narrowband bars) band-summed, against the model's tonal orders.  This is the
  like-for-like tilt test and it **passes** (−5.6 measured vs −5.4 model, rms
  4.64 dB).

The three remaining failure families are one subject — the intra-bank
cancellation algebra of §3c — plus two WARNs on n3/n6 and n12/n6:

**2026-12-30 (see §3d):** the measured 1.5× lines were shown to be well above
the digitisation floor; the 20+ dB low-frequency deficit was traced to the
*bank-sum weight* (the model hard-wired `w_sym = 0.5(1+e) ≡ 0` on `k % 6 == 3`,
which discards the symmetric residual of any real bank asymmetry), not to the
transmission or radiation chain.  The bank sum is now the exact two-bank phasor
sum (`exhaustsim/sweep.py`, JS `frameTransferSingle`); it is a no-op for the
shipped presets (all keep the dispersion knobs at 0), so the gate tally below is
unchanged, but the 1.5× family is now reachable by the source model.  The
remaining 15 dB offset is a *source* asymmetry (amplitude-type, `T_sym(n) =
const`), quantified in §3d.

**Half-order diagnosis (§3c).**  The vanishing lines are an *intra-bank* phasor
cancellation, not a bank-to-bank one: for each bank the three cylinder positions
`[0, 4, 2]` give `S_A(n) = (1 + e^{-2πin/3} + e^{-4πin/3})/3`, exactly 0 for every
`n % 3 != 0` and 1 for `n % 3 == 0`.  A bank-B path/temperature/flow difference,
H-pipe, tip spacing or microphone geometry multiplies `S_A` and cannot populate
those lines; only per-cylinder (intra-bank) asymmetry can.  `firing_dispersion_deg`
does populate them, but a fixed crank-angle scatter needs ≈ ±6.5° at 749 rpm and
≈ ±9.4° at 684 rpm (equivalent to ≈ 1.8–2.7 m of primary-length mismatch, 6–9×
the 316 mm primary), and one setting cannot fit both measured loads (best
minimax is ±8°, 34.2 % / 40.2 % against 27.3 % / 54.2 %).  The 75/100 population
ratio is driven by the measured firing line collapsing 11.9 dB at 75 % load
while the half orders stay within ~1 dB — a source/measurement trend the current
pulse model under-represents.  Full candidate scores, and the reason
`firing_dispersion_deg` stays 0 in the stock preset, are in §3c.
`tests/validate_spectrum.py` compares the **model** fraction with the measured
one (it previously tested only whether the measured fraction exceeded 5 %, a
criterion that could never pass on this reference); it still FAILs, honestly,
because the model fraction is 0 %.

---

## 1. Sources — what exists, what does not

One numeric source was found.  No measured E46 M3 / S54B32 exhaust spectrum and
no measured gasoline inline-6 WOT band spectrum exists in the open literature
this search could reach (see `research/spectral_sources.md` §1 for the query
record and the four unusable downloads, including a paywalled/dead SAE 2003-01-1657).

**[S1]** T. Reinhart (Southwest Research Institute), *How to Make an Even Firing
Inline-6 Cylinder Engine Sound Rough and Uneven*, HBK webinar deck, 18 slides
(`scratch/refs/swri_inline6_roughness_hbk.pdf`).  170 L inline-6 **diesel**,
2,500 h emissions-deterioration engine, turbo, 2.15 m path difference between
cyl 6 and the turbo, open stack, B&K 4189 mics at ~10 m.  Three vector charts
were digitised (bars, not pixels; ±0.3 dB, ±0.7 Hz), plus the test-cell
background chart (slide 6, "Background Noise Spectrum"):

| panel | content | rpm | load |
|-------|---------|-----|------|
| A (slide 8) | 1/1-octave band levels, 16 Hz…16 kHz (slide title says "1/3-octave"; the 11 bars are octave centres) | 749.3 | 100 % |
| B (slide 9) | narrowband half-order lines k = 1…24, 1.454 Hz grid, 0…299 Hz | 749.3 | 100 % |
| C (slide 15) | narrowband half-order lines k = 1…20, 0…120 Hz ("Firing Frequency = 34.15", "683 RPM") | 683.7 | 75 % |
| bg (slide 6) | test-cell background, 1/1-octave 16 Hz…16 kHz: 67.6 / 76.1 / 73.9 / 72.2 / 72.4 / 69.4 / 67.1 / 62.5 / 54.6 / 44.4 dB at 16 / 63 / 125 / 250 / 500 / 1k / 2k / 4k / 8k / 16k Hz | – | – |

f_cycle was obtained by autocorrelating the narrowband spectrum (6.244 Hz and
5.697 Hz → rpm = 120·f_cycle; the 75 % value matches the deck's own annotation).
The deck's list of *missing* half orders (2.5, 7, 10, 13) is reproduced by the
extraction as local minima, which is the main evidence that the digitisation is
faithful.  Panel A sits 0.7…2.4 dB below the band sums of panel B (peak-hold vs
averaged processing), so the two panels agree only to ~2 dB in absolute terms —
irrelevant here because everything is normalised.

**[S2]** Jung et al., *Trans. KSNVE* 25(2):90–100, 2015 — qualitative only: the
coupe body style adds a 1.5-order series (3rd = octave above 1.5, 4.5 = fifth),
6-cyl. tailpipe content sits in 30–300 Hz.  No numeric tables at a stated rpm.

**[S3]** "The Exhaust System for the New BMW M3" (BMW M GmbH, 12 pp, PDF created
2002-03-11) — one total-level-vs-rpm curve with no y-axis numbers, so no
numbers taken.  Its only acoustic target that bears on this work is
"drumming (< 100 Hz)".

**Honest limitation.**  S1 is a large diesel, open stack, at idle.  It cannot
validate the S54's absolute spectrum, its load dependence, or its broadband
component.  It *can* validate the things a plane-wave model gets structurally
wrong: how many order lines exist, how fast the comb decays, where the energy
sits in octave bands, and whether one line dominates.  Those are the features
tested below, and every conclusion is worded with that caveat.

---

## 2. Octave-band shape (S1 panel A, 100 % load, 749.3 rpm)

Both columns normalised to the 125 Hz band.  The model column is the CLI's
`octave_bands_db` (tonal part only) at 749.3 rpm / load 1.0, `--fmax 4000`.

| band Hz | measured | meas rel | model | model rel | diff |
|---------|----------|----------|-------|-----------|------|
| 63  | 101.22 |  −2.57 |  89.50 |   +2.90 |  +5.47 |
| 125 | 103.79 |   0.00 |  86.60 |    0.00 |   0.00 |
| 250 |  91.60 | −12.19 |  78.70 |   −7.90 |  +4.29 |
| 500 |  87.93 | −15.86 |  71.40 |  −15.20 |  +0.66 |
| 1000 |  74.67 | −29.12 |  58.50 |  −28.10 |  +1.02 |
| 2000 |  70.51 | −33.28 |  44.40 |  −42.20 |  −8.92 |
| 4000 |  73.12 | −30.67 |  28.30 |  −58.30 | −27.63 |

(measured 16 Hz 86.17 dB and 32 Hz 107.67 dB bands are below the CLI's 63 Hz
floor; the measured octave peak is the 32 Hz band, 4 dB above 125 Hz.)

- LF/mid shape 63–250 Hz: **WARN**, rms 4.01 dB.  The model puts the 63 Hz band
  2.9 dB *above* 125 Hz where the measurement has it 2.6 dB below: at 749 rpm the
  model's k12 line (74.9 Hz, 89.5 dB, −0.2 dB relative to firing) falls in the
  63 Hz band, while the 125 Hz band only holds the weaker n18/n21/n24 lines.
  250 Hz sits −7.9 dB (model) vs −12.2 dB (measured) relative to 125 Hz.
- tilt 250–1000 Hz: measured **−8.5 dB/oct** (total), model **−10.1 dB/oct**
  (tonal) → **PASS** (diff −1.6; gate ±6 dB/oct).
- tilt 500–2000 Hz: measured **−8.7 dB/oct** (total), model **−13.5 dB/oct**
  (tonal) → **PASS** (diff −4.8).  Caveat below: both terms are not like-for-like
  up there.
- order-only tilt 63–250 Hz (S1 panel B narrowband, band-summed): measured
  **−5.6 dB/oct** (63/125/250 Hz = 103.46/106.05/92.27 dB), model **−5.4** →
  **PASS**, rms 4.64 dB.
- normalised shape correlation 63–2000 Hz: r = **+0.976**, rms 4.64 dB.

Caveat on the HF: from 500 Hz up the measured bands are largely the test-cell
background of an open-stack diesel (1 kHz band 29 dB below the peak, a flat
broadband shelf; 5.3 dB and 3.4 dB above the cell floor at 1 and 2 kHz), whereas
the model column is tonal-only and has no broadband term in `octave_bands_db`.
The tonal half of that story is quantified in §2a and §3–4: at 6000 rpm the
model's comb now falls 26.2 dB from the firing order to the second harmonic (was
37.7 dB before the loss-law fix, and the measured 749 rpm comb falls 11.8 dB
over the same interval).

---

## 2a. The spectral tilt: measured total vs model tonal, and the 2026-12-28 packing-loss fix

**H1 — what the measured tilt is.**  Slide 8's 1/1-octave bars are a **total**
sound-pressure spectrum, not an order-only spectrum.  The same deck plots the
test-cell background on slide 6 ("Background Noise Spectrum": 16 Hz 67.6 dB,
63 Hz 76.1, 125 Hz 73.9, 250 Hz 72.2, 500 Hz 72.4, 1000 Hz 69.4, 2000 Hz 67.1,
4000 Hz 62.5, 8000 Hz 54.6, 16000 Hz 44.4 dB; digitised with the same vector-bar
method, page-calibrated 35.1 pt/10 dB).  Subtracting that floor, the measured
1 kHz octave band (74.67 dB) is only **5.3 dB** above the cell background and the
2 kHz band (70.51 dB) only **3.4 dB** above it; from 500 Hz up the measured bands
are a flat broadband shelf, and the 4 kHz band even rises (73.12 dB).  The
model's `octave_bands_db` sums tonal orders only (`exhaustsim/__main__.py`,
`cmd_analyze`: sum of |g_n|²/2 inside each band; no broadband term).  So
`tilt 500-2000 Hz` compares an **order-only model** with a **total measured**
spectrum — unlike spectra.  H1 is valid as a statement about the entries, but it
is only part of the explanation:

* 250–1000 Hz is order-dominated on the measured side (background 20 dB below
  the 250 Hz band, 15 dB below 500 Hz, 5.3 dB below 1 kHz).  The source-only
  model (the finite-velocity cam-lift pulse, no duct losses) has a tilt of
  **−8.0 dB/oct** 250–1000 Hz and −6.9 dB/oct 500–2000 Hz; the measured total is
  −8.5 / −8.7 dB/oct.  The 1/n² source therefore already matches the measured
  tilt, and a real defect sat in the propagation loss.
* A like-for-like order-only measured check is now in the harness: band sums of
  the slide-9 narrowband bars inside ±0.45·f_cycle of each order give
  63/125/250 Hz = 103.46/106.05/92.27 dB, i.e. a tilt of **−5.6 dB/oct**, against
  the model's **−5.4 dB/oct** (rms 4.64 dB) — PASS.  (Slide 9 only covers
  0–300 Hz, so 500 Hz and above cannot be checked order-only.)

**H2 — element-by-element attribution.**  `scratch/tilt_attr.py` switches one
element at a time at 749.3 rpm / load 1.0; tilt in dB/oct (250–1000 / 500–2000):

| variant | tilt 250–1000 | tilt 500–2000 |
|---------|---------------|---------------|
| stock, before fix | **−21.1** | **−50.9** |
| source only (\|U_n\|, no network) | −8.0 | −6.9 |
| all wall/packing loss off (`loss_scale=0`) | −3.3 | −4.7 |
| muffler only: `loss_a=0` | −6.8 | −13.7 |
| muffler only: `loss_p=0` (flat 4.8 Np/m) | −6.2 | −13.9 |
| muffler only: `loss_p=0.4` everywhere, re-fitted at 400 Hz | −14.9 | −28.0 |
| resonator `loss_a=0` | −19.0 | −45.9 |
| resonator `loss_p=0.5` | −20.4 | −48.4 |
| resonator `body_d=100` (expansion) | −22.5 | −50.7 |
| catalyst off / `loss_a=0` | −18.2 / −20.2 | −44.2 / −52.2 |
| H-pipe `loss_a=0` | −20.9 | −50.4 |
| `T_wall_frac=0` / 0.5 | −23.8 / −21.2 | −46.2 / −49.1 |
| `L_cool=8 m` | −21.1 | −51.1 |
| `firing_dispersion=0.04` | −21.3 | −50.2 |
| **new law: knee 400 Hz, f^0.4 above** (merged model) | **−10.1** | **−13.5** |

The attribution rows above were computed on the pre-loss-fix model (power law
everywhere, fitted 250 mm H-pipe); they are the attribution of the *loss-law
defect*, and the conclusion is unchanged by the later tee revision: the muffler
two-stage absorber is the whole defect.  Removing its loss flattens the model to
−6.8 / −13.7 dB/oct (the source + unstifled network); every other element moves
the tilt by ≤ 3 dB/oct.  The cause was the power-law extrapolation
`alpha = loss_a*(f/1000)^loss_p` with `loss_a = 4.8 Np/m, loss_p = 1.2` in
`data/e46m3_stock.json`.  That fit was anchored on two points, 1.1 Np/m at
300 Hz and 1.6 Np/m at 400 Hz (docs/recalibration.md), and extrapolating it to
1 kHz gives 4.8 Np/m — **50 dB one-way in the 1.2 m can** — and to 2 kHz
11.0 Np/m, **115 dB one-way**.  No packed silencer does that; a perforated-tube
absorber's attenuation saturates once the cavity is well inside its pass band,
and the dissipation is then set by the porous packing, whose propagation loss
follows the Delany–Bazley fibrous-absorber scaling α ∝ f^0.4 (D. L. f. X. =
ρ0 f / R_f, Im(k_c) ∝ f^(1−0.595) ≈ f^0.405).

**The change.**  `exhaustsim/physics.py::packing_attenuation(f, loss_a, loss_p)`
(two slope, continuous at a knee):

```
alpha = loss_a * (f/1000)^loss_p                       f <= 400 Hz
      = loss_a * (0.4)^loss_p * (f/400)^0.4            f >  400 Hz
```

Below the knee the existing calibration is untouched (300 Hz 1.1, 400 Hz 1.6 Np/m);
above it the exponent is the Delany–Bazley value 0.4 and the knee is the top of
the calibrated interval.  The high-frequency level is **not** fitted to anything:
the only HF measured data is a total spectrum with a broadband shelf (see H1), so
the exponent is physics, not calibration.  At 1 kHz the stock can now has
2.30 Np/m (was 4.8), at 2 kHz 3.04 (was 11.0).  The same law applies to all
`loss_a/loss_p` edges (resonator 4.0 Np/m @1 kHz → 1.9; catalyst 1.5 → 1.2; H-pipe
stub 1.5 → 1.2 at 1 kHz); no preset value changed.  Python and JS share the law
(`packAlpha` in `web/studio_template.html`), and `tests/test_loss_law.py` pins the
300/400 Hz calibration, continuity and the f^0.4 asymptote.

**Before / after** (`validate_spectrum.py`): tilt 250–1000 Hz −21.1 → **−10.1**
(measured −8.5); tilt 500–2000 −50.9 → **−13.5** (measured −8.7); octave shape
63–2000 Hz r = +0.894 → **+0.976**, rms 37.0 → **4.64 dB**; the harness went
5 PASS / 10 FAIL → **7 PASS / 3 WARN / 6 FAIL** (the loss law alone took it to
8 PASS / 1 WARN / 7 FAIL with the fitted H-pipe; the tee revision then moved
n3−n6 and n12−n6 from FAIL to WARN and pulled the LF/mid octave shape to WARN).
`recalibrate.py`: 10 PASS / 0 FAIL (anchor 5925 rpm load 0 = 88.4 dBA, −1.6 vs
the 90.0 dBA half-space reference, unchanged by the loss law because its firing
order is 296 Hz < 400 Hz; 6000 WOT 106.0 SPL / 98.9 dBA; 8000 rpm 103.3 / 98.8;
load sweeps monotone).  Earlier-revision values from the loss-law-only state
(106.8 / 99.2, 103.8 / 99.1, 88.6 dBA, −14.5 dB/oct at 500–2000, n12−n6 −28.8)
are superseded by the merged model; they are kept in `docs/recalibration.md`'s
history.  `pytest` 99 passed; JS parity max delta 0.066 dB; `check_presets`,
`check_audio` green.

**What is still not fixed here.**  The 500–2000 Hz tilt still compares a tonal
model with a broadband-contaminated total, and it passes with 1.2 dB/oct to spare
against the 6 dB gate.  The model still has no broadband term in
`octave_bands_db`; adding one would be the proper like-for-like comparison at
1–4 kHz but that is a different change (and noise_k is constrained).  The
half-order, order-shape and n3/n6 findings are dealt with in §3–4: the tee
revision moved n3/n6 to WARN but the half-order algebra is untouched.

---

## 3. Half-order line levels (S1 panels B and C)

k = f / f_cycle (cycle order); rev order = k/2; k = 6 is firing (3× rev).
Each column normalised to its own strongest line (model zeros shown as `--`,
they are numerical zeros, not small values).

### 3a. 100 % load, 749.3 rpm

| k | rev | meas dB | meas rel | model rel | diff |
|---|-----|---------|----------|-----------|------|
| 1 | 0.5 |  75.82 | −34.1 | – (zero) | |
| 2 | 1.0 |  78.73 | −31.2 | – (zero) | |
| 3 | 1.5 |  87.58 | −22.3 | −59.7 | −37.4 |
| 4 | 2.0 |  81.07 | −28.8 | – (zero) | |
| 5 | 2.5 |  80.11 | −29.8 | – (zero) | |
| 6 | 3.0 | 109.91 |   0.0 |   0.0 |  0.0 |
| 7 | 3.5 |  95.23 | −14.7 | – (zero) | |
| 8 | 4.0 |  81.48 | −28.4 | – (zero) | |
| 9 | 4.5 |  89.97 | −19.9 | −37.5 | −17.6 |
| 10 | 5.0 |  98.91 | −11.0 | – (zero) | |
| 11 | 5.5 |  93.30 | −16.6 | – (zero) | |
| 12 | 6.0 |  98.13 | −11.8 |  −0.2 | +11.6 |
| 13 | 6.5 |  95.99 | −13.9 | – (zero) | |
| 14 | 7.0 |  84.42 | −25.5 | – (zero) | |
| 15 | 7.5 |  91.57 | −18.3 |  −14.1 |  +4.2 |
| 16 | 8.0 |  94.37 | −15.5 | – (zero) | |
| 17 | 8.5 | 101.70 |  −8.2 | – (zero) | |
| 18 | 9.0 |  96.67 | −13.2 |  −3.8 |  +9.4 |
| 19 | 9.5 |  95.34 | −14.6 | – (zero) | |
| 20 | 10.0 |  84.92 | −25.0 | – (zero) | |
| 21 | 10.5 |  94.63 | −15.3 | −22.3 |  −7.1 |
| 22 | 11.0 |  91.15 | −18.8 | – (zero) | |
| 23 | 11.5 |  95.99 | −13.9 | – (zero) | |
| 24 | 12.0 |  95.84 | −14.1 | −14.8 |  −0.7 |

- **half-order population: FAIL** — the model puts exactly zero on 16 of the 24
  measured lines; those 16 lines carry **27.3 %** of the measured order energy.
  Strongest missing lines: 8.5× (−8.2 dB), 5.0× (−11.0 dB), 6.5× (−13.9 dB).
  (`validate_spectrum.py` compares model vs measured fractions — 0.0 % vs
  27.3 %; the earlier criterion tested only the measured fraction against 5 %
  and could not distinguish a model that produced the lines.)
- **shape on the 8 surviving lines: FAIL** — r = +0.760, rms 15.80 dB.  The model
  over-predicts 6.0× by 11.6 dB and 9.0× by 9.4 dB, under-predicts 1.5× by
  37.4 dB and 4.5× by 17.6 dB (the sourced short H stub shunts the 100 Hz and
  150 Hz modes far more than the fitted 250 mm pipe did).
- comb decay 3×→12× rev: measured −14.1 dB, model **−14.8 dB** → **PASS**; the
  first interval 3×→6× is measured −11.8 dB vs model −0.2 dB (the pulse law *is*
  now flat between 3× and 6× — the earlier discrepancy is gone).
- per-line rms over the odd 1.5× multiples (k = 3, 9, 15, 21): **21.1 dB**;
  mean measured −19.0 vs model **−33.4 dB** — the model's 1.5× family is now
  14 dB too weak on average, and the individual lines straddle it (k3 −59.7,
  k9 −37.5 too low; k15 −14.1, k21 −22.3 too high).  (With the fitted 250 mm
  pipe the mean accidentally agreed at −21.0 dB; that agreement was
  cancellation of a too-strong k15 against a too-weak k3, not accuracy.)

### 3b. 75 % load, 683.7 rpm

| k | rev | meas dB | meas rel | model rel | diff |
|---|-----|---------|----------|-----------|------|
| 3 | 1.5 |  88.23 | −14.5 | −59.9 | −45.4 |
| 6 | 3.0 |  98.03 |  −4.7 |  −3.6 |  +1.1 |
| 9 | 4.5 |  84.86 | −17.9 | −40.7 | −22.8 |
| 11 | 5.5 | 98.60 |  −4.2 | – (zero) | |
| 12 | 6.0 |  99.31 |  −3.5 |   0.0 |  +3.5 |
| 15 | 7.5 |  88.87 | −13.9 |  −16.0 |  −2.1 |
| 17 | 8.5 | 102.77 |   0.0 | – (zero) | |
| 18 | 9.0 | 100.88 |  −1.9 |  −1.4 |  +0.4 |
| 20 | 10.0 |  82.17 | −20.6 | – (zero) | |

(odd-k rows omitted for brevity; the full 20-row table is printed by the script.)
The measured peak order here is **8.5× rev** (102.8 dB), 4.7 dB above firing,
with 5.5× within 1 dB of it; the model's peak is 6.0× rev.  The 14 lines the
model zeroes carry **54.2 %** of the measured order energy at this load; shape
rms 20.79 dB (r = +0.829) on the surviving lines, per-line rms over the odd 1.5×
multiples 30.2 dB (mean measured −10.7 vs model −35.3 dB).  Half orders are not
a weak by-product in a real inline-6 exhaust — they are where the energy is at
part load.

### 3c. Why the half orders vanish, and what could restore them (2026-12-28)

**The cancellation is intra-bank, not bank-to-bank.**  In the 720° cycle the three
cylinders of one bank sit at positions `[0, 4, 2]` (0°, 240°, 480°); the bank-B
cylinders sit 120° later.  The in-bank source phasor sum is

```
S_A(n) = (1 + e^{-2πin/3} + e^{-4πin/3}) / 3   = 1 (n % 3 == 0),  0 (n % 3 != 0)
S_B(n) = e^{-2πin/3} S_A(n)
```

At the microphone the two banks enter as `H_A(n) S_A(n) + H_B(n) S_B(n)`, so every
`n % 3 != 0` line is **identically zero for any `H_A`, `H_B`**, however different the
banks' path lengths, temperatures, flow splits, H-pipe coupling or tip positions are.
A bank-level asymmetry can only change the surviving `n % 6 == 3` anti-symmetric lines
(k = 3, 9, 15, 21).  The `flow_frac 0→1` test in §4 (n3−n6 moves 0.17 dB) and the
geometry variants in the table below confirm this numerically.  Only a difference **between
cylinders of the same bank** — firing-angle/amplitude dispersion or a per-primary
path mismatch — can populate the missing lines.

Scored candidates at the 1 m mic (same preset, 749.3 rpm/100 % and 683.7 rpm/75 %,
merged model):

| candidate | 100 % half-order energy | 75 % half-order energy | change in total SPL | verdict |
|---|---:|---:|---:|---|
| measured target (S1) | **27.3 %** | **54.2 %** | – | – |
| stock (all asymmetries off) | 0.0 % | 0.0 % | – | fails both |
| `firing_dispersion_deg = 6.5` | 15.0 % | 18.6 % | +0.02 dB / −0.01 dB | misses both |
| `firing_dispersion_deg = 9.7` | 28.1 % | 35.9 % | +0.01 dB / −0.08 dB | fits 100 %, misses 75 % by 18 pt |
| `firing_dispersion_deg = 11.5` | 35.4 % | 45.7 % | +0.01 dB / −0.07 dB | minimax: +8.1 / −8.5 pt |
| `firing_dispersion_deg = 13.8` | 43.9 % | 56.7 % | −0.05 dB / −0.00 dB | fits 75 %, overshoots 100 % by 17 pt |
| `firing_dispersion_amp = 0.5` | 9.1 % | 10.6 % | +0.36 dB / +0.41 dB | amplitude alone is too weak |
| intra-bank primary ΔL for ±9.7° / ±13.8° | ≈ 2.7 m / 4.0 m | (same) | ~0 dB | 9–13× the 316 mm primary; spec says six equal-length primaries (`docs/provenance.md`) |
| bank-to-bank path / T / flow split | 0.0 % (exact) | 0.0 % (exact) | – | cannot fill `n % 3 != 0` (algebra above) |
| H-pipe off, `flow_frac = 1`, mic on-axis 0.5 m, tip pitch 0.5 m | < 1e-27 % (floor) | < 1e-27 % | – | moves only k = 3, 9, 15…; the existing mic path difference 0.80/0.89 m already gives k3 −59.7 dB, k15 −14.1 dB |

*Timing dispersion* is the only plausible lever in the model, but it is a fixed
crank-angle scatter: its phase offset is `n × offset` and does not change with load.
The measured population ratio is **54.2 / 27.3 = 2.0**, while the model ratio at
constant scatter is only ~1.26–1.28 (9.7°: 35.9/28.1; 11.5°: 45.7/35.4; 13.8°: 56.7/43.9;
the numbers in this table are the exact two-bank bank sum of §3d — the pre-2026-12-30
blend gave ~1.5× smaller populations for the same degrees).
The reason is in the measured spectra themselves: from 100 % to 75 % load the firing line
falls **11.9 dB** (109.9 → 98.0 dB) while the half-order lines stay nearly constant —
k17 101.7 → 102.8 dB (+1.1), k3 87.6 → 88.2 dB (+0.6), k11 93.3 → 98.6 dB (+5.3) —
so the half orders rise *relative to firing* by 12–13 dB.  The model's source places
`|U3|/|U6|` only +2.6 dB higher at 75 % load (−1.88 → +0.75 dB) and `|U17|/|U6|` +0.6 dB
higher (−2.64 → −2.05 dB); its part-load pulse is not harmonic-rich enough (or the
measurement has a resonance/level effect) to reproduce that trend.  No constant
intra-bank asymmetry can do it.

The 316 mm primaries are explicitly equal-length in the stock specification
(`docs/provenance.md` §2: "six individual primary pipes of identical length"); the
measured 2.15 m path difference in S1 is a **diesel** engine with cylinder 6 routed
around a turbo to an open stack, not this exhaust.  A path mismatch of the size
needed to reach the measured population is not supported by any E46 M3 measurement.

**Conclusion.**  No physically defensible combination reproduces both measured
populations at the 1 m mic.  If one wants an illustrative match to the S1 spectra
with this model, `firing_dispersion_deg = 11.5` is the minimax timing setting for the
*population* (35.4 % / 45.7 %, total SPL within 0.1 dB), but it leaves the 1.5×
per-line series untouched; the setting that matches the 1.5× series is an
amplitude scatter (`firing_dispersion_amp ≈ 0.5–0.9`), §3d.  Neither is made the
stock default: the amplitude one breaks the ±1 dB calibration anchor, the timing one
requires an unmeasured ±11.5° crank scatter and still misses the 75 % population by
8.5 points, and both would change the reference state for every other number in this
document.  The stock preset therefore keeps both dispersion knobs at 0; the new tests
in `tests/test_half_orders.py` and `tests/test_lf_shape.py` lock in the
symmetry/no-go and the scaling numbers above.

### 3d. Phase 1/2 audit: line levels vs the test-cell floor (2026-12-30)

**Phase 1 verdict: the measured half orders are real discrete lines.**  The
digitised panel-B/C bars (`research/swri_nb_100pct.csv`, `..._75pct.csv`,
`scratch/half_order_floor.py`, `research/swri_half_order_floor.json`) were
compared with the deck's slide-6 background spectrum converted from 1/1-octave
bands to the chart's 1.47 Hz bin: 63 Hz 76.1 dB → **61.3 dB/bin**, 125 Hz
73.9 → **56.1 dB/bin**, 250 Hz 72.2 → 51.4, 500 Hz 72.4 → 48.6, 1 kHz 69.4 →
42.6, 2 kHz 67.1 → 39.9, 4 kHz 62.5 → 37.4 dB/bin.

| load | lines (k) | all > bg+10 dB | min peak − bg | median prominence over valley | raw half-order fraction | floor-subtracted | k ≤ 20 only |
|---|---:|---:|---:|---:|---:|---:|---:|
| 100 % (749.3 rpm) | 24 | 24/24 | **+12.4 dB** (k1) | 13.8 dB | 27.23 % | 26.37 % | 25.91 % |
| 75 % (683.7 rpm) | 20 | 20/20 | **+10.8 dB** (k1) | 12.9 dB | 54.21 % | 53.81 % | 54.21 % |

The inter-line floor is 77.6 / 75.1 dB/bin (median valley), i.e. it is
**engine broadband noise**, not the 42–61 dB/bin cell background, and the
strongest lines (k17 103 dB at 75 %) are 40+ dB above it.  Peak prominence is
≥3.9 dB on all 20 lines at 75 % and median 13.8 dB at 100 %; the only 100 %
lines without a local maximum are k14 (7.0× rev) and k20 (10.0× rev), exactly
the "missing 7th and 10th" the deck itself lists.  Line leakage can also be
excluded: k17 is **+4.7 dB above** the firing k6 at 75 % and k7 is 14.7 dB
below k6 at 100 % four bins away (Hann sidelobes at four bins are < −30 dB).
The population is therefore not a floor/leakage artefact, and the
`validate_spectrum` half-order check is a genuine reference comparison.

**Phase 2 verdict: no defensible load-dependent cylinder imbalance fits both
loads.**  For three equal Phase-0 cylinders with amplitudes `a_i` (mean `M`,
variance `V`), the in-bank DFT puts `M²` on `n%3=0` and `V` on each of the two
other phases, so the half-order energy fraction is

```
f_ho = 2V / (M² + 2V)     =>   CV = sqrt(f_ho / (2(1 - f_ho)))
```

giving **CV = 43.3 %** at the measured 27.3 % and **76.6 %** at 54.2 %.  Real
SI cylinder-to-cylinder trapped-mass/IMEP variation is 1–5 % (2–5 % at idle,
<1 % WOT); even a residual-gas-driven CV of 5 % at part load gives
`f_ho ≈ 0.12 %`, and the model's `firing_dispersion_amp = 0.05` gives
0.10 / 0.11 % (amp 0.5 → 7.2 / 8.4 %; amp 2.0, i.e. ±200 % area, only reaches
40 / 44 %).  A physical timing scatter is the other lever, but the model's
`firing_dispersion_deg` gives 24.8 / 30.2 % at 6.5°, 34.2 / 41.9 % at 8°,
46.4 / 56.7 % at 10° — the 75/100 ratio stays 1.22 against the measured 2.0.
The remaining 75 %-load trend is a source-shape/resonance effect (firing line
−11.9 dB, high half orders flat/up; model firing −8.2 dB), not an imbalance
magnitude.  The SwRI deck's own mechanism is a 2.15 m cylinder-6 path mismatch
(3.38 ms, 13.85° at 683 rpm; apparent firing angles deviate by −11.1 … +11.1°,
RMS 8.6°), which **is** the reference engine's geometry; the E46 stock has six
equal 316 mm primaries.  The stock preset therefore stays at both dispersion
knobs 0 and the six FAILs remain documented rather than fitted.

### 3d. The low-frequency 1.5× family: floor, attribution, and the two-bank bank sum (2026-12-30)

The 1.5× lines (k = 3, 9, 15, 21 → 1.5×, 4.5×, 7.5×, 10.5× rev) were the other
half of the FAIL set: measured **−22.3 / −19.9 / −18.3 / −15.3 dB** rel. firing at
100 % load (749.3 rpm) and **−9.8 / −13.2 / −9.2 dB** at 75 % (683.7 rpm), model
**−59.7 / −37.5 / −14.1 / −22.3** and **−56.3 / −37.1 / −12.4** — i.e. the model
had k = 3 some 37 dB low while the measured k = 15 was already right.
`tests/test_lf_shape.py` pins every step below.

**(a) The measured lines are real, not floor.**  Panel B is a 0–300 Hz narrowband
analysis (1.454 Hz bins, 1/2-octave bands superimposed); the digitised trace
(`scratch/nb_100pct.csv`, 204 rows, 1.4–298.7 Hz) has an off-comb background mean
of 74.4 dB and a *local inter-line trough* (lowest digitised level within ±4.5 Hz
of the line) of only 65.5 / 67.7 / 79.8 / 80.3 dB.  The 1.5× lines stand
**20.6 / 20.0 / 11.8 / 11.8 dB above that trough** (band level 87.6 / 90.0 / 91.6 /
94.6 dB), and 11.5 dB above the deck's own 63 Hz octave background (76.1 dB, slide
6).  At 75 % the margins are 17.9 / 18.6 / 18.9 dB.  The low-frequency lines are
also **order-locked**: k = 3 sits at 18.73 Hz at 749.3 rpm and 17.09 Hz at
683.7 rpm (ratio 0.912 = the rpm ratio), so it is not a fixed resonance or mains
hum.  The criterion is a real target.

**(b) The transmission and radiation chain is not the culprit.**  With the network
evaluated at the orders of 749.3 rpm and the source set to a unit single-bank
injector (`|G(n)|` per unit volume velocity, dB re 1 m³/s per Pa at the mic):

| n | Hz | \|G_sym\| | \|G_anti\| | \|G_anti\| − \|G_sym\| |
|---:|---:|---:|---:|---:|
| 3 | 18.7 | **+28.0** | −24.9 | −52.9 |
| 9 | 56.2 | **+30.3** | −4.8 | −35.1 |
| 15 | 93.7 | **+33.4** | +18.7 | −14.7 |
| 21 | 131.1 | **+28.9** | +16.3 | −12.6 |

* The monopole channel `G_sym` has the right low-frequency physics: +28.0 → +33.4 dB
  over 18.7→93.7 Hz, a slope of 5.9–8.0 dB/oct, i.e. the ω¹ far-field scaling of a
  fixed-volume-velocity monopole.  The radiation-impedance term was evaluated on a
  dense split (5–200 Hz) and is flat to 0.5 dB, so there is no separate radiation
  roll-off at 18 Hz.
* The antisymmetric channel is killed by a *physical shunt*: the 27.5 mm H-pipe stub
  presents `Z_stub ≈ 1/(jωC)` in series with the bank-to-bank difference.  At
  18.7 Hz disabling the tee lifts `|G_anti(3)|` from −24.9 to **+18.2 dB** (43 dB),
  while `|G_sym|` moves < 1 dB.  That is correct physics for a 27.5 mm branch at
  19 Hz — not an artefact of the recent tee change, and the reason nothing is
  re-fitted there.
* So in the stock model the *entire* 1.5× family comes from `G_anti`, because the
  modal weights were hard-wired `w_sym = 0.5(1+e^{−iπn/3}) ≡ 0` on `n % 6 == 3`.
  A k = 3 line that has to travel the −52.9 dB anti path is what produced −59.7 dB
  rel. firing.

**(c) Which channel the measurement follows.**  Fitting a single constant offset to
the four measured lines, the *symmetric* channel reproduces their shape with a
residual std of **2.9 dB**, the antisymmetric channel only **15.5 dB**.  Turning the
H-pipe off does not fix it either — `G_anti` is then within 2 dB of `G_sym` at
k = 15 and the series shape is still wrong.  The measured family is nearly **flat
in order** (−22.3 … −15.3 dB over 1.5× → 10.5× rev, +1.5 dB/oct of order), which
is the signature of an **amplitude**-type asymmetry: `T_sym(3) = T_sym(9) = … =
Σ(−1)^j a_j`, independent of n.  A timing scatter would rise ∝ n (+9.5 dB over
the same span), and indeed the timing-only fits need ±9.7° / ±13.8° crank
(§3c, re-cast for the exact bank sum below) and still miss the shape.

**(d) The bank sum, and the fix.**  For a bank-A phasor sum `S_A(n)` and a bank-B
sum `S_B(n)` (each built from its own three firing positions and its own
dispersion), the two-bank radiated response is

```
G(n) = 0.5 (S_A + S_B) G_sym(n) + 0.5 (S_A − S_B) G_anti(n)
```

with `G_sym` / `G_anti` the symmetric (monopole) and antisymmetric responses to a
**unit single source** (`H.mean(axis=1)` over the three collocated source nodes).
The previous code used `w_sym = 0.5(1+e)` with `e = e^{−iπn/3}`, which is *exactly
zero* on `n % 6 == 3` whatever the source does — structurally incapable of the
measured series.  The exact sum reduces to it to 1e-13 when the banks are mirrored
(`S_B = e S_A`), which is true for every shipped preset (`firing_dispersion_* = 0`),
so all levels, the idle anchor, 6000 rpm WOT 106.0 dB / 98.9 dBA and JS parity are
bit-for-bit unchanged.  See `docs/physics.md` §6.

**(e) What is left: a source asymmetry, quantified.**  With the exact bank sum the
1.5× family is reachable.  The residual offset (2.9 dB residual ⇒
`|T_sym(3)|/|T_sym(6)| = 0.18` at 100 % load, 0.32 at 75 %) is a cylinder-to-cylinder
*amplitude* spread: with the existing golden-ratio pattern (even-position sum
+0.807, odd −0.807) `T_sym(3)/T_sym(6) = 0.269·d_amp`, so `d_amp ≈ 0.67` (100 %) and
`≈ 1.2` (75 %), i.e. ±67 % / ±120 % single-cylinder pulse amplitude.  That is not a
free parameter: at `d_amp = 0.67` the 6000 rpm total rises **+1.8 dB** (and +4.0 dB
at 0.9), outside the ±1 dB calibration anchor, because a scattered source radiates
more broadband power.  The source-side trade-off is therefore:

| setting | 100 % 1.5× rms | 100 % pop. | 75 % 1.5× rms | 75 % pop. | 6000 rpm total |
|---|---:|---:|---:|---:|---:|
| stock (`d_deg = d_amp = 0`) | 21.1 dB | 0.0 % | 30.2 dB | 0.0 % | 106.00 dB |
| `d_amp = 0.5` | 3.2 dB | 9.1 % | – | 10.6 % | +0.36 dB |
| `d_deg = 9.7` / 13.8 (per load) | – | 28.1 % | – | 56.7 % | +0.01 dB |
| `d_deg = 2.0, d_amp = 0.9` | **3.2 dB** | **26.5 %** | **4.8 dB** | 29.7 % | **+4.0 dB** |

(`d_deg = 2.0, d_amp = 0.9` takes the harness to **12 PASS / 3 WARN / 1 FAIL**, the
remaining FAIL being the 75 % population; it is *not* adopted because of the level
shift and because the 75 % population cannot be reached at all — see §3c.)

**Conclusion.**  The transmission/radiation chain is correct at 18–130 Hz; the
deficit was the modal weight.  The blend fix is in the model (Python + JS).  The
remaining 15–20 dB at k = 3 is a genuine gap in the *source* model — it needs a
lower-frequency asymmetry (amplitude scatter) that the current single dispersion
knob only produces at a level cost the calibration does not allow.  That belongs
with the source/calibration work, and is left as a quantified handover here.

---

## 4. The n3/n6 question over the WOT range

Model, load 1.0, rms line levels (dB re 20 µPa at 1 m), stock preset with
`hpipe.L = 77 mm`, `main_od = 60 mm`, `end_corr_r = 2/3` (stub 27.5 mm):

| rpm | n3 | n6 | n3−n6 | n9 | n12 | n12−n6 |
|-----|----|----|-------|----|-----|--------|
| 4000 | 92.76 | 100.18 | **−7.41** | 79.88 | 93.80 |  −6.37 |
| 4500 | 95.44 | 100.76 | **−5.31** | 78.40 | 91.64 |  −9.12 |
| 5000 | 94.03 | 102.60 |  −8.57 | 75.02 | 88.13 | −14.47 |
| 5500 | 91.29 | 104.75 | −13.46 | 73.06 | 83.18 | −21.57 |
| 6000 | 89.15 | 105.88 | −16.73 | 74.97 | 79.73 | −26.15 |
| 6500 | 87.71 | 106.14 | −18.43 | 77.00 | 82.25 | −23.89 |
| 7000 | 87.04 | 105.95 | −18.92 | 78.93 | 85.74 | −20.22 |
| 7500 | 86.46 | 104.98 | −18.53 | 80.55 | 87.91 | −17.07 |
| 8000 | 85.05 | 102.98 | −17.93 | 82.16 | 89.19 | −13.79 |

(Full range 1500–8000 rpm, n3−n6: 1500 −49.05, 2000 −44.78, 2500 −34.71,
3000 −22.91, 3500 −14.18, 4000 −7.41, 4500 −5.31, 5000 −8.57, 5500 −13.46,
6000 −16.73, 6500 −18.43, 7000 −18.92, 7500 −18.53, 8000 −17.93 dB.)

- n3 is **below** the firing order at every WOT point: worst **−5.31 dB at
  4500 rpm** (−7.41 at 4000), against the fitted-250 mm baseline **+4.84 dB at
  4500** (+4.60 at 4000, −5.78 at 8000; −35.64 at 1500).  → **WARN** (target
  −5 … −15 dB at 4000; the measured anchor −22.3 dB is same sign but a further
  ~15 dB down).
- second harmonic: n12 is **26.2 dB** below n6 at 6000 rpm (−13.8 dB at 8000);
  the measured comb falls 11.8 dB over the same interval (749 rpm).  → **WARN**
  (was −34.98 dB / FAIL before the loss-law fix).  The model's WOT spectrum
  above 4× rev is still ~10–26 dB down.
- the per-line 1.5× series reads rms 21.1 dB (100 %) / 30.2 dB (75 %), i.e.
  *worse* than the fitted baseline's 14.8 / 21.0 dB: the model's n3 was too
  strong at 4000 rpm but is now too weak at 5000–8000 rpm relative to the
  measured mean (mean −33.4 vs −19.0 dB).  The anchor wants n3 lower than the
  old geometry; the measured series mean wants a different source/imbalance
  spectrum.  Neither is a `hpipe.L` issue.

### 4b. Why n3 is now below firing: internal decomposition at 4000 rpm

Per-order pressures at 4000 rpm, 100 % load (p_rms, Pa):

| n | 3 | 6 | 9 | 12 | 15 | 18 | 21 | 24 |
|---|---|---|---|---|---|---|---|---|
| Hz | 100 | 200 | 300 | 400 | 500 | 600 | 700 | 800 |
| p_rms | 0.870 | 2.041 | 0.197 | 0.980 | 0.026 | 0.018 | 0.005 | 0.006 |

Decomposition into the network's symmetric / anti-symmetric modes
(`sweep.build_network(..., mode="sym"/"anti")`):

| n | Hz | &#124;U_n&#124; | &#124;G_sym&#124; | &#124;G_anti&#124; | sym Pa | anti Pa |
|---|----|------|--------|---------|--------|---------|
| 3 | 100 | 0.0612 | 128.11 | 20.10 | 0.0000 | **1.230** |
| 6 | 200 | 0.0626 | 46.10 | 13.94 | **2.887** | 0.0000 |
| 9 | 300 | 0.0269 | 109.21 | 10.38 | 0.0000 | 0.279 |
| 12 | 400 | 0.0109 | 127.38 | 5.75 | 1.386 | 0.0000 |
| 15 | 500 | 0.0066 | 51.95 | 8.15 | 0.0000 | 0.054 |
| 18 | 600 | 0.0038 | 18.63 | 11.21 | 0.070 | 0.0000 |
| 21 | 700 | 0.0022 | 32.80 | 14.98 | 0.0000 | 0.034 |

The six-pulse phasor sum zeroes every order with n % 3 ≠ 0, so n = 3 is the lowest
surviving line and the only one that can sit on the 100 Hz antisymmetric mode.  The
mode is now much more heavily shunted by the short H stub (`|H_anti|` max **24.0 at
110 Hz**, 100 Hz 20.1, 200 Hz 4.2, 500 Hz 8.2; `|H_sym|` max **146.4 at 368 Hz**,
100 Hz 128.1, 200 Hz 46.1, 500 Hz 52.0), so the network factor is negative:

| term | value |
|---|---|
| source weighting &#124;U3&#124;/&#124;U6&#124; | **−0.20 dB** (0.977) |
| network &#124;G_anti(100)&#124;/&#124;G_sym(200)&#124; | **−7.21 dB** (0.436) |
| sum ≈ n3−n6 | −7.41 dB |

Sensitivity at 4000 rpm (n3 / n6 / n3−n6 in dB):

| variant | n3 | n6 | n3−n6 |
|---|---|---|---|
| stock (source_flow = clip) | 92.76 | 100.18 | −7.41 |
| source_flow = out | 92.76 | 100.18 | −7.41 |
| source_flow = net | 92.74 | 100.28 | −7.54 |
| hpipe.flow_frac = 0.2 | 92.77 | 100.18 | −7.41 |
| hpipe.flow_frac = 1.0 | 92.94 | 100.18 | −7.24 |
| hpipe.enabled = False | 108.87 | 100.06 | +8.81 |
| hpipe.L = 100 mm | 95.84 | 100.23 | −4.38 |
| hpipe.L = 500 mm | 108.14 | 100.92 | +7.22 |

**Answer to the internal question.**  The n = 3 line is an anti-symmetric acoustic mode
of the two downpipes at ~100 Hz, made audible because the perfectly even firing order
removes every line below it.  Its amplitude relative to n6 is set by the H-pipe stub
geometry, not by source weighting (|U3|/|U6| = −0.20 dB) or by mean flow (flow_frac
0→1 changes n3−n6 by 0.17 dB).  With the sourced 77 mm spool and the sharp-T end
correction the residual at 4000 rpm is −7.4 dB (was +4.6 dB with a fitted 250 mm); a
further change in stub length has the wrong sign for the measured series (at 100 mm it
is −4.4 dB) and cannot reach the −22.3 dB anchor without an unphysical spool (see
`docs/resonance_100hz_analysis.md` §2).  The measured anchor remains unsupported by
any E46 M3 measurement; the only hints are BMW's "drumming (< 100 Hz)" target [S3]
and an owner-reported 2.4–2.7 k rpm drone (60–67 Hz at 3rd order).

---

## 5. Verdict

**Right (within the limits of a diesel, idle, open-stack reference)**

1. Octave-band energy distribution 63–250 Hz: 4.0 dB rms (WARN) after normalising
   (125 Hz peak in the measurement, 63 Hz −2.6 dB and 250 Hz −12.2 dB; the model
   now puts 63 Hz +2.9 dB above 125 Hz because of the 100 Hz H-pipe mode, and
   250 Hz −7.9 dB), 63–2000 Hz shape r = +0.976, rms 4.64 dB.
2. At 100 % load the firing order is the strongest line (both, k = 6).
3. Total comb decay 3×→12× rev: −14.8 dB model vs −14.1 dB measured.<sup>†</sup>
4. **The spectral tilt is no longer a failure.**  250–1000 Hz −10.1 dB/oct model
   vs −8.5 measured total (PASS), 500–2000 Hz −13.5 vs −8.7 (PASS, total-vs-tonal),
   and the like-for-like order-only 63–250 Hz tilt −5.4 vs −5.6 dB/oct (PASS).
   The source-only tilt is −8.0 / −6.9 dB/oct, i.e. the cam-lift pulse already
   matched the measured slope; the defect was the power-law extrapolation of the
   muffler loss (§2a).
5. The 1.5×/4.5× family has the right *sign* of mechanism (anti-symmetric mode →
   odd multiples of 1.5 rev) and the model's comb is flat between 3× and 6×
   (first interval −0.2 dB vs −11.8 measured).

<sup>†</sup> Fixed on 2026-12-28 by the finite-velocity cam-lift source law
(`docs/pulse_shape.md`); before it the model read −16.9 dB.

**Wrong**

1. **Two thirds of the order lines do not exist in the model.**  Perfectly
   symmetric banks ⇒ exact zeros at every n % 3 ≠ 0; the measured spectrum has
   all of them, carrying 27 % (100 % load) and 54 % (75 % load) of the order
   energy, including the single strongest line at 75 % load (8.5× rev).
2. **Line-to-line distribution inside the surviving comb is wrong by ~16–21 dB
   rms** at idle (rms 15.80 dB at 100 % load, 20.79 dB at 75 %).  After the tee
   revision the model over-predicts 6× and 9× and strongly under-predicts
   1.5× and 4.5× (the short stub shunts the 100/150 Hz modes), so its 1.5×
   family sits 14 dB below the measured mean.  The model's line levels are set
   by where each order falls on the network's resonance comb; the measurement is
   a monotone envelope.
3. **n3 is still ~15 dB above the measured anchor.**  It is now *below* firing
   over the whole WOT range (max −5.31 dB at 4500 rpm, −7.41 at 4000; WARN), but
   the measured 1.5× line is −22.3 dB at 100 % load.  The remaining gap is a
   source / per-cylinder-imbalance question, not a stub length (§4b).
4. **High harmonics still weak at speed.**  n12−n6 = −26.2 dB at 6000 rpm (WARN,
   was −35.0 before the loss-law fix) vs −11.8 dB measured at the same order
   interval (at 4000 rpm the source gives |U6|→|U12| = **−15.2 dB per
   order-octave**, ≈ n^-2.5, |U6| 0.0626 → |U12| 0.0109, with no null above it:
   |U15| 0.0066, |U17| 0.0054, |U18| 0.0038; the measured comb implies ≈ n^-1.2
   (6→24×) to n^-2 (6→12×)).  Consequence: the WOT spectrum above 4× rev is
   10–26 dB below firing.

---

## 6. Recommended model changes

*Status 2026-12-28: R1 has been implemented (finite-velocity cam-lift source law,
`docs/pulse_shape.md`), R3's dominant term is implemented (Delany–Bazley knee in
`packing_attenuation`, §2a), R4 is implemented geometrically (77 mm c/c spool +
sharp-T end correction, §4b), and R2 now exists as `firing_dispersion_deg` / `_amp`
in `EngineParams` (default 0, i.e. still perfectly symmetric). R3's broadband
remainder and R5 remain open. The text below is the original analysis and is kept
as the rationale.*

Ordered by expected effect on the above failures.

**R1 — source pulse: richer harmonic envelope at speed.**
The blowdown pulse's spectrum fell ~26 dB per order-octave at 4000 rpm
(|U6| 0.056 → |U12| 0.0026, ≈ n^-4.4) with a ripple above n = 12.  A real
exhaust pulse has a C⁰ opening step (valve cracks open) plus the
exhaust-stroke tail, giving a 1/n² asymptote (≈ −12 dB per order-octave) and no
deep null in the 6–24× range.  Investigate `exhaustsim/source.py::exhaust_pulse`
for the smoothness of the pulse's edges (a C¹/C² join at valve opening costs
1/n³–1/n⁴) and for the absence of the valve-overlap / exhaust-stroke tail.
*Implemented: the finite-velocity cam-lift law (with `flank_v 0.22`,
`flank_ramp_deg 48.0`) replaced `sin(pi·u)^1.5`; the model now reads
|U6|→|U12| = −15.2 dB/order-octave at 4000 rpm and the comb-decay check passes.*
Target: |U6|→|U12| within ~±4 dB of the measured −11.8 dB, checked at 4000 and
6000 rpm.  *The source half of this is done; the 6000 rpm gap (n12−n6 = −26.2 dB)
is now set by the network's resonance comb and the 700–800 Hz band loss, not by
|U12|.*

**R2 — per-cylinder source dispersion as a parameter.**
Add an explicit, documented symmetry-breaking input (per-cylinder amplitude
spread and/or firing-angle jitter, e.g. a σ in degrees and a σ in gain), rather
than the current implicit perfect symmetry.  Justification: the measured
spectrum has 0.5-order lines at −30…−8 dB; the SwRI deck attributes them to
±11° crank of apparent firing angle from a 2.15 m path difference.  For a stock
E46 M3 the correct values are unknown (gap), so the parameter should default to
*zero* (preserving current behaviour) and be reported in `analyze` output when
set.  Expected effect: fills the zeroed lines; allows a future measured E46 M3
dataset to be matched rather than only inspected.

**R3 — high-frequency damping / 3-D losses in the tailpipe network.**
|H_sym| swings from 146.4 (368 Hz) to 46.1 (200 Hz) to 4.8 (600 Hz): the model
has deep 1-D notches that a real muffler (perforated pipe, absorptive packing,
3-D modes) fills.  Recommended: add the remaining frequency-dependent wall/junction
loss and a statistical broadband floor for the non-plane-wave remainder.  Test: the
1/1-octave 500 Hz and 1 kHz bands should sit within ~6 dB of a measured band
spectrum, not 27 dB below.  Note this overlaps the separate broadband/`noise.py`
work — the tonal notches and the broadband floor are different entities; the
Delany–Bazley knee (§2a) fixed the tonal half, the broadband floor is still
missing.

**R4 — the ~100 Hz anti-symmetric (H-pipe / downpipe) mode: resolved geometrically.**
The 1.5× rev line was traced to the antisymmetric network mode, and its amplitude was
tied to a fitted 250 mm crossing-pipe length.  With the sourced 77 mm centre spacing
(9/16 in gap, [stk 27]) and the sharp-T end correction `D_side/3`
(`docs/resonance_100hz_analysis.md`), the half-model stub is 27.5 mm, `|H_anti|` max is
24.0 at 110 Hz, and n3−n6 is **−7.41 dB at 4000 rpm** (max −5.31 at 4500), down from
+4.60 / +4.84.  The remaining 15 dB to the measured anchor (−22.3 dB) is a
source/per-cylinder-imbalance question, not a stub length; lengthening the spool again
moves n3 the wrong way and was a fit.  Do not "fix" the remaining gap by changing
`source_flow` or `hpipe.flow_frac`: both are irrelevant here (0.14 dB, 0.17 dB).

**R5 — make the order spectrum less resonance-dominated.**
Related to R3: at 749 rpm the model's line levels follow the network's resonance
comb (over-predicting 6.0× and 9.0×, under-predicting 1.5× and 4.5×).  Once R3 is
in, re-run `tests/validate_spectrum.py`; the "order-level shape on the
1.5×-order grid" check (rms ≤ 6 dB) is the intended gate.

---

## 7. What would settle the open questions

1. A measured E46 M3 / S54B32 tailpipe spectrum at WOT — even a single 1/3-octave
   measurement at 4000 and 6000 rpm would test R1/R3 directly, and a 20–200 Hz
   order cut would test R4.
2. A measured **gasoline** inline-6 half-order spectrum at WOT (part load, where
   the model's 75 %-load comparison is worst: 54 % of the energy in zeroed lines).
3. Any measured 1/3-octave exhaust spectrum at all for a production car at
   several rpm — the diesel idle charts used here are the only numeric ones this
   search could reach, and they were labelled "1/3-octave" in the slide title
   while actually being 1/1-octave.

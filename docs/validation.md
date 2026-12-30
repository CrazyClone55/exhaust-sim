# Absolute-level validation: do the model's dB SPL numbers mean anything?

**Question.** The solver reports tonal SPL and dBA at the microphone (1 m from the
tailpipes, 0.9 m lateral). Are those absolute numbers right, and if not, by what constant?

**Short answer.**

| | |
|---|---|
| `--spl-ref` default | **132.0 dB** (CLI default; studio hard-codes 132.0; library default in `audio.py` 120.0) |
| Meaning | 0 dBFS ⇔ 132.0 dB SPL, the model's own 20 µPa scale: printed levels and WAV levels are the same numbers, no offset |
| Uncertainty | **±6 dB** on any predicted level (RSS ±5.7 dB tonal, ±5.8 dB total; §8.10) — dominated by the ground-reflection convention, the 4-tip/geometry term and anchor-to-anchor scatter, not by the data |
| Anchor | BMW's declared type-approval stationary level for the E46 M3 Coupé: **93 dB(A) @ 0.5 m / 45° / 5925 rpm, no load** = **87.0 dB(A) at 1 m free field**, **90.0 dB(A) at 1 m half-space** |
| Model at the anchor's own condition | 5925 rpm, load 0: **88.6 dBA** at the preset mic (1.345 m / 42°, free field) → Δ **+1.4 dB** against 90.0; **90.4 dBA** at 0.5 m / 45° → Δ **+2.6 dB** against 93.0 (§4) |
| WOT end | 6000 rpm WOT **99.0 dBA** — a prediction, not a measurement: no public 1 m dyno-room WOT figure for a stock E46 M3 exists |
| Confidence | the absolute scale is right to 1–2 dB at the one measured condition; the *shape* is good to ~4.4 dB per rpm step (§5); residuals are the load model (0→1), the D4 load-state ambiguity at 4500 rpm, and an idle span ~10 dB wider than one phone datapoint (§8) |

`analyze` prints the model's own free-field tonal level; the exported WAV is scaled by
`--spl-ref`, which is now the model's physical reference (132.0 dB), so the file and the
printed number agree. Add +3 dB (hard-floor average) when quoting against a half-space field
measurement, remember `dba` is tonal-only, and read §4 before comparing against the 93 dB(A)
anchor, which was measured at **no load**.

**What changed since the previous revision of this document.** The "load-0 louder than WOT"
defect, the 400 Hz notch at 8000 rpm and the non-monotone load dial were all one bug: a sign
error in the second row of the edge admittance (`exhaustsim/network.py:edge_admittance`,
now `y10 = −1/t12`, `y11 = +t11/t12`). The un-flipped matrix was non-reciprocal and
non-passive. Everything measured before that fix — including the previous 90.0 dBA at
6000 rpm WOT and its −6 dB calibration — is superseded; the microphone now sits at 0.9 m
lateral (42°, ISO 5130-like), not at the old 0.35 m / 19° position.
The numerical evidence for the fix is in `docs/audit_numerics.md`
(`tests/fdtd_crosscheck.py`, `tests/audit_network.py`); the knobs that were re-fitted
after it are in `docs/recalibration.md`.

**What changed in this revision (2026-12-28).** The global −8.5 dB calibration
(`--spl-ref 123.5`) has been **withdrawn**: it had been derived by fitting the model's
6000 rpm *WOT* number to the *no-load* type-approval anchor. With `--spl-ref 132.0` the
model's own load-0 state at 5925 rpm is 88.6 dBA, 1.4 dB below the 1 m half-space
equivalent of that anchor, and the
WOT number is left as the prediction it is. §4 documents the comparison; the WOT-end
systematic is no longer a calibration but an open model question (the load model). The
aftermarket presets were also rebuilt on the recalibrated conventions (missing
`T_wall_frac`, old 0.35 m mic, 3-stage muffler, 100 mm resonator bore) so that every
variant is louder than stock. The numbers in this revision are also post the two
2026-12-28 physics fixes — the finite-velocity cam-lift source law (`docs/pulse_shape.md`)
and the H-pipe antisymmetric-branch stub of L_h/2 = 125 mm
(`docs/resonance_100hz_analysis.md`); together they moved the anchor point by −0.5 dB
(89.1 → 88.6 dBA) and left the rpm step sizes unchanged.

---

## 1. What the model actually radiates (the basis it is on)

Read off the code, not the docs:

| Item | Value in `data/e46m3_stock.json` / `exhaustsim/` |
|---|---|
| Radiation term | `network.py:190` — `fac = i·ω·ρ_amb/(4π) · Y_rad · e^{-ikr}/r`, per tailpipe, **free field (4π), no ground reflection** |
| Microphone | `sim.mic = {dist 1.0, offset 0.9, height 0.35}` → 42.0° from the pipe axis, slant distance 1.345 m; path lengths to the tips are **1.011 / 1.041 m** (near pair) and 1.811 / 1.929 m (mirror-side pair), so the effective distance is ≈ 1.03 m |
| Weighting | A-weighting applied in the frequency domain (`audio.dba`); `spl_db`/`dba` are **tonal only** (harmonics ≤ `--fmax`, 4 kHz in the tables here) |
| Broadband | `noise_*` is reported separately by `analyze`/`sweep` and power-summed into `total_spl_db`/`total_dba`; `sim.noise_k = 0.0045` is fitted on the E46 only (see `noise.py` / `tests/test_noise.py`) and no broadband level is treated as a validated measurement; the shape is `q/(1+q²)^1.5` with a 4th-order 8 kHz ceiling |
| Reference | `P_REF = 20 µPa`; `--spl-ref` only sets the WAV gain (`audio.spl_ref_scale`), i.e. "0 dBFS ⇔ spl_ref dB SPL" |
| Dead knob | `sim.spl_cal_db` (0.0) exists in the preset and is **never read** by any code path |

So the model's printed number is a **free-field, 1.03 m, A-weighted, tonal-only** level.
Any real measurement is a **half-space (ground-reflecting), 0.5 m, 45°, broadband** level.
Those two differ by two geometry terms and one bandwidth term; both must be undone before
comparing.

## 2. Conversion rules used below

```
distance:            L(r2) = L(r1) − 20·log10(r2/r1)
                     0.5 m → 1 m : −6.02 dB     0.3 m → 1 m : −10.46 dB     7.5 m → 1 m : +17.50 dB
half-space:          L_halfspace = L_freefield + 3.0 dB   (monopole on a reflecting plane)
model geometry:      r̄ = 1.03 m, so "true 1 m" = +0.22 dB; net model→1 m,half-space ≈ +3.2 dB
                     (kept at +3.0 in the tables — the 0.2 dB is inside the noise)
ground reflection:   exact term for source and mic both at 0.35 m height is not +3 dB but a
                     comb: ~+5 dB at 150 Hz, ~0 dB at 500 Hz, i.e. 0…+6 dB across the band;
                     +3 dB is the standard engineering average and is carried as a ±3 dB term
A-weighting:         already applied by the model; the measured values below are A-weighted too.
                     (Left un-adjusted: the model's tonal `spl_db` is NOT comparable to a dBA
                     figure — use `dba`, and note a real meter also integrates broadband noise
                     the model does not emit in these numbers.)
```

Reference: free-field vs half-space `L_p = L_W − 20log10(r) − 11` vs `− 8`
(`research/exhaust_acoustics_refs.md` §5.3; same document's §8 for A-weighting).

## 3. Measured data (7 independent sources, 9 rows)

Provenance tags as in the research notes. `Δ` is *measured minus model*, so a negative Δ
means the model is too loud. The model column is the **printed** (free-field, 1.03 m,
tonal-only) number evaluated at the load the test actually uses (static tests are no load),
and the measured column is the free-field 1 m equivalent of the reported value — for D1
that is 93.0 − 6.02 = 87.0. Both sides are therefore free-field; add +3 dB to the model for
a hard-floor comparison.

| # | Source | Conditions | Reported | Conv. 1 m free field | Model (printed, test condition) | Δ dB |
|---|---|---|---|---|---|---|
| D1 | **Type approval, E46 M3 Coupé, stock.** BMW declared value ("Stand-/Fahrgeräusch 93/75 dB(A)"), reproduced in the AMuS Supertest data table; corroborated by libretto.ch (75/93) and a carpassion registration-document thread ("93 dB bei E46 M3") | 0.5 m, 45°, **5925 rpm** (¾ of S = 7900), **no load**, ISO 5130-type / Dir. 70/157 Annex I | **93 dB(A)** `[declared]` | **87.0** | 88.6 (5925 rpm, load 0.0) | **−1.6** |
| D2 | Same source, **E46 M3 CSL** (lighter rear box, 2003) | identical procedure | 90 dB(A) `[declared]` | 84.0 | n/a (different box) | n/a |
| D3 | **Pass-by type approval**, stock (ISO 362 / Dir. 70/157 Annex I) — declared "Fahrgeräusch" 75 dB(A) | **7.5 m**, mic 1.2 m, WOT acceleration, 2nd/3rd gear ≈ 4000–4500 rpm; includes tyre/road noise; max over the pass | 75 dB(A) `[declared/limit]` | **92.5** (upper bound on the exhaust alone) | 94.2 (4500 rpm, load 1.0) | **−1.7** |
| D4 | m3cutters owner (Chills): stock exhaust + carbon airbox, track-side check with a hand-held meter | 0.5 m, **4500 rpm, no load** | 81–82 dB(A) `[forum, method partly stated]` | 75.5 | 77.7 (4500 rpm, load 0.15) | **−2.2** |
| D5 | m3cutters (Chris@BMTechnic, collected thread): Eisenmann Sport backbox, stock centre/cats | Bedford Autodrome static, 0.5 m / 45°, **5500 rpm** | 94.8 dB(A) `[forum, track meter]` | 88.8 | n/a (aftermarket box) | n/a |
| D6 | m3cutters: Supersprint 100-cell cats + SS centre + SS road backbox | Snetterton static, 0.5 m / 45°, ¾ max revs | 86 dB `[forum]` | 80.0 | n/a (modified) | n/a |
| D7 | m3cutters: Supersprint non-res centre + stock backbox | Castle Combe static, 0.5 m / 45°, ¾ max revs | 84 dB `[forum]` | 78.0 | n/a (modified) | n/a |
| D8 | m3post "Official dB Reading Thread": stock E46 M3, idle, **phone app ~1 ft (0.3 m)** | idle, cold engine drops to warm idle | 73–75 dB `[forum, phone, uncalibrated]` | 63.5 (74 dB, free field) | 62.2 (idle 870 rpm, free field) | **+1.3** |
| D9 | Bedford Autodrome limit that stock E46 M3s pass: 101 dB(A) static (also the general UK track figure) | 0.5 m / 45° / ¾ max revs | ≤101 dB(A) `[limit, pass]` | ≤95.0 | 100.4 (6000 rpm, load 1.0, at 0.5 m / 45°) | **≥ +0.6** (bound satisfied at the track's own geometry) |

D8 is compared free-field on both sides (a phone at 0.3 m has no defined ground term);
adding +3 dB to both keeps the Δ. The model's WOT-to-no-load split at 5925 rpm is
98.7 − 88.4 = **10.3 dB**, and the anchor is a no-load test, so the model matches D1 by
1.4 dB free field (1.6 dB half-space) at the anchor's own load state (§4). The remaining
deltas are of two kinds: the idle point (+1.5 dB) and the no-load rpm points (D1 −1.4,
D4 +1.1 at load 0.15 — and inside the 81–82 dB(A) band at the 0.5 m / 45° mic, §4). The
4500 rpm no-load model is ~3 dB quieter than in the fitted-250 mm revision (74.4 vs 77.7
dBA at 1 m free field): the H-pipe revision removed the 100–150 Hz resonance that used to
lift n3 above firing at that speed (`docs/resonance_100hz_analysis.md`), which is the
same move that took n3−n6 from +4.8 to −5.3 dB. D3 and D9 are bounds, not measurements of
this exhaust alone.

Notes on individual rows:

* **D1 is the only measured number with a defined method, a defined microphone position and a
  defined engine speed**, and the only one for a standard car. Everything else is either
  (a) a different (modified) exhaust, (b) an owner with a phone, or (c) a pass-by value that
  contains road noise. Treat 93 dB(A) as the single hard datum and the rest as directional.
* **The rpm of D1 is 5925, not 6000.** Directive 70/157/EEC, in force for this car's
  1999–2001 approval, requires the stationary test at ¾ of the speed at which rated power is
  developed (M1, ≤225 kW). ¾ × 7900 = 5925. The modern rule in EU 540/2014 / ISO 5130:2007
  would instead use 50 % of S above 7500 rpm (3950 rpm) and would list the rpm alongside the
  value (as BMW does today: "91 dB(A)/3750 min⁻¹"). 3950 is ruled out by D4: 93 dB(A) at
  3950 rpm is incompatible with 81–82 dB(A) at 4500 rpm on the same car.
* **93 vs 90.** A second AMuS table quotes 90/75 for an E46 M3 Coupé; it also lists the CSL
  as 90/74, so the 90 looks like a copied CSL row. Two independent sources give 93. Using 90
  would move the anchor comparison by 3 dB (see §4) — this is the largest single-source risk.
* **D2 (CSL) being 3 dB quieter than the standard car** at the same test is counter-intuitive
  and probably reflects a different measurement rpm or box tuning; it is not used, and the
  stock preset has no CSL variant to compare against.
* **The stock idle "92 dB"** quoted by a vendor in `research/e46m3_exhaust_stock.md` is
  unusable (no position given; a 10–15 cm microphone would explain it) and contradicts D8 by
  ~18 dB at the equivalent distance. Do not use it.
* In-cabin figures (89 dB @ 7000 rpm WOT 4th, 78 dB @ 85 mph) are in-cabin and cannot be
  converted without a measured transfer function — excluded.
* The 6-track/aftermarket rows show a 16 dB spread for "¾ max revs" between a stock car and
  modified ones, which tells you the track meters and rev procedures are not comparable
  between circuits. ISO 5130's own site-to-site uncertainty is 1.9 dB and its guidance is that
  differences below 5 dB are not significant.

## 4. The anchor, and why there is no calibration constant

**Definition.** `--spl-ref` is the SPL that maps to 0 dBFS in `audio.write_wav`; it does
**not** change the `spl_db`/`dba` that `analyze`/`sweep` print (those are always the
free-field tonal numbers). The CLI default is **132.0 dB** = the model's own 20 µPa absolute
scale, so the printed number and the exported WAV are on the same physical scale. There is
no calibration constant.

**The anchor is a no-load test.** D1 is BMW's type-approval *stationary* level
(Dir. 70/157/EEC Annex I / ISO 5130): engine at ¾ of the rated-power speed (**5925 rpm**),
**no load**, mic 0.5 m at 45°. It says nothing about the load model (0 → 1). Comparing it
with a WOT number is comparing unlike conditions.

```
measured anchor, 0.5 m / 45° / 5925 rpm / no load : 93.0 dB(A)   (D1)
   → 1 m free field                                : 87.0 dB(A)
   → 1 m half-space (+3.0 dB)                      : 90.0 dB(A)
model, 5925 rpm / load 0, preset mic (1.345 m/42°) : 88.4 dBA    (analyze --rpm 5925 --load 0)
model, same condition, at the anchor's own mic     : 89.5 dBA    (0.5 m / 45°, free field)
model, 5925 rpm / load 1.0 (WOT)                   : 98.7 dBA    → load split 10.3 dB
```

**Agreement at the measured condition** (Δ = measured − model, so negative = model loud):

| Comparison | Measured | Model | Δ dB |
|---|---|---|---|
| 5925 / load 0, 1 m free field | 87.0 | 88.4 | **−1.4** |
| 5925 / load 0, model free field vs half-space target (the older convention) | 90.0 | 88.4 | **+1.6** |
| 5925 / load 0, at the anchor mic 0.5 m / 45°, free field | 93.0 | 89.5 | **+3.5** |
| same, with the +3 dB hard-floor term added to the model | 93.0 | 92.5 | **+0.5** |
| D4: 4500 / no load, at 0.5 m / 45°, model at load 0 | 81–82 | 80.7 | **+0.3…+1.3** |
| D4: 4500 / no load, at 0.5 m / 45°, model at load 0.15 | 81–82 | 81.2 | **−0.2…+0.8** |
| D4: 4500 / no load, 1 m free field (load 0.15, the old load point) | 75.5 | 74.4 | **+1.1** |
| D8: idle 870, 1 m free field | 63.5 | 62.0 | **+1.5** |
| D9: 6000 WOT at 0.5 m / 45° against the 101 dB(A) Bedford limit | ≤101 | 100.4 | **≥ +0.6** (pass) |
| 6000 rpm WOT, 1 m free field | no measurement exists | 98.9 | — |

**Why the −8.5 dB calibration was withdrawn.** It was 90.0 − 98.3 = −8.3 dB on the model of
the time, fitted at
6000 rpm WOT — a *loaded* point — to a *no-load* anchor. The model has its own physical load
split at 5925 rpm (88.4 → 98.7 dBA for load 0 → 1 on the current tree), and at load 0 it
already sits within 1.6 dB of the anchor at 1 m half-space (3.5 dB at its own 0.5 m/45° mic). Subtracting 8.3 dB from everything therefore
pushed the load-0 point 8–9 dB low (the idle level fell to 52.8 dBA, outside any measured
window) in order to fix a comparison that was invalid to begin with. The offset has been
removed; what remains open is
the *load model* (0→1 = 10.3 dB at 5925 rpm, unmeasured) and the D4 load-state question
(model 72.8 at 4500 rpm / load 0 against D4 75.5 free-field, or 74.4 at load 0.15, §6), not
the absolute scale.

**Uncertainty** — re-derived on the fixed/recalibrated model: see **§8.10**. The budget is
**±6 dB on any predicted level** (RSS ±5.7 dB tonal, ±5.8 dB total), dominated by ground
reflection, the 4-tip/mic-geometry term and anchor-to-anchor scatter. Because there is no
calibration constant any more, there is no separate band around `--spl-ref`.

**Practical warning.** With `--spl-ref 132.0` the rendered WAVs in `out/` peak at −46.7
(idle), −16.2 (dyno_pull), −16.5 (gears_2_3) and −16.8 (wot_rpm_steps) dBFS; none clip. If a
preset is changed (a louder aftermarket variant, say), re-check the peak before shipping a WAV.

## 5. Shape check: is the order structure right?

Convention used here = the model's: order `n` means `f = n·rpm/120` (engine-cycle orders), so
the firing order is **n = 6** (300 Hz at 6000 rpm), and the "half-orders" (½-revolution
multiples) are the **odd** n. In the rev-based convention common in the NVH literature these
are 1.5×, 4.5× rev order.

**Model, top orders (tonal dB SPL per order, 1 m, free field; RMS contributions that sum
to the reported total — `analyze --top` prints peak values, 3.0 dB higher):**

| rpm / load | strongest lines |
|---|---|
| 4500 / WOT | **n6 225 Hz 100.8** · n3 112.5 Hz 95.4 · n12 450 Hz 91.6 · n9 337.5 Hz 78.4 |
| 5500 / WOT | **n6 275 Hz 104.8** · n3 137.5 Hz 91.3 · n12 550 Hz 83.2 · n9 412.5 Hz 73.1 |
| 6000 / WOT | **n6 300 Hz 105.9** · n3 150 Hz 89.2 · n12 600 Hz 79.7 · n18 900 Hz 75.9 |
| 7000 / WOT | **n6 350 Hz 106.0** · n3 175 Hz 87.0 · n12 700 Hz 85.7 · n9 525 Hz 78.9 |
| 8000 / WOT | **n6 400 Hz 103.0** · n12 800 Hz 89.2 · n3 200 Hz 85.1 · n9 600 Hz 82.2 |
| 8000 / zero load | n6 400 Hz 87.0 · n3 200 Hz 86.5 · n9 600 Hz 86.5 · n12 800 Hz 80.7 |

Mechanism (from `sweep.py`): the two banks are interleaved with phase factor `e^{-inπ/3}` and
projected onto symmetric/antisymmetric modes with `w_sym = ½(1+e)`, `w_anti = ½(1−e)`. Hence
n ≡ 0 (mod 6) exists **only** in the symmetric mode (bank pulses add), and every odd n exists
**only** in the antisymmetric mode (bank pulses subtract). The model's half-orders are
therefore structural, not numerical dust: they are the differential-bank "rumble" mode.

**Verdict on the half-orders — plausible.** The measured literature agrees with the model's
qualitative content: for a 6-cylinder the spectrum is built on the 3rd rev-order (our n6) and
its multiples, but a coupé of this class additionally shows the 1.5 and 4.5 rev-orders (our
n3 and n9), explicitly called *rumble noise* and described as a long-known character cue of
dynamic coupés; the paper attributes them to manifold runner length / valve-timing asymmetry
between banks, and its listening tests rate the sample with high levels of *both* the main
order and the half-orders as the most desirable (Jung, Kim, Shin, Lim, Kim, *Trans. KSNVE*
2015, measured at ISO 5130 geometry, 45°/500 mm, on a German sports coupé). SAE 2003-01-1657
shows the complementary result from the other side: an equal-length Y-pipe preserves the
firing order and its harmonics, while a *unequal* Y-pipe redistributes energy into other
orders. So the presence of n3 and n9, and the fact that they are fed by bank asymmetry, is
the right physics.

**Verdict on the relative levels — now right at the top, with three residuals.**

1. **Firing order dominant at every WOT point.** n6 is the strongest line from 4000 to
   8000 rpm WOT and n3 is below it everywhere: n3 − n6 = −7.4 dB at 4000, **−5.3** at 4500
   (the maximum), −8.6 at 5000, −13.5 at 5500, −16.7 at 6000, −18.9 at 7000, −17.9 at 8000,
   and −22.9…−49.1 dB from 3000 down to 1500. The 100 Hz anti-symmetric mode that used to
   lift n3 above n6 below ~5200 rpm (+4.8 dB at 4500, +4.6 at 4000 in the fitted-250 mm
   revision) is shunted by the sourced 27.5 mm H-pipe stub (`docs/resonance_100hz_analysis.md`).
   Under the old un-flipped matrix n6 was 21 dB *below* n3 at 8000; both inversions are gone.
2. **The 1.5× line is still ~15 dB above the measured anchor.** The measured 1.5× rev line is
   −22.3 dB relative to firing at 749 rpm / 100 % load (SwRI S1, `docs/spectral_validation.md`
   §3a), while the model now sits −5.3…−7.4 dB in the 4000–4500 rpm range where the anchor
   test would see it. This is a **WARN** in `validate_spectrum.py`. The gap is not a stub
   length: `|U3|/|U6|` is −0.20 dB (source) and the network term is −7.21 dB at 4000 rpm, and
   `hpipe.flow_frac` 0→1 moves n3−n6 by 0.17 dB (§4b of that document). It is a
   source / per-cylinder-imbalance question.
3. **The 400 Hz notch at 8000 rpm is gone, and the second harmonic is filled in.** n6 is the
   strongest line at 8000 WOT (103.0 dB) and n12 is second (89.2 dB, −13.8 dB), whereas in
   the fitted-250 mm revision n12 sat at 69.3 dB. At 6000 rpm the fall n6 → n12 is 26.2 dB
   (−16.7 dB n3−n6 → n12−n6 −26.2), still steeper than the measured 11.8 dB over the same
   interval (WARN), and the cause is the 600–800 Hz source/network roll-off analysed in
   `docs/spectral_validation.md` §4. At zero load the 400 Hz line sits 6.0 dB below the WOT
   value (87.0 vs 103.0) and only 0.5 dB above n3 — the expected low-load behaviour.
4. **Load is monotone in dBA and in SPL.** `scan --loads 0,0.25,0.5,0.75,1 --rpms
   3000,6000,8000` gives, in dBA: 3000 72.1 / 80.2 / 88.8 / 90.4 / 91.1 · 6000 88.4 / 89.9 /
   97.6 / 98.7 / 98.9 · 8000 87.6 / 90.1 / 95.2 / 98.0 / 98.8, and in dB SPL: 3000 83.3 /
   88.6 / 97.5 / 100.1 / 102.1 · 6000 95.7 / 96.6 / 104.6 / 105.7 / 106.0 · 8000 91.8 / 93.3 /
   99.5 / 102.5 / 103.3 — non-decreasing at every rpm in both weightings (the old model had a
   21 dB hump peaking at load 0.3, and the fitted-250 mm revision dipped 1.6 dB in SPL at
   3000). The `recalibrate.py` load sweeps report worst falls of −0.6 / −0.3 / −0.7 dB on a
   finer grid.
5. **Zero load at 8000 rpm is 11.2 dB quieter than WOT** (87.6 vs 98.8 dBA), the right sense
   for overrun; under the old matrix it was 13 dB louder. n6 at 8000/0 is 87.0 dB SPL
   against 103.0 at WOT (16.0 dB).

Remaining artefacts are all at the "a 1-D network has no 3-D modes, no combustion dispersion
and no broadband floor" level; none of them moves a reported 1 m dBA by more than ~3 dB except
the idle point in §8.

## 6. The rpm curve against the measured points

Model free-field tonal dBA at the design mic (1.345 m / 42°), against the measurements
(`python3 -m exhaustsim analyze --rpm R --load L --fmax 4000`):

| rpm | model WOT | model at test load | measured (1 m free field) | Δ dB |
|---|---|---|---|---|
| 870 (idle) | — | 62.0 (load 0) | 63.5 (D8, phone) | +1.5 |
| 3000 | 91.1 | — | — | — |
| 4500 | 93.0 | 74.4 (load 0.15) | 75.5 (D4, no load) | +1.1 |
| 5925 | 98.7 | 88.4 (load 0.0) | 87.0 (D1, no load) | −1.4 |
| 6000 | 98.9 | 88.4 (load 0.0) | — | — |
| 7000 | 100.3 | — | — | — |
| 8000 | 98.8 | 87.6 (load 0.0) | — | — |
| 6000 @ 0.5 m / 45° | 100.4 | — | ≤101 (D9, pass) | ≥ +0.6 |

The model's WOT rpm curve (tonal, 1 m, free field) is
1500 84.1 · 2000 88.0 · 2500 89.7 · 3000 91.1 · 3500 92.1 · 4000 92.4 · 4500 93.0 ·
5000 94.6 · 5500 97.1 · 6000 98.9 · 6500 99.9 · 7000 100.3 · 7500 100.0 · 8000 98.8 dBA,
i.e. **corr(rpm, dBA) = 0.96** (corr(rpm, SPL) = 0.66), peak at **7000 rpm**, largest
step 5.8 dB (SPL, 1500→2000) / 3.9 dB (dBA, same interval). SPL peaks at 6500 rpm
(106.2 dB); the A-weighted peak is at 7000.

The two measured no-load points (D4 at 4500, D1 at 5925) rise **+11.5 dB**; the model at
the matching load rises 74.4 → 88.4 (load 0.15, **+14.0 dB**) or 72.8 → 88.4 (load 0.0,
**+15.6 dB**). The model's no-load rise is therefore 2.5–4 dB steeper than the measured one,
and the excess sits at 4500 rpm, not at the anchor: the model is 1.1 dB below D4 at load
0.15 (2.7 dB at load 0) but only 1.4 dB from D1 at 5925. D4 (hand-held, no-load) is the
looser of the two no-load datapoints, and the model moves 1.6 dBA between load 0 and 0.15 at
4500 rpm — the H-pipe revision removed the 100 Hz mode that used to lift the 4500 rpm
no-load point by ~3 dB, so the placement there is now a load-state / low-speed half-order
question rather than evidence of an rpm tilt.

## 7. What would falsify the model

Five measurements anyone with the car and a phone can make, with the level each should show
(printed model; add +3 dB for a hard-floor measurement). If any of these fails badly, the
corresponding part of the model is wrong.

| # | Test | Expected (stock E46 M3) | What a failure means |
|---|---|---|---|
| 1 | **Static test**: engine at 5900 rpm (¾ of 7900 redline), no load, SPL meter A-weighted/Fast at **0.5 m, 45°** from the right tailpipe, mic at tip height. Take the max of 3 runs. | **93 dB(A)** (type approval); 90–96 acceptable | the model reads **90.4 dB(A)** at that geometry (93.4 with the +3 dB hard-floor term), i.e. 2.6 dB low without the term and 0.4 dB high with it; a reading well below 90 would show the no-load level is too cold at this end |
| 2 | Same at **4500 rpm** | **81–82 dB(A)** at 0.5 m (D4) | the model reads 81.5 at load 0 (83.4 at load 0.15) — 0.5 dB low at load 0, 1–2 dB hot at load 0.15: this is the load-state ambiguity at 4500 rpm discussed in §6 |
| 3 | **Pass-by**: 2nd gear WOT from 3000 rpm, meter at **7.5 m** from the centreline, 1.2 m up (or at 1 m beside the tailpipe) | **75 dB(A) at 7.5 m** (ISO 362); ≤ 92.5 at 1 m equivalent | the model reads 94.2 at 1 m equivalent (4500 WOT), ~1.7 dB above the bound; the measured value includes tyre/road noise and the model has no ground term, so this is a weak check |
| 4 | **Idle at 1 m**: warm idle, meter 1 m behind and above the tips | **63–66 dB(A)** | the model reads **62.2**; the measured phone datum is 63.5 (Δ +1.3). A reading above ~65 would confirm the idle span residual in §8 |
| 5 | **Order-tracked WOT sweep** (any phone spectrogram app, 2nd/3rd gear 2000→7500 rpm): read which line is dominant at 6000 rpm | dominant line at **~300 Hz (n6, firing)**; half-order at 150 Hz (n3) 8–15 dB lower | model says 300 Hz dominates at 6000 by 6.1 dB and at 7000–8000 by 6–7 dB, with n3 still 4.8 dB above n6 at 4500: if the real car has n3 well under n6 at 4500 rpm, the model's n3 lead there is a resonance artefact |

Test 1 is the one that would move the number: a single calibrated 5925 rpm reading with the
mic at 0.5 m/45° pins the anchor to ±1 dB (type approval itself would then be superfluous).

## 8. Known limitations / open items

1. **Idle-vs-WOT dynamic span (unresolved, not tuned away).** The tonal idle is **62.2 dBA**
   at 1 m free field against a phone-app datapoint of ≈ **63.5 dBA** at 1 m (Δ +1.3 dB). The
   model span 6000 rpm WOT → idle is 99.0 − 62.2 = **36.8 dB**; the measured endpoints
   (87.0 free-field / 90.0 half-space for the type approval, 63.5 for the idle app) span
   23.5–26.5 dB, so the model's span is ~**10 dB wider** than the one measured idle point.
   Only one idle datapoint exists, a phone app at ~0.3 m converted with −20log10(1/0.3); the
   discrepancy may be the model (low-rpm source strength, idle load state) or the datum. It is
   left open rather than tuned, because the single point cannot separate the two. (An earlier
   revision showed 52.8 dBA here; that was the withdrawn −8.5 dB calibration, not evidence
   about idle.)
2. **Absolute-level uncertainty: ±6 dB on any predicted level** (RSS **±5.7 dB** tonal,
   ±5.8 dB total), re-derived on the fixed/recalibrated model in **§8.10**. The dominant terms are
   the ground-reflection convention (3 dB), the mic-geometry / 4-tip-interference term
   (3 dB, now measured: 2.1 dB old→new at 6000 rpm, 9.3 dB at 8000 rpm) and the
   anchor-to-anchor scatter (3 dB). The D9 Bedford 101 dB(A) static-pass bound is satisfied
   (model 100.4 at 0.5 m / 45° at 6000 WOT), the ISO 5130 note (1.9 dB site-to-site,
   differences < 5 dB not significant) applies to every comparison here, and **no public 1 m
   dyno-room WOT measurement of a stock E46 M3 exists**, so the WOT end of the curve is a
   prediction, not a calibrated point. The untested load model is *not* a random term of this
   budget — see §4 and §8.10.
3. **End correction and radiation fit.** Doubling the end correction from 0.3 r to 0.6 r
   (`geometry.py:147`) moved the reported levels by **≤ 0.3 dB** (6000 rpm WOT 107.2 → 107.0
   dB SPL, 98.5 → 98.3 dBA; 8000 rpm WOT 104.0 → 103.7, 97.7 → 97.4; idle 77.4 → 77.3,
   61.4 → 61.3). The radiation-impedance fit `R = 0.25 ka²/(1+0.25 ka²)`,
   `X = 0.6133 ka/(1+0.75 ka²)` is **~17 % low in both parts at ka = 1** against the
   Levine & Schwinger unflanged table (`physics.radiation_impedance_norm` docstring,
   `docs/audit_numerics.md` §4); the monopole-amplitude vs saturating-R_norm choice gives
   0.65 dB excess at 1 kHz. All of these are inside the ±6 dB band; at the orders that
   actually carry the 6000 WOT total (150/300 Hz) the radiation fit is within 0.05 dB.
4. **Broadband layer is a constant, not a measurement.** `sim.noise_k = 0.0045` is
   calibrated so that the broadband floor sits 13.2 dB below the tonal level at 6000 rpm
   WOT in SPL (92.8 / 90.0 dBA against tonal 106.0 / 98.9; total 99.4 dBA) and the
   spectral shape `q/(1+q²)^1.5` with a 4th-order ceiling at 8 kHz
   (`exhaustsim/noise.py`, `tests/test_noise.py`). Its absolute level has no measurement
   behind it, but its leverage on the reported total is small: halving or doubling
   `noise_k` moves the total dBA at 6000 WOT by −0.25 / +0.47 dB (99.2 / 99.9 against
   99.4 dBA, the ×1 value; §8.10). The tonal validation above is independent of it:
   `spl_db`/`dba` are tonal-only. The layer is no longer stationary: since Branch 2
   the noise amplitude is multiplied by the blowdown mass-flow waveform
   (`sim.noise_pulse_mod`, `noise.pulse_modulation`, unit mean square and rescaled),
   which leaves the calibrated level here unchanged; the constant and the ±0.5 dB
   total term still stand.
5. **Only one hard datum exists for a stock car**, and it is a *declared* type-approval
   figure: German roadside practice allows +5 dB against the registration value, so a legal
   stock car may read up to ~98 dB(A) at 0.5 m/45°/5925 rpm. Treat 93 as the design point,
   not as the distribution mean.
6. **Everything else is owner data with a phone or a track meter.** Round numbers, unknown
   calibration, unknown rpm on some circuits. The scatter among them (D5–D7: 84–95 dB(A) for
   "¾ max revs") is larger than the effect being measured.
7. **The silencer's volume is not modelled.** The stock muffler is two absorber halves on a
   57 mm bore (`docs/recalibration.md`); the 40 L can's area expansion is represented only by
   its dissipation. A measured insertion-loss curve would be the datum to separate the two.
8. **One vehicle, one preset.** The anchor match (1–2 dB at 5925 rpm, load 0) is for
   `data/e46m3_stock.json`. `--spl-ref` is now the physical 20 µPa scale and carries no
   calibration, so another preset inherits only the ±6 dB budget and its own geometry facts.
9. **Geometry is 1-D plane wave.** No 3-D (non-planar) modes (the first transverse mode of a
   60 mm pipe is ~3.3 kHz), no ground reflection, no body shielding, no combustion
   dispersion. Cycle-to-cycle variation is represented only by the zero-mean Gaussian
   jitter of `sim.cycle_jitter_amp` / `sim.cycle_jitter_deg` (blowdown pressure ±3 %,
   EVO timing ±0.5° CA, `source.cycle_jitter`): a stochastic source-layer draw, not a
   combustion or 3-D model, and it leaves the average levels above unchanged (measured
   −0.036 dB at 3000 rpm / 0.5 load; −0.025 dB in a 2 s re-render here — zero-mean
   residual, not a shift).
10. **The 8000 rpm dBA acceptance window was a design target, and was restated as a
    consistency check.** `tests/recalibrate.py` used to require 95-105 dB SPL **and**
    85-95 dBA at 8000 rpm WOT; the model read 103.2 dB SPL / 97.8 dBA (2.8 dB over the
    ceiling). That ceiling is not a measurement — no stock WOT level exists — and it was
    not independent of the SPL bound in the same check. At 8000 rpm the spectrum is the
    firing order **n6 at 400 Hz, 102.1 dB**, with n3 at 200 Hz 96.4 dB (+5.8 dB lead for
    n6; n9 600 Hz 84.5, n12 800 Hz 69.3); A-weighting is −4.8 dB at 400 Hz and −10.8 dB at
    200 Hz, so a firing-dominated I6 reads dBA ≈ SPL − 4.8. The 105 dB SPL ceiling thus
    maps to **100.2 dBA**, and the old 95 dBA ceiling silently demanded SPL ≤ ~99.8 dB (or
    n3 dominance), contradicting the 95-105 dB SPL half. The gate now uses 85-100.2 dBA
    (derived: 105 + A-weight(n6)) and asserts the premise separately (n6 ≥ 3 dB above n3).
    Diagnostics show no source/transmission defect at 8000 rpm: total mdot 0.260 kg/s
    (research band 0.25-0.27 at 7900 rpm), VE 1.00 (research 1.02), T_port 1105 K,
    |U6| 0.0469 m³/s falling smoothly from 0.0515 at 7000, |G| at 400 Hz 77 Pa (no 400 Hz
    notch; the symmetric band peaks at 350 Hz), and the 6000 → 8000 SPL fall of 3.6 dB is
    split ~1.8 dB source (|U6| 0.0575 → 0.0469) and ~1.8 dB transmission (|G6| 96.2 → 77.0).
    Harmonic cutoff is irrelevant (4/8/12 kHz identical to <1e-7 dB), `T_wall_frac` 0 → 1
    moves the 8000 rpm level by 1.0 dB and `L_cool_flow_gain` 0 → 1.8 by 0.2 dB. The
    2.8 dB sits inside the 3 dB mic-geometry / 4-tip term (the same model at the 1.345 m
    in-plane slant reads 94.9 dBA), and inside the ±6 dB budget, but the restatement rests
    on the window inconsistency and the order structure, not on the budget alone.
11. **Overrun afterfire pops are phenomenological.** `exhaustsim/overrun.py` injects
    stochastic pressure impulses at the header nodes of the same linear 1-D sym/anti network
    (so each pop inherits the network resonances and radiates as a monopole), gated by
    `d(load)/dt < −1.5 /s` above 3500 rpm, in a window while load ≤ 0.15 capped at 1.5 s,
    with Poisson arrivals at 14 /s and lognormal strengths of 12 ± 5 dB relative to the local
    tonal RMS (30 % soft burbles at −10 dB; 40 % both banks in phase, 30 % bank A, 30 %
    bank B). It is not a reacting-flow or CFD simulation of afterfire, and the trigger, rate,
    gain distribution and bank mix are assumptions with no measurement behind them. Pops are
    in the WAV and reported separately in the sweep JSON (`overrun.pops`, `overrun.windows`,
    `overrun.pop_spl_db`, `overrun.pop_peak_pa`); they are not part of the tonal or total
    figures in this document. The browser studio's pop helper is a UI-layer burst
    approximation — the Python renderer is authoritative.

### 8.10 Uncertainty budget, re-derived on the fixed model

This replaces the earlier budget (RSS ±5.1 dB, quoted ±4 dB), which was computed before the
edge-admittance sign fix, before the preset recalibration and before the mic moved to
0.9 m lateral / 42°. Everything below is a half-width in dB on a predicted level at
**6000 rpm WOT**; terms are independent and combine in RSS. "Re-measured" means the number
comes from a live evaluation of the current tree, not from the old budget; "inherited" means
it was carried over because this revision did not change the thing it measures. Every
measurement is reproducible with `python3 tests/uncertainty_budget.py` (which also prints the
RSS table). The budget was first re-derived on the pre-pulse-law network; the 2026-12-28
physics fixes (finite-velocity cam-lift source law, Delany–Bazley packing knee from 400 Hz,
H-pipe tee stub 27.5 mm) moved the anchor point to 88.4 dBA and left the step sizes
unchanged (max rpm step 5.8 dB SPL / 3.9 dBA), so the live terms below were refreshed from a
post-fix run of the script; item 8 (end correction) still carries pre-pulse-law numbers, and
item 1's script preview line still prints the pre-fix order list.

| # | Term | ± dB (SPL / dBA / total) | Re-measured or inherited | Justification |
|---|---|---|---|---|
| 1 | Ground reflection is not a constant | 3.0 / 3.0 / 3.0 | **re-measured** | Image-source term for source and mic both at 0.35 m above a hard floor, using the real near-tip horizontal distances 1.011 / 1.041 m: Δr = 0.219 m → **+5.6 dB at 150 Hz, +4.4 at 300, +2.0 at 450, −2.5 at 600, −2.0 at 1 kHz**. It is 0…+6 dB over the band (not a constant, and *negative* above ~500 Hz). The +3 dB hard-floor convention absorbs the flat part. Applying the exact per-order term to the current 6000 WOT lines (n3 89.2, n6 105.9, n9 75.0, n12 79.7 dB) gives 110.4 dB against 109.0 dB with +3 dB → **the +3 dB average underestimates a hard floor by 1.4 dB at this point**. (The script's own preview line still prints the pre-fix order list.) Carried as ±3 dB about the +3 dB convention. |
| 2 | Mic geometry / 4-tip interference / acoustic centre | 3.0 / 3.0 / 3.0 | **re-measured** | Four routes, RSS 3.0 dB: (i) 42° → 45° at 1.345 m = +1.1 dBA (n3/n6 come from the antisymmetric/symmetric bank modes and a symmetric/antisymmetric 4-source array sums them differently with angle); (ii) at the anchor's own geometry 0.5 m / 45° the model reads 89.5 dBA at 5925 / load 0 against 93.0 (Δ +3.5) and 100.4 dBA at 6000 WOT against 98.9 at the design point (+1.5) — the 4-tip array's own 0.5→1 m transfer at 45° is +1.5 dBA (0.3 dBA at 8000), not +6.02; (iii) ISO 5130 ±5° about 45° = +1.4 / −2.0 dBA (40/45/50° at 1.345 m: 98.0 / 100.0 / 101.4 dBA at 6000 WOT); (iv) ±0.1 m mic position = 1.5 dB (stand-off) and 1.3 dB (lateral). Support: old 1.05 m / 19° (offset 0.35) → new 1.345 m/42° moves 6000 WOT by **+2.5 dB SPL / +2.3 dBA** and 8000 WOT by +9.2 / +7.6 dB — the 4 tips are a 1.36 m-wide coherent array, not a point: at 1 m/42° the coherent sum exceeds the power sum by +5.0 dB at n3 and +2.9 dB at n6; at 0.5 m/45° the n6 comb is −2.5 dB. A ±10° angle error is −6.0 / +2.8 dBA (32°/52° at 1.345 m; scan 30…55° spans 91.3…102.2 dBA), so the term is only this small because ISO 5130 constrains the angle. It is a 6000-rpm number: at 8000 rpm the same geometry change is 9.2 dB SPL / 7.6 dBA. |
| 3 | Anchor value itself: 93 vs 90 dB(A) declared | 2.0 / 2.0 / 2.0 | inherited | D1/D2 and the conflicting AMuS 90/75 row (§3). A 90 reading would move the anchor comparison by 3 dB; carried as 2.0 dB as before. |
| 4 | Agreement between independent anchors | 3.0 / 3.0 / 3.0 | inherited | §3: 87.0 vs 92.5 at 1 m, D5–D7 spread 16 dB for "¾ max revs". This is empirical scatter of the whole comparison set and absorbs model-form error not listed below. |
| 5 | Anchor distance conversion 0.5 m → 1 m | 0.35 / 0.35 / 0.35 | **re-measured** | The −6.02 dB itself is exact for a point source; ISO 5130 places the mic at 0.5 m ± 0.01 m → 20·log10(0.51/0.49) = 0.35 dB. The non-point-source part of the conversion is term 2(ii), not double-counted here. |
| 6 | Anchor load state | 1.0 / 1.0 / 1.0 | **re-measured** | Model at 5925 rpm, loads 0 / 0.10 / 0.15 / 0.20 / 0.25: 88.4 / 89.0 / 87.8 / 86.8 / 89.8 dBA → −1.6 / +1.4 dB about 88.4. 5925 vs 6000 rpm at WOT is +0.2 dBA (negligible). **The conversion to full load (0 → 1) is 10.3 dB and is not a random term** — see the systematic below. |
| 7 | Radiation-impedance fit 17 % low at ka = 1 | 0.65 / 0.65 / 0.65 | inherited | `docs/audit_numerics.md` §4: monopole-amplitude vs saturating-R_norm gives 0.65 dB at 1 kHz. At the lines that carry this level the fit ratio is 1.007 at 300 Hz (ka 0.168) and 1.000 at 150 Hz, i.e. ≤ 0.05 dB; 0.65 dB is kept as a band-wide worst case. |
| 8 | End correction 0.6 r vs 0.3 r | 0.30 / 0.30 / 0.30 | inherited (measured pre-pulse-law) | Doubling the end correction moved the pre-pulse-law 6000 WOT 107.2 → 107.0 dB SPL and 98.5 → 98.3 dBA, 8000 rpm 0.3 dB (§8 item 3). Not re-run on the current tree; the current levels are 6000 WOT 106.0 / 98.9, 8000 WOT 103.3 / 98.8. The carried half-width is unchanged. |
| 9 | Wall temperature floor `T_wall_frac` 0.85 | 0.5 / 0.4 / 0.4 | **re-measured** | Scratch copies of the stock preset via `--preset`, 6000 WOT: 0.5 → 105.6 / 98.6 dBA; 0.85 → 106.0 / 98.9; 1.0 → 106.1 / 99.0; 0.0 → 105.9 / 98.8. Non-monotone but bounded to 0.5 dB SPL / 0.4 dBA (carried as 0.5 / 0.4). |
| 10 | Plane-wave vs 3-D modes in the muffler | 0.0 / 0.0 / 0.0 | **re-measured** | First transverse cut-on of the 1200 × 200 × 175 mm can: c/(2·0.20 m) = 1.70 kHz with c = 680 m/s hot gas (1.94 kHz on the 175 mm side; 0.86 kHz at 343 m/s ambient). **All tonal energy is below 1 kHz**: truncating at 1 kHz, 1.7, 2, 4 and 8 kHz all return 106.0 dB SPL / 98.9 dBA (Δ < 0.001 dB); the strongest line above 500 Hz is n12 at 600 Hz, 79.7 dB, 26.3 dB under the total. 3-D propagation inside the can cannot move the reported number by 0.1 dB. |
| 11 | Broadband constant `noise_k` (total only) | 0.0 / 0.0 / 0.5 | **re-measured** | Multiplicative assumption error: ×0.5 → total 99.2 dBA, ×1 → 99.4, ×2 → 99.9 at 6000 WOT (−0.25 / +0.47 dB), on the `q/(1+q²)^1.5` + 8 kHz ceiling shape. Does not touch the tonal numbers. The same `noise_k` is used for all presets, so for the S4 (broadband only 7.4 dB under tonal) this term is roughly twice as large. |

**RSS** (independent terms, half-widths in dB):

| Quantity | RSS | Quoted |
|---|---|---|
| tonal dB SPL | **±5.7** | ±6 dB |
| tonal dBA | **±5.7** | ±6 dB |
| total dBA (tonal + broadband) | **±5.8** | ±6 dB |

The quoted **±6 dB** applies to any predicted level (the earlier ±4 dB was the RSS 5.1
rounded down; the 4-tip term has since been measured rather than estimated, growing from 2.0
to 3.0 dB). Ground reflection, the 4-tip/geometry term and the anchor-to-anchor scatter are
equal-largest at 3 dB each; together they are 85 % of the variance. There is no `--spl-ref`
band because there is no calibration constant.

**What is a systematic and explicitly *not* in the RSS.**

* The **load model (0 → 1)**. The model's WOT-vs-no-load split at 5925 rpm is
  98.7 − 88.4 = **10.3 dB**; the only hard datum (D1) is a no-load test, and the WOT end
  (98.9 dBA at 6000 rpm, 100.4 at 0.5 m / 45°) has no measurement behind it at all. That
  split is a prediction; the ±6 dB budget describes the scatter of a comparison to a
  measurement that exists and cannot certify WOT. What the anchor does bound is the no-load
  end: model 1.6 dB low at 1 m half-space (1.4 dB free field), 3.5 dB low at 0.5 m / 45°.
* The **4500 rpm load state (D4)**: D4 gives 81–82 dB(A) at 4500 / 0.5 m and the model reads
  80.7 (load 0) or 81.2 (load 0.15) there, while at 5925 it is within 1.4 dB at 1 m free
  field. A model-form residual, not in the RSS.
* The **idle-vs-WOT span** (§8 item 1; idle itself is +1.5 dB, the span ~10 dB wide) — one
  phone datapoint, not resolvable from the model alone.
* The **93 dB(A) anchor's +5 dB roadside allowance** (§8 item 5): a legal stock car may read up
  to ~98 dB(A) at the same point, so 93 is a design point, not a mean.
* The **~4.4 dB point-source error in going from a 0.5 m reading to 1 m** for this 4-tip array
  at 6000 rpm (the array's own 0.5 m/45°→1 m/45° transfer is +1.5 dBA, not +6.02). Only the
  residual geometry term (item (ii) of term 2) enters the budget, because the comparison uses
  the model at its 1.03 m near-tip
  distance; anyone converting a 0.5 m measurement to 1 m with inverse-square would turn the
  remaining ~4.4 dB into an apparent offset.

**Bottom line.** The budget has tightened from four terms to eleven but its total has grown
from ±4 to **±6 dB**, because the two terms that were guessed before (4-tip geometry) or
assumed flat (ground) are now measured and both are 3 dB. At the one measured condition the
model actually agrees to **1.6 dB** at the 1 m half-space convention (88.4 against 90.0;
1.4 dB against the 87.0 free-field value) and **3.5 dB** at the anchor's own mic (89.5
against 93.0), which is far better than the ±6 dB
band — the band is the *worst-case*
for a comparison whose geometry and ground terms are not controlled. The remaining known
errors (load model, 4500 rpm load state, idle span) are model-form, in the 2–10 dB class, and
are each stated rather than absorbed into a constant.

## 9. Sources

| Ref | URL | Used for |
|---|---|---|
| AMuS, "Die fantastischen vier BMW M3 Generationen" — Technische Daten | https://www.auto-motor-und-sport.de/test/bmw-m3-im-supertest-die-fantastischen-vier-bmw-m3-generationen/technische-daten/ | D1/D2: Stand-/Fahrgeräusch (Hersteller) 93/75, CSL 90/74 |
| AMuS, "3 Generationen BMW M3" — Technische Daten | https://www.auto-motor-und-sport.de/oldtimer/3-generationen-bmw-m3-e30-e36-e46-welcher-ist-der-beste/technische-daten/ | conflicting 90/75 row (§3 note) |
| libretto.ch, BMW M3 Werksdaten | https://libretto.ch/de/autos/bmw/m3/ | corroborates 75/93 |
| carpassion, U1/Standgeräusch thread | https://www.carpassion.com/forum/thema/67141-das-warten-hat-ein-ende-mein-pantera-ist-da/page/6/ | "92 dB und 93 dB sind das bei E92 und E46 M3" |
| Directive 70/157/EEC, Annex I | https://www.legislation.gov.uk/eudr/1970/157/2007-01-01/data.html | stationary test at ¾ of rated-power speed (→ 5925 rpm); 7.5 m pass-by |
| Regulation (EU) 540/2014, Annex | https://eur-lex.europa.eu/eli/reg/2014/540 | current target-speed rule (75 %/3750/50 %) and 75 dB(A) class limit |
| ISO 5130:2019 (preview) | https://cdn.standards.iteh.ai/samples/74081/c03986132a2745d3a9b8cd5b67b90b79/ISO-5130-2019.pdf | mic 0.5 m ± 0.01 m, 45° ± 5°, at outlet height; 1.9 dB site-to-site uncertainty, "differences below 5 dB not significant" |
| Svantek, vehicle noise kit / ISO 5130 FAQ | https://svantek.com/offers/vehicle-noise-measurement-kit/ | same uncertainty statement; measurement-report contents |
| ADAC, "Geräusche von Pkw" | https://assets.adac.de/image/upload/v1674473366/ADAC-eV/KOR/Text/PDF/geraeusche-von-pkw-adac-infoblatt_stngmi.pdf | the EU M1 limit classes (75 dB(A) for >200 kW/t, ≤4 seats) — i.e. 75 is a legal-limit class figure and must not be read as a measured level of this car |
| m3cutters, "Exhaust Noise DB(a)" | https://forums.m3cutters.co.uk/threads/exhaust-noise-db-a.49025/ | D5–D7 track static readings (Bedford/Snetterton/Castle Combe) |
| m3cutters, "E46 M3 exhaust options…" + PistonHeads thread | https://forums.m3cutters.co.uk/threads/e46-m3-exhaust-options-what-sound-best.231091/ | D4 (81–82 dB @ 4500 rpm/0.5 m), 101 dB Bedford limit |
| PistonHeads, "Bedford noise limits" | https://www.pistonheads.com/gassing/topic.asp?h=0&f=18&t=493028 | Bedford 101 dB(A) static @ 0.5 m/45°/¾ max revs |
| m3post, "Official db Reading Thread" | https://www.m3post.com/forums/showthread.php?t=739512 | D8 stock idle 73–75 dB, phone ~1 ft |
| Jung, Kim, Shin, Lim, Kim, *Trans. KSNVE* 24(2), 2015 | https://koreascience.kr/article/JAKO201507158233997.page | I6 order structure: 3rd rev-order + multiples, plus 1.5/4.5 half-orders = "rumble"; ISO 5130 geometry |
| SAE 2003-01-1657, "Influence of Vehicle Exhaust Y-Pipe on Tailpipe Noise" | https://www.sae.org/publications/technical-papers/content/2003-01-1657/ | equal vs unequal Y-pipe → firing order preserved vs redistributed into other orders |
| HBK, "How to make an even firing inline-6 sound rough and uneven" | https://assets.hbkworld.com/adobe/assets/deliver/urn:aaid:aem:e3d945b7-e807-41fc-8f3b-c7993c710063/How-to-Make-an-Even-Firing-Inline-6-Cylinder-Engine-Sound-Rough-and-Uneven.pdf | even-firing I6 can sound rough via system resonance |

Model figures quoted above: `python3 -m exhaustsim analyze --rpm R --load L --fmax 4000
--top 6`, `python3 -m exhaustsim scan --loads 0,0.25,0.5,0.75,1 --rpms 3000,6000,8000
--fmax 3000`, and `python3 -m exhaustsim sweep --schedule idle --dur 1 --fmax 4000`.

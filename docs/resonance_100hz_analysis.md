# The ~100 Hz bank-to-bank (n = 3) mode: identity, Q, damping budget, and the crossing-pipe defect

Scope: `exhaustsim/geometry.py` (`build_network`, `mode="anti"`), preset `data/e46m3_stock.json`,
4000 rpm / 100 % load unless stated.  Companion to `docs/spectral_validation.md` §4 (R4) and §5 (R5).
Reproduce with `scratch/budget_100hz.py` (Q, energy/dissipation budget),
`scratch/sens_100hz.py` (geometry sensitivity), `scratch/loss_sens.py` (damping sensitivity),
`scratch/analyze_100hz.py` (peak/Q of either mode).

**Headline.** The n = 3 line is the pure antisymmetric mode of the network
(`sweep._frame_transfer_single`: `w_sym = ½(1+e)`, `w_anti = ½(1−e)`, `e = exp(−i n π/3)`;
for n = 3, 9, 15 … `w_sym = 0`, for n = 6, 12 … `w_anti = 0`), so
`n3 − n6 = 20 log10(|U3|/|U6|) + 20 log10(|G_anti|/|G_sym|)` exactly,

| term | before | after |
|---|---|---|
| `\|U3\|/\|U6\|` (source) | +0.68 dB | +0.68 dB (untouched) |
| `20 log10(\|G_anti(100)\| / \|G_sym(200)\|)` | +7.89 dB (119.67 / 48.22) | +4.81 dB (83.87 / 48.22) |
| **n3 − n6 @ 4000 rpm** | **+8.57 dB** | **+5.49 dB** |
| **max(n3 − n6), 4000–4500 rpm** | **+8.57 dB** | **+5.66 dB** |

The network term was 3.1 dB too large because of a **geometry defect**: in the antisymmetric
half-model the crossing pipe was the *full* `hpipe.L` (0.250 m) instead of `L_h/2` (0.125 m).
The crossing pipe connects the two banks at the same axial station, so its symmetry plane is at
mid-length for *both* modes; the symmetric branch already did this, the antisymmetric branch did
not — it solved a system with a crossing pipe twice as long as the preset says.  This is the only
change made to the solver; §6 lists what it does to the gates.

The mode is **broad** (Q = 3.0, −3 dB width 37 Hz — wider than a 1/3-octave band at 100 Hz) and
its damping is dominated by the packing/perforate term `loss_a` in the catalyst and the crossing
pipe (77 %), with viscothermal wall loss at 21 %, junction resistances at 2 % and radiation at
0.2 %.  There is **no missing loss term**: the n3 − n6 ratio is insensitive to the loss level
(§4), so "damp it" is not a lever, and the residual +5.5 dB is a *geometric* statement about an
**unsourced** `hpipe.L = 250 mm` (§5).

---

## 1. What the mode physically is

`|G_anti(f)|` (Pa per m³/s at the mic, `compute_response` summed over the three in-phase bank
cylinders, signed tail sum) has one dominant maximum in 60–620 Hz:

| | before | after |
|---|---|---|
| peak frequency | 107.50 Hz | 108.75 Hz |
| level at peak (rel. 1 Pa/m³/s) | 42.01 dB, +8.04 dB over the band median | 39.45 dB, +9.69 dB over the median |
| −3 dB band | 87.0 – 131.8 Hz (44.75 Hz) | 93.2 – 130.0 Hz (36.75 Hz) |
| Q (bandwidth) / Q (energy, §3) | 2.4 / 2.6 | 3.0 / 3.1 |
| `\|G_anti(100 Hz)\|` | 119.67 | 83.87 |
| further maxima (rel. median) | 207.5 Hz (+5.0), 289.0 Hz (+3.1) | 209.8 Hz (+5.2) |

`|G_sym|` at the same frequencies (untouched by the fix): 127.12 @ 100 Hz, **48.22 @ 200 Hz**,
109.45 @ 300, 117.98 @ 400, 25.54 @ 500, 4.80 @ 600, 4.75 @ 700 Hz (its own maximum is 138.8 at
364 Hz).

**Where it lives.** Not a "downpipe + H-pipe loop" — there is no loop: in the antisymmetric
mode the two banks are in antiphase, so the crossing pipe has a **pressure node at its
mid-point** (`h_center`, grounded) and appears as a *shunt compliance* at the junction (the
same pipe is a closed stub, `U = 0`, in the symmetric mode).  The resonator is the whole
bank column, valve face → 3 primaries → collector → catalyst → section 1 → junction, with the
junction loaded by (i) the crossing-pipe shunt and (ii) the section-2 + silencer branch.  It is
the **3rd odd longitudinal mode of the column (1.5 wavelengths over the ~4.2 m hot path)**:
pressure antinode at the closed end, velocity antinode at the tailpipe tip, and the two banks
at 180°.  That is why it is the mode that n = 3, 9, 15 (the 1.5× series) excite and that
n = 6, 12 never see.

Evidence:

* Frequency is set by the column, not by the crossing pipe: sweeping `hpipe.L` over a factor of
  10 (50 → 500 mm, i.e. a 25 → 250 mm stub) moves the peak only 113.25 → 107.50 Hz (−0.5 %
  per octave of stub); the stub sets the *amplitude* (table in §5).
* It survives with the crossing pipe disabled (`hpipe.enabled = false`): 113.5 Hz, `|G_anti|` at
  100 Hz = 128.34 — i.e. the column is the resonator and the pipe is its dominant *load*.
  Before the fix, disabling the pipe moved n3 − n6 by only +1.12 dB; after the fix it moves it
  by **+4.21 dB**, which is the correct magnitude for the shunt that an H-pipe is fitted to
  provide.
* A +2 % length perturbation on any single series segment moves f_pk by ≤ 0.7 % (resolution
  limited), and +2 % on the crossing pipe moves it 0.00 % — the mode is distributed over the
  whole column, not localised in one stub.
* The hybrid tees at the junction (`R_ac` only on the `junc=True` edges) carry 2 % of the
  dissipation: the mode is not a junction Helmholtz resonance.

## 2. Energy participation (after the fix, 100 Hz, antisymmetric)

Per-segment shares of the stored energy `E` and of the dissipation `D`
(`scratch/budget_100hz.py`, 24 sub-segments per edge, exact segment transfer matrices):

| segment | L (m) | Ø (mm) | E share | D share |
|---|---|---|---|---|
| section 1 (`s1`) | 0.366 | 54 | **58.7 %** | 13.8 % |
| crossing pipe, stub (`h_pipe`) | 0.125 | 57 | **19.4 %** | **27.3 %** |
| catalyst body (`cat`) | 0.277 | 120 | 7.4 % | **45.8 %** |
| collector (`collector`) | 0.120 | 56 | 4.3 % | 0.9 % |
| primaries ×3 (`primary0/1/2`) | 0.316 each | 37 | 2.3 % each (6.9) | 0.75 % each (2.2) |
| mid-rear (`mr`) | 0.700 | 57 | 1.2 % | 0.3 % |
| muffler in-pipe (`mu0`) | 0.600 | 57 | 1.1 % | 4.3 % |
| muffler out-pipe (`mu1`) | 0.600 | 60 | 0.42 % | 1.7 % |
| mid-front (`mf`) | 0.566 | 57 | 0.31 % | 0.07 % |
| resonator (`res`) | 0.230 | 57 | 0.31 % | 1.3 % |
| tailpipes (`tail0/1`) | 0.160 each | 60 | 0.02 % each | 0.00 % |

(L values are pre-segmentation edge lengths as printed by the budget script; the edges are
solved as 24 sub-segments each.)

(before the fix: `s1` 43.5 %, `h_pipe` (0.250 m) 29.8 %, `cat` 5.7 %, primaries 7.3 %,
`mu0` 3.3 %, `res` 0.94 %; dissipation `h_pipe` 36.2 %, `cat` 30.3 %, `mu0` 11.3 %,
`s1` 8.8 %.)

By mechanism (after / before): `loss_a` **76.6 %** / 79.9 %, viscothermal wall loss **21.0 %**
/ 18.1 %, junction `R_ac` **2.2 %** / 1.5 %, radiation **0.2 %** / 0.5 %.
Total dissipation at unit pressure scale: 8.018e6 (before 7.473e6).  `Q_energy = 2π f E / P_diss
= 3.1` (before 2.6) vs 3.0 (before 2.4) from the −3 dB bandwidth — consistent, so the model's Q
is not an artefact of the peak finder.

The two big dissipators are the two places with volumetric packing/perforate loss in the preset:
the catalyst (`cat.loss_a`, hot wire-mesh/ceramic flow resistance) and the crossing pipe
(`hpipe.loss_a = 1.5`).  The muffler holds only ~1 % of the energy — at 100 Hz the mode is a
*drumming* mode of the 4 m of pipe upstream of the can, which matches the BMW paper's own
description of a low-frequency mode below 100 Hz (S3 in `docs/spectral_validation.md`).

## 3. Is the sharpness physical? Is a damping term missing?

**No — the mode is already about as broad as a 1-D network gets, and its width is not what
drives n3 − n6.**  Four checks:

**(a) Q = 3.0 at 100 Hz is heavy damping, not a knife-edge.** −3 dB width 37 Hz = 0.37 octave.
A real exhaust "drone" resonance is typically Q 5–15 (0.1–0.3 octave); the model is at the
broad end, and `dispersion` (0.0 in the preset) is irrelevant to the ratio: setting
`sim.dispersion` to 0.010 / 0.030 / 0.060 moves n3 − n6 by −0.01 / −0.07 / −0.24 dB.

**(b) The ratio is insensitive to the total loss level — so no "missing loss" can be the cause.**
`sim.loss_scale` scales every viscothermal and `loss_a` term at once:

| `loss_scale` | `\|G_anti(100)\|` | f_pk | Q | n3 − n6 @ 4000 |
|---|---|---|---|---|
| 0.25 | 296.74 | 110.25 | 5.88 | +5.42 |
| 0.50 | 183.66 | 109.00 | 4.54 | +5.79 |
| **1.00** | **83.87** | **108.75** | **2.96** | **+5.49** |
| 2.00 | 26.94 | 108.50 | 1.50 | +6.35 |
| 4.00 | 5.57 | 92.75 | 1.27 | +13.35 |

A factor 16 in damping moves the peak level 35 dB and the Q by 4.6×, but n3 − n6 by only
0.9 dB over `loss_scale` ≤ 2: n3 (100 Hz) and n6 (200 Hz) each sit on a maximum of the *same*
column (100 Hz on the antisymmetric one, 200 Hz on the symmetric one) and rise and fall
together.  Only a change in the *ratio of the two peak heights* — geometry — moves it, and
only when the loss change is large enough to detune the antisymmetric peak off 100 Hz
(`loss_scale = 4`).  A model defect of the form "a loss term is missing" therefore cannot
explain +8.6 dB.

**(c) The candidate missing terms, individually:**

* *H-pipe cross-flow / orifice loss.* `hpipe.flow_frac = 0` is correct — the two banks are in
  phase in the symmetric mode and in antiphase in the antisymmetric mode, so the crossing pipe
  has **zero mean flow** by symmetry in both; its oscillatory resistance is the existing
  `loss_a = 1.5`, which is already the second-largest sink (27 % of D).  Adding a junction
  `R_ac` on the branch would raise Q and, per (b), move n3 − n6 by < 0.5 dB.  (`flow_frac`
  0 → 1 moves n3 − n6 by +0.12 dB, confirming the earlier finding.)
* *Radiation loading of the antiphase pair.* Not phase-blind: `compute_response` computes the
  far field per tip with its own `r` and `exp(−j k r)` and the tail sign `side` is applied in
  `sweep._frame_transfer_single`, so the two tips are combined coherently (they are 0.9 m apart
  at 100 Hz, λ = 6.3 m).  The admittance side is per-tail as well (the mirror-bank ghost tail
  is flagged `rad=False`, so it does not double the self-radiation).  And it does not matter
  here: Re(Z_rad) ∝ (ka)², ka = 0.055 at 100 Hz, and radiation is 0.2–0.5 % of the
  dissipation.  Mutual radiation between the tips is omitted, but its effect on a mode that
  radiates 0.2 % of its energy is negligible.
* *Wall / end losses.* Present (Kirchhoff `alpha_viscothermal`), 21 % of D.  The 1-D lumped
  end correction at the open tip is the only end loss that matters, and the tip carries 0.02 %
  of the energy.
* *Muffler packing.* Its `loss_a` acts on the ~1 % of the mode that reaches the can.
* *Dispersion.* 0.0 in the preset; see (a).  Not a damping term in the sense asked, and not
  the cause.

**(d) Conclusion.** The model is not missing damping at 100 Hz; it was *over-resonant for a
geometric reason* — a crossing pipe of twice the stated length is a compliance of half the
value (`Y_stub ∝ 1/L`), which both detunes the shunt and, through the changed mode shape,
raises the peak by 3.1 dB.

## 4. The defect and the fix

`exhaustsim/geometry.py`, `build_network`, crossing-pipe block.  Old code:

* `mode="sym"`: stub `length = 0.5·L_h`, labelled `h_stub`, closed end (no grounding);
* `mode="anti"`: `length = L_h` **full**, labelled `h_pipe`, `b = "h_center"` grounded.

New code: a single `L_stub = 0.5 * L_h` for both modes (the pipe joins the two runs at the same
axial station, so its centre plane is half a pipe length from either junction in both cases:
`U = 0` for the in-phase banks, `p = 0` for the antiphase banks), `grounded.append("h_center")`
in the antisymmetric branch only, `T_out = T(x + L_stub)` (gas temperature at the centre plane,
half the axial gradient of the old full-length edge).  Comment block added at the site; the
derivation is also in `docs/physics.md` ("Symmetry").

Consequences (100 % load, 4000 rpm):

| | before | after |
|---|---|---|
| `\|G_anti(100 Hz)\|` | 119.67 | 83.87 (−3.09 dB) |
| `\|G_anti\|` peak / Q | 107.50 Hz / 2.4 | 108.75 Hz / 3.0 |
| n3 − n6 @ 4000 rpm | +8.57 dB | **+5.49 dB** |
| n3 − n6 @ 4500 rpm | +8.25 dB | +5.66 dB |
| n3 − n6 with `hpipe.enabled=false` | +9.69 dB | +9.69 dB (unchanged: no pipe, no stub) |
| Δ(n3 − n6) from disabling the H-pipe | +1.12 dB | **+4.21 dB** |
| n3 line @ 4000 rpm | 108.17 dB | 105.09 dB |
| `\|G_sym\|` (all even orders) | — | **identical** (fix touches the antisymmetric branch only) |

The fix is not a fit: it changes one length in the topology description, has no tunable
parameter, leaves every symmetric/even-order quantity bit-identical, and is consistent with
`docs/physics.md`'s own description of the symmetry plane.

## 5. Provenance of `hpipe.L = 250 mm`, and the length sensitivity

**250 mm is assumed, not sourced.**  `docs/provenance.md` records `hpipe.L` as *assumed* (a
PipeMax design target) and `hpipe.d = 57 mm` as an estimate; `research/e46m3_exhaust_aftermarket.md`
states that no measured crossover location (mm from flange) and no measured crossover diameter
were found for the E46 M3.  The stock-layout research notes place the "interference pipe" as a
short spool joining the two 60 mm runs at the front of section 2, ~0.15–0.40 m behind the
catalyst outlet — a spool between two parallel 60 mm tubes is physically ~100–150 mm long, so
250 mm is more likely too long than too short.  There is **no measured E46 M3 H-pipe length**
in the corpus; the honest statement is "the design point is a guess with ±50 mm at best", and
the preset's `loss_a = 1.5 / loss_p = 1.2` on that pipe are likewise assumed (they were added
to kill an undamped quarter-wave stub near 690 Hz).

Length sweep with the fixed code (`scratch/sens_100hz.py`; `stub = L_h/2`; the pre-fix code
gave the same rows shifted one step: `L_h = 250 mm` reproduced the `stub = 250 mm` row, 119.67 /
+8.57):

| `hpipe.L` (mm) | stub (mm) | f_pk (Hz) | Q | `\|G_anti(100)\|` | n3 − n6 @ 4000 (dB) | @ 4500 (dB) |
|---|---|---|---|---|---|---|
| 0 (disabled) | — | 113.50 | 0.55 | 128.34 | +9.69 | +9.69 |
| 50 | 25 | 113.25 | 3.31 | 18.25 | −7.36 | — |
| 100 | 50 | 111.75 | 3.29 | 36.76 | −1.38 | — |
| 150 | 75 | 110.50 | 3.20 | 54.44 | +1.93 | — |
| 200 | 100 | 109.50 | 3.08 | 70.33 | +4.05 | +4.55 |
| **250 (preset)** | 125 | 108.75 | 2.96 | 83.87 | **+5.49** | **+5.66** |
| 300 | 150 | 108.25 | 2.85 | 94.93 | +6.47 | +6.42 |
| 400 | 200 | 107.50 | 2.61 | 110.49 | +7.63 | — |
| 500 | 250 | 107.50 | 2.40 | 119.67 | +8.20 | — |

n3 − n6 changes sign near `L_h ≈ 65 mm` (stub ~32 mm) and is ≈ 0 dB at `L_h ≈ 120 mm`
(stub 60 mm): **a 100–150 mm crossover, which is the physically plausible spool length, gives
n3 ≈ n6** rather than n3 +5.5 dB above it.  The model is therefore not committed to "n3 above
firing" once the crossing pipe is corrected and given a plausible length.

## 6. Sensitivity: is the design point on a knife-edge?

`scratch/sens_100hz.py`, one parameter at a time around the preset, n3 − n6 at 4000 / 4500 rpm
(after the fix):

| perturbation (±) | n3 − n6 @ 4000 | @ 4500 | Δ @ 4000 |
|---|---|---|---|
| **stock** | **+5.49** | **+5.66** | — |
| `hpipe.L` 200 mm (−50) | +4.05 | +4.55 | −1.44 |
| `hpipe.L` 300 mm (+50) | +6.47 | +6.42 | +0.98 |
| `hpipe.d` 55 mm (−2) | +5.95 | +6.03 | +0.46 |
| `hpipe.d` 59 mm (+2) | +5.01 | +5.28 | −0.48 |
| `section1.d` 52 / 56 mm | +5.15 / +5.76 | +5.26 / +6.00 | −0.34 / +0.27 |
| `mid_front.d` 55 / 59 mm | +5.79 / +5.42 | +5.40 / +5.88 | +0.30 / −0.07 |
| `mid_rear.d` 55 / 59 mm | +5.38 / +6.08 | +5.92 / +5.40 | −0.11 / +0.59 |
| `tailpipe.d` 58 / 62 mm | +5.55 / +5.43 | +5.69 / +5.63 | +0.06 / −0.06 |
| `header.primary_d` 35 / 39 mm | +5.47 / +5.49 | +5.77 / +5.53 | −0.02 / 0.00 |
| `cat.body_d` 118 / 122 mm | +5.51 / +5.46 | +5.75 / +5.57 | +0.02 / −0.03 |
| resonator position ±100 mm (constant total length) | +5.49 | +5.66 | 0.00 |
| `mid_front.L` 450 / 650 mm (resonator fixed) | +4.97 / +6.00 | +5.53 / +5.52 | −0.52 / +0.51 |

**Verdict: not a knife-edge, and the sign is robust.**  Over the measured-uncertainty box
(h-pipe length ±50 mm, every diameter ±2 mm, resonator position ±100 mm) n3 − n6 stays in
**+4.05 … +6.47 dB** at 4000 rpm and +4.55 … +6.42 dB at 4500 rpm: the 2.4 dB spread is
dominated by `hpipe.L` alone (±1.2 dB); diameters contribute ≤ 0.6 dB each and the resonator
position nothing.  The model robustly predicts n3 *above* firing for a 250 mm crossover, and
robustly predicts n3 ≈ n6 for a 100–150 mm crossover; it does not robustly reproduce the
−22 dB anchor from any point in the box.  That is a different finding (below) and not a
sensitivity property.

## 7. What this does *not* fix, and what it implies for the anchor

The measured anchors in `tests/validate_spectrum.py` are not a single constraint the model can
satisfy by moving the network resonance: at the 749 rpm / 100 % idle point the S1 diesel
reference has k = 3 only **−22.3 dB** below firing, while the model at 870 rpm idle gives
**−48 dB** — i.e. the model's 1.5× line is *26 dB too low* at idle and was *28 dB too high* at
WOT.  A network resonance that is too weak at idle and too strong at WOT cannot be tuned into
shape by damping or by stub length; the idle 1.5× line of the reference (a turbo-diesel with
per-cylinder imbalance — the S1 paper's subject is cylinder-to-cylinder unevenness) must come
from the *source* side: unequal per-cylinder flow harmonics.  The network term is the WOT
part of the story; the idle part needs a per-cylinder asymmetry in `exhaustsim/source.py`
(owned by another change, not touched here).  Recommendation: keep the two contributions
separate — network = geometry/order coupling, source = 1.5× excitation — and do not let the
WOT gate pull the source model.

## 8. Validation before / after the change

> **Note (2026-12-28, final integrated tree).** The table below is the comparison as it
> stood immediately after the L_h/2 stub went in, on the pulse-law-only model. On the
> tree as merged the same quantities read: anchor 5925 / 0 **88.6 dBA** (was 89.1),
> idle 870 / 0 **62.2 dBA** (was 61.3), 6000 rpm WOT **106.8 dB SPL / 99.0 dBA**,
> n3−n6 max **+4.84 dB at 4500 rpm** (vs +4.60 at 4000), tilt −21.1 dB/oct
> (250–1000 Hz) and −50.9 (500–2000), half-order populations 27.3 % / 54.2 %,
> order-level shape rms 11.78 dB (r +0.669) at 100 % and 14.52 dB (r +0.690) at 75 %,
> `hpipe.enabled = False` +8.81 dB, `hpipe.L = 100 mm` −2.27 dB. See
> `docs/validation.md` and `docs/spectral_validation.md` for the current tables.

`python3 tests/validate_spectrum.py` (5 PASS / 10 FAIL in both runs; the two n3-n6 checks are
FAIL in both, by construction of the anchor):

| check | before | after |
|---|---|---|
| LF/mid octave shape 63–250 Hz | PASS, rms 0.97 dB | PASS, rms 1.85 dB |
| tilt 250–1000 Hz | FAIL, model −21.8 (diff −13.3) | FAIL, model −21.2 (diff −12.8) |
| tilt 500–2000 Hz | FAIL, model −50.4 | FAIL, model −49.7 |
| 100 % order-level shape, common grid | FAIL, r = +0.648, rms 10.36 dB | FAIL, r = +0.693, rms 11.45 dB |
| 100 % 1.5× series (k = 3, 9, 15, 21) | FAIL, rms 13.2 dB | FAIL, rms 14.9 dB |
| 75 % order-level shape | FAIL, r = +0.590, rms 12.98 | FAIL, r = +0.666, rms 15.09 |
| 75 % 1.5× series | FAIL, rms 18.8 | FAIL, rms 22.2 |
| **n3 below firing ≥ 10 dB over WOT** | FAIL, max +8.57 @ 4000 | FAIL, max **+5.66 @ 4500** |
| `\|U3\|/\|U6\|` not the cause (PASS) | +0.68 dB, network +7.89 | +0.68 dB, network **+4.81** |
| flow_frac not the cause (PASS) | +0.05 dB; disable +1.12 dB | +0.12 dB; disable **+4.21 dB** |

Reading: the change moves the n3 − n6 gate 2.9 dB towards the anchor (its floor is the
+5.5 dB residual) and slightly *improves* the 250–2000 Hz tilts and the order-level
correlation at both loads, while the per-line 1.5× rms and the 75 % order-level rms get worse
because the k = 3 line at 12–25 Hz-band/idle-adjacent orders drops a lot (e.g. n3 at 3000 rpm:
99.3 → 92.3 dB); those lines are the ones the network can no longer prop up, which is the
correct direction given the anchor says the model's resonance is far too dominant.

`python3 tests/recalibrate.py --stdout`: **8/9 PASS before and after** (the single FAIL is the
pre-existing 8000 rpm check: 103.7 / 97.4 → 102.5 / 97.0 dBA, still outside 85–95).  All levels
drop ~1 dB (6000 rpm WOT total 107.0 → 105.9 dB).  Two margins to watch:

* the 5925 rpm / load 0 anchor goes from 89.1 to 88.1 dBA (−1.9 dB from the 90 dBA anchor,
  PASS limit 3 dB);
* idle 870 rpm goes 61.3 → 60.1 dBA — still inside the 60–75 dBA window but only just.

`python3 -m pytest -q`: 65 passed before; with the change **62 passed, 3 failed**, plus 5 new
tests in `tests/test_resonance.py` (all pass, 1.6 s).  The three failures are all downstream of
the not-yet-mirrored JS solver:

| failing test | why |
|---|---|
| `tests/test_invariants.py::test_invariant9_js_python_parity` | JS mirror still uses the full `L_h` |
| `tests/test_total_level.py::test_cli_analyze_reports_total_and_keeps_tonal` | pinned to `web/ref.json` (6000 rpm tonal 106.95 dB) — JS-generated reference |
| `tests/test_noise.py::test_broadband_is_10_to_15_db_below_tonal_at_wot[7000]` | tonal fell 1 dB (106.5 → 105.5), broadband unchanged → gap 10.6 → 9.57 dB (needs ≥ 10) |

The noise-gap failure is a *calibration* consequence, not a physics one: `sim.noise_k = 0.0045`
was fitted against the old tonal level.  Re-fitting it is a 1 dB change (k ≈ 0.0040) and would
have to be done together with the `web/ref.json` re-pin — both are outside this change
(`data/*.json` and `web/*` are not touched here).

## 9. Recommendation

1. **Keep the `L_stub = L_h/2` fix** (this diff).  It is a topology correction with no free
   parameter: the antisymmetric branch was solving a crossing pipe twice the stated length.
2. **Mirror it in `web/studio_template.html`** (two lines, §10) and regenerate `web/ref.json`
   — that clears the parity and total-level failures.
3. **Treat `hpipe.L = 250 mm` as unknown.**  Measure the crossover on a real car (pipe centre
   to centre) before the next spectral comparison; a 100–150 mm spool moves the model from
   "n3 +5.5 dB above firing" to "n3 ≈ n6", which is where the anchor says it belongs.  Floats
   `hpipe.d` (±2 mm → ±0.5 dB) and the resonator position (0.0 dB) are not worth precision.
4. **Do not add damping terms for this mode.**  loss_scale sweeps show the ratio is a geometry
   ratio; the mode is already Q = 3, radiation 0.2 %, junctions 2 %.
5. **The idle 1.5× anchor (−22 dB) cannot be met by the network.**  It needs a per-cylinder
   imbalance in the source model (n = 3 content of `bank_source`) — see §7.  Suggest adding a
   `sim.cyl_imbalance` to the source rather than re-tuning the network against the idle anchor.
6. Optional: the `mu0`/muffler region carries 4 % of the dissipation at 100 Hz; the deep
   symmetric notches at 600–700 Hz (`|G_sym|` 4.8 / 4.75) are a separate, older issue
   (muffler packing loss), not addressed here.

## 10. JS mirror required

`web/studio_template.html`, line 296 (inside `CORE-START … CORE-END`), the `else` branch of
the crossing-pipe builder (the antisymmetric model):

```js
// current
else { add(mk({a:st.node,b:"h_center",length:L_h,diam:d_h,T_in:T(st.x),T_out:T(st.x+L_h),mdot:hFlow,loss_a:hLoss,loss_p:hLP,nseg:3,label:"h_pipe"})); grounded.push("h_center"); }
// mirrored
else { add(mk({a:st.node,b:"h_center",length:0.5*L_h,diam:d_h,T_in:T(st.x),T_out:T(st.x+0.5*L_h),mdot:hFlow,loss_a:hLoss,loss_p:hLP,nseg:3,label:"h_pipe"})); grounded.push("h_center"); }
```

Line 295 (`mode==="sym"`) already uses `0.5*L_h` and needs no change; `grounded.push("h_center")`
and the `h_pipe` label stay.  After that, `web/ref.json` must be regenerated from the JS run so
`tests/test_total_level.py` and `test_invariant9_js_python_parity` agree again, and
`sim.noise_k` re-fitted by ≈ −1 dB (see §8).

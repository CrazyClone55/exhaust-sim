# Load-law diagnosis: the two stale calibration gates (2027-01-01)

Commit `915ba48` (branch `fix/high-rpm-load-law`, worktree `/root/projects/exhaust-sim-load`).
**No source, preset or test file was changed.** Both gates reproduce; the cause recorded in
`docs/recalibration.md` for gate (b) is **falsified** and replaced by a measured one; gate (v)
is quantified and shown to be the same network damping law seen from the other end.

Everything below was run as

```
cd /root/projects/exhaust-sim-load
OMP_NUM_THREADS=1 PYTHONPATH=. python3 <script>
```

with the diagnostic scripts kept out of the repo (`~/.hermes/cache/scratch/`).  Only
`tests/recalibrate.py --stdout` was run from the repo, which regenerates
`tests/recalib_report.txt` (its tracked artefact).

Labels: **[measured]** = value read from a run of this tree; **[estimated]** = derived with an
assumed gas property / density; **[literature]** = a published correlation or coefficient,
noted where used.  No constant was fitted or retuned.

---

## 0. Reproduce

```
OMP_NUM_THREADS=1 PYTHONPATH=. python3 tests/recalibrate.py --stdout
  -> 9 PASS / 1 FAIL
  [FAIL] (b) A-weighted load sweep non-decreasing (<=2 dB jitter):
         3000: worst fall -2.2 dB; 6000: worst fall +1.0 dB; 8000: worst fall +2.9 dB

OMP_NUM_THREADS=1 PYTHONPATH=. python3 tests/check_audio.py
  -> FAILED 1 check(s), 114 passed
  - A-weighted 100 ms-block RMS rises >= 4 dB from 1500-2000 to 4000-4300 rpm:
    rise=2.91 dBA (unweighted -8.34 dB); Pearson r_lo=-0.907, whole-pull r=-0.440
```

Anchors (tonal SPL / dBA, `tests/recalibrate.py` / `h1.txt`) on this tree, unchanged:
870/0 80.01/63.68 · 749.3/1 108.68/85.11 · 3000/1 114.16/100.41 · 6000/1 107.31/97.59 ·
8000/1 109.06/104.37 · 5925/0 98.50/91.50 · 8000/0 96.64/90.61. **before == after**, because
nothing in `exhaustsim/` or `data/` was edited.

---

## 1. The two gates are one defect

The network's damping is **almost entirely mean-flow referenced**: every junction `R_ac` and
every baffle-turn loss is `K·ṁ/S²` (`exhaustsim/geometry.py:78`, `physics.py:362`); the
Helmholtz branch carries `loss 0.0` and the bare chamber `loss_a 0.0`, and the only
flow-independent dissipation is the packing attenuation on the perforated sleeve, fitted at
`loss_a = 1.38` Np/m (α at 1 kHz) — `docs/recalibration.md:447-449` reads that as
R_f = 225 Pa·s/m², 10-50× below a real pack.  So the line's damping scales with load and the
*Q of the resonances rises as the flow falls*:

| mode | what lifts it | where it shows |
|---|---|---|
| 142 Hz (whole-line longitudinal, `\|G_sym\|` peak 40.9 dB at 6000 WOT **[measured]**) | n6 sweeps 142 Hz at 2840 rpm WOT | the 2400-3200 rpm dBA hump (101.9 dBA at 2800 vs 93.9 at 1500) → `corr(rpm,dBA)` +0.52 and the dyno-pull ripple |
| 396 Hz (`\|G_sym\|` peak 37.0 dB at 6000 WOT **[measured]**) | n6 = 400 Hz at 8000 rpm sits on this peak; its height falls with load (2.4) | gate (b): 8000/0.5 is 4.3 dB above 8000 WOT |

Between them sits a ~45 dB transmission zero at 260 Hz (`|G_sym|` −4.0 dB at 6000 WOT
**[measured]**), so any order crossing 200-260 Hz falls away steeply — the dip after each hump.

---

## 2. Gate (b): the 8000 rpm load sweep

### 2.1 Per-point chain, 8000 rpm (recalibrate dBA; `diag1.txt` for |U|, |G|, SPL)

| load | ṁ_bank kg/s | T_port K | L_cool m | \|U6\| dB | \|G_sym(f6)\| dB | SPL | dBA |
|---|---|---|---|---|---|---|---|
| 0.00 | 0.010 | 450.0 | 1.000 | −38.34 | 22.21 | 96.64 | 90.61 |
| 0.25 | 0.043 | 1069.7 | 1.103 | −42.78 | 45.36 | 103.47 | 99.05 |
| 0.50 | 0.075 | 1110.6 | 1.623 | −28.82 | 41.65 | 113.41 | 108.66 |
| 0.75 | 0.107 | 1132.5 | 2.144 | −26.77 | 37.99 | 111.98 | 107.26 |
| 1.00 | 0.138 | 1146.4 | 2.665 | −26.07 | 34.03 | 109.06 | 104.37 |

(f6 = 6·rpm/120 = 400 Hz; SPL/dBA are the 1 m tonal totals ≤ 4 kHz, exhaust + block.)
**The source is monotone in load** (|U6| −28.82 → −26.07 dB, **+2.75 dB** for a 5.4 dB charge
cut).  **The network gain falls 7.63 dB** over the same step, so `|U6|+|G|` peaks at load 0.5
and the sweep falls 1.4 dB then 2.9 dB.

Why only 8000 rpm fails (`diag1.txt`, source and network at the n6 line, load 0.5 → 1.0):

| rpm | f(n6) | \|U6\| dB | \|G_sym(f6)\| dB | net | gate (b) fall |
|---|---|---|---|---|---|
| 3000 | 150 Hz | −33.40 → −26.45 (**+6.95**) | 39.38 → 40.22 (+0.84) | +7.8 | −2.2 (rising) |
| 6000 | 300 Hz | −28.17 → −24.78 (**+3.39**) | 31.73 → 26.16 (−5.57) | −2.2 | +1.0 |
| 8000 | 400 Hz | −28.82 → −26.07 (**+2.76**) | 41.65 → 34.03 (**−7.63**) | −4.9 | +2.9 |

At 3000 rpm the source growth (+7 dB) swamps a network that is actually *rising* slightly; at
6000 the two nearly cancel; at 8000 the line sits on the 396 Hz resonance, whose height is set
by the flow-proportional damping, so the network wins by 4.9 dB.

### 2.2 The recorded cause (`cooling_length`) is falsified

`docs/recalibration.md:628-634` attributes the 7.7 dB to `cooling_length(mdot_bank)`
("the network's order-6 (400 Hz) gain rises 7.7 dB as load falls … through
`cooling_length(mdot_bank)`").  Holding the op point at 8000/0.5 and substituting the WOT
value of one parameter at a time (`diag2.txt`, |G_sym(400 Hz)| in dB):

| 8000/0.5 with | T_port | L_cool | ṁ | \|G(400)\| | Δ vs base (41.65) |
|---|---|---|---|---|---|
| base | 1110.6 | 1.623 | 0.0748 | 41.65 | — |
| WOT L_cool | 1110.6 | 2.665 | 0.0748 | 41.54 | **−0.11** |
| WOT T_port | 1146.4 | 1.623 | 0.0748 | 41.45 | **−0.20** |
| WOT T_port+L_cool | 1146.4 | 2.665 | 0.0748 | 41.17 | **−0.48** |
| WOT ṁ (L_cool recomputed) | 1110.6 | 2.665 | 0.1384 | 33.57 | **−8.08** |

and the reverse at 8000/1.0 (base 34.03): with the 0.5 L_cool 33.75 (−0.28), with the 0.5
T_port 33.57 (−0.46), with the 0.5 ṁ **41.45 (+7.42)**.

**Verdict: the temperature channel (T_port and L_cool together) contributes −0.48 dB of the
−7.63 dB; the mass-flow channel −8.08 dB.**  The `cooling_length` hypothesis in
`enginelab_upgrade1_notes.md` / `recalibration.md` is wrong by a factor of ~16.  It also
cannot be what moves the *mode*, because the mode frequency barely moves (2.4): the whole
effect is the peak *height*.

### 2.3 Which part of the flow channel

`h2.txt` (in-memory ablation at 8000 rpm, dBA over loads 0 / 0.25 / 0.5 / 0.75 / 1.0):

| case | dBA | worst fall |
|---|---|---|
| baseline | 90.6 99.0 108.7 107.3 104.4 | **+2.9 (FAIL)** |
| `R_ac` + baffle-turn losses off | 91.7 104.1 116.6 118.1 118.3 | **−0.1 (PASS)** |
| no duct convection term | 90.5 99.3 108.7 107.1 104.5 | +2.6 |
| both off | 91.6 104.3 116.3 117.8 118.2 | −0.4 |

So convection (the `M` term of the segment matrix) accounts for 0.3 dB only; the
`ṁ`-proportional **resistances alone carry the non-monotonicity** — switch them off and the
same sweep passes monotonically at both 8000 and 6000 rpm.  Scaling them confirms it is a
monotone interpolation, not a threshold effect (`diag4.txt`): WOT−0.5 difference −6.22 dB at
`R_ac`×0.5, −7.63 at ×1, −9.26 at ×2 (**−2.4 dB per doubling**).

Resistance budget at 8000 rpm (`res_budget.txt`, [Pa·s/m³]):

| edge | 0.5 | WOT |
|---|---|---|
| pc0/pc1/pc2 → col (each, 37 → 56 mm) | 20 530 | 38 010 |
| cat_in → j_cat | 7 540 | 13 960 |
| muf_baffle_a2 / b2 | 8 377 / 3 920 | 15 509 / 7 258 |
| n_cat → j_s1 | 5 683 | 10 522 |
| **total** | **87 261** | **161 558** |

**The three primary→collector `R_ac` legs are 71 % of the network's acoustic resistance**
(61 590 of 87 261 at 0.5; 114 030 of 161 558 at WOT).  They are built as
`_res_ac(ṁ_bank, 37 mm, 56 mm, expand=True)` → K = (1−r)² = 0.3175, `R = K·ṁ_bank/S_37²`.
Per `docs/physics.md:195` the mean flow used is `ṁ_bank` on **each** 37 mm leg.  With
ρ(1146 K) = 0.308 kg/m³ **[estimated]** the implied leg velocity is 418 m/s, M = 0.63, while
continuity (three legs, total `ṁ_bank`) gives 139 m/s, M = 0.21 — so the Borda-Carnot
linearisation is evaluated at 3× the branch velocity, i.e. outside the incompressible
regime it was derived for.  That is a real modelling question, but it is **documented
behaviour** (`physics.md:195, 209-211`) and it is load-bearing for the level calibration
(2.6), so it is reported, not changed here.

### 2.4 The 400 Hz mode: constant Q, falling peak height

`mode_q.txt` (|G_sym| vs f, 300-520 Hz, 0.5 Hz step):

| rpm/load | f_pk | \|G\| peak | Q(3 dB) | \|G(400)\| |
|---|---|---|---|---|
| 8000/0.5 | 399.0 | 41.66 | 6.8 | 41.65 |
| 8000/0.75 | 396.0 | 38.07 | 6.9 | 37.99 |
| 8000/1.0 | 389.0 | 34.62 | 6.9 | 34.03 |
| 6000/0.5 → 1.0 | 400.0 → 396.0 | 43.11 → 36.96 | 6.7 → 6.9 | 43.11 → 36.88 |

Detuning accounts for 0.6 dB (peak 34.62 vs 400 Hz 34.03); Q is constant to ±0.1, so
the −7.0 dB is **peak height (damping), not a resonance walking off the line**.

### 2.5 Fix candidates, measured, none shipped

| candidate | change | 8000 sweep dBA | worst fall | 8000 WOT SPL/dBA | 6000 WOT SPL/dBA | verdict |
|---|---|---|---|---|---|---|
| **baseline** | — | 90.6 99.0 108.7 107.3 104.4 | +2.9 | 109.06 / 104.37 | 107.31 / 97.59 | FAIL |
| branch-flow `R_ac` (÷3 on the pc legs, `h1.txt` "pc3") | consistent with continuity | 91.1 99.9 109.8 108.7 106.0 | **+2.6** | 110.72 / 106.02 | 107.71 / 98.21 | still FAIL, over the 110 dB SPL ceiling |
| damping floor `sim.junction_mdot_floor` (`floor_test.txt`) | 0.04 / 0.07 / 0.12 kg/s | 104.6/103.6/101.1 … 97.6/97.3/95.5 | 2.5 / 2.2 / 1.8 | 105.7 / 100.1 (at 0.12) | 105.8/95.6, 103.2/92.4 | needs ~0.12 kg/s (≈ its own WOT flow); destroys the measured 6000 WOT anchor (97.2 ± 1.5) |
| lossless network (`h2` "nores") | R_ac, baffle-turn = 0 | 91.7 104.1 116.6 118.1 118.3 | −0.1 | 123.0 SPL (+13.9) / 118.3 | 112.7 SPL (+5.4) / 104.8 | unphysical: +14 dB at 8000 WOT |
| cavity absorption to literature magnitude (`recalibration.md:440-450`) | R_f 3 kPa·s/m², loss_a 6 | — | 3000 WOT 102.36 → 93.31 dBA | — | 106.90/97.15 → 99.82/90.23 (measured at that revision) | removes the low-rpm hump but costs 7 dB of the measured 6000 WOT anchor: already rejected there |

`floor_test.txt` (dBA 8000/0.5 / 0.75 / 1.0 | 6000 WOT | 3000 WOT | worst fall):

```
0.00  108.7/107.3/104.4  107.3/97.6  114.2/100.4  +2.9
0.02  106.6/105.4/102.7  106.5/96.6  113.5/ 99.7  +2.7
0.04  104.6/103.6/101.1  105.8/95.6  112.9/ 99.1  +2.5
0.07  101.8/101.1/ 98.9  104.8/94.3  112.0/ 98.1  +2.2
0.12   97.6/ 97.3/ 95.5  103.2/92.4  110.5/ 96.6  +1.8
```

**Conclusion for gate (b): there is no admissible fix inside the present model.**  Every
channel that removes the 2.9 dB fall either (i) needs a flow-independent damping pedestal
that costs 3-5 dB of the measured 6000 rpm WOT anchor, or (ii) removes the damping that the
whole calibrated level rests on (+14 dB), or (iii) re-interprets the pc-junction `R_ac`
convention, which still does not close the gate (2.6 dB) and pushes 8000 WOT SPL past the
110 dB ceiling.  Closing the gate needs a **measured 8000 rpm partial-load level** (none in
`research/`) or the two-way TD coupling already recorded as the fix in `docs/TODO.md`.

### 2.6 Proposed gate correction (owner decision — the assertion was not edited)

The gate is **not** wrong in principle: a real engine is louder at higher load at fixed rpm.
What is wrong is expecting the current model to show it at 8000 rpm, where the model's answer
is decided by the calibrated flow-loss law against a 0-D source whose 6th harmonic grows only
2.75 dB from half load to full.  Two defensible edits, in order of preference:

1. **Add the measurement and keep the assertion** (8000 rpm steady-state, 50 % load, SPL and
   dBA at 1 m).  It is the only datum that can separate "the line's Q really does rise" from
   "the model's R_ac is too large at part flow".
2. If the gate has to pass before that datum exists, evaluate it where the model has physics:
   assert the **source** load sweep (`|U6|` monotone in load, +2.75 dB at 8000 rpm,
   **[measured]** — true at 3000/6000/8000 by construction of the throttle law) and keep the
   *level* sweep as a diagnostic printout, or raise the tolerance at 8000 rpm to 3 dB
   (worst fall 2.9).  Both weaken a physics claim to protect a calibration that was never
   made at part load; (1) is the honest route.

---

## 3. Gate (v): dyno-pull A-weighted rise 2.91 dBA vs 4 dB

### 3.1 Measured

`wav_env.py` on `out/dyno_pull.wav` (100 ms blocks, reproduced by `check_audio.py`):

* lo band (blocks 0-5, rpm 1541-1947): dBA −34.95 … −33.43, **n6 dominant at 80-100 Hz**
  (n6 51.1-53.1 dB vs n3 3-12, n9 30-33, n12 27-38).
* hi band (rpm 4059-4222): dBA −30.40 / −31.64 / −33.48, **n12 dominant at 410 Hz**
  (order 12.0-12.1), the tail of the 400 Hz peak — the pull's dBA maximum sits at 3978 rpm
  (−29.77) and falls 4.9 dB to 4303 (−34.72).
* unweighted RMS over the same span *falls* 9.5 dB (−11.87 at 1541 → −21.39 dBFS at 4303);
  `r_lo = −0.907`.  Whole pull: dBA −35 (1540) → −30.3 (2760) → **−36.4 (4709)** → −23.2 (7716).

### 3.2 Where the rise comes from

Model WOT dBA curve (`curve_stats.py`, 500 rpm grid, tonal ≤ 4 kHz):

```
1500 93.9 · 2000 97.5 · 2500 99.1 · 3000 100.4 · 3500 95.8 · 4000 98.4 · 4500 94.6
5000 93.5 · 5500 94.0 · 6000 97.6 · 6500 98.2 · 7000 100.6 · 7500 103.6 · 8000 104.4 dBA
corr(rpm, dBA) = +0.519   (gate > 0.9 fails; open item, docs/TODO.md)
```

and at 100 rpm resolution (`wot_fine.txt`): peak 101.9 dBA at 2800 (n6@140 = 101.6), trough
95.8 at 3400-3500, second peak 98.4 at 4000 (n12@400 = 97.2), trough 94.6-93.5 at
4500-5000, then the rise to 8000.  SPL on the same path, 500 rpm grid (`wot_grid.txt`,
ṁ_bank in kg/s per bank):

```
rpm   1500   2000   2500   3000   3500   4000   4500   5000   5500   6000   6500   7000   7500   8000
mdot  .0227  .0329  .0433  .0545  .0660  .0782  .0888  .0992  .1079  .1163  .1237  .1308  .1365  .1384
SPL  111.40 115.19 114.54 114.16 106.17 105.58 103.93 103.19 103.96 107.31 107.38 106.22 108.72 109.06
dBA   93.88  97.54  99.08 100.41  95.85  98.41  94.61  93.47  94.05  97.59  98.17 100.56 103.56 104.37
```

The **unweighted SPL falls 12 dB from 2000 to 5000 rpm** and climbs back 5.5 dB to 8000 — that
is the pull that gate (v) measures, and it is why the unweighted rise is −8.3 dB.

**Order crossing picture** (`|G_sym|` peaks 142 and 396 Hz, zero at 260 Hz):
n6 climbs into the 142 Hz peak (n6 = 140 Hz at 2800 rpm), leaves it into the 260 Hz zero
(170-200 Hz at 3400-4000 rpm), and n12 simultaneously climbs into the 396 Hz peak (n12 =
400 Hz at 4000 rpm) — dominance switches n6 → n12 at ~3600 rpm and back to n6 at 4500.
So "the 150 Hz plateau" *is* the n6-through-142 Hz crossing, and the second hump is the
n12-through-396 Hz crossing of the **same** lightly damped line, not a separate tone.

The 4 dB gate window compares 1500-2000 rpm (n6 at 80-100 Hz, where A-weighting is −22…−19 dB)
with 4000-4300 rpm (n12 at 400-430 Hz).  The window means are 94.6 dBA and 97.2 dBA in the
tonal model; the lo window itself *rises* 3.6 dB across its width (93.9 → 97.5), the hi window
*falls* 2.3 dB across its width (98.4 → 96.1), so the band-edge choice costs ~1.2 dB and the
rise lands at 2.9 dBA.

### 3.3 Model artefact or expected?

Expected in kind, **not** in magnitude:

* a whole-line longitudinal resonance at ~150 Hz and a second at ~400 Hz are real features of
  a 1.2 m can + 2.2 m of pipe, and a real S54 does drone near 2800-3000 rpm (docs/validation.md
  §6 notes the same 100-150 Hz band);
* but the model's Q there is set only by `ṁ`-proportional losses (section 1), so at 2800 rpm
  WOT (ṁ_bank ≈ 0.050 kg/s **[measured]**, `wot_grid.txt`) the 142 Hz line gains ~7 dB over
  its neighbours and the *unweighted* SPL drops 12 dB from 2000 to 5000 rpm — no real WOT
  pull does that;
* the earlier revision of this model had a monotone curve (`corr(rpm,dBA) = 0.96`,
  docs/validation.md §6, 1500 rpm 84.1 dBA).  The 1500 rpm WOT point has since moved to
  93.9 dBA / 111.4 dB SPL [+9.8 dBA vs that record] with the 0-D cylinder; the low-rpm
  *source* got louder, not the 150 Hz peak.

So the ripple that gate (v) sees is: **one under-damped resonance (142 Hz) crossed by n6 at
2800 rpm, one (396 Hz) crossed by n12 at 4000 rpm, and a low-rpm WOT level (+10 dB vs the
pre-Upgrade-1 record) that lifts the 1500-2000 rpm band toward the 4000 rpm one.**  The master
chain is not implicated: raw 2.13 → shelf 0.80 → sat 1.05 → comp 3.21 → IR 2.98 → mastered
2.82 dBA (Upgrade 5 record); the 20 Hz-1.5 kHz shelf cut and the compressor move both ends
together.

**No fix implemented.**  The only flow-independent damping term available (cavity bulk
absorption at Delany-Bazley magnitude) is already measured to cost 7 dB of the 6000 rpm WOT
anchor (`recalibration.md:444-450`), and the damping floor costs 3-5 dB (2.5).  The gate would
pass if the low-rpm WOT source returned to its pre-Upgrade-1 level, which is the `corr(rpm,dBA)
> 0.9` question, and that needs the two-way cylinder — not a retune.

---

## 4. What was falsified / confirmed

| claim | verdict |
|---|---|
| gate (b) cause = `cooling_length(mdot_bank)` order-6 gain +7.7 dB | **FALSIFIED**: L_cool −0.11 dB, T_port −0.20 dB, both −0.48 dB of −7.63 dB; ṁ channel −8.08 dB (`diag2.txt`) |
| the 400 Hz gain change is a temperature-detuned resonance | **FALSIFIED**: f_pk 399 → 389 Hz (0.6 dB of the 7.0 dB); Q 6.8 → 6.9 constant (`mode_q.txt`) |
| the source is monotone in load | **CONFIRMED**: \|U6\| +2.76 dB (8000), +3.39 dB (6000), +6.95 dB (3000) from load 0.5 to 1.0 (`diag1.txt`) |
| the network gain falls with load only at 8000 rpm | **CONFIRMED**: \|G_sym(f6)\| −7.63 dB (8000), −5.57 dB (6000), +0.84 dB (3000) (`diag1.txt`) |
| the network flow resistance is the cause | **CONFIRMED**: removing R_ac + baffle-turn losses alone makes the sweep monotone (worst fall −0.1 dB, `h2.txt`); 71 % of it is the three pc→col legs (`res_budget.txt`) |
| gate (v) is caused by the master chain | **FALSIFIED** (Upgrade 5 stage attribution, reproduced +2.91 dBA on the mastered file vs 2.13 raw) |
| gate (v) is the 150 Hz hump alone | **CORRECTED**: the lo band is n6 at 80-100 Hz, the hi band is n12 at 410 Hz; both are the same flow-referenced damping law, plus a +9.8 dBA low-rpm WOT shift since the pre-Upgrade-1 record |

## 5. Reproduce

Scratch scripts (outside the repo) and their outputs, in `~/.hermes/cache/scratch/`:

| script | output | what it does |
|---|---|---|
| `diag_loadsweep.py` | `diag1.txt` | per-load chain at 3000/6000/8000: ṁ, T_port, L_cool, \|U\|, \|G_sym\|, \|G_anti\|, SPL, dBA, mech |
| `diag_resp.py` | `diag2.txt` | 400 Hz mode/peak structure + one-at-a-time op-point substitution |
| `diag_chan2.py` | `diag4.txt` | R_ac × 0.5/1/2 and R_ac=0 ablations |
| `harness2.py` | `h2.txt` | R_ac/baffle-turn off, convection off (dBA per load) |
| `res_budget.py` | `res_budget.txt` | per-edge ṁ-dependent resistance budget |
| `harness.py` | `h1.txt` | branch-flow pc legs + the seven anchors |
| `mode_q.py` | `mode_q.txt` | f_pk, \|G\|_pk, Q at 6000/8000 over 0.5-1.0 |
| `floor_test.py` | `floor_test.txt` | `sim.junction_mdot_floor` 0-0.12 kg/s |
| `curve_stats.py` | `curve_stats.txt` | WOT dBA grid, corr(rpm,dBA), \|G_sym\| peaks/notches |
| `wot_grid.py` | `wot_grid.txt` | WOT SPL/dBA/ṁ_bank on the 500 rpm grid (recalibrate path) |
| `wot_fine.py` | `wot_fine.txt` | 1400-4600 rpm, 100 rpm steps, per-order A-weighted |
| `wav_env.py` | `wav_env.txt` | 100 ms block envelope of `out/dyno_pull.wav` + per-order levels |

## 6. Open items for the owner

1. Add an 8000 rpm / 50 % load measurement (SPL + dBA, 1 m) — the only datum that decides
   gate (b).
2. Decide the pc-junction `R_ac` convention (`physics.md:195`): `ṁ_bank` on a 37 mm leg is
   M = 0.63 at 8000 WOT and is 71 % of the network's damping; branch flow (M = 0.21) costs
   +1.6 dB at 8000 WOT (SPL 110.7, over the 110 ceiling) and still leaves the gate at 2.6 dB.
3. Flow-independent damping (packed-cavity absorption, `junction_mdot_floor`) is the physical
   term that is missing, and every measurement so far says it is excluded by the 6000 rpm WOT
   anchor; a measured part-load or low-rpm WOT level is needed to break that tie.
4. Gate (v) and the `corr(rpm,dBA) > 0.9` gate are the same curve; fixing the low-rpm WOT
   source (two-way cylinder) is the only route that does not trade anchors.
5. `tests/recalib_report.txt` was regenerated by the gate run (mtime changed, content is the
   deterministic 9 PASS / 1 FAIL report).

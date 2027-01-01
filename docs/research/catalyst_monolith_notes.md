# E46 M3 catalyst monolith model — work-order task 6 / finding H

Scope: replace the fitted lumped `exhaust.cat` lossy duct of the stock E46 M3
preset with a physically parameterised ceramic monolith, and keep the old
element as an explicit fallback. This note records the sourced geometry, the
acoustic model, the before/after validation numbers, the second-exhaust test
without refitting, and the remaining conflicts/limitations.

## 0. What finding H said, and what changed

Finding H (work order task 6): the stock can was a "1.2 m, 57 mm damped pipe";
`loss_a` 4.8 → 0 moved 6000 rpm WOT from 98.9 to 113.1 dBA, and aftermarket
`loss_a` values are fitted to a target table, so differences between exhausts
were not predictions. Task 6 requires sourced chamber/perforate/packing geometry
and "one parameter set, fitted on one exhaust, tested on a second exhaust
without refitting."

This change models only the **catalyst brick pair** for task 6. (The muffler
chamber/perforate/packing rewrite is not done here; the existing Branch 5
muffler topology is untouched.) The old catalyst pipe remains available as
`cat.model = "lossy_pipe"` with its fitted `loss_a = 1.5`, `loss_p = 0.5`
`[fitted]` and reproduces the old anchor levels exactly.

Preset switch (`data/e46m3_*.json`, all 8 E46 presets):

```json
"cat": {
  "enabled": true,
  "model": "monolith",
  "L": 260.0,
  "body_d": 120.0,
  "n_sec": 2,
  "brick_d": 110.0,
  "brick_L": 120.0,
  "cell_density_cpsi": 400.0,
  "wall_mm": 0.165,
  "open_area_ratio": 0.757,
  "loss_a": 1.5,
  "loss_p": 0.5
}
```

`loss_a` / `loss_p` are ignored when `model == "monolith"` (test
`test_no_fitted_loss_in_monolith_path` checks a 0 vs 99 change leaves the
transfer unchanged); they are retained only for the fallback.

## 1. Sourced geometry and provenance

Labels follow the task taxonomy (`[measured]`, `[estimated]`, `[literature]`,
`[fitted]`). `[spec]` is an OEM/vendor published statement, as in the repo's
existing research notes.

| Quantity | Value used | Label | Source / evidence |
|---|---:|---|---|
| Converters per car | 2 (one per bank, in the header/front-pipe assembly) | `[spec]` | BMW M exhaust development PDF [1], summarised in `research/e46m3_exhaust_stock.md` §4 |
| Bricks per converter | 2 cylindrical monoliths in sequence | `[spec]` | BMW PDF [1]: "Two cylindrical metal monoliths from the company EMITEC are arranged in sequence for each catalytic converter." |
| Cell density | 400 cpsi (square cells) | `[literature]` | Task brief + NGK HONEYCERAM 6.5/400 datasheet [2]: 400 cpsi, cell pitch 1.27 mm |
| Wall thickness | 0.165 mm (6.5 mil) | `[literature]` | NGK 6.5/400 [2]: 0.165 mm. (Task brief says ~0.1 mm; NGK also lists 4.3/400 = 0.110 mm, OFA 83.4 %, which is the alternative if a thin-wall brick is wanted.) |
| Cell pitch | 1.27 mm (25.4 / √400) | `[literature]` | NGK 6.5/400 [2] |
| Square channel / hydraulic diameter | 1.105 mm (pitch − wall); NGK lists 1.11 mm | `[literature]` | computed, agrees with NGK 6.5/400 hydraulic diameter 1.11 mm [2] |
| Open frontal area ratio (OFA) | 0.757 | `[literature]` | NGK 6.5/400 [2]: 75.7 %; equals (1 − 0.165/1.27)² = 0.757 |
| Equivalent circular channel radius | 0.5525 mm (`a_eq = d_h / 2`) | `[literature]` | hydraulic-diameter equivalence for a square cell |
| Brick diameter | 110 mm | `[estimated]` | no OEM figure (`[not found]`, `research/e46m3_exhaust_stock.md` §4); 5 mm skin/clearance inside the 120 mm preset can |
| Brick length | 120 mm each | `[estimated]` | within the 100–150 mm range in the brief; generic 400 cpsi brick in Santos & Costa is 127 mm Ø × 120 mm long [3] (not E46-specific) |
| Converter can length / diameter | 260 mm / 120 mm | `[estimated]` | inherited preset envelope; BMW research gives whole converter body 250–350 mm `[estimate]` and no can Ø (`[not found]`) |
| Gas gaps | 3 × 6.667 mm = 20 mm (inlet, between bricks, outlet) | `[estimated]` | remainder of 260 mm after 2 × 120 mm bricks, split evenly; geometry `add_chain` gas-gap edges |
| Brick open area | 0.007194 m² per brick (0.01439 m² for both) | derived from above | `S_open = OFA × π d_brick² / 4`; brick body area 0.009503 m² |
| Face end correction | 0.85 a_eq per face = 0.4696 mm; 0.9393 mm for both faces | `[literature]` | Rayleigh flanged-pipe end correction 8a/(3π) = 0.849a per face [4]; applied to both brick faces |
| `END_CORR_COEFF` | 0.85 | `[literature]` | as above; no fitted coefficient |
| `loss_a`, `loss_p` (fallback only) | 1.5, 0.5 | `[fitted]` | old stock catalyst fit; not used in monolith mode |

Conflict recorded, not hidden: the repo's BMW-sourced research note says the
E46 M3 converter has **200 cpsi metal monoliths with 40 µm foil** [1], while
this task and the aftermarket research note's Supersprint line say **400 cpsi
ceramic** [2]/task. The preset follows the task's 400 cpsi ceramic direction
because it is the only set with an independent manufacturer geometry (NGK
6.5/400) and it matches the ~0.75 open-area target. The 200 cpsi metal case
remains an open provenance conflict: it would have pitch 1.796 mm, 40 µm foil
and OFA ≈ 0.96, and would give a different, less attenuated brick. This is
flagged in §7; no attempt was made to fit 400 cpsi to the anchors.

Also note the brief's "~0.1–0.15 m² open area" is not physically possible in a
120 mm diameter can (body area is 0.0113 m², open area per brick 0.0072 m²).
It is treated as the 0.10–0.15 m **length** range; the resulting total open
area of both bricks is 0.0144 m².

## 2. Acoustic model

### 2.1 Narrow-channel viscous-thermal propagation

Each square monolith cell is treated as an equivalent circular capillary of
radius `a_eq = d_h/2` with the Kirchhoff/Tijdeman viscous-thermal solution
(Kirchhoff 1868; Rayleigh 1896; Zwikker & Kosten 1949; Tijdeman 1975 [5,6];
the same narrow-channel limit used for perforates, cf. Ingard & Ising 1967
[7] and Maa 1998):

- `x_v = a sqrt(-j ω / ν)`, `x_t = x_v sqrt(Pr)`, `F(x) = 2 J1(x) / (x J0(x))`
- `rho_eff = rho / (1 - F_v)`
- `C_eff = (1/(rho c²)) (1 + (gamma - 1) F_t)`
- `k = ω sqrt(rho_eff C_eff)` (convention `e^{+jωt}`, so attenuation
  `alpha = -Im k > 0`)
- `z = sqrt(rho_eff / C_eff)` (specific channel impedance)

Gas properties `rho(T)`, `c(T)`, `mu(T)`, `Pr` come from `exhaustsim.physics`
at the local mean of `T_in`/`T_out`. The series for `J0`/`J1` is truncated at
80 terms in Python and mirrored in JS with the same series; the JS/Python
comparison and Bessel checks are in `tests/test_monolith.py` and the earlier
probe (`|x|` up to 19.65, relative error ≤ 8.6e-15).

### 2.2 Brick two-port, face contraction and reflection

Parallel channels with total open area `S_open` give a brick impedance
`Z0 = z / S_open`. The transfer matrix uses the same form as the 1-D duct,
with the mean-channel velocity `u = mdot / (rho S_open)`, effective
wavenumbers `k± = k c / (c ± u)` and effective length
`L_eff = L_brick + 2 × 0.85 a_eq`:

```
a = exp(-j k+ L_eff),  b = exp(+j km L_eff)
A = D = 0.5 (1/a + 1/b)
B = 0.5 Z0 (1/a - 1/b)
C = B / Z0²
```

The impedance discontinuity `Z0 = z/S_open` against the 120 mm duct
`rho c / S_body` is the face reflection; the end correction is the open-area
contraction at the face. No fitted loss is present. At zero flow the matrix is
reciprocal (`det = 1`) and a matched anechoic termination has |transmission|
< 1; with flow `det = exp(j(k+ − km)L)` is convected (non-reciprocal) and
remains passive in the test. `monolith_field` gives the internal pressure /
velocity profile at fraction `xi` for the acoustic visualisation and is
end-point consistent.

### 2.3 Network and TD wiring

- `exhaustsim/geometry.py`: `cat.model == "monolith"` inserts three
  `add_chain` gas gaps (20 mm total) and two `Edge(kind="monolith",
  Z_model="narrow_channel")` bricks labelled `cat_brick0` / `cat_brick1`.
  Invalid geometry raises: bad cpsi, wall vs pitch, OFA disagreement, brick
  diameter, `n_sec`/`brick_L`, or can too short.
- `exhaustsim/network.py`: `edge_transfer_matrix` dispatches `kind="monolith"`
  to `monolith_matrix`; `edge_field` dispatches to `monolith_field`.
- `exhaustsim/td.py`: a monolith edge is discretised with open area
  `A = S_open`, equivalent diameter `sqrt(4 A/π)`, zero wall loss and
  `r_pack = 2 c alpha(f_ref)` from `monolith_alpha`; the area jump at the
  brick cell boundaries produces the contraction reflection in the TD grid.
  A stale-loop-variable bug found by `test_td_grid_uses_open_area...` (the TD
  grid used the previous edge's `kd`, so the bricks were being laid out at
  120 mm duct area instead of `S_open`) was fixed by refreshing `kd` in the
  duct-edge loop; targeted TD stock tests pass after the fix.
- `web/studio_template.html` has the JS mirror (`monolithGeom`, Bessel series,
  brick 2-port, `model === "monolith"` branch with `lossy_pipe` fallback) and
  `web/studio.html` was rebuilt with `python3 web/build.py`.

### 2.4 Constants and what is not modelled

All acoustic constants (Bessel series, `Pr` from physics, end-correction
coefficient 0.85, OFA/wall/pitch geometry) are `[literature]`; brick diameter,
brick length, can envelope and gas gaps are `[estimated]`. There is no
perforated/perforation model in the catalyst (the bricks are monolithic
channels), no washcoat thickness effect (NGK uncoated 75.7 % vs coated 69.0 %
in Santos & Costa), no separate 120→110 mm annulus contraction at the brick
face (only the open-area contraction `S_open`), and no temperature gradient
inside a brick (mean `T_in`/`T_out` used). The old fitted `loss_a`/`loss_p`
are not active in monolith mode.

## 3. Validation: before/after

All levels are tonal orders only, 1 m microphone, `--fmax 4000 Hz`, dB SPL /
dBA re 20 µPa. "Before" is `cat.model = "lossy_pipe"` in the same tree, which
reproduces the old anchors exactly.

### 3.1 Requested operating points

| rpm / load | Before SPL / dBA | After SPL / dBA | ΔSPL / ΔdBA |
|---|---:|---:|---:|
| 870 / 0 | 80.01 / 63.68 | 81.87 / 63.92 | +1.86 / +0.24 |
| 749.3 / 1 | 108.68 / 85.11 | 113.01 / 85.73 | +4.33 / +0.62 |
| 3000 / 1 | 114.16 / 100.41 | 113.96 / 100.17 | −0.20 / −0.24 |
| 6000 / 1 | 107.31 / 97.59 | 107.85 / 97.55 | +0.54 / −0.04 |
| 8000 / 1 | 109.06 / 104.37 | 109.01 / 104.31 | −0.05 / −0.06 |
| 5925 / 0 | 98.50 / 91.50 | 101.93 / 94.83 | +3.43 / +3.33 |
| 8000 / 0 | 96.64 / 90.61 | 98.71 / 92.53 | +2.07 / +1.92 |

### 3.2 Transfer function (network `|G|` at 1 m, dB)

| Frequency | sym before | sym after | anti before | anti after |
|---:|---:|---:|---:|---:|
| 150 Hz | 34.46 | 33.95 | 23.76 | 24.78 |
| 400 Hz | 34.08 | 33.15 | 0.02 | 0.73 |
| 1 kHz | 37.95 | 34.42 | 37.38 | 34.31 |
| 4 kHz | −4.43 | −8.93 | 9.39 | 5.03 |

### 3.3 `tests/recalibrate.py` anchors and gates

The anchor levels in the task (870/0 80.01/63.68; 749.3/1 108.68/85.11;
3000/1 114.16/100.41; 6000/1 107.31/97.59; 8000/1 109.06/104.37;
5925/0 98.50/91.50; 8000/0 96.64/90.61) are all reproduced by the fallback
(see table, "Before"). The monolith moves them as above; no anchor numbers in
`tests/recalibrate.py` were edited and no constants were tuned to preserve
them.

- `recalibrate.py` 6000 WOT gate (107.5/97.2 dBA ±1.5): after = 107.85/97.55
  → **PASS** (+0.35/+0.35 dB).
- 5925 rpm load-0 anchor gate "within 3 dB of 90 dBA": before = 91.50 dBA
  (+1.50, PASS); after = 94.83 dBA (+4.83, **FAIL**). This is a real
  regression of the monolith run, reported rather than tuned away.
- A-weighted load sweep non-decreasing / ≤2 dB jitter: before already has
  8000 rpm falls −1.40 and −2.89 dB (and 6000 rpm −0.98 dB); after adds a
  **−3.68 dB fall at 6000 rpm from load 0 to 0.25** (95.13 → 91.45 dBA) and
  has 8000 rpm falls −0.97/−2.01 dB. The 6000 rpm low-load fall is new; the
  8000 rpm non-monotonicity is not.
- WOT curve after: 1500 → 8000 dBA 93.4/…/104.3, peak at 8000, corr(rpm,SPL)
  −0.589, corr(rpm,dBA) +0.470, max step 6.8 SPL / 4.9 dBA (from the
  `recalibrate` run; report in `tests/recalib_report.txt`).

### 3.4 `tests/validate_spectrum.py`

Measured in this worktree against the SwRI reference:

| | PASS | WARN | FAIL |
|---|---:|---:|---:|
| Before (`lossy_pipe`) | 7 | 0 | 9 |
| After (`monolith`) | 6 | 0 | 10 |

The lost PASS is the 100 % load "order-comb decay 3x→12x rev" check:
measured −14.1 dB, model **−22.6 dB** after vs **−17.5 dB** before (the
monolith's high-frequency channel attenuation steepens the comb). All other
disposition lines are unchanged. (The task context quotes 7/1/8 legacy and
6/2/8 0D from another baseline/run; the numbers above are the direct
before/after measured here with the current tree. The TD summary is not
printed by this script; the 0D TD stock-grid and positivity tests pass after
the TD `kd` fix.)

## 4. Second-exhaust check without refitting

Same monolith geometry (`400 cpsi`, `0.165 mm`, `OFA 0.757`, 110 × 120 mm,
end correction 0.85) is used unchanged in every E46 preset. The stock and
cat-back (aftermarket rear section, stock catalyst retained) and sport
presets were evaluated at 6000 rpm WOT, `--fmax 4000`, with the **same**
`exhaust.cat` block (no refit):

| Preset | Target `_delta_6000_wot` SPL / dBA | Monolith SPL / dBA | Error SPL / dBA | Fitted-pipe baseline SPL / dBA | Baseline error |
|---|---:|---:|---:|---:|---:|
| stock | (recalib 107.5 / 97.2 ±1.5) | 107.85 / 97.55 | +0.35 / +0.35 | 107.31 / 97.59 | −0.19 / +0.39 |
| cat_back | 112.0 / 105.0 | 109.61 / 102.52 | **−2.39 / −2.48** | 111.76 / 104.69 | −0.24 / −0.31 |
| sport | 112.2 / 105.1 | 109.79 / 102.65 | **−2.41 / −2.45** | 112.11 / 105.01 | −0.09 / −0.09 |
| muffler_delete | 123.3 / 115.9 | 123.39 / 115.93 | +0.09 / +0.03 | 122.91 / 115.62 | −0.39 / −0.28 |
| resonator_delete | 105.6 / 95.9 | 106.48 / 96.76 | +0.88 / +0.86 | 105.88 / 96.66 | +0.28 / +0.76 |
| straight_through_race | 121.4 / 114.0 | 121.98 / 114.74 | +0.58 / +0.74 | 121.98 / 114.74 | +0.58 / +0.74 |

The second exhaust is worse under the fixed physical brick: cat_back and sport
are underpredicted by ≈2.4 dB SPL / 2.5 dBA, whereas the fitted lossy pipe
matched their target table to ≈0.3 dB. The ≥400 Hz band energy of cat_back
and sport is **below** stock after the monolith (−1.7 dB and −1.3 dB
respectively; check_presets output), so the model predicts a cat-back that is
louder only in the low-frequency band and slightly quieter above 400 Hz. No
refit was attempted; the error is reported as required by task 6.

## 5. Targeted tests and commands

Run from the worktree with
`cd /root/projects/exhaust-sim-cat && OMP_NUM_THREADS=1 PYTHONPATH=. python3 ...`:

- `tests/test_monolith.py` — **9 passed** (4.0 s): stock geometry constants,
  validation errors, Bessel series limits, brick matrix reciprocal/passive,
  field endpoints, no fitted loss in monolith path, fallback reproduces
  870/0 anchor 80.01/63.68, all E46 presets share one geometry, TD grid uses
  `S_open` and positive `r_pack`.
- `tests/test_mesh3d.py tests/test_viz.py tests/test_td_scheme.py` — **32
  passed** (210 s) before the TD-loop fix; after fixing `kd`, the affected
  `test_td_scheme.py::test_stock_grid_sanity` and
  `test_stock_cycle_positivity` — **2 passed** (28.6 s).
- `python3 web/ref.py && python3 tests/test_js_parity.py` — **PARITY OK**
  (max delta 0.121 dB tonal / 0.213 dB total; tolerance 0.15/0.30 dB).
- `tests/check_presets.py` — aftermarket levels above; script reports five
  `engine block differs from stock` failures (stock has `engine.intake`, the
  five modification presets do not; unrelated to `cat` but present in this
  tree) and one resonator_delete flag (total 106.5 SPL is 1.4 dB below stock
  within the 2.5 dB pole-detune tolerance; ≥400 Hz +0.6 dB). These are
  reported for the parent gate rather than hidden; the engine-block diff was
  not changed by this task.
- `tests/validate_spectrum.py` — counts above.

## 6. Files touched

- `exhaustsim/monolith.py` (new): geometry, Kirchhoff/Tijdeman channel,
  brick 2-port, alpha, internal field.
- `exhaustsim/geometry.py`: `cat.model == "monolith"` branch; fallback
  unchanged.
- `exhaustsim/network.py`: `kind="monolith"` dispatch in `edge_transfer_matrix`
  and `edge_field`.
- `exhaustsim/td.py`: monolith cell area/attenuation and the `kd` loop fix.
- `data/e46m3_*.json` (8): `cat` block switched to monolith geometry, fallback
  constants retained.
- `web/studio_template.html`: JS mirror; `web/studio.html` rebuilt.
- `tests/test_monolith.py` (new).
- `docs/research/catalyst_monolith_notes.md` (this note).
- `docs/provenance.md` / `research/e46m3_exhaust_stock.md` §5 dead-key note
  need to be updated by the parent: `cat.n_sec` is now consumed; the
  catalyst monolith provenance is here. (Not edited in this worktree.)

## 7. Open issues / limitations

1. **OEM material conflict**: BMW's development PDF says 200 cpsi metal
   monoliths with 40 µm foil [1]; the task and Supersprint source say 400 cpsi
   ceramic. The model uses 400 cpsi ceramic (NGK 6.5/400 geometry), which
   gives the least ambiguous literature constants but contradicts the
   `[spec]` source. A 200 cpsi metal alternative would be much less
   attenuated and should be evaluated if that source is taken as authoritative.
2. **Brick/can dimensions are estimates**: brick Ø 110 mm, brick length
   120 mm, can 260 × 120 mm and the 3 × 6.667 mm gas gaps have no OEM
   measurement; only the 400 cpsi/0.165 mm/OFA geometry is manufacturer
   sourced. The brief's "0.1–0.15 m² open area" cannot fit in the 120 mm can
   and is treated as the brick length range.
3. **Fit/gate regression**: the physical monolith raises the 5925 rpm no-load
   anchor from 91.50 to 94.83 dBA (fails the 90 ±3 dBA gate), introduces a
   −3.68 dB load-0→0.25 fall at 6000 rpm, and loses one `validate_spectrum`
   PASS (comb decay −17.5 → −22.6 dB vs measured −14.1 dB). No constants were
   tuned to hide these; the fallback `lossy_pipe` reproduces the old anchors.
4. **Second-exhaust underprediction**: with no refit the monolith leaves
   cat_back/sport ≈2.5 dBA below their target table and predicts ≥400 Hz
   energy below stock. A later task-6 pass on the muffler chamber/packing
   geometry would need to be tested with this same catalyst parameter set
   (or the conflict in 1 resolved first).
5. **TD linearisation**: TD uses one reference frequency for
   `monolith_alpha`; the 0D validation count quoted in the task context is
   not produced by `validate_spectrum.py` itself. The TD bug fix only changes
   monolith cells' area/attenuation, not ordinary duct cells.
6. `check_presets.py` `engine block differs from stock` (missing
   `engine.intake` in five modification presets) and the resonator_delete flag
   are pre-existing/out of scope for this catalyst task; parent should verify
   against base `915ba48` if they are gate failures.
7. JS UI still exposes only `exhaust.cat.L/body_d/loss_a` fields; the new
   monolith parameters are editable in preset JSON and are read by the JS
   core but not yet exposed as studio controls.

## Sources

1. BMW M GmbH, *The new BMW M3 — exhaust system* (development document):
   http://www.unofficialbmw.com/images/BMW_M3_Exhaust_System.pdf — two
   EMITEC monoliths in sequence per converter, 200 cells/in², 40 µm foil.
   Repo summary: `research/e46m3_exhaust_stock.md` §4.
2. NGK CERAMICS USA, *Ceramic substrates — HONEYCERAM square cell*:
   https://www.ngk-detroit.com/30.html — 6.5/400: wall 0.165 mm, pitch
   1.27 mm, OFA 75.7 %, hydraulic diameter 1.11 mm; 4.3/400: 0.110 mm, OFA
   83.4 %, hydraulic diameter 1.16 mm.
3. H. Santos & M. Costa, *The relative importance of external and internal
   transport phenomena in three way catalysts* (400 cpsi, 127 mm Ø × 120 mm,
   wall 0.1651 mm, OFA 75.7 % uncoated):
   https://ch4170.wordpress.com/wp-content/uploads/2011/08/santoscostai-j-heat-mass.pdf
4. Lord Rayleigh, *The Theory of Sound*, 2nd ed., vol. II (1896), §306
   (flanged open-pipe end correction 8a/3π = 0.849a per face); Sullivan &
   Crocker, J. Acoust. Soc. Am. 65, 1471 (1979) for the mean-flow end
   correction form.
5. M. R. Stinson, "The propagation of plane sound waves in narrow and
   wide circular tubes, and generalization of the uniform viscous and
   thermal boundary-layer approximations", J. Acoust. Soc. Am. 89, 550
   (1991); H. Tijdeman, "On the propagation of sound waves in cylindrical
   tubes", J. Sound Vib. 39(1), 1–33 (1975),
   https://doi.org/10.1016/S0022-460X(75)80206-9.
6. A. D. Pierce, *Acoustics: An Introduction to Its Physical Principles and
   Applications* (1989), ch. 10 (viscous-thermal tube propagation); C.
   Zwikker & C. W. Kosten, *Sound Absorbing Materials* (Elsevier, 1949);
   G. Kirchhoff, Ann. Phys. Chem. 210, 177 (1868).
7. K. U. Ingard & H. Ising, "Acoustic nonlinearity of an orifice", J.
   Acoust. Soc. Am. 42, 6 (1967); D.-Y. Maa, "Potential of microperforated
   panel absorber", J. Acoust. Soc. Am. 104, 2861 (1998) (perforate
   narrow-channel limit).

## Default policy (decision on merge, parent)

`cat.model` stays `"lossy_pipe"` (the calibrated default: fitted `loss_a`/`loss_p`) in all
eight E46 presets.  The monolith geometry fields are kept in the presets so the physical
element is one key away (`"model": "monolith"`).  Reason: with the monolith the model still
passes 6000/1 and 8000/1, but the measured 5925/0 anchor moves 91.50 -> 94.83 dBA (gate
90 +/- 3 fails), the 6000 rpm load sweep gains a -3.68 dB fall from load 0 to 0.25, and
`validate_spectrum.py` loses one PASS (12000 rpm load order-comb decay 3x->12x rev).
Turning the monolith on by default is therefore an owner calibration decision, not a
silent default change.

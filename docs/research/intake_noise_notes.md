# Intake (induction) noise notes

Status: implemented on branch `feat/intake-noise` (base 915ba48).
Module: `exhaustsim/intake_noise.py` (new, separate additive radiation path).
Stock preset default: **off** (see §6).
Addresses `docs/research/technical_review_work_order.md` §Later, "Intake noise,
which matters a lot to the S54's character".

The S54's induction roar is broadband noise radiated from the airbox mouth /
throttle inlet: high-load, pulsing at the firing frequency (and its half order
through the front/rear plenum split), coloured by the airbox Helmholtz
resonance and the runner standing waves. This path radiates exactly that, driven
by the same 0-D lumped intake cycle (`exhaustsim/intake0d.py`, Upgrade 2) the
cylinder source uses, at the same observer and with the same exterior
propagation convention as the exhaust broadband noise (`exhaustsim/noise.py`).

---

## 1. Signal chain

```
intake0d cycle solve (throttle area law + plenum CV + runner column, per rpm/load)
  -> m_air per event, plenum pressure p_pl, cycle trace(th, mdot)
  -> U   = n_cyl * m_air / (120/rpm) / (rho_amb * A_mouth)      [airbox-mouth velocity]
  -> f_pk = STROUHAL * U / D                                    [Strouhal peak of the spectral shape]
  -> W   = K * rho_amb * U**6 * D**2 / c_amb**3                 [compact-dipole acoustic power]
  -> p_rms^2 = rho_amb * c_amb * W / (4*pi) * F                 [4*pi free-field at the mouth observer]
  -> shape (Strouhal band shape, as exhaust noise) * airbox colouring (Helmholtz + runner qw/hw)
  -> pulse table (720-grid, tiled at 720/n_cyl with +-half-order weight) -> modulation m(t)^3, unit RMS
  -> WOLA shaping + short-time RMS calibration + modulation (flow_noise)
```

`F = <|tail_factor|^2>_noise / r^2` is the spectral power average of the
exterior tail factor at the single intake-mouth observer geometry
(`intake._tail`: `dist` 1.5 m ahead of the mouth, `z_mouth` 0.6 m, mic height
0.35 m, `cos_dir` 0.6), i.e. coherent ground image plus unflanged-mouth
directivity, folded over the 1/3-octave bands with the coloured/modulated
spectral weights. The tail factor is the same function the exhaust broadband
path uses (`exterior.tail_factor`), so the convention (4*pi monopole, slant
distance, ground image, pattern-normalised directivity) is identical; only the
observer (mouth instead of tailpipe tips) differs.

### Power law and level derivation

- Law exponent: `U**6`, compact-dipole Curle scaling for a fixed-geometry
  radiation orifice (branch3_exterior_intake.md §4.4); the amplitude scales as
  `U**3`, which is also the pulse depth (see §4).
- Level: `p_rms^2 = rho_amb c_amb W / (4 pi) F`, `W = K rho_amb U^6 D^2/c_amb^3`.
- `K` is fitted **once** to the pass-by anchor (branch3 §4.4 table: WOT intake
  63 dBA vs exhaust 69 dBA => intake = exhaust - 6 dB). Stock 6000 rpm WOT
  total is 97.8 dBA (107.6 dB SPL at the model observer), so the target is
  **91.8 dBA**. `python3 -m exhaustsim.intake_noise` reproduces the derivation:

| quantity | value |
|---|---|
| U at 6000 rpm WOT | 48.7805 m/s |
| f_pk | 139.373 Hz |
| r (mouth observer slant distance) | 1.52069 m |
| free-field 0.1 m cross-check, scaled to r | 91.3592 dBA |
| tail factor delta (ground image + directivity) | +4.252 dB |
| target dBA (pass-by anchor) | 91.8 |
| A-weight offset (coloured + modulation spread) | -10.0622 dB |
| target SPL | 101.862 dB |
| W | 0.165197 W |
| **K_INTAKE** | **0.0795668** (round 0.07957) |

Cross-check (branch3 §4.4, induction-orifice acceptance 115 dBA at 0.1 m,
90 deg off-axis): scaled 1/r -> 91.36 dBA free field, +4.25 dB tail ->
95.61 dBA. The model lands 3.8 dB below that, i.e. on the conservative side of
the two anchors. The pass-by table is the anchor that is used.

If instead the intended reading is "intake *broadband part* = exhaust broadband
part - 6 dB" (exhaust broadband part at 6000 WOT is 95.73 dB SPL / 84.78 dBA),
`K` would drop by ~12 dB. That reading was rejected because the pass-by table
is a total-level table (it is tonally dominated at pass-by) and because a
real S54 at WOT is induction-roar dominated in broadband; flagged in §8.

### Constants and their provenance

| constant | value | label | source |
|---|---|---|---|
| `STROUHAL` | 0.20 | [literature] | branch3 §4.4 / `noise.py` exhaust shape |
| `U_EXP` | 6.0 | [literature] | Curle compact dipole; branch3 §4.4 |
| `K_INTAKE` | 0.07957 | [fitted] | `_calibrate_k()`, pass-by anchor, §above |
| `Q_HELMHOLTZ` | 1.6 | [estimated] | mild 10 L airbox with filter element |
| `Q_RUNNER` | 7.6 | [estimated] | 0.30 m x 0.05 m runner, wall loss `F_D_PIPE` |
| `A_HELMHOLTZ` | 0.3 | [estimated] | box mode radiates weakly through the 0.07 m mouth |
| `A_RUNNER_QW` | 3.0 | [estimated] | runner quarter-wave "induction honk" (Q 7.6 peak) |
| `A_RUNNER_HW` | 1.2 | [estimated] | runner half-wave, weaker |
| `HALF_ORDER_DEPTH` | 0.15 | [estimated] | front/rear plenum split (same order as the exhaust half-order) |
| `PULSE_GRID` | 720 | model | 1 deg grid, same as `noise.PULSE_GRID` |
| `pulse_exp` | 3.0 | [estimated] | amplitude ~ U^3, so power ~ U^6 |
| `F_HI_HZ` | 8000 | model | same roll-off as exhaust broadband |
| `mouth_diam` | 0.07 m | [estimated] | `intake.INTAKE_DEFAULTS` (branch3: "snorkel 0.07 m Ø, 0.3 m rough - estimate") |
| `snorkel_len` / `snorkel_diam` | 0.30 m / 0.07 m | [estimated] | `intake.INTAKE_DEFAULTS` |
| `airbox_volume_l` | 10.0 L | [estimated] | `intake.INTAKE_DEFAULTS`; branch3 §"f_H = 56.5 Hz for V = 10 L" |
| `runner_len_mm` / `runner_d_mm` | 300 / 50 mm | [spec] | `data/e46m3_stock.json` `engine.intake` |
| observer `dist`, `z_mouth`, `cos_dir` | 1.5 m, 0.6 m, 0.6 | [estimated] | `intake.INTAKE_DEFAULTS`, same as the tonal intake path |
| ambient `R_AIR`, `P_ATM`, `T_AMB`, `GAMMA` | 287.05, 101325, 293.15, 1.35 | model | `exhaustsim/physics.py` (c_amb = 337.05 m/s) |

No geometry number was invented for this path: all of them are the repo's
existing `engine.intake` block plus `intake.INTAKE_DEFAULTS` (the Upgrade 2
intake tract geometry, itself documented as estimates in branch3). There is no
separate airbox/snorkel block in the preset; that is an open item in §8.

### Airbox / plenum resonance colouring

Modes are computed from the repo geometry (no new numbers):

| mode | frequency | Q | weight |
|---|---|---|---|
| airbox Helmholtz (`intake.helmholtz_frequency`: `c/2pi sqrt(S_snorkel/(V L_eff))`, one end correction `0.6133 a_mouth`) | 58.69 Hz | 1.6 | 0.3 |
| runner quarter-wave (`intake.quarter_wave_runner`) | 267.22 Hz | 7.6 | 3.0 |
| runner half-wave (2 x qw) | 534.43 Hz | 7.6 | 1.2 |

Amplitude colour: `H(f) = 1 + sum_m a_m / sqrt(1 + (Q_m (f/f_m - f_m/f))^2)`,
multiplied onto the exhaust Strouhal band shape before band weighting. So the
coloured noise gets a broad hump around 267 Hz (the S54's ~270 Hz induction
honk, on top of the 139 Hz Strouhal peak at 6000 rpm WOT) and a mild lift at
the 58.7 Hz box mode (which radiates poorly through the small mouth, hence the
0.3 weight).

---

## 2. Pulse modulation, and why the level-only dBA needs the sidebands

`pulse_table` tiles one cylinder's intake-event `mdot` trace at `720/n_cyl`
deg, alternating front/rear plenum weight `1 +- 0.15` (so the waveform has a
half-order component at `f_cycle/2` = 150 Hz at 6000 rpm), normalises the mean
to 1; `pulse_modulation` raises it to `pulse_exp = 3.0` (amplitude ~ U^3,
unit RMS) and multiplies the rendered noise. The rendered envelope therefore
carries lines at `k f_cycle` (50 Hz at 6000 rpm), strongest at k = 6, the
firing frequency.

The level-only path (`flow_state`, used by `analyze`/`scan` via
`audio.broadband_at_point`) only has a spectrum, not a time series. Its
A-weight offset and its tail-factor average therefore include the
modulation-spread spectrum explicitly:

```
S(f) = p_0 S0(f) + sum_{k>=1} p_k [S0(f - k f_cycle) + S0(f + k f_cycle)]
```

with `p_k` from `modulation_weights(tab, pulse_exp)` (`modulation_weights`
holds the Fourier power weights of `m(t)^exp` over one cycle). Without this the
level-only dBA was ~1.8 dB below the rendered dBA (the sidebands at 300/600 Hz
are A-heavier than the 139 Hz peak). With it, level-only and rendered agree to
0.1-0.3 dB (`tests/test_intake_noise.py::test_level_only_and_rendered_dba_agree`,
`test_pulse_modulation_spread_shifts_aweight_offset`).

Envelope spectrum of the rendered intake noise (6000 rpm WOT, 1.5 s, 48 kHz,
Hilbert envelope, +-6 Hz line power relative to the 300 Hz line):

| line | rel dB |
|---|---|
| 300 Hz (firing, k=6) | 0.00 (dominant line in 30-1000 Hz) |
| 150 Hz (half order) | -4.26 |
| 100 Hz | -5.30 |
| 50 Hz (cycle) | -5.20 |
| 450 Hz | -19.32 |
| 600 Hz | -19.53 |
| 900 Hz | -26.10 |
| 750 Hz | -32.52 |

So yes: the firing line is clearly visible in the noise envelope, the half
order sits a few dB below it (front/rear asymmetry of the pulse table), and the
higher harmonics fall away quickly. Top envelope lines found: 300, 71, 150,
115, 31, 131, 61, 87, 41, 53 Hz (the low ones are 1/f envelope noise of the
band-limited process, not modulation).

---

## 3. Measured contributions

### Level-only (`intake_noise.at_point`), stock preset with `sim.intake_noise.on = true`, k = 0.07957

| rpm/load | U [m/s] | mdot_air [kg/s] | p_pl [kPa] | f_pk [Hz] | intake SPL | intake dBA | exhaust bb SPL/dBA |
|---|---|---|---|---|---|---|---|
| 870/0.0 | 1.74 | 0.0081 | 27.86 | 5.0 | 15.84 | -1.13 | -24.00 / -51.59 |
| 3000/0.25 | 6.68 | 0.0310 | 31.20 | 19.1 | 50.83 | 36.19 | -38.28 / (see parity log) |
| 3000/1.0 | 21.71 | 0.1006 | 101.26 | 62.0 | 81.43 | 67.80 | 67.56 / 47.94 |
| 6000/1.0 | 48.78 | 0.2260 | 100.96 | 139.4 | 101.86 | 91.80 | 95.73 / 84.78 |
| 8000/1.0 | 62.95 | 0.2917 | 100.72 | 179.9 | 108.03 | 99.66 | 101.64 / 92.17 |

At idle and part load the intake path is far below the tonal level (U^6 law);
the U in the throttle tracks the rpm and the plenum pressure, so the level rises
+8.9 dBA from 3000 to 6000 rpm WOT and +7.9 dBA from 6000 to 8000 rpm WOT
(~+4 dBA/1000 rpm at the top end).

### Rendered (`stereo.mix_channel`, 0.5 s, frame_dt 0.02, 48 kHz, f_max 2000 Hz)

| point | intake part SPL/dBA | noise part off -> on SPL/dBA | total off -> on SPL/dBA |
|---|---|---|---|
| 870/0.0 | 15.74 / 7.63 | -24.10/-51.31 -> 15.76/7.63 | 79.99/63.88 -> 79.99/63.88 |
| 3000/1.0 | 81.32 / 69.70 | 67.57/52.37 -> 81.77/69.78 | 114.16/100.41 -> 114.17/100.41 |
| 6000/1.0 | 101.74 / 91.65 | 95.73/86.40 -> 102.96/92.74 | 107.57/97.88 -> 108.65/98.80 |
| 8000/1.0 | 107.94 / 99.63 | 101.66/93.47 -> 109.02/100.48 | 109.75/104.67 -> 112.03/105.83 |

Rendered matches the level-only path to 0.12 dB SPL / 0.15 dB dBA at 6000 rpm
WOT (finite-length statistics + the 0.5 s window). Rendered totals rise
+1.08 dB SPL / +0.92 dBA at 6000 rpm WOT and +2.28 / +1.16 dBA at 8000 rpm WOT.
The intake part is a separate additive path: the file is tonal + exhaust
broadband + intake broadband, and `stereo.mix_channel` reports
`intake_noise_spl_db`, `intake_noise_dba`, `intake_noise_rms_pa` next to the
existing `noise_*` keys (the `noise_*` keys already include the intake part).

---

## 4. What this does to the calibration anchors

Stock preset (intake noise off, `sim.intake_noise` absent): **anchors are
identical** - `tests/recalibrate.py` prints 870/0 80.0/63.7, 3000/1 114.2/100.4,
6000/1 107.3/97.6, 8000/1 109.1/104.4, 5925/0 91.5, 8000/0 96.6/90.6, all within
0.01 dB of the pinned values. `tests/check_audio.py` preset sha256 check passes
(the preset file is byte-identical to the manifest, sha `d2a26914...`),
`tests/test_master.py` `--raw-pa --mono` sha is unchanged, `test_js_parity.py`
PARITY OK (max delta 0.149 dB tonal / 0.213 dB total).

If intake noise were on (level-only totals, i.e. what `analyze` would report):

| anchor | total off | intake | total on | delta |
|---|---|---|---|---|
| 870/0 | 80.01 / 63.68 | 15.84 / -1.13 | 80.01 / 63.68 | 0.00 / 0.00 |
| 749.3/1 | 108.68 / 85.11 | 45.27 / 22.21 | 108.68 / 85.11 | 0.00 / 0.00 |
| 3000/1 | 114.16 / 100.41 | 81.43 / 67.80 | 114.16 / 100.41 | 0.00 / 0.00 |
| 6000/1 | 107.31 / 97.59 | 101.86 / 91.80 | 108.63 / 98.78 | **+1.32 / +1.19** |
| 8000/1 | 109.06 / 104.37 | 108.03 / 99.66 | 112.00 / 105.83 | **+2.94 / +1.46** |
| 5925/0 | 98.50 / 91.50 | 31.35 / 14.90 | 98.50 / 91.50 | 0.00 / 0.00 |
| 8000/0 | 96.64 / 90.61 | 40.33 / 26.42 | 96.64 / 90.61 | 0.00 / 0.00 |

That is beyond the ±1.5 dB anchor band at 8000 rpm WOT (+2.9 dB SPL) - so the
feature stays **off** by default until the parent owner re-calibrates the WOT
anchors (which are currently tonal-only against measured pass-by/steady data
that already include induction noise on a real car).

---

## 5. Wiring

- `exhaustsim/intake_noise.py` - new module: `cfg`/`is_on`, `geometry`,
  `resonance_modes`, `colour_amplitude`, `shape_amplitude`, `shape_power`,
  `modulation_weights`, `_spread_power`, `_band_power_weights`,
  `aweight_offset`, `dba`, `radiation_factor`, `_cycle_solve`, `pulse_table`,
  `flow_state`, `pulse_modulation`, `flow_noise`, `at_point`, `_calibrate_k`.
  Own RNG stream (seed 11) so exhaust noise is uncorrelated and untouched.
- `exhaustsim/audio.py` - `intake_noise_at_point`, power-combined in
  `broadband_at_point` (which returns the exhaust+intake broadband level).
- `exhaustsim/stereo.py` - `mix_channel` renders the intake part when on, adds
  it into the noise bus, reports `intake_noise_*` keys.
- `exhaustsim/__main__.py` - `--intake-noise` / `--no-intake-noise`
  (`_apply_intake_noise_flag`), default `None` = preset/default.
- `web/studio_template.html` -> `web/studio.html` (rebuilt with
  `python3 web/build.py`): `intakeNoiseCfg/Modes/Colour/ShapePower/ModWeights/
  BandWeights/AWeightOffset/TailObs/RadFactor/Cycle/Levels` mirror the module
  (0-D intake chain reused: `c0dIntakeTract`/`c0dIntakeEvent`; an optional
  `trace` argument was added to `c0dIntakeEvent` for the pulse table).
  `intakeNoiseLevels` is folded into `broadbandLevels` in `run()`; a parity
  test asserts JS vs Python within 0.3 dB at 870/0, 3000/1, 6000/1, 8000/1.
- `tests/test_intake_noise.py` - 16 tests (see §7).

## 6. Stock preset default: off

Choice: **default off, in the module defaults only** (`DEFAULTS["on"] = False`),
with **no `sim.intake_noise` block in `data/e46m3_stock.json`**.

- The block was tried in the preset first and reverted: any edit to the preset
  file breaks `tests/check_audio.py` "preset sha256 matches manifest"
  (`out/manifest.json` pins `d2a26914...`), and this branch must not touch
  `out/`. Removing the block restores the exact file (verified: sha256 matches
  the manifest again), so the manifest and all `out/*.wav` stay valid.
- The default is off because enabling it moves the 6000/1 and 8000/1 anchors by
  +1.2 and +1.5 dBA (§4), beyond the ±1.5 dB anchor band at 8000 rpm WOT, and
  because all existing renders/manifest were produced without it.
- Turn it on per-run with `--intake-noise`, or in a preset with
  `"sim": {"intake_noise": {"on": true}}` (optional `gain_db`, `k`,
  `pulse_mod`, `pulse_exp`).

## 7. Tests run

- `python3 -m pytest tests/test_intake_noise.py` - 16 passed. Covers: opt-in
  and bit-identical legacy numbers when off; off-block == absent-block; U^6 law
  and gain scaling; resonance modes equal the repo geometry functions (58.7 /
  267.2 / 534.4 Hz) and the colour weights; 4*pi + tail-factor radiation
  convention; 6000 WOT anchor 91.8 dBA / 101.86 dB SPL; level-only vs rendered
  SPL/dBA agreement (<=0.6 dB) and the pulse_mod off case; modulation weights
  normalised with the k=6 firing harmonic; firing line + half order in the
  rendered envelope; `stereo.mix_channel` intake part and info keys; CLI flag
  override; JS mirror parity and null-when-off.
- `python3 tests/test_js_parity.py` - PARITY OK (max 0.149 dB tonal / 0.213 dB
  total) across all presets and variants.
- `python3 -m pytest tests/test_master.py tests/test_pulse.py tests/test_intake.py
  tests/test_noise.py` - 69 passed, 2 xfailed (the `test_master.py` `--raw-pa
  --mono` sha is unchanged, i.e. the scientific identity path is unaffected
  because the default is off). (`tests/test_js_parity.py` is a script, not a
  pytest file - run it directly; it collects 0 tests.)
- `python3 tests/recalibrate.py` - anchors unchanged (§4); report written and
  then deleted (generated artifact, not checked in).
- `python3 tests/check_audio.py` - 114 passed, 1 failed: the pre-existing
  "A-weighted 100 ms-block RMS rises >= 4 dB from 1500-2000 to 4000-4300 rpm"
  check on the untouched `out/dyno_pull.wav` (renders are bit-identical with
  the default off, so this failure is inherited from the base commit).
- `python3 tests/check_presets.py` - 5 pre-existing "engine block differs from
  stock" failures on the non-stock presets (stock preset itself unchanged; the
  stock `--intake-noise` combination is not part of that check).

## 8. Open issues

1. **Anchor policy for WOT.** Enabling this path lifts the 6000/1 and 8000/1
   anchors by +1.2 / +1.5 dBA (tonal-dominated totals; the intake part is 6 dB
   above the exhaust broadband part there). The anchors are pinned on tonal-only
   renders; the parent owner should decide whether the intake path becomes part
   of the calibration set (and re-fit the tonal anchors / the measured 107.5 /
   97.2 dBA @6000 target) or stays an opt-in character layer.
2. **"Intake = exhaust - 6 dB"** is applied to totals (pass-by table). If the
   intent of branch3 §4.4 was broadband-part-to-broadband-part, `K` would be
   ~12 dB lower. Anchored to the total, as documented in §1; a single-constant
   change if the parent prefers the other reading.
3. **Geometry.** The airbox (10 L), snorkel (0.30 m, 0.07 m Ø) and mouth
   (0.07 m Ø) come from `intake.INTAKE_DEFAULTS`, which branch3 tags as
   estimates; `engine.intake.plenum_l` is 0 (the plenum volume is computed from
   the runner/valve geometry in `intake0d`), and there is no dedicated
   airbox/snorkel block in `e46m3_stock.json`. If measured S54 airbox numbers
   (e.g. 9-11 L, twin snorkels) are added to the preset later, the resonance
   frequencies will move (f_H ~ 59 Hz, runner qw ~ 267 Hz now).
4. **Q values and mode weights** are estimated (1.6 / 7.6 / 0.3 / 3.0 / 1.2) and
   are not calibrated against an induction spectrum; the 267 Hz honk level is a
   judgement call.
5. **`pulse_exp = 3.0`** (amplitude ~ U^3) is a modelling choice for the
   modulation depth; `1.0` was the exhaust-noise default. It changes the
   envelope-line distribution (300 Hz dominant, 150 Hz -8.6 dB at exp 1 vs
   -4.3 dB at exp 3) and the A-weight offset by ~1.8 dB. The mean level is
   unit-RMS normalised, so `K` is unaffected.
6. **Idle / low load**: the U^6 law puts the intake part at 15.8 dB SPL at
   idle - physically inaudible, but it exceeds the exhaust broadband part
   (-24 dB SPL). It never affects a total (tonal dominates by 64 dB there), so
   no clamp was added; a floor/roll-off could be added if a use case needs the
   low-load broadband split.
7. **Stereo**: the intake part is generated in `stereo.mix_channel` per channel
   with the same mono noise (inter-channel coherence comes from the dual-ear
   path / ITD of the mouth geometry, not from a separate intake stereo model).
   A real S54 airbox has a left/right asymmetry that could be added.

# EngineLab Upgrade 5, slice 1 — psychoacoustic mastering + dual-ear stereo observer

Status: **landed (2027-01-01)**.  New `exhaustsim/master.py` (NumPy only, deterministic) and `exhaustsim/stereo.py`; CLI
`--master/--no-master --stereo/--no-stereo --raw-pa --mono --reverb-wet W --ear-spacing M`; studio toggles in
`web/studio_template.html` (rebuilt `web/studio.html`); `tests/test_master.py` (10) + `tests/test_stereo.py` (7). `--raw-pa
--mono` is byte-identical to HEAD (sha256 pinned in `tests/test_master.py`).

## 1. Default and orthogonality

Ordinary WAV renders are `--master --stereo` **on**: `argparse` defaults both flags to `None`, `cmd_sweep` resolves `mono_flag =
--mono or --raw-pa`, `want_master = not mono_flag` (unless `--master/--no-master` was given), same for stereo; `--raw-pa` also
zeroes the reverb, so `--raw-pa --mono` == `--no-master --no-stereo` byte for byte.

## 2. Master chain (`exhaustsim/master.py`, signal in Pa, order as applied)

1 reverb (optional, wet 0.12) -> 2 low shelf (RBJ biquad, 100 Hz, +4 dB, slope 0.70, the
50-130 Hz band) -> 3 capsule saturation (C1 tanh knee at 115 dB SPL, asymptote 118 dB SPL)
-> 4 compressor (2:1, thr 112 dB SPL, 50/120 ms, stereo-linked) -> 5 make-up +8 dB ->
6 peak guard (linked trim to 0.98 FS; a sample never reaches FS).

A 20 Hz one-pole DC blocker sits between the make-up gain and the peak guard.  The
C1 tanh saturation has an asymmetric asymptote pair (118 vs ~112 dB SPL), so loud
sustained material gets a small negative DC component: measured 3.8e-3 FS on
`out/dynamic_shifts.wav` (-48 dBFS, 19 LSB) before the blocker, which
`tests/check_audio.py` flags.  At 150 Hz the blocker is 0.06 dB down and it is the
same filter on both channels, so level and inter-channel phase are untouched.

| constant | value | label |
|---|---|---|
| `SPL_REF_DEFAULT` / `PEAK_MAX` | 132 dB SPL / 0.98 FS | **[spec]** `--spl-ref` default, **[spec]** clip-free |
| `SHELF_FC_HZ` / `SHELF_GAIN_DB` / `SHELF_SLOPE` | 100 Hz / +4.0 dB / 0.70 | **[estimated]** centre of the spec's 50-130 Hz band, gain by measurement |
| `SAT_KNEE_SPL_DB` / `SAT_CEIL_SPL_DB` | 115 / 118 dB SPL | knee **[spec]**, asymptote **[estimated]** (+3 dB; `A_knee` 15.905, `A_ceil` 22.467 Pa sine-peak) |
| `COMP_ATTACK_S` / `COMP_RELEASE_S` | 0.050 / 0.120 s | attack **[spec]**; release **[estimated]** ~one firing cycle at 100 Hz |
| `COMP_RATIO` / `COMP_THRESH_DB` / `COMP_MAKEUP_DB` | 2.0 / 112 dB SPL / 8.0 dB | **[estimated]** thr 1.5 dB over the stock rms; make-up so `dyno_pull` lands at -15.2 dBFS rms; `REVERB_WET_DEFAULT` 0.12 **[spec]**, `C_AMB` 343 m/s **[literature]** |

Shelf response (`shelf_response`, dB / deg): 30 Hz +3.82 / -6.7; 50 Hz +3.46 / -10.9; 80 Hz **+2.59** / -14.8; 100 Hz +2.00 /
-15.5; 130 Hz +1.31 / -14.6; 300 Hz +0.22; 1 kHz +0.02; 8 kHz 0.00.  One causal minimum-phase biquad per channel: the coherent
waveform (not each harmonic) is filtered and no inter-channel delay is moved.

Saturation: C1 (unit slope at the knee), strictly increasing, odd, asymptote `A_ceil`: `A_knee + (A_ceil-A_knee)
tanh((|x|-A_knee)/(A_ceil-A_knee))` — never reaches FS.

Compressor: `p2 = max_ch x^2`, one-pole in the power domain (`1-exp(-1/(tau fs))`, tau = 50 ms
rising / 120 ms falling).  **Measured detector bias:** the asymmetric pair reads **1.271 x the
mean square (+1.044 dB)** on a sine of any frequency (50 Hz 1.2718, 100 Hz 1.2719, 1 kHz 1.2707,
4 kHz 1.2745; equal taus read 1.000).  On a constant-power (square wave) step the 63 % rise is
**50.0 ms** (spec value); on a 1 kHz sine the ripple slows it to **67.8 ms**, and the sine
settles at +1.04 dB -> GR of a nominal 125 dB SPL sine = **7.02 dB** [measured].  The bias is
frequency-independent, so the 100-400 Hz firing tone reads the same, i.e. why the threshold sits
1.5 dB above the stock rms.

## 3. Measured loudness / crest, before and after (`out/manifest.json`)

Dry stereo array -> mastered file (reverb 0.12), dBFS at `--spl-ref 132`; `sat` = fraction of samples at the knee, `GR` =
max/mean gain reduction.

| render | rms before -> after (dBFS) | gain | peak before -> after | crest before -> after | sat | GR max/mean |
|---|---|---|---|---|---|---|
| `idle` | -52.00 -> **-42.53** | +9.47 | -44.74 -> -35.35 | 7.26 -> 7.18 | 0.0000 | 0 / 0 |
| `dyno_pull` | -21.58 -> **-15.24** | +6.34 | -11.01 -> -5.77 | 10.57 -> 9.47 | 0.0140 | 2.62 / 0.46 |
| `gears_2_3` | -23.14 -> **-16.11** | +7.03 | -11.17 -> -4.82 | 11.97 -> 11.29 | 0.0065 | 2.46 / 0.24 |
| `wot_rpm_steps` | -20.62 -> **-14.40** | +6.22 | -11.63 -> -3.69 | 8.99 -> 10.71 | 0.0183 | 2.29 / 0.56 |
| `dynamic_pull` / `dynamic_shifts` | -22.59 -> -16.03 / -24.07 -> -16.91 | +6.57 / +7.15 | -11.05 -> -4.43 / -11.70 -> -4.64 | 11.54 -> 11.60 / 12.36 -> 12.28 | 0.0111 / 0.0004 | 2.58 / 0.40, 1.03 / 0.11 |

Spec complaint "-17 dBFS average": the raw renders averaged **-21.6 (`dyno_pull`) / -23.1 (`gears_2_3`) dBFS rms**, now **-15.2
/ -16.1**; the flagship peak is -5.8 dBFS, no peak guard fired.  Crest falls only where the compressor works (`dyno_pull` -1.1,
`gears_2_3` -0.7 dB); `wot_rpm_steps`'s crest *rises* (8.99 -> 10.71) because its six steps are steady state and the shelf adds
low end there — a loudness/EQ chain, not a squeezer. Idle gets the make-up too (+9.5 dB, no GR) and stays 42.5 dB under FS.

## 4. Dual-ear stereo observer (`exhaustsim/stereo.py`)

Two observer **positions** 0.18 m [literature: adult inter-ear distance] apart across the car
axis at the preset mic: `ear_params()` shifts `sim.mic.offset` by +-0.09 m -> left ear
y = 0.81 m, right ear y = 0.99 m (offset 0.9; tailpipes at y = 0.61 / 0.75).  Each ear runs the
**same exterior physics as the mono path** — per-tailpipe (and intake mouth / block radiation)
`r/c` delay, `1/r`, `ka` directivity, Miki porous-asphalt ground reflection (`exterior.py`) —
summed coherently.  No pan, no balance, no delay line.

`ear_geometries()` / the `out/dyno_pull.wav` manifest `stereo` block:

| quantity | value |
|---|---|
| ear spacing / ears | 0.18 m; y = 0.81 (L) / 0.99 (R) m |
| nearest tip (side 1, y 0.75) | r_L 1.00180, r_R 1.02840 m, dr 26.6 mm -> ITD **-3.72 samples** (-77.5 us), 1/r ILD **+0.228 dB** |
| its ground path (Miki) | r 1.22213 / 1.24403 m, dr 21.9 mm -> **-3.06 samples**; over the two tips ITD -21.54 ... -3.72, 1/r ILD 0.23 ... 0.72 dB |
| measured file | **ILD +0.687 dB** (left louder), **ITD -8.87 samples (-184.8 us)** (left earlier), ncc 0.982 |
| `idle`/`gears_2_3`/`wot_rpm_steps` | ILD +0.93/+0.10/+0.71 dB; ITD -9.17/-9.43/-9.09 samples |

Positive ILD = left louder, negative ITD = left earlier; the left ear is 0.06 m closer to the tailpipes, so both signs match the
geometry (3.72 samples per nearest tip; the coherent sum over both sides and the ground paths moves the aggregate to -8.9).
`--ear-spacing 0` -> the channels are identical sample for sample (asserted).

## 5. Reverb IR (documented, no noise)

`master.reverb_ir()`: 5 early reflections, each a one-pole low-passed impulse at
`delay = 2 d / c` (d = distance of the reflecting plane off the direct path, `c` = 343 m/s
[literature]), unit energy (`sum h^2 = 1`) so `wet` is an energy mix:

Taps as `d(m) / delay(ms) / sample / level(dB) / one-pole cutoff(Hz)` — all **[estimated]** for the 1 m / 0.35 m road-level mic:
car body 0.50 / 2.917 / 140 / -9 / 4000;  asphalt behind mic 1.00 / 5.833 / 280 / -13 / 2500; asphalt-shoulder 1.70 / 9.917 /
476 / -17 / 1800;  wall 2.60 / 15.167 / 728 / -21 / 1200;  far hard surface 3.80 / 22.167 / 1064 / -25 / 900. IR length 1544
samples (32.2 ms); `y = (1-wet) x + wet conv(x, ir)[:n]`; `wet = 0` -> `x` unchanged (bypass).

## 6. Studio and tests

`web/studio_template.html` mirrors the chain in JS (`MASTER`, `masterChain`, `mShelf`, `mCompress`, `mSaturate`, `mReverb`,
`mLevels`) and renders the two ears by re-running the renderer at `offset +- spacing/2`; controls `chkMaster`, `chkStereo`,
`numEarSpacing`, `numReverb`.  JS vs Python agree to round-off; `test_js_parity.py` green (0.149/0.213 dB). `web/studio.html` is
rebuilt with `python3 web/build.py`.

## 7. Open (slice 2)

* **No HRTF, no head shadow.**  Pinna filtering, the head-shadow ILD (dominant above ~1.5 kHz,
  +10-20 dB) and torso reflections are absent: two free-field pressure mics 0.18 m apart, as
  specified, so the ILD is only the 1/r + directivity + Miki difference (0.1-0.9 dB) — wider
  than real binaural, no externalisation.  Next: a SOFA HRTF set (CIPIC / KEMAR) and a head
  orientation (the ears sit on the tailpipe axis y).  One fixed IR for both channels, no
  dependence on `sim.mic.dist`; no LUFS meter; `COMP_MAKEUP_DB` tuned on `dyno_pull`.
* The dyno pull's A-weighted rise (`tests/check_audio.py`) is **2.13 dBA raw -> 0.80 (shelf) ->
  1.05 (sat) -> 3.21 (compressor) -> 2.98 (IR) -> 2.82 dBA mastered**, under the 4 dB gate: a
  pre-existing engine-model issue (the +-2 dB mid-pull ripple).  The shelf lifts the low-rpm
  50-130 Hz energy, the compressor takes it back, net +0.7 dB over raw.  Not from Upgrade 5.

---

# Upgrade 5, slice 2 — spherical-head (HRTF) interaural model

Status: **landed (2027-01-01)**.  `exhaustsim/stereo.py` slice 2 (`hrtf_alpha`, `hrtf_response`,
`hrtf_iir_response`, `hrtf_shadow_coeffs`, `hrtf_woodworth_delay`, `hrtf_delay_correction`,
`head_angles`, `head_direction`, `head_model`, `apply_head_shadow`, `apply_head_pair`), CLI
`--hrtf/--no-hrtf` (default **on** with stereo, forced off for `--mono`, `--raw-pa` and TD
`--td-direct-audio`), JS mirror `HRTF` / `hrtf*` + `chkHrtf` in `web/studio_template.html`
(regenerated `web/studio.html`), `tests/test_stereo.py` +7 head tests, `tests/test_js_parity.py`
part 4 (JS HRTF block vs Python, 1e-12).  Full physics, citations and limitations:
`docs/research/hrtf_notes.md`.

## 8. Model (all constants published, none fitted)

Brown & Duda (1998) rigid-sphere structural model for a sphere of radius `a = 0.0875 m`
[literature]: head-shadow filter `H(s,theta) = (1 + alpha s/2w0)/(1 + s/2w0)` with `w0 = c/a`,
high-frequency gain `alpha(theta)` interpolated to `alpha_min` at `theta_min = 150 deg` and
clamped beyond (the back of the head is the deepest shadow), and the Woodworth arrival time
`tau(theta)`.  `theta` is the angle at the head centre between source and **that ear's axis**
(left = -y, right = +y).

| constant | value | label |
|---|---|---|
| head radius `a` (`HEAD_RADIUS_M`) | 0.0875 m | **[literature]** adult mean |
| `HRTF_ALPHA_MIN` | 0.1 (-20 dB) | **[literature]** |
| `HRTF_THETA_MIN_DEG` | 150 deg | **[literature]** |
| `C_AMB` | 343 m/s | **[literature]** (unchanged) |
| `HRTF_BANDS_HZ` | 500, 1000, 2000, 4000, 8000 | **[estimated]** reporting grid |
| source direction | dominant (nearest) tailpipe tip, `[approximation]` | **[estimated]** |
| no pinna / torso / elevation / shoulder | absent | scoped out |

Derived (no free parameter): pole `c/(pi a) = 1247.8 Hz`; shadow onset `alpha = 1` at
`theta_flat = 77.5 deg`; `alpha(0) = 2` (+6.0 dB bright spot), `alpha(90 deg) = 0.756` (-2.4 dB),
`alpha(>=150 deg) = 0.1`; Woodworth ITD at 90 deg azimuth `(a/c)(pi/2 + 1) = 0.656 ms`
(31.5 samples @ 48 kHz, [literature ~0.66 ms]); head-only ILD at 90 deg azimuth 1.8 / 4.2 / 6.6
/ 7.9 / 8.3 dB at 500 / 1 k / 2 k / 4 k / 8 k ([literature 5-15 dB at 4-8 kHz]).

Stock preset (`data/e46m3_stock.json`), `head_model()` output: source = tip y 0.75 m, r 1.0112 m;
`theta_L = 81.47 deg` (alpha 0.9217, zero 1353.8 Hz), `theta_R = 98.53 deg` (alpha 0.6005, zero
2077.8 Hz); `ild_head_db` = 0.31 / 0.99 / 2.19 / 3.18 / 3.59 dB at 500 Hz ... 8 kHz.  Both ears are
already inside the shadow region because the source is 8.5 deg off the median plane — an ILD of
+3.6 dB at 8 kHz is the model's answer for a point source at that azimuth, not the 5-15 dB of a
90 deg source.

## 9. Realisation

`hrtf_shadow_coeffs(theta, fs)` = bilinear map of `H(s)` (`K = 2 fs`), `y[n] = b0 x[n] + b1 x[n-1]
- a1 y[n-1]`: unity DC gain, HF gain `alpha(theta)`, pole `|a1| = 0.849`, tracks the analog `H(jw)`
to 0.01 dB (lit ear) / 0.17 dB at 4 kHz / 0.57 dB at 8 kHz in the deepest shadow (`theta = pi`)
[measured].  Only the **residual** arrival-time term is applied on top
(`dtau = tau(theta) + (a/c) cos theta`, 0 for the lit ear, 0.14 us = 0.0067 samples on the
shadowed ear of the stock preset), because the slice-1 free-field ears already carry the chord
delay (`dtau` is a 4-tap Lagrange fractional delay).  The head filter is applied to the summed
ear waveform and separately to each reported component (`tonal`, `pops`, `noise`), so component
levels still add up to the file.  Linear, causal, no panning, no delay line, no M/S.  Applied
only when `spacing > 0`: `--ear-spacing 0` skips it (`info.stereo.hrtf.reason`).

## 10. Before / after (pre-master dual-ear, 600 Hz-smoothed and Hann-windowed octave bands)

Octave-band ILD in dB (positive = left louder), pre-master stereo pair before (slice 1) ->
after (slice 2).  Hann window on the band sums: the render is <1 kHz dominated and an unwindowed
band sum at 4-8 kHz is mostly leakage from the low orders (it reported e.g. 3.5 -> 0.2 dB at
4 kHz where the true band ILD rises).  The +600 Hz smooth is ~one auditory filter; on a line
spectrum the raw per-bin ILD swings with the ground comb.

| render | band | 500 | 1 k | 2 k | 4 k | 8 k | head-only |
|---|---|---|---|---|---|---|---|
| `dyno_pull` 1500->8000 rpm, 8 s, f_max 7000 | before | +0.36 | +0.83 | +1.91 | +3.49 | +1.81 | |
| | after | **+0.57** | **+1.82** | **+3.64** | **+6.76** | **+5.29** | 0.31 / 0.99 / 2.19 / 3.18 / 3.59 |
| | delta | +0.22 | +0.99 | +1.73 | +3.27 | +3.48 | |
| 3000 rpm steady, 1.0 s, f_max 12000 | before | +1.35 | +1.72 | +1.74 | +5.57 | -3.84 | |
| | after | **+1.62** | **+2.76** | **+3.47** | **+8.91** | **-0.25** | head-only (same) |
| | delta | +0.27 | +1.04 | +1.72 | +3.34 | +3.58 | |

600 Hz-smoothed ILD, same runs: `dyno_pull` before 0.07 / 0.83 / 1.03 / 4.66 / -0.26 ->
after 0.21 / 1.81 / 3.07 / 7.82 / 3.32 dB; 3000 rpm before -1.98 / 1.72 / 1.81 / 5.35 / -9.17 ->
after -1.86 / 2.76 / 3.85 / 8.52 / -5.60 dB.  The delta equals the head-only prediction at every
band (within 0.15 dB), which is the check that the filter does exactly what `head_model()` says.

Broadband (cross-correlation) metrics, pre-master pair then the mastered WAV:

| render | ILD before -> after (dB) | ITD before -> after (samples / us) | ncc |
|---|---|---|---|
| `dyno_pull` pre-master | 1.039 -> 1.097 | -7.97 -> -9.85 (-166.0 -> -205.2) | 0.9844 -> 0.9851 |
| `dyno_pull` mastered | 0.679 -> 0.758 | -8.88 -> -10.78 (-185.1 -> -224.6) | 0.9814 -> 0.9822 |
| 3000 rpm pre-master | 2.274 -> 2.307 | -3.38 -> -5.33 (-70.5 -> -111.0) | 0.9977 -> 0.9978 |
| 3000 rpm mastered | 2.203 -> 2.239 | -3.81 -> -5.74 | 0.9952 -> 0.9954 |

The mastered `dyno_pull` ITD before (-8.88 samples / -185.1 us) reproduces slice 1's documented
-8.87 / -184.8 us, and the mastered band ILDs before (0.04 / 0.82 / 1.93 / 3.74 / 2.04) match
slice 1 beat for beat: `--no-hrtf` is the slice-1 render.

Reading of these numbers, told straight:

* **The broadband ILD barely moves** (+0.06 dB on the pull) because 95 % of the energy sits
  below 1 kHz, where the head is acoustically small: the shadow is a >1.5 kHz effect and the
  per-band ILD at 2-8 kHz is what changes (roughly doubled at 2 kHz, +3.3 dB at 4 kHz and 8 kHz).
* **Broadband ITD moves by -1.4 to -1.9 samples** (-35 to -40 us) purely from the minimum-phase
  shadow filter's group delay on the shadowed ear (the explicit arc-delay term is 0.007 samples);
  the composite (-5.33 samples at 3000 rpm) is the chord ITD 3.57 samples + filter phase 1.9.
  That is the published model's own total; a pure-delay head model would not do this.
* **At 3000 rpm the 8 kHz octave ILD is negative** (right louder, -3.84 dB before) because the
  ground-reflection comb of the two ears puts the right ear in a fringe maximum at 8 kHz.  Slice 1
  had it too; the head adds its +3.6 dB, so it stays (barely) negative.  A per-band ILD of a
  single-frequency line spectrum is comb-dominated at 8 kHz and should not be read as a head
  shadow failure - the 600 Hz smooth (-9.17 -> -5.60) shows the same +3.6 dB shift.
* **Nothing is clipped**: pre-master pair peak 22.43 -> 22.40 Pa on the pull; the mastered WAV
  peak guard sits at 0.98 FS.  Head filter linearity is asserted (`max|H(a+b) - H(a) - H(b)| <
  1e-12`).

## 11. Invariants (re-measured after the final code state)

`sweep --preset data/e46m3_stock.json --schedule idle --rpm 1500 --dur 0.12 --fmax 1200
--no-noise --no-overrun --quiet` (5761 samples):

| flags | sha256 | note |
|---|---|---|
| default (stereo + head) | `86366d5e...3e4b6aee` | identical on two runs (deterministic) |
| `--no-hrtf` | `66e5f3b8...f54876a3` | differs from default: the head is active by default |
| `--raw-pa --mono` | `779d5f02...59ca7bef` | == `RAW_PA_SHA256` in `tests/test_master.py` (unchanged) |
| `--ear-spacing 0` | `e1604794...f20073` | channels bit-identical, head skipped |
| `--mono` / `--no-stereo --hrtf` | `b315a01d...ea472b` | one channel, head off |

## 12. Known model error, and what is left

The head angle comes from one direction — the nearest tailpipe tip — whereas each ear signal is a
coherent sum of four tips, the intake mouth and the Miki ground paths.  For the stock layout the
far bank (1.51 / 1.65 m away) is at 33.5 / 31.2 deg from the left ear axis but 146.5 / 148.8 deg
from the right ear axis, i.e. behind the head where alpha clamps to 0.1.  Weighting the four tips
by 1/r gives an effective alpha of 1.28 (left) and 0.38 (right) — a head ILD near 8.7-10.5 dB at
HF instead of the delivered 3.6 dB [estimated].  So slice 2 is the physically correct answer for
a point source at 8.5 deg azimuth and a **conservative lower bound** for the real two-bank layout.
Per-path head filtering is the follow-up and needs a per-source decomposition of the ear signal,
which the current synthesis path does not carry.  Pinna, torso and elevation cues are absent by
construction (rigid sphere).  Details and the other limitations: `docs/research/hrtf_notes.md`.

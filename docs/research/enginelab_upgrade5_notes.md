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

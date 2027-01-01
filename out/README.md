# Demo renders — BMW E46 M3 (S54B32) stock exhaust

Rendered from the recalibrated preset `data/e46m3_stock.json`
(sha256 `d2a269149e43187a...`, `sim.noise_k = 0.0075`) on the corrected
passive/reciprocal network, at the CLI's default `--spl-ref 132.0`
(0 dBFS = 132.0 dB SPL rms, the model's own 20 µPa scale).  48 kHz,
**2-channel dual-ear stereo, 16-bit PCM, mastered** (`--master --stereo` is the
default since Upgrade 5; `--raw-pa --mono` still renders the scientific mono
file byte-identically to the pre-Upgrade-5 code).

```
python3 tests/render_all.py     # re-render everything + rewrite out/manifest.json
python3 tests/check_audio.py    # verify format, levels, spectrum, hashes vs manifest
```

`tests/render_all.py` is deterministic (fixed args, fixed seed 7 in
`noise.flow_noise`, NumPy-only master chain); re-running it reproduces the same
bytes and sha256s.

| file | schedule | dur (s) | tonal dB SPL / dBA | broadband dB SPL | total dB SPL / dBA | rms / peak (dBFS) | bytes |
|---|---|---|---|---|---|---|---|
| `idle.wav` | idle 870 rpm, load 0 | 2.00 | 80.0 / 63.3 | -24.0 | 80.0 / 63.3 | -42.5 / -35.4 | 384048 |
| `dyno_pull.wav` | 3rd gear, 1500→8000 rpm, WOT (prescribed ramp) | 8.00 | 110.2 / 98.9 | 95.4 | 110.3 / 98.9 | -15.2 / -5.8 | 1536048 |
| `gears_2_3.wav` | 2nd gear pull 1500→8000, upshift, 3rd gear pull | 7.80 | 108.4 / 99.3 | 97.2 | 108.7 / 99.3 | -16.1 / -4.8 | 1497648 |
| `wot_rpm_steps.wav` | six 1 s WOT steps 2000…8000 rpm | 6.00 | 111.1 / 100.3 | 96.7 | 111.3 / 100.3 | -14.4 / -3.7 | 1152048 |
| `dynamic_pull.wav` | **dynamic** ω(t): idle → WOT pull → lift-off, 3rd | 6.80 | 109.2 / 97.3 | 93.6 | 109.3 / 97.3 | -16.0 / -4.4 | 1305644 |
| `dynamic_shifts.wav` | **dynamic** ω(t): 3rd pull → 3→4 upshift (80 ms cut) → 4th pull → 4→3 blip → 3rd pull → lift | 5.25 | 107.4 / 99.4 | 96.7 | 107.7 / 99.4 | -16.9 / -4.6 | 1008044 |

`tonal/total` are the model's unmastered levels (from the 0-D+network model);
`rms / peak` are the *written* mastered stereo file.  `out/manifest.json` also
carries the preset sha256, `sim.noise_k`, per-file `master` (chain constants,
`before`/`shelf`/`sat`/`comp`/`after` level blocks, `sat_fraction`, `GR`,
`loudness_gain_db`, `peak_limited`) and `stereo` (ear positions, ILD, ITD, ncc)
blocks, `reverb_wet`, sample rate, channels and sha256.  No file clips: the peak
guard never fired, the loudest sample is -3.69 dBFS (`wot_rpm_steps`).  These
renders use the current broadband shape: `q/(1+q²)^1.5` with a 4th-order ceiling
at 8 kHz (the old `(1+q²)^0.75` shelf put audible hiss/static above ~6 kHz at
high rpm).

## Mastering chain (default, `exhaustsim/master.py`)

`reverb (wet 0.12, 5-tap early-reflection outdoor IR) → low shelf (100 Hz,
+4 dB, slope 0.70) → capsule saturation (C1 tanh soft knee at 115 dB SPL,
asymptote 118 dB SPL) → 2:1 compressor (thr 112 dB SPL, attack 50 ms, release
120 ms, stereo-linked) → +8 dB make-up → 20 Hz one-pole DC blocker → linked peak trim (0.98 FS)`.
Stereo is two observer positions 0.18 m apart (left ear y = 0.81 m, right ear
y = 0.99 m at the stock mic), each rendered with the full exterior physics
(per-tip `r/c`, `1/r`, `ka`, Miki ground reflection), no panning.
Measured: `dyno_pull` -21.58 → -15.24 dBFS rms, peak -11.01 → -5.77 dBFS,
crest 10.57 → 9.47 dB, sat 1.4 % of samples, GR max/mean 2.62/0.46 dB,
ILD +0.69 dB (left louder), ITD -8.87 samples (-185 µs, left earlier),
ncc 0.982.  Constants, IR taps and the before/after table for all six files:
`docs/research/enginelab_upgrade5_notes.md`.

## What to listen for

- **`idle.wav`** — 870 rpm, throttle closed. A low, soft, pulsing burble: the
  the 87 Hz (n12) and 43.5 Hz (n6) firing-order harmonics dominate around
  63 dBA (n12 79.3 dB, n6 74.2 dB in the tonal model). Broadband flow noise is negligible here, so this is
  essentially the tonal model alone. Steady, no ramp; the master adds +9.5 dB net
  (8 dB make-up plus the shelf/reverb, no gain reduction, nothing above the knee) but it
  still sits 42 dB under full scale.
- **`dyno_pull.wav`** — one continuous 3rd-gear pull from 1500 to 8000 rpm in
  8 s. The pitch rises as orders sweep upward (firing order n6 at 75 Hz at
  1500 rpm → 400 Hz at 8000 rpm). The dB SPL level *jumps* from 1500 rpm
  (98.4) to 2000 rpm (104.2), dips ~2.5 dB through 3000–4000 rpm, then climbs
  to a peak at 6500–7000 rpm (106.2 / 106.1) before falling 2.9 dB towards
  8000 rpm — the A-weighted curve rises from 84 to 100.3 dBA (peak at 7000 rpm)
  and dips to 98.8 at 8000 rpm. Do not expect a monotonic linear ramp.  The
  master lifts the low end (shelf) and the overall level (make-up), and the
  compressor shaves 2.6 dB at the loudest peak.
- **`gears_2_3.wav`** — 0.5 s of closed-throttle lead-in, a 2nd gear pull
  1500→8000 rpm, a 0.3 s lift-off/upshift where the rpm drops from 8000 to
  ~5280 rpm at load 0, then a 3rd gear pull 5280→8000 rpm. Listen for the
  perceived "two climbs" and the overrun blip at the shift.
- **`wot_rpm_steps.wav`** — six detached 1 s full-throttle steps at 2000, 3000,
  4000, 6000, 7000, 8000 rpm, so you can compare operating points at constant
  load. Steady-state tonal levels (dB SPL): 104.2, 102.1, 101.7, 106.0, 106.1,
  103.3. Each step has a new pitch (n6 at 100/150/200/300/350/400 Hz) and a
  broadband flow-noise floor (its Strouhal peak moves up with flow; the broadband layer is ~14 dB under the tonal level at 6000 rpm WOT). The 6000 rpm step
  is the spectral reference: dominant peak 300 Hz = firing order n6.
- **`dynamic_pull.wav`** — the first *dynamic* (crank-speed) render, Upgrade 4
  slice 1: idle 1 s at 870 rpm, a 5 s WOT pull (3rd gear, 0-D gas torque map
  with the 0.125 kg·m² stock dual-mass flywheel, Chen-Flynn friction, dyno
  brake), then 0.8 s lift-off. The rpm is integrated, not prescribed: 870 →
  8005 (ripple overshoot) → 2839 rpm at the end; duration 6.8 s.
- **`dynamic_shifts.wav`** — dynamic shift transients: 3rd pull to 7504 rpm,
  3→4 upshift (80 ms ignition cut, rpm falls -9680 rpm/s to 6736, then a 120 ms
  clutch sync to 5527), 4th pull to 5593, 4→3 downshift rev-match blip to 7594
  rpm, 3rd pull to 7708, lift-off; 5.25 s. The rpm ramps at the shifts are the
  modeled ones (no prescribed schedule dipped there), and the overrun
  afterfire/crackle follows the throttle cut.
  Both are produced by `python3 -m exhaustsim sweep --schedule dynamic
  --schedule-json out/dynamic_shifts.json`; `tests/dynamic_summary.py` prints
  the event table and writes `out/dynamic_summary.csv` (10 ms blocks with the
  ripple min/max envelope). `docs/research/enginelab_upgrade4_notes.md` has
  the equations, constants and the idle-ripple numbers (47.8 rpm p-p per
  firing interval at 870 rpm, no lope with the stock flywheel).

## Check status (`tests/check_audio.py`)

115 assertions, **114 passed / 1 failed** (before Upgrade 5: 77 passed /
2 failed).  They cover: 48 kHz / stereo (or mono for `--mono` renders) /
non-empty, peak ≤ 0.98 and not silent, no DC offset, the written file's
rms/spl against `master.after.rms_dbfs` within 0.5 dB and the raw model level
against `tonal+noise` within 2 dB, the 6000 rpm spectral peak on the 50 Hz comb
(measured 300.00 Hz), the dominant order on n3/n6 through the pull, the
`master` and `stereo` manifest blocks (chain constants, ILD/ITD finite, ncc
> 0.5), manifest sha256/size, and the low-rpm loudness rise of the dyno pull.

- **Fixed since the last run:** the preset sha256 FAIL was a stale manifest
  (preset edited in Upgrade 2); the manifest is regenerated from the current
  preset (`d2a26914...`) and now matches.
- **Still failing (pre-existing):** the 100 ms-block A-weighted RMS rise of
  the dyno pull from 1500–2000 to 4000–4300 rpm must be ≥ 4 dB; it measures
  **2.82 dBA** on the mastered file (unweighted -8.50 dB).  The unmastered
  model gives 2.13 dBA; the chain goes 2.13 → 0.80 (shelf) → 1.05 (sat) →
  3.21 (compressor) → 2.98 (IR) → 2.82 dBA, i.e. mastering raises it slightly,
  it does not cause it.  The cause is the engine model's ±2 dB mid-pull tonal
  ripple (the gate's own diagnostic), not the render path.  (An older
  calibration measured 6.5 dBA here; the metric has drifted with the
  recalibrations.)
- DC: `idle.wav` has a mean of ~1.5e-5 FS, just above 0.1 % of its tiny peak;
  the check therefore uses `max(0.1 % of peak, 1 LSB)`. All WOT files pass the
  plain 0.1 %-of-peak bound.

## Caveats

The absolute dB scale is the model's own 20 µPa scale (`--spl-ref 132.0`), not
a fitted constant; it is anchored against the one traceable datum — BMW's
declared 93 dB(A) stationary test (0.5 m / 45° / 5925 rpm, no load). The model
reads 88.4 dBA at the design mic (Δ −1.6 vs the 90.0 dBA half-space equivalent)
and 89.5 dBA at the anchor's own mic (Δ −3.5 vs 93.0); see `docs/validation.md`.
8000 rpm WOT is +3.8 dBA above the 85–95 dBA acceptance window. Broadband flow
noise is an empirical estimate (`docs/` and `exhaustsim/noise.py`).
The stereo image is two free-field mics 0.18 m apart (no HRTF, no head shadow,
see `docs/research/enginelab_upgrade5_notes.md` §7), so the ILD is small
(0.1–0.9 dB) and the ITD is the geometric path difference only.

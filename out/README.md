# Demo renders — BMW E46 M3 (S54B32) stock exhaust

Rendered from the recalibrated preset `data/e46m3_stock.json`
(sha256 `fed6739a59547283...`, `sim.noise_k = 0.0045`) on the corrected
passive/reciprocal network, with the CLI at its default `--spl-ref 132.0`
(0 dBFS = 132.0 dB SPL rms, the model's own 20 µPa scale). 48 kHz, mono,
16-bit PCM.

```
python3 tests/render_all.py     # re-render everything + rewrite out/manifest.json
python3 tests/check_audio.py    # verify format, levels, spectrum, hashes vs manifest
```

`tests/render_all.py` is deterministic (fixed args, fixed seed 7 in
`noise.flow_noise`); re-running it reproduces the same bytes and sha256s.

| file | schedule | dur (s) | tonal dB SPL / dBA | broadband dB SPL | total dB SPL / dBA | peak (dBFS) | bytes |
|---|---|---|---|---|---|---|---|
| `idle.wav` | idle 870 rpm, load 0 | 2.00 | 87.7 / 68.8 | -72.9 | 87.7 / 68.8 | -36.6 | 192046 |
| `dyno_pull.wav` | 3rd gear, 1500→8000 rpm, WOT (prescribed ramp) | 8.00 | 110.4 / 99.3 | 93.6 | 110.5 / 99.4 | -11.7 | 768046 |
| `gears_2_3.wav` | 2nd gear pull 1500→8000, upshift, 3rd gear pull | 7.80 | 108.7 / 99.6 | 95.2 | 108.9 / 99.8 | -11.8 | 748846 |
| `wot_rpm_steps.wav` | six 1 s WOT steps 2000…8000 rpm | 6.00 | 111.9 / 100.9 | 94.5 | 112.0 / 101.0 | -11.9 | 576046 |
| `dynamic_pull.wav` | **dynamic** ω(t): idle → WOT pull → lift-off, 3rd | 6.80 | 109.2 / 97.4 | 93.6 | 109.4 / 97.7 | -11.7 | 652844 |
| `dynamic_shifts.wav` | **dynamic** ω(t): 3rd pull → 3→4 upshift (80 ms cut) → 4th pull → 4→3 blip → 3rd pull → lift | 5.25 | 107.6 / 99.6 | 96.7 | 107.9 / 99.9 | -11.6 | 504044 |

`spl_ref_db` is recorded per file in `out/manifest.json`; `out/manifest.json`
also carries the preset sha256, the `sim.noise_k` used for each render, the
per-file schedule, peak, file size, sample rate, channels and sha256.
No file clips (all peaks below -15 dBFS). These renders use the current broadband
shape: `q/(1+q²)^1.5` with a 4th-order ceiling at 8 kHz (the old `(1+q²)^0.75`
shelf put audible hiss/static above ~6 kHz at high rpm).

## What to listen for

- **`idle.wav`** — 870 rpm, throttle closed. A low, soft, pulsing burble: the
  the 87 Hz (n12) and 43.5 Hz (n6) firing-order harmonics dominate around
  62 dBA (n12 79.3 dB, n6 74.2 dB in the tonal model). Broadband flow noise is negligible here (-75 dB), so this is
  essentially the tonal model alone. Steady, no ramp.
- **`dyno_pull.wav`** — one continuous 3rd-gear pull from 1500 to 8000 rpm in
  8 s. The pitch rises as orders sweep upward (firing order n6 at 75 Hz at
  1500 rpm → 400 Hz at 8000 rpm). The dB SPL level *jumps* from 1500 rpm
  (98.4) to 2000 rpm (104.2), dips ~2.5 dB through 3000–4000 rpm, then climbs
  to a peak at 6500–7000 rpm (106.2 / 106.1) before falling 2.9 dB towards
  8000 rpm — the A-weighted curve rises from 84 to 100.3 dBA (peak at 7000 rpm)
  and dips to 98.8 at 8000 rpm. Do not expect a monotonic linear ramp.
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

55 assertions cover: 48 kHz / mono / non-empty, peak ≤ 0.98 and not silent,
no DC offset, RMS→SPL agreement with the manifest within 2 dB, the 6000 rpm
spectral peak on the 50 Hz comb (measured 300.00 Hz), the dominant order on
n3/n6 through the pull, the low-rpm loudness rise of the dyno pull (the 100 ms
block RMS rises ≥ 4 dB from 1500–2000 to 4000–4300 rpm, measured **A-weighted**:
6.5 dBA — the unweighted total is flat there, 0.4 dB, now that the sourced
tee geometry removes the 100–150 Hz n3 peak; a raw Pearson r is diagnostic
only), manifest sha256/size.

- DC: `idle.wav` has a mean of 1.5e-5 FS (−96 dBFS, 0.15 LSB of 16-bit), just
  above 0.1 % of its tiny peak; the check therefore uses `max(0.1 % of peak,
  1 LSB)`. All WOT files pass the plain 0.1 %-of-peak bound.

## Caveats

The absolute dB scale is the model's own 20 µPa scale (`--spl-ref 132.0`), not
a fitted constant; it is anchored against the one traceable datum — BMW's
declared 93 dB(A) stationary test (0.5 m / 45° / 5925 rpm, no load). The model
reads 88.4 dBA at the design mic (Δ −1.6 vs the 90.0 dBA half-space equivalent)
and 89.5 dBA at the anchor's own mic (Δ −3.5 vs 93.0); see `docs/validation.md`.
8000 rpm WOT is +3.8 dBA above the 85–95 dBA acceptance window. Broadband flow
noise is an empirical estimate (`docs/` and `exhaustsim/noise.py`).

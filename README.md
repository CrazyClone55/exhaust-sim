# exhaust-sim

A 1-D plane-wave acoustic simulator for a car exhaust system, with the BMW E46 M3
(S54B32, 3.2 L inline-six) as the reference vehicle. It takes a JSON description of the
exhaust geometry, solves the duct network in the frequency domain at each engine operating
point, builds the cylinder blowdown pulse from an ODE, and renders the result to a WAV
file together with order spectra and level tables. Since branch 3 the far field is a tailpipe
above a ground plane: the mic pressure is the coherent sum of a direct and a ground-reflected
path over a porous or rigid surface, shaped by an unflanged-pipe directivity pattern, plus a
second, coherent intake-tract source (airbox plus runner) driven by the same firing-order
ladder. A self-contained browser version of the same solver is built from
`web/studio_template.html`.

The absolute dB scale is the model's own 20 µPa free-field scale: `--spl-ref` defaults to
**132.0 dB**, so printed levels and WAV levels are the same numbers and there is no
calibration offset (the earlier −8.5 dB / `--spl-ref 123.5` calibration is withdrawn). The
scale is anchored on one declared measurement, BMW's 93.0 dB(A) stationary **no-load**
figure at 0.5 m / 45° / 5925 rpm: at that condition the model gives 91.5 dBA at the preset
mic (1.5 dB above the 90.0 dBA 1 m half-space equivalent, i.e. the old 1.6 dB shortfall was
mostly the missing ground image) and ≈92.5 dBA at the anchor's own 0.5 m mic (+3 dB for the
ground term on the old 89.5 free-field figure, against 93.0). Uncertainty on any predicted level
is **±6 dB**, and the 6000 rpm WOT number (102.2 dBA at 1 m, load 1.0) has no public measurement
to check against.
See `docs/validation.md` for what the numbers do and do not mean, and "Known limitations"
below before quoting any number.

The solver was rebuilt around a fixed admittance sign error that had made the network
non-passive and produced the old "zero load louder than full load" anomaly; all numbers
here are post-fix, and the stock preset was re-fitted afterwards (`docs/recalibration.md`).

## Requirements

Python 3.9+ with numpy, scipy and soundfile (`pip install numpy scipy soundfile`). There is
no `pyproject.toml` or `setup.py`; run everything from the repository root as
`python3 -m exhaustsim ...`. Developed and tested with Python 3.12.16, numpy 2.5.5,
scipy 1.18.1, soundfile 0.14.0. The web build and the parity test also need Node.js on PATH
(v20.19.2 verified); no npm packages are required.

Optional: PyTorch 2.x (`pip install torch`) enables the CUDA batched solver. Without it, or
on a CPU-only machine, the solver falls back to NumPy automatically; both paths produce the
same numbers (see `tests/test_batch_parity.py`).

## Quickstart

List the bundled presets:

```
$ python3 -m exhaustsim presets
audi_s4_3.0t_supercharged_stock.json Audi S4 B8 (3.0 TFSI EA837, 2010-2016 US) - stock, research-backed
e46m3_cat_back.json          BMW E46 M3 (S54B32) - cat-back (2x60 mm pipes, transverse rear muffler, no resonator)
e46m3_muffler_delete.json    BMW E46 M3 (S54B32) - muffler delete (straight dual 60 mm pipes to the tips)
e46m3_resonator_delete.json  BMW E46 M3 (S54B32) - resonator delete (intermediate silencer -> straight 57 mm pipe)
e46m3_sport.json             BMW E46 M3 (S54B32) - sport system, Supersprint/Eisenmann style (63.5 mm, 83 mm tips)
e46m3_stock.json             BMW E46 M3 (S54B32) - US-spec stock, research-backed
e46m3_straight_through_race.json BMW E46 M3 (S54B32) - straight-through race (2x63.5 mm, no cats, small absorptive silencer)
nissan_vq35de_350z_stock.json Nissan 350Z (VQ35DE 3.5 V6, 287 hp) - 2003 stock, research-backed
```

Order spectrum at 6000 rpm, full load, 1 m behind the tips:

```
$ python3 -m exhaustsim analyze --rpm 6000 --load 1.0 --top 5
{
  "rpm": 6000.0, "load": 1.0, "orders_considered": 140,
  "spl_db": 109.4, "dba": 102.2,
  "top_orders": [
    { "order": 6, "hz": 300.0, "db_peak": 112.3 },
    { "order": 3, "hz": 150.0, "db_peak": 97.1 },
    { "order": 12, "hz": 600.0, "db_peak": 76.1 },
    { "order": 9, "hz": 450.0, "db_peak": 76.0 },
    { "order": 24, "hz": 1200.0, "db_peak": 70.6 } ],
  "noise_spl_db": 95.0, "noise_dba": 83.8, "noise_f_pk_hz": 197.1,
  "total_spl_db": 109.6, "total_dba": 102.3,
  "level_summary": "level @ mic: tonal 109.4 dB SPL / 102.2 dBA + broadband 95.0 dB SPL / 83.8 dBA = total 109.6 dB SPL / 102.3 dBA",
  "octave_bands_db": [ { "f": 63, "db": -198.8 }, { "f": 125, "db": 94.0 }, { "f": 250, "db": 109.3 }, ... ]
}
```
(trimmed; the full JSON also carries every octave band)

(order 6 at 300 Hz is the 3rd engine order, the inline-six firing frequency; order 3 at
150 Hz is the 1.5th order, left after the H pipe only partly cancels the two banks.)

Render a one-second idle clip with a CSV of per-frame levels:

```
$ python3 -m exhaustsim sweep --schedule idle --dur 1 --out /tmp/readme_idle.wav \
      --csv /tmp/readme_idle.csv --fmax 4000 --frame-dt 0.05
sweeping 1 segment(s), preset=BMW E46 M3 (S54B32) - US-spec stock, research-backed
{
  "tonal_spl_db": 83.4, "tonal_dba": 65.2,
  "noise_spl_db": -73.4, "noise_dba": -87.2,
  "spl_db": 83.4, "dba": 65.2, "total_spl_db": 83.4, "total_dba": 65.2,
  "level_summary": "level @ mic: tonal 83.4 dB SPL / 65.2 dBA + broadband -73.4 dB SPL / -87.2 dBA = total 83.4 dB SPL / 65.2 dBA",
  "path": "/tmp/readme_idle.wav", "peak_dbfs": -42.0, "spl_ref_db": 132.0, "clipped": false,
  "csv": {"path": "/tmp/readme_idle.csv", "rows": 21},
  "duration_s": 1.0000208333333334, "elapsed_s": 2.3,
  "schedule": [ {"dur": 1.0, "rpm": 870.0, "load": 0.0} ]
}
```
(The `sweep` JSON also carries `solver` and, with `--noise`, `noise_rms_pa`; the default
`--overrun` adds an `overrun` object — `pops`, `windows`, and `pop_spl_db`/`pop_peak_pa`
when any pop was rendered — which is `{"pops": 0, "windows": []}` on this idle schedule.
`--no-overrun` omits the object entirely.)

A full dyno pull now takes seconds, not minutes. Measured on the development machine (CPU
only, no GPU): a 5 s pull 1500→8000 rpm at 1.0 load (`--frame-dt 0.02`, `--fmax 7000`,
251 frames) took 5.1 s end-to-end with the batched solver, against 40.6 s for the legacy
per-frame loop (`EXHAUSTSIM_BATCH=0`). Sources and network solves are vectorised across all
unique operating points, and each frame's pressure amplitudes come from one batched dense
complex solve; the frame cache still makes constant-rpm segments nearly free and `--fmax`
scales the harmonic count directly. On a CUDA machine (`--backend auto` with torch installed)
the same tensor code runs on the GPU; that path is numerically identical (pinned by
`tests/test_batch_parity.py`) but has not been timed on GPU hardware here.

Compare two presets:

```
$ python3 -m exhaustsim compare data/e46m3_stock.json data/e46m3_cat_back.json \
      --loads 0,1 --rpm-step 2000
```

writes `out/compare.csv` and prints a table with an idle row, a full-load rpm grid and a
load sweep at `--load-rpms`; the `d_*` columns are B − A (see the header line the command
prints, which also defines the grid and `sum_U2`).

## Command line

All subcommands accept `--preset PATH` (default `data/e46m3_stock.json`) and `--fmax HZ`
(the highest harmonic included; default 7000, except `scan`, which defaults to 3000 so the
grid stays fast).

`python3 -m exhaustsim sweep` — render a schedule to a WAV and print a JSON summary.

| Flag | Default | Meaning |
|---|---|---|
| `--schedule` | `dyno` | `idle`, `dyno`, `gears`, `json` or `dynamic` (crank-speed integration, see below) |
| `--rpm R [R ...]` | idle: 870; dyno: 1500 8000; gears: 1500 <redline> | one value = fixed rpm (idle), two = start and top rpm |
| `--dur` | 5.0 | seconds per segment |
| `--load` | 1.0, or 0.0 for `idle` | throttle 0..1 |
| `--gear` | 3 | gear label for `dyno`, echoed in the schedule and CSV |
| `--gears` | `2,3` | comma list for `--schedule gears` |
| `--segments` | `[]` | JSON list of segments for `--schedule json`: `{"dur":s,"rpm":r|[r0,r1],"load":l|[l0,l1],"gear":int}` |
| `--dyno-pull` | off | `dynamic`: one throttle pull `--rpm[0] -> --rpm[1]` for `--dur` s (otherwise idle -> pull -> lift-off) |
| `--events` | none | `dynamic`: JSON event list `{"type":"idle|hold|pull|lift|upshift|downshift","dur":s,...}` (see `docs/physics.md` §Crank dynamics) |
| `--cut-ms` / `--sync-ms` | 80 / 120 | `dynamic`: upshift ignition-cut length and clutch speed-sync ramp [ms] |
| `--flywheel` | preset | `dynamic`: `stock` (dual-mass) or `light` (5.3 kg single-mass) crank inertia |
| `--j-scale` | 1.0 | `dynamic`: scale the crank inertia (sensitivity) |
| `--dyn-fast RPM ...` | full grid | `dynamic`: coarse 0-D torque-map rpm grid (e.g. `870 2000 4000 6000 8000`, 2 loads -> ~3x faster) |
| `--schedule-json FILE` | none | `dynamic`: also write the emitted 20 ms frame schedule (`t/rpm/load/gear`, event table, `fine` 0.5 ms rpm trace) — load it in the studio |
| `--fs` | 48000 | output sample rate |
| `--frame-dt` | 0.02 | seconds per solver frame |
| `--fmax` | 7000 | highest harmonic |
| `--out` | `out/sweep.wav` | WAV path (16-bit PCM; 2-channel mastered stereo by default, 1-channel with `--mono`/`--raw-pa`) |
| `--master` / `--no-master` | on | psychoacoustic master chain: early-reflection reverb, 100 Hz +4 dB low shelf, soft-knee capsule saturation at 115 dB SPL, 2:1 50 ms compressor, +8 dB make-up, 20 Hz one-pole DC blocker, 0.98 FS peak trim (`exhaustsim/master.py`, NumPy only).  Off unless `--raw-pa` or `--mono` is given |
| `--stereo` / `--no-stereo` | on | true dual-ear observer: two mic positions 0.18 m apart, each with its own per-tip `r/c`, `1/r`, `ka` and Miki ground reflection — no panning.  Off unless `--raw-pa` or `--mono` |
| `--reverb-wet` | 0.12 (`sim.reverb_wet`) | dry/wet mix of the documented 5-tap outdoor early-reflection IR (0 bypasses exactly) |
| `--ear-spacing` | 0.18 | metres between the two ear positions (0 collapses them: identical channels) |
| `--hrtf` / `--no-hrtf` | on with stereo | Brown & Duda rigid-sphere head shadow + Woodworth arrival time per ear (`docs/research/hrtf_notes.md`); `--no-hrtf` = slice-1 stereo render |
| `--intake-noise` / `--no-intake-noise` | off (`sim.intake_noise.on`) | add the induction (airbox/runner) broadband noise path (`exhaustsim/intake_noise.py`, `docs/research/intake_noise_notes.md`) |
| `--raw-pa --mono` | off | scientific path: raw pressure in Pa, mono, no mastering, no reverb — byte-identical to the pre-Upgrade-5 output, feeds the parity/spectral gates |
| `--csv FILE` | none | per-frame rows: time, rpm, load, gear, SPL, dBA, dominant orders |
| `--spl-ref` | 132.0 | dB SPL that maps to 0 dBFS (the model's own 20 µPa scale, no offset) |
| `--noise` / `--no-noise` | on | add the broadband flow-noise model |
| `--overrun` / `--no-overrun` | on | add the overrun afterfire pop model (rapid lift-off above 3500 rpm; see "Stochastic source" below) |
| `--backend` | auto | batched solver backend: `auto` (torch+CUDA if available, else numpy), `numpy`, `torch`; env `EXHAUSTSIM_BACKEND` sets the same default. `EXHAUSTSIM_BATCH=0` forces the legacy per-frame loop |
| `--solver` | `linear` | wave solver: `linear` (frequency-domain 2-port network) or `td` (nonlinear 1-D Euler finite-volume solver, Branch 4; see below). `sweep` and `analyze` only |
| `--td-dx` | 0.06 | TD grid spacing in the ducts (m) |
| `--td-dx-dia` | 0.012 | TD cell length for collapsed `R_ac` diaphragms (m) |
| `--td-cfl` | 0.45 | TD CFL number |
| `--td-n-per` | 64 | TD samples per 720° cycle used for harmonic extraction |
| `--td-cycles` | 8 | TD cycles advanced per operating point (clamped up to `--td-min-cycles`) |
| `--td-min-cycles` | 3 | TD minimum cycles per operating point |
| `--td-tol` | 1e-3 | TD per-order cycle-to-cycle convergence tolerance (reported as `dA_max`; the run stops after `--td-cycles` regardless, `converged` flags whether it met the tolerance) |
| `--viz-mp4 PATH` | none | render the fluid-dynamics animation (3-panel Matplotlib: pipe schematic by T + pressure pulses, space-time x-t diagram, scrolling mic waveform + rpm/load/dBA telemetry) and mux it with the rendered WAV into an H.264/yuv420p MP4. `--solver td`, `sweep` only; see "Fluid-dynamics visualization" below |
| `--viz-cache PATH` | none | also save the per-frame `p`, `T`, `u` fields and the static cell map to an `.npz` (re-render later with `--viz-from-cache`) |
| `--viz-from-cache PATH` | none | re-render the MP4 from a `--viz-cache` `.npz`; no solver run, no WAV |
| `--viz-fps` | 60 | frames per second of the animation and of the TD state recording |
| `--viz-fields` | `p,T,u` | comma list of fields to record/render |
| `--viz-size` | 1280x720 | output video size in pixels |

`--schedule dynamic` (Upgrade 4 slice 1) does not prescribe rpm — it integrates the crank
`J dω/dt = Σ_b T_gas(φ; rpm, load) − T_fric(rpm) − T_load` from the 0-D cylinder's cycle
torque map (J = 0.125 kg·m² stock DMF, Chen-Flynn friction, dyno brake or vehicle road load)
and emits the same 20 ms frame schedule the other kinds produce, so the studio renders it
unchanged.  `python3 -m exhaustsim sweep --schedule dynamic --dur 5 --out out/dynamic_pull.wav
--schedule-json out/dynamic_pull.json` is an idle -> WOT pull -> lift-off; add
`--events '[{"type":"hold","dur":0.4,"rpm":3000,"load":1,"gear":3},{"type":"pull","dur":1.6,
"rpm_to":7500},{"type":"upshift","gear":4},{"type":"downshift","gear":3,"blip":1.0}]'` for
shift transients.  Details, constants and ripple numbers:
`docs/research/enginelab_upgrade4_notes.md`; renders `out/dynamic_pull.wav`,
`out/dynamic_shifts.wav`.

`python3 -m exhaustsim analyze [--rpm 6000] [--load 1.0] [--top 10] [--mic-dist M]
[--mic-offset M]` — order spectrum, octave-band energies and total SPL/dBA at one
operating point (plus the broadband `noise_*` and power-summed `total_*` fields and a
one-line `level_summary`); the mic overrides do not modify the preset file.

`python3 -m exhaustsim orders [--rpm 6000] [--load 1.0] [--nmax 20]` — harmonic table with
a "third-octave-ish" band-energy table (bands are populated only where harmonics fall).

`python3 -m exhaustsim compare A.json B.json [--out out/compare.csv] [--fmax 7000]
[--rpm-min 1000] [--rpm-max 8000] [--rpm-step 500] [--loads 0,0.25,0.5,0.75,1]
[--load-rpms 3000,6000,8000] [--idle-rpm R]` — level difference per operating point.

`python3 -m exhaustsim scan [--rpms 1000,3000,6000,8000] [--loads 0,0.25,0.5,0.75,1]
[--out FILE]` — rpm × load grid with level and dominant order.

`python3 -m exhaustsim presets` — list `data/*.json` with their names.

Schedules built by the command line: `idle` is a constant-rpm, `--load` (default 0)
segment; `dyno` is one linear ramp from `rpm[0]` to `rpm[1]` at `--load`; `gears` is a
lead-in at 1500 rpm, then a pull to the top rpm in each listed gear with a 0.30 s overrun
shift to the next gear at the ratio-derived rpm (`sched_gears` in `__main__.py`).

## Presets

`data/*.json` all describe the same car with different rear sections. Values are
millimetres, kg, K, bar, rpm. Every preset has the same top-level layout:
`name`, `provenance`, `engine`, `exhaust`, `sim`, `gearbox`, and (except stock) `_notes`,
`_provenance`.

| File | Rear section modelled | Muffler | Stages |
|---|---|---|---|
| `e46m3_stock.json` | US stock: header cats, 57 mm mid pipe, resonator (bore 57 mm), transverse silencer | 1200 × 200 × 175 mm, 57 in / 60 out | absorber 0.5 / absorber 0.5 (`loss_a` 4.8, `loss_p` 1.2) |
| `e46m3_cat_back.json` | stock US headers and cats kept, 2 × 60 mm cat-back, no resonator | 1200 × 200 × 175 mm, 57 in / 60 out | absorber 1.0 (`loss_a` 3.2, `loss_p` 1.2) |
| `e46m3_resonator_delete.json` | resonator replaced by straight 57 mm pipe | 1200 × 200 × 175 mm, 57 in / 60 out | stock (absorber 0.5 / 0.5, `loss_a` 4.8) |
| `e46m3_muffler_delete.json` | straight dual 60 mm pipes to the tips | `enabled: false` | present in JSON, ignored |
| `e46m3_sport.json` | Supersprint/Eisenmann style 63.5 mm system, H-pipe 60.5 mm | 1200 × 210 × 180 mm, 60.5 in / 63.5 out | absorber 1.0 (`loss_a` 3.0, `loss_p` 1.2) |
| `e46m3_straight_through_race.json` | 2 × 63.5 mm, no cats, small absorptive can | 600 × 180 × 130 mm, 60.5 in / 63.5 out | absorber 1.0 (`loss_a` 4.0, `loss_p` 1.2) |

**All eight presets share the same recalibrated `sim` block** (mic 1.0 m behind the tips,
0.9 m lateral, 0.35 m high; `T_wall_frac` 0.85; `noise_k` 0.0075; and the three branch-3 blocks
`ground` on / Miki / σ 2·10⁷ / 0 mm, `directivity` on / `unflanged`, `intake` on / `gain_db`
−12.0 — see "Exterior acoustics and intake" below). The six E46 M3 files also share the same
engine and gearbox blocks; only `exhaust` (and the `name` / `_notes` / `_provenance` strings)
differs among them. At 6000 rpm WOT (`python3 tests/check_presets.py --fmax 4000`, tonal 1 m RMS)
they read: stock 109.4 / 102.2 dB SPL / dBA, muffler delete 122.2 / 115.1 (+12.8 / +12.9),
cat-back 116.3 / 109.3 (+6.9 / +7.1), resonator delete 111.5 / 104.4 (+2.1 / +2.2), sport
114.7 / 107.6 (+5.3 / +5.4), straight-through race 124.1 / 116.9 (+14.7 / +14.7). These are
~3 dB above the free-field numbers of `docs/recalibration.md` because the preset ground adds the
coherent half-space term; the *differences* between rear sections are unchanged. Each aftermarket
muffler is one packed absorber path whose `loss_a` is fitted so the row matches
`docs/recalibration.md`; those are model parameters, not measurements.

### Stochastic source and overrun knobs (`sim` block)

Every preset also carries the stochastic-source and afterfire knobs, with the same values
in all eight files (code defaults in brackets — `noise_pulse_mod` and `overrun_pops` are on
by default, while the jitter half-widths default to 0 in code, i.e. a deterministic
steady-cycle render when `params` is omitted):

| Knob | Preset value | Meaning |
|---|---|---|
| `noise_pulse_mod` | `true` [true] | modulate the broadband amplitude with the instantaneous blowdown mass flow |
| `noise_pulse_exp` | `1.0` [1.0] | exponent on the normalised flow waveform: 1 = amplitude ∝ ṁ, 2 = amplitude ∝ ṁ² (Lighthill free-jet option) |
| `cycle_jitter_amp` | `0.03` [0.0] | per-720° cycle Gaussian half-width of the blowdown peak pressure (±3 %, σ = half/3) |
| `cycle_jitter_deg` | `0.5` [0.0] | per-cycle Gaussian half-width of exhaust-valve-opening timing shift, crank degrees |
| `cycle_jitter_seed` | `7` | RNG seed, so the jitter is reproducible |
| `overrun_pops` | `true` [true] | enable the overrun afterfire pop model (`--no-overrun` skips it from the CLI) |
| `overrun_thresh` | `-1.5` [-1.5] | d(load)/dt trigger, 1/s |
| `overrun_min_rpm` | `3500` [3500] | rpm above which the trigger can fire |
| `overrun_load_max` | `0.15` [0.15] | a window stays open while load stays at or below this |
| `overrun_max_dur` | `1.5` [1.5] | cap on one overrun window, s |
| `overrun_pop_rate` | `14` [14] | Poisson pop rate inside a window, 1/s |
| `overrun_pop_gain_db` | `12` [12] | median pop peak relative to the local tonal RMS, dB |
| `overrun_pop_spread_db` | `5` [5] | lognormal σ of the pop strength, dB |
| `overrun_pop_fmax` | `6000` [6000] | pop bandwidth ceiling, Hz (capped by the sweep `f_max`) |
| `overrun_seed` | `7` [7] | RNG seed, so the pops are reproducible |

The physics is in "Stochastic source: cycle jitter, pulse-modulated noise, overrun pops"
below; provenance rows are in `docs/provenance.md` §3.

### Other engines

| File | Engine | Geometry sources | 6000 rpm WOT (tonal / broadband / total, dBA) |
|---|---|---|---|
| `nissan_vq35de_350z_stock.json` | Nissan VQ35DE 3.5 V6, 2003–2006 350Z, 287 hp: 95.5 × 81.4 mm, 10.3:1, 750 rpm idle, 6600 rpm redline, firing order 1-2-3-4-5-6, banks [1,3,5] / [2,4,6], FS6R31A 6MT (ratios 3.794 … 0.794, final 3.538) | `research/vq35de_350z.md` — stock Y-pipe/dual-inlet transverse muffler dimensions and bore sizes tagged `[spec]` / `[measured]` / `[estimate]` with URLs | 103.3 / 87.8 / 103.4 |
| `audi_s4_3.0t_supercharged_stock.json` | Audi B8 S4 3.0 TFSI EA837 supercharged V6, 2010–2016, 333 PS: 84.5 × 89.0 mm, 10.3:1, 700 rpm idle, 7000 rpm redline, firing order 1-4-3-6-2-5, banks [1,2,3] / [4,5,6], 6 MT (ratios 3.667 … 0.778, final 3.682) | `research/ea837_s4.md` (SSP 437, Audi UK tech data, 034Motorsport cam card) | 98.6 / 94.0 / 99.9 |

Both engine files carry their own `engine` and `gearbox` blocks and the same shared `sim`
block. The S4 has **no compressor stage in the model**: its 0.8 bar boost is folded into the
trapped-mass `ve_curve` (peak VE 1.51 at 4000–4500 rpm), which reproduces the published
440 Nm / 245 kW curve on the S54 calibration constant. See the `note` strings inside each
JSON. `sim.noise_k` is still the E46-fitted value (0.0075, refitted upward from 0.0045 for the
ground term — see "Known limitations") and the broadband law is not scaled per engine: at
6000 rpm WOT the broadband lands 15.5 dB under the tonal for the 350Z, 12.2 dB for the E46 and
4.6 dB for the S4, all dBA (see "Known limitations").

Where each number comes from, and which of them are assumptions, is in
`docs/provenance.md`; the five aftermarket files carry a per-component `_provenance`
dictionary and a `_notes` string, and a `_delta_6000_wot` block holding the expectation that
`tests/check_presets.py` verifies.

## Repository layout

```
exhaustsim/
  physics.py    gas constants, Sutherland viscosity, Kirchhoff attenuation,
                radiation impedance, A-weighting, SPL helpers
  network.py    Edge, AcousticNetwork, segment transfer matrix, nodal admittance
                assembly, monopole far-field factor (scalar reference path)
  batched.py    vectorised (frames x harmonics x nodes) assembly + solve, topology
                grouping; numpy or torch via an ops shim
  backend.py    backend selection: torch+CUDA if available else numpy, EXHAUSTSIM_BACKEND
  source.py     cylinder volume vs crank angle, blowdown ODE, Fourier bank source
                (scalar and batched-over-operating-points variants), per-cycle
                Gaussian cycle_jitter (blowdown pressure + EVO timing)
  geometry.py   preset -> acoustic network for the sym and anti modes, junction
                losses, cooling profile, tail/mic geometry
  sweep.py      engine dict -> EngineParams, schedule -> FrameData, additive synthesis
                (with the per-cycle jitter applied when params is given)
  noise.py      broadband jet noise: Lighthill scaling + Strouhal shaping,
                pulse-synchronous amplitude modulation (pulse_modulation)
  overrun.py    overrun afterfire pops: lift-off detection, Poisson events,
                header-node impulses through the sym/anti network
  exterior.py   ground reflection + directivity: Miki / Delany-Bazley porous
                impedance, spherical-wave ground factor Q, unflanged/directivity
                pattern, per-tail far-field factor, comb_report
  intake.py     intake tract as a second (5-node) network: airbox Helmholtz,
                runner quarter-wave, throttle resistance, mean-flow duct loss,
                mic transfer and harmonic ladder
  td.py         nonlinear quasi-1-D Euler FV solver (Branch 4): MUSCL/minmod +
                HLLC + SSP-RK2, variable-area grid, 0-D junctions, valve inflow,
                radiating tail, cycle harvest + harmonic extraction
  td_torch.py   PyTorch mirror of td.rhs/step/dt_cfl/advance (device-agnostic,
                optional; numpy parity 1e-14..1e-20, guarded import)
  audio.py      WAV export with fixed SPL->dBFS map, SPL/dBA, order tables
  report.py     compare/orders/scan commands and CSV writers
  __main__.py   argparse CLI: sweep, analyze, presets, compare, orders, scan
data/           8 presets (6 E46 M3 + 350Z + S4)   research/  source notes with the URLs
web/            studio_template.html, build.py, studio.html, ref.py/ref.json
tests/          parity test, invariant tests, diagnostic scripts
out/            default output dir    docs/      physics.md, provenance.md, validation.md,
                                          recalibration.md, spectral_validation.md, pulse_shape.md,
                                          audit_numerics.md, abs_level_diagnosis.md,
                                          resonance_100hz_analysis.md,
                                          research/branch3_exterior_intake.md
```

`geometry.py` builds one chain per bank: 3 primaries → collector → catalyst → section 1 →
H branch → mid_front → resonator → mid_rear → muffler stages → 2 tailpipes → radiation
(optional stages are skipped when disabled); see `docs/physics.md` §6 for the full order
and stage dimensions.

The catalyst is either the calibrated **lossy-pipe** element (`cat.model = "lossy_pipe"`,
the shipped default in all eight presets: fitted `loss_a` / `loss_p`, §"Calibration") or the
physical **400 cpsi ceramic monolith** (`cat.model = "monolith"`,
`exhaustsim/monolith.py`): Kirchhoff/Tijdeman narrow-channel viscous-thermal propagation
through two 110 mm × 120 mm bricks per bank with open-area face reflection and end
corrections (400 cpsi, 0.165 mm wall, 0.757 OFA [literature: NGK 6.5/400]; brick length
[estimated]), no fitted constant.  The brick geometry is carried in every preset so the
monolith is one key away.  Measured comparison and why the default stays `lossy_pipe` (the
monolith moves the 5925 rpm / load-0 anchor 91.50 → 94.83 dBA and the second-exhaust check
to −2.4 dBA) are in `docs/research/catalyst_monolith_notes.md`; the flow-referenced damping
law that both that anchor and the dyno-pull gate depend on is analysed in
`docs/research/load_law_diagnosis.md`.

## Web studio

`web/studio.html` is a single self-contained HTML file: solver, UI and plotting code inline,
no server, no network. Open it from disk. It embeds **every preset in `data/`** (`build.py`
replaces `__PRESET_JSON__` and injects the `PRESETS0` list; the E46 stock is `PRESET0`), a
control panel for rpm range, segment duration, load, gear, frame step, `fmax` and sample
rate, a preset dropdown (`Audi S4`, the six `E46 M3` variants, `350Z`), a JSON box and file
picker, and buttons to run the sweep, play the result and save a WAV. Playback maps 0 dBFS to
132.0 dB SPL, the CLI default.

**Live view.** While the rendered sweep plays, a panel animates the engine and the exhaust:

- inline engine row — one cylinder per preset cylinder, pistons on the real crank phase
  (preset bore/stroke/rod ratio and firing-order offsets, so an E46 fires 1-5-3-6-2-4 and the
  S4 1-4-3-6-2-5), stroke tinted by the cycle phase (power / exhaust / intake / compression),
  power stroke brightened by load with a firing flash, plus a crank-angle dial and
  "last fire: cyl N";
- exhaust schematic — the stage chain built from the preset's own lengths and diameters
  (primaries → collector → cat → section 1 → H-pipe → mid front → resonator → mid rear →
  muffler → tailpipe → tips → mic), drawn to scale along the gas path, with pulses travelling
  at that frame's mean flow speed;
- broadband panel — the flow-noise spectrum with the `f_pk` marker and the 8 kHz ceiling,
  plus tonal / broadband / total dBA meters;
- readout grid — rpm, load, gear, road speed (from the preset gearbox and tyre radius),
  cycle frequency, crank °, last firing cylinder, mdot, gas temperature at the port and at
  the tip, `U_pk`, `U_mean`, `f_pk`, and tonal / broadband / total SPL and dBA.

All of it is UI code on top of the existing frame data: it does not touch the tonal core or
the WAV, and the broadband layer stays readout-only, exactly like the rest of the studio.
The studio mirrors the per-cycle jitter (`cycleJitter`, applied inside its `synthesizeFD`
when `sim.cycle_jitter_*` is set) and the pulse-modulation waveform for its live noise
panel, and it does mix `overrunPops` into the rendered WAV — but its broadband figure is a
readout estimate that is not mixed into the WAV, and `overrunPops` is a UI-layer
approximation (random decaying multi-mode bursts shaped by a bank gain, not `overrun.py`'s
network impulse responses). For anything audible or quantitative the **Python renderer is
authoritative**; the studio's broadband/overrun display is readout/demo-grade.

The studio also mirrors the branch-3 blocks in its own JS: `porousZ`, `groundQ`,
`pipeDirectivity`, `tailFactor` and the intake network (`intakeModel`, `intakeFrame`,
`zeta_flow`/`zeta_filter` in its params block), so a preset rendered in the browser carries the
same ground reflection, directivity pattern and coherent intake sum as the Python path —
`tests/test_js_parity.py` compares the two on seven reference points.

Rebuild after editing `web/studio_template.html`:

```
$ python3 web/build.py
wrote /root/projects/exhaust-sim/web/studio.html 153221 bytes, 8 presets
```

Check that the Python and JavaScript cores agree:

```
$ python3 tests/test_js_parity.py
-- stored reference (web/ref.json)
    870 rpm load 0.00: SPL py  83.35 js  83.35 (d=0.002) | dBA py  65.22 js  65.17 (d=0.053) | mdot rel 3.1e-05 T 0.00 K
   3000 rpm load 0.00: SPL py  87.71 js  87.71 (d=0.000) | dBA py  75.15 js  75.15 (d=0.000) | mdot rel 2.1e-07 T 0.00 K
   3000 rpm load 0.50: SPL py 101.25 js 101.25 (d=0.000) | dBA py  91.88 js  91.88 (d=0.000) | mdot rel 2.5e-08 T 0.00 K
   4500 rpm load 0.15: SPL py  89.34 js  89.34 (d=0.000) | dBA py  76.19 js  76.19 (d=0.000) | mdot rel 1.1e-13 T 0.00 K
   6000 rpm load 1.00: SPL py 109.38 js 109.38 (d=0.000) | dBA py 102.23 js 102.23 (d=0.000) | mdot rel 9.6e-15 T 0.00 K
   7000 rpm load 0.00: SPL py  95.87 js  95.87 (d=0.000) | dBA py  88.72 js  88.72 (d=0.000) | mdot rel 2.9e-13 T 0.00 K
   7900 rpm load 1.00: SPL py 106.28 js 106.28 (d=0.000) | dBA py 101.35 js 101.35 (d=0.000) | mdot rel 3.3e-14 T 0.00 K
   max delta 0.053 dB
-- total levels at the reference points (tonal + broadband, JS readout vs audio.total_levels)
    870 rpm load 0.00: broadband py -73.12 js -73.12 | total py  83.35/ 65.22 js  83.35/ 65.17 dB SPL/dBA (d=0.214) | f_pk py     1.2 js     1.2 Hz
   3000 rpm load 0.00: broadband py  -7.28 js  -7.28 | total py  87.71/ 75.15 js  87.71/ 75.15 dB SPL/dBA (d=0.213) | f_pk py     8.1 js     8.1 Hz
   3000 rpm load 0.50: broadband py  46.12 js  46.12 | total py 101.25/ 91.88 js 101.25/ 91.88 dB SPL/dBA (d=0.187) | f_pk py    42.9 js    42.9 Hz
   4500 rpm load 0.15: broadband py  40.04 js  40.04 | total py  89.34/ 76.19 js  89.34/ 76.19 dB SPL/dBA (d=0.213) | f_pk py    33.2 js    33.2 Hz
   6000 rpm load 1.00: broadband py  94.98 js  94.98 | total py 109.54/102.30 js 109.54/102.30 dB SPL/dBA (d=0.004) | f_pk py   197.1 js   197.1 Hz
   7000 rpm load 0.00: broadband py  29.98 js  29.98 | total py  95.87/ 88.72 js  95.87/ 88.72 dB SPL/dBA (d=0.213) | f_pk py    23.7 js    23.7 Hz
   7900 rpm load 1.00: broadband py 100.20 js 100.20 | total py 107.23/101.67 js 107.23/101.67 dB SPL/dBA (d=0.003) | f_pk py   226.2 js   226.2 Hz
   max delta 0.214 dB (tolerance 0.3 dB)
-- variant: dispersion + loss_scale + junction floor + T_part gain + source_flow=net
   3000 rpm load 0.00: SPL py  90.65 js  90.65 (d=0.000) | dBA py  81.75 js  81.75 (d=0.000) | mdot rel 1.6e-07 T 0.00 K
   4500 rpm load 0.15: SPL py  87.88 js  87.88 (d=0.000) | dBA py  76.10 js  76.10 (d=0.000) | mdot rel 9.2e-14 T 0.00 K
   6000 rpm load 1.00: SPL py 103.25 js 103.25 (d=0.000) | dBA py  95.98 js  95.98 (d=0.000) | mdot rel 6.6e-15 T 0.00 K
   max delta 0.000 dB
-- variant totals: dispersion + loss_scale + junction floor + T_part gain + source_flow=net
   3000 rpm load 0.00: broadband py  -0.38 js  -0.38 | total py  90.65/ 81.75 js  90.65/ 81.75 dB SPL/dBA (d=0.213) | f_pk py    10.9 js    10.9 Hz
   4500 rpm load 0.15: broadband py  44.10 js  44.10 | total py  87.88/ 76.10 js  87.88/ 76.10 dB SPL/dBA (d=0.210) | f_pk py    40.3 js    40.3 Hz
   6000 rpm load 1.00: broadband py  95.06 js  95.06 | total py 103.86/ 96.24 js 103.86/ 96.24 dB SPL/dBA (d=0.004) | f_pk py   197.9 js   197.9 Hz
   max delta 0.213 dB (tolerance 0.3 dB)
-- variant: firing dispersion (deg + amp) + slow cam flank
   3000 rpm load 0.00: SPL py  87.59 js  87.60 (d=0.000) | dBA py  74.82 js  74.82 (d=0.000) | mdot rel 1.9e-07 T 0.00 K
   4500 rpm load 0.15: SPL py  90.07 js  90.07 (d=0.000) | dBA py  77.77 js  77.77 (d=0.000) | mdot rel 1.1e-13 T 0.00 K
   6000 rpm load 1.00: SPL py 108.97 js 108.97 (d=0.000) | dBA py 101.75 js 101.75 (d=0.000) | mdot rel 6.2e-15 T 0.00 K
   max delta 0.000 dB
-- variant totals: firing dispersion (deg + amp) + slow cam flank
   3000 rpm load 0.00: broadband py  -8.50 js  -8.50 | total py  87.59/ 74.82 js  87.60/ 74.82 dB SPL/dBA (d=0.213) | f_pk py     7.8 js     7.8 Hz
   4500 rpm load 0.15: broadband py  39.88 js  39.88 | total py  90.07/ 77.77 js  90.07/ 77.77 dB SPL/dBA (d=0.213) | f_pk py    33.0 js    33.0 Hz
   6000 rpm load 1.00: broadband py  95.01 js  95.01 | total py 109.14/101.82 js 109.14/101.82 dB SPL/dBA (d=0.004) | f_pk py   197.3 js   197.3 Hz
   max delta 0.213 dB (tolerance 0.3 dB)
-- variant: loss_scale<1 + source_flow=out + muffler core tube
   3000 rpm load 0.00: SPL py  85.57 js  85.57 (d=0.000) | dBA py  76.68 js  76.68 (d=0.000) | mdot rel 1.5e-07 T 0.00 K
   4500 rpm load 0.15: SPL py  99.79 js  99.79 (d=0.000) | dBA py  93.41 js  93.41 (d=0.000) | mdot rel 8.6e-14 T 0.00 K
   6000 rpm load 1.00: SPL py 115.65 js 115.65 (d=0.000) | dBA py 108.58 js 108.58 (d=0.000) | mdot rel 9.8e-15 T 0.00 K
   max delta 0.000 dB
-- variant totals: loss_scale<1 + source_flow=out + muffler core tube
   3000 rpm load 0.00: broadband py   2.00 js   2.00 | total py  85.57/ 76.68 js  85.57/ 76.68 dB SPL/dBA (d=0.213) | f_pk py    12.0 js    12.0 Hz
   4500 rpm load 0.15: broadband py  45.62 js  45.62 | total py  99.79/ 93.41 js  99.79/ 93.41 dB SPL/dBA (d=0.183) | f_pk py    43.4 js    43.4 Hz
   6000 rpm load 1.00: broadband py  95.09 js  95.09 | total py 115.69/108.60 js 115.69/108.60 dB SPL/dBA (d=0.004) | f_pk py   198.3 js   198.3 Hz
   max delta 0.213 dB (tolerance 0.3 dB)
PARITY OK (max delta 0.053 dB / tonal, 0.214 dB / total; tolerance 0.15 / 0.3 dB)
```

The test pulls the JS core out of `web/studio.html` (so run `web/build.py` first), runs it
under Node, and compares the result with the stored Python reference `web/ref.json`
(written by `web/ref.py`) at every reference point, then compares the tonal+total levels. It
also checks two modified presets against live Python: the knobs that are off by default
(`dispersion`, `loss_scale`, `junction_mdot_floor`, `T_part_rpm_gain`, `source_flow` =
`net` and `out`) and the muffler core-tube path. Tolerances are 0.15 dB (tonal) and 0.3 dB
(total); the current worst delta is 0.053 dB tonal (0.214 dB total), both at idle (below 1000 rpm) where the level is lowest. It only needs `node` on PATH.

## Calibration and levels

- Tonal amplitudes are peak pascals at the microphone position in the preset
  (`dist` 1.0 m behind the tips, `offset` 0.9 m lateral, `height` 0.35 m — 42° off the pipe
  axis, slant 1.345 m; the four tip paths are 1.011 and 1.041 m for the near pair and 1.81 /
  1.93 m for the mirror pair).
- SPL is `20 log10(p_rms / 20 µPa)` with `p_rms` from the harmonic sum. A-weighted level
  sums the same harmonics with the IEC A-weighting gain at each harmonic frequency.
- WAV export multiplies by `1 / (20 µPa · 10^(spl_ref/20))`, i.e. **0 dBFS ↔ 132.0 dB SPL**
  by default (`--spl-ref 132.0`). The map is fixed rather than peak-normalised so that
  absolute level survives export and two files are comparable; if the signal would exceed
  full scale the file is rescaled and `"clipped": true` is reported.
- **Mastering + stereo (default since Upgrade 5).**  Ordinary WAV renders are a 2-channel
  48 kHz file: two observer **positions** 0.18 m apart (left ear `sim.mic.offset + 0.09`,
  right ear `offset − 0.09`, i.e. y = 0.81 / 0.99 m at the stock mic), each ear rendered with
  its own per-tip `r/c`, `1/r`, `ka` directivity and Miki porous-asphalt ground reflection —
  no panning, no delay line (`exhaustsim/stereo.py`).  Each ear is then filtered by a
  Brown & Duda (1998) rigid-sphere **head shadow**: a first-order head-shadow shelf per ear
  from the source azimuth (head radius 0.0875 m, pole 1247.77 Hz, α clamped at α_min = 0.1
  for θ ≥ 150°), plus the Woodworth arc arrival-time correction (656 µs at 90°); the source
  direction is the nearest tailpipe tip, no constant is fitted to the simulator
  (`docs/research/hrtf_notes.md`).  Measured effect on the mastered `dyno_pull` octave-band
  ILD: 1 k 0.83 → 1.82 dB, 4 k 3.49 → 6.76 dB, 8 k 1.81 → 5.29 dB, broadband ITD
  −185 → −224 µs.  `--no-hrtf` reproduces the slice-1 stereo render exactly, it is skipped
  at `--ear-spacing 0` and forced off for `--mono` / `--raw-pa`.  The master chain then runs, in order:
  dry/wet early-reflection reverb (`sim.reverb_wet` 0.12, a documented 5-tap outdoor IR at
  2.9–22.2 ms, unit energy) → 2nd-order low shelf 100 Hz +4 dB (slope 0.70) → soft-knee
  capsule saturation (identity below 115 dB SPL, C1 tanh asymptote at 118 dB SPL) → 2:1
  stereo-linked compressor (threshold 112 dB SPL, attack 50 ms, release 120 ms) → +8 dB
  make-up → 20 Hz one-pole DC blocker → linked peak trim to 0.98 FS (`exhaustsim/master.py`, NumPy only, deterministic;
  the studio's JS mirror reproduces it).  Every constant is labelled [spec] / [estimated] /
  [literature] in `docs/research/enginelab_upgrade5_notes.md`, which also has the measured
  before/after levels, crest factors, ILD/ITD and the measured compressor-detector bias
  (+1.04 dB, 1.271× mean square on a sine).  `--raw-pa --mono` (or `--no-master --no-stereo`)
  bypasses all of it and reproduces the scientific mono file byte for byte.
- The broadband noise model has its own empirical constant `sim.noise_k` = 0.0075 (the code
  fallback default matches; it was 0.0045 until the branch-3 ground term raised the tonal). At
  6000 rpm WOT it puts broadband 95.0 dB SPL / 83.8 dBA under the 109.4 / 102.2 tonal level
  (14.4 dB down in SPL), so the total is 109.6 dB SPL / 102.3 dBA. K is an acoustic-power
  coefficient (`W = K ρ U_pk⁸ D² / c⁵`), so the 0.0045 → 0.0075 rise (10·log10 1.667 = +2.2 dB)
  renders as exactly +2.2 dB of broadband (92.8 → 95.0 dB SPL).
  It is a Lighthill `U^8 D^2` scaling with Strouhal shaping on the cycle-mean exit velocity
  (`f_pk = St·U_mean/D`, 40–6000 Hz clamp, 197 Hz at 6000 rpm WOT): the spectral shape is
  `q/(1+q²)^2` with a 4th-order ceiling at 8 kHz, i.e. −18 dB/oct above `f_pk` and steeper
  above 8 kHz. Both the earlier `(1+q²)^0.75` shelf and the earlier `f_pk = St·U_pk/D` peak
  (493 Hz at 6000 rpm WOT) put the broadband on top of the tonal orders from 400 Hz to 6 kHz —
  a hiss that grew with rpm (8th-power law) and vanished at load = 0. The broadband's
  A-weighted level at 6000 rpm WOT fell from 92.2 to 83.8 dBA with the SPL calibration
  unchanged. Calibrated only to sit 10–15 dB below the tonal level at WOT; see
  `exhaustsim/noise.py`, `tests/test_noise.py`, `test_broadband_high_frequency_roll_off` and
  `test_broadband_does_not_dominate_mid_high_bands`. ⚠ The branch-3 ground term raises the
  tonal level ~3 dB without touching the broadband layer (it is added at the mic, not through
  `tail_factor`), which pushed the gap to 16.6 dB at 6000 rpm WOT. `sim.noise_k` was therefore
  refitted 0.0045 → 0.0075 (+2.2 dB in K), which brings the gap back to 14.4 dB at 6000 rpm and
  10.5 dB at 7000 rpm, inside the 10–15 dB window; the broadband layer still has no ground
  reflection.

## Stochastic source: cycle jitter, pulse-modulated noise, overrun pops

The firing source is no longer a perfectly repeated 720° cycle, and the broadband layer is
no longer stationary. Three additions — the cycle jitter is switched on in every preset
(off by default in code), pulse-modulated broadband and overrun pops are on by default:

- **Per-cycle Gaussian jitter** (`source.cycle_jitter`, applied in `sweep.synthesize` when
  `params` is passed). Each 720° firing cycle gets its own draw of (a) a relative blowdown
  peak-pressure deviation — ±3 % half-width, Gaussian with σ = half/3, clipped to ±half —
  and (b) an exhaust-valve-opening timing deviation — ±0.5° CA, same law — from
  `np.random.default_rng(sim.cycle_jitter_seed)`.
  The pressure deviation is a per-cycle amplitude scaling of **every harmonic** of that
  cycle; the timing deviation phase-rotates harmonic n by
  `exp(−j n 2π dθ/720)`. Both draws are zero-mean, so average SPL and spectral levels are
  unchanged (measured **−0.036 dB at 3000 rpm / 0.5 load**; a 2 s re-render of the stock
  preset here reads −0.025 dB — a zero-mean residual of that size, not a level shift),
  while consecutive cycles now
  have non-zero spectral variance (a small sideband/skirt on the orders instead of an
  infinite periodic line). With `params` omitted or both half-widths 0 the render is the
  deterministic steady-cycle model — the `analyze` command, which is frame-level and does
  not synthesize audio, is unaffected.
- **Pulse-synchronous broadband noise** (`noise.pulse_modulation` inside
  `noise.flow_noise`). The calibrated noise amplitude is multiplied by the instantaneous
  rectified exhaust blowdown mass-flow waveform, normalised to mean 1, sampled at the
  firing phase `n_cyl·Φ/2π` with the same integrated cycle phase `synthesize` uses, then
  raised to `sim.noise_pulse_exp` and divided by its RMS: exponent 1 (default) gives
  amplitude ∝ ṁ (power ∝ ṁ²), exponent 2 gives amplitude ∝ ṁ² (the Lighthill free-jet
  `U⁸ ~ ṁ⁴` scaling). The modulation has unit mean square and the realisation is rescaled
  to its pre-modulation RMS, so the calibrated broadband level is unchanged; what changed
  is that the noise is now loud during blowdown and quiet between pulses instead of
  stationary (this replaces the earlier "stationary shaped noise" caveat).
- **Overrun afterfire pops** (`exhaustsim/overrun.py`, called from the `sweep` subcommand
  unless `--no-overrun`). On a snapped-shut throttle the cylinders keep pumping unburnt
  mixture into a hot exhaust, which re-ignites in the header: discrete, randomly timed
  secondary-combustion impulses. The model derives them from the schedule, not from
  canned samples:
  - *Trigger*: `d(load)/dt < -1.5 /s` (frame-grid gradient) at `rpm > 3500`. A window
    opens on that frame and stays open while `load <= 0.15` and `rpm > 3500`, capped at
    `1.5 s`.
  - *Events*: a Poisson process at `14 /s` inside the window, uniform arrival times.
  - *Impulse*: an impulse injected equally at the header (primary-source) nodes of the
    **same 1-D sym/anti network** the firing pulses use, so each pop inherits the
    rpm/flow/temperature-dependent exhaust resonances and radiates from the tailpipes as a
    monopole. The combustion spike is a flat (white) header-flow impulse spectrum,
    band-limited with a 4th-order roll-off above 6 kHz (`overrun_pop_fmax`, itself capped
    at the sweep `f_max`) and DC-blocked below 30 Hz (a `1/(1+(30/f)²)` high-pass),
    inverse-FFT'd to a 0.15 s response with a raised-cosine taper on its last quarter and
    peak-normalised to 1 Pa. The response is evaluated once per window at the
    window-midpoint rpm/load (cached per 25 rpm × 0.01 load bucket).
  - *Strength*: lognormal, `12 dB ± 5 dB` relative to the RMS of the local tonal signal
    inside the window (falling back to the frame harmonic RMS when no tonal signal is
    passed), with a 30 % chance of a soft burble (`−10 dB`), clipped to −24…+18 dB.
  - *Bank mix*: 40 % both banks in phase (`ir["sym"]`), 30 % bank A only
    (`0.5(sym+anti)`), 30 % bank B only (`0.5(sym−anti)`) — the single-bank pops excite
    the H-pipe out-of-phase channel as well as the symmetric one.
  - *Reporting*: the `sweep` JSON carries `info["overrun"]` = `pops`, `windows` (start/end
    seconds), plus `pop_spl_db` (SPL of the pop signal alone) and `pop_peak_pa` when at
    least one pop was rendered; `--no-overrun` leaves the whole `overrun` key out, and a
    schedule with no lift-off gives `{"pops": 0, "windows": []}`. Pops are mixed into the
    WAV but are **not** part of the printed `tonal_*` / `total_*` levels (those are the
    pre-pop tonal and tonal+broadband sums), so read the pop contribution from
    `overrun.pop_spl_db` / `pop_peak_pa`.

Honest caveats: the pops are **phenomenological stochastic impulses through the linear
network**, not a reacting-flow or CFD simulation of afterfire — the rate, strength spread,
burble fraction and trigger thresholds are assumptions, not fits to a measurement. The
cycle jitter is zero-mean and does not shift average levels; it adds variability, it does
not add a physical dispersion mechanism. And the browser studio's broadband and overrun
display is readout/demo-grade (its own layer, see "Web studio"): the **Python renderer is
authoritative** for anything audible or numeric.

## Exterior acoustics and intake (ground reflection, directivity, intake tract)

The mic is no longer in free field and the engine now has an induction side. Three blocks in
the preset `sim` add a half-space ground reflection, a tailpipe directivity pattern and an
intake-tract network; all three are **off in the code defaults and on in all eight presets**
(`data/*.json`), so a hand-written `sim` without them still reproduces the old free-field
monopole numbers.

| Knob | Preset value | Meaning |
|---|---|---|
| `ground.on` | `true` | ground-reflection term in the far field (per tail) |
| `ground.model` | `"miki"` | `"miki"` (default) or `"db"` (Delany–Bazley) porous impedance; a rigid plane is `sigma` → 1e11 |
| `ground.sigma` | `20000000.0` | flow resistivity [Pa·s/m²]: 2·10⁷ dense asphalt, 3·10⁴–10⁵ porous, 1e11 rigid |
| `ground.thickness` | `0.0` | 0 = semi-infinite; > 0 = porous layer of that depth on a rigid backing |
| `directivity.on` | `true` | tailpipe radiation pattern in the far field |
| `directivity.kind` | `"unflanged"` | `"unflanged"` (Levine & Schwinger), `"piston"`, `"none"` |
| `directivity.gain0` | `false` | on-axis power gain; off keeps `D(0) = 1` and the `--spl-ref 132` scale |
| `intake.on` | `true` | intake tract as a second, coherently summed mic source |
| `intake.gain_db` | `−12.0` | intake-vs-exhaust level offset (same dB / Pa convention as the exhaust) |
| `intake.zeta_flow` | `1.0` | mean-flow loss coefficient on the trumpet and runner ducts |
| `intake.zeta_filter` | `2.0` | extra loss on the snorkel (airbox filter element); 1 + 2 = 3 total |
| `intake.airbox_volume_l` / `runner_len` / `runner_diam` / `snorkel_len` / `snorkel_diam` | 10.0 / 0.30 / 0.050 / 0.30 / 0.070 | tract geometry (metres, litres); defaults for the rest in `exhaustsim/intake.py` |

**How it works.** Each radiating tip gets a per-tail far-field factor
`exterior.tail_factor(f, tail, sim, c_amb)`: the direct term `D1·e^{-ikR1}/R1` plus the ground
image `Q·D2·e^{-ikR2}/R2`, where `Q` is the spherical-wave ground factor
(`exterior.ground_Q`, exact integral form with the `wofz` boundary-loss function) and `D` the
unflanged directivity of `exterior.pipe_directivity` (Levine & Schwinger, pattern-normalised to
`D(0) = 1`; the bracket carries the piston factor `[J1(ka sinθ)/(ka sinθ)]²/4`). It multiplies the
tonal far field in `network.compute_response(..., sim=...)` and `batched._eval_group` (evaluated
per frame, because every frame has its own harmonic ladder); `overrun.py`'s pop impulse responses
go through the same path. The intake is a **second 5-node network** (`exhaustsim/intake.py`:
valve, throttle, runner_in, airbox, mouth) with a Helmholtz airbox volume and a quarter-wave
runner, solved per frame and summed **coherently** in the mic complex pressure in
`sweep._frame_transfer_single`, `batched.transfer_batch` and `sweep._render_batched` (the
dispersion power-average includes it too). The throttle plate enters as a series resistance
`throttle_R_ac` driven by `load`, so the intake tracks the load without a throttle-angle input.
`c_air` is threaded from the preset ambient temperature into the porous impedance, the ground `Q`
and the layer `k0`. The scalar (`--backend cpu` single-frame) and batched paths agree to
< 0.01 dB with all three features on. The single-file JS studio mirrors the same three blocks
(`porousZ`, `groundQ`, `pipeDirectivity`, `tailFactor`, the intake ladder), so
`tests/test_js_parity.py` still passes (max delta 0.053 dB tonal / 0.214 dB total).

**Measured effect** at the reference mic (E46 M3 stock, mic 1.0 m behind / 0.9 m offset / 0.35 m
high, asphalt σ = 2·10⁷, Miki; dB SPL / dBA):

| configuration | 5925 rpm, load 0 | 6000 rpm, WOT |
|---|---|---|
| free field (all three off) | 95.71 / 88.39 | 106.00 / 98.93 |
| + ground | 98.89 / 91.46 | 109.11 / 101.95 |
| + directivity (`gain0` off) | 98.89 / 91.46 | 109.11 / 101.95 |
| + intake (`gain_db` −12, shipped) | 98.89 / 91.46 | 109.38 / 102.23 |

Ground is the big term: the coherent half-space sum is ≈ **+3 dB** broadband. Directivity moves
these totals by < 0.1 dB (the mic sits at 42° where the dominant orders still have ka ≲ 1) but it
attenuates the high orders off axis. With the intake on at −12 dB the load-0 point is unchanged
(`load 0` → zero intake flow → exactly zero intake pressure) and 6000 rpm WOT rises 0.27 dB.

**The comb.** The mirror path is 0.21 m longer than the direct path at the preset height, so a
comb sits right where the firing-order energy is. `exterior.comb_report` for the near tip
(`y = 0.61 m`, mic `offset = 0.9 m` → 0.29 m lateral, `h_tip = h_mic = 0.35`):

| `mic.height` | ΔR = R2−R1 [m] | cosθ_g | f_null1 [Hz] |
|---|---|---|---|
| 0.25 | 0.1557 | 0.499 | 1101.4 |
| 0.35 | 0.2134 | 0.558 | 803.5 |
| 0.50 | 0.2921 | 0.632 | 587.0 |

At 0.35 m the full model's first dip is **−17.3 dB near 984 Hz** against the −16.55 dB at 1002 Hz
that `docs/research/branch3_exterior_intake.md` §1.5 predicted from the idealised equal-height
image — consistent; the few-Hz shift and the 0.8 dB of depth are the finite impedance (`arg Q`
moves the null) plus the unflanged pattern. A rigid plane (σ = 1e11) gives a **−18.5 dB** notch;
a porous surface largely fills the null — at σ = 3·10⁴ the on/off minimum collapses to −4.2 dB
at 470 Hz (band mean −0.3 dB), and the porous limit contributes only **+0.16 dB** above the
free-field level at the comb minimum, so what survives at the mic is the +3 dB plateau rather
than a deep notch.

**Intake damping: a defect found and fixed.** The first version of the intake network had no duct
damping at all: a purely convective mean flow shifts the poles but dissipates nothing, so the
~237 Hz runner resonance reached `|G| = 116 932` at **Q = 47** and the 56.6 Hz airbox Helmholtz
peak `|G| = 2590` at **Q = 94**. Whether a firing order landed on a pole was chance: the
intake-only A-weighted level swung **84 → 106 dBA** across rpm at WOT (97.3 dBA at 2500 rpm against
84.1 at 3000) and at 5000 rpm WOT sat **15 dB above** the exhaust. The fix is the mean-flow
(turbulent) series acoustic resistance

```
R_ser = 0.5 · ζ · ṁ / S²   [Pa·s/m³]
```

the same quasi-steady linearisation as `throttle_R_ac` and `geometry._res_ac`, inserted as a
lumped series matrix `[[1, R_ser], [0, 1]]` at mid-length of each duct edge (`Edge.R_ser`, applied
in `exhaustsim/network.py::edge_transfer_matrix`), with `zeta_flow = 1.0` on trumpet + runner and
`zeta_flow + zeta_filter = 3.0` on the snorkel (the filter element dominates). After the fix the
runner peak is `|G| = 21 959` at **Q = 9.0** (was 47), the Helmholtz peak `|G| ≈ 1440`, and the
mean-flow pressure drop at 6000 rpm WOT is ≈ **9.7 kPa** (2 × 3.5 kPa in Ø50 mm at 76.8 m/s plus
2.7 kPa in Ø70 mm at 39 m/s). The rpm scan with the damping in and `gain_db = 0` puts
intake-minus-exhaust at −12.7 dB (7500 rpm) … +8.2 dB (4750 rpm), mean −3.7 dB — a broad intake
honk around 4500–5000 rpm, which is why the shipped gain is **−12 dB** rather than −6 dB: it keeps
the intake under the exhaust at the exterior mic and keeps `corr(rpm, dBA) > 0.9` at WOT
(0.916 at −12 dB, 0.901 at −8, 0.831 at −2). Part-load behaviour at 5000 rpm, intake alone
(gain 0): 109.6 / 103.1 / 89.3 / 73.6 / 56.8 dBA at load 1.0 / 0.5 / 0.3 / 0.2 / 0.1, exactly 0 at
load 0 — the throttle-angle dependence the acceptance test checks.

⚠ **Calibrated, not measured.** One Ø50 mm duct in the network carries the whole engine's flow
(the real S54 has six ITBs), so `ṁ/S²` and the 9.7 kPa are lumped values ~6× the per-runner
dynamic head; `zeta_flow = 1.0` and `zeta_filter = 2.0` are calibrated duct-loss aggregates, not
measured S54 data, and they trade against runner length, airbox volume and `cd`. `intake.gain_db`
is likewise a model-side choice, not a measured ratio — the −6 dB of the design note came from a
7.5 m pass-by figure. Read intake peaks, Q values and the intake contribution as
order-of-magnitude, and see `docs/research/branch3_exterior_intake.md` §8 for the full record.

## Nonlinear time-domain solver (`--solver td`, Branch 4)

`--solver td` replaces the frequency-domain 2-port solve with a nonlinear quasi-1-D Euler
finite-volume march (`exhaustsim/td.py`; design study `docs/research/branch4_nonlinear_td.md`,
method summary `docs/physics.md` §8). Everything else (source waveform, synthesis, noise,
overrun, WAV export, CLI reporting) is the same code path as `--solver linear`, which stays
the default and is bit-identical to before (`tests/test_td_integration.py` hashes the
`analyze` JSON).

Per operating point the solver: builds the full two-bank variable-area grid
(`build_td_grid`, `--td-dx`/`--td-dx-dia`), warm-starts from the linear harmonic field
(`network.field_at_cells`), drives the six valve faces with the existing `source.bank_source`
mass-flow pulse scaled so the cycle mean matches the operating point (`td.valve_mass_flow`),
advances whole 720° cycles with `dt_cfl` + integer substeps (`td.harvest_cycle`) and projects
the tail volume velocity onto engine orders (`td.tail_far_field_harmonics`) for the usual
`synthesize` path. `sim.dispersion` is not applied on the TD path (a stateful march cannot
reproduce the ±dispersion power average).

Measured (numpy float64, 1 CPU core, default grid 184 cells, 8 cycles):

| quantity | value |
|---|---|
| `analyze --solver td` 6000 rpm WOT | **108.1 dB SPL / 101.0 dBA** (linear: 109.4 / 102.2), top order 6 @ 300 Hz |
| run time, one operating point | 42.7 s (30387 steps) |
| grid sanity (stock preset, `--td-dx 0.06`) | 184 cells, 6 valve faces, 4 tails, 22 junction faces |
| Sod shock tube (n=400) | L1 ρ 2.4e-3, overshoot 0.50 %, floor trips 0 |
| smooth acoustic packet order (minmod) | 1.81–1.89 (ρ, p, u) |
| energy drift, closed lossless duct, 10⁴ steps | 8.8e-16 |
| linear-limit parity, 1 % WOT, n=6 | −1.28 dB / −11.3° (6000 rpm WOT), +0.41 dB / −11.2° (3000 rpm half load) |
| linear-limit parity, n=3 | −8.47 dB / +0.5° (6000 rpm), −2.29 dB / −46.7° (3000 rpm) |

Known TD residuals (documented in `tests/test_td_integration.py`, not tuned away): the TD
uses one relaxation time for wall loss (`f_ref`, default 6·f_cycle) where the linear network
applies per-order α(f), so the third-order family that survives two-bank cancellation is
several dB low; the TD mean gas temperature runs ≈66 K above the linear cooling curve; and
the exhaust-only grid omits the intake-radiated term (~0.6 dB on order 6). The
`tests/test_td_integration.py` parity test asserts a 10 dB / 55° envelope around these
measured values plus a null-order guard; it is a regression net, not a 1 dB claim.

`exhaustsim/td_torch.py` mirrors `rhs`/`step`/`dt_cfl`/`advance` in PyTorch (float64,
device-agnostic, guarded import; numpy parity 1e-14–1e-20, floors identical). On CPU it is
slower than numpy (≈2.2 vs 1.0 ms per rhs on the 968-cell grid, kernel-launch bound) — it
exists for CUDA; the harvest loop itself still runs on numpy, the torch hook is at kernel
level (`backend.td_advance`).

## Fluid-dynamics visualization (`--solver td`, `--viz-mp4`)

`python3 -m exhaustsim sweep --solver td --schedule dyno --rpm 1500 8000 --dur 2.5
--viz-mp4 out/viz_dyno_pull.mp4 --viz-cache out/viz_dyno_pull.npz` records the Branch 4 TD
state at the animation frame rate (`fs / fps` = 800 audio samples per frame at 48 kHz / 60 fps,
i.e. every `n_sub · 800` solver substeps, not post-hoc interpolated) and renders a three-panel
Matplotlib animation muxed with the rendered WAV (`exhaustsim/viz.py`, design note
`docs/research/fluid_viz_exporter.md`):

1. **top** — pipe schematic from the TD cell map (every cell left-to-right per bank, height
   ∝ √area): colour = gas temperature `T`, marker size/glow = `p − p_amb`, so blowdown pulses
   can be followed through the headers, collector, resonator, muffler and tailpipes;
2. **middle** — space-time diagram, `pcolormesh` of `p(s, t)` against arc length `s`, growing
   one column per frame;
3. **bottom** — scrolling mic waveform (the WAV that is muxed in) with rpm / load / dBA / SPL
   telemetry.

The recording is opt-in: without `--viz-mp4`/`--viz-cache` no recorder code runs and the WAV
and JSON output are byte-identical (`tests/test_viz.py::test_recorder_is_noop`). `--viz-cache`
writes the per-frame `p`, `T`, `u` arrays, per-frame rpm/load and the static cell map
(bank, label, arc-length x, area, dx) to an `.npz`; `--viz-from-cache PATH --viz-mp4 out.mp4`
re-renders from that file with no solver run. Frames are piped to `ffmpeg` as rawvideo →
libx264/yuv420p with AAC audio and `-shortest`; if `ffmpeg` is missing (or `EXHAUSTSIM_FFMPEG`
is unset and none is on `PATH`) the renderer writes a PNG sequence next to the requested path
and says so, rather than leaving a broken MP4. Matplotlib is an optional dependency: the
exporter and its tests skip cleanly when it is not installed.

Known caveat: the pitch varies with rpm/load, so the WAV is not stretched to the video; at
60 fps the frame rate is fixed by `--viz-fps`.

Known caveat (recording, not audio): the TD state is only physical for the 2–4 valve cycles
the audio path marches from a linear-field warm start ── over a long continuous march the
lumped dead-end branches drift out of band. The recorder therefore re-warms the state from
the linear field at the current operating point every 0.25 s (`restart_s`) and holds `T`,
`ρ`, `u` inside a physical band as a safety net (`meta["march"]["limiter"]` in the `.npz`;
cells ever touched are drawn grey). Neither touches the acoustic model or the audio path.

## Known limitations and unvalidated items

- **V6 bank balance is weaker than reality.** With no cross-branch stub (`hpipe.enabled` false
  for the 350Z, whose stock system is a Y-merge) the network has no path to cancel the
  bank-antisymmetric channel, so the V6's 1.5th order radiates as a dipole and reads only
  ~2.4 dB below the firing order (the E46, with its H-pipe, is 18 dB down). Treat the
  half-orders on the 350Z preset as over-estimated.
- **The 350Z exit diameter is a noise-law compromise.** The real tips are 101 mm OD / 57 mm
  pipe, but the `U^8` flow-noise term with 57 mm exits predicts ~118 dBA broadband (it was
  fitted on the E46's four 60 mm tips), so the preset uses 89 mm as the acoustic exit
  diameter, which gives 93.4 dB SPL broadband at 6000 rpm WOT and leaves the tonal chain
  untouched. It is not a measured exit area; it is a fudge to keep the un-rescaled
  broadband law sane.
- **All S4 exhaust lengths and both cars' muffler internals are estimates.** See the
  "estimates" lists in `research/vq35de_350z.md` and `research/ea837_s4.md`; the maker's
  box internals, cat length and WOT backpressure are not published.
- **The broadband law is fitted on the E46 and not rescaled per engine.** `sim.noise_k` is
  the same 0.0075 in every preset and the tip-flow scaling does the rest. At 6000 rpm WOT
  the broadband sits 15.5 dB below the tonal for the 350Z, 12.2 dB for the E46 and 4.6 dB
  for the S4 (its smaller tips raise `U_pk`, so the jet term is relatively louder). The S4
  total is therefore dominated by the broadband layer's own uncertainty, which is larger
  than the tonal model's; no per-engine `noise_k` fit exists.
- **The supercharged S4 has no compressor model.** Boost is folded into `ve_curve`; intake
  temperature is a single constant `T_intake_K` = 318 K, there is no intercooler, bypass or
  boost-by-rpm trace, and the exhaust cam is fixed (`vanos_center_btdc` flat at 114°).
  The V6 presets still use the inline-six source model: `bank_a` splits the cylinders into
  two banks for the half-order balance, but cylinder-to-cylinder V6 asymmetries are not
  modelled.
- **Absolute SPL is anchored on one no-load datum, not validated.** `docs/validation.md` ties
  the scale to BMW's declared 93.0 dB(A) stationary figure (0.5 m / 45° / 5925 rpm / no
  load; = 87.0 dB(A) at 1 m, 90.0 dBA 1 m half-space). With `--spl-ref 132.0` = the model's
  own 20 µPa scale there is no calibration constant (the −8.5 dB offset is withdrawn): at
  that condition the model gives 91.5 dBA at the preset mic (1.5 dB above the 90.0 dBA
  half-space equivalent — the old free-field 88.4 dBA was 1.6 dB below it) and ≈92.5 dBA at
  the anchor's own mic (+3 dB ground term on the old 89.5 figure, against 93.0). The load
  split at 5925 rpm (load 0 → 1 = 91.5 → 102.2 dBA at the preset mic) is unmeasured and
  enters the WOT number by assumption; uncertainty on
  any predicted level is **±6 dB** (RSS ±5.7 dB, `docs/validation.md` §8.10). ⚠ The D9 Bedford
  101 dB(A) static-pass bound was met at 100.4 dB(A) in the *free-field* model (6000 rpm WOT at
  0.5 m / 45°); with the preset ground term the same geometry recomputes at ≈106.8 dBA
  (`--mic-dist 0.354 --mic-offset 0.964`), i.e. the bound now fails by ~6 dB and the D9 row in
  `docs/validation.md` has not been re-derived for branch 3. ISO 5130's own note (1.9 dB
  site-to-site, differences under 5 dB not significant) applies to every comparison, and
  **no public 1 m dyno-room WOT measurement of a stock E46 M3 exists**.
- **Idle matches the one datum; the WOT-to-idle span is unchecked.** Model idle (870 rpm,
  load 0, preset mic) is 65.2 dBA against a phone-app datapoint of ≈63.5 dBA (+1.7 dB).
  The model's span from 6000 rpm WOT to idle is 37.3 dB, but the WOT end has no measurement
  and the phone reading is at ~0.3 m, so the span is recorded, not tuned away.
- **End correction and radiation fit.** Doubling the end correction from `0.3 r` to `0.6 r`
  (`geometry.py:147`) moved levels by ≤ 0.3 dB. The radiation-impedance fit
  (`R = 0.25 ka²/(1+0.25 ka²)`, `X = 0.6133 ka/(1+0.75 ka²)`) is ~17 % low in both parts at
  `ka = 1` against the Levine & Schwinger table, and the monopole-amplitude vs saturating
  `R` choice gives 0.65 dB excess at 1 kHz (`docs/audit_numerics.md` §4). Both are inside
  the ±6 dB band.
- **The sign bug that caused the old "load-0 louder than WOT" anomaly is fixed** (row 1 of
  `network.edge_admittance` was not negated: `y10 = −1/t12`, `y11 = +t11/t12`). The
  un-flipped matrix was non-reciprocal and non-passive — a lossless 45→120 mm chamber showed
  +9.8 dB of spurious gain at 300 Hz (`docs/audit_numerics.md` §1). With the fix, an independent 1-D time-domain finite-volume solver agrees with the
  frequency-domain network to ≤ 3.6 % / 3.3° over 50–1500 Hz (`tests/fdtd_crosscheck.py`),
  and passivity/reciprocity hold (`tests/audit_network.py`, `docs/audit_numerics.md`).
  Load is now monotone in dBA and zero load at 8000 rpm is 11.1 dB below WOT.
- **The neighbour presets are fitted, not measured.** All six presets share the stock `sim`
  block (0.9 m mic offset, `T_wall_frac` 0.85, `noise_k` 0.0075), the 57 mm resonator bore and
  the single-absorber muffler convention from `docs/recalibration.md`; the aftermarket
  mufflers' `loss_a` (3.2 / 3.0 / 4.0 Np/m) are fitted so each row reproduces the
  recalibration table, not derived from hardware. The stock fits (two-absorber split,
  4.8 Np/m, 57 mm bore) are themselves calibrated on the passive network, and BMW's parts
  data shows the intermediate silencer has no absorption wool, so its absorptive `loss_a`
  is still a placeholder for a reflective element (provenance gap 8).
- **1-D plane waves only.** No higher-order duct modes, no 3-D radiation, no
  cross-section detail. Credible below the first transverse cut-on of the largest duct:
  `f_c1 = 0.586 c/d`, which for the 120 mm catalyst body is about 1.7 kHz with cold gas and
  2.9 kHz with 900 K gas (the 60 mm tailpipes cut on at 3.4 kHz cold). Above that the 1-D
  expansion chambers still respond, but the mode structure is not physical.
- **Tailpipe radiation is a monopole with a half-space ground term, not a full radiation
  model.** Both real tips have the unflanged-pipe admittance, a per-tail ground reflection
  (`sim.ground`, Miki impedance, spherical-wave `Q`) and an unflanged directivity factor
  (`sim.directivity`) — but the ground is a flat, homogeneous, semi-infinite (or single-layer)
  plane at `y = 0` with the car body ignored, there is no tip-to-tip interaction other than
  path-length difference and no shielding/diffraction from the bumper, and the broadband jet-noise
  layer does **not** get the ground term (only the tonal chain and the intake do). The
  `mic.height`/`offset` enter through `r`, `R2` and `cosθ_g`; switching both blocks off recovers
  the old free-field monopole, while a perfectly rigid plane (`ground.sigma` → 1e11) doubles the
  far field (+6 dB, two coherent tips over an image). `sim.directivity.gain0` is off, so `D` is
  pattern-normalised and the absolute scale is still the free-field one.
- **The 1.5× rev order (n3) is still too strong at low frequency.** Below ~5000 rpm n3 leads
  the firing order in the model; the literature on even-firing I6s puts the firing order in
  front from ~3000 rpm at full load. `tests/validate_spectrum.py` reports
  `max(n3−n6) = −5.3 dB at 4500 rpm` against a measured anchor of −22.3 dB (3 WARNs: 63–250 Hz
  octave rms 4.0 dB, this n3 gap, n12−n6 at 6000 rpm). Its 6 FAILs are all half-order lines
  in the SwRI reference deck: those lines are real signal in the recording, but the deck is
  a diesel with a 2.15 m cylinder-path mismatch and no physical imbalance model reproduces
  them (`docs/spectral_validation.md`).
- **The reference length is not measured.** The chain is 3886 mm long (316+120+260+350+550+
  230+700+1200+160) against the research note's `[estimate]` of 3.2–3.6 m per bank
  (`research/e46m3_exhaust_stock.md`:284), because the rear silencer is one 1200 mm duct in
  the model; its internal turns and chambers are a 2-stage absorber abstraction.
- **Valve/flow source is an ODE with assumed coefficients**: `cd = 0.62`,
  `lift_power = 1.5`, `T_evo_part_K = 650`, `fuel_ratio = 1.08` and the idle floor 0.22 are
  assumptions; `dur_seat = 263°` is inferred because BMW publishes the duration at an
  unstated lift. See `docs/provenance.md` §7.
- **No thermal/flow coupling.** The gas temperature profile is the fixed exponential
  `T(x) = T_wall + (T_port − T_wall)·exp(−x/L_cool)` with `T_wall = T_amb + T_wall_frac·(T_port − T_amb)`
  and a flow-dependent `L_cool`; there is no wall heat transfer solve, no backflow model in
  the duct (the network is linear), and junction losses use a linearised Borda-Carnot
  resistance that vanishes at zero flow unless `junction_mdot_floor` is set. `T_wall_frac`
  (0.85 in the stock preset, 0.0 code default) is a wall-temperature floor — the gas cools
  toward the pipe wall, not toward ambient — not a level-fixing knob; at 6000 rpm WOT it
  gives `T_wall` 1029 K and 1051 K at the tailpipe.
- **Overrun afterfire pops are phenomenological.** `exhaustsim/overrun.py` injects stochastic
  pressure impulses at the header nodes of the linear 1-D network; it is not a
  reacting-flow/CFD model of afterfire. The `d(load)/dt < -1.5 /s` trigger above 3500 rpm,
  the 1.5 s window cap, the 14 /s Poisson rate, the `12 ± 5 dB` strength relative to the
  local tonal RMS, the 30 % soft-burbles-at-−10 dB and the 40/30/30 bank mix are all
  assumed values with no measurement behind them; only the network response a pop excites
  is the same physics as the rest of the model.
- **Cycle jitter and pulse-modulated broadband change texture, not averages.** The
  per-720° Gaussian jitter (±3 % blowdown peak pressure, ±0.5° CA EVO timing, σ = half/3) is
  zero-mean and leaves the average SPL / spectral levels unchanged (measured −0.036 dB at
  3000 rpm / 0.5 load); it adds cycle-to-cycle spectral variance, and it is a source-layer
  draw, not a combustion-dispersion or 3-D model. The pulse-synchronous modulation is
  unit-mean-square and rescaled, so `sim.noise_k` (the calibrated broadband level) is still
  the same 0.0075. Neither adds a systematic level shift, so the ±6 dB calibration
  uncertainty in `docs/validation.md` §8.10 is unchanged.
- **The web studio is the same 1-D model**, so none of the above is improved there. Its
  JS core is a transliteration; numerical agreement with Python is enforced by
  `tests/test_js_parity.py`, not by physics review. Its broadband panel and its
  `overrunPops` helper are readout/demo-grade — the studio WAV does not include broadband
  noise, and `overrunPops` (which is mixed into the WAV) uses random decaying-burst
  stand-ins instead of `overrun.py`'s network impulse responses.
- **Tests.** `python3 -m pytest -q` → **179 passed, 0 failed** on
  `feat/exterior-acoustics-and-intake`; `tests/test_js_parity.py` → PARITY OK
  (0.053 dB tonal / 0.214 dB total); `tests/check_presets.py` → OK; `tests/recalibrate.py` → 10 PASS / 0 FAIL;
  `tests/check_audio.py` → 55/55; `tests/validate_spectrum.py` → 7 PASS / 3 WARN / 6 FAIL
  (the FAILs are the SwRI reference mismatch above). `tests/test_lf_shape.py` and
  `tests/test_resonance.py::test_n3_n6_follows_the_crossing_pipe_length` now switch the three
  branch-3 `sim` blocks off: they pin network/source algebra against free-field references, so
  they must not ride on the ground/directivity/intake terms. `tests/test_noise.py`'s 6000 rpm
  WOT power anchor is 95.0 dB SPL. Run pytest from the repository root;
  the test files do not add the root to `sys.path` when executed as a plain script.
  `tests/audit_network.py` and `tests/fdtd_crosscheck.py` are standalone audits
  (reciprocity/passivity and the time-domain cross-check).
- **Two former docstring/code mismatches are fixed** (end correction now `0.6·r_small` in
  both `geometry.py` and the studio JS; the radiation-impedance docstring now states the
  actual `0.25/0.75` fit and its 17 % shortfall at `ka = 1`); see `docs/physics.md` §9.

## Tests and diagnostics

- `tests/test_exterior.py` — ground impedance (Miki/DB limits, passivity, layer form), the
  spherical-wave `Q` against the rigid/soft limits, the directivity pattern and its `ka` table,
  per-tail `tail_factor` and `comb_report` geometry.
- `tests/test_intake.py` — intake network (Helmholtz and runner poles, `edge_transfer_matrix`
  with `R_ser`), throttle resistance vs load, `gain_db` shift, off → zeros, `intake_report`.
- `tests/test_branch3_acceptance.py` — the branch-3 acceptance set: comb null frequency follows
  mic height, notch depth vs ground impedance, the rendered audio carries the comb, intake level
  scales with throttle, intake sums coherently and scales with `gain_db`, `R_ser` formula,
  runner Q ≤ 15, batched-vs-scalar parity with all features on, presets share the blocks, and all
  features off is bit-identical to free field.
- `tests/test_js_parity.py` — Python vs JS core, described above.
- `tests/test_batch_parity.py` — batched solver vs the scalar reference: source batch,
  SPL/dBA at every `web/ref.json` point (< 0.01 dB), full schedule with dispersion,
  `EXHAUSTSIM_BATCH=0` switch, torch backend vs numpy.
- `tests/test_invariants.py` — analytic invariants of the solver (transfer matrices,
  reciprocity, passivity, temperature profile, preset sanity). Run with pytest.
- `tests/test_audit.py` — pins the docstring/code agreements (`docs/audit_numerics.md`).
- `tests/test_loss_law.py` — packing-loss law: power law to the 400 Hz knee, Delany–Bazley f^0.4 above it, continuity at the knee, monotonicity (`exhaustsim/physics.py:packing_attenuation`).
- `tests/test_noise.py` — broadband-model tests (level relative to tonal, shape, seed).
- `tests/test_master.py` — Upgrade 5 master chain: shelf gain at 80 Hz, soft-knee shape /
  monotonicity / no clipping, 50 ms compressor attack and step gain reduction, silence stays
  silence, `--raw-pa --mono` sha256 identity, documented IR taps, JS-mirror parity.
- `tests/test_stereo.py` — Upgrade 5 dual-ear observer: ILD/ITD against the geometry, zero
  spacing collapses to identical channels, exact 16-bit LSB read-back, 2-channel 48 kHz WAV.
- `tests/test_lf_shape.py` — exact two-bank phasor sum in the frame transfer, bank-sum limits.
- `tests/test_half_orders.py` — half-order floor significance and the imbalance impossibilities.
- `tests/test_pulse.py`, `tests/test_resonance.py`, `tests/test_abs_level.py` — cam-law pulse,
  the 680–790 Hz line resonance, and the absolute-level checks.
- `tests/validate_spectrum.py` — shape checks against the digitised SwRI spectra (7 PASS /
  3 WARN / 6 FAIL; `docs/spectral_validation.md`).
- `tests/uncertainty_budget.py` — the ±6 dB level uncertainty budget (`docs/validation.md` §8.10).
- `tests/test_total_level.py` — tonal+broadband power summation and CLI/studio total-level fields.
- `tests/render_all.py` — re-renders the four demo WAVs in `out/` and writes `out/manifest.json`.
- `tests/check_audio.py` — 55 checks on those WAVs (format, no clipping, DC, level vs `spl_ref`, rpm ramp, firing-order peak, sha256).
- `tests/audit_network.py`, `tests/fdtd_crosscheck.py` — standalone numerical audits:
  reciprocity/passivity residuals of the assembled network, and the frequency-domain network
  vs an independent 1-D time-domain finite-volume solver (≤ 3.6 % / 3.3° over 50–1500 Hz).
- `tests/recalibrate.py` — re-runs the stock recalibration table (`tests/recalib_report.txt`),
  the source of the tables in `docs/recalibration.md`.
- `tests/check_presets.py` — loads every preset, analyzes 6000 rpm WOT, and checks that no
  preset comes out quieter than stock at that point (its own note: "a sign of a broken
  geometry chain") and that the metadata keys are present.
- `tests/damp_diag.py`, `damp_diag2.py`, `load0_scan.py`, `loss_scan.py`, `mode_scan.py`,
  `resonance_diag.py`, `tune_hpipe.py` — standalone diagnostic scripts (modal peaks, pipe
  resonance, damping and load-0 scans). They print tables and are not assertions.

## Further reading

- `docs/physics.md` — conventions, equations, network formulation, junction-loss model,
  source model, synthesis and calibration chain.
- `docs/provenance.md` — one row per geometry and engine parameter with value, unit, source
  URL and measured / estimated / assumed status.
- `docs/validation.md` — absolute-level anchor, the `--spl-ref` constant and its uncertainty,
  shape checks, falsification tests and the open-items list.
- `docs/recalibration.md` — the stock preset knobs fitted after the sign fix, with the
  before/after tables.
- `docs/audit_numerics.md` — numerical audit: the admittance sign error, the time-domain
  cross-check, passivity/reciprocity residuals, the radiation-fit shortfall.
- `docs/research/branch3_exterior_intake.md` — design study for the ground reflection,
  directivity and intake tract, with the implementation record (§8: measured effect, the intake
  damping defect and `R_ser` fix, the corrected Levine & Schwinger expression, the wiring).
- `research/` — the underlying notes with per-measurement URLs.
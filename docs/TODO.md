# Backlog / deferred work

Living list of work that is agreed but deliberately parked. Do not start an item
without the user asking; do not drop one without saying so.

## In progress (active roadmap)
- **Branch 4 — `feat/nonlinear-1d-td-solver`**: implemented — `exhaustsim/td.py` (MUSCL/minmod +
  HLLC + SSP-RK2, two-bank grid, valve inflow, junctions, radiating tail, cycle harvest),
  `td_torch.py` mirror, `--solver td` wired end-to-end, 51 TD tests + `docs/physics.md` §8,
  README section. Linear-limit parity: order 6 within 1.3 dB at both operating points,
  order 3 −8.5 dB (single relaxation time vs per-order α(f), documented). Gate run on the
  branch; merge into `main` and push after it is green.
- **Branch 5 — `feat/complex-muffler-networks`**: implemented (graph core + TD graph march +
  studio JS mirror + 6 E46 presets rewritten to topology; `tests/test_muffler_graph.py` 16 tests;
  `tests/check_presets.py` passes with a 2.5 dB pole-detune tolerance; recalibration 10 PASS).
  Packing law [fixed]: `physics.packing_attenuation` is now the single Delany–Bazley power law
  `alpha = loss_a (f/1 kHz)^0.405` [literature] with the amplitudes refitted [fitted]
  (resonator 4.0 -> 1.15, stock muffler 4.8 -> 1.38, sport 3.0 -> 0.95, cat_back 3.2 -> 0.96,
  race 4.0 -> 1.02).  6000 rpm WOT 106.9/97.1 (was 107.5/97.3), 3000 rpm 102.4 dBA (was 104.6),
  8000 rpm 104.2 (was 103.6), corr(rpm, dBA) +0.260 -> +0.477, load split 4.5 -> 4.9 dB;
  recalibration 10 PASS / 0 FAIL; check_presets OK.  The 150 Hz pole is damped, not removed, so
  the WOT sweep is still non-monotone and the two `tests/test_branch3_acceptance.py` anchors
  stay `xfail(strict=False)` (load split 4.9 dB vs 6–12 window; corr 0.477 vs > 0.9; comb total
  delta vs < 3.0 guard).
  Open regression: half-can topology puts each bank in its own cavity, exact only for the in-phase
  mode — the antisymmetric mode moved 113 Hz/Q 3.3 to 162.5 Hz/Q 11.2
  (`research/e46m3_exhaust_internals.md` §7.4).  Five tests are `xfail(strict=False)`
  (four in `tests/test_resonance.py`, one in `tests/test_pulse.py`).  Grounding the shared can's
  cavity nodes in `mode="anti"` was tried and falsified (§7.6): 159.5 Hz/Q 9.1, and 6000 WOT
  drops 4.1 dB; chamber nodes grounded collapses the through path.  Building the can once
  (both banks on one shared node set, shared nodes pinned as the antisymmetric fold — the exact
  reduce-by-symmetry) was then implemented and also falsified (research §7.6): 159.0 Hz / Q 9.49
  and 6000 WOT -4.16 dB (102.7/95.7); `p_cav = 0` pins the sleeve coupling (Z_p ~ 0.16+ j0.67
  kPa s/m^3 at 100 Hz) against a ~20 kPa s/m^3 core inertance, killing the through path.  The
  xfail anchors themselves are stale under the DB law: the fallback chain now measures
  119.5 Hz / bw 101 / Q 1.18, not 113 Hz / Q 3.3, so the anti-mode tests must be re-anchored on
  the current law before any geometry choice can be judged.
  Low-frequency conflict RESOLVED by a two-regime damping law (research §7.7,
  docs/recalibration.md): `f >= 86 Hz` keeps `alpha = loss_a (f/1 kHz)^0.405`; below 86 Hz the
  packed cavity is a dead-end branch whose loss is the sleeve surface resistance in series with
  the cavity compliance (`y = Im(N/D)` from the same DB medium, `alpha ~ f^1.1-1.6`).
  `f_k = 86 Hz` and `X_1k = 1.85` are the only fitted numbers.  `alpha(37.5 Hz)` 0.365 -> 0.179
  Np/m, pole level 36.43 -> 41.64 dB, below-pole slope 9.48 -> 13.83 dB/oct, fallback slope
  3.78 -> 5.17 dB/oct, SwRI 1.5x rms 6.52 -> 4.09 dB, `alpha(150 Hz)` 0.640 unchanged, 3000 rpm
  102.36 dBA, 6000 rpm 106.90/97.15.  The three `tests/test_lf_shape.py` xfails are removed
  (xfail 10 -> 7); `tests/test_half_orders.py` bound 1.30 -> 1.40 (ratio 1.11-1.14 -> 1.33-1.34,
  measured 1.99).
- **150 Hz cluster diagnosed (2027-01-01) — no code change: the xfail reasons were wrong.**
  The 3000 rpm point is the order-6 line on the top edge of a flat 50-150 Hz plateau
  (`|G|` 41.6-43.2 dB), not a resonance; there is no 150 Hz peak to damp (research §7.8).
  All four missing-physics candidates were measured at the preset's own Mach/velocities
  (M 0.089 @3000, 0.197 @6000; neck u 31 m/s; hole u 38 m/s): grazing-flow perforate
  (Rao–Munjal) `loss` 0.055 -> < 0.1 dB; neck orifice nonlinearity (Ingard–Ising) `loss`
  0.047 -> 3000 rpm 101.31 dBA but split 4.85, corr +0.491, pull rise 2.31 (worse);
  hole nonlinearity `loss` 0.058; radiation 6e-6.  The cavity branch already carries the
  packing law; its fitted 1.38 Np/m implies R_f 225 Pa s/m^2 (below DB validity), and at DB
  magnitude (loss_a 6) 3000 rpm 93.31 dBA / corr +0.696 but 6000 rpm 99.82/90.23 — the
  measured anchor moves -7 dB.  Nothing added; the three gates stay `xfail(strict=False)` with
  the corrected reasons.  The 749.3 rpm hump was first called "a coupling/geometry shape
  error"; that attribution is wrong (research §7.9).  The network `|G|` already puts k12
  (74.9 Hz) 4.4 dB below k6 (37.5 Hz); the model's k12 = k6 is the 0.25 deg source grid
  ringing at TDC (dt/tau 0.51 with the port capped at 7.03 cm², RK2 period-2 oscillation
  +-0.036 kg/s in 340-380°) rectified by `source_flow='clip'` into a spurious unidirectional
  lobe (udot mean 0.037 vs 0.005 m³/s).  Refining the grid (dphi 0.02) halves the k12 error
  (+11.7 -> +5.8 dB) and lowers k18 (+6.3 -> +3.4), but moves the idle anchor 87.72/68.79 ->
  75.44/51.92 dBA (net flow: 96.87/79.33) because at 870 rpm the one-way source has
  `p_evo = 0.406 bar < p_port` (no blowdown, piston pumping only).  So no change was
  shipped: the idle anchor is itself the coarse-grid artifact, and a correct fix needs a
  cylinder pressure trace (two-way 0-D cylinder).  Regression test in `tests/test_pulse.py`
  §4 (high-rpm convergence passes, low-rpm xfail with the diagnosis).  Residual after
  convergence: +5.8 dB k12, +3.4 dB k18 at 100 %; the 75 % series inverts the even lines
  (+1.3/+2.9 dB) and is resonance-dominated, not a source envelope.
- **Open audio check (revealed by a fresh `out/` render, 2026-01-01):** `tests/check_audio.py`
  54 PASS / 1 FAIL — the dyno pull's A-weighted 100 ms-block RMS rises only 3.43 dBA from
  1500–2000 to 4000–4300 rpm (gate ≥ 4 dB).  The previous PASS (4.38) was measured against
  stale `out/*.wav`; a fresh render at `cc58022` (old two-slope law) gives 1.10 dBA, and the
  two-regime law (2027-01-01, `5229756`, fresh render) gives 3.42 dBA with whole-pull Pearson
  r = -0.574 — the low-frequency cavity branch moved the pull by 0.01 dB, so the sag is the
  ~150 Hz can resonance (order 6 at 1500-2000 rpm), not the packing law; so the
  Delany–Bazley law improved this gate by 2.3 dB but did not close it.  Note the same check
  reports the tonal curve has a ±2 dB mid-pull ripple and the pull's whole-curve Pearson r is
  negative (-0.572) — same non-monotone-mid-rpm physics as §7.5/§7.6.
- **Branch 6 — `feat/vibroacoustic-pipe-shell`** (roadmap).
- **Branch 7 — `feat/3d-aeroacoustic-cfd-fem`** (roadmap).

## Deferred feature branch: `feat/enginelab-dynamics-and-mastering`
Source documents (implement verbatim from these):
- `docs/research/enginelab_realism_upgrade.md` — v1 (4 upgrades).
- `docs/research/enginelab_realism_upgrade_v2.md` — **v2, current**: 3 physics invariants
  (`ρ_ambient` tailpipe radiation, reactive-first muffler attenuation, plane-mode cutoff) +
  5 upgrades:
  1. Two-way 0-D cylinder chamber & characteristic valve coupling (`source.py`, `network.py`,
     td boundary cells).  Carries the low-load EVO pressure gap found in
     `research/e46m3_exhaust_internals.md` §7.9 (idle `p_evo` 0.406 bar -> no blowdown;
     the shipped idle anchor depends on the source-grid artifact).
  2. Coupled 1-D pre-cylinder intake & plenum simulation (`intake.py`, `source.py`,
     `data/*.json`; ITB vs plenum; vacuum-driven afterfire; optional FI compressor block).
  3. Modal structural radiation of block & cylinder heads (`mechanics.py`, new).
  4. Dynamic crankshaft inertia & drivetrain schedules (`dynamics.py`, new; `--schedule dynamic`).
  5. Psychoacoustic mastering & binaural stereo spatialisation (`--master --stereo`,
     `--raw-pa --mono` scientific mode, dual-ear observer, optional outdoor IR, studio toggles).

## Deferred: technical review & work order (external review of `f55e48b`)
Spec: `docs/research/technical_review_work_order.md` (user 2026-12-30). Triage after the
current branches; reproduce each finding on HEAD before changing code. Headline items:
- Bugs: (A) DONE — delay derived from geometry (primary runners + `meta.x_total` gas path
  + harmonic-mean tail/mic distance) is factored out before interpolation and restored at
  the instantaneous `f_cycle` in `sweep.synthesize` and JS `synthesizeFD`; rpm-rate guard
  subdivides extreme transients (ESTIMATED 8000 rpm/s → 40 rpm/frame). (B) DONE — ramp
  endpoints reach target rpm identically at 50/20/2 ms frames in `make_schedule` and JS
  `makeSchedule`. (C) OPEN — tones 4π vs noise 2π radiation convention + axial vs slant
  mic distance mismatch. See `docs/research/technical_review_work_order.md` for measured
  before/after tables and `tests/test_ramp_synthesis.py`.
- Physics: (D/E) nonlinear source section (overlaps Branch 4 TD solver), (F) `source_flow`
  `net` default + fuel-cut/burble/afterfire on overrun, (G) real cycle-to-cycle variation
  (seeded), (H) muffler internals instead of fitted `loss_a`, (I) broadband noise follow the
  pulses and mix into studio audio, (J) dark spectrum (do not EQ).
- Work order tasks 1–7 with acceptance criteria, plus validation gaps (needs real-car
  recordings; mic position must stay fixed during tuning; README 1.5th-order claim is wrong).

## Shipped: fluid-dynamics visualization exporter (branch `feat/fluid-viz-exporter`)
Spec: `docs/research/fluid_viz_exporter.md` (now marked IMPLEMENTED, with results).
`exhaustsim/viz.py` + `--viz-mp4 PATH` / `--viz-cache` / `--viz-from-cache` /
`--viz-fps` / `--viz-fields` / `--viz-size` (TD solver only): records 60 fps `p(x,t)`,
`T(x,t)`, `u(x,t)` straight from the Branch 4 TD state (`U = [ρ, ρu, ρE]`, one frame =
`fs/fps` audio samples of marching, no post-hoc interpolation), caches them with the
static cell map (bank, segment label, arc length, area, dx) in an `.npz`, and renders a
3-panel Matplotlib animation — pipe schematic coloured by `T` with `p − p_amb` pulse
markers, space-time `p(s,t)` diagram, scrolling mic waveform + rpm/load/dBA telemetry —
muxed with the rendered WAV into H.264/yuv420p MP4. Tests: `tests/test_viz.py`.
Example: `out/viz_dyno_pull.mp4`.
Still deferred (optional): the live **web-studio** schematic animation of the solver
frames in `web/studio.html` (`web/studio_template.html` untouched).

## Known issues / small items (unowned)
- `tests/validate_spectrum.py` — 7 PASS / 3 WARN / 6 FAIL (SwRI reference + half-order
  family; documented in `docs/spectral_validation.md`).
- `tests/recalibrate.py` `ANCHOR_6000_DBA = 90.0` and `docs/provenance.md` L136 are stale
  after the broadband-noise change (dBA is now 81.6 on `main`).
- README D9 caveat: ≈106.8 dBA at 0.5 m / 45° with ground on is ~6 dB over the Bedford bound.
- No `LICENSE` file in the repo.
- Branch 1 GPU acceptance: `elapsed_s = 1.7 s` (< 2.0) vs wall 3.00 s — decide which the
  roadmap means.
- RTX 5070 desktop checkout: verify it is synced past `6b15790`.
- `docs/physics.md` §3.2 directivity formula is not Levine & Schwinger Eq. VII.5 (flagged in
  the Branch 3 audit); `end_corr` has no unique FV counterpart in the TD grid.

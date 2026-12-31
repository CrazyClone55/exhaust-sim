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
  Open regression: half-can topology puts each bank in its own cavity, which is exact for the
  in-phase mode but not the antiphase one — the antisymmetric mode moved 113 Hz/Q 3.3 to
  162.5 Hz/Q 11.2 (`research/e46m3_exhaust_internals.md` §7.4). Five tests are
  `xfail(strict=False)` against it (four in `tests/test_resonance.py`, one in
  `tests/test_pulse.py`). Fix is architectural: share one cavity network between the two banks.
  Second open regression (same cause family): the stock can's low-frequency cavity shunt is
  near-lossless (packing `loss_a` sits on the core flow path, the lumped cavity node has no
  dissipative term), so a whole-line quarter-wave resonance at 150 Hz makes the WOT sweep
  non-monotone — 104.6 dBA at 3000 rpm vs 97.3 at 6000 (`research/e46m3_exhaust_internals.md`
  §7.5). Two `tests/test_branch3_acceptance.py` tests are `xfail(strict=False)` against it
  (5925 rpm load split 4.54 dB vs 6–12 window; `corr(rpm, dBA)` 0.177 vs > 0.9; comb total
  delta +3.62 dB vs < 3.0 guard). Next physics task: dissipative compliance for the packed
  cavity (Delany–Bazley-type cavity resistance), then re-enable those anchors.
- **Branch 6 — `feat/vibroacoustic-pipe-shell`** (roadmap).
- **Branch 7 — `feat/3d-aeroacoustic-cfd-fem`** (roadmap).

## Deferred feature branch: `feat/enginelab-dynamics-and-mastering`
Source documents (implement verbatim from these):
- `docs/research/enginelab_realism_upgrade.md` — v1 (4 upgrades).
- `docs/research/enginelab_realism_upgrade_v2.md` — **v2, current**: 3 physics invariants
  (`ρ_ambient` tailpipe radiation, reactive-first muffler attenuation, plane-mode cutoff) +
  5 upgrades:
  1. Two-way 0-D cylinder chamber & characteristic valve coupling (`source.py`, `network.py`,
     td boundary cells).
  2. Coupled 1-D pre-cylinder intake & plenum simulation (`intake.py`, `source.py`,
     `data/*.json`; ITB vs plenum; vacuum-driven afterfire; optional FI compressor block).
  3. Modal structural radiation of block & cylinder heads (`mechanics.py`, new).
  4. Dynamic crankshaft inertia & drivetrain schedules (`dynamics.py`, new; `--schedule dynamic`).
  5. Psychoacoustic mastering & binaural stereo spatialisation (`--master --stereo`,
     `--raw-pa --mono` scientific mode, dual-ear observer, optional outdoor IR, studio toggles).

## Deferred: technical review & work order (external review of `f55e48b`)
Spec: `docs/research/technical_review_work_order.md` (user 2026-12-30). Triage after the
current branches; reproduce each finding on HEAD before changing code. Headline items:
- Bugs: (A) remove the ~11 ms acoustic delay before interpolating harmonics in
  `sweep.synthesize` (+ JS `synthesize`), (B) ramp endpoints never reach target rpm
  (`make_schedule` `endpoint=False` + JS `makeSchedule`), (C) tones 4π vs noise 2π radiation
  convention + axial vs slant mic distance mismatch.
- Physics: (D/E) nonlinear source section (overlaps Branch 4 TD solver), (F) `source_flow`
  `net` default + fuel-cut/burble/afterfire on overrun, (G) real cycle-to-cycle variation
  (seeded), (H) muffler internals instead of fitted `loss_a`, (I) broadband noise follow the
  pulses and mix into studio audio, (J) dark spectrum (do not EQ).
- Work order tasks 1–7 with acceptance criteria, plus validation gaps (needs real-car
  recordings; mic position must stay fixed during tuning; README 1.5th-order claim is wrong).

## Deferred feature: fluid-dynamics visualization exporter
Spec: `docs/research/fluid_viz_exporter.md` (user 2026-12-30). `exhaustsim/viz.py` +
`--viz-mp4 out/pull.mp4`: record 60 fps `P(x,t)`, `T(x,t)`, `u(x,t)` from the Branch 4 TD
solver plus mic waveform/spectrogram; render a 3-panel Matplotlib animation (temperature /
shock schematic, x-t wave diagram, scrolling waveform + rpm/load/dBA telemetry) muxed with
the WAV into an MP4; animate real pressure-wave colormaps in the `web/studio.html` schematic.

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

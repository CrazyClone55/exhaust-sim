# Backlog / deferred work

Living list of work that is agreed but deliberately parked. Do not start an item
without the user asking; do not drop one without saying so.

## In progress (active roadmap)
- **Branch 4 — `feat/nonlinear-1d-td-solver`**: nonlinear quasi-1-D Euler FV solver
  (`exhaustsim/td.py`: MUSCL/minmod + HLLC + SSP-RK2, full two-bank grid, valve inflow,
  node junctions, radiating tailpipe) wired behind a `--solver td` backend switch, with the
  validation suite from `docs/research/branch4_nonlinear_td.md` §8/§9 (Sod tube, order of
  accuracy, conservation, positivity, linear-limit parity vs the FD network, periodicity,
  convergence study, GPU/numpy parity, perf).
- **Branch 5 — `feat/complex-muffler-networks`** (roadmap).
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

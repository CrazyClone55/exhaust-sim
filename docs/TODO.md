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
  Cost of the DB law on the low-frequency gates (research/e46m3_exhaust_internals.md §7.6):
  low-frequency packing attenuation is 3–4x the old law at 19–38 Hz, so the can+tailpipe pole at
  37.5 Hz is over-damped — pole prominence 12.4 -> 9.9 dB, order-6 at 749.3 rpm 9.90 -> 6.42 dB,
  below-pole slope 12.38 -> 9.48 dB/oct (window 10.5–14), legacy fallback chain 6.15 -> 3.78
  dB/oct (window 5–9.5), and the measured SwRI 1.5x series residual at 749.3 rpm 100 % worsens
  5.71 -> 7.8 dB rms (gate 6.0).  Three `tests/test_lf_shape.py` tests are `xfail(strict=False)`
  against this.  Remaining physics task: a two-regime damping law (or cavity dissipation beyond a
  1-D duct attenuation law) calibrated against the 749.3 rpm measured series, the 3000 rpm hump
  and the 6000 rpm WOT level together.
- **Open audio check (revealed by a fresh `out/` render, 2026-01-01):** `tests/check_audio.py`
  54 PASS / 1 FAIL — the dyno pull's A-weighted 100 ms-block RMS rises only 3.43 dBA from
  1500–2000 to 4000–4300 rpm (gate ≥ 4 dB).  The previous PASS (4.38) was measured against
  stale `out/*.wav`; a fresh render at `cc58022` (old two-slope law) gives 1.10 dBA, so the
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

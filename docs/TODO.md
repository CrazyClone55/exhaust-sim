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
  negative (-0.572) — same non-monotone-mid-rpm physics as §7.5/§7.6.  **Diagnosed
  2027-01-01** (`docs/research/load_law_diagnosis.md`): the sag and the 8000 rpm load-sweep
  gate are one cause — the mdot-proportional acoustic resistance in the primary→collector
  legs (71 % of R_ac at 8000 WOT); the "150 Hz can resonance" reading was a flat plateau and
  the cooling-length hypothesis is falsified (−0.11 dB).  Still open pending the owner
  decisions recorded there; current measured rise 2.91 dBA (unweighted −8.34 dB).
- **Branch 6 — `feat/vibroacoustic-pipe-shell`** — DONE, merged into `feat/complex-muffler-networks`
  (`27bf47b`, 2027-01-01): `exhaustsim/shell_vib.py`, `sim.shell`, `docs/physics.md` §9.
  Shell acceptance deltas at the 4-8 kHz band: ti +1.132 dB, mild +0.186 dB.
- **Branch 7 — `feat/3d-aeroacoustic-cfd-fem`** — Phase 0/1a DONE, merged (`8d99490`):
  `exhaustsim/mesh3d.py`, `exhaustsim/lbm3d.py`, `assets/e46m3_stock_*.stl`.  Phase 1b
  (flow -> acoustics coupling) still open; see the Branch 7 notes.

## Feature branch: `feat/enginelab-dynamics-and-mastering` (Upgrades 1-5 slice 1 ALL LANDED, merged into `feat/complex-muffler-networks` 2027-01-01)

Post-merge fixes on the branch (all measured, 398 passed / 9 xfailed after them): the two
shell fixtures gained the stock `engine.intake` block so the fixture-pair contract holds;
the `tests/test_shell_vib.py` legacy-frame pin was re-baselined (the 0-D cylinder source
replaces the analytic blowdown source: frame rms 0.4935 -> 0.5173, +0.40 dB); the two
`tests/test_dynamics.py` schedule digests were re-pinned for the closing-sample fix; and
`exhaustsim/master.py` gained a 20 Hz one-pole DC blocker after the make-up gain (the
asymmetric tanh pair left 3.8e-3 FS on `out/dynamic_shifts.wav`).  Slice-2 gaps per
upgrade are listed in `docs/research/enginelab_upgrade{1..5}_notes.md`.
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
     **Slice 1 landed 2027-01-01** (status at the end of this section).

**Status (2027-01-01) — Upgrade 1, two slices landed: one-way 0-D finite cylinder chamber
(+ physical load law).**  `docs/research/enginelab_upgrade1_notes.md`. New
`exhaustsim/cylinder0d.py` (numpy only) is the default source
(`engine.source_model = "cylinder0d"`, `"legacy"` keeps the placeholder pulse) and is mirrored
in `web/studio_template.html` (`web/ref.json` re-baselined; parity OK).
* **Slice 1 — chamber.** The pulse (blowdown, reversion, piston pumping, port temperature,
  residual fraction) comes from a 720° cycle: preset crank kinematics, Wiebe burn, bidirectional
  choked/subcritical nozzle flow on `cam_lift_fn_array` area (capped at the port), residual
  fixed point.  Grid-converged at 749.3 / 870 rpm (dphi 0.25 vs 0.02 within 0.01 dB); the S7.9
  k12 error +11.7 → +5.9 dB and the low-rpm xfail in `tests/test_pulse.py` is retired.
* **Slice 2 — load law.** Charge = intake air the throttle passes: `x_man S(rpm) = A_thr
  psi(x_man)` on the Willans line of the preset's `torque_nm`, floored at the closed-throttle
  idle area (`IDLE_OPEN_GAIN` 1.63 [fitted] to the phone idle 63.5 dBA; x_man 0.359 = 0.36 bar
  idle manifold vs ~0.35 measured); `x_man == 1` at load 1, so the WOT charge is bit-identical.
  Combustion efficiency `eta = 0.3934 (1 - X_res)` (0.3934 [fitted] → 6000 WOT T_evo 1150 K),
  zero at `X_res >= 0.55` and outside phi 0.5–1.8 [literature].  Overrun (`load <= 0.02`,
  > 1.5x idle rpm) cuts the injector: a motoring gas pump, `p_evo` 0.145–0.188 bar below the
  port, `T_port` the [fitted] 450 K floor.  Idle is a fired closed-throttle cycle: `x_res`
  0.207, eta 0.312, `p_evo` 1.10 bar = 1.08x port.
* **Anchors:** idle 870/0 **63.60 dBA / 82.32 dB SPL** (measured 63.5, in the 60–75 band; was
  55.41 after slice 1, 68.79 legacy artifact); 749.3/1.0 108.82/85.13; 683.7/0.75 105.34/82.50;
  3000/1.0 114.09/100.31; 6000/1.0 107.10/97.02 (= measured 107.5/97.2); 8000/1.0 108.64/103.98;
  8000/0.0 **90.81 dBA, 13.2 dB below WOT**; 5925/0.0 98.49/91.48 (+1.5 dB(A) of the 90 dBA
  anchor); 5925 WOT − load-0 split 5.27 dB (was 7.69); `corr(rpm, dBA)` 0.440 → 0.526 (gate
  > 0.9, fails for both).  Network-only anchors unchanged (pole 41.64 dB, slope 13.83 dB/oct);
  SwRI 1.5x family rms 5.72 → **5.61 dB** (gate 6.0).
* **`tests/recalibrate.py`: 9 PASS / 1 FAIL** (was 7 / 3; report regenerated).  Idle band PASS
  63.6, 8000 load-0 split PASS 13.2 dB; the load sweep FAILs on **8000 rpm load 0.5 = 108.7 dBA**
  (+3.1 dB worst fall to WOT): the network's 400 Hz (order-6) gain rises 7.7 dB as load falls
  through `cooling_length(mdot_bank)` and sits on a sharp temperature-dependent feature
  (`|G_sym|` moves 19.5 dB between `mdot` 0.1163 and 0.1384) — calibrated at WOT flows only.
  Not tuned away; needs a measured partial-load level at high rpm or the two-way coupling.
* **Tests:** `tests/test_cylinder0d.py` now 12 tests (throttle charge, overrun motoring pump,
  dilution monotonicity + limits, charge/EVO ordering over load); the two idle/load-0
  `xfail(strict=False)` in `tests/test_abs_level.py` **retired (pass)**; the 7000 rpm broadband
  xfail stays (WOT flow unchanged → `noise_k` not refitted: the trapped mass gives +3.7 / +5.4 %
  mdot at 6000 / 7000 WOT, gap 8.44 → 5.94 dB, 400–800 Hz band 89.9 vs 88.05 dB, A-wt >1.5 kHz
  share −23.1 vs −24 dB).  Full suite `pytest -q`: **270 passed, 9 xfailed** (base 255 / 8).
  Re-pins for the load law: `LINEAR_SHA` (6000 7eddfe96, 3000/0.5 86a2e36e), nissan legacy-chain
  digest 287b316d…; `test_lf_shape.py` monopole slope bound 5.0 → 4.5 dB/oct (its window ends on
  the resonance peak; 5.45 at the legacy port temperature, 4.92 at the 0-D 992 K).
* **Still open** (needs the two-way coupling / measurements, not a knob): live TD boundary-cell
  pressure at the valve, intake-side trapped mass (residual added on top of the throttle
  charge), wall heat transfer from a running wall temperature (replaces the fitted 450 K
  motoring port floor), the 8000 rpm partial-load level, refitting the broadband noise law on
  the 0-D flow, `corr(rpm, dBA)`.  See the notes file §"Open items" and §"What a full two-way
  TD".

**Status (2027-01-01) — Upgrade 2, slice 1 landed: lumped intake tract (plenum CV + throttle +
runner column + intake valve).**  `docs/research/enginelab_upgrade2_notes.md`.  New
`exhaustsim/intake0d.py` (numpy only) replaces the static `ve_curve` lookup as the charge law
(`engine.intake.model = "lumped"`, the preset default at slice 1 — *superseded by slice 2 below:
the preset default is `"static"` again*; `"static"` keeps the Upgrade 1 charge
bit-identical — `web/ref.json` deltas 0.0 dB, old `LINEAR_SHA` digests reproduce exactly).
* **Model.**  S54 = six individual throttles: per-cylinder throttle (the same Willans butterfly
  law / idle area as Upgrade 1) → plenum CV `(m, T)` of `A_r L_r` = 0.589 L → runner column
  (inertance `L/A`, quadratic wall loss, quarter-wave 286 Hz, Helmholtz 72 Hz) → bidirectional
  isentropic valve nozzle; `m_air = ∫ mdot_val dt` over IVO–IVC (reversion when `P_c > P_pl`),
  `T_ivc`/`p_ivc` from the event.  Plenum pressure is the root of `ṁ_thr t_cycle = n_drain m_air`
  (`hold_p`, deterministic for the Aitken residual loop); a dynamic CV (`periodic`/`fill_after`)
  validates it and drives lift-off.  Live `p_pl`/`x_man` feed dilution and the overrun cut.
* **Checks.**  WOT `ve` 0.987 (1500) → 1.154 (6000, ram peak) → 1.099 (8000) vs the preset
  curve (dev +0.11 at 1500, −0.07 at 4000, +0.10 at 8000 — un-fitted).  Idle `P_pl` 0.292 bar
  (hold root used in the cycle) / 0.3625 bar cycle-mean MAP of the dynamic CV (measured 0.35);
  WOT 1.008–1.013 bar (MAP 1.0002 at 6000).  Throttle snapped shut from 8000 WOT: 1.0076 →
  0.0493 → 0.0302 bar in 2 cycles → 0.0186 asymptote, in-event suction min 14.3 kPa.
  **Overrun afterfire/burble NOT implemented** (no pop, no oscillator; left open).
* **Anchors** (SPL / dBA, before → after): 870/0 82.32/63.60 → **82.92/64.53**; 749.3/1.0
  108.82/85.13 → **111.20/86.93**; 683.7/0.75 → 106.61/83.48; 3000 WOT 114.09/100.31 →
  113.64/99.89; 6000 WOT 107.10/97.02 → **107.29/96.96**; 5925/0 98.49/91.48 → 98.48/91.47;
  8000 WOT 108.64/103.98 → **107.21/102.57**; 8000/0 97.01/90.81 → 97.00/90.79 (**11.8 dB below
  WOT**, was 13.2).  Network-only anchors unchanged (pole 41.64 dB, slope 13.83 dB/oct, SwRI
  1.5x rms 5.61 dB).
* **`tests/recalibrate.py`: 9 PASS / 1 FAIL** — same gate: load sweep 8000/0.5 = 108.7 dBA
  (6.1 dB above WOT, worst fall 4.0 dB), network order-6 gain as load falls, not the intake.
  Idle band PASS 64.5 dBA (phone 63.5), 8000 load-0 split PASS 11.8 dB.
* **Tests:** `tests/test_intake.py` 8 new lumped-intake tests (plenum mass/energy closure,
  throttle-law monotonicity, ram-charging `ve(rpm)` peak, idle `P_pl`, lift-off vacuum,
  reversion, static-charge bit-identity, substep convergence of the trapped mass).  JS mirror in
  `web/studio_template.html` (`C0DI`/`c0dIntake*`), `web/build.py`, `web/ref.json` re-baselined
  with `web/ref.py`; `tests/test_js_parity.py` **PARITY OK** (0.000 / 0.213 dB).  Re-pins for
  the new charge: `LINEAR_SHA` (6000 6aa7fb9d, 3000/0.5 f28ca808), noise 5000/1.0 target
  95.7 → 96.8 dB (`mdot_bank` 0.1163 → 0.1197), legacy-lobe anchor kept on `static`
  (−27.9 dB lumped at 4000).  Full suite `pytest -q`: **278 passed, 9 xfailed** (exit 0; HEAD 270 / 9).
* **Still open:** 1-D runner per cylinder (low-rpm reversion → the preset's low-rpm `ve`,
  exact ram peak rpm), time-resolved `P_pl` inside the event fed to the cycle (dynamic CV is
  validated only), overrun afterfire/burble, wall heat transfer, the 8000 rpm partial-load
  level, `corr(rpm, dBA)`.

**Status (2027-01-01) — Upgrade 2, slice 2 landed: two-stage variable intake (resonance flap);
default flipped back to the static measured charge.**  `docs/research/enginelab_upgrade2_notes.md`
(slice 2 section).
* **Model.**  `engine.intake.flap` selects a DISA-style two-stage runner: long path
  `runner_len` 300 mm below the band, short path `runner_len_short` 250 mm from 4100 rpm
  (`flap_state`, hysteresis 3750–4100 rpm held on `prev`; both lengths [estimated]); optional
  shared airbox CV `airbox_l` (L, per-cylinder CV = `airbox_l/n_cyl`, [not published], effect
  < 0.002 ve).  JSON keys: `flap`, `runner_len_short_mm`, `flap_open_rpm`, `flap_close_rpm`,
  `airbox_l`; mirrored in the JS (`c0dFlapState`, `c0dIntakeTract`).  Sources: the resonance
  flap is documented for the **M52TU/M54** (BMW ST036/ST055, Pelican: closed < 3750 rpm, open
  ≥ 4100 rpm [literature]), the **S54** has six ITBs on a fixed airbox and no flap in the MS
  S54 DME document — so the mechanism is an engine option, the stock preset ships `flap: false`.
* **Result (no static override, no fitting).**  `ve` peak 6000 rpm single runner (1.154) /
  6500 rpm with flap (1.135) vs 4900 rpm measured; `max|dve|` 2000–7500 rpm **0.0725** both
  (target ≤ 0.04); torque peak 371.3 N·m (flap 362.3) @ 5500 vs 365 @ 4900.  Geometry alone
  cannot meet the target → **default is `model = "static"` again** (`data/e46m3_stock.json`),
  `model = "lumped"` + `flap: true` stays available as the opt-in physics path.
* **Anchors** (SPL / dBA) return to the Upgrade 1 baseline bit-for-bit: 870/0 82.32/63.60; 749.3/1.0
  108.82/85.13; 3000 WOT 114.09/100.31; 6000 WOT 107.10/97.02; 5925/0 98.49/91.48; 8000 WOT
  108.64/103.98; 8000/0 97.01/90.81.  Network-only anchors unchanged (pole 41.64, slope 13.83,
  SwRI 5.61).
* **Gates:** `tests/recalibrate.py` **9 PASS / 1 FAIL** (same load-sweep gate: 8000/0.5 = 108.7
  dBA, worst fall 3.1 dB 0.75 → 1.0; idle 63.6 dBA PASS, 8000 load-0 split 13.2 dB PASS);
  `tests/test_js_parity.py` **PARITY OK** (new variant "lumped intake tract + resonance flap",
  tonal Δ 0.000 dB); `web/build.py` + `web/ref.py` re-baselined (reason: intake default back to the
  measured charge); `tests/test_intake.py` +4 tests (flap states/hysteresis, ve continuity
  across the switch, peak-rpm pin, default-selection pin); `tests/test_cylinder0d.py` lumped
  block now explicit `intake_model="lumped"`.  Re-pinned on the restored charge:
  `LINEAR_SHA` back to the pre-Upgrade-2 digests (6000 `7eddfe96…`, 3000/0.5 `86a2e36e…`),
  `tests/test_noise.py` 6000 WOT target back to 95.7 dB (0.1163 kg/s).  Full suite `pytest -q`:
  **282 passed, 9 xfailed** (278 at slice 1 + 4 new intake tests), exit 0 (`/tmp/gate_el2b.txt`).
* **Still open:** 1-D runner waves (ram peak rpm, low-rpm collapse), a real two-duct DISA
  network instead of a length step, time-resolved `P_pl`, real S54 cam/airbox geometry.

**Status (2027-01-01) — Upgrade 3, slice 1 landed: engine-block / cylinder-head structural
radiation (`exhaustsim/mechanics.py`, default ON).**  `docs/research/enginelab_upgrade3_notes.md`.
* **Model.**  Per-cylinder force `A_p [p_cyl(theta) - p_amb] + m_recip r omega^2 (cos theta +
  lam cos 2 theta)` from the converged 0-D cycle (closed phase re-integrated with the same Wiebe,
  open phase from `cyc["p_cyl"]`) plus the gas torque `(p - p_amb) dV/dtheta`; 16-mode block +
  head + pan bank (2 rigid, 2 bend, 2 tors, 4 side-wall, 4 head, 2 pan) with frequencies from
  plate / beam / thin-wall torsion formulas, 1-3 % `[estimated]` damping; `H(f)` = the Branch-6
  `shell_vib.modal_transfer` form (`mechanics.modal_transfer`); radiation chain `sigma` →
  `Pi_rad` → `p_rms` (2π half-space, `exterior.tail_factor` ground pattern) → `1/r` and `exp(-i k r)`
  at r = 4.910 m (block centre = `x_total + mic.dist`).  Firing phases reused from
  `source.bank_tdc` (1-5-3-6-2-4, 120°).  `m_recip` 0.483 kg and all structure masses/thicknesses
  are `[estimated]` except the S54 cast-iron block ≈ 48 kg `[literature]`.  No fitted gain.
* **Result.**  Block-only vs tailpipe at the mic: **−30 dB at 3000 WOT, −15.6 dB at 6000, −21.7 dB
  at 8000 WOT, −8.7 dB at idle** (870/0) — block share largest at idle, as in the literature.
  Total SPL / dBA: 870/0 80.01/63.68; 749.3/1 108.68/85.11; 3000 WOT 114.16/100.41; 6000 WOT
  107.31/97.59; 8000 WOT 109.06/104.37; 5925/0 98.50/91.50; 8000/0 96.64/90.61.  Idle SPL drops
  2.3 dB (block 3.83 m further → 43.5 Hz firing line near antiphase: a geometric comb, dBA +0.08).
  Silence exact: `force_scale = 0` or a zero force trace gives `np.all(p == 0.0)`.
* **Integration.**  `--mech-nvh` / `--no-mech-nvh`, `sim.mech_nvh.on`, added in the same complex
  harmonic domain as exhaust + intake (phase-coherent, before mastering/envelope).  TD path scales
  the force with `amplitude_scale`.  JS mirror `mechFrame` in `web/studio_template.html`
  (rebuilt `web/studio.html`), `web/ref.json` re-baselined, `LINEAR_SHA` + the Nissan analyze
  digest re-pinned; the tests that pin exhaust-only identities (pulse / half-orders / lf-shape /
  td-warm-start / graph side branch / harnesses) now switch `sim.mech_nvh.on = false` explicitly.
* **Gates.**  Full suite `pytest -q`: **297 passed, 9 xfailed**, exit 0 (`/tmp/gate_el3.txt`)
  (282 + 15 new `tests/test_mechanics.py`); `tests/recalibrate.py` **9 PASS / 1 FAIL** (same
  load-sweep gate as before).
* **Still open (slice 2):** the 0-D charge peaks at 30 bar at TDC vs 60-80 bar literature (force
  ~2× low, block level likely ~6 dB low; fuel cut does not silence the block); rigid-body modes
  should radiate as dipoles (σ ∝ (ka)⁴) — the compact monopole law over-predicts the idle rigid
  share by ~12 dB; global bend/tors modes land at 2.4-8 kHz vs 150-600 Hz reported for inline-6
  blocks (thin-wall box section ignores crank/bearing compliance); combustion-excitation
  variability, structure → tailpipe re-radiation, engine-bay shielding.

**Status (2027-01-01) — Upgrade 4, slice 1 landed: crank-speed dynamics
(`exhaustsim/dynamics.py`, `--schedule dynamic`).**
`docs/research/enginelab_upgrade4_notes.md`.
* **Model.**  `J_eff domega/dt = sum_b T_gas(phi - phi_tdc,b; rpm, load) - T_fric(rpm) -
  T_load(omega, gear, ...)`, `J_eff = 0.125 kg*m^2` (0.090 DMF **[estimated]** from the
  measured 11.0 kg S54 part + 0.035 rotating **[estimated]**), `T_fric` = the Upgrade 2
  Chen-Flynn FMEP `0.97 + 0.15x + 0.05x^2` bar **[estimated]** (29.4 N*m at 870, 138.7 at
  8000 rpm).  Crank marched at 0.25 deg on an (rpm, load) `GasTorqueMap` (11 x 3 = 33 0-D
  cycles, ~15 s; Catmull-Rom in angle, trace refreshed every 5 deg, phase never wrapped).
  Interpolation error vs a 4x finer cycle: 0.26 N*m rms at 870/0 (0.14 % of the 187 N*m
  p-p ripple), 0.28 N*m at 3000/1.  Energy residual 1.0 J / 11.2 kJ (0.5 s pull), 5.4 J /
  452 kJ (shift render).
* **Idle (870 rpm, stock DMF).**  Mean 870.08 rpm, **47.8 rpm p-p inside each firing
  interval** (+-2.7 %), f_mod 43.3 Hz = 3/rev, FM index 0.055 at the firing harmonic; net
  change between successive firing instants **0.00 rpm** — no lope from the 0-D map +
  stock flywheel (honest: the real S54 idles smooth).  `--flywheel light` (J 0.070):
  80.0 rpm p-p, FM index 0.092.
* **Transients.**  3->4 upshift at 7504 rpm, 80 ms ignition cut at load 0: -9680 rpm/s
  (friction-only prediction -9684), sync to 5527 rpm; 4->3 downshift 5593 -> 7594 rpm by
  the rev-match blip.  `--events JSON` = idle/hold/pull/lift/upshift/downshift (+ aliases),
  `--dyno-pull`, `--cut-ms`, `--sync-ms`, `--j-scale`, `--flywheel`, `--dyn-fast`;
  `--schedule-json FILE` writes the emitted frame schedule (+ `fine` 0.5 ms rpm trace).
* **JS mirror: none needed.**  The Python side integrates omega(t) and emits the standard
  20 ms frame schedule the studio already consumes; `sweep.render` attaches `fine` to
  `FrameData` and `synthesize()` integrates the harmonic phase from it (no aliasing of the
  43 Hz ripple by the frame grid; byte-identical when `fine` is absent).  Studio gains a
  *Dynamic (import JSON)* schedule mode that only loads `out/dynamic_pull.json`.
  Existing schedules/digests untouched (`tests/test_dynamics.py` pins md5 of idle/dyno/
  gears/json `make_schedule` output; the four pre-existing renders keep their sha256).
* **Renders.**  `out/dynamic_pull.wav` (6.8 s, 870 -> 8005 -> 2839 rpm, 109.2 dB / 97.4
  dBA), `out/dynamic_shifts.wav` (5.25 s, 3000 -> 7708 -> 2738 rpm, 107.6 dB / 99.6 dBA),
  `out/dynamic_summary.csv` via `tests/dynamic_summary.py`.
* **Still open (slice 2):** drivetrain compliance (2-DOF crank-clutch-vehicle), DCT clutch
  pressure/slip instead of the kinematic sync ramp, aero variants and a real trap-speed
  check of the vehicle load model, ISC throttle-based idle instead of the speed-hold gain,
  and the 0-D WOT torque gap (210 vs 365 N*m) that keeps pull acceleration ~40 % low.

**Status (2027-01-01) — Upgrade 5, slice 1 landed: `--master --stereo` (psychoacoustic
mastering + dual-ear stereo observer).**  `docs/research/enginelab_upgrade5_notes.md` (115
lines).  New `exhaustsim/master.py` (NumPy only, deterministic), `exhaustsim/stereo.py`,
`tests/test_master.py` (10), `tests/test_stereo.py` (7).
* **Default.**  Ordinary WAV renders are `--master --stereo` on (`argparse` default `None`,
  resolved in `cmd_sweep`: `mono_flag = --mono or --raw-pa` forces both off, `--raw-pa` also
  zeroes the reverb).  `--raw-pa --mono` == `--no-master --no-stereo` byte for byte; the raw
  idle sha256 and the JS/spectral parity gates are unchanged.
* **Chain.**  reverb (wet 0.12, 5-tap documented early-reflection IR, unit energy) -> low
  shelf (RBJ biquad 100 Hz +4 dB slope 0.70) -> capsule saturation (C1 tanh knee 115 dB SPL,
  asymptote 118) -> 2:1 compressor (thr 112 dB SPL, 50 ms / 120 ms, stereo-linked) -> +8 dB
  make-up -> 20 Hz DC blocker -> linked peak trim 0.98 FS.  Constants labelled in the notes ([spec] /
  [estimated] / [literature]); measured detector bias 1.271x mean square (+1.044 dB).
* **Measured (mastered stereo files).**  `dyno_pull` rms -21.58 -> -15.24 dBFS, peak
  -11.01 -> -5.77, crest 10.57 -> 9.47 dB; `gears_2_3` -23.14 -> -16.11, crest 11.97 ->
  11.29; `wot_rpm_steps` -20.62 -> -14.40; `idle` -52.00 -> -42.53.  No peak guard fired
  (loudest sample -3.69 dBFS).
* **Stereo.**  Two observer positions 0.18 m apart (L y 0.81 / R y 0.99 m), each ear gets
  its own `r/c`, `1/r`, `ka` and Miki ground reflection from every tailpipe — no panning.
  `dyno_pull`: ILD +0.687 dB (left louder), ITD -8.87 samples (-184.8 us), ncc 0.982;
  geometry predicts -3.72 samples per nearest tip; `--ear-spacing 0` -> identical channels.
* **Studio.**  `chkMaster`, `chkStereo`, `numEarSpacing`, `numReverb` + JS `masterChain`;
  `web/studio.html` rebuilt; `tests/test_js_parity.py` green.
* **Gates.**  `check_audio.py` 114 passed / 1 failed: the preset-sha FAIL is fixed (stale
  manifest regenerated), the remaining FAIL is the pre-existing dyno-pull A-weighted rise
  (2.82 dBA mastered vs the 4 dB gate; raw model 2.13 dBA — not a mastering regression).
  Full suite: see the latest `/tmp/gate_el5.txt`; `tests/recalibrate.py` 9 PASS / 1 FAIL.
* **Still open (slice 2):** HRTF / head-shadow (pinna, ~1.5 kHz+ ILD, torso) — the ILD is
  only 0.1-0.9 dB; head orientation (ears currently on the tailpipe axis); reverb IR
  independent of `sim.mic.dist` and per-channel; a true LUFS meter; re-tuning `COMP_MAKEUP_DB`
  per render class; the 0-D mid-pull tonal ripple that keeps the dyno rise gate red.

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

## Shipped: slice-2 round 1 (2027-01-01, merged into `feat/complex-muffler-networks`)
- **HRTF head shadow (Upgrade 5 slice 2, DONE, default ON with stereo)** — Brown & Duda
  rigid-sphere head-shadow shelf per ear + Woodworth arc delay, no fitted constant;
  `--hrtf/--no-hrtf`, `info["stereo"]["hrtf"]`, JS mirror + `chkHrtf`;
  `docs/research/hrtf_notes.md`.  `dyno_pull` octave-band ILD 1 k 0.83 → 1.82,
  4 k 3.49 → 6.76, 8 k 1.81 → 5.29 dB; ITD −185 → −224 µs.  `--raw-pa --mono` sha256
  unchanged, `--no-hrtf` = slice 1, `--ear-spacing 0` bit-identical.
- **Intake (induction) broadband noise (DONE, opt-in, default OFF)** —
  `exhaustsim/intake_noise.py` (airbox-mouth dipole from the intake0d cycle, Helmholtz
  58.69 Hz + runner 267.22/534.43 Hz colouring, firing-order envelope), `--intake-noise`;
  `K_INTAKE` 0.07957 [fitted] once to the pass-by anchor; enabling lifts 6000/1
  +1.19 dBA and 8000/1 +1.46 dBA, outside the ±1.5 dB anchor band, so the preset keeps it
  off.  `docs/research/intake_noise_notes.md`.
- **Physical catalyst monolith (work-order task 6, DONE as an option, default OFF)** —
  `exhaustsim/monolith.py`: Kirchhoff/Tijdeman narrow-channel propagation through two
  110 × 120 mm 400 cpsi bricks per bank (NGK 6.5/400 [literature], no fitted constant);
  `cat.model = "monolith"` vs shipped `"lossy_pipe"`.  Monolith gives 6000/1 107.85/97.55,
  8000/1 109.01/104.31, 3000/1 113.96/100.17 but 5925/0 98.50/91.50 → 101.93/94.83 (gate
  fails), second-exhaust check −2.4 dBA without refit (fitted pipe −0.3 dBA);
  `docs/research/catalyst_monolith_notes.md`.  Brick parameters are in all 8 presets;
  flipping the default is an owner calibration decision.
- **Load-law diagnosis (DONE, docs only)** — `docs/research/load_law_diagnosis.md`: the
  8000 rpm load-sweep gate and the `dyno_pull` A-weighted rise (2.91 dBA) are one cause,
  the mdot-proportional acoustic resistance in the primary→collector legs (71 % of
  R_ac at 8000 WOT).  The cooling-length hypothesis is falsified (−0.11 dB).  No code or
  gate changed; owner decisions listed (pc-junction R_ac convention, flow-independent
  damping exclusion, gate (v) specification).

## Known issues / small items (unowned)
- `tests/validate_spectrum.py` — 6 PASS / 2 WARN / 8 FAIL on the 0-D cylinder default
  (7 / 1 / 8 on `source_model="legacy"`; SwRI reference + half-order family; documented in
  `docs/spectral_validation.md`). `tests/recalibrate.py` 9 PASS / 1 FAIL (the 8000 rpm
  partial-load level: load 0.5 sits 4.5 dB above WOT; `docs/recalibration.md` §"Upgrade 1").
- `tests/recalibrate.py` `ANCHOR_6000_DBA = 90.0` and `docs/provenance.md` L136 are stale
  after the broadband-noise change (dBA is now 81.6 on `main`).
- README D9 caveat: ≈106.8 dBA at 0.5 m / 45° with ground on is ~6 dB over the Bedford bound.
- No `LICENSE` file in the repo.
- Branch 1 GPU acceptance: `elapsed_s = 1.7 s` (< 2.0) vs wall 3.00 s — decide which the
  roadmap means.
- RTX 5070 desktop checkout: verify it is synced past `6b15790`.
- `docs/physics.md` §3.2 directivity formula is not Levine & Schwinger Eq. VII.5 (flagged in
  the Branch 3 audit); `end_corr` has no unique FV counterpart in the TD grid.

# exhaust-sim: technical review and work order

> **Status: DEFERRED** (user 2026-12-30: "more instructions on how to improve, save for later").
> External review of commit `f55e48b` (main, before the Branch 1-3 merges and before Branch 4).
> Treat as a work order to be triaged after the current roadmap branches; several items are
> already planned (D/E = Branch 4 nonlinear TD solver; F/G = Branch 2 overrun/variation;
> I = noise work). Reproduce each finding on the current commit first and say so if already
> fixed.

The linear duct solver is sound, but the output will not yet sound like a real E46 M3. The gaps are the source physics, cycle variation, noise and muffler model, plus two synthesis bugs.

This review covers commit `f55e48b` of CrazyClone55/exhaust-sim, a project still in development. Treat missing features as roadmap items, not regressions. Findings come from reading the core code, running the tests (115 pass) and separate numerical experiments. Nobody has compared the audio with a real car.

## Rules for the agent

1. Reproduce each finding on the current commit before changing code. Skip anything already fixed or planned, and say so.
2. Do not tune constants to make a test, table or spectrum look right. If a physical change makes the output worse, report it.
3. Label every parameter as measured, estimated or fitted. Never present a fitted value as a prediction.
4. Keep the Python core and the JS core in `web/studio_template.html` in step. Rebuild with `web/build.py` and run `tests/test_js_parity.py`.
5. Make one task per commit, with before and after numbers. Ask the project owner before changing the solver architecture (task 7).
6. Update stale docs in the same commit as the behaviour they describe.

## Findings

All figures use the stock E46 M3 preset. WOT means load 1.0.

### Bugs

**A. Frame interpolation corrupts the upper harmonics** (`sweep.synthesize`). Complex amplitudes are interpolated linearly between frames. Their phase includes the acoustic delay from port to mic, so it rotates quickly as rpm changes. Factoring out a fixed 11 ms delay before interpolating, then restoring it, cuts the error by about 16 dB at 20 ms frames.

Error relative to signal on a 1500–2800 rpm ramp over 1 s, against a 1 ms reference:

| Frame step | Method | 500–1000 Hz | 1–2 kHz | 2–4 kHz |
| --- | --- | --- | --- | --- |
| 50 ms (studio default) | current | −13.6 dB | −7.2 dB | −3.2 dB |
| 50 ms (studio default) | delay removed | −35.4 dB | −28.4 dB | −20.3 dB |
| 20 ms (CLI default) | current | −28.0 dB | −20.7 dB | −12.1 dB |
| 20 ms (CLI default) | delay removed | −43.9 dB | −36.8 dB | −28.3 dB |

**B. Ramps never reach their target rpm** (`sweep.make_schedule`). Segments use `endpoint=False`, and the closing sample repeats the previous rpm. A 1500–2800 rpm ramp at 50 ms ends at 2735 rpm and is flat for its last frame. The rpm curve therefore depends on the frame step. Check the JS `makeSchedule` for the same fault.

> **Fixed (branch `fix/review-ramps-delay`, task 1).** Reproduced at `cb0d910` (50 ms ramp ended at 2735.0 rpm). Both `sweep.make_schedule` and JS `makeSchedule` (rebuilt `web/studio.html`) now place sample `k` at `t0 + k·dur/n` and the closing sample at `t0 + dur` with the segment's target value; the JS `"exp"` shape branch that Python had was added at the same time. A 1500–2800 rpm / 1 s ramp ends at 2800.0 rpm at 50, 20 and 2 ms and matches `1500 + 1300·t` to 1e-8 at every sample; frame counts 21 / 51 / 501, `sched_pull_shift` 379 and the stock `out/` renders are unchanged. See the measured interpolation table below for task 2.

> **Fixed (branch `fix/review-ramps-delay`, task 2).** Verified on this branch against a 1 ms reference (stock preset, 48 kHz; error = band error energy / reference band energy, 500–1000 / 1–2000 / 2000–4000 Hz; "before" = old linear interpolation on the same frames, "after" = delay factored out with the derived τ and the rpm-rate guard). Absolute levels differ slightly from the review table (the reviewer used commit `f55e48b` and a different reference construction), so reproduction is qualitative; the task acceptance target is met:
>
> | Ramp | Frames | Before 0.5–1 k | Before 1–2 k | Before 2–4 k | After 0.5–1 k | After 1–2 k | After 2–4 k |
> | --- | --- | --- | --- | --- | --- | --- | --- |
> | 1500–2800 rpm, 1 s, 50 ms | 21 | −9.6 | −6.7 | −12.9 | −21.7 | −17.9 | −18.6 |
> | 1500–2800 rpm, 1 s, 20 ms | 51 | −22.8 | −18.5 | −17.3 | **−33.8** | **−28.7** | **−27.3** |
> | 8000→5300 rpm, 0.3 s, 50/20 ms (guard: 69 frames, 4.35 ms) | 69 | −31.8 | −34.1 | −21.1 | **−34.7** | **−40.7** | **−32.1** |
>
> τ is derived per render from the geometry, not hardcoded: `sweep.delay_tau` integrates `∫dx/c(T(x))` over the mean primary runners (`header.primary_L`, 0.316 m) plus `meta.x_total` (3.826 m) with `T(x) = T_wall + (T_port − T_wall)·exp(−x/L_cool)` and adds the harmonic-mean tail-to-mic distance over ambient `c`; for these renders τ ≈ 10.60 ms (ramp) and 10.34 ms (shift). The delay phase `exp(−j2π n f_cycle τ)` is factored out before interpolation and restored at the instantaneous `f_cycle`; steady renders (constant `f_cycle`) skip the round trip and stay bit-exact (`web/ref.json` hash unchanged). The fast-transient guard in `make_schedule`/`makeSchedule` subdivides only segments faster than the ESTIMATED 8000 rpm/s limit (above the stock ~7000 rpm/s gearshift, so all shipped `out/` schedules keep their frame counts) down to the ESTIMATED 40 rpm/frame limit: the 0.3 s shift goes from 16 frames to 69; the normal 1 s ramp stays 51. The JS `synthesizeFD` also now subtracts `Phi[0]` like `sweep.synthesize` so its harmonic phases match Python (previously a one-sample phase offset gave −12 dB error at 2–4 kHz even with the delay removed); after the fix JS and Python outputs agree to float32 precision (0.004 peak) and JS band error is −89 / −83 / −74 dB. `tests/test_ramp_synthesis.py` covers both findings.

**C. Tonal and broadband levels use different radiation conventions.** Tones use free field, 4π (`network.compute_response`). Noise uses half space, 2π (`noise.flow_state`). That is a 3 dB mismatch. Noise also uses the axial mic distance, 1.0 m, not the 1.345 m slant distance.

### Physics

**D. Amplitudes are outside the linear range.** Port pressure was rebuilt from the model’s own network and source:

| WOT point | Port pressure swing | Peak primary Mach |
| --- | --- | --- |
| 3000 rpm | +0.57 / −0.34 bar | 0.87 |
| 6000 rpm | +1.28 / −0.68 bar | 1.18 |
| 8000 rpm | +1.16 / −0.73 bar | 1.08 |

Mach above 1 in the primary comes from dividing mass flow by a fixed port density in `source.exhaust_pulse`. A simple-wave estimate puts shock formation about 0.4 m from the valve at 6000 rpm, in a system about 4 m long. The linear network cannot produce the high-frequency content that steepening adds.

**E. The source ignores returning waves.** The cylinder empties into a constant `p_port`. Reflections never change the blowdown, so header tuning is only half represented.

**F. Low-load flow is rectified.** At 870 rpm and load 0, backflow is 82% as large as outflow. The default `source_flow = "clip"` discards it. Switching to `"net"` raises orders 6, 12, 18 and 24 by 9 to 21 dB at idle. There is no fuel cut, burble or pop on overrun.

**G. Every cycle is identical.** At constant rpm, cycles match to about 1 part in 10¹². `firing_dispersion_deg` and `firing_dispersion_amp` default to 0. They are fixed per-cylinder offsets, so turning them on still gives no cycle-to-cycle variation.

**H. The muffler is a fitted loss.** The stock can is modelled as a 1.2 m, 57 mm damped pipe. Its chambers were removed because they created a notch near 400 Hz. Changing `loss_a` from 4.8 to 0 moves 6000 rpm WOT from 98.9 to 113.1 dBA. Aftermarket `loss_a` values are fitted to a target table, so differences between exhausts are not predictions.

**I. Broadband noise is cosmetic.** It is −75 dB SPL at idle, is not pulsed with firing, and had its slope steepened to remove hiss. It is absent from the studio’s audio and WAV.

**J. The result is very dark.** In `out/dyno_pull.wav`, energy above 1 kHz sits 33 dB below the total, and above 4 kHz it sits 72 dB below. D, G and I are the likely causes. Do not fix this with EQ.

## Work order

Fix the bugs first, because they contaminate every later listening test. Tasks 1 to 5 fit the current architecture.

1. **DONE — Fix ramp endpoints (B).** `make_schedule` and JS `makeSchedule` now sample at `t0 + k·dur/n` with the closing sample at the target rpm; 1500–2800 rpm ends at 2800.0 rpm at 50 / 20 / 2 ms frames with 21 / 51 / 501 frames and unchanged duration. Verified by `tests/test_ramp_synthesis.py` (Python and JS parity).
2. **DONE — Remove delay before interpolating (A).** Delay phase `exp(+j·2π·n·f_cycle·τ)` is factored out before interpolation and restored at the instantaneous `f_cycle` in Python and JS; τ is derived from primary runners + `meta.x_total` gas path and harmonic-mean tail-to-mic distance (≈10.60 ms ramp / 10.34 ms shift), not hardcoded. Fast transients are subdivided by the rpm-rate guard (ESTIMATED 8000 rpm/s threshold → 40 rpm/frame: the 0.3 s 8000→5300 rpm shift becomes 69 frames). Measured against a 1 ms reference at 20 ms frames: ramp 1500–2800 rpm −33.8 / −28.7 / −27.3 dB, shift −34.7 / −40.7 / −32.1 dB in 0.5–1 / 1–2 / 2–4 kHz (all below −25 dB). Steady-state render bit-identical; `web/ref.json` unchanged.
3. **Unify the radiation convention (C).** Use one convention and one source-to-mic distance for tones and noise. Prefer an explicit ground reflection with a switch. Done when a test covers both paths.
4. **Correct the low-load source and add real variation (F, G).** Evaluate `net` as the default. Add seeded random variation per cycle in combustion strength and timing, larger at idle than at WOT. Done when idle cycles differ measurably, a fixed seed reproduces the file, and long-term order levels stay stable. Mark the variation size as estimated until it is measured.
5. **Make broadband noise follow the pulses (I).** Modulate it with instantaneous exit velocity, revisit the U⁸ law at low flow, and mix it into the studio audio. Done when the noise envelope shows the firing frequency and idle noise is no longer effectively zero.
6. **Model the muffler internals (H).** Use sourced chamber, perforate and packing geometry. Done when one parameter set, fitted on one exhaust, is tested on a second exhaust without refitting. Report the error either way.
7. **Couple a nonlinear source section (D, E).** Get the owner’s approval first. Solve the cylinders, primaries and collector with a time-domain 1-D gas-dynamics method. Hand over to the linear network where amplitudes allow it. Done when the solver passes a shock-tube test, matches the linear solver at small amplitude, and couples port pressure to valve flow. The linear network may stay as a fast preview mode.

### Later

- Intake noise, which matters a lot to the S54’s character
- Overrun fuel cut and afterfire
- Tip directivity, shell radiation and mechanical noise
- Supercharger whine for the S4 preset
- Catalyst monolith channels in place of the lossy 120 mm pipe

## Validation

The biggest gap is a recording of a real car, which the agent cannot supply. Ask the owner for a WOT pull, a steady idle and an overrun, with logged rpm, mic position and exhaust hardware. Keep one recording out of all fitting.

Until then, these existing checks prove less than they appear to:

- `tests/fdtd_crosscheck.py` solves the same linear physics. It checks the algebra, not the realism.
- `tests/validate_spectrum.py` compares against a diesel inline-six with no muffler. It reports 7 PASS, 3 WARN and 6 FAIL, and one PASS allows a 4.8 dB/octave slope error.
- `tests/check_presets.py` prints expected aftermarket levels that came from the fitted model itself.
- Moving the mic from 0 to 0.9 m sideways changes 6000 rpm WOT by 3.3 dB SPL. Recalibration also moved the mic from 0.35 to 0.9 m, so mic position must stay fixed during tuning.
- The README says the 1.5th engine order leads the firing order below about 5000 rpm. In a 1000–8000 rpm WOT scan it never did; the closest gap was 5.3 dB at 4500 rpm.

## Keep as is

- The transfer matrices, the corrected admittance sign, and the passivity and reciprocity tests
- Firing-order phasing and the symmetric/antisymmetric bank split
- The fixed SPL-to-dBFS mapping, which keeps files comparable
- The provenance notes and the stated ±6 dB uncertainty

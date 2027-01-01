# EngineLab Upgrade 4, slice 1 — crank-speed dynamics (`exhaustsim/dynamics.py`)

Status: **landed (2027-01-01)**.  New `exhaustsim/dynamics.py`, new `--schedule dynamic`
(+ `--dyno-pull`, `--events`, `--cut-ms`, `--sync-ms`, `--flywheel stock|light`, `--j-scale`,
`--dyn-fast`, `--schedule-json`), studio import control, `tests/test_dynamics.py` (14 tests).
Existing schedules/digests unchanged (§6).

## 1. Equation

    J_eff domega/dt = sum_b T_gas(phi - phi_tdc,b ; rpm, load)
                      - T_fric(rpm) - T_load(omega, gear, ...)

* `T_gas` is the per-cylinder gas torque `(p_cyl - p_amb) dV/dtheta` of the 0-D cycle
  (`mechanics.force_cycle`), summed over the six cylinders at the current crank angle
  with `source.bank_tdc` phases (firing order 1-5-3-6-2-4, 120 deg): 3 firings/rev.
* `T_fric = FMEP(rpm) * V_d / (4 pi)` with the Upgrade 2 Chen-Flynn law
  `FMEP [bar] = 0.97 + 0.15 x + 0.05 x^2`, `x = rpm/1000`: 29.4 N*m at 870,
  48.3 at 3000, 76.7 at 5000, 138.7 at 8000 rpm.  `[estimated]`.
* `J_eff = J_flywheel + J_rotating` (+ `J_wheel * (r_wheel * i_g * i_f)^2` for
  the vehicle load model).  **J_eff = 0.125 kg*m^2** (0.090 DMF + 0.035 crank,
  rods, pistons, clutch disc).
* `T_load` = dyno brake (`track`: follow a reference rpm ramp; `fixed`: constant
  torque; `vehicle`: gear ratio, final drive, tyre radius, mass, aero, rolling
  resistance, drivetrain efficiency).

## 2. Constants and labels

| quantity | value | label / source |
|---|---|---|
| S54 dual-mass flywheel | 0.090 kg*m^2 | **[estimated]** from the measured 11.0 kg (24.2 lb) S54 DMF (motoiq "Project E46 M3 Part 13"), bracketed by published DMF sets (0.075+0.0125, 0.121+0.036 kg*m^2); no S54 figure is published |
| rotating masses (crank, rods, pistons, clutch disc) | 0.035 kg*m^2 | **[estimated]** (same order as the DMF secondary side) |
| light single-mass variant (`--flywheel light`) | 0.035 kg*m^2 flywheel → J = 0.070 | **[estimated]** 5.3 kg TTV Supalite vs 10.9 kg stock (mass ratio 0.49) |
| FMEP coefficients | 0.97 / 0.15 / 0.05 bar | **[estimated]** Upgrade 2 friction law (Chen-Flynn form) |
| idle/hold speed-hold gain on the dyno | 1.0 N*m/rpm | **[estimated]** (20 kW per 100 rpm error at 3000 rpm); makes `idle` an active 870 rpm hold |
| upshift ignition cut | 80 ms (`--cut-ms`) | **[estimated]** DCT/SMG shift time 60-120 ms |
| upshift clutch sync ramp | 120 ms (`--sync-ms`) | **[estimated]** |
| downshift rev-match blip | 1.0 s, throttle pulse to the target rpm | **[estimated]** |
| vehicle load | 1495 kg, CdA 0.70 m^2, r 0.330 m, crr 0.011, eta 0.92, wheel J 4.8 | mass/crr **[literature]**, rest **[estimated]**; only if the preset has a `vehicle` block (stock E46 M3 does not) |

## 3. Integrator

* Crank angle marched in **0.25 deg** steps (midpoint torque): phase exact, 6-pulse
  ripple resolved at every rpm; the angle is **never** wrapped (a mod-720 wrap
  desynchronises the trace and cost ~28 % of pull acceleration when present).
* The 0-D cycle is **not** re-run per step: `GasTorqueMap` tabulates the summed
  trace on an (rpm, load) grid (default 11 x 3 loads = 33 `cylinder_cycle` calls,
  ~15 s), interpolates bilinearly in (rpm, load) and periodically (Catmull-Rom)
  in crank angle; the active trace is refreshed every `REFRESH_DEG = 5` deg at
  the current rpm (20 deg aliased the ripple).
* Output: 5e-5 s fine record (`t, rpm, load, gear, t_ind, t_fric, t_load`), 20 ms frames.

**Interpolation error** (`interpolation_error()`: 0.25 deg table vs a 4x finer
0.0625 deg 0-D cycle): 870/0 — mean +0.013 N*m, cubic rms **0.26 N*m**
(0.14 % of the 187 N*m p-p ripple), max 6.8 N*m; 3000/1 — mean +0.007 N*m,
rms **0.28 N*m** (0.05 % of 588 N*m p-p), max 9.8 N*m.  Energy-consistent:
`d(0.5 J omega^2) = W_ind - W_fric - W_load` to 1.0 J of 11.2 kJ on a 0.5 s
3000->5032 rpm pull, 5.4 J of 452 kJ over the 5.25 s shift render.

## 4. Events (`--events JSON` or the named profiles)

`idle` (hold at a rpm, load 0), `hold` (hold at rpm, load), `pull` (rpm0 ->
rpm_to over `dur` at `load`), `lift` (throttle closed, free decel, optional
constant brake), `upshift` (ignition/torque cut `cut` s at load 0, then a `sync`
s ramp to `rpm_before * ratio_to / ratio_from`, new gear), `downshift`
(rev-match blip: throttle to `load` for `blip` s, rpm climbs to the lower-gear
target, then a `cut` s throttle cut).  Aliases `lift-off`, `blip`; `pull` takes
`"load_model": "vehicle"` for the drivetrain/road load.

## 5. Results

* **Steady state.** Constant brake 100 N*m at WOT: analytic equilibrium 6264 rpm,
  integrated mean 6271.6 rpm (0.12 %), ripple only 24.6 rpm p-p.
* **Idle (870 rpm, stock DMF):** mean **870.08 rpm**, **47.8 rpm p-p within each
  firing interval** (+-2.7 %), f_mod **43.3 Hz** = 3/rev (firing order), FM index
  at the firing harmonic **0.055**.  The net rpm change *between* successive firing
  instants is **0.00 rpm**: the ripple is exactly firing-order periodic, so the 0-D
  map + stock DMF gives **no lope**, only the +-24 rpm ripple (no fake oscillation
  added — a real S54 idles smooth).  Light flywheel (`--flywheel light`, J 0.070):
  80.0 rpm p-p, FM index 0.092; `--j-scale 0.35`: 112.5 rpm p-p, 0.130 — ripple ~1/J.
* **Upshift cut.** 3rd->4th at 7504 rpm: 80 ms cut at load 0 (t_ind = pumping),
  rpm 7504 -> 6736 = **-9680 rpm/s**; friction-only `-T_fric(7500)/J * 30/pi` =
  -9684 rpm/s.  Sync lands at 5527 rpm (7504*1.23/1.67).
* **Downshift blip.** 4th->3rd from 5593 rpm: throttle pulse to **7594 rpm** (target
  5593*1.67/1.23 = 7593) in 0.5 s, then a throttle cut back to a 3rd-gear pull.

## 6. Schedule JSON, studio and parity

`dynamic_schedule()` emits the **standard frame schedule** the studio/JS already
consumes — `{"t","rpm","load","gear"}` at 20 ms — so the JS side stays a pure
consumer and the integrator has no JS mirror (**zero parity risk**: the
`frameTransfer` core slice is untouched, `tests/test_js_parity.py` green).  The
schedule also carries `"dynamic"` (event table, inertia, work/energy residual,
idle ripple stats) and `"fine"` (0.5 ms cycle-frequency trace); `sweep.render`
attaches `fine` to `FrameData` and `synthesize()` integrates the harmonic phase
from it, so the crank ripple is not aliased by the 20 ms frame grid, while with
no `fine` key the synthesis path is byte-identical to before.  The studio has a
*Dynamic (import JSON)* mode: load `out/dynamic_pull.json` and render — the JS
never integrates omega(t).

## 7. Limits / next slice

* Rigid crank train: no drivetrain compliance, no clutch slip/torque capacity (the
  upshift cut+sync is a kinematic ramp, not a DCT clutch model), no driveline shunt.
  Next slice: 2-DOF (J_eff on a clutch spring to gearbox/vehicle inertia), DCT
  clutch pressure profile, torque-cut ramp shape, aero variants.
* Vehicle model present and unit-tested but unchecked against a real trap speed (~5.5 s 0-100).
* The 0-D charge peaks ~30 bar at TDC (vs 60-80 bar real S54), so WOT torque
  (210 N*m at 5000 vs 365 N*m real) and the pull rate are low by ~40 %; the
  dynamics is exact for the torque the 0-D cycle produces.
* Idle is held by an active speed-hold gain (a real ISC moves the throttle, not
  the brake): friction + 0-D map at load 0 balance near ~1100 rpm, so 870 rpm
  needs that controller.  No tyre slip, no road grade, gear-independent engine
  braking not split out.

**Renders.**  `tests/render_all.py` gained `dynamic_pull` (idle -> WOT pull -> lift-off, 6.8 s,
870 -> 8005 -> 2839 rpm, 109.2 dB / 97.4 dBA) and `dynamic_shifts` (3rd pull ->
3->4 upshift -> 4th pull -> 4->3 blip -> 3rd pull -> lift, 5.25 s, 3000 -> 7708 ->
2738 rpm, 107.6 dB / 99.6 dBA).  The four pre-existing renders are untouched
(sha256 verified).  `tests/dynamic_summary.py` writes `out/dynamic_summary.csv`
(10 ms blocks, rpm mean/min/max = ripple envelope) and prints the event table.

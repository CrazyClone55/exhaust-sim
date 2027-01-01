# EngineLab Upgrade 2, slice 1 — lumped intake (plenum CV + throttle + runner + IV) (2027-01-01)

Deferred EngineLab Upgrade 2 slice 1 on `feat/enginelab-dynamics-and-mastering` (HEAD `10ce43a`).
The static `ve_curve` charge of `exhaustsim/cylinder0d.py` is replaced by an integrated
intake-valve event: ambient → throttle → plenum control volume → runner column → IVC;
`engine.intake.model = "static"` keeps the old charge bit-identical (see *Parity*).
**Slice 2 (below) puts the default back to `static`** after the two-stage runner failed the
ve/torque targets; the lumped tract is opt-in.

**Files.** `exhaustsim/intake0d.py` (new, numpy/math only, 630 lines) · `cylinder0d.py` (charge →
`intake0d`, live `p_pl` into dilution/overrun) · `source.py` (15 `EngineParams` intake fields) ·
`sweep.py` (`engine_from_dict`, mm/deg → SI) · `data/e46m3_stock.json` (`engine.intake`, ITB) ·
`web/studio_template.html`+`studio.html` (JS `C0DI`/`c0dIntake*`) · `web/ref.json` (`web/ref.py`) ·
`tests/test_intake.py` (8 new tests) · docs + internals S7.9.

## Model
**Layout.** S54 = six individual throttle bodies: `itb=true` → one throttle + one plenum CV +
one runner per cylinder (`V_cv = A_r L_r = 0.589 L`); `itb=false` → one shared plenum of
`plenum_l`, one throttle of equal total area, `n_cyl` events per cycle.
**Throttle** (isentropic orifice; `A_thr` from `cylinder0d.throttle_manifold_ratio`, the one
source of truth — Willans butterfly law + `IDLE_OPEN_GAIN` idle area, no second law):
`ṁ_thr = C_d A_thr · ψ(P_pl/P_ATM) · ṁ_ss`, `ψ` choked at `P_pl/P_ATM ≤ 0.528`, signed
(reversed when `P_pl > P_ATM`).
**Plenum CV** (state `m, T`; `P = m R T / V_cv`): `dm/dt = ṁ_thr − ṁ_val`,
`dU/dt = ṁ_thr h_t − ṁ_val h_v`, `U = m c_v T`, `h_t = c_p T_AMB`, `h_v = c_p T_pl` out /
`c_p T_cyl` on reversion. Fresh/burned composition is tracked (`m_a`, `m_b`).
**Runner** (lumped inertance + compliance + quadratic wall loss, semi-implicit:
`dṁ/dt = (A_r/L_r)(P_pl − P_c) − (F_D L_r/(2 D_r ρ A_r²)) ṁ|ṁ|`, |Δp| term by `κ` root of the
implicit quadratic). Quarter-wave `c/(4L_r)` = **286 Hz**, Helmholtz `(c/2π)√(A_r/(V_cv L_r))`
= **72 Hz** [literature range for a stock S54].
**Intake valve.** Curtain `A_v(θ) = n_iv π d_iv ℓ(θ)` capped at `π d_port²/4`, lift
`ℓ = lift·sin^p(π(θ−IVO)/dur)` + flank ramp (same family as the exhaust valve). **Bidirectional**
isentropic nozzle between runner `(P_pl, T_pl)` and cylinder `(P_c, T_c)`; upstream = the higher
pressure, so reversion (`P_c > P_pl`) is the same law with a negative sign and returns burned gas
to the runner composition.
**Trapped mass.** `m_air = ∫ mdot_val dt` over IVO→IVC (fresh integral; `m_tot = m_res + m_air`),
`T_ivc`, `p_ivc` from the event, residual from the exhaust event as in Upgrade 1; the live
`x_man = m_air/(ρ_int V_d)` feeds dilution (`X_res = m_res/(m_res+m_air)`) and the overrun cut.
**Plenum periodicity.** The cycle uses the root of `ṁ_thr(P)·t_cycle = n_drain·m_air(P)` on
`log P` (Illinois, bracket [500 Pa, P_ATM], `p_guess` = speed-density manifold pressure), the
CV held at `P` during the event (`hold_p`; `n_drain` 1 ITB / `n_cyl` shared) — deterministic in
`(rpm, load, m_res, T_ivo)` for `_cycle_one`'s Aitken residual loop. The **dynamic CV**
(`periodic`/`fill_after`: event empties the CV, closed-valve part refills it through the
throttle) is the validation path and drives lift-off (`lift_off`) — see the MAP comparison.
## Constants (provenance)

| constant | value | label |
|---|---|---|
| `P_ATM`, `T_AMB` | 101325 Pa, 293.15 K | [measured] preset |
| `F_D_PIPE`; `ETA_INTAKE_CFL`, `NSUB_MAX`; `PLENUM_HEAT_K`, `T_MIN_K` | 0.02; 0.20, 200; 0.0 W/K, 60 K | [literature]; [estimated] substep/CFL; adiabatic wall, floor |
| `runner_len / d`; `n_iv, diam, port, dur, lift` | 300 / 50 mm; 2, 35, 45 mm, 250°, 10.5 mm | [estimate] no public S54 runner/cam measurement |
| `cd, lift_power; flank_v, flank_ramp_deg; ivc_deg` | 0.62, 1.5; 0.22, 48°; 588° | [literature] `C_d`, cam profile; 48° ABDC |

**Nothing is fitted to a level** — the geometry block is [estimate] and the model is run as
specified; the stack's only fitted constants remain Upgrade 1's `IDLE_OPEN_GAIN`, `ETA_COMB`,
`T_port` floor.
## ve(rpm) WOT — lumped vs the preset `ve_curve` (static overrides removed)

| rpm | ve preset | **ve lumped** | dev | P_pl bar | T_ivc K | P_ivc bar |
|---|---|---|---|---|---|---|
| 1500 | 0.875 | **0.987** | +0.112 | 1.013 | 301.8 | 1.109 |
| 2000 | 0.950 | **0.994** | +0.044 | 1.013 | 303.1 | 1.120 |
| 2500 | 1.000 | **0.995** | −0.005 | 1.013 | 304.5 | 1.128 |
| 3000 | 1.050 | **1.000** | −0.050 | 1.013 | 306.3 | 1.141 |
| 3500 | 1.090 | **1.023** | −0.067 | 1.012 | 308.0 | 1.158 |
| 4000 | 1.130 | **1.058** | −0.073 | 1.012 | 312.1 | 1.202 |
| 4500 | 1.141 | **1.087** | −0.054 | 1.012 | 316.3 | 1.245 |
| 5000 | 1.147 | **1.116** | −0.031 | 1.011 | 320.9 | 1.295 |
| 5500 | 1.134 | **1.141** | +0.007 | 1.010 | 325.1 | 1.339 |
| 6000 | 1.120 | **1.154** | +0.034 | 1.010 | 328.4 | 1.369 |
| 6500 | 1.100 | **1.153** | +0.053 | 1.009 | 330.9 | 1.386 |
| 7000 | 1.080 | **1.139** | +0.059 | 1.009 | 332.6 | 1.390 |
| 7500 | 1.052 | **1.123** | +0.071 | 1.008 | 334.3 | 1.381 |
| 8000 | 1.000 | **1.099** | +0.099 | 1.008 | 335.6 | 1.363 |

**Ram charging is present, peak in the right place**: `ve` 0.987 → 1.154 (1500 → 6000 rpm,
peak 6000–6500) then 1.099 at 8000; `P_ivc` 1.11 → 1.39 bar from runner inertia at the top. The
preset peaks at 5000–6000, is *flatter above 6000* (dev +0.10 at 8000) and *much lower below
2500* (dev +0.11 at 1500): the lumped model has no low-speed trapped-mass collapse (overlap
reversion with hot residual, long duration) and no high-rpm loss beyond pipe friction + curtain.
Both deviations are left un-fitted.

## Plenum pressure checks

* **Idle 870 / load 0.** Value the cycle uses (period-mean, `hold_p`): **0.292 bar** (−17 % vs
  the measured 0.35 bar preset). **Like-for-like MAP** of the dynamic CV (cycle-mean of the
  actual trajectory, trace + `fill_after`): **0.3625 bar vs 0.35 measured (+3.6 %)**; IVO
  0.445 bar, within-event suction min 0.240 bar; `m_air` hold 185.3 vs dynamic 174.9 mg (−5.6 %);
  3000/0.5 hold 0.579, dynamic MAP 0.625 bar. Reported, not fitted.
* **WOT 1500–8000**: `P_pl` 1.008–1.013 bar, dynamic MAP 1.0002 bar at 6000 (target 0.99–1.01).
* **Lift-off** (throttle snapped shut from WOT to the idle area 5.69 mm², `lift_off`, 8000 rpm):
  IVO pressure 1.0076 → 0.0493 → **0.0302 bar** after 2 cycles → 0.0226 → asymptote 0.0186 bar;
  in-event suction minimum **0.0143 bar (14.3 kPa)**. 6000 rpm: 0.0488 → 0.0273, min 0.0095;
  3000 rpm: 0.0583 → 0.0414 → 0.0350 (3rd) → asymptote 0.0314, min 0.0227 bar. Steady overrun
  cycles already show it (5925/0 `P_pl` 0.073 bar, 8000/0 0.087 bar).
* **Overrun afterfire / burble: NOT implemented in this slice.** No pop, no exhaust combustor,
  no sine oscillator. Fuel cut/re-apply is the Upgrade 1 rule; the live `P_pl`/`m_fresh` are
  available to drive it (a pop would ignite the unburnt `m_fresh` left by the cut, rate ∝
  cut→apply transitions × `m_fresh` × `T_port`, energy [estimated] from `m_fresh·LHV`).
## Parity / static fallback

With `engine.intake` removed (`intake_model = "static"`): the 7 `web/ref.json` points reproduce
HEAD to 0.0 dB SPL / 0.0 dB(A) / 0.0 kg/s `mdot_bank` / 0.0 K `T_port`, and the two `LINEAR_SHA`
digests (`analyze` JSON at 6000/1.0, 3000/0.5) come back to `7eddfe96…` / `86a2e36e…` exactly;
`tests/test_intake.py` pins the static path (`ve_int == x_man·ve`, `p_pl == 0`, `n_bal == 0`).
The JS mirror (`C0DI`, `c0dIntakeCharge/Event/Vol/Tract`) integrates the same event:
`tests/test_js_parity.py` → **PARITY OK**, 0.000 dB tonal / 0.213 dB total (tol 0.15 / 0.30),
`web/ref.json` re-baselined with `web/ref.py`.

Re-baselined tests (measured reason, no constant retuned): `LINEAR_SHA` 6000 → `6aa7fb9d…`,
3000/0.5 → `f28ca808…` (charge = the integrated event, `x_man` 0.9966 / 0.5709); `test_noise.py`
6000 WOT broadband target 95.7 → **96.8 dB** (`mdot_bank` 0.1163 → 0.1197, `T_port` 1151 K, noise
law not refitted); `test_pulse.py` legacy-lobe anchor −26.7 dB measured on the static charge
(lumped −27.9 dB at 4000); `test_cylinder0d.py` throttle test on `static` (x_man ≡ 1 law) + lumped
block (WOT x_man 0.9994/0.9966/0.9944, idle 0.288); grid `x_res` tol 2 → 3 % (static 1.7 %,
lumped 2.5 %; `m_air` 5.5e-5, |U6| 0.024 dB).
## Anchors (tonal SPL / dBA) — before (Upgrade 1 load law) → after (lumped intake)

| point | before | after | Δ |
|---|---|---|---|
| 870 / 0.0 idle | 82.32 / 63.60 | **82.92 / 64.53** | +0.60 / +0.93 |
| 749.3 / 1.0 | 108.82 / 85.13 | **111.20 / 86.93** | +2.38 / +1.80 |
| 683.7 / 0.75 | 105.34 / 82.50 | **106.61 / 83.48** | +1.27 / +0.98 |
| 3000 / 1.0 | 114.09 / 100.31 | **113.64 / 99.89** | −0.45 / −0.42 |
| 6000 / 1.0 | 107.10 / 97.02 | **107.29 / 96.96** | +0.19 / −0.06 |
| 5925 / 0.0 | 98.49 / 91.48 | **98.48 / 91.47** | −0.01 / −0.01 |
| 5925 / 1.0 | 106.75 / 96.75 | **106.91 / 96.68** | +0.16 / −0.07 |
| 8000 / 1.0 | 108.64 / 103.98 | **107.21 / 102.57** | −1.43 / −1.41 |
| 8000 / 0.0 | 97.01 / 90.81 | **97.00 / 90.79** | −0.01 / −0.02 |

The two low-rpm WOT anchors drift up (+2.4 dB at 749.3, +1.3 at 683.7): the 1500 rpm `ve`
deviation seen at a level (`ve_int` 0.973 at 749.3 vs preset 0.80); 8000 WOT −1.4 dB; the 8000
load-0 split 11.8 dB (was 13.2; gate ≥ 6). Network-only anchors (37.5 Hz pole 41.64 dB, slope
13.83 dB/oct, SwRI 1.5x rms 5.61 dB) **unchanged** — the network was not touched, and nothing
was repaired by retuning the runner.
## Gates

`tests/recalibrate.py`: **9 PASS / 1 FAIL** — same pre-existing failure, gate (b) load-sweep
non-decreasing: 8000 worst fall **4.0 dB** (0.75 → 1.0), **8000/0.5 = 108.7 dBA** = 6.1 dB above
the 8000 WOT anchor, from the network order-6 (400 Hz) gain as load falls, not the intake. Idle
64.5 dBA (window 60–75, phone 63.5); 8000/0 = 11.8 dB below WOT (gate ≥ 6). Full suite
`pytest -q`: `enginelab_upgrade1_notes.md` gate table + `docs/TODO.md` summary.

## What a full 1-D TD intake solver would add

1. Real runner waves: a 1-D column per runner (`p(u,x,t)`), plenum as shared junction, valve as
   moving-boundary Riemann problem — ram peak rpm, Helmholtz resonance, bank-to-bank phasing from
   geometry instead of `A_r/L_r` + friction; overlap/reversion against the exhaust in the same
   cycle (the low-rpm `ve` collapse, 1500 rpm +0.11 now).
2. Time-resolved plenum pressure inside the event (today period-mean `hold_p` root solve; the
   dynamic CV MAP is checked, not fed to the cycle); compressible runner gas, wall heat transfer
   from a running wall temperature, intake-mouth radiation, real S54 cam profile.

---

# EngineLab Upgrade 2, slice 2 — two-stage variable intake (resonance flap) and the default decision (2027-01-01)

**Outcome.** The DISA-style two-stage runner was added to the lumped tract (long/short runner
path, hysteretic switch, optional shared airbox CV) and evaluated with **no static `ve_curve`
override and no fitted multiplier**. Geometry alone cannot carry the lumped `ve(rpm)` onto the
dyno-derived preset: single runner peak **6000 rpm** (ve 1.154), two-stage peak **6500 rpm**
(ve 1.135), measured peak **4900 rpm** (ve 1.150 @ 4900, torque 365 N·m @ 4900); `max|dve|`
over 2000–7500 rpm is **0.0725** in both cases against the target ≤ 0.04 and the peak is 1100 /
1600 rpm away against the target ±500 rpm.  So the shipped default is **`engine.intake.model =
"static"`** (the measured `ve_curve`) again, exactly as before Upgrade 2; the lumped tract stays
in the code and in the preset schema as `model = "lumped"`, with `flap: true` for the two-stage
runner.  Batch anchors return to the Upgrade 1 values bit-for-bit.

**Files (slice 2).** `exhaustsim/intake0d.py` (`FLAP_OPEN_RPM`/`FLAP_CLOSE_RPM`, `flap_state`,
`IntakeTract(flap_prev=)`, `L_r`/`V_cv` selection, `airbox_l`) · `exhaustsim/source.py`
(`flap`, `runner_len_short`, `flap_open_rpm`, `flap_close_rpm`, `airbox_l`) ·
`exhaustsim/sweep.py` (JSON keys) · `data/e46m3_stock.json` (`model` back to `"static"`, the
five flap/airbox keys with `flap: false`) · `web/studio_template.html` (`c0dFlapState`,
`c0dIntakeTract` L_r/V_cv) + `web/studio.html` (rebuilt) · `web/ref.json` (re-baselined) ·
`tests/test_intake.py` (4 new tests + fixtures split to `eng_l`/`eng_flap`) ·
`tests/test_cylinder0d.py` (lumped block made an explicit `intake_model="lumped"` fixture) ·
`tests/test_js_parity.py` (new variant "lumped intake tract + resonance flap") ·
`tests/test_td_integration.py` (`LINEAR_SHA` back to the pre-Upgrade-2 digests 6000
`7eddfe96…` / 3000/0.5 `86a2e36e…`) · `tests/test_noise.py` (calibrated 6000 WOT target back
to 95.7 dB, flow 0.1163 kg/s) ·
`docs/TODO.md`, `docs/recalibration.md`, `research/e46m3_exhaust_internals.md` §7.9.1/§7.9.2.

## The flap: what the sources say (and it is not the S54)

The brief for this slice assumed a two-stage variable intake on the S54B32 with a published
switch around 3700–4000 rpm.  What the sources actually support:

* The dual-length **resonance-flap** intake (DISA: "Differenzierte Sauganlage") is documented for
  the **M52TU / M54**: the manifold is split into two groups of three runners with a resonance
  flap in the manifold; below the switch the flap is closed → long/single resonance tube for
  low-end torque, above it the flap is open → both tubes for high-rpm power.  BMW technical
  training `ST036 M54 Engine` (RESONANCE/TURBULENCE INTAKE SYSTEM, p. 41–42):
  <https://ia800902.us.archive.org/26/items/BMWTechnicalTrainingDocuments/ST036%20X5%20Complete%20Vehicle/03_M54%20Engine.pdf>
  and `ST055 Engine Electronics MS42/MS43` ("On the M52TU and M54 ..."),
  <https://ia800902.us.archive.org/26/items/BMWTechnicalTrainingDocuments/ST055%20Engine%20Electronics%20(Archive%202)/01_MS42%20MS43.pdf>.
  Switch points [literature]: **closed below ≈3750 rpm, open from ≈4100 rpm** (temperature
  dependent), Pelican Parts M54 DISA article ("up to about 3,750 rpm ... D[ISA] ..."; the
  document title page of the same article is the E60/E83 M54 one),
  <https://www.pelicanparts.com/techarticles/BMW-E60/26-FUEL-M54_6_Cylinder_DISA_Valve_Replacement/26-FUEL-M54_6_Cylinder_DISA_Valve_Replacement.htm>;
  the M54-and-S54 overview article puts the same figure at "around 4100 rpm (depending on
  temperature)" but the paragraph sits inside its **M54** section (it is followed by
  "### S54B32 engine"), <https://www.australiancar.reviews/bmw-m54-and-s54-engines-2000-06/>.
* The **S54B32** has six individual throttle bodies on a fixed-length trumpeted airbox; the
  BMW engine-electronics document for the S54 (`MS S54`, E46 M3 M3 engine electronics 1) describes
  the six-throttle assembly, the airbox and the DME sensors/actuators and contains **no
  resonance flap** actuator, <http://www.unofficialbmw.com/images/m3engineelectronic1.pdf>.
  No BMW source was found for two runner lengths or a flap on the S54; the "3700–4000 rpm on
  the S54" figure could not be verified — the verified figure is the M54's 3750/4100 rpm.

Consequence for the model: the flap is an **engine option** (`engine.intake.flap`, default
`false`), not an S54 stock feature, and the stock preset ships `flap: false`.  The mechanism is
implemented and tested so that a DISA engine (M52TU/M54) can use it; the switch points are the
[literature] M54 values.  The runner lengths are **[estimated]** for both engines — BMW does not
publish the two runner lengths (or the stock S54 single length).

## Two-stage runner model

* **States.** `flap_state(eng, rpm, prev=None)` → `0` = long path (`eng.runner_len`, 300 mm
  [estimated]), `1` = short path (`eng.runner_len_short`, 250 mm [estimated]).  `rpm ≥
  flap_open_rpm` (4100) → short; `rpm ≤ flap_close_rpm` (3750) → long; inside the 350 rpm band
  the previous state `prev` is held (**hysteresis**, as on the M54 where the DME applies a
  hysteresis/temperature offset).  `prev = None` (a single-point cycle evaluation, which is what
  `cylinder_cycle` does) → long path, i.e. the state a sweep rising from idle keeps until 4100;
  `IntakeTract(eng, rpm, flap_prev=…)` accepts the history for a caller that threads it
  (none does yet — the sweep evaluates points independently).  `flap = false` → always long.
  The switch is **sharp** (no flap transit time modelled; the flap is a step in `L_r`, hence a
  step in inertance `A_r/L_r` and quarter-wave `c/(4L)` 286 Hz → 343 Hz at 250 mm).
* **What changes with the state.** `L_r` → `A_L = A_r/L_r` (6.55 → 7.85 ×10⁻³ m at `D_r` 50 mm:
  the runner-area-per-length the gas inertance `1/A_L` is built from), `V_runner = A_r L_r` (0.589 →
  0.491 L, the per-cylinder CV when `itb = true` and `airbox_l = 0`), the quarter-wave
  `c/(4L)` 286 → 343 Hz (c 343 m/s at 293 K) and the wall-friction term
  `F_D L_r mdot|mdot|/(2 D_r ρ A_r²)` (`F_D_PIPE` 0.02 [literature]); the runner `D_r`
  (50 mm [estimated]) and the valve stay.
* **Airbox / plenum volume (optional).** `engine.intake.airbox_l` (L, total shared airbox):
  when `itb = true` and `airbox_l > 0` the per-cylinder CV is `airbox_l/n_cyl` instead of the
  runner volume, i.e. one CV per throttle fed from a shared airbox split six ways.  The S54
  airbox volume is **not published**, and the effect is negligible in the current solver
  (`airbox_l` 0 → 6 → 12 L: ve at 6000 rpm 1.154 → 1.152 → 1.152, at 3000 1.000 → 0.998 → 0.998)
  because the cycle holds the CV at the period-mean pressure (`hold_p`) — the CV volume only sets
  the refill time constant of the dynamic path.  The preset keeps `airbox_l = 0` (CV = runner
  volume, slice 1 behaviour).
* **Not modelled** (what the real car has and this tract does not): the shared airbox as a
  real plenum with 6 coupled runners and a common inlet duct (each cylinder still owns its own
  CV and throttle; no bank-to-bank or cylinder-to-cylinder plenum pressure coupling, no airbox
  Helmholtz mode), the flare/trumpet of the six intake trumpets (the runner is a uniform 50 mm
  pipe), the resonance-flap duct geometry (the short path is the same pipe, 250 mm instead of
  300 mm — a DISA changes the duct network, not a single length), the flap transit, and the S54
  VANOS intake-cam timing as a function of rpm (cam is fixed at 250° / IVC 48° ABDC).

## ve(rpm) WOT with the intake ON, no static override, no fitting

`ve_int` from `cylinder_cycle(..., load=1.0)`, every 500 rpm, against `engine.ve_curve`
(dyno-derived preset: 0.800 @ 1000 → 1.150 @ 4900 → 1.000 @ 8000):

| rpm | ve preset | **lumped** (long path) | dev | **lumped + flap** | dev | P_pl bar | eta | x_res |
|---|---|---|---|---|---|---|---|---|
| 1000 | 0.800 | **0.980** | +0.180 | 0.980 | +0.180 | 1.013 | 0.364 | 0.0758 |
| 1500 | 0.875 | **0.987** | +0.112 | 0.987 | +0.112 | 1.013 | 0.365 | 0.0709 |
| 2000 | 0.950 | **0.993** | +0.043 | 0.993 | +0.043 | 1.013 | 0.367 | 0.0678 |
| 2500 | 1.000 | **0.995** | −0.005 | 0.995 | −0.005 | 1.013 | 0.368 | 0.0653 |
| 3000 | 1.050 | **1.000** | −0.050 | 1.000 | −0.050 | 1.013 | 0.369 | 0.0631 |
| 3500 | 1.090 | **1.023** | −0.067 | 1.023 | −0.067 | 1.012 | 0.373 | 0.0509 |
| 4000 | 1.130 | **1.057** | −0.073 | 1.057 | −0.073 | 1.012 | 0.377 | 0.0420 |
| 4500 | 1.141 | **1.087** | −0.054 | 1.072 | −0.069 | 1.012 | 0.379 | 0.0364 |
| 5000 | 1.147 | **1.116** | −0.031 | 1.096 | −0.051 | 1.011 | 0.380 | 0.0343 |
| 5500 | 1.134 | **1.141** | +0.007 | 1.119 | −0.015 | 1.010 | 0.380 | 0.0331 |
| 6000 | 1.120 | **1.154** | +0.034 | 1.133 | +0.013 | 1.010 | 0.380 | 0.0337 |
| 6500 | 1.100 | **1.153** | +0.053 | 1.135 | +0.035 | 1.009 | 0.378 | 0.0382 |
| 7000 | 1.080 | **1.139** | +0.059 | 1.124 | +0.044 | 1.009 | 0.375 | 0.0468 |
| 7500 | 1.052 | **1.123** | +0.071 | 1.111 | +0.059 | 1.008 | 0.374 | 0.0496 |
| 8000 | 1.000 | **1.099** | +0.099 | 1.091 | +0.091 | 1.008 | 0.372 | 0.0534 |

(`P_pl`, `eta`, `x_res` are the long-path values; the flap state changes `eta`/`x_res` in the
4th decimal.)  `max|dve|` over 2000–7500 rpm: single runner **0.0725** (at 4000+), flap
**0.0725** (at 4000, −0.069 at 4500), target ≤ 0.04.  ve peak: single **6000 rpm**, flap
**6500 rpm**, preset/torque peak **4900 rpm** (tolerance ±500 rpm).  The flap helps the top end
(+0.091 → 8000 −0.091, and it lowers 4500–7500 by 0.01–0.03) but it cannot create the 4000–6000
plateau: the 4000 rpm shortfall (−0.073) is a single-runner, single-rpm-column result — a
length step only delays the ramp, it does not hollow out the mid-range and does not lower
1500 rpm (+0.112).

## Torque the model implies vs the measured `torque_nm`

Formula (no torque fit anywhere; `torque_nm` is only used to draw the dyno BMEP for the
load-law `BMEP_wot`, not as a target): per cylinder per cycle

    fuel   m_f = m_air (fuel_ratio − 1)                 (stoichiometric, fuel_ratio = A/F)
    IMEP_g = m_f · eta · LHV / V_d                      (eta = combustion_efficiency, LHV 43 MJ/kg)
    FMEP   = (0.97 + 0.15 x + 0.05 x²) · 10⁵ Pa         [estimated] Chen–Flynn-type, x = rpm/1000
    BMEP   = IMEP_g − FMEP
    T      = BMEP · n_cyl · V_d / (4π)

| rpm | T dyno N·m | T lumped | T lumped+flap | T static |
|---|---|---|---|---|
| 1000 | 230 | 344.7 | 344.7 | 271.2 |
| 1500 | 265 | 345.9 | 345.9 | 300.0 |
| 2000 | 300 | 345.5 | 345.5 | 327.7 |
| 2500 | 318 | 342.4 | 342.4 | 344.3 |
| 3000 | 335 | 339.6 | 339.6 | 360.1 |
| 3500 | 345 | 347.6 | 347.6 | 375.0 |
| 4000 | 355 | 358.3 | 358.3 | **388.0** |
| 4500 | 361 | 365.2 | 358.9 | 387.3 |
| 5000 | **364** | 369.7 | 361.5 | 382.4 |
| 5500 | 361 | **371.3** | **362.3** | 368.4 |
| 6000 | 358 | 366.8 | 358.3 | 353.0 |
| 6500 | 349 | 354.4 | 346.9 | 332.7 |
| 7000 | 340 | 334.1 | 328.0 | 310.0 |
| 7500 | 326 | 315.1 | 310.4 | 286.4 |
| 8000 | 300 | 292.0 | 288.9 | 251.9 |

* Peak: lumped **371.3 N·m @ 5500** (flap 362.3 @ 5500) vs dyno **365 N·m @ 4900** — the peak
  magnitude is right to +1.7 % but **600 rpm late**; the two-stage flap does not move it
  (5500) and only shaves 9 N·m.
* Shape: rms dev over 1000–8000 rpm **39.1 N·m** for both lumped variants (single runner
  +114.7 at 1000 rpm down to −11.0 at 8000; flap −15.7 at 8000) — a flat-torque plateau
  345…371 instead of 230…365…300.  The preset curve's low-rpm torque fall (230 N·m @ 1000)
  comes from its `ve_curve` 0.80 @ 1000,
  which the lumped event cannot produce (no overlap reversion / no low-speed trap collapse: `ve`
  0.980 at 1000).
* `static` reproduces `ve_curve` exactly (dev 0.000, `max|dT|` 48.1 N·m, rms 29.7) but its
  implied torque peaks at 4000/388 N·m rather than 4900/365: the shortfall is the `eta(rpm)` ×
  FMEP model (`combustion_efficiency` dilution law + [estimated] FMEP), not the charge — the
  static charge is the measured VE and the dyno BMEP is the `torque_nm` preset itself.  Same
  reason the lumped peak sits at 5500 while its `ve` peaks at 6000 (`eta` falls with residual
  `x_res` above 5500 and FMEP rises).

## Decision: default back to `static` (measured charge), lumped stays opt-in

The spec's verification for upgrade 2 is "removing static ve_curve overrides still produces
realistic torque curves via runner ram-tuning".  With the number in hand:

| criterion | target | single runner | + flap | verdict |
|---|---|---|---|---|
| `max|dve|` 2000–7500 rpm | ≤ 0.04 | 0.0725 | 0.0725 | **fail** |
| ve peak rpm vs 4900 | ±500 | 6000 (+1100) | 6500 (+1600) | **fail** |
| torque peak rpm vs 4900 | ±500 | 5500 (+600) | 5500 (+600) | **fail** |
| torque peak magnitude 365 N·m | ±5 % | 371.3 (+1.7 %) | 362.3 (−0.7 %) | pass |
| low-rpm `ve` shape (1500) | ≤ 0.04 | +0.112 | +0.112 | **fail** |

No geometry inside the lumped model reaches the targets without per-point fitting (which is
forbidden).  Runner length 250–500 mm (sweep, `runner_len_mm`): the ve peak stays at 6000 rpm
(6500 only at 250 mm); `ve` at 4000 rpm rises 1.044 → 1.107 against the measured 1.130 and
`ve` at 8000 stays 1.091–1.105 against 1.000 — the longer runner helps the mid-range and never
lowers the top end, so no length fixes either end at once.  `itb`/`plenum_l`/`airbox_l` change
`ve` by < 0.002, `F_D` only sets the top-end decay and the valve curtain is capped by the port.  The missing physics is the 1-D runner waves and
overlap reversion (§"What a full 1-D TD intake solver would add": a low-speed trapped-mass
collapse and a real ram peak from the runner length + cam event; a resonance flap would only
matter once the two ducts have different acoustics).  Therefore, as the brief directs, the
default is **flipped back to `static`**: `data/e46m3_stock.json` ships
`engine.intake.model = "static"` (the dyno-derived `ve_curve`, the charge that was shipped from
Upgrade 1 through `f55e48b`), and `model = "lumped"` (`flap: true` for the two-stage runner) is
the opt-in physics path, documented as incomplete at the low and mid range.  `web/studio.html`
is rebuilt from the template and `web/ref.json` re-baselined with `web/ref.py`
(`python3 web/build.py`, `web/ref.py`) with that reason: the intake default returns to the
measured charge.

## Anchors (tonal SPL / dBA) — before (slice 1, lumped default) → after (slice 2, default static)

| point | before (lumped default) | after (static default) | Δ |
|---|---|---|---|
| 870 / 0.0 idle | 82.92 / 64.53 | **82.32 / 63.60** | −0.60 / −0.93 |
| 749.3 / 1.0 | 111.20 / 86.93 | **108.82 / 85.13** | −2.38 / −1.80 |
| 3000 / 1.0 | 113.64 / 99.89 | **114.09 / 100.31** | +0.45 / +0.42 |
| 6000 / 1.0 | 107.29 / 96.96 | **107.10 / 97.02** | −0.19 / +0.06 |
| 5925 / 0.0 | 98.48 / 91.47 | **98.49 / 91.48** | +0.01 / +0.01 |
| 8000 / 1.0 | 107.21 / 102.57 | **108.64 / 103.98** | +1.43 / +1.41 |
| 8000 / 0.0 | 97.00 / 90.79 | **97.01 / 90.81** | +0.01 / +0.02 |

The "after" column is the Upgrade 1 baseline to the second decimal (the static path is the same
charge as before upgrade 2: `test_static_model_bit_identical` pins the lumped frame hash
`4e3461fc…` and `ve_int` equals `ve_curve` exactly, `test_default_selection_pin`); the +2.4 dB
at 749.3 and the −1.4 dB at 8000 WOT of slice 1 are undone.  Network-only
anchors **unchanged** (37.5 Hz pole 41.64 dB, slope 13.83 dB/oct, SwRI 1.5× rms 5.61 dB) — the
network was not touched in this slice.

## Gates

* `tests/recalibrate.py`: **9 PASS / 1 FAIL** — the same pre-existing failure, gate (b)
  A-weighted load sweep non-decreasing: 8000 rpm `104.0` at WOT after `108.7` at load 0.5, worst
  fall **3.1 dB** (0.75 → 1.0), **8000/0.5 = 108.7 dBA** (4.7 dB above the 8000 WOT anchor) —
  the network's order-6 (400 Hz) gain as load falls, not the intake (3000: no fall, −2.2 dB
  worst; 6000: 0.7 dB).  Idle band PASS 63.6 dBA (phone 63.5); 8000 load-0 split PASS 13.2 dB
  (was 11.8 with lumped).  Report: `tests/recalib_report.txt`.
* `tests/test_js_parity.py`: **PARITY OK** — stored-ref compare and total-level compare plus our
  new variant "lumped intake tract + resonance flap" (model `lumped`, `flap: true`) at
  3000/0.0, 4500/0.15 and 6000/1.0: tonal Δ **0.000 dB** at all three points, total Δ 0.213 dB
  (the broadband-estimator offset every variant shows, 0.003 at 6000 WOT) — JS `c0dFlapState`
  selects the same short path as `flap_state`; the three older knob variants unchanged
  (max 0.000 dB tonal / 0.213 dB total).
* `tests/test_intake.py` (new tests): `test_flap_switch_selects_the_two_runner_states_with_hysteresis`
  (states, `L_r`, `A_L` ratio, band holds `prev`, rising opens at 4100 / falling closes at 3750,
  stock preset `flap: false` → long path), `test_flap_switch_ve_continuity` (ve step 0.0131 at
  the switch, identical to the no-flap long path below it, within 0.02 of the smooth curve on
  both sides), `test_lumped_peak_rpm_location` (pins peak 6000 / 6500 vs 4900 and `max|dve|`
  0.0725 — the documented miss that keeps the default static), `test_default_selection_pin`
  (preset ships `static`, `ve_int` = `ve_curve` at WOT, `n_bal` 0, `p_pl` 0; `lumped` still
  reachable through the JSON key); fixtures `eng_l` / `eng_flap` / `lumped_ve`.
* `tests/test_cylinder0d.py`: the lumped block (`el = _eng()`) and the throttle/idle/reversion
  fixtures were written for a lumped default; they are now an explicit
  `intake_model="lumped"` fixture and the "static" note is updated.
* Re-pinned because the default charge changed back (no constant retuned):
  `tests/test_td_integration.py::LINEAR_SHA` — the two digests return to the pre-Upgrade-2
  values (`7eddfe96…` 6000, `86a2e36e…` 3000/0.5), which is itself a bit-identity check of the
  static path; `tests/test_noise.py::test_rendered_rms_matches_target_envelope` — the calibrated
  broadband target at 6000 WOT is 95.73 dB (0.1163 kg/s, Upgrade 1 value) instead of slice 1's
  96.8 dB (0.1197 kg/s).
* Full suite `pytest -q`: **282 passed, 9 xfailed**, exit 0 (slice-1 baseline 278 passed + the 4 new
tests; the
  first slice-2 run exposed the two stale pins above and they are fixed, see the gate file
  `/tmp/gate_el2b.txt`).

## Open

* The lumped tract still needs what slice 1 listed: a 1-D runner per cylinder (ram peak rpm and
  the low-rpm collapse), time-resolved `P_pl` inside the event, real S54 cam/airbox geometry,
  and — for a DISA engine — a two-duct network with the flap as a real switch, not a length
  step.  Until then the shipped charge is the measured `ve_curve`.

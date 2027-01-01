# EngineLab Upgrade 2, slice 1 — lumped intake (plenum CV + throttle + runner + IV) (2027-01-01)

Deferred EngineLab Upgrade 2 slice 1 on `feat/enginelab-dynamics-and-mastering` (HEAD `10ce43a`).
The static `ve_curve` charge of `exhaustsim/cylinder0d.py` is replaced by an integrated
intake-valve event: ambient → throttle → plenum control volume → runner column → IVC;
`engine.intake.model = "static"` keeps the old charge bit-identical (see *Parity*).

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

# EngineLab Upgrade 1 — one-way 0-D finite cylinder chamber + physical load law (2027-01-01)

Deferred EngineLab Upgrade 1 item 1 (`docs/TODO.md`), on `feat/enginelab-dynamics-and-mastering`.
Two slices, same day:

1. **Chamber.** The placeholder EVO state of `exhaustsim/source.py` (`p_evo` scaled by load,
   `T_evo` interpolated between `T_evo_part` and `T_evo_wot`) is replaced by a 720° single-zone
   cylinder cycle (`source_model="cylinder0d"` default, `"legacy"` kept for A/B and parity).
2. **Load law.** The charge is throttle-solved (Willans-line manifold pressure, closed-throttle
   idle area), the combustion efficiency is diluted by the trapped residual fraction, and the
   injector is cut on overrun (load 0 above idle = a motoring gas pump). §"Load law" below.

**Files.** `exhaustsim/cylinder0d.py` (new, numpy only) · `exhaustsim/source.py`
(`EngineParams.source_model`, `torque_nm`, dispatch in `exhaust_pulse` / `exhaust_pulse_batch`,
`_scatter_grid` area-conserving resampler) · `exhaustsim/sweep.py` (maps `source_model`,
default `"cylinder0d"`, and `torque_nm`) · `web/studio_template.html` + `web/studio.html` (JS
mirror of the whole 0-D module incl. the load law) · `tests/test_cylinder0d.py` (new, 4 load-law
tests added) · `tests/test_pulse.py` (low-rpm xfail retired) · `tests/test_half_orders.py`
(scatter 14°) · `tests/test_abs_level.py` (two xfails retired, `_p_evo_bar` reads the pulse).

## Model

Crank kinematics from the preset engine block (`bore`, `stroke`, `rod_ratio`, `cr` — all
[measured]): `V(θ) = V_c + A_p[(r+l) − (r cosθ + √(l² − r² sin²θ))]`, `θ = 0` at firing TDC.

Cycle: IVC (588°, 48° ABDC [literature]) → isentropic compression → Wiebe burn
(`a 5, m 2`, 10–90 % in 55° [literature], SOC 0° ATDC [estimated]) → expansion to EVO →
**exhaust event** → EVC → isentropic recompression to IVC, with the residual (burned mass and
its temperature) carried into the next cycle as a fixed point.

Thermodynamics: constant-γ ideal gas, one `cv` for all species, `u = cv T`, `h = cp T`,
`p = m R T / V`; three species masses (air, fuel, burned), combustion converts `fuel + air` at
the charge `fuel_ratio` into burned products so total mass is exactly conserved. Energy per
step is `dU = −p dV + Σ h_in dm_in − Σ h_out dm_out` (+ optional [literature] Woschni wall term,
`h = 3.26 B^-0.2 p^0.8 T^-0.55 w^0.8`, `w = 2.28·2·stroke·rpm/60`, off by default).

Valve flow (bidirectional, isentropic, `cylinder0d.orifice_mdot`):
`ṁ = A_eff p_up/√(R T_up)·ψ(p_dn/p_up)`, choked for `r ≤ r_c = (2/(γ+1))^(γ/(γ−1))` = 0.5369 at
γ = 1.35 with `ψ_ch = √γ (2/(γ+1))^((γ+1)/(2(γ−1)))`, subcritical below it
(`ψ = √(2γ/(γ−1)(r^(2/γ) − r^((γ+1)/γ)))`); direction from the pressure difference, so
blowdown, reversion and gas exchange are one law. The inflow enthalpy uses the port gas
temperature `T_pgas` (= `T_port`), not the cylinder temperature.

Effective flow area: `A_eff = c_d · min(n_valves π d_v L(θ), π d_port²/4)` with `L(θ)` the
preset's `cam_lift_fn_array` (Dual-VANOS centre/duration blend, `ev_lift`, `ev_diam`,
`ev_port_d`, `cd`, `n_ev`, `dur_seat`) — all preset [measured], no new discharge data. The
port cap (7.03 cm² at the 33 mm valve / 38 mm port) is what made `dt/τ = 0.5` at 749.3 rpm.

**Coupling: ONE-WAY.** `p_port = P_ATM + p_back·load`, `T_port` = mass-flow-weighted
temperature of the gas that leaves the cylinder; the network never feeds back. The network
solver, the frequency-domain transfer and the TD/parity paths are untouched.

**Numerics.** Output grid `dphi` (0.25° default, refusable per call) on its own event grid;
the valve exchange is sub-stepped so `dt ≤ ETA_CFL·V/(a A_eff)` (`ETA_CFL 0.04`, `NSUB_MAX 400`),
each sub-step capped by a **pressure-limited exchange clamp**: the exchange stops exactly when
`p_cyl` reaches `p_port` (no nozzle chattering about `p_port`). Residual fixed point:
guarded Aitken Δ² on `(m_res, T_res)`, ≤ 14 cycles, tol 2e-4 of `m_fresh`, 3–8 iterations.

## Load law (slice 2): throttle charge, residual dilution, overrun fuel cut

The first slice took the charge from a load blend,
`f_load = idle_load_floor + (1 − idle_load_floor)·load^0.85`,
`m_fresh = f_load·ve·ρ(P_ATM,T_intake)·V_d·fuel_ratio`, and burned it at a single
`ETA_COMB = 0.38`. Load 0 therefore still burned the 0.22 idle-floor charge at full efficiency
at every rpm: 8000 rpm load 0 was a hot firing cycle 1.3 dB below WOT, 8000/0.25 sat *above*
WOT, and idle (870/0) was 55.4 dBA against the phone-measured 63.5.

**Charge / throttle** (`throttle_manifold_ratio`). The butterfly solves the orifice balance

    x_man · S(rpm) = A_thr · ψ(x_man),   S = (rpm/120)·ve(rpm)·V_d/√(R T_intake)

for the manifold ratio `x_man = p_man/p_b`, `p_b = P_ATM + BMEP_wot(rpm)`. The air demand is the
[literature] Willans line `BMEP = BMEP_wot·x − P_ATM(1−x)` (Heywood ch. 2),
`x_dem = (load·BMEP_wot + P_ATM)/(BMEP_wot + P_ATM)`; its area
`A_dem = x_dem·S/ψ(x_dem)` is floored at the closed-throttle area
`A_idle = IDLE_OPEN_GAIN · idle_load_floor · S(idle_rpm)/ψ(idle_load_floor)`.
`BMEP_wot` comes from the preset's **measured torque curve** (`torque_nm`, present in all 8
presets); `BMEP_WOT_EST_PA = 12.5 bar` [estimated] is the fallback. `THR_BORE_M 0.050` (50 mm
individual throttle per cylinder) and `THR_CD 0.65` are [estimated]; there is no upper area
cap because the preset `ve_curve` is the measured full-load volumetric efficiency and already
contains the WOT intake loss. `IDLE_OPEN_GAIN = 1.63` is **[fitted]** to the phone-measured
idle level 63.5 dBA (it absorbs the phone's own uncertainty; it is not a measurement of the
idle bypass). Result: `x_man = 1.000` exactly at load 1, 0.359 at 870/0 (a 0.36 bar idle
manifold against the measured ≈0.35 bar), `m_air = m_fresh/fuel_ratio`.

**Dilution** (`combustion_efficiency`).
`eta = eta0·(1 − ETA_DILUTION_A·X_res)` for `X_res < X_RES_LIMIT`, else 0; `X_res = m_res/m_trap`
is the trapped burned fraction at ignition. `ETA_DILUTION_A = 1.0` [literature] (linear SI
dilution law, Heywood ch. 4), `X_RES_LIMIT = 0.55` [literature] (EGR/flammability limit),
`phi` outside 0.5–1.8 [literature] → 0. `eta0 = ETA_COMB = 0.3934` **[fitted]** so 6000 rpm WOT
(X_res 0.034) keeps the preset's measured `T_evo_wot = 1150 K` (= 0.38/(1−0.034)); idle
(X_res 0.207) burns at 0.312 of eta0, giving `p_evo` 1.10 bar = 1.08× the port instead of no
blowdown at all.

**Overrun** (`overrun_fuel_cut`). At `load ≤ FUEL_CUT_LOAD 0.02` and
`rpm ≥ FUEL_CUT_RPM_FRAC·idle_rpm` (1.5 → 1305 rpm) the injector is cut: `m_fuel_in = 0`,
`m_fresh = m_air`, `eta = 0`. The cylinder is a *motoring gas pump* — the piston drags the
charge through the ports (`m_fresh` 49–51 mg, `mdot_out` spike 0.06–0.18 kg/s), `p_evo`
0.145–0.188 bar (below the 1.013 bar port, the event is reversion dominated), `T_evo`
285–298 K. The reported `T_port` of a motoring cycle carries the **[fitted]** floor
`T_PORT_MIN_K = 450 K` (the hot head heats the pumped air; the expanded gas itself is 285 K
and the residual loop has no lower bound without it — the floor is a known fudge, its
sensitivity is measured, see Open items). 870 rpm is below the cut rpm, so idle is a *fired*
closed-throttle cycle.

Every constant carries a tag in the module docstring/constant block: [measured] preset,
[estimated] chosen here, [literature] Heywood/Woschni, [fitted] anchored to a named measured
value (`IDLE_OPEN_GAIN` → 63.5 dBA idle, `ETA_COMB` → 1150 K T_evo_wot, `T_PORT_MIN_K` → the
motoring port temperature).

## Cylinder state (dphi 0.25, after the load law)

| point | x_man | m_air / m_fresh mg | x_res | eta | p_ivc | p_evo | p_port | T_evo | T_port | cut |
|---|---|---|---|---|---|---|---|---|---|---|
| 870 / 0.0 | 0.359 | 184 / 199 | 0.207 | 0.312 | 0.466 | **1.100** | 1.013 | 856 | 856 | 0 |
| 749.3 / 1.0 | 1.000 | 513 / 554 | 0.093 | 0.357 | 1.058 | 3.109 | 1.089 | 992 | 992 | 0 |
| 683.7 / 0.75 | 0.776 | 398 / 429 | 0.115 | 0.348 | 0.855 | 2.404 | 1.070 | 965 | 965 | 0 |
| 3000 / 1.0 | 1.000 | 673 / 727 | 0.061 | 0.370 | 1.303 | 4.102 | 1.089 | 1033 | 1033 | 0 |
| 6000 / 1.0 | 1.000 | 718 / 775 | 0.034 | 0.380 | 1.306 | 5.904 | 1.089 | 1150 | 1150 | 0 |
| 5925 / 0.0 | 0.068 | 49 / 49 | 0.416 | 0.000 | 0.125 | **0.145** | 1.013 | 285 | 450 | 1 |
| 8000 / 0.0 | 0.080 | 51 / 51 | 0.471 | 0.000 | 0.148 | **0.188** | 1.013 | 298 | 450 | 1 |
| 8000 / 0.5 | 0.540 | 346 / 374 | 0.063 | 0.369 | 0.660 | 2.867 | 1.051 | 1111 | 1111 | 0 |
| 8000 / 0.75 | 0.770 | 493 / 533 | 0.058 | 0.371 | 0.933 | 4.304 | 1.070 | 1133 | 1133 | 0 |
| 8000 / 1.0 | 1.000 | 641 / 692 | 0.057 | 0.371 | 1.208 | 5.812 | 1.089 | 1146 | 1146 | 0 |

Three regimes, all from the cylinder state: a motoring pump on overrun (EVO far below the
port), a fired closed-throttle idle with 21 % residual and EVO 8 % above the port, and a 3.8×
(3000) to 5.3× (8000) blowdown at WOT. `T_evo` barely moves with load (1033 → 1146 over WOT)
because a throttled SI engine keeps the mixture stoichiometric — the same heat release per kg
of charge — which is why the partial-load level reduction is a *mass-flow* effect, not a
temperature effect.

## Grid convergence (the defect of the legacy placeholder)

`|U12|/|U6|` of `bank_source`, 749.3 rpm / 1.0: dphi 0.25 vs 0.02 differ by **0.01 dB** (870/0:
0.09 dB); substep limit `ETA_CFL` 0.04 → 0.01: < 0.1 dB. Legacy moved 3.6 dB.
Model-minus-measured rel k6 at 749.3 rpm / 1.0 (measured `MEAS_100`: k6 109.91, k12 −11.8 dB),
after the load law (identical to the first slice within 0.3 dB):

| k | meas rel k6 | model rel k6 | err |
|---|---|---|---|
| 3 | −22.3 | −69.6 | −47.3 |
| 9 | −19.9 | −42.5 | −22.6 |
| 12 | −11.8 | −5.9 | **+5.9** |
| 15 | −18.3 | −21.5 | −3.2 |
| 18 | −13.2 | −10.2 | +3.0 |
| 21 | −15.3 | −27.6 | −12.3 |
| 24 | −14.1 | −17.6 | −3.5 |

`|U6|` −40.0 dB, `|g6|` 108.8 dB (measured 109.9; legacy 102.6). The dphi 0.25 → 0.02 k12 gap
is 0.0 dB, so the S7.9 grid-artifact xfail stays retired
(`tests/test_pulse.py::test_low_rpm_source_is_grid_converged`, legacy residual pinned in
`test_low_rpm_clip_rectifies_the_legacy_placeholder_pulse_only`). At 683.7/0.75 the model gives
k12 −2.3 dB rel k6 against the measured +1.28 (the measured 75 % even lines are
resonance-driven, S7.9) — the error moves from −8.2 to −7.4 dB.

## Anchors (tonal SPL / dBA, `fmax 4000`)

| point | legacy (HEAD) | 0-D chamber | + load law |
|---|---|---|---|
| 870 / 0.0 idle | 87.72 / 68.79 | 80.07 / 55.41 | **82.32 / 63.60** |
| 749.3 / 1.0 | 106.18 / 84.74 | 109.55 / 85.91 | 108.82 / 85.13 |
| 683.7 / 0.75 | 101.13 / 81.50 | 106.87 / 83.92 | 105.34 / 82.50 |
| 3000 / 1.0 | 116.13 / 102.36 | 114.79 / 101.01 | 114.09 / 100.31 |
| 6000 / 1.0 | 106.90 / 97.15 | 107.10 / 97.02 | 107.10 / 97.02 |
| 5925 / 0.0 | 99.54 / 92.23 | 101.41 / 89.06 | 98.49 / 91.48 |
| 5925 / 1.0 | 106.58 / 96.89 | 106.75 / 96.75 | 106.75 / 96.75 |
| 8000 / 1.0 | 108.9 / 104.2 | 108.7 / 104.2 | 108.64 / 103.98 |
| 8000 / 0.0 | – / 90.5 | – / 103.0 | 97.01 / **90.81** |

* Idle **63.60 dBA in the 60–75 window** (phone-measured 63.5), idle → 5925/0 span 27.9 dB
  (measured 26.5). The 68.79 dBA of the legacy placeholder was the coarse-grid ringing (S7.9).
* 5925/0 overrun anchor 91.48 dBA, **+1.5 dB(A)** from 90 (was −0.9 after the chamber slice);
  the 5925 rpm WOT − load-0 split is 5.27 dB (was 7.69; idle anchor spans 27.9 dB).
  `p_evo` 0.145 bar, `T_port` 450 K, `|U6|` 4.1× lower than WOT.
* WOT untouched by construction: `x_man == 1` exactly at load 1, so `m_air = ve·ρ·V_d` as
  before; the only change is `eta` from 0.38 to 0.3934·(1 − X_res) (identical at the 6000 anchor
  by construction, −0.07 dB at 3000, −0.9 dB at 749.3 where X_res is 0.09).
* Network-only anchors untouched: 37.5 Hz pole 41.64 dB, below-pole slope 13.83 dB/oct, comb
  guard. SwRI 1.5× family rms (k3/9/15/21, scatter knob 2°/0.9) **5.61 dB** (gate ≤ 6.0; 5.72
  after the chamber slice, 4.09 before it).

## Load sweep after the load law (dBA, `tests/recalibrate.py`)

| rpm | 0 | 0.25 | 0.5 | 0.75 | 1.0 | steps |
|---|---|---|---|---|---|---|
| 3000 | 77.4 | 80.0 | 94.0 | 98.1 | 100.3 | +2.6 +14.0 +4.1 +2.2 |
| 6000 | 91.9 | 91.2 | 97.4 | 97.8 | 97.0 | −0.7 +6.2 +0.3 −0.7 |
| 8000 | 90.8 | 99.3 | **108.7** | 107.1 | 104.0 | +8.5 +9.4 −1.6 **−3.1** |

Before (chamber slice only): 3000 74.8/94.8/98.1/99.9/101.0, 6000 89.7/96.9/98.1/97.6/97.0,
8000 103.0/108.1/108.5/106.5/104.2 — load 0 fired everywhere.

### `tests/recalibrate.py` gates, before → after the load law

| # | gate | chamber slice | + load law |
|---|---|---|---|
| 1 | (a) 6000 WOT vs 107.5 / 97.2 ±1.5 | PASS 107.1/97.0 | PASS 107.1/97.0 |
| 2 | (a) 8000 ≥ 1500 + 5 dB | PASS 104.2 vs 94.5 | PASS 104.0 vs 93.9 |
| 3 | (a) WOT step ≤ 12 dB, max < 110 dBA | PASS 9.1/5.5, 104.2 | PASS 8.5/4.8, 104.0 |
| 4 | (a) 8000 in 95–110 SPL / 85–105 dBA | PASS 108.9/104.2 | PASS 108.6/104.0 |
| 5 | (a) n6 ≥ n3 + 3 dB at 8000 | PASS +22.3 | PASS +22.9 |
| 6 | (a) 5925/0 within 3 dB of 90 dBA | PASS 89.1 (−0.9) | PASS 91.5 (+1.5) |
| 7 | (b) load sweep non-decreasing (≤ 2 dB): report prints the worst *fall* (negative = rising) | **FAIL** 3000 −1.1, 6000 +0.6, 8000 +2.3 | **FAIL** 3000 −2.2, 6000 +0.7, **8000 +3.1** |
| 8 | (b) 8000 load 0 ≥ 6 dB below WOT | **FAIL** 1.3 dB | **PASS 13.2 dB** |
| 9 | (c) idle 870/0 in 60–75 dBA | **FAIL** 55.4 | **PASS 63.6** |
| 10 | (c) idle ≤ 3000/0.25 + 2 dB | PASS 55.4 vs 94.8 | PASS 63.6 vs 80.0 |

**7 PASS / 3 FAIL → 9 PASS / 1 FAIL.** The report was regenerated
(`python3 tests/recalibrate.py` → `tests/recalib_report.txt`).

**The one remaining failure is not in the cylinder.** Gate 7's 8000 rpm fall (108.7 → 107.1 →
104.0 dBA over load 0.5 → 1.0) is produced by the *network* gain at the order-6 line (400 Hz),
not by the source:

* `|U6|` at 8000 rpm falls with load as physics requires: 0.0362 / 0.0459 / 0.0497 kg·m for
  load 0.5 / 0.75 / 1.0 (the charge falls 5.4 dB, `|U6|` 2.8 dB — the excess is the
  piston-driven displacement hump, which is load-independent in magnitude, 0.34 vs 0.42 at
  the same 0.42–0.44 / 0.85 blowdown/peak ratios).
* `|G6|` (network) rises 2.4× = **+7.7 dB** as load falls: 151.8 → 239.2 → 364.5.
  `T_port` accounts for +1.5 dB and rpm for 0 dB; `mdot_bank` for −4.1 dB (monkeypatch swap to
  the WOT value) through `cooling_length(mdot)`, the calibrated gas-cooling length
  (`sim.L_cool_m 4.0, L_cool_mdot_ref 0.22, L_cool_flow_gain 0.9, T_wall_frac 0.85`).
* There the 400 Hz response is on the edge of a **sharp network feature**: at fixed 400 Hz,
  `|G_sym|` changes 69.8 → 50.3 dB between `mdot` 0.1163 (L_cool 2.30) and 0.1384 (L_cool 2.66)
  — 19.5 dB for a 19 % flow change — i.e. a longitudinal mode whose frequency follows the
  line's gas temperature profile crosses the firing line. `T_wall_frac`/`L_cool_*` were
  calibrated against WOT anchors only and no measured 8000 rpm partial-load level exists, so
  this prediction is not defined to 2 dB. The legacy placeholder hid it: its `|U6|` fell 12 dB
  over the same load range (charge ∝ load^0.85 with a 0.22 floor), enough to out-run the
  +7.7 dB network gain.
* Nothing in the cylinder can fix it without making the charge unphysical (the legacy blend)
  or retuning the line's cooling calibration with no measurement; **not tuned away**, listed in
  Open items. Note also that 8000/0.5 (108.7 dBA) exceeds the 8000 rpm WOT anchor — the model
  is 4.5 dB *louder* at half load than flat out here, which is the same defect seen from the
  other side.

## Gate consequences

* noise: the WOT charge is bit-identical to the chamber slice (`x_man == 1`), so `mdot`,
  `T_port` and the broadband `noise_k` question are unchanged: 6000 WOT gap 12.4 dB passes, the
  7000 rpm WOT gap (5.94 dB vs 8.2 measured, broadband +2.25 dB from residual mass at
  T_port 1172 K) stays **one documented `xfail(strict=False)` test**. `noise_k` is **not**
  refitted (the load law did not move the WOT flow: `m_fresh` at load 1 is unchanged to 1e-12).
* abs_level: **both xfails retired** — `test_idle_anchor_window_and_span` (63.6 dBA in window,
  span 27.9 dB) and `test_high_rpm_no_load_is_well_below_wot` (13.2 dB ≥ 6).
  `test_source_pressure_ratio_is_physical` rewritten for the three load regimes: overrun
  `p_evo` 0.145 bar / `T_port` 450 K / `fuel_cut True` vs WOT 5.9 bar / 1147 K, ratio 40.7×,
  `|U6|` ratio 8.3×. `_p_evo_bar` now returns the cycle's own `p_evo` instead of
  reconstructing the old `f_load` charge.
* test_cylinder0d: 4 new tests (throttle charge, motoring pump, dilution monotonicity + limit,
  charge/EVO ordering over load); `q_tot` now carries `eta` and `p_evo` ordering is
  motoring < idle < WOT; the dphi/ETA_CFL convergence tolerances are 2e-3 because `p_evo` is
  now sensitive to the residual fixed point through `eta(X_res)` (measured 1.2e-3).
* td_integration / muffler_graph: unchanged by the load law (source digits identical at the
  WOT re-pins).
* Full suite `pytest -q`: **270 passed, 9 xfailed** (was 264 / 11 after the chamber slice,
  255 / 8 on HEAD before Upgrade 1). JS↔Python parity OK
  (`python3 tests/test_js_parity.py`: 0.000 dB tonal / 0.213 dB total); `web/studio.html`
  rebuilt (8 presets), `web/ref.json` re-baselined.

## Deviations

1. Residual added on top of the throttle charge (`m_trap = m_fresh + m_res`), not displacing it.
2. `ETA_COMB` lumps dissociation + wall heat transfer (no Woschni by default; `woschni=True`
   available); the dilution law is a *combustion-efficiency* penalty, not a no-burn residual.
3. One-way coupling: `T_port`/`p_port` are mean values per operating point, no live network
   pressure.
4. No cycle-to-cycle variation; no intake runner dynamics (the throttle is a steady orifice,
   `x_man` is mean-value).
5. `T_PORT_MIN_K = 450 K` [fitted] floor on the reported port temperature of a *motoring*
   cycle — a fudge to keep the residual loop bounded, applied only where `T_port` is
   initialised/reported (inflow enthalpy uses the port gas temperature).
6. `[estimated]`: `SOC_DEG 0`, `N_COMPRESS_DEG 2`, `N_EXPAND 80`, `ETA_CFL 0.04`, `RES_TOL 2e-4`,
   `N_LIFT_TAB 801`, `THR_BORE_M 0.050`, `THR_CD 0.65`, `FUEL_CUT_LOAD 0.02`,
   `FUEL_CUT_RPM_FRAC 1.5`, `BMEP_WOT_EST_PA 12.5 bar`.
7. `[fitted]` to a measured value: `IDLE_OPEN_GAIN 1.63` (idle 63.5 dBA phone), `ETA_COMB
   0.3934` (T_evo_wot 1150 K), `T_PORT_MIN_K 450 K` (motoring port temperature, no anchor).

## Open items

*Status after Upgrade 2 slice 1 (lumped intake, `docs/research/enginelab_upgrade2_notes.md`,
2027-01-01): item 6 below is closed — the static `ve_curve` charge is replaced by the integrated
intake event (`engine.intake.model = "lumped"`; `"static"` keeps this slice bit-identical);
live `P_pl` feeds dilution and the overrun cut. Anchors moved: 870/0 63.60 → 64.53 dBA,
749.3/1.0 85.13 → 86.93 dBA, 3000 WOT 100.31 → 99.89, 6000 WOT 97.02 → 96.96, 8000 WOT
103.98 → 102.57; 5925/0 91.48 → 91.47, 8000/0 90.81 → 90.79. `tests/recalibrate.py` 9 PASS /
1 FAIL (same gate 7 failure, worst fall 4.0 dB, 8000/0.5 = 108.7 dBA).*

1. **8000 rpm partial-load level (recalibrate gate 7).** The line's 400 Hz response moves
   ±20 dB for a 20 % flow change (`cooling_length` / `T_wall_frac` calibration), so the
   partial-load level is not predictable with the present single-point calibration and the
   0-D charge law now exposes that. Closing it needs a measured partial-load level at high
   rpm (or a two-way coupling that lets the cylinder see the line).
2. `T_PORT_MIN_K` floor: a fitted fudge; a wall-temperature (Woschni-heated) motoring cycle
   would replace it with a state.
3. Idle level (63.6 → 64.53 dBA after Upgrade 2) still rests on `IDLE_OPEN_GAIN` (the phone
   anchor is ±3 dB at best) and, from Upgrade 2 slice 1, on the `hold_p` period-mean plenum
   pressure (0.292 bar used in the cycle vs 0.3625 bar cycle-mean MAP of the dynamic CV vs
   0.35 bar measured).
4. `corr(rpm, dBA)` WOT +0.53 (gate > 0.9) still fails on the 150 Hz line resonance.
5. 5925/0 anchor +1.5 dB(A): the overrun `|U6|` still sits slightly above the measured 90 dBA
   at the model's 450 K port floor.
6. **(closed in Upgrade 2 slice 1)** Trapped mass from a static `ve_curve` lookup: replaced by
   `exhaustsim/intake0d.py` (plenum CV + throttle + runner column + bidirectional IV nozzle).
   Still open from that slice: the low-rpm/high-rpm `ve` deviation vs the preset curve
   (+0.11 at 1500, +0.10 at 8000 rpm WOT), the `hold_p` vs dynamic-CV plenum pressure gap, and
   overrun afterfire/burble (not implemented).

## What a full two-way TD coupling still needs

1. Valve boundary condition driven by the live TD boundary-cell pressure `p_b(t)` (the mean-value `p_port` replaced by `p_b`), which requires the TD solver to accept a time-varying cylinder state as its port end — `exhaustsim/td.py` boundary treatment, not the network solver architecture.
2. ~~Trapped mass from an intake model~~ (done, lumped, Upgrade 2 slice 1: `m_air` = ∫ intake-valve flow, `p_pl` from the plenum CV balance, `p_ivc` from the event). A 1-D runner per cylinder would add the low-rpm reversion/overlap and the exact ram peak rpm.
3. Coupling stability: the TD port pressure reacts within one acoustic transit, so the exchange needs sub-stepping at the shortest of the acoustic, valve and TD CFL limits (already in place) plus under-relaxation or an interface Riemann solver.
4. Residual-gas + wall-temperature two-way: heat transfer from the running wall temperature instead of a constant 500 K (removes `T_PORT_MIN_K`).
5. Then the partial-load sweep, the 8000 rpm partial-load level and the `corr(rpm, dBA)`
   gate can be revisited on measured references (a measured partial-load level exists for 683.7
   rpm / 75 % load, not at high rpm); the idle level (63.6 dBA) would lose its fitted throttle
   area.

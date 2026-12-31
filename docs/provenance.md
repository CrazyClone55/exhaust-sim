# Geometry and parameter provenance

Every number in `data/e46m3_stock.json` is listed here with its tag and, where a source
exists, a URL. The research notes that back this table are
`research/e46m3_exhaust_stock.md` (exhaust hardware) and `research/s54b32_engine.md`
(engine, valvetrain, airflow). The preset itself only carries the string
`"provenance": "research/e46m3_exhaust_stock.md + research/s54b32_engine.md (values tagged
[spec]/[measured]/[estimate])"` — this file is the detailed version of that claim.

Two rows carry a `recalibrated` tag — `resonator.body_d` (57 mm, the perforated core bore,
not the 100 mm shell) and `muffler.stages` (two absorber halves at the 57 mm bore, `loss_a`
4.8 Np/m). Those are modelling choices fitted on the passive network, documented in
`docs/recalibration.md`; they are not hardware measurements and should be read as
"assumed". Everything else below is sourced as tagged.

## Tag meanings

| Tag here | Meaning | Research-note tag |
|---|---|---|
| **measured** | Caliper / ruler / scan on a real car, or a pressure-tap or dyno measurement, quoted with the measurement method. | `[measured]`, `[dyno]` |
| **spec** | Stated in a BMW document (S54 training module, aftersales data, VANOS product info, the MTZ exhaust paper) or a BMW parts catalogue. | `[spec]` |
| **estimate** | Derived from a tagged input by arithmetic or geometry (formula given in the note column). | `[estimate]` |
| **assumed** | No source found. The value was picked so that the model is plausible or so that the chain length matches a measured/bounding figure. Flagged `assumed` where the research notes have a gap. | `[unverified]` or nothing |

Values are millimetres in the preset (`L`, `d`, `width`, ...) and metres/kelvin/bar in SI
inside the code (`MM = 1e-3` in `geometry.py`). Diameters in the preset are **inner**
diameters, which is what the acoustic network uses.

URLs are given once per source in §6 and referenced by their research-note number (`[n]`)
in the tables, e.g. `[stk 10]` = source 10 of `research/e46m3_exhaust_stock.md`,
`[eng 1]` = source 1 of `research/s54b32_engine.md`.

---

## 1. Engine and valvetrain (`engine` block)

| Parameter | Key | Value | Unit | Source | Tag |
|---|---|---|---|---|---|
| Cylinders / layout | `cylinders` | 6, inline | – | S54 training module, "3246 in-line 6" [eng 1] | spec |
| Bore | `bore_mm` | 87.0 | mm | "Bore / Stroke (mm) 87 / 91" [eng 1] | spec |
| Stroke | `stroke_mm` | 91.0 | mm | same [eng 1] | spec |
| Rod ratio | `rod_ratio` | 1.527 | – | 139 mm rod / 91 mm stroke [eng 8] | estimate |
| Compression ratio | `cr` | 11.5 | – | "Compression Ratio 11.5 : 1" [eng 1] | spec |
| Firing order | `firing_order` | 1-5-3-6-2-4 | – | S54 technical data [eng 1][eng 5] | spec |
| Bank A cylinders | `bank_a` | [1,2,3] | – | "Bank 1 or B1 refers to cylinders 1-3" [eng 19] | spec |
| Idle speed | `idle_rpm` | 870 | rpm | "Idle speed ... 870 ± 100 rpm" [eng 7] | spec |
| Redline | `redline_rpm` | 8000 | rpm | "Maximum Engine RPM 8000" [eng 1] | spec |
| Exhaust valve head Ø | `ev.diam_mm` | 30.5 | mm | "Valve Diameter Intake / Exhaust (mm) 35 / 30.5" [eng 1] | spec |
| Valve lift | `ev.lift_mm` | 12.0 | mm | "Valve Lift Intake / Exhaust (mm) 12 / 12" [eng 1] | spec |
| Exhaust port ID | `ev.port_mm` | 38.0 | mm | "1.52\" (38mm) ID exhaust port on the engine head" [eng 16] | spec/unverified |
| Exhaust valves per cyl | `ev.n_valves` | 2 | – | 24-valve head, 4 valves/cyl [eng 1] | spec |
| Duration at 1 mm | `ev.dur_1mm` | 260.0 | deg crank | BMW VANOS table "MSS54 260°/260°" [eng 3] — checking lift not published | spec |
| Seat-to-seat duration | `ev.dur_seat` | 263.0 | deg crank | **assumed**: BMW publishes 260° at an unstated lift; CatCams' S54 grind loses ~38° between 0.1 and 1.0 mm, implying a ~296-300° seat duration [eng 23]; its fast-road 1301803 is 288/280° @0.1 mm and 250/242° @1.0 mm (12.5 mm lift, lift @ TDC 6.55/0.70 mm) and its 260° 1301809 is 260° @0.1 mm / 222° @1.0 mm (11.5 mm) [eng 24], i.e. a 260° S54 exhaust lobe is ~280° at 0.1 mm. 263° sits just above the 260° figure and is what the code uses when `vanos_center_btdc` is present. A 285°/0.17 mm-per-deg analogue was tested and degrades the 75 % order-comb gate (`research/e46m3_geometry_update.md` §5B). A third search pass (2026-12-30) found **no** stock S54 lift-vs-angle curve; the closest published lobe (CatCams 1301809, 260°@0.1 mm, 222°@1.0 mm, 11.5 mm, aftermarket) has a 0.095 mm/deg mean flank against `flank_v = 0.22` (`research/e46m3_exhaust_hardware_update_2026-12-30.md` §2.5) | assumed |
| Lift exponent | `ev.lift_power` | 1.5 | – | **assumed**: `lift = lift_max * sin(pi*u)^1.5`; no published lobe profile | assumed |
| Discharge coefficient | `ev.cd` | 0.62 | – | **assumed**, typical sharp-edged valve/port figure; not sourced from S54 flow data | assumed |
| VANOS centre schedule | `ev.vanos_center_btdc` | `[[870,83],[3000,83],[4500,108],[7000,128],[8000,128]]` | deg BTDC | End points are BMW's exhaust-cam range 83°-128° BTDC [eng 3]. The shape vs rpm between them is **assumed** — the S54 exhaust-cam map is not published in text (gap 3 in [eng §6]). The press kit quotes a 46° exhaust / 60° intake adjustment span [stk 29], 1° more than the 45° the table implies — rounding, no action | spec (range) / assumed (shape) |
| VE peak | `ve_peak` | 1.15 | – | Derived from the BMW torque curve with BMEP/BSFC closure, ±5 % against an OBD MAF log [eng §3] | estimate |
| VE curve | `ve_curve` | 9 points, 0.80 @1000 → 1.15 @4900 → 1.00 @8000 | – | same derivation, table in [eng §3] | estimate |
| Torque curve | `torque_nm` | 9 points, 230 → 365 → 300 Nm | Nm | BMW training-module M3 curve, scaled to the EU 365 Nm peak [eng §3] | estimate |
| EGT at EVO, WOT | `T_evo_wot_K` | 1173 | K (900 °C) | OEM calibrator: "EGTs near 900C ... at peak power and 12.5 AFR" [eng 12] | unverified |
| EGT at EVO, part load | `T_evo_part_K` | 650 | K (377 °C) | **assumed**; no S54 part-load EGT log found | assumed |
| Backpressure | `p_back_bar` | 0.076 | bar (7.6 kPa, 1.1 psi) | Dinan pressure-tap measurement at peak power [stk 15][eng 18]. **Conflicting primary figure**: BMW's system pressure loss is "300 mbar at 8000 rpm … 40 percent better than on the previous model (E36 M3)" [stk 1] = 0.300 bar, 4.0× this value, repeated as "40% less back pressure … than its European-version predecessor" [stk 29]; neither source states the tap location. An S65 (E92 M3) measurement of 0.3-0.4 bar upstream of the primary cats at 6000 rpm [stk 32] is the same order as BMW's figure, and Dinan states that at low rpm stock back-pressure "can't even be measured" [stk 15], supporting the load scaling. Sensitivity: 0.076 → 0.300 costs 1.1-1.6 dB SPL (0.7-1.1 dBA) at 4500-8000 rpm (`research/e46m3_exhaust_hardware_update_2026-12-30.md` §3) | measured (two conflicting points; tap location unknown) |
| Intake air temp | `T_intake_K` | 298 | K | **assumed** (25 °C) | assumed |
| Fuel/air mass ratio | `fuel_ratio` | 1.08 | – | **assumed** from λ ≈ 0.85 (12.5 AFR) at WOT [eng §5] | assumed |
| Idle load floor | `idle_load_floor` | 0.22 | – | **assumed**; idle airflow is not published (gap 8 in [eng §6]) | assumed |
| Crank-angle step | `dphi` | 0.25 | deg | Numerical: ODE and FFT grid resolution | numerics |

---

## 2. Exhaust chain, port → tip (`exhaust` block)

The model is one half of a symmetric system: 3 primaries → collector → cat → section 1 →
H junction → mid_front → resonator → mid_rear → muffler stages → 2 tailpipe edges → radiation.

| Component | Key | Value | Unit | Source | Tag |
|---|---|---|---|---|---|
| Primaries per bank | (count) | 3 | – | "six individual primary pipes of identical length"; 3-into-1 per bank [stk 1] | spec |
| Primary length | `header.primary_L` | [316, 336, 296] mm (bank_a order; 316 nominal ±20) | mm | ~246 mm runner + ~70 mm exhaust port, owner scan of US headers [stk 10] → 316 mm nominal. **Branch 5:** the 3-element list is the as-built unequal-length spread (±20 mm in this preset), tagged **estimate**, not measured — real 3-into-1 headers are never perfectly equal, and the spread breaks the exact two-bank cancellation that nulls orders 3/9/12. Scalar 316 is identical to `[316, 316, 316]`; see §10 | measured (nominal) / estimate (spread) |
| Primary ID | `header.primary_d` | 37 | mm | 40 mm OD, 1.5 mm wall → 37 mm ID [stk 10]. BMW gives "A wall thickness of only 1 mm" for the hydro-formed stainless manifold [stk 1][stk 29] — that is the ECE header; the US cat-in-header part measured 1.5 mm, and the preset keeps the US measurement | measured (1.5 mm) / conflict with the 1 mm OEM figure |
| Collector length | `header.collector_L` | 120 | mm | **assumed**. No stock collector length published; research only notes the US cat is bonded ~30-60 mm behind the collector [stk 12] | assumed |
| Collector ID | `header.collector_d` | 56 | mm | **assumed**. Collector outlet Ø is an explicit gap [stk §12 item 1]; aftermarket 59-63.5 mm and a PipeMax design target of 64-70 mm bracket this number [stk 10][eng 15]. Still no source after the 2026-12-30 pass | assumed |
| Catalyst present (US) | `cat.enabled` | true | – | US cars carry the cats in the header assembly [stk 12][eng 1] | spec |
| Catalyst length | `cat.L` | 260 | mm | "convertor body ~250-350 mm" [stk §4] | estimate |
| Catalyst body ID | `cat.body_d` | 120 | mm | "roughly 100-130 mm Ø and 100-150 mm length" per monolith [stk §4] | estimate |
| Catalyst sections | `cat.n_sec` | 2 | – | "Two cylindrical metal monoliths ... in sequence for each catalytic converter" [stk 1] | spec (unused by code, see §5) |
| Catalyst packing loss | `cat.loss_a` / `cat.loss_p` | 1.5 Np/m @1 kHz / 0.5 | Np/m, – | **assumed** damping for the monolith brick; no acoustic measurement of a stock S54 cat found | assumed |
| Section 1 length | `section1.L` | 350 | mm | **assumed**. Research estimates section 1 at ~800-1100 mm [stk §11]; the preset splits that run between `section1.L` and `mid_front.L` | assumed |
| Section 1 ID | `section1.d` | 54 | mm | 2.25 in (57 mm) OD less 2 × 1.5 mm wall [stk 7] | estimate |
| H-pipe length | `hpipe.L` | 250 | mm | **assumed** (an effective length, not geometry). Research places the crossover "at the beginning of section 2" [stk 14][stk 1] but publishes no stock length. (The 250 mm figure in [eng 15] is a PipeMax design target, not a stock measurement.) A 2.5 in twin-tube replacement for section 2 has its two pipes 9/16 in (14 mm) apart, c/c ~77 mm [stk 27], so a stock-layout spool is ~75-100 mm; setting `hpipe.L` = 77 mm gives n3-n6 = -4.5 dB at 4000 rpm against the measured +4.6 dB (`research/e46m3_geometry_update.md` §5A), so 250 mm is kept as a fitted effective length. | assumed |
| H-pipe ID | `hpipe.d` | 57 | mm | same tube as section 2, 60 mm OD less wall [stk 8][stk 9] | estimate |
| H-pipe damping | `hpipe.loss_a` / `loss_p` | 1.5 Np/m / 1.2 | Np/m, – | **assumed**; preset note: "damping needed to kill undamped quarter-wave stub resonance (~690 Hz)" — a modelling fix, not a measurement | assumed |
| H-pipe flow fraction | `hpipe.flow_frac` | 0.0 | – | **assumed**: mean flow in the stub is taken as zero | assumed |
| Section 2 front length | `mid_front.L` | 550 | mm | **assumed** split of a ~1750 mm section 2 [stk 16] | assumed |
| Section 2 front ID | `mid_front.d` | 57 | mm | "the factory section 2 utilizes two 60mm diameter tubes" [stk 14]; 60 mm OD less 2 × 1.5 mm [stk 8] | estimate |
| Intermediate resonator | `resonator.enabled` | true | – | one resonator in section 2 [stk 1]; "straight-through and not a crossover design" [stk 27], "tiny straight through resonator halfway down" the section [stk 7] | spec |
| Resonator length | `resonator.L` | 230 | mm | 1.8 dm³ body [stk 1], geometry example "Ø 100 mm × 230 mm" [stk §6]; the 1.8 dm³ is the shell envelope (Ø 100 × 230 = 1.81 dm³) — a 57 mm bore at 230 mm would hold only 0.59 dm³ (`research/e46m3_exhaust_hardware_update_2026-12-30.md` §2.4), and no shell length is published | estimate |
| Resonator body ID | `resonator.body_d` | 57 | mm | **model bore**, not a measurement: the shell is a 100 mm can around a 57 mm perforated straight-through core [stk §6] [stk 1], and the preset sets the 1-D bore to the pipe diameter so the expansion does not add a 300–450 Hz tilt. See `docs/recalibration.md` | assumed (recalibrated) |
| Resonator damping | `resonator.loss_a` / `loss_p` | 4.0 Np/m / 1.1 | Np/m, – | **assumed** (straight-through, packed). BMW M: the intermediate silencer has **no** adsorption wool ("gives the motor-sport sound") and its one-piece casing is the only double-walled one in the system [stk 1] §4.2.2/§8.1, i.e. the real damping is reflective/geometric; the straight-through (non-crossover) layout is confirmed by [stk 27]. `loss_a 4.0` therefore stands as an absorptive placeholder, not a sourced value (open item, 2026-12-30) | assumed |
| Section 2 rear length | `mid_rear.L` | 700 | mm | **assumed** split of section 2 | assumed |
| Section 2 rear ID | `mid_rear.d` | 57 | mm | as `mid_front.d` [stk 14] | estimate |
| Rear silencer present | `muffler.enabled` | true | – | [stk 1] | spec |
| Rear silencer length | `muffler.L` | 1200 | mm | **estimate** from the 40 dm³ volume, "~1150-1250 × ~200 × ~175 mm" [stk §7.1][stk 1][stk 22]. BMW's sizing rule "factor 'X' should not be less than 12 times the swept volume" [stk 1] gives 12 × 3.246 = 38.95 dm³, so 40 dm³ is the minimum compliant can and the 42 dm³ envelope cannot be much smaller | estimate |
| Rear silencer width | `muffler.width` | 200 | mm | same (no published bounding box — gap 4 in [stk §12]) | estimate |
| Rear silencer height | `muffler.height` | 175 | mm | same | estimate |
| Rear silencer inlet ID | `muffler.inlet_d` | 57 | mm | 60 mm OD section-2 pipe mating flange [stk 8] | estimate |
| Rear silencer outlet ID | `muffler.outlet_d` | 60 | mm | tailpipe ID [stk 18] | measured |
| Shell wall | `muffler.wall` | 1.0 | mm | "two deep-drawn sheet-metal half-shells" [stk 1]; sheet gauge not published; all pipes and silencers are single-walled except the intermediate silencer [stk 1] §8.1 | assumed (unused, §5) |
| Muffler stages | `muffler.stages` | absorber 0.5 / absorber 0.5 (`loss_a` 4.8, `loss_p` 1.2) | fraction of L, Np/m | Cut-open photo shows a three-chamber layout [stk 26][stk 7]; the guide describes "perforated tubes and one crossover chamber" and a 56 lb (25.4 kg) can [stk 7], but the preset models the can as one packed absorbing path at the 57 mm bore, split in two equal halves; `loss_a` 4.8 Np/m @1 kHz and the split are **calibrated on the passive network** (`docs/recalibration.md`), not measured; the calibration only constrains the law below the 400 Hz knee (1.1 Np/m @300 Hz, 1.6 @400 Hz), above which `packing_attenuation` (`docs/physics.md`) follows the Delany–Bazley f^0.4 scaling of the porous packing — 2.30 Np/m @1 kHz, 3.04 @2 kHz — rather than extrapolating the power law (which is what produced the superseded −21.1 / −50.9 dB/oct tilt). BMW describes the can as "mainly ... an absorption silencer" with reflection and absorption sections and one chamber acting as a resonator [stk 1]. The earlier chamber 0.22 / absorber 0.56 / chamber 0.22 chain (§1 of `docs/recalibration.md`) put a transmission zero at ~400 Hz and was dropped BMW §4.2.3: "one chamber of the rear silencer acts as a resonator. The twin exhaust flows are divided to obtain the four tailpipes in this chamber", and Advantex glass is the only absorbent [stk 1]; the forum phrase "one crossover chamber" [stk 7] is not supported as *mixing* — the flows turn 180°/360° to reach the tips [stk 15][stk 1] | assumed (layout: spec, fractions: recalibrated) |
| Tailpipe length | `tailpipe.L` | 160 | mm | "~120-180 mm visible" [stk §11]; no published protrusion or internal stub length (2026-12-30 pass: still none) | estimate |
| Tailpipe ID | `tailpipe.d` | 60 | mm | "65mm outside ... 2.5mm wall tubing" [stk 18]; the stock tips are "cylindrical, chrome-plated", in two bumper cutouts and "can be easily replaced individually" [stk 1], riveted onto the outlets (70 mm is the smallest tip sold as a direct swap [stk 30][stk 28]) — consistent with a 65 mm OD outlet | measured |
| Tips per side | `tailpipe.n_per_side` | 2 | – | "Two pairs of cylindrical ... tailpipes in two cutouts" [stk 1] | spec |
| Tip lateral position | `tailpipe.y_tip` | 0.68 | m | **assumed**. Distance from vehicle centreline; the C-pillar to tip position is not published anywhere (gap 7 in [stk §12]); 2026-12-30 pass found nothing new | assumed |
| Tip pitch | `tailpipe.y_pitch` | 0.14 | m | **assumed** — pair centre-to-centre spacing is gap 7 in [stk §12]; a third search pass (2026-12-30) found no measurement either | assumed |
| Tip height | `tailpipe.z_tip` | 0.35 | m | **assumed** (equals mic height, so the vertical path difference is zero); no published tip height or cut-out dimension | assumed |

Chain length check: 316 + 120 + 260 + 350 + 550 + 230 + 700 + 1200 + 160 = 3886 mm of
straight duct per bank, against a research estimate of "≈ 3.2-3.6 m" total port→tip
[stk §9]. The extra length sits in the modelled muffler (1200 mm for a 40 dm³ can whose
internal path is 0.5-0.8 m per the photo and Dinan's 180°/360° turns [stk 15]).

---

## 3. Simulation and observer parameters (`sim` block)

| Parameter | Key | Value | Unit | Source | Tag |
|---|---|---|---|---|---|
| Mic distance behind tip plane | `sim.mic.dist` | 1.0 | m | **assumed**; BMW/ECE drive-by figures use "tailpipe right of 50 cm / 45 degrees" [stk §10.1], a 0.5 m, 45° point the model does not implement. The preset is the ISO 5130 static-test geometry (0.5 m, 45°±5°) scaled to a 1 m axial stand-off | assumed |
| Mic lateral offset | `sim.mic.offset` | 0.9 | m | **assumed**. Gives 42° azimuth at a 1.345 m slant distance (ISO 5130 is 45°±5° at 0.5 m). Earlier 0.35 m (19°) was dropped: the four-tip antiresonance landed on the 8000 rpm 6th order at 400 Hz (`docs/recalibration.md`) | assumed |
| Mic height | `sim.mic.height` | 0.35 | m | **assumed**; equals `tailpipe.z_tip` so the vertical path difference is zero. ISO 5130 requires the mic ≥ 0.2 m above ground and no closer than 0.2 m to the vehicle | assumed |
| Ambient temperature | `sim.T_amb_K` | 293.15 | K | **assumed** standard condition, matches `physics.T_AMB` | assumed |
| Cooling length | `sim.L_cool_m` | 4.0 | m | **assumed**: `T_wall = T_amb + frac·(T_port − T_amb)`, `T(x) = T_wall + (T_port − T_wall)·exp(-x/L_cool)`; no gas-temperature profile along the chain is published | assumed |
| Wall-temperature floor | `sim.T_wall_frac` | 0.85 | – | **assumed**; the gas cools toward the pipe wall, not to ambient (wall is still hot at WOT). At 6000 rpm WOT it gives `T_wall` ≈ 1029 K and a tailpipe gas temperature of ≈ 1051 K — hot against typical 700–900 K tailpipe EGT, but there is no thermocouple datum in `research/` to fit. `corr(rpm,dBA)` changes by < 0.01 over frac 0.5–1.0 | assumed |
| Cooling-length flow reference | `sim.L_cool_mdot_ref` | 0.22 | kg/s | **assumed** (≈ WOT flow per bank at 6000 rpm) | assumed |
| Cooling-length flow gain | `sim.L_cool_flow_gain` | 0.9 | – | **assumed** calibration of `L_cool` vs mass flow, clipped to [0.25, 2.5] × `L_cool_m` | assumed |
| SPL calibration offset | `sim.spl_cal_db` | 0.0 | dB | **unused** by the code (no `spl_cal_db` read anywhere in `exhaustsim/`); the level scale is its own 20 µPa reference (CLI `--spl-ref` default 132.0 dB, no calibration offset) | n/a |
| Broadband noise constant | `sim.noise_k` | 0.0075 | – | **assumed** empirical K in `W = K·ρ·U_pk^8·D²/c^5`; calibrated so the broadband floor sits 10–15 dB under the tonal level at 6000–7000 rpm WOT (95.0 dB SPL / 92.2 dBA, 14.4 dB down at 6000 rpm WOT on the E46). Value 0.0045 before Branch 3: the ground term lifts the tonal ~+3 dB and the broadband layer has no ground term, so K was raised +2.2 dB in power to restore the window; it remains un-rescaled per engine. See `exhaustsim/noise.py` and `tests/test_noise.py` | assumed |
| Broadband noise trim | `sim.noise_gain_db` | 0.0 | dB | **assumed** | assumed |
| Pulse-synchronous noise modulation | `sim.noise_pulse_mod` | true | – | **assumed**; multiplies the calibrated broadband amplitude by the normalised blowdown mass-flow waveform (unit mean square, level unchanged); `noise.pulse_modulation`. Code default true | assumed |
| Noise modulation exponent | `sim.noise_pulse_exp` | 1.0 | – | **assumed**; 1 = amplitude ∝ ṁ (power ∝ ṁ²), 2 = amplitude ∝ ṁ² (Lighthill `U⁸ ~ ṁ⁴`). Code default 1.0; no measurement of the modulation depth | assumed |
| Cycle jitter, blowdown pressure | `sim.cycle_jitter_amp` | 0.03 | relative, ± | **assumed**; per-720° Gaussian half-width of the blowdown peak pressure (σ = half/3, clipped); zero-mean, average levels unchanged. Code default 0.0 (deterministic render) | assumed |
| Cycle jitter, EVO timing | `sim.cycle_jitter_deg` | 0.5 | deg CA, ± | **assumed**; per-cycle Gaussian half-width of exhaust-valve-opening timing (σ = half/3, clipped); applied as `exp(−j n 2π dθ/720)`. Code default 0.0 | assumed |
| Cycle jitter seed | `sim.cycle_jitter_seed` | 7 | – | RNG seed (`source.cycle_jitter`), reproducible renders | n/a |
| Overrun pop model | `sim.overrun_pops` | true | – | **assumed**; enables `overrun.overrun_pops`; CLI `--no-overrun` skips the layer. No measured afterfire data exists | assumed |
| Overrun trigger | `sim.overrun_thresh` | −1.5 | 1/s | **assumed**; `d(load)/dt` below this opens a window (above `overrun_min_rpm`, `np.gradient` on the frame grid) | assumed |
| Overrun minimum rpm | `sim.overrun_min_rpm` | 3500 | rpm | **assumed**; window requires rpm above this | assumed |
| Overrun load ceiling | `sim.overrun_load_max` | 0.15 | – | **assumed**; window stays open while `load <=` this | assumed |
| Overrun window cap | `sim.overrun_max_dur` | 1.5 | s | **assumed** | assumed |
| Overrun pop rate | `sim.overrun_pop_rate` | 14 | 1/s | **assumed**; Poisson rate inside a window, at least one pop per window | assumed |
| Overrun pop gain | `sim.overrun_pop_gain_db` | 12 | dB | **assumed**; median pop peak relative to the RMS of the local tonal signal in the window; 30 % get −10 dB ("soft burble"), clipped −24…+18 dB | assumed |
| Overrun pop gain spread | `sim.overrun_pop_spread_db` | 5 | dB | **assumed**; lognormal σ of the pop strength | assumed |
| Overrun pop bandwidth | `sim.overrun_pop_fmax` | 6000 | Hz | **assumed**; 4th-order roll-off of the pop source spectrum (DC-blocked below 30 Hz); capped by the sweep `f_max` | assumed |
| Overrun pop seed | `sim.overrun_seed` | 7 | – | RNG seed for the pop times, gains and bank choices | n/a |

Keys that the code reads but the stock preset does not contain (defaults from
`physics.py` / `geometry.py` / `sweep.py`): `sim.loss_scale` (1.0), `sim.junction_mdot_floor`
(0.0), `sim.dispersion` (0.0), `engine.T_part_rpm_gain` (0.0), `engine.source_flow`
("clip"), `engine.ev.evo_btdc` (42°), `engine.ev.evc_atdc` (18°). The last two are
ignored when `dur_seat` > 0 and `vanos_center_btdc` is present, which is the case for the
stock preset.

---

## 4. Gearbox (`gearbox` block)

| Parameter | Key | Value | Unit | Source | Tag |
|---|---|---|---|---|---|
| Gear ratios | `ratios` | 4.23, 2.53, 1.67, 1.23, 1.00, 0.83 | :1 | "Getrag Type D six-speed manual gearbox with the following ratios: 4.23 (1), 2.53 (2), 1.67 (3), 1.23 (4), 1.00 (5), 0.83 (6)" — BMW M Registry E46 M3 FAQ, https://bmwmregistry.com/model_faq.php?id=19 | spec (secondary source) |
| Final drive | `final_drive` | 3.62 | :1 | same page, "mated to a 3.62:1 final drive" | spec (secondary source) |

The ratios are used by `sched_gears` (CLI `--schedule gears`) to compute the rpm drop
across an upshift; the final drive is not used by any calculation.

---

## 5. Preset keys that are read by nothing

Verified by grepping `exhaustsim/` for each key:

| Key | Where it appears | Note |
|---|---|---|
| `engine.ev.dur_1mm` | preset only | `engine_from_dict` reads `dur_seat`, never `dur_1mm`. Kept as a record of BMW's 260° figure. |
| `engine.torque_nm` | preset only | The torque curve is documentation of where `ve_curve` came from. |
| `exhaust.cat.n_sec` | preset only | The cat is modelled as one duct of length `cat.L` with `nseg=3`; the two-monolith internal structure is not resolved. |
| `exhaust.muffler.wall` | preset only | Wall thickness has no acoustic effect in a plane-wave duct model. |
| `sim.spl_cal_db` | preset only | Superseded by the CLI `--spl-ref` map (see `docs/physics.md` §7). |

---

## 6. Source list

Exhaust system (`research/e46m3_exhaust_stock.md`):

1. C. Eichmueller et al. (BMW M GmbH / ArvinMeritor), *The Exhaust System for the New BMW M3*, MTZ 3/2001 — http://www.unofficialbmw.com/images/BMW_M3_Exhaust_System.pdf (mirror: https://www.scribd.com/document/147095445/BMW-M3-Exhaust-System)
2. BMW parts catalogue, E46 M3 S54 USA, exhaust system index — http://bmwfans.info/parts-catalog/E46-Coupe/USA/M3-S54/browse/exhaust_system/
3. BMW parts catalogue, USA, catalytic converter/front silencer 18107832909 — http://bmwfans.info/parts-catalog/E46-Coupe/USA/M3-S54/browse/exhaust_system/catalytic_converter_front_silencer/
4. BMW parts catalogue, USA, intermediate pipe/rear muffler — http://bmwfans.info/parts-catalog/E46-Coupe/USA/M3-S54/browse/exhaust_system/intermediate_pipe_rear_muffler/
7. "E46 M3 Definitive Exhaust Guide", bimmerforums — https://www.bimmerforums.com/forum/showthread.php?2163080-E46-M3-Definitive-Exhaust-Guide
8. "E46 M Exhaust Fabrication Measurements", bimmerforums — https://www.bimmerforums.com/forum/showthread.php?1186848-E46-M-Exhaust-Fabrication-Measurements
9. MotoIQ, "E46 BMW M3 Turbo: Part 2" — https://motoiq.com/e46-bmw-m3-turbo-part-2-splitter-diffuser-3-5-in-exhaust-and-dyno-testing/
10. "S54 Header Design talk", NA M3 Forums (US header scan: 40 mm OD, 37 mm ID, 246 mm runner, 70 mm port) — https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/323893-s54-header-design-talk
11. Supersprint E46 M3 programme ("65mm factory-like tips") — https://www.supersprint.com/en-us/supersprint-performance-sport-exhaust-bmw-e46-m3.aspx
12. The Buildjournal, "E46 M3 Header Guide" (US cats in header) — https://thebuildjournal.com/reviews/e46-m3-header-guide/
14. Rogue Engineering E46 M3 X-Pipe (stock section 2 = 2 × 60 mm + H crossover + small resonator) — https://www.bimmerworld.com/Exhaust/Resonators-Mid-Pipes/Rogue-Engineering-E46-M3-X-Pipe.html
15. S. Dinan, *Dinan's E46 M3 Exhaust* white paper (1.1 psi backpressure, 180°/360° turns) — https://documents.holley.com/d660-4604_white_paper.pdf
16. Status Gruppe, E46 M3 Section 2 X-Pipe (packaging 69 × 12 × 7 in → ~1.75 m) — https://www.statusgruppe.com/product/bmw-e46-m3-section-2-x-pipe/
18. 1Addicts thread with CSL tailpipe measurement (65 mm OD, 2.5 mm wall) — https://www.1addicts.com/forums/showthread.php?t=540146
19. bimmerforums "Exhaust Tip Size" (stock tips ~63 mm OD) — https://www.bimmerforums.com/forum/showthread.php?2484856-Exhaust-Tip-Size
22. Malian Exhausts E46 M3 rear section (shipping box 22 × 113 × 65 cm) — https://malianexhausts.com/product/bmw-e46-m3-exhaust-backbox-quad-carbon-tips-98-05/
23. E46 M3 coupé dimensions — https://www.auto-data.net/en/bmw-m3-coupe-e46-3.2i-24v-343hp-9872
26. Cut-open stock E46 M3 muffler photograph (EuroWise) — http://i.imgur.com/1GP4tzq.jpg
27. NA M3 Forums, "Review: SuperSprint Twin tube (2x2.5 in) Section 2" (owner measurement: 9/16 in between the two pipes; factory resonator straight-through, not a crossover; crossover must sit in the stock location) — https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/4278-review-supersprint-twin-tube-2x-2-5-section-2?p=6024
28. NA M3 Forums, "Replacement exhaust tips for stock section 3" (OEM-style replacement tips 70/76/83 mm; "70mm is too small ... 76mm minimum for e46"; stock tips riveted) — https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/241999-replacement-exhaust-tips-for-stock-section-3
29. BMW M GmbH, "The new BMW M3" press kit, exhaust section (1 mm stainless header walls, "40% less back pressure", L-shaped rear muffler/resonator, four polished outlets) — http://www.unofficialbmw.com/images/E46%20M3%20press%20release.pdf
30. Hack Engineering, Burkhart Engineering 70 mm slash-cut exhaust tips, E46 M3 ("direct swap for the original riveted tips") — https://www.hackengineering.co.uk/product/burkhart-engineering-70mm-slash-cut-exhaust-tips-e46-m3/
31. NA M3 Forums, "M3 Weight Data Thread" (owner weighings, 2020-11-16: headers 18.5 lb, section 1 14 lb, section 2 20.5 lb, muffler 53.15 lb, Dinan muffler 44.05 lb) — https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/67786-m3-weight-data-thread
32. Supersprint, "Exhaust Anatomy — step on the gas" (0.3-0.4 bar measured upstream of the primary cats, E92 M3 S65, 6000 rpm — different engine, magnitude cross-check only) — https://www.supersprint.com/public/file/485-15395-155951.pdf

Branch 5 additions (muffler internals; full table with per-number tags in
`research/e46m3_exhaust_internals.md` §1):

33. e90post, "DIY: OEM exhaust mod" (E46 M3 muffler cut open: fibre glass packing, short perforated stubs wrapped in steel wool, long perforated pipes) — https://www.e90post.com/forums/showthread.php?t=982010
34. ZPost, "OEM ///M mufflers gutted" (S54 twin can: long-strand fibre glass, spot-welded baffles, long perforated pipe, Y-split) — https://www.zpost.com/forums/showthread.php?t=755714
35. PistonHeads, "E46 M3 Exhaust" (stock perforated pipes with lagging behind the perforations) — https://www.pistonheads.com/gassing/topic.asp?t=1511082
36. MotoIQ, "Project E46 M3 Part 7 — Magnaflow vs Corsa cat-backs" (Magnaflow straight perforated flow-through with gradual bends, mesh + acoustic mat; Corsa RSC tuned reflective side chambers) — https://motoiq.com/project-e46-m3-part-7-magnaflow-vs-corsa-cat-back-exhausts/2/
37. LSX Magazine, "A Look Inside Corsa's Patented RSC Exhaust Technology" (tuned closed side chamber reflecting the drone frequency 180° out of phase) — https://www.lsxmag.com/tech-stories/exhaust/a-look-inside-corsas-patented-rsc-exhaust-technology/
38. Nam3forum, "Exhaust realization" (no Helmholtz resonator in the stock E46 system per teardowns) — https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/364588-exhaust-realization/page3

Engine (`research/s54b32_engine.md`):

1. BMW S54B32 training module — https://bmwtuning.co/wp-content/uploads/2023/09/S54B32TrainingModule.pdf (mirror read 2026-12-28: https://www.billswebspace.com/MS54B32TrainingModule.pdf — valve 35/30.5 mm, lift 12/12 mm, spread 70-130° / 83-128°, exhaust clearance 0.28-0.33 mm, default stop = exhaust advanced 83°)
3. BMW "Product Info VANOS" (260°/260°, 70-130° / 83-128°) — https://archive.org/stream/BMWProductInfoVanos/BMW%20Product%20info%20%20Vanos_djvu.txt
5. BMW aftersales technical data — https://www.scribd.com/document/133712884/BMW-M3-Aftersales-Training-Information
7. Idle speed 870 ± 100 rpm — https://torqfix.com/engine/S54
8. Rod 139 mm, compression height — https://mywikimotors.com/bmw-s54/
12. m3forum archive "Tuning VANOS timing and Ignition timing" (EGT ~900 °C, WOT scheduling) — https://nam3forum.com/forums/filedata/fetch?id=301037
15. "S54 header design talk" (PipeMax targets) — https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/323893-s54-header-design-talk
16. CPI S54 step headers (38 mm port ID) — https://www.bimmerforums.com/forum/showthread.php?2101026-CPI-S54-Step-headers-and-anti-RASP-section-with-200-cell-high-flow-cats
18. Dinan white paper (1.1 psi at peak power) — https://documents.holley.com/d660-4604_white_paper.pdf
19. Pelican Parts oxygen-sensor article (bank 1 = cyl 1-3) — https://www.pelicanparts.com/BMW/techarticles/BMW-3-Series-E46/26-FUEL-Oxygen_Sensor_Replacement/26-FUEL-Oxygen_Sensor_Replacement.htm
23. CatCams S54 camshaft datasheet (duration @0.1 mm / @1.0 mm) — http://www.catcams.com/products/camshafts/datasheet.aspx?ENGINE_id=302&CAMSETUP_id=1535&Language=english
24. CatCams S54 1301803 datasheet (288/280 @0.1 mm, 250/242 @1.0 mm, 12.75/12.5 mm lift, lobe 83°(128°), lift @ TDC 6.55 (0.70) mm) and 1301809 (260/222 @0.1/1.0 mm, 11.5 mm, lift @ TDC 5.00 (0.37) mm) — http://www.catcams.com/products/camshafts/datasheet.aspx?ENGINE_id=302&CAMSETUP_id=1533&Language=english ; http://www.catcams.com/products/camshafts/datasheet.aspx?ENGINE_id=302&CAMSETUP_id=2530&Language=english
25. Same S54B32 training module, alternate host (Bills Webspace mirror of [eng 1]) — https://www.billswebspace.com/MS54B32TrainingModule.html

Gearbox:

- BMW M Registry, FAQ E46 M3 — https://bmwmregistry.com/model_faq.php?id=19

---

## 7. Gaps carried into the preset

These are the numbers that the model needs and the research could not source. They are all
tagged **assumed** above; they are the first candidates for correction when measurements
arrive.

1. Header collector diameter and length. Aftermarket and PipeMax values bracket it; no
   stock value exists.
2. Catalyst can diameter, monolith diameter and monolith length. BMW publishes cell density
   (200 cpi), foil gauge (40 µm) and the two-monolith layout only.
3. Rear silencer bounding box and internal partition positions. The 40 dm³ volume and
   "transverse, two half-shells, absorption plus reflection sections" are documented; the
   1200 × 200 × 175 mm box is inferred — the 12 × swept-volume rule says 40 dm³ is the minimum compliant can, and no catalogue drawing (Klarius/Bosal/Ernst/IMASAF) or part-number page with dimensions exists (2026-12-30). The preset no longer resolves the internal
   partitions at all: `muffler.stages` is two absorber halves (0.5 / 0.5) on a 57 mm bore
   with `loss_a` 4.8 Np/m, so **the 40 L volume's area expansion is not represented** — only
   its dissipation is. A measured insertion-loss curve for the stock can would be the datum
   needed to separate absorption from expansion. **Branch 5 update:** the E46 presets now carry
   the internal partitions as `muffler.topology` (chambers 336 / 336 / 228 mm + 240 mm end
   pocket, perforated core 336 mm, Helmholtz pocket 3.59 L per bank — photo-derived
   `[estimate]`), so the 40 L expansion is represented; the partition positions remain
   unresolved estimates, see §10 and `research/e46m3_exhaust_internals.md` §2.
4. Tailpipe pair centre-to-centre spacing and protrusion (gap 7 in [stk §12]); preset uses
   pitch 0.14 m, y_tip 0.68 m, length 160 mm. Still unsourced after the 2026-12-30 pass; the tip OD is bracketed at 63-70 mm only (E36 63 mm [stk 19], CSL 65 mm [stk 18], 70 mm direct-replacement tip [stk 30]).
5. Section 1 length: research says ~800-1100 mm for the assembly, including a resonator on
   one side only [stk 13]. The preset models one straight 350 mm duct per bank and no
   side-specific resonator.
6. VANOS exhaust-cam target table vs rpm (gap 3 in [eng §6]): only the 83°-128° range and
   the "retarded at high rpm" direction are sourced.
7. Part-load EGT, idle airflow, and the WOT λ table are approximations; `T_evo_part_K`,
   `idle_load_floor` and `fuel_ratio` are assumptions.
8. Low-frequency behaviour of the rear silencer (Helmholtz action of the "crossover
   chamber" and the "effective tailpipe length ... matched to the silencer volume"
   [stk 1]) is not representable in the current uniform-duct stage chain. **Branch 5 update:**
   it is now modelled — the pocket behind the outlet chamber is a `helmholtz` side branch on the
   outlet node (analytic f_H 137.3 Hz at 293 K, 188.2 Hz at the 551 K gas temperature at
   6000 rpm WOT), see §10 and internals.md §7.1–§7.2. Measured notch data for the stock can is
   still the gap. No source shows the two flows *mixing* inside the can: the "crossover chamber" of [stk 7] is, per BMW, a resonator/divider chamber with 180°/360° turns [stk 15].
9. Back-pressure vs rpm. BMW publishes one system figure (300 mbar at 8000 rpm [stk 1]) and
   Dinan one (1.1 psi at 7900 rpm [stk 15]); they differ 4×, the tap point is unpublished in
   both, and no curve exists. The preset uses the Dinan value scaled by load; switching to
   BMW's figure costs 1.1-1.6 dB SPL (`research/e46m3_exhaust_hardware_update_2026-12-30.md` §3).
10. Stock exhaust cam lift-vs-angle. No lift curve is published; `flank_v`, `lift_power`,
    `dur_seat` and `flank_ramp_deg` remain assumed (third search pass, 2026-12-30).

## 8. Derived presets

`data/e46m3_cat_back.json`, `e46m3_muffler_delete.json`, `e46m3_resonator_delete.json`,
`e46m3_sport.json` and `e46m3_straight_through_race.json` each carry a per-component
`_provenance` dictionary that states whether a section is kept from the stock preset or
replaced with an assumed value, plus a `_notes` string describing the intended physical
change. Those annotations are the provenance for anything not listed in §1-§3 above; the
stock preset has neither key.

## 9. Other engines

Two presets model other cars and carry their own `engine` and `gearbox` blocks with the
shared `sim` block. Their full parameter tables, with per-value `[spec]` / `[measured]` /
`[estimate]` tags and source URLs, are in the research notes named in each file's
`provenance` string:

| Preset | Research note | Engine | Notes |
|---|---|---|---|
| `data/nissan_vq35de_350z_stock.json` | `research/vq35de_350z.md` | VQ35DE 3.5 V6, 2003–2006 350Z, 287 hp | bore 95.5 / stroke 81.4 mm, 10.3:1, 6600 rpm redline, firing order 1-2-3-4-5-6, banks [1,3,5] / [2,4,6], FS6R31A 6MT |
| `data/audi_s4_3.0t_supercharged_stock.json` | `research/ea837_s4.md` | EA837 3.0 TFSI supercharged V6, B8 S4, 333 PS | bore 84.5 / stroke 89.0 mm, 10.3:1, 7000 rpm redline, firing order 1-4-3-6-2-5, boost folded into `ve_curve` (no compressor stage), fixed exhaust cam |

Values that the model cannot represent are stated in each file's `note` strings rather than
silently dropped: the S4 has no compressor/intercooler model and a constant `T_intake_K`,
the 350Z has no measured muffler internals (absorptive `loss_a` follows the E46 convention),
and both use the E46-fitted `sim.noise_k` and the inline-six source model with a two-bank
split.

---

## 10. Branch 5 muffler-graph topology (E46 presets only)

The six E46 presets carry an optional `topology` block under `exhaust.resonator` and
`exhaust.muffler` (schema in `docs/research/branch5_muffler_networks.md` §1:
`{in, out, elements[]}`, elements `duct` / `perforated` / `chamber` / `helmholtz`, lengths mm,
volumes L, diameters **inner**). When present, the builder uses the graph instead of the
`stages` / `body_d` bore chain, so those keys are now the non-topology fallback only. The
graphs are one bank of the symmetric system: `area_scale` = 1.0 for the resonator (the
preset value is already the per-bank share) and 0.5 for the rear can (the preset volume is
half of the shared 40 dm³ can).

Geometry, tags and the per-number sources are in `research/e46m3_exhaust_internals.md` §2–§5;
the measured model response (6000 rpm WOT ladder, TL probes, analytic side-branch
frequencies) is in its §7. Summary:

| Preset | `exhaust.resonator.topology` | `exhaust.muffler.topology` |
|---|---|---|
| `e46m3_stock` | perforated core 57 × 230 mm, φ 0.22, hole 3 / wall 1, cavity 50 × 75 mm (per-bank share of the 98 mm shell), packing 4.0 / 1.1 | duct 336 / 57 → perforated 336 / 57 (φ 0.12, packing 4.8 / 1.2, cavity 200 × 175) → chamber 228 (baffle none, loss 0) → duct 60 / 60; `helmholtz` at q3, neck 57 × 60 mm, V 3.59 L |
| `e46m3_resonator_delete` | `enabled` false, no topology | same as stock |
| `e46m3_muffler_delete` | same as stock | `enabled` false, no topology |
| `e46m3_sport` | same as stock | duct 120 / 60.5 → perforated 960 / 60.5 (φ 0.22, packing 3.0 / 1.2, cavity 210 × 180) → duct 120 / 60.5 |
| `e46m3_cat_back` | `enabled` false | duct 120 / 57 → perforated 960 / 57 (φ 0.22, packing 3.2 / 1.2, cavity 200 × 175) → duct 120 / 60 |
| `e46m3_straight_through_race` | `enabled` false | duct 80 / 60.5 → perforated 440 / 60.5 (φ 0.25, packing 4.0 / 1.2, cavity 180 × 130) → duct 80 / 60.5 |

Tags for these graphs:

| Item | Value | Tag | Source |
|---|---|---|---|
| Rear can 40 dm³, 3 chambers, one chamber acting as resonator, 4 tips split there | qualitative layout | spec | BMW M document [stk 1] |
| Chamber lengths 336 / 336 / 228 mm + 240 mm end pocket, 180 mm perforated sleeve, pipe runs | fractions of the 1200 mm can | estimate | EuroWise cut-open photo [stk 26] |
| Perforation 3 mm holes, 22 % open area, 1 mm wall (→ 0.12 effective porosity over the 336 mm chamber) | estimate | typical practice + the sleeve appearance in [stk 26], "small holes" [stk 33] |
| Packing present in the stock can (Advantex glass) | spec | [stk 1]; teardown reports [stk 33][stk 34][stk 35] |
| Intermediate silencer 1.8 dm³, straight-through, no discrete side branch | spec | [stk 1]; no-Helmholtz teardown statement [stk 38] |
| Resonator core 57 mm bore × 230 mm, cavity 0.276 L per bank (symmetric-mode share) | spec (volume) / estimate (split) | [stk 1][stk 27], arithmetic in internals.md §3 |
| Sport / cat-back / race cans: straight-through perforated core + packing, no chambers, no baffles | vendor | Supersprint [stk 32], Bimmerforums guide [stk 7], MotoIQ [stk 36] |
| Corsa RSC tuned side chamber | vendor, dimensions unpublished → not modelled | [stk 36][stk 37] |
| Aftermarket can envelopes 210 × 180, 200 × 175, 180 × 130 mm | assumed | `research/e46m3_exhaust_aftermarket.md` |
| Helmholtz side branch (stock can): neck 57 × 60 mm, V 3.59 L → analytic f_H 137.3 Hz at 293 K, 188.2 Hz at 551 K | estimate (photo geometry), analytic (frequency) | internals.md §2.3, §7.1 |
| Packing `loss_a` 4.0 / 4.8 / 3.0 / 3.2 / 4.0 Np/m, `loss_p` 1.1 / 1.2 | **fitted**, high-frequency (≥ 400 Hz) term only | `docs/recalibration.md` |
| Duct `loss_a` 0.05 Np/m, chamber `loss_a` 0 | assumed routing loss, not fitted | this branch (§6 of internals.md) |
| Header `primary_L` [316, 336, 296] mm, ±20 mm spread | estimate (as-built tolerance), not measured | §2 table above, internals.md §8 |

No constant was tuned to a target spectrum: low-frequency (50–150 Hz) behaviour is set by the
chamber volumes, the perforated-core cavity areas and the Helmholtz branch; the fitted packing
`loss_a` only acts above the 400 Hz knee. Model results with these graphs (6000 rpm WOT: stock
107.5 dB SPL / 97.2 dBA; the full ladder, the rpm dependence and the three order inversions
against the required ladder) are recorded in `research/e46m3_exhaust_internals.md` §7.3.

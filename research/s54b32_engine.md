# BMW S54B32 (E46 M3) — engine data for exhaust-pulse simulation

Compiled 2026-12-27. Every number carries a tag:

| Tag | Meaning |
|---|---|
| `[spec]` | Published by BMW (training material, technical data, service docs) or an OEM-equivalent document. |
| `[dyno]` | Measured on a dyno / logger / pressure tap; source named. |
| `[estimate]` | Derived by me from tagged inputs, formula shown. |
| `[unverified]` | Community/forum report, single anecdote, or a spec I could not confirm in a primary document. |

Primary sources are BMW's own S54 training material (technical data table, camshaft/valvetrain/VANOS sections), the BMW "Product Info VANOS" duration table, the E46 M3 CSL (S54B32S) training manual, the MS S54 DME manual, plus named dyno/forum measurements. URLs at the end.

---

## 1. Fundamental geometry

| Item | Value | Tag | Quote / note |
|---|---|---|---|
| Layout | Inline-6, 24-valve, DOHC, NA, double-VANOS, 6 ITBs | `[spec]` | "3246 in-line 6 / 4" (valves per cyl) — S54 training module, Technical Data |
| Displacement | 3246 cm³ | `[spec]` | "Effective Displacement (CCM) ... 3246" |
| Bore | 87.0 mm | `[spec]` | "Bore / Stroke (mm) 87 / 91"; "cylinder bores are 87 mm in diameter and are spaced 91 mm on center" |
| Stroke | 91.0 mm | `[spec]` | same |
| Bore/stroke | 0.956 (undersquare), rod/stroke 1.527 | `[estimate]` | 87/91; 139/91 |
| Compression ratio | 11.5:1 | `[spec]` | "Compression Ratio 11.5 : 1" |
| Firing order | 1-5-3-6-2-4 | `[spec]` | Technical Data + E46 repair data ("Firing sequence 6 cylinders 1, 5, 3, 6, 2, 4") |
| Firing interval | 120° crank, 3 firings/rev | `[spec]` | Inherent to the order; `[estimate]` for the 120° |
| Cylinder numbering | No. 1 at the front (radiator) end, No. 6 at the rear | `[spec]` | "Cylinders 1-3 are closest to the front of the car (radiator side)" (bank discussion) |
| Banks | Bank 1 = cyl 1-3 (front), Bank 2 = cyl 4-6 (rear); each bank is one 3-into-1 exhaust manifold + one pre-cat | `[spec]` | "Bank 1 or B1 refers to cylinders 1-3. Bank 2 or B2 refers to cylinders 4-6."; AEM: "the stock exhaust system pairs the cylinders (1,2,3 and 4,5,6) into 2 separate banks" |
| Max engine speed | 8000 rpm | `[spec]` | "Maximum Engine RPM 8000" |
| Rev limiter | 8000 rpm (soft/hard staged: fuel cut then ignition cut) | `[spec]`/`[unverified]` | 8000 spec; "on the stock ECU there are 2 stages of cutting power. First is fuel cut and the second stage is ignition cut" (tuner description) |
| Idle speed | 870 ± 100 rpm | `[spec]` | BMW-derived data table: "Idle speed ... 870 ± 100 rpm" |
| Idle air path | Separate idle-air valve feeding a distribution pipe to all six throttles (throttles closed at idle) | `[spec]` | "For low engine speed (low load) and idling, intake air is provided by an idle air actuator ... through an external air distribution pipe to the individual throttle housings" |
| Rod length | 139 mm (c/c) | `[spec]` | "Connecting Rods and Bearings: ... Length = 139 mm" |
| Rod small/large end | 21 mm / 49 mm | `[spec]` | same page |
| Crank | Forged steel, 12 counterweights, 7 mains (60 mm), rod journals 49 mm | `[spec]` | "forged steel with 12 counterweights"; "7 (60 mm diameter) main bearings with 49 mm diameter connecting rod journals" |
| Piston Ø | 86.965 mm, ~470 g, compression height 32.3 mm | `[spec]` (Ø, mass) / `[unverified]` (compression height) | "The piston diameter is 86.965 mm, weighs approximately 470 grams"; compression height 32.3 mm from mywikimotors |
| Block | Cast iron | `[spec]` | "The S54 engine block is cast iron in order to absorb the high forces" |

### Derived geometry (use these directly)

| Quantity | Value | Tag | Derivation |
|---|---|---|---|
| Piston area (one cyl) | 59.45 cm² = 9.214 in² | `[estimate]` | π/4 × 87² mm² |
| Swept volume per cyl | 540.97 cm³ | `[estimate]` | 59.447 cm² × 9.1 cm (×6 = 3245.8 cm³ ✓) |
| Mean piston speed @ 7800/7900/8000 rpm | 23.66 / 23.96 / 24.27 m/s | `[estimate]` | 2 × 0.091 × rpm/60 |
| Mean piston speed @ 870 rpm (idle) | 2.64 m/s | `[estimate]` | same |
| Mean piston speed @ 4900 rpm (peak torque) | 14.86 m/s | `[estimate]` | same |
| Firing frequency @ 870 rpm | 43.5 Hz (23.0 ms between pulses) | `[estimate]` | rpm/60 × 3 |
| Firing frequency @ 7900 / 8000 rpm | 395 / 400 Hz (2.53 / 2.50 ms) | `[estimate]` | same |
| 120° crank interval @ 7900 rpm | 2.53 ms | `[estimate]` | — |

---

## 2. Valvetrain (double VANOS)

All from the S54 training module unless noted.

| Item | Value | Tag | Quote |
|---|---|---|---|
| Intake valve head Ø | 35 mm | `[spec]` | "Valve Diameter Intake / Exhaust (mm) 35 / 30.5" |
| Exhaust valve head Ø | 30.5 mm | `[spec]` | same |
| Stem Ø (both) | 6.0 mm | `[spec]` | "Stem - Intake / Exhaust (mm) 6.0 / 6.0" |
| Exhaust valve construction | Sodium-filled stem (hollow) | `[spec]` | "The exhaust valve stems are sodium filled to enhance cooling." |
| Valve lift (both cams) | 12 mm | `[spec]` | "Valve Lift Intake / Exhaust (mm) 12 / 12"; "The duration and lift (12 mm) of the lobes are the same on both camshafts." |
| Lash clearance | IN 0.18-0.23 mm, EX 0.28-0.33 mm (set < 35 °C) | `[spec]` | Technical Data |
| Followers | Finger followers (rocker) on hollow shafts, 9 mm shim, shims 1.72-2.52 mm in 0.04 mm steps | `[spec]` | "The camshaft lobe actuates the valve finger (rocker arm) ... contacts the valve clearance shim (9 mm diameter)" |
| Springs | Twin progressive springs | `[spec]` | "two progressive tensioned valve springs" |
| Camshafts | Hollow cast iron, 7 journals, non-interchangeable; lobes share shape | `[spec]` | "cast iron overhead camshafts are hollow ... The camshafts are not interchangeable" |
| Cam duration (stock) | 260° / 260° (crank degrees) | `[spec]` | BMW Product Info VANOS table: "MSS54 260°/260° 70° to 130° -83° to -128°"; CSL manual: "Valve opening times Inlet 268, Exhaust 264" vs stock "260 / 260" |
| Cam duration (CSL S54B32S) | 268° inlet / 264° exhaust | `[spec]` | CSL participant manual + "The exhaust valve opening period has been increased from 260 to 264 and the inlet ... from 260 to 268" |
| Cam duration, measuring lift | **Not published** | gap | BMW gives duration without a stated checking lift (see §6) |
| VANOS type | Double VANOS, 100 bar hydraulic, helical-spline phasing, 2 solenoids per cam | `[spec]` | "high pressure (100 Bar) control system"; "Two solenoids are required for each adjusting piston circuit" |

### Camshaft phasing ("spread angle") ranges

| Item | Range | Tag | Quote |
|---|---|---|---|
| Intake cam centreline | 70°-130° ATDC crank | `[spec]` | "Intake (E) 70° - 130°"; "Intake Camshaft = Retarded (130° spread angle)" |
| Exhaust cam centreline | 83°-128° BTDC crank | `[spec]` | "Exhaust (A) 83° - 128°"; "Exhaust Camshaft = Advance (83° spread angle)" |
| Intake travel | 60° crank | `[spec]` | "The total adjustment range of the intake camshaft is 60°." |
| Exhaust travel | 45° crank | `[spec]` | "The total adjustment range of the exhaust camshaft is 45°" |
| Mechanical stop (no oil pressure) | IN 130° (full retard), EX 83° (full advance) | `[spec]` | "The 'default' mechanical stop position without VANOS influence is..." |
| Meaning of the number | Crank angle of **peak lift** | `[spec]`/`[unverified]` | "60° Full Retard (home position @ idle) / Peak Lift @ 130° Crank Angle ATDC ... Exhaust: 0° Full Advance / Peak Lift @ 83°" (m3forum); confirmed by nam3forum: "Their working range are: IN [70:130] after TDC and EX [-83:-128] before TDC" |

Note: one forum post labels the exhaust peak-lift angle "ABDC" while BMW's frame is 83°-128° before TDC (i.e. 97°-52° ABDC of the exhaust stroke). The BTDC reading is the one consistent with the rest of the data and with the 45° travel; treat "ABDC" in that post as a wording slip.

### Ports, head flow, headers

| Item | Value | Tag | Quote |
|---|---|---|---|
| Exhaust port entry Ø | 38 mm ID at the head flange | `[spec]`/`[unverified]` | aftermarket header maker: "Primary pipes ... have a 1.56" (40mm) ID which is slightly larger than the 1.52" (38mm) ID exhaust port on the engine head" |
| Exhaust port centreline length | 3.14 in (80 mm) | `[unverified]` | PipeMax input in header-design thread: "Cylinder Head's Exhaust Port CenterLine Length = 3.1437 inches" |
| Head flow, stock | IN 260 CFM / EX 200 CFM @ 28" H₂O, ~0.500" (12 mm) lift; EX/IN = 77 % | `[unverified]` | "Head numbers at ~12mm/0.500” for stock ... s54b32 260/200 77%" |
| Intake port flow (PipeMax input, modded) | 260-278 CFM @ 28" @ 12 mm | `[unverified]` | "Cylinder Head Intake Port Flow @28in.= 259.99 -to- 278.42 CFM @ 0.472441 Lift" |
| Exhaust port shape | Cross-flow 4-valve pent-roof, one oval exhaust port per cylinder; "optimized (flow enhanced) intake and exhaust ports" | `[spec]` (existence) / gap (dimensions) | Training module describes ports but gives no CSA or area profile |

Header / exhaust geometry that is documented (stock manifolds are equal-ish stainless 3-into-1 per bank; Euro-spec has no close-coupled cats, US-spec has cats in the manifold — the US/EU power difference):

| Item | Value | Tag | Quote |
|---|---|---|---|
| Stock layout | 2 × (3-into-1), Bank1 cyl 1-3 (long/front header), Bank2 cyl 4-6 (short/rear header) | `[spec]` | "Bank 1 (cyl 1-3) (Long Header) ... Bank 2 (cyl 4-6) (short Header)" |
| US vs EU | US manifolds carry close-coupled cats → 10 hp / 7 lb-ft deficit | `[dyno]`/`[unverified]` | "+10hp and 7lb ft deficit" (fastcar); Dinan/FastCar both note the US restriction |
| Aftermarket reference (stepped) | Primary 40 mm ID → 42 mm OD step → 45 mm OD; 3-way merge into 59 mm (2.33") OD collector | `[unverified]` (product data) | "Single step lead pipe is 1.65” (42mm) OD ... trailing pipe ... 1.78” (45mm) OD ... collector pipe (which is 2.33” OD)" |
| Kromer Kraft 6-2-1 (measured) | #6 primary 44 → 47.5 → 49.5 mm OD, lengths 7"/9"/8", 2-1 Y necks to 60 mm OD | `[unverified]` | "Measured #6 primary, it has 2 steps - 44mm to 47.5mm to 49.5mm od (roughly), lengths are 7”, 9” and 8”. The 2-1 'Y' necks down to 60mm od" |
| PipeMax recommendation (sim) | 1st step 40.6 mm × 278-323 mm, 2nd 43.7 mm, total primary 545-636 mm; merge collector 64-67 mm, best length 499 mm or 999 mm; X at 999 mm | `[estimate]` | "Primary Pipe Specs ... Total Length= 555.329 to 646.081 mm", "Peak TQ Diameter Range = 64.168 -to- 67.343" |
| Supersprint stepped header | 63.5 mm (2.5") collectors | `[unverified]` (product) | "63.5mm / 2.5" oversized collectors" |
| Downstream | Section 1 = twin S-pipes (OE 60 mm-class), Section 2 = twin ~57 mm with factory H-pipe crossover + small resonator, Section 3 = single 56 lb muffler with internal crossover and 4 tips | `[spec]`/`[unverified]` | "There is a factory H-Pipe crossover in the beginning of this section, and a tiny straight through resonator"; "Stock diameter is 2.25"" |
| Stock muffler weight | 56 lb (~25 kg), CSL ~5-10 lb lighter | `[unverified]` | bimmerforums definitive exhaust guide |

---

## 3. Airflow / load

### Ratings (confirm EU vs US)

| Market | Power | Torque | Tag | Quote |
|---|---|---|---|---|
| EU (E46 M3, S54B32) | 343 hp / 252 kW @ 7900 rpm | 365 Nm @ 4900 rpm | `[spec]` | BMW aftersales: "3246 87 91 343/252 7900 365 4900 8000 11.5:1"; Product Info VANOS table "343/252 7900" |
| US (E46 M3, LEV/obd) | 333 hp @ 7900 rpm | 355 Nm @ 4900 rpm | `[spec]` | S54 training module: "Power Output ... 333 / 315 bhp @ 7900 rpm", "US Torque ... 355 / 340 Nm @ 4900 rpm" |
| Z4 M / Z3 M (S54) | 343 hp / 365 Nm (Z4 M); 325 hp / 354 Nm (Z3 M) | | `[spec]` | Product Info table (Z3 M 325/239 kW, 7400 rpm), Meksta variant table |
| CSL (S54B32S) | 360 hp / 265 kW @ 7900 | 370 Nm @ 4900 | `[spec]` | CSL manual: "Power output kW/bhp 265/360 ... Torque Nm 370 ... at 4900" |

Rated output is 100 hp/L (105 hp/L CSL). The 10 hp US deficit is the close-coupled-cat manifold, not cams.

### VE and airflow vs rpm (derived)

Method `[estimate]`: BMEP = 4π·T/V_d. VE from BMEP = VE·ρ·(1/AFR)·LHV·η_b with ρ = 1.184 kg/m³, LHV 44 MJ/kg, AFR 12.5 (λ 0.85). Torque shape is the BMW training-module M3 curve (US 333 hp chart, read off the printed table, ±5 Nm), scaled ×1.028 to the EU 365 Nm peak and clipped to 306 Nm @ 7900 / 300 Nm @ 8000 so peak power lands on 252 kW @ 7900. VE was then solved per point so that implied BSFC stays in the 270-300 g/kWh band (η_b 0.27-0.30) — i.e. VE is not independent of the efficiency assumption.

| rpm | Torque Nm | Power kW | BMEP bar | VE | Air g/s | Fuel g/s | BSFC g/kWh | implied η_b |
|---|---|---|---|---|---|---|---|---|
| 1000 | 247 | 26 | 9.56 | 0.80 | 26 | 2.0 | 285 | 0.29 |
| 1500 | 278 | 44 | 10.76 | 0.90 | 43 | 3.5 | 285 | 0.29 |
| 2000 | 298 | 62 | 11.54 | 0.97 | 62 | 5.0 | 287 | 0.29 |
| 2500 | 314 | 82 | 12.16 | 1.04 | 83 | 6.7 | 292 | 0.28 |
| 3000 | 329 | 103 | 12.74 | 1.10 | 106 | 8.5 | 294 | 0.28 |
| 3500 | 344 | 126 | 13.32 | 1.16 | 130 | 10.4 | 297 | 0.28 |
| 4000 | 355 | 149 | 13.74 | 1.18 | 151 | 12.1 | 293 | 0.28 |
| 4500 | 365 | 172 | 14.13 | 1.16 | 167 | 13.4 | 280 | 0.29 |
| 4900 | 365 | 187 | 14.13 | 1.15 | 178 | 14.2 | 275 | 0.30 |
| 5500 | 365 | 210 | 14.13 | 1.13 | 199 | 15.9 | 273 | 0.30 |
| 6000 | 360 | 226 | 13.94 | 1.11 | 213 | 17.1 | 272 | 0.30 |
| 6500 | 355 | 242 | 13.74 | 1.09 | 227 | 18.2 | 270 | 0.30 |
| 7000 | 344 | 252 | 13.32 | 1.07 | 240 | 19.2 | 274 | 0.30 |
| 7500 | 329 | 258 | 12.74 | 1.05 | 252 | 20.2 | 281 | 0.29 |
| 7900 | 306 | 253 | 11.85 | 1.03 | 261 | 20.8 | 296 | 0.28 |
| 8000 | 300 | 251 | 11.61 | 1.02 | 261 | 20.9 | 299 | 0.27 |

Cross-check `[dyno]`: a public OBD log of a stock-ish E46 M3 (Google Sheet "E46 M3 Logs", columns MAF g/s + RPM) gives 131.5 g/s @ 3409 rpm, 154.1 g/s @ 4351 rpm, 219.1 g/s @ 6384 rpm. Converting to air per cycle (÷ rpm/120 ÷ 3.843 g reference) gives VE ≈ 1.20, 1.11, 1.07 — the table above (1.16, 1.11, 1.09) sits inside ±5 % of those. The log is a single partial run (speed vs rpm suggests 2nd/3rd gear pulls) and 6384 rpm is its highest point, so it does not confirm the 7900 rpm end.

Reasonable working bands for the simulator: **VE 1.10-1.18 at peak torque, falling to 1.02-1.07 at 7900; WOT air 0.17-0.19 kg/s at 4900 rpm, 0.25-0.27 kg/s at 7900 rpm.** If you prefer the low end of VE, BSFC drops to ~270 g/kWh, which is optimistic; the high end gives 300 g/kWh, which is normal. Idle airflow is not documented — a throttled 3.2 L at 870 rpm with 47° overlap should be ~5-7 g/s (VE ≈ 0.2-0.3) `[estimate]`.

### EGT and backpressure

| Item | Value | Tag | Quote |
|---|---|---|---|
| EGT at WOT, peak power, ~12.5 AFR | ~900 °C at the port, cat brick ~950 °C | `[unverified]` (OEM calibrator posting) | "I work for an OEM and I see EGTs near 900C and CAT temps near 950C at peak power and 12.5 AFR." |
| EGT design target (PipeMax, probe 0.75-1.0" from flange) | 702 °C (1295 °F) at end of a 4 s, 600 rpm/s dyno pull | `[estimate]` | "Target EGT= 1295.3 degrees F or 701.9 degrees C at end of 4 second 600 RPM/Sec Dyno accel. test" |
| EGT, other BMW NA engine data point | 750-825 °C in WOT pulls | `[unverified]` | "Around 750-825*C in WOT pulls" (E92 M3 / S65 owner, same exhaust-side physics, not an S54) |
| Backpressure, stock system | 1.1 psi (7.6 kPa) at peak power (333 hp @ 7900 rpm), pressure-tap measurement | `[dyno]` | Dinan white paper: "Our pressure-tap measurements indicated 1.1 PSI at peak power (333 hp @ 7900 rpm)." |
| Backpressure vs rpm | **No curve found** | gap | Only the single peak-power point exists in what I could source |

For the model, treat EGT(WOT) as ~650-700 °C at 2000-3500 rpm rising to 850-900 °C at 7000-8000 rpm `[estimate]`, and exhaust system backpressure as ≤ 8 kPa at peak flow `[dyno]` (stock), essentially 0 with the muffler replaced (Dinan's claim).

---

## 4. Exhaust valve events and blowdown

Stock cam duration is 260° (crank) on both cams with peak lift at the "spread angle". Taking the profile as symmetric about peak lift (a modelling assumption — real S54 lobes are slightly asymmetric, see the CatCams shape data below), the stock timing is:

| Condition | IN centre | EX centre | IVO | IVC | EVO | EVC | Overlap | Tag |
|---|---|---|---|---|---|---|---|---|
| Mechanical home / idle (IN 130, EX 83) | 130° ATDC | 83° BTDC | 0° (TDC) | 80° ABDC | 33° BBDC | 47° ATDC | 47° | `[estimate]` |
| Mid-travel (IN 100, EX 105) | 100° ATDC | 105° BTDC | 30° BTDC | 50° ABDC | 55° BBDC | 25° ATDC | 55° | `[estimate]` |
| Full travel (IN 70, EX 128) | 70° ATDC | 128° BTDC | 60° BTDC | 20° ABDC | 78° BBDC | 2° BTDC | 58° | `[estimate]` |

Derivation: IVO = centre − 130, IVC = centre + 130 (converted to ABDC); EVO = centre + 130 measured back from TDC (converted to BBDC), EVC = centre − 130.

- **EVO range: 33°-78° BBDC; EVC range: 47° ATDC down to 2° BTDC.** No factory seat-to-seat EVO/EVC figure is published — BMW only publishes centre angles and duration, so these are the derived values (`[estimate]`), and their absolute accuracy is only as good as the 260° duration and the symmetry assumption.
- Blowdown (EVO → BDC): 33° crank at home, 78° at full exhaust retard. At 7900 rpm that is 0.70 ms (33°) to 1.65 ms (78°); at 4900 rpm 1.12 ms to 2.65 ms. `[estimate]`
- Exhaust event occupies 260/720 = 36 % of the cycle; with 120° firing spacing, ~2.2 cylinders are inside their exhaust event at any instant (260/120) → sustained overlap of pulses in each 3-into-1 collector. `[estimate]`

### What the factory actually schedules

- At idle/closed throttle: intake at the retarded stop (130°), exhaust at the advanced stop (83°) `[spec]` (mechanical stop = default position; "home position @ idle" per m3forum).
- At WOT midrange (≈2000-3500 rpm) the intake advances fully toward 70° and the exhaust retards toward 128° "to promote cylinder filling" `[unverified]`.
- At peak power the stock calibration leaves the intake near the full-retard stop: "For example at peak power the Intake is advanced 60deg ie full advance" → corrected in-thread: "Actually, 60-deg is full retard for the intake. Peak cam lift position equates to 130-degrees ATDC crank angle" `[unverified]`. A standalone-tuned race S54 ran "15deg advance from full retard at peak power" `[dyno]`.
- Euro vs US exhaust scheduling differs: "the Euro cal has the exhaust phased retarded from 3000rpm onwards compared to the US cal ... for the US they had to limit scavenging" `[unverified]`. This matters if you are modelling a US car.
- VANOS rate: threads quote a phasing-rate limit of 60 in the exhaust map ("open up the exhaust cam phasing rate limit to 60") `[unverified]`; the S85 unit is documented at 360° crank/s (`[spec]` for S85, not S54).

### Duration-vs-lift shape (the one real dataset)

BMW's 260° has no stated checking lift. The closest measured analogue is CatCams' S54 grind, whose published sheet gives the shape of a BMW-style S54 lobe:

| Cam (CatCams, aftermarket — not stock) | Duration @0.1 mm | Duration @1.0 mm | Lash ramp | Centre range |
|---|---|---|---|---|
| Intake | 296° | 258° | 0.25 mm | 132° → 72° via VANOS |
| Exhaust | 288° | 250° | 0.25 mm | 83° → 128° via VANOS |

Quote: "duration @ 0.1mm : 296° 288° / duration @ 1.0mm : 258° 250°"; "The VANOS (VVT) system on the exhaust camshaft changes the PD from 83° to 128°." This tells you the lobe loses ~38° of duration between 0.1 mm and 1.0 mm — i.e. a 260° figure at ~1 mm implies a ~296-300° seat duration `[estimate]`. Do not treat 260° as seat-to-seat without checking; the sim's lift curve should be built from a measured lobe (CatCams or a CamDoctor pull), not from 260° alone.

---

## 5. Fuel / load behaviour

| Item | Value | Tag | Quote |
|---|---|---|---|
| WOT lambda, stock | ≈0.85 (12.5 AFR), richer at high rpm | `[unverified]`/`[dyno]` | "they don't make more power past .85 lambda (12.5 gAFR)"; "I target high .80s lambda at lower RPM WOT and taper to .83 by redline" (tuner with AEM Infinity, OEM euro headers) |
| WOT AFR in the stock DME calibration | ~12.5 at peak power | `[unverified]` | "12.5 AFR" referenced as the stock WOT figure throughout the same thread; inside "With around 12.5 average WOT AFR and the stock Vanos maps, i'm seeing the ignition adaptations hitting the limit of +2.0deg" |
| Combustion chamber / fuel | 11.5:1, premium unleaded (RON 98 for full output) | `[spec]` | "Fuel Premium Unleaded" |
| Injectors | ~4 bar rail; injector duty can reach low 90s % at 0.85 λ on a modified engine | `[unverified]` | "I've hit low 90s % duty cycle on mine on pump gas before I upgraded to ID725 injectors" |
| Part load | Closed-loop with the pre-cat wideband sensors, λ = 1 (14.7 AFR) cruise; idle air via the idle valve | `[spec]` (sensors exist, closed loop) | "a pair of oxygen sensors is installed in the exhaust manifolds just ahead of the catalytic converters"; "The duty cycle of each circuit is varied to achieve the required idle RPM" |
| Ignition at WOT | ~28° BTDC at peak power (stock); a calibrator reports MBT ~18° at 4500 on a standalone, with a large DME-vs-crank offset | `[unverified]` | "I think the stock spark at peak power is 28deg BTDC"; "I'm showing around 18* advance by 4500" |
| Overrun fuel cut | MSS54 implements Schubabschaltung (closed-throttle overrun cut) with calibration tables; the cut can be disabled by raising `K_DYN_SA_TSPERR` | `[spec]` (implemented) | Renovelo MSS54 parameter thread: "Most of the deceleration (also known as overrun) parameters have "_SA_" in the title which stands for Schubabschaltung"; "The K_DYN_SA_TSPERR table is usually increased to it's maximum value which causes the fuel cut not to happen" |
| Overrun cut rpm threshold (stock S54) | **Not published**; analogous BMW DME: "only works above around 1700 RPM" (auto 530i, MSS52-class cal) | `[unverified]` | same wording from a 530i thread; do not quote as S54 spec |
| Overrun exhaust character (stock) | Fuel is cut on lift-off → little to burn, so stock systems are quiet; a mild burble/pop on lift-off is reported even stock, loud crackle needs a tune (delayed cut + retarded spark) | `[unverified]` | "Most of the stock e36-e9x's I hear tend to burble"; tuner product: "On stock software the ECU cuts fuel shortly after the pedal is released and the exhaust stays quiet" |
| Idle exhaust character | 6-cyl, 120° spacing, 43.5 Hz at 870 rpm; 47° overlap at the home stops; idle air enters via the idle valve, so per-cylinder charge at idle is uneven/lightly throttled | `[estimate]` | derived from §1/§4 |
| Idle quality / map | Idle MAP low (throttles shut, idle valve open); MAP not documented | gap | — |

Simulation notes: overrun is a **fuel-cut** event, so model it as zero fuel with air still pumped — the pulse train is air-only (low amplitude), and any crackle is an aftermarket artefact of delayed cut, not a stock feature. Part-load pulses (throttle closed, idle valve bypass) are dominated by the 120° spacing and 43.5 Hz fundamental.

---

## 6. Gaps and things that could not be sourced

1. **Cam duration checking lift** — BMW publishes 260°/260° (268/264 CSL) with no stated lift; 0.1 mm and 1.0 mm durations for a stock cam do not appear in any document I could reach. CatCams' aftermarket sheet is the only curve-shape data (296/258 @0.1/1.0 mm).
2. **Factory EVO/EVC seat-to-seat angles** — none published (only centre angles 70-130/83-128 and duration). §4 values are derived under a symmetry assumption.
3. **VANOS target maps vs rpm** — the actual IN/EX cam-angle-vs-rpm tables exist in MSS54 binaries but numeric stock values (beyond qualitative "full retard at peak power", "exhaust retarded from 3000 rpm on Euro cal") were not found in text form. Community screenshots of tuned standalone maps are linked but not transcribed.
4. **Exhaust port geometry** — only the 38 mm flange ID and an 80 mm centreline length; no CSA profile, no bend radius, no CFD. Port shape described only qualitatively.
5. **Stock header dimensions** — no BMW drawing/measurement; aftermarket and measured-aftermarket values substituted (40 mm ID primary, ~59 mm collector, primary 545-636 mm). Stock EU header primary length is *not* documented in what I found.
6. **Backpressure vs rpm** — one point only (1.1 psi at peak power, stock muffler, Dinan).
7. **EGT vs rpm** — no logged S54 table; ranges assembled from an OEM calibrator's statement (~900 °C at peak power) and a PipeMax design target (702 °C). The 750-825 °C datapoint is an S65, not an S54.
8. **Idle airflow/MAP, overrun cut rpm, stock WOT lambda table** — not published; approximations given and tagged.
9. **Valve event asymmetry** — S54 lobes are not symmetric; without a measured lift profile the derived events should be treated as ±3-5° crank.
10. **US-spec vs EU-spec exhaust cam scheduling** — qualitative only; if the target car is US-spec the exhaust cam is *less* retarded above 3000 rpm, which changes overlap and hence the pulse amplitude.

---

## 7. Sources

1. BMW S54B32 training module (Technical Data, valvetrain, VANOS) — https://bmwtuning.co/wp-content/uploads/2023/09/S54B32TrainingModule.pdf
2. Same document, alternate host (M Engines, S54B32 section) — https://www.shiftbmw.com/wp-content/uploads/2022/11/03_M-Engines.pdf
3. BMW "Product Info VANOS" (duration/spread-angle table for S50/S54/S62) — https://archive.org/stream/BMWProductInfoVanos/BMW%20Product%20info%20%20Vanos_djvu.txt
4. BMW E46 M3 CSL participant manual (S54B32S valve opening times 268/264, power) — https://www.docdroid.net/file/download/nHKG5zC/mfp-brk-e46-m3-csl-en-pdf.pdf
5. BMW aftersales technical data (343 hp/252 kW, 365 Nm, 8000 rpm, firing order) — https://www.scribd.com/document/133712884/BMW-M3-Aftersales-Training-Information
6. MS S54 DME manual — http://www.unofficialbmw.com/images/m3engineelectronic1.pdf
7. Idle speed 870 ± 100 rpm (BMW-derived data) — https://torqfix.com/engine/S54
8. Rod 139 mm, piston compression height 32.3 mm, firing order — https://mywikimotors.com/bmw-s54/
9. Bore/stroke/CR/firing order summary — https://tavea.de/en/engine-encyclopedia/bmw-s50-s54
10. CSL cam durations (268/264 vs 260/260) — https://euroconnex.co/blogs/the-phoenix-e46-m3/let-em-brag
11. CSL vs stock changes (cams, valves, manifold) — https://s14.de/en/e46-m3-or-m3-csl-110-kilograms-three-times-the-price/
12. VANOS identification, home positions, peak-lift angles, stock WOT scheduling, AFR discussion, EGT 900 °C, ignition timing — https://nam3forum.com/forums/filedata/fetch?id=301037 (m3forum archive "Tuning VANOS timing and Ignition timing")
13. VANOS absolute working ranges (IN 70-130 ATDC, EX -83:-128 BTDC) — https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/351842-s54-vanos-and-tick
14. Head flow 260/200 CFM, 77 % — https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/30619-288-280-vs-280-272-cams/page6
15. Header design thread (port flow, port centreline length 3.14", PipeMax targets, Kromer measurements, collector sizes) — https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/323893-s54-header-design-talk and /page4
16. Exhaust port 38 mm ID, header step/collector dimensions (CPI) — https://www.bimmerforums.com/forum/showthread.php?2101026-CPI-S54-Step-headers-and-anti-RASP-section-with-200-cell-high-flow-cats
17. Stock exhaust layout, H-pipe, 2.25" stock pipe, 56 lb muffler — https://www.bimmerforums.com/forum/showthread.php?2163080-E46-M3-Definitive-Exhaust-Guide
18. Dinan E46 M3 exhaust white paper (1.1 psi backpressure at peak power) — https://documents.holley.com/d660-4604_white_paper.pdf
19. Bank 1 = cyl 1-3 / bank 2 = 4-6, front-bank orientation — https://www.pelicanparts.com/BMW/techarticles/BMW-3-Series-E46/26-FUEL-Oxygen_Sensor_Replacement/26-FUEL-Oxygen_Sensor_Replacement.htm and https://z4-forum.com/forum/viewtopic.php?t=28052
20. AEM Infinity harness note (banks 1-3 and 4-6) — https://documents.aemelectronics.com/techlibrary_30-3510_infinity_plug___play_jumper_harness_bmw_2001-2006_e46_m3.pdf
21. Public OBD log (MAF g/s vs rpm cross-check) — https://docs.google.com/spreadsheets/d/1S39r-gle4AkVZQbz0lgBFSDoG0dpXlXvp6goGoDOJQk
22. MSS54 overrun ("Schubabschaltung") parameters — https://www.renovelo.com/forum/viewtopic.php?t=1703
23. CatCams S54 duration-vs-lift datasheet — http://www.catcams.com/products/camshafts/datasheet.aspx?ENGINE_id=302&CAMSETUP_id=1535&Language=english
24. US vs EU exhaust manifold/cat difference (10 hp / 7 lb-ft) — https://www.fastcar.co.uk/tuning-tech-guides/bmw-m3-engines-guide-from-s14-to-s58/
25. Same S54B32 training module, alternate host (Bills Webspace mirror of [eng 1]) — https://www.billswebspace.com/MS54B32TrainingModule.html

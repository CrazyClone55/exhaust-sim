# E46 M3 (S54B32) exhaust wall materials — alloy, wall thickness, and structural properties for Branch 6

**Branch:** 6 (structural wall vibration and metallic shell radiation)
**Status:** evidence note; no code, no preset edits. Feeds the `wall_thickness_mm`,
`youngs_modulus_gpa`, `density`, `structural_damping` fields of the Branch 6 schema, and the
per-preset material sets in §7.
**Companion notes:** `research/e46m3_exhaust_stock.md` (geometry, measured pipe ODs),
`research/e46m3_exhaust_internals.md` (packing, perforated sleeves, double-wall casing),
`research/e46m3_exhaust_aftermarket.md` (systems, masses, tip dimensions), `docs/provenance.md`
(tag conventions).

**Scope and honesty statement.** Nothing in this note is a measurement of an E46 M3 exhaust
wall by this project. BMW's own exhaust paper describes the construction (austenitic stainless,
1 mm hydroformed manifold wall, single-walled pipes and silencers except the double-walled
intermediate silencer) but publishes **no** wall thickness for any pipe or can. The wall
thicknesses used by the presets are therefore an evidence-graded choice, not a published figure:
measured where a caliper measurement exists in a forum or in the repo, vendor-published where a
manufacturer states its own tube wall, and flagged `[assumed]` otherwise. Allowed geometry is
never adjusted to move a spectrum; only `loss_a` / `loss_p` may be calibrated, and that
calibration belongs to the dissipative term, not to the wall.

---

## 0. Tags used in this note

| Tag | Meaning | Where it comes from |
|---|---|---|
| `[spec]` | Stated in a BMW document (here: the BMW M exhaust-system development paper) or a BMW catalogue. | `docs/provenance.md` |
| `[measured]` | Caliper / tape measurement on a real part, by a named person, with method. | `docs/provenance.md` |
| `[estimate]` | Derived by arithmetic from a tagged input (formula given). | `docs/provenance.md` |
| `[assumed]` | No source found; value chosen to be plausible. | `docs/provenance.md` |
| `[literature]` | Third-party published measurement, test or simulation result (journal, SAE, thesis, EC project report, patent). | added here (the provenance tags only cover BMW-sourced facts) |
| `[vendor]` | Manufacturer-published specification of its own product (tube wall, alloy, gauge). | added here |

`[vendor]` is treated as weaker than `[literature]` and stronger than `[assumed]`: it is a
published claim about a real product, but it is marketing-adjacent and not independently
verified. Where two vendor claims agree (e.g. Ticon and TMS Titanium both list CP1 tube at
1 mm / 0.039 in), that is noted.

All diameters below are **outside** diameters unless marked ID, because wall thickness is the
quantity of interest; the presets carry **inner** diameters (per `docs/provenance.md`), so
`preset d = OD − 2·h`.

---

## 1. Sources

| # | Source | URL | Used for |
|---|---|---|---|
| S1 | BMW M GmbH, *M3 Exhaust System* (development paper, 12 pp.) | http://www.unofficialbmw.com/images/BMW_M3_Exhaust_System.pdf | alloy (`[spec]`), 1 mm manifold wall, single- vs double-walled construction |
| S2 | `research/e46m3_exhaust_stock.md` (this repo) | — | already-sourced pipe ODs and the 40 mm primary wall measurement |
| S3 | nam3forum, "OEM exhaust manifold/header material" thread 203241 | https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/203241-oem-exhaust-manifold-header-material | 409 vs 304 conflict, owner reports |
| S4 | 1addicts, thread 540146 (E46 M3 CSL tailpipe measurement) | https://www.1addicts.com/forums/showthread.php?t=540146 | measured 65 mm OD × 2.5 mm CSL tailpipe |
| S5 | Turner Motorsport, Turner exhaust centre-section / cat-back listings | https://www.turnermotorsport.com/c-802-bmw-center-section-x-pipes | T304, **1.25 mm** wall, back-purged TIG |
| S6 | Ticon Industries, titanium tube 1 mm/.039" | https://www.ticonindustries.com/products/titanium-straight-tubing-1mm-039-wall-thickness | CP1 titanium, 1.0 mm wall, CNC seam welded |
| S7 | TMS Titanium, CP Grade 1 tube, 0.0390" wall | https://store.tmstitanium.com/products/titanium-tubing/cp-grade-1/60g | second vendor at 0.0390" (0.99 mm), CP1 |
| S8 | HonTitan, "Titanium Exhaust System Benefits" (manufacturer blog) | https://hontitan.com/benefits-of-titanium-exhaust/ | Ti 1.0–1.2 mm vs stainless 1.5 mm+ |
| S9 | JEGS 555-30611 aluminised exhaust tubing | https://www.jegs.com/i/JEGS/555/30611/10002/-1 | 16-gauge aluminised steel tube, 3" OD |
| S10 | Sheet-metal gauge table (16 ga = 0.0598 in steel, 0.0625 in stainless) | https://en.wikipedia.org/wiki/Sheet_metal | gauge → mm conversion |
| S11 | AZoM, AISI 304 stainless — material properties | https://www.azom.com/properties.aspx?ArticleID=965 | E, ρ, ν, loss coefficient, 304 |
| S12 | AZoM, AISI 409 stainless — material properties | https://www.azom.com/properties.aspx?ArticleID=969 | E, ρ, ν, loss coefficient, 409 |
| S13 | AZoM, Titanium (commercially pure) — material properties | https://www.azom.com/properties.aspx?ArticleID=712 | E, ρ, ν, loss coefficient, CP Ti |
| S14 | AZoM, Titanium Grade 2 datasheet | https://www.azom.com/article.aspx?ArticleID=9413 | Grade 2 E, ν, density, UTS |
| S15 | T. Irvine, *Damping Properties of Materials*, Rev. D (2010), tables after Cremer & Heckl (1988) and Adams & Askenazi (1999) | https://www.vibrationdata.com/tutorials_alt/damping.pdf | steel/iron E, ρ, ν, material loss factor; **piping-system** damping ratios |
| S16 | Chalmers MSc thesis 2016:BOMX02-16-120 (muffler modal damping, measured) | https://publications.lib.chalmers.se/records/fulltext/241378/241378.pdf | measured damping ratios for stock rear muffler vs bare shell |
| S17 | Rajadurai, Gokul Raj, Rajakumar, *IJISET* 2(7) 2015, 489–494 | https://ijiset.com/vol2/v2s7/IJISET_V2_I6_64.pdf | shell thickness 0.8–1.0 mm, shell-radiation dB(A) measurements, 723 Hz mode |
| S18 | L. Fagerberg, COMSOL blog, "Evaluating the effect of shell thickness on muffler performance" (3 Oct 2017) | https://www.comsol.com/blogs/evaluating-the-effect-of-shell-thickness-on-muffler-performance | 0.5 / 1 / 2 mm shell comparison, 18 dB peak-to-dip |
| S19 | SAE 2020-28-0478, "Experimental Investigation … Effect of Shell Design on Noise Quality Performance of Automotive Exhaust Muffler" | https://www.sae.org/publications/technical-papers/content/2020-28-0478/ | 0.6 dBA spread across shell designs; thin single shell = booming |
| S20 | CORDIS, BE-5547 "New methodologies for exhaust system design" — EXASYSDE synthesis report (BRITE-EURAM BRE2-CT92-0244, 1996) | https://cordis.europa.eu/docs/projects/files/BRE/BRE20244/26840191-6_en.pdf | up to 20 dB specimen-to-specimen shell-noise spread; weld/baffle join dominates |
| S21 | US 9,449,592 B2 (Bosal Emission Control Systems), compact muffler | https://patents.google.com/patent/US9449592B2/en | shell thickness norms: ≥0.8 mm single sheet; 0.4–0.6 mm per skin double-walled |
| S22 | CADFEM blog, "Designing vibration damping with Ansys Mechanical" | https://www.cadfem.net/en/blog/designing-vibration-damping-ansys-mechanical.html | definition of loss factor, metals low and frequency-flat, joint friction dominates |
| S23 | Top Speed Pro1, E46 M3 titanium rear section | https://topspeedauto.com/bmw-e46-m3-titanium-rear-section-exhaust-system-2001-2006-quad-76mm-tips-race-version/ | an E46-specific titanium system: 60 mm OD tubing, ≈15 lb |
| S24 | WERIX, "TA2 Titanium Sheet: CP Grade 2 Data & Fabrication" | https://www.werixmetal.com/materials/titanium-ta2/ | TA2 (GB/T 3621) ≡ ASTM Grade 2, UNS R50400 |
| S25 | TITANVEIN, "Gr2 Titanium Straight Pipe: Diameter & Wall Guide" | https://andypethome.com/blogs/news/titanium-straight-pipe-guide | Gr2 tube sold in 1.0 / 1.2 mm wall |

---

## 2. Stock system — alloy

| Item | Value | Tag | Source | Quoted evidence |
|---|---|---|---|---|
| Entire stock exhaust, all metal parts | austenitic stainless steel | `[spec]` | S1 §4.2.6 | "all metal components in the entire exhaust system are made of high-temperature resistant austenitic stainless steel" |
| Manifold / header | 1 mm wall, hydroformed | `[spec]` | S1 | "A wall thickness of only 1 mm is sufficient for the exhaust manifold" |
| Intermediate silencer casing | double-walled | `[spec]` | S1 §4.2.2 | "The one-piece outer casing is double-walled" |
| Everything else (pipes, rear silencer) | single-walled | `[spec]` | S1 | "With the exception of the intermediate silencer, all pipes and silencer units are single-walled." |
| Which austenitic grade (304 vs 321 vs 309) | not stated | — | S1 | BMW names no grade. |
| Production grade, owner claim | 409 ferritic stainless (NA, Euro, CSL) | `[literature]` (forum, unverified) | S3 post #10, 08-11-2025 | "The final decision was revised to use 409 stainless steel. This is the case for the NA, Euro, and CSL versions of exhaust." |
| Counter-claim | 304 for non-CSL | `[literature]` (forum) | S3 post #8, 02-05-2023 | "It's 304 for non CSL" |
| Counter-claim | 409 conflicts with the BMW paper | `[literature]` (forum) | S3 post #7, 01-31-2023 | "409 is not austenitic so would conflict with the document above" |
| Typical weld filler for the stock manifold | 308 (L) | `[literature]` (forum) | S3 | "308 filler material seems to be the recommendation for welding to 304" |

**How to read this.** The BMW paper is a development-phase document; the 409 claim is a single
owner post (member joined Mar 2020, 110 posts) asserting a later decision, and it is internally
consistent in one respect only: 409 *is* ferritic, so the two statements cannot both be true
about the same part. No BMW parts-catalogue or metallurgical test naming an E46 M3 exhaust grade
was found.

**For Branch 6 the conflict is immaterial.** 304 and 409 sit within 3 % on Young's modulus
(190–203 vs 195–205 GPa), 3 % on density (7.85–8.06 vs 7.61–7.82 Mg/m³), and within ~10 % on
material loss coefficient (0.00095–0.0013 vs 0.00109–0.00144, §5). Any shell-radiation prediction
will be far more sensitive to wall thickness and to joint damping than to which stainless it is.
Recommendation: preset `alloy` string `"SUS409 (ferritic) / 304 (austenitic) — unresolved"`, and
one material set for both (E 200 GPa, ρ 7700 kg/m³, ν 0.28) so the uncertainty does not
propagate as a fake difference.

---

## 3. Stock system — wall thickness and diameters

Preset pipes are 57 mm (section 1) and 60 mm (section 2 / tailpipe) — the task's starting point.
What the record actually says:

| Item | Value | Tag | Source | Evidence / derivation |
|---|---|---|---|---|
| Primary runner OD | 40 mm | `[measured]` | S2 | caliper, repo stock note |
| Primary runner wall | 1.5 mm (ID 37 mm) | `[measured]` | S2 | caliper, repo stock note |
| Manifold (IHU hydroformed) wall | 1.0 mm | `[spec]` | S1 | "A wall thickness of only 1 mm is sufficient for the exhaust manifold" |
| Section 1 pipe | 2.25 in (57.15 mm) OD | `[measured]` | S2 | tape/caliper, repo stock note |
| Section 2 pipe | 60 mm OD | `[measured]` | S2 | repo stock note |
| Section 2 wall | 1.5 mm (ID 57 mm) | `[estimate]` | S2 | 60 − 2·1.5 = 57 mm; wall assumed equal to the measured primary wall |
| Section 1 wall | 1.5 mm | `[estimate]` | this note | same assumption applied to 57 mm OD → ID ≈ 54 mm |
| Rear silencer shell | single-walled, thickness not published | `[spec]` + gap | S1 | "all pipes and silencer units are single-walled" |
| Rear silencer shell thickness | **1.0 mm** | `[assumed]` | S2/`e46m3_exhaust_internals.md` §9 | no measurement or publication exists for the E46 |
| Intermediate silencer casing | two skins, total ~1.5–2 mm | `[literature]` analogous | S21 | "typical thicknesses are 0.4 mm to 0.6 mm for each sheet, and the total thickness … in the range of 0.8 mm to 1 mm" |
| Any single-sheet muffler shell, industry floor | ≥ 0.8 mm | `[literature]` | S21 | "thickness of at least 0.8 mm or more" |
| Production petrol muffler shell modelled in a shell-noise study | 0.8 mm | `[literature]` | S17 (Table 1, Case A) | shell thickness 0.8 mm for the baseline sample |
| CSL tailpipe | 65 mm OD × 2.5 mm wall | `[measured]` | S4 | "I measured the tips on my old E46 M3 CSL yesterday, they utilise very thick wall tubing (2.5mm) for the tailpipes and the outside diameter of the tubing is 65mm" |

**Verdict on the presets.** 57 / 60 mm OD for sections 1 and 2 is right and is not changed. A
1.5 mm tube wall is the best-supported estimate (measured on the 40 mm primary; gives the 57 mm
ID already in the preset for section 2). For the rear can, 1.0 mm stays `[assumed]`, but it sits
inside an industry band (0.8 mm floor, 0.4–0.6 mm per skin for double-wall designs, 0.8 mm shell
in a published production-muffler model), so the assumed value is at the upper end of plausible
rather than arbitrary; 0.8 mm is the defensible low bound if a sensitivity sweep is wanted.

---

## 4. Aftermarket — published alloy and wall thickness

| Product / class | Alloy | Wall | Tag | Source | Quoted evidence |
|---|---|---|---|---|---|
| Turner T304 cat-back / centre section (E46) | T304 | **1.25 mm** | `[vendor]` | S5 | "T304 Stainless Material in a natural finish - 1.25mm wall thickness, back purged and TIG-welded throughout 2.0"OD Stainless Steel Mandrel Bent Tubing" |
| Ticon titanium tube (straight, 1.75"–3.5" OD) | CP1 (Grade 1) | **1.0 mm** (0.039") | `[vendor]` | S6 | "Ticon Industries Titanium Tubing is precision CNC seam welded from CP1 Grade Titanium for a consistent wall thickness and is perfect for custom Titanium exhaust hangers and fuel lines" |
| TMS Titanium tube | CP Grade 1 | **0.0390"** (0.99 mm) | `[vendor]` | S7 | "Titanium Tubing 1.8750 OD 0.0390 wall 48.000 long … Grade: CP Grade 1 … Sku: TN-102-04843-0000" |
| Gr2 titanium tube (general aftermarket) | Grade 2 | 1.0 or 1.2 mm | `[vendor]` | S25 | "this is seamless Gr2 titanium tube in 1,000 mm lengths, in 1.0 mm or 1.2 mm wall" |
| Titanium exhaust tubing, general | Ti | 1.0–1.2 mm vs stainless 1.5 mm+ | `[vendor]` | S8 | "tubing with significantly thinner walls—typically measuring just 1.0mm to 1.2mm in thickness, compared to the standard 1.5mm or thicker walls of stainless steel" |
| E46 M3 titanium rear section (Top Speed Pro1) | titanium | 60 mm OD tubing | `[vendor]` | S23 | "60mm O.D. Full Titanium Construction"; "Weight: Approx. 15 lbs – Significantly lighter than OEM" |
| Aluminised mild-steel tube (generic) | aluminised steel | 16 gauge = **1.52 mm** (steel) / 1.59 mm (stainless gauge) | `[vendor]` + `[estimate]` | S9, S10 | "Aluminized Exhaust Tubing 3 in. O.D. x 4 ft. L, 16-Gauge, Seam welded to maintain O.D. & I.D. size integrity for easier mandrel bending"; 16 ga steel = 0.0598 in = 1.519 mm |
| TA2 (Chinese aftermarket Ti) | GB/T 3621 TA2 ≡ ASTM Grade 2 (UNS R50400) | — | `[literature]` | S24 | "TA2 (CP Ti Grade 2) … Equivalent Grades CN TA2 (GB/T 3621) US ASTM B265 Grade 2 (UNS R50400)" |

**Reading.** Three wall regimes exist in the aftermarket: **~1.5 mm** (16-ga aluminised/409 mild
steel or thicker stainless), **1.0–1.25 mm** (304 stainless cat-backs — Turner publishes 1.25 mm),
and **0.8–1.0 mm** (titanium — Ticon and TMS both at 1.0/0.99 mm for CP1 stock tubing, Gr2
vendors at 1.0–1.2 mm). Nothing found publishes a wall below 0.039" (1 mm) for production
titanium tubing, so "0.8 mm titanium" is an `[assumed]` value for the *thin end* of the range
(thin-wall race fabrications), not a catalogue dimension. Titanium's alloy choice (CP1/CP2 vs
Gr5) tracks heat: CP1/CP2/TA2 for hot sections, Gr5 (Ti-6Al-4V) for hangers and brackets.

---

## 5. Material properties

### 5.1 Elastic and inertia properties

| Material | E (GPa) | ρ (kg/m³) | ν | Tag | Source | Quoted evidence |
|---|---|---|---|---|---|---|
| 304 austenitic stainless | 190–203 | 7850–8060 | 0.265–0.275 | `[literature]` | S11 | table rows: "Density 7.85–8.06 Mg/m³"; "Young's Modulus 190–203 GPa"; "Poisson's Ratio 0.265–0.275"; "Loss Coefficient 0.00095–0.0013" |
| 409 ferritic stainless | 195–205 | 7610–7820 | 0.275–0.285 | `[literature]` | S12 | table rows: "Density 7.61–7.82 Mg/m³"; "Young's Modulus 195–205 GPa"; "Poisson's Ratio 0.275–0.285"; "Loss Coefficient 0.00109–0.00144" |
| CP titanium (99.6 %) | 100–105 | 4505–4515 | 0.35–0.37 | `[literature]` | S13 | table rows: "Density 4.505–4.515 Mg/m³"; "Young's Modulus 100–105 GPa"; "Poisson's Ratio 0.35–0.37"; "Loss Coefficient 0.002–0.003" |
| Titanium Grade 2 | 105–120 | 4510 | 0.34–0.40 | `[literature]` | S14 | table rows: density 4.51 g/cm³; elastic modulus 105–120 GPa; Poisson 0.34–0.40; yield 345 MPa; UTS 485 MPa |
| Steel, structural / mild (carbon, uncoated) | 210 (iron 200) | 7800 | 0.31 (iron 0.30) | `[literature]` | S15 Table 1 | table rows: Steel 7800 / 210×10⁹ / 77×10⁹ / 0.31; Iron 7800 / 200×10⁹ / 77×10⁹ / 0.30 |
| Aluminised mild steel tube | use steel row above | 7800 | 0.30–0.31 | `[estimate]` | S15 + §4 | the aluminising layer is a µm-scale Al–Si coating on a ~1.5 mm steel wall; it changes corrosion life, not E, ρ or ν to any relevant precision |

**Derived (formula stated, for Branch 6 sanity checks):** areal mass m″ = ρ·h; coincidence
frequency f_c = c²/(2πh)·√(12ρ(1−ν²)/E), c = 343 m/s; ring frequency f_ring = c_L/(πD),
c_L = √(E/(ρ(1−ν²))); shell-mode scaling f ∝ h·√(E/ρ) at fixed D.

| Case | h (mm) | m″ (kg/m²) | c_L (m/s) | f_c (Hz) | f_ring at 60 mm OD (Hz) | Δ mass-law level vs 409/1.2 mm | h·√(E/ρ) rel. |
|---|---|---|---|---|---|---|---|
| 409, 1.2 mm (stock proxy) | 1.2 | 9.24 | 5309 | 10 200 | 28 200 | 0.0 dB | 1.00 |
| 409, 1.0 mm (stock shell) | 1.0 | 7.70 | 5309 | 12 200 | 28 200 | −1.6 dB | 0.83 |
| 304, 1.25 mm (Turner) | 1.25 | 9.95 | 5154 | 10 100 | 27 300 | +0.6 dB | 1.01 |
| 304, 1.0 mm (aftermarket) | 1.0 | 7.96 | 5154 | 12 600 | 27 300 | −1.3 dB | 0.81 |
| Ti CP, 1.0 mm (Ticon/TMS) | 1.0 | 4.51 | 5151 | 12 600 | 27 300 | −6.2 dB | 0.79 |
| Ti CP, 0.8 mm (thin-wall race) | 0.8 | 3.61 | 5151 | 15 700 | 27 300 | −8.2 dB | 0.63 |
| Aluminised steel, 1.52 mm | 1.52 | 11.86 | 5458 | 7 900 | 29 000 | +2.2 dB | 1.22 |

Two Branch 6 consequences fall straight out of this table: (i) every candidate has its
coincidence frequency above ~8 kHz and its ring frequency near 27–29 kHz, so the 400–1500 Hz
band where the shell radiates is far **below** coincidence and well below the ring frequency —
the wall behaves as a stiffness-controlled plate in bending, and the relevant driver is
areal mass and shell mode shape, not coincidence dips; (ii) a titanium system has
**2.6× less areal mass** than the stock 1.2 mm steel wall (0.8 mm Ti: 3.61 vs 9.24 kg/m²), so for
the same internal pressure excitation its mass-law transmission is ~8 dB worse, while its shell
modes sit ~37 % lower in frequency (0.63 vs 1.00) because the thickness reduction outweighs the
lower modulus. That is the quantitative core of "titanium is brighter and lighter-sounding".

### 5.2 Damping: material loss factor η and damping ratio ξ = η/2

| Quantity | Value | Tag | Source | Quoted evidence |
|---|---|---|---|---|
| 304 loss coefficient η | 0.00095–0.0013 | `[literature]` | S11 | AZoM property table "Loss Coefficient 0.00095–0.0013" |
| 409 loss coefficient η | 0.00109–0.00144 | `[literature]` | S12 | AZoM property table "Loss Coefficient 0.00109–0.00144" |
| CP titanium loss coefficient η | 0.002–0.003 | `[literature]` | S13 | AZoM property table "Loss Coefficient 0.002–0.003" |
| Steel, longitudinal loss factor (Cremer & Heckl) | 0.2–3 × 10⁻⁴ | `[literature]` | S15 Table 2 | "Steel 5100 / 3100 / 0.2 to 3 (10⁻⁴)" |
| Iron, longitudinal / flexural loss factor | 1–4 × 10⁻⁴ / 2–6 × 10⁻⁴ | `[literature]` | S15 Table 2 | "Iron 5050 / 3100 / 1 to 4 (10⁻⁴) / 2 to 6 (10⁻⁴)" |
| Bare steel structure, ξ | 0.001–0.002 (η 0.002–0.004) | `[literature]` | S15 Table 4 (Bachmann) | "Steel 0.001 to 0.002" |
| Small-diameter piping systems, ξ | **0.01–0.02** (η 0.02–0.04) | `[literature]` | S15 Table 3 (Adams & Askenazi) | "Small Diameter Piping Systems 0.01 to 0.02" |
| Large-diameter piping systems, ξ | 0.02–0.03 | `[literature]` | S15 Table 3 | "Large Diameter Piping Systems 0.02 to 0.03" |
| Metal structure with joints, ξ | 0.03–0.07 | `[literature]` | S15 Table 3 | "Metal Structure with Joints 0.03 to 0.07" |
| Aluminium / steel transmission lines, ξ | ≈ 0.0004 | `[literature]` | S15 Table 3 | "Aluminum / Steel Transmission Lines ≈ 0.0004" |
| Measured stock rear muffler (with internals), ξ | ≈ 0.005–0.02 above ~200 Hz (rises at low modes) | `[literature]` (measured in thesis) | S16 Fig. 3.8a (read off the plot) | "Stock rear muffler" curve; thesis: "rear muffler shows acceptable damping ratio levels for a sheet metal structure" |
| Measured bare shell (no internals), ξ | ≈ 0.001–0.005 | `[literature]` | S16 Fig. 3.8a, "Stuttgart JASA 2010" points | thesis: literature damping ratios are "considerably lower" because that muffler has "no interior parts (baffles, pipes)" |
| Measured front (packed, glass-wool) muffler, ξ | higher, 0.02–0.05, irregular | `[literature]` | S16 §3.1.4 | attributed to "porous glasswool" interaction |
| Loss-factor definition / metal behaviour | η = W_Dh / 2πU_ref = tan δ; metals low, ~frequency-flat | `[literature]` | S22 | "Metals like steel or aluminum typically show very low loss factors which are known to be constant over a wide range of frequencies and temperatures"; "Damping of metal structures in many cases result from parasitic effects such as joint damping due to dry friction or displacement (pumping) of air/fluid in gaps" |
| Sensitivity of resonant amplitude to damping | η 0.1 % → 1 % = −20 dB at resonance | `[literature]` | S22 | plate example, resonant amplitude ratio 10 |

**The important distinction.** Material η is *not* the damping of a welded exhaust. AZoM gives
η(304) ≈ 1.1 × 10⁻³ and η(Ti) ≈ 2.5 × 10⁻³ — a factor ~2, i.e. ~6 dB at a resonant peak, which
is already smaller than the 2–6 dB(A) differences that thickness and weld details produce (§6).
Measured muffler damping (ξ 0.005–0.02, S16) is ~10–20× the material η of any of these alloys,
and the thesis attributes it to "crimps, welds, rolls and interference fits" plus the interior
parts. Chalmers also shows the *same* shell with better welds has measurably different damping.
So for Branch 6:

- **pipe runs (bare welded tube, no packing):** η_struct = **0.01** (ξ 0.005) sits between bare
  continuous steel structures (η 0.004–0.008, S15 Table 4) and small-diameter piping with joints
  (ξ 0.01–0.02 → η 0.02–0.04, S15 Table 3); it is the conservative mid-point for a welded pipe
  run. Recommend **η = 0.01** as the preset value with an uncertainty band 0.004–0.03; do not
  use AZoM's 0.001, which is the *material* loss and produces resonance peaks ~10× too sharp.
- **muffler cans and separator walls (welded, jointed, with packing behind):** η_struct ≈ **0.02**
  (ξ 0.01), consistent with measured 0.005–0.02 ξ, with the glass-wool-backed front can at the
  top of the range. This overlaps the acoustic-absorber damping already modelled in the network.
- **Alloy choice does not change this within the resolution of any measurement found.** Give
  titanium the same η_struct as 304 (0.01) and carry the alloy difference only through E, ρ, h.
  A +0.001 difference in η changes a resonant peak by ≲1 dB and a broad-band average by less.

---

## 6. Published shell-radiation measurements vs thickness and material

| Study | Specimen / change | Result | Tag | Source | Quoted evidence |
|---|---|---|---|---|---|
| Rajadurai et al. 2015 | 1.0 mm shells; weld seam / embossing / double-wall variants; petrol muffler, ISO 5130, mic 500 mm at 45°, 3rd gear WOT 1000–6000 rpm | shell-radiation noise reduced "an average of 2 to 6 dB (A)"; dominant band **500–800 Hz** | `[literature]` | S17 | "an average of 2 to 6 dB (A)" |
| Rajadurai et al. 2015, Case E (weld seam) | both shells 1.0 mm | 2 dB(A); first shell mode **723 Hz**; modal strain energy 2.337E+4 → 1.569E+4 | `[literature]` | S17 | "723 Hz", "strain energy" table |
| Rajadurai et al. 2015, Case F | (0.6 + 0.6) mm double skin vs + 2 mm ceramic paper | 4 dB(A) at 1000–2600 rpm, 1.7 dB(A) at 2700–4000 rpm; shell resonance 620 Hz | `[literature]` | S17 | Case F table |
| Rajadurai et al. 2015, Case G | embossed shell (stiffening, no mass added) | raises shell stiffness, reduces radiation | `[literature]` | S17 | — |
| COMSOL/Fagerberg 2017 | shell 1 mm base; 0.5 mm; 2 mm | 0.5 mm: shell mode 180 Hz (172 Hz at 1 mm), **peak-to-dip ≈ 18 dB**, 8 Hz spread, dip at 188 Hz; 386 Hz acoustic resonance unchanged; 2 mm ≈ sound-hard, best in most third-octave bands except above 600 Hz | `[literature]` | S18 | "18 dB", "172 Hz", "180 Hz" |
| SAE 2020-28-0478 | 4 shell designs, internals unchanged | "single shell with lower thickness have the poor NVH performance … Shell or booming noise is also observed with this configuration"; double shell + ceramic blanket best; **≈0.6 dBA** total spread | `[literature]` | S19 | "difference around 0.6 dBA noise at 3rd and 4th Gear Pass by Noise (PBN) level among best and poor performing Shell configuration" |
| EXASYSDE / BE-5547 (1996) | production silencers, repeated specimens | **up to 20 dB** specimen-to-specimen spread; "the critical factor is the connection between shell and baffles"; middle silencer most critical | `[literature]` | S20 | "discrepancies up to 20 dB: the critical factor is the connection between shell and baffles" |

**What these actually support for the acceptance test.** (a) The addressable shell-radiation band
is ~500–800 Hz and the broadband credit for a design change is 2–6 dB(A), not 20 dB; (b) the
first shell mode of a 1 mm-class production can sits at ~170–720 Hz depending on size and
stiffening, i.e. squarely inside the acoustic passband, so a Branch 6 test should assert the
mode's presence and its frequency shift with wall thickness rather than an absolute level;
(c) specimen-to-specimen weld/baffle variation (up to 20 dB at a narrow band, S20) is larger than
the thickness effect, so an acceptance test must be a *relative* comparison against a fixed
baseline construction with a loose absolute tolerance; (d) a factor of 2 in damping moves a
resonance peak by ~6 dB (S22), so the test must not be passed by tuning η — calibrate damping
only against broad-band (≥ 400 Hz) levels, as the provenance rules already require.

---

## 7. What this means for Branch 6

### 7.1 Schema fields (matches `docs/research/branch6_vibroacoustic_pipe_shell.md` §1.2)

That branch spec, written against the same roadmap line, fixes the key names and the section ids:
`exhaust.pipe_materials.<sec>` with `wall_thickness_mm`, `youngs_modulus_gpa`, `density`,
`structural_damping`, `grade`, for `sec` in `main`, `collector`, `mid_rear`, `muffler`, `tailpipe`;
`muffler.wall` is reused as the shell thickness of cavity sections. The numbers below are meant to
fill exactly those keys, so no new schema is proposed here:

```json
"pipe_materials": {
  "main":     {"wall_thickness_mm": 1.2, "youngs_modulus_gpa": 200.0,
               "density": 7700.0, "structural_damping": 0.01, "grade": "SUS409/304"},
  "mid_rear": {"wall_thickness_mm": 1.2, "youngs_modulus_gpa": 200.0,
               "density": 7700.0, "structural_damping": 0.01, "grade": "SUS409/304"},
  "muffler":  {"wall_thickness_mm": 1.0, "youngs_modulus_gpa": 200.0,
               "density": 7700.0, "structural_damping": 0.02, "grade": "SUS409/304"}
}
```

- `structural_damping` is the **loss factor η** of the welded assembly (ξ = η/2), not the AZoM
  material loss coefficient (§5.2). Recommended: 0.01 for pipe runs, 0.02 for cans; band
  0.004–0.03.
- `wall_thickness_mm` pairs with the **inner** diameter already in the presets: the radiating
  outer radius is d/2 + h.
- `youngs_modulus_gpa`, `density` and ν do not appear in the Branch 6 schema; ν is quoted in
  §5.1 because f_c, c_L and the mass-law numbers use it.

### 7.2 Suggested preset material sets

| Preset | Alloy | wall_thickness_mm | E (GPa) | ρ (kg/m³) | ν | η_struct | Evidence grade |
|---|---|---|---|---|---|---|---|
| `e46m3_stock` | 409/304 stainless (unresolved) | **1.2** (pipes 1.5, can 1.0) | 200 | 7700 | 0.28 | 0.01 pipes / 0.02 can | pipes `[estimate]` (measured 1.5 mm primary); can `[assumed]` 1.0 mm |
| `e46m3_sport` | 304 | 1.25 | 196 | 7960 | 0.27 | 0.01 | `[vendor]` (Turner 1.25 mm; 304) |
| `e46m3_cat_back` | 304 | 1.0–1.25 (use 1.25) | 196 | 7960 | 0.27 | 0.01 | `[vendor]` |
| `e46m3_resonator_delete` | 304 | 1.0 | 196 | 7960 | 0.27 | 0.01 | `[vendor]` (1 mm-class aftermarket stainless; S2's internals note) |
| `e46m3_muffler_delete` | 304 | 1.0 | 196 | 7960 | 0.27 | 0.01 | same |
| `e46m3_straight_through_race` | Ti CP1/CP2 (TA2) | 0.8 (thin end) / 1.0 (vendor) | 105 | 4510 | 0.35 | 0.01 | 1.0 `[vendor]`; 0.8 `[assumed]` |
| (alternative) aluminised mild steel | steel | 1.52 (16 ga) | 210 | 7800 | 0.31 | 0.01 | `[vendor]` + gauge `[estimate]` |

The stock 1.2 mm is a system-level default that sits between the two tagged figures (§3): pipes
1.5 mm `[estimate]` from the one measured primary wall, rear can 1.0 mm `[assumed]`. If Branch 6
wants per-element honesty, set `pipe_materials.main/mid_rear.wall_thickness_mm = 1.5` and `muffler.wall = 1.0` and
use 1.2 only where a single scalar is needed; the band 1.0–1.5 mm is the uncertainty to quote.

Suggested concrete defaults, in the four numbers requested: **stock** `wall_thickness_mm` 1.2,
`youngs_modulus_gpa` 200, `density` 7700, `structural_damping` 0.01; **aftermarket 304**
1.0–1.25 (use 1.25 Turner / 1.0 generic), 196, 7960, 0.01; **titanium** 0.8–1.0 (use 0.8 for
the race preset, 1.0 for a conservative build), 105, 4510, 0.01 (alloy-independent, §5.2).

### 7.3 The three Branch 6 assertions these numbers can defend

1. **Mass-law / areal-mass assertion.** At 500–800 Hz all candidates are far below coincidence
   and ring frequency, so shell radiation for a given internal excitation scales with 1/(ρh).
   Going stock 1.2 mm steel → 0.8 mm titanium at the same OD is a ~8 dB *penalty*, to 304 1.25 mm is
   ~+0.6 dB, aluminised 16-ga is ~+2 dB. If a preset sounds brighter after the wall is thinned,
   that is the expected direction and it is not a bug.
2. **Mode-frequency assertion.** First shell mode scales with h·√(E/ρ) at fixed diameter:
   titanium 0.8 mm puts the can's first shell mode ~37 % below a 1.2 mm steel can; a 304 1.0 mm
   can is ~19 % below. The mode should move as predicted by that scaling (compare S17's 723 Hz
   at 1.0 mm and S18's 172→180 Hz for 1.0→0.5 mm) and no test should key on the absolute
   frequency, since geometry and stiffening move it by a factor of 2–3.

3. **Roadmap acceptance criterion ("thin-walled stainless/titanium presets exhibit distinct
   high-frequency metallic ring compared to thick-wall mild steel configurations").** The
   numbers support it through the coincidence frequency rather than through the mode frequency:
   2.0 mm mild steel has f_c ≈ 6.1 kHz, 1.5 mm ≈ 8.2 kHz, while 0.8 mm 304 and 0.8 mm titanium
   both sit at ≈ 15.7 kHz. A thin wall therefore keeps radiating efficiently two octaves higher
   before the coincidence dip closes the radiation window (f_c is ∝ 1/h and almost
   material-independent, because the √(E/ρ) terms of steel and titanium nearly cancel). Expect
   the audible difference to sit **above ~2 kHz**, not in the 500–800 Hz band that dominates the
   dB(A) shell-noise studies in §6 — the two facts are consistent (A-weighted level is governed
   by 500–800 Hz; "ring" is governed by where the radiation window closes). If a test asserts
   ring, assert the 2–8 kHz third-octave slope and the f_c position, not the dB(A) total.

### 7.4 Reconciliation with the Branch 6 built-in material table

Read against `docs/research/branch6_vibroacoustic_pipe_shell.md` §1.3 (read 2027-01-01), the
built-ins agree with this note on E, ρ and ν within the published scatter, and differ on three
points worth a decision:

| Key | Branch 6 built-in | This note | Comment |
|---|---|---|---|
| `ss304` E / ρ / ν | 193 GPa / 7900 / 0.29 | 190–203 GPa / 7850–8060 / 0.265–0.275 | inside the AZoM band; ν 0.29 is marginally above 0.275, immaterial |
| `ti` E | 114 GPa | 100–105 (CP) / 105–120 (Gr2) | 114 fits **Grade 2** tube; Ticon/TMS sell **CP1** tube, where 100–105 GPa is the correct band. 114 is defensible for CP2/TA2 — say which grade the number is for |
| `mild` wall | 1.2 mm | 16-ga = **1.52 mm** (S9/S10); BMW manifold 1.0 mm `[spec]` | 1.2 mm is the common *stainless* tube gauge, not the aluminised-tube gauge actually sold; 1.5–1.6 mm is the aluminised value |
| `mild_thick` wall | 2.0 mm | no 2.0 mm wall found in commercial aluminised tube; 16-ga 1.52 mm is the norm | 2.0 mm is above anything sourced; a 1.5 mm control is better supported, and the ≥0.8 mm single-sheet patent norm (S21) is the *floor*, not a target |
| `structural_damping` | 0.005 (304), 0.002 (Ti), 0.008 (mild) | **0.01** pipe runs / 0.02 cans, alloy-independent | 0.002 for Ti is the AZoM *material* loss coefficient; the welded-assembly value should not fall when the alloy changes. 0.005 sits at the top of the bare-structure band (η 0.002–0.004) and below the small-diameter piping band (η 0.02–0.04). Difference is ≤6 dB at a resonance peak, so it is a calibration choice, not a blocker — but do not let Ti keep 0.002 while 304 has 0.005, or the model will attribute an alloy-driven damping difference (~8 dB at peaks) that this evidence does not support |

No conflict on the key names or on the section ids; §7.2 above can be read directly as the
per-preset values for `pipe_materials`.

### 7.5 What not to claim

- Do not call 409 or 304 "the" E46 M3 alloy. The record is contradictory (§2) and no
  metallurgical test or BMW parts catalogue grade was found.
- Do not present 1.0 mm as a measured rear-silencer shell; it is `[assumed]` and should stay
  labelled so.
- Do not use the AZoM loss coefficients as assembly damping (§5.2).
- Do not use the 20 dB specimen spread of S20 as an expected gain; it is the penalty for poor
  weld/baffle joins, not a design credit.

---

## 8. Open gaps

1. **No measured E46 M3 wall thickness for any pipe or can.** The only direct caliper numbers in
   the repo are the 40 mm / 1.5 mm primary (S2) and the CSL 65 mm / 2.5 mm tailpipe (S4). A
   single sectioned offcut (micrometer on the cut edge, or ultrasonic thickness gauge) would
   convert §3 from `[estimate]`/`[assumed]` to `[measured]`.
2. **Alloy grade unresolved** (austenitic per S1 `[spec]`; 409 per S3 owner post). An XRF or
   spark-OES on a stock manifold or rear can would settle it.
3. **No E46-specific shell-radiation measurement.** All dB(A) anchors are generic petrol
   mufflers (S17, S18, S19) or project-level silencer work (S20); none is an E46 M3.
4. **No published titanium exhaust shell-radiation measurement.** The
   titanium case in §7.2 is derived from E, ρ, h via the scaling in §5.1, not from a Ti-specific
   test. Ticon/TMS publish tube dimensions, not acoustic data.
5. **Loss-factor band for welded thin-wall stainless** is taken from generic piping-system
   tables (S15) rather than from a modal test of an exhaust pipe; the measured muffler values in
   S16 are the closest direct analogue found.
6. **Aluminised coating properties** (µm Al–Si layer) were not sourced; treated as negligible
   for E, ρ, ν, which is standard but unverified here.

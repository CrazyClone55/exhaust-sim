# BMW E46 M3 (2001–2006, S54B32) — Stock Exhaust System: Sourced Engineering Description

Purpose: geometry + acoustic inputs for a physics-based exhaust-sound simulator.
Scope: **OEM (stock) system only**. Aftermarket parts are used only as cross-checks or as
evidence about the size of OEM interfaces, and are always labelled as such.

Evidence labels used throughout:

| Label | Meaning |
|---|---|
| `[spec]` | Published by BMW M / Tier-1 supplier (ArvinMeritor–MTZ paper) or BMW press data |
| `[measured]` | Measured by an individual owner on a stock part (forum post, with method stated) |
| `[vendor]` | Stated by an aftermarket manufacturer/distributor, usually about a stock interface |
| `[estimate]` | Derived here (geometry, or arithmetic); not directly sourced |
| `[unverified]` | Single weak source, conflicting sources, or my inference from ambiguous text |

Model year span covered: 09/2000 (E46 M3 launch) to 08/2006; US (S54, USA) and ECE (Euro) variants differ.

---

## 1. Variant map: the one split that changes everything

The E46 M3 exhaust exists in two layouts, and **where the two catalysts sit is the difference**:

* **ECE (Euro):** headers are uncatalysed; the catalysts are in the front pipes (Section 1).
* **US (and the catalytic-converter layout used to meet LEV I):** the catalysts sit *next to the
  engine*, i.e. in the header assembly, because "For the USA, placing the catalytic converters near
  to the engine enables it to meet LEV I compliance" `[spec]` [1]. BMW M: "For the U.S. model, a
  different exhaust manifold was developed. Because of the position of the catalytic converter next
  to the engine, a different pipe layout from the ECE model has been developed, but the design
  features resemble the ECE version." `[spec]` [1].
* Consequence, confirmed by a parts-catalogue-linked vendor note: "Replaces BMW front resonator
  section part # 18107832909 (18-10-7-832-909) on US vehicles. **Euro-spec vehicles have a catalytic
  converter in this location.**" `[vendor]` [13] — i.e. **US Section 1 has a resonator, ECE Section 1
  has the cats.** Forum guide agrees: "US cars came with only one resonator." `[vendor/forum]` [7].

Parts-catalogue part numbers (US, E46 M3 S54, group 18 Exhaust system; RealOEM/bmwfans mirror) [2][3][4][6]:

| Item | P/N | Catalogue weight | Notes |
|---|---|---|---|
| Exhaust manifold, front ZYL.1-3 | 11627830658 → 11627833500 (from 03/2005) | – | 3-into-1 bank 1–3 [5] |
| Exhaust manifold, rear ZYL.4-6 | 11627830659 | – | 3-into-1 bank 4–6 [5] |
| Catalytic converter/front silencer (ECE, catted) | 18307832488 (to 03/2005) / 18307836508 (from 03/2005) | 12 kg / 10.8 kg | ECE Section 1 [6] |
| Exhaust pipe (US front section, "front resonator") | 18107832909 | 6.5 kg | US Section 1 [3][13] |
| Intermediate pipe (Section 2) | 18107832313 | 9.4 kg (US page) / 9.2 kg (2nd page) | both variants [4] |
| Rear muffler (Section 3) | 18107831783 | 26.7 kg / 24.2 kg | [4] |
| Flat gasket (Section 2 ↔ Section 3) | 18307830674, qty 2 | – | 2 flanges, 2 pipes [4][20] |
| Rear-muffler/tailpipe hardware | 18107832644, 18107832991, 18211436309 | 305 g / 122 g / 760 g | [4] |

**Weight caveat:** the catalogue weights (sum of US cat-back = 6.5 + 9.4 + 26.7 = 42.6 kg) already leave
little room under BMW's stated "under 50 kg" system target once headers are added, so catalogue
figures are probably gross/shipping weights, or the 50 kg figure is ECE-without-header-option
dependent. Treat per-part catalogue weights as ±10 % and flag the conflict. Independently, Dinan
weighed a stock E46 M3 muffler at "58 lbs" (26.3 kg) `[measured, third party]` [15], which matches the
26.7 kg catalogue value closely; the forum guide quotes "56lbs" `[forum]` [7].

---

## 2. Flow topology, ports → tailpipes

```
S54 head (6 ports, firing order 1-5-3-6-2-4)
│
├─ Bank 1-3: 3 equal-length primaries → IHU 3-into-1 collector  (cyl. 1-2-3)
└─ Bank 4-6: 3 equal-length primaries → IHU 3-into-1 collector  (cyl. 4-5-6)
│                 [ECE: flange → twin front pipes → 2 cats in Section 1]
│                 [US : 2 cats integrated in the header assembly, one per bank]
│
Section 1  (twin pipes, ~2.25 in nominal)
│   ECE: each pipe run carries one "closed-loop, three-way catalytic converter": two cylindrical
│        EMITEC metal monoliths in series per converter, 200 cpi, 40 µm foil, Engelhard 3-metal coat [1]
│   US : twin pipes + ONE resonator on one side only (part 18107832909) [7][13]
│
│   ── "interference pipe" joins the two runs immediately after the converters/cats → H-crossover
│      ("an interference pipe connects the two pipe runs. This cross-coupling point leads to an
│       increase in torque at medium engine speeds") [1]
│
Section 2  "Intermediate pipe" 18107832313 : twin 60 mm OD pipes, 3-bolt flanges at the joints
│   - H-crossover at the FRONT of the section (forum: "factory H-Pipe crossover in the beginning of
│     this section") [7]; vendors: "two 60mm diameter tubes, with a 'H' crossover and small resonator" [14]
│   - ONE small "intermediate silencer", V = 1.8 dm³, double-walled one-piece casing, mid-section [1]
│   - pipes deform locally for floor clearance ("some small portions of the exhaust flattened out
│     for clearance purposes") [9]
│
Section 3  Rear silencer 18107831783 : single transverse can behind the differential, 40 dm³ [1]
│   - 2 inlet pipes (twin flow maintained to the rear silencer) [1]
│   - "mainly designed as an absorption silencer" + "one chamber of the rear silencer acts as a
│      resonator. The twin exhaust flows are divided to obtain the four tailpipes in this chamber" [1]
│   - 2 pairs of chrome-plated tips, 2 per side, in two bumper cut-outs, individually replaceable
│
4 × tailpipe, 65 mm OD × 2.5 mm wall (60 mm ID) [measured on CSL] [18]
```

Section-to-section joints (from the US parts list and the flange repair-kit listing): the header
outlets join Section 1 at three-bolt flanges (BMW M states the connection-to-exhaust-system flanges
are sheet-metal, 3-bolt, replacing 4-bolt cast flanges, saving "50 percent" weight) `[spec]` [1];
Section 2 → Section 3 is a **2-pipe, 4-flange, bolted flange joint** (two flat gaskets 18307830674,
six M8 nuts and six M8×30 bolts) — "Four flanges are used to clamp together and seal the intermediate
pipe to the rear muffler / backbox" `[vendor]` [20].

It is **not** an X-pipe from the factory: BMW M calls it an "interference pipe"; every vendor
description of the stock part calls it an "H" crossover [10][14]. Aftermarket X-pipe sellers market
the change explicitly as a replacement of that H + resonator: "Instead of using two pipes with an 'H'
crossover and small resonator, lacks velocity, the RE X-pipe maximizes gas velocity by merging the
two smaller tubes into one large 76mm tube" `[vendor]` [14].

---

## 3. Headers (Section 0)

| Quantity | Value | Label | Evidence |
|---|---|---|---|
| Configuration | Tubular, per-bank 3-into-1, six **equal-length** primaries, cyl. 1-2-3 / 4-5-6 | `[spec]` | "six individual primary pipes of identical length"; "the three cylinders 1-2-3 and 4-5-6, respectively, were therefore led to a common collector pipe" [1] |
| Primary ID / wall (ECE) | wall thickness **1 mm**, IHU hydroformed, all primary and secondary pipes in one piece | `[spec]` | "A wall thickness of only 1 mm is sufficient for the exhaust manifold" [1] |
| Primary OD (US) | **40 mm OD**, 1.5 mm wall, 37 mm ID | `[measured]` | "The runner tube is 40mm OD, 1.5mm wall (37mm ID) and all bends in bank 2 are 40mm radius." (owner scan of US headers; he notes "my scans were not great") [10] |
| Primary length (US) | **~246 mm** runner + **~70 mm** exhaust-port length ⇒ ~316 mm port→collector | `[measured]` | "runner length is approximately 246mm by my numbers after remodeling the header to fit, and I measured ~70mm for the exhaust port length" [10] |
| Bend radius (US bank 2) | 40 mm | `[measured]` | same post [10] |
| Bank swapping (US) | US headers swap banks L↔R relative to ECE | `[measured]` | "the banks switch sides L-R on US headers for packaging reasons" [10] |
| Primary OD (ECE) | not published — inferred ~40 mm from the US scan `[unverified]` | | [1][10] |
| Collector outlet Ø | not published `[not found]` | | see §8 |
| Weight | not itemised; system total < 50 kg incl. manifold `[spec]` | | [1] |
| Design target (context, not geometry) | PipeMax run quoted in the same thread targets 2-step 40.6 / 43.7 mm primaries, total primary 555–646 mm, dual system 64.2–70.5 mm | `[design target, not stock]` | [10] |

Note the mismatch worth remembering for simulation: the measured **US** primary is 40 mm OD/246 mm
long (short, fat, IHU, 3-into-1), whereas ECE equal-length headers are commonly described as having
"slightly longer primaries" `[forum]` [7].

---

## 4. Catalysts

| Quantity | Value | Label | Evidence |
|---|---|---|---|
| Number / position | 2 converters, one per pipe run. ECE: in Section 1 ("Front Pipes with Catalytic Converter"). US: in the header assembly, next to the engine | `[spec]` | §1 quotes from [1] |
| Monoliths per converter | **2 cylindrical metal monoliths in sequence** (EMITEC) | `[spec]` | "Two cylindrical metal monoliths from the company EMITEC are arranged in sequence for each catalytic converter." [1] |
| Cell density | **200 cells/in²** | `[spec]` | "a low number of cells (200 per square inch)" [1] |
| Foil gauge | **40 µm** | `[spec]` | "reduced foil gauge (40µm) and a three-metal coating from the Engelhard Company" [1] |
| Inlet cone | IHU-formed diffuser ("free-flowing transitions (diffusers)") | `[spec]` | "IHU pipes are used for the flow to the catalytic converters. This technology enabled the required cross-section for the twin-flow exhaust system and free-flowing transitions (diffusers) to be realized." [1] |
| Can Ø / monolith Ø, length, volume | **not published anywhere found** | `[not found]` | — |
| US extra hardware | 1 EGT bung + 2 pre-cat + 2 post-cat O2 bungs in the US header assembly (4 O2 + 1 EGT total) | `[vendor/forum]` | [12][7] |

Simulator note: two 200-cpi monoliths in series per bank means the "cat" is acoustically a pair of
short, wide, absorptive/reflective sections; treat each monolith as a sudden area expansion, a
narrow duct of roughly 100–130 mm Ø and 100–150 mm length `[estimate]`, and the whole converter body
as ~250–350 mm long `[estimate]`. No OEM figure exists for these; do not quote them as measured.

---

## 5. Section 1 / Section 2 pipes and the crossover

| Quantity | Value | Label | Evidence |
|---|---|---|---|
| Section 1 nominal (US) | **2.25 in (57 mm)** | `[vendor]` | "Stock diameter is 2.25" (adequate for most … and compatible with stock headers and section 1)" [7]; Supersprint's regular M3 line is described as "2.25 inch setup" for stock section 1 [7] |
| Section 1 ID | ~54 mm if 2.25 in is OD with 1.5 mm wall | `[estimate]` | — |
| Section 1 US resonator | one resonator, one side only | `[vendor/forum]` | [13][7] ("MotoIQ: BMW only resonated one side") |
| Section 2 pipe OD | **60 mm OD** | `[measured]`+`[vendor]` | "My rough measurements have the piping at 60mm OD and the BCD at 80mm … three-bolt flanges, just after the resonator (rear resonator section 2)" [8]; "the factory section 2 utilizes two 60mm diameter tubes, with a 'H' crossover and small resonator" [14]; MotoIQ: "Here's a snapshot of the stock center section's cross-over piping … Each pipe is 60-mm in size." and "twin 60-mm (2.36-in) piping" [9] |
| Section 2 pipe ID | 57 mm (60 mm − 2×1.5 mm) | `[estimate]` | wall from the header measurement [10] |
| Section 2 tube area | twin 60 mm ≡ 8.76 in² ≡ one 3.34-in pipe | `[vendor calc]` | [9] |
| Section 2 flange | 3-bolt, bolt circle Ø 80 mm | `[measured]` | [8] |
| Section 2 → 3 joint | 2 pipes, 4 flanges; step-down ("the section 2 - to - 3 factory connection which is a smaller diameter" than Supersprint's 63.5 mm line) | `[vendor]` | [17] |
| Section 2 → 3 pipe OD | 60 mm at the section-2 side (same measurement point as above); mating muffler inlet assumed equal | `[measured]`/`[estimate]` | [8] |
| Conflicting claim | Rogue lists "OEM is 50mm" for the pipes its RASP pipe replaces | `[vendor, conflicting]` | [21] — contradicts 60 mm OD measurement; probably refers to a different section or to ID. Unresolved. |
| Section 2 length | ≈ 1.75 m (direct-replacement X-pipe ships 69 × 12 × 7 in) | `[vendor packaging]` | [16] |
| Local deformations | section 2 pipes are flattened locally for floor clearance | `[vendor]` | [9] |

---

## 6. Intermediate silencer (Section 2 resonator)

| Quantity | Value | Label | Evidence |
|---|---|---|---|
| Volume | **1.8 dm³** | `[spec]` | "The intermediate silencer has a volume of 1.8 dm3." [1] |
| Construction | one-piece **double-walled** casing | `[spec]` | "The one-piece outer casing is double-walled." [1] |
| Position | mid-length of Section 2 ("halfway down on this section") | `[forum]` | [7] |
| Acoustic role | it is the element BMW tuned for the "motor-sport type of exhaust sound" | `[spec]` | "The motor-sport type of exhaust sound that is a feature of the new BMW M3 was obtained at the intermediate silencer within the framework of the regulations currently in force. The size and position of the intermediate silencer were …" [1] |
| External dims | not published. Geometrically 1.8 L ⇒ e.g. Ø 100 mm × 230 mm, or Ø 110 × 190 mm | `[estimate]` | from 1.8 dm³ |
| Internal type | straight-through (vendor descriptions of "small resonator" / "tiny straight through resonator halfway down") | `[forum]` | [7] |

---

## 7. Rear silencer (Section 3)

### 7.1 Volume, form, packaging

| Quantity | Value | Label | Evidence |
|---|---|---|---|
| Volume | **40 dm³** | `[spec]` | "could a large-volume rear silencer (40 dm3) be located across and behind the differential at the rear of the car" [1] |
| Sizing rule | V ≥ 12 × swept volume | `[spec]` | "the facto 'X' should not be less than 12 times the swept volume" [1]; check: 12 × 3.246 L = 39.0 L ≈ 40 dm³ ✔ `[estimate]` |
| Layout | **transverse** (across the car), behind the differential; required an M3-specific floor-pan modification | `[spec]` | [1] |
| Shell | **two deep-drawn sheet-metal half-shells**, welded after internals installed; curved boundaries stiffened with swage lines and panels | `[spec]` | [1] |
| Inlets | 2 | `[spec]` | "The twin-pipe exhaust flow was maintained up to the rear silencers" [1] |
| Outlets | 4 (two pairs of chrome-plated cylindrical tailpipes, in two bumper cut-outs) | `[spec]` | [1] |
| Split | "The twin exhaust flows are divided to obtain the four tailpipes in this chamber" — all four are functional, the split happens in the resonant chamber | `[spec]` | [1] |
| External L×W×H | **not published**; ~1150–1250 × ~200 × ~175 mm (V ≈ 40 L) | `[estimate]` | inferred from 40 dm³ + shipping box of a direct-fit aftermarket rear section (113 cm wide) [22] |
| Weight | 24.2–26.7 kg catalogue; 58 lb (26.3 kg) weighed by Dinan; 56 lb claimed on forums | `[catalogue/measured]` | [4][15][7] |
| CSL variant | "claimed to be lighter 5–10 lbs" with thinner piping in the cats | `[forum]` | [7] |

### 7.2 Internal construction

From BMW M (authoritative, qualitative) `[spec]` [1]:

* "The M3's rear silencer was therefore **mainly designed as an absorption silencer**, since this
  construction best unites both requirements" (flow + silencing).
* "Through **specific division into reflection and adsorption sections**, the advantages of broadband
  and narrow-band silencing were combined."
* "To attenuate the ignition frequencies, **one chamber of the rear silencer acts as a resonator**."
  Tuned empirically; used to optimise the outlet noise level to the firing frequency for the
  accelerated drive-by (Fig. 9).
* Absorbent: "**Only glass (Advantex) is used as an absorption material** for the M3."
* "By matching the **effective tailpipe length to the rear silencer volume**, low frequency drumming
  (< 100 Hz) … was considerably reduced."

From Dinan's tear-down/flow work `[vendor measurement]` [15]:

* "requiring exhaust gasses to make **180 and 360 degree turns** within the stock muffler's internal
  chamber results in a large increase in back-pressure. Our pressure-tap measurements indicated
  **1.1 PSI at peak power** (333 hp @ 7900 rpm)"; Dinan's redesign reached 0.2 PSI.
* "the vehicle design apparently did not lend itself to the more traditional twin muffler approach,
  necessitating a 'split' within the single muffler case in order to feed the four tips."

From the cut-open photo (imgur, EuroWise, linked in [7]) — `[photo interpretation, medium-low confidence]`:

* Two transverse baffles partition the can into **three chambers** (inlet chamber / central chamber /
  outlet chamber).
* The two inlets enter at one end and each makes a **U-bend** before becoming two parallel
  longitudinal pipes running the length of the can.
* In the central chamber each longitudinal pipe has a **perforated sleeve section** (acoustic
  communication with that chamber); the rest of the run is solid pipe.
* Two of the four outlets are fed by the long longitudinal pipes, two by short branches — i.e. a
  long path and a short path per side.
* **No fibrous packing is visible** in this specimen (empty-looking chambers) — contradicts BMW's
  Advantex statement, so either the wool was removed/washed out or sits behind the perforated
  sleeves. Treat packing as present-but-unknown-thickness `[unverified]`.
* Can aspect ratio in the photo: length : height ≈ 4–5 : 1, length : depth ≈ 3 : 1.

Forum consensus summary that matches all of the above: "The muffler is not valved internally and is a
very good flowing muffler. It features **perforated tubes and one crossover chamber**." `[forum]` [7]
The "crossover chamber" is the resonant chamber in which the flows are divided to the four tips.

### 7.3 Dual-path consequence

For simulation, the stock rear silencer is best modelled as: 2 inlet pipes → 2 U-bends → 2 parallel
perforated ducts in a 3-chamber can (one chamber acting as a Helmholtz/side-branch resonator) →
4 outlets arranged as 2 long-path + 2 short-path tips. Dinan's measured 180°/360° turns and the
1.1 psi backpressure are the only quantitative flow data found for the stock box.

---

## 8. Tailpipes (tips)

| Quantity | Value | Label | Evidence |
|---|---|---|---|
| Count / layout | 4, in two pairs, one pair each side, in two bumper cut-outs | `[spec]` | "Two pairs of cylindrical, chrome-plated exhaust tailpipes in two cutouts of the bumper trim" [1] |
| Tip OD | **65 mm** | `[measured]` | "I measured the tips on my old E46 M3 CSL yesterday, they utilise very thick wall tubing (2.5mm) for the tailpipes and the outside diameter of the tubing is 65mm." [18] |
| Tip wall | **2.5 mm** ⇒ ID 60 mm | `[measured]` | same [18] |
| Second opinion | "The tips on my M3 stock muffler are right around 63mm outer diameter" | `[measured]` | [19] |
| Vendor corroboration | Supersprint offers "80mm tips and smaller, **65mm factory-like tips**" | `[vendor]` | [11] |
| Attachment | individually replaceable, **blind-riveted**, with internal diffuser and strengthening ring, plus a **crush zone** for 15 km/h rear impacts | `[spec]` | Fig. 5 and text: "crash-optimized exhaust tailpipes", "crumple zone of suitable length inside the tailpipes", "the tailpipes can be easily replaced individually" [1] |
| Tip protrusion / length | not published; ~120–180 mm visible length | `[estimate]` | — |
| Factory internal feed | aftermarket tip vendors note the "double tip exits" are largely aesthetic, "that's the way the BMW factory did it as well on the E46 M3" | `[vendor]` | [9] |

---

## 9. Routing lengths and vehicle geometry

Vehicle (BMW press data, E46 M3 coupé) `[spec]` [23]:
length 4492 mm, width 1780 mm, height 1372 mm, **wheelbase 2731 mm**, track 1508/1525 mm.

Path lengths (`[estimate]` unless noted; derived from the measured header, the section lengths implied
by shipping boxes, and the car's longitudinal geometry):

| Segment | Length | Basis |
|---|---|---|
| exhaust port → collector | **0.32 m** (0.246 + 0.070) | `[measured]` US header scan [10] |
| US: collector → cat inlet | ~0.03–0.06 m (cat bonded directly behind collector) | [12] |
| US cat body | ~0.25–0.30 m (2 monoliths in series) | `[estimate]` |
| ECE: collector flange → cat inlet | ~0.30–0.50 m | `[estimate]` |
| cat outlet → H-crossover ("interference pipe") | ~0.15–0.40 m | "After the catalytic converters, an interference pipe connects the two pipe runs" [1] |
| H-crossover → intermediate silencer | ~0.6–0.8 m (resonator is "halfway down" section 2, section 2 ≈ 1.75 m) | [7][16] |
| intermediate silencer → muffler inlet flange | ~0.7–0.9 m | as above |
| Section 2 total (flange to flange) | **~1.75 m** | `[vendor packaging]` 69 in [16] |
| muffler inlet → internal U-bend + perforated duct | ~0.5–0.8 m internal path | `[estimate]` from photo + Dinan turns [15] |
| muffler outlet → tip exit | ~0.15–0.25 m | `[estimate]` |
| **Total per bank, port → tip** | **≈ 3.2–3.6 m** | `[estimate]` |

Longitudinal landmarks (`[estimate]` from 4492 mm length / 2731 mm wheelbase): headers under the
bonnet just behind the front axle line; catalysts/Section 1 in the transmission tunnel; H-crossover
and intermediate silencer under the front seats to rear seat area; Section 2 rises past the rear axle
(subframe area, "required cross-sections in the rear axle area" [1]); muffler transverse behind the
differential at the very rear; tips at the bumper. Sedan/coupé floor-pan modification is M3-specific
and exists precisely to fit the transverse 40 dm³ can [1].

---

## 10. Acoustic data

### 10.1 Sourced facts

| Fact | Value | Label | Evidence |
|---|---|---|---|
| External (drive-by) noise limit the system was engineered to | **75 dB(A)** ("Lex Ferrari" pass-by) | `[spec, legal limit]` | [1] |
| Development noise measurement point | "Vechicle Tested: BMW E46/2 M3 / Measure point: **Tailpipe right of 50cm/45 degrees**", 1/3-octave spectra 1000–5000 rpm (Figs 9–11) | `[spec]` | [1] |
| Backpressure | **300 mbar at 8000 rpm**, "40 percent better than on the previous model (E36 M3)" | `[spec]` | [1] |
| Low-frequency drumming target | tailpipe effective length matched to silencer volume to suppress **< 100 Hz** | `[spec]` | [1] |
| Silencer volume rule | ≥ 12 × swept volume | `[spec]` | [1] |
| Silencer volume growth vs E36 | "increased by over 50 percent"; system weight held "under 50 kg" incl. manifold | `[spec]` | [1] |
| Resonance chamber tuning | "Tuning of the resonance chamber took place empirically in several development stages" | `[spec]` | [1] |
| Interior character | "clear acoustic feedback of the engine's load and speed status is backed by full-bodied air intake noise"; "restrained, but sporting interior acoustics" | `[spec]` | [1] |
| Mass-damper / mount detail | 2 mounts at centre (rubber with steel insert, stabilised to 200 °C) + 3 at the rear silencer | `[spec]` | [1] |
| Material | all metal parts high-temperature austenitic stainless steel (except monoliths) | `[spec]` | [1] |

### 10.2 Owner/vendor measurements (use with caution)

| Measurement | Value | Evidence |
|---|---|---|
| Stock US E46 M3, full throttle 7 000 rpm, 4th gear | "peak DB was around 89" ; cruise at 85 mph "78 DB" | `[forum memory, uncalibrated]` [24] |
| 100 % stock cats + S1 + S2 + OEM muffler, idle | "Idle shows 92dB" | `[vendor, mic/position unspecified]` [14] |
| UK track-day static tests (0.5 m / 45°, ¾ max rpm) | Standard-exhaust E46 M3 passes 101 dB limits (e.g. Bedford) | `[forum anecdote]` [25] |
| Stock E46 M3 with Eisenmann Sport backbox, rest stock | 94.8 dB(A) @ 5500 rpm, Bedford | `[forum, measured at circuit]` [25] |

### 10.3 Drone / resonance RPMs

No instrumented stock-system drone study was found. What is citable:

* BMW M explicitly targeted "< 100 Hz" tailpipe drumming, and for this 6-cylinder engine the firing
  frequency is f = rpm/20 (3 firings per revolution): **100 Hz at 2000 rpm, 125 Hz at 2500 rpm,
  150 Hz at 3000 rpm, 400 Hz at 8000 rpm** `[derivation]`. BMW's "< 100 Hz" drumming window therefore
  corresponds to **below ≈ 2000 rpm** `[estimate]`.
* The intermediate silencer's "size and position" were tuned to shape the "motor-sport" character and
  the drive-by level [1]; removing it is what aftermarket vendors sell as a volume/rasp increase:
  "The Rogue section 2 midpipe will eliminate the factory resonator ahead of the rear muffler. Without
  the resonator there to dampen the sound the overall volume will be louder." `[vendor]` [14]
* Community notes attribute E46 M3 "rasp" specifically to the stock Section 2 H-crossover/resonator
  pair, which is the reason virtually every aftermarket Section 2 replaces it [14][7].
* No source gives a stock drone rpm band (e.g. "2200 rpm at 80 mph") with instrumentation. The common
  forum figure of ~2 000–3 000 rpm cruising drone is `[unverified]` and is not repeated here as data.

---

## 11. Simulation-ready summary table

| Element | Count | OD (mm) | Wall (mm) | ID (mm) | Length (mm) | Volume/weight | Label |
|---|---|---|---|---|---|---|---|
| Header primary | 6 | 40 (US) | 1.0 (ECE) / 1.5 (US) | 37 (US) | 246 runner + 70 port | – | measured/spec |
| Header collector | 2 | not published | – | – | – | – | gap |
| Cat monolith (US: in header; ECE: in S1) | 2/bank, in series | not published (~110–130 est.) | – | – | ~100–150 each (est.) | 200 cpi, 40 µm foil | spec/estimate |
| Section 1 pipe | 2 | 57 (2.25 in, US) | 1.5 (est.) | ~54 | ~800–1100 (est.) | 6.5 kg US (incl. resonator) | vendor/estimate |
| S1 resonator (US only) | 1 | not published | – | – | – | – | gap |
| Section 2 pipe | 2 | 60 | 1.5 (est.) | 57 | ~1750 total | 9.2–9.4 kg | measured/vendor |
| H-crossover | 1 | 60 (same tube) | – | – | at front of S2 | – | vendor |
| Intermediate silencer | 1 | ~100 (est.) | double-walled | – | ~230 (est.) | 1.8 dm³ | spec |
| Rear silencer | 1 | – | two deep-drawn half shells | – | 1150–1250 × ~200 × ~175 (est.) | 40 dm³, 24.2–26.7 kg | spec/estimate |
| Muffler inlet pipes | 2 | 60 | – | 57 | – | – | measured/estimate |
| Tailpipes | 4 | 65 | 2.5 | 60 | ~120–180 visible (est.) | replaceable, blind-riveted | measured/spec |

---

## 12. Gaps — explicitly not found

1. **OEM header collector outlet diameter** and ECE primary OD (no BMW drawing or catalogue value).
2. **Catalyst can/monolith diameter and length** (only cell density, foil gauge, monolith count and
   brand are published).
3. **Exact OEM pipe diameter of Section 1** — only vendor-level "2.25 in" and a conflicting
   "OEM is 50mm" claim; Section 2's 60 mm OD is much better supported.
4. **Rear silencer external bounding dimensions** — no source states them; volume (40 dm³) is official.
   Dimensions above are estimates consistent with that volume.
5. **Absorbent quantity/thickness** in the rear silencer (Advantex is named; no mass or packing density).
6. **Internal partition positions, perforation hole size/open area, U-bend radii** — qualitative only.
7. **Tailpipe pair centre-to-centre spacing** and tip protruding length.
8. **Stock system dB(A) at a standard measurement point** — BMW's paper shows drive-by plots
   (Fig. 9–11) but the numeric ordinates are not in the machine-readable text; only the 75 dB(A)
   design limit is.
9. **Instrumented stock drone/rpm measurements**.
10. **Total stock system weight from a single authoritative weighing** — only BMW's "< 50 kg" target
    and per-part catalogue weights that do not fully reconcile (see §1).
11. **ECE CSL differences beyond "lighter by 5–10 lb" and thinner cat piping.**

---

## 13. Sources

1. C. Eichmueller, G. Hofstetter, W. Willeke, P. Gauchel (BMW M GmbH / ArvinMeritor), *The Exhaust
   System for the New BMW M3*, MTZ 3/2001, p. 218 ff. — http://www.unofficialbmw.com/images/BMW_M3_Exhaust_System.pdf
   (mirror: https://www.scribd.com/document/147095445/BMW-M3-Exhaust-System)
2. BMW parts catalogue, E46 M3 S54 USA, Exhaust system index — http://bmwfans.info/parts-catalog/E46-Coupe/USA/M3-S54/browse/exhaust_system/
3. BMW parts catalogue, USA, Catalytic converter/front silencer (18107832909, 6.5 kg) — http://bmwfans.info/parts-catalog/E46-Coupe/USA/M3-S54/browse/exhaust_system/catalytic_converter_front_silencer/
4. BMW parts catalogue, USA, Intermediate pipe/rear muffler (18107832313, 18107831783) — http://bmwfans.info/parts-catalog/E46-Coupe/USA/M3-S54/browse/exhaust_system/intermediate_pipe_rear_muffler/
5. BMW E46 M3 torque specifications with parts list (manifold P/Ns) — http://sawashie.free.fr/M3/TorqueSpec/E46%20M3%20TORQUE%20SPECS%20LR.pdf
6. BMW parts catalogue, E46 M3 S54 Europe, Catalytic converter/front silencer (18307832488/18307836508, 12/10.8 kg) — http://bmwfans.info/parts-catalog/E46-Coupe/Europe/M3-S54/browse/exhaust_system/catalytic_converter_front_silencer
7. "E46 M3 Definitive Exhaust Guide", bimmerforums — https://www.bimmerforums.com/forum/showthread.php?2163080-E46-M3-Definitive-Exhaust-Guide
   (mirror: https://forums.m3cutters.co.uk/threads/e46-m3-definitive-exhaust-guide.108281/)
8. "E46 M Exhaust Fabrication Measurements", bimmerforums — https://www.bimmerforums.com/forum/showthread.php?1186848-E46-M-Exhaust-Fabrication-Measurements
9. MotoIQ, "E46 BMW M3 Turbo: Part 2" (stock centre section, 60 mm) — https://motoiq.com/e46-bmw-m3-turbo-part-2-splitter-diffuser-3-5-in-exhaust-and-dyno-testing/
   MotoIQ, "Project E46 M3: Part 7 — Magnaflow vs Corsa Cat-Back Exhausts" — https://motoiq.com/project-e46-m3-part-7-magnaflow-vs-corsa-cat-back-exhausts/
10. "S54 Header Design talk", NA M3 Forums (US header scan: 40 mm OD, 246 mm runner) — https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/323893-s54-header-design-talk
11. Supersprint E46 M3 programme (2 × Ø60 mm, "65mm factory-like tips") — https://www.supersprint.com/en-us/supersprint-performance-sport-exhaust-bmw-e46-m3.aspx
12. The Buildjournal, "E46 M3 Header Guide" (US cats in header, Euro/CSL no cat) — https://thebuildjournal.com/reviews/e46-m3-header-guide/
13. BimmerWorld, Supersprint Section 1 Straight Pipe (18107832909 = US front resonator; Euro has cat here) — https://www.bimmerworld.com/Exhaust/Resonators-Mid-Pipes/Supersprint-Section-1-Straight-Pipe-787512-E46-M3-Z4M.html
14. Rogue Engineering, E46 M3 X-Pipe (stock S2 = 2×60 mm + H crossover + small resonator; idle dB table) — https://www.bimmerworld.com/Exhaust/Resonators-Mid-Pipes/Rogue-Engineering-E46-M3-X-Pipe.html
    and Rogue Engineering E46 M3 Diablo page — https://www.rogueengineering.com/Rogue-Engineering-E46-M3-Diablo-CALIENTE-Exhaust-_p_399.html
15. S. Dinan, *Dinan's E46 M3 Exhaust* white paper (stock muffler 58 lb, 1.1 psi, 180°/360° turns) — https://documents.holley.com/d660-4604_white_paper.pdf
16. Status Gruppe, E46 M3 Section 2 X-Pipe (packaging 69 × 12 × 7 in) — https://www.statusgruppe.com/product/bmw-e46-m3-section-2-x-pipe/
17. NA M3 Forums thread on 2.5"/63.5 mm Supersprint systems (S2→S3 stock connection "is a smaller diameter") — https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/77072
18. 1Addicts thread containing the CSL tailpipe measurement (65 mm OD, 2.5 mm wall) — https://www.1addicts.com/forums/showthread.php?t=540146
19. bimmerforums "Exhaust Tip Size" (stock muffler tips "right around 63mm") — https://www.bimmerforums.com/forum/showthread.php?2484856-Exhaust-Tip-Size
20. X8R E46 M3 exhaust flange repair kit (4 flanges, intermediate pipe ↔ rear muffler) — https://x8r.co.uk/exhaust-flange-muffler-back-box-repair-kit-for-bmw-e46-m3.html
21. Rogue Engineering product copy quoted in search results ("Dual 63.5mm pipes (stock is just 50mm)") — https://www.rogueengineering.com/Rogue-Engineering-E46-M3-X-Pipe-Ver-2_p_89.html
22. Malian Exhausts, E46 M3 rear section (14.8 kg, 22 × 113 × 65 cm shipping) — https://malianexhausts.com/product/bmw-e46-m3-exhaust-backbox-quad-carbon-tips-98-05/
23. E46 M3 coupé dimensions (4492/1780/1372, wheelbase 2731, track 1508/1525) — https://www.auto-data.net/en/bmw-m3-coupe-e46-3.2i-24v-343hp-9872
    (and BMW Press specs sheet hosted at newsroom.bmwgroup.com)
24. m3post thread "Official noise levels for exhaust systems" (stock E46 M3 ~89 dB peak) — https://www.m3post.com/forums/showthread.php?t=283368
25. m3cutters "Exhaust Noise DB(a)" (Eisenmann Sport 94.8 dB @ 5500 rpm; standard systems passing 101 dB static) — https://forums.m3cutters.co.uk/threads/exhaust-noise-db-a.49025/
26. Cut-open stock E46 M3 muffler photograph (EuroWise), linked from [7] — http://i.imgur.com/1GP4tzq.jpg
27. NA M3 Forums, "Review: SuperSprint Twin tube (2x2.5") Section 2" (pipe-to-pipe gap 9/16 in; "factory resonator is straight-through and not a crossover design") — https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/4278-review-supersprint-twin-tube-2x-2-5-section-2?p=6024
28. NA M3 Forums, "Replacement exhaust tips for stock section 3" (70/76/83 mm aftermarket tips; stock tips riveted) — https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/241999-replacement-exhaust-tips-for-stock-section-3
29. BMW M GmbH, "The new BMW M3" press kit, exhaust section (1 mm stainless header walls, "40% less back pressure", L-shaped rear muffler/resonator, four polished outlets) — http://www.unofficialbmw.com/images/E46%20M3%20press%20release.pdf
30. Hack Engineering, Burkhart Engineering 70 mm slash-cut exhaust tips, E46 M3 ("direct swap for the original riveted tips") — https://www.hackengineering.co.uk/product/burkhart-engineering-70mm-slash-cut-exhaust-tips-e46-m3/
31. NA M3 Forums, "M3 Weight Data Thread" (owner weighings, 2020-11-16: headers 18.5 lb, section 1 14 lb, section 2 20.5 lb, muffler 53.15 lb, Dinan muffler 44.05 lb) — https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/67786-m3-weight-data-thread
32. Supersprint, "Exhaust Anatomy — step on the gas" (0.3-0.4 bar measured upstream of the primary cats, E92 M3 S65, 6000 rpm — different engine, magnitude cross-check only) — https://www.supersprint.com/public/file/485-15395-155951.pdf

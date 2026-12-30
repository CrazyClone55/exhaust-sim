# BMW E46 M3 (S54) exhaust — CAD, aftermarket specs, community measurements, internals, acoustics

Research compiled 2026-12-27 for the `exhaust-sim` geometry model. Target vehicle: E46 M3, S54B32, 2001–2006.

**Labels used on every value**
`[measured]` = someone put a caliper/scale on the actual part and reported it
`[advertised]` = published by a manufacturer (may itself be unverified)
`[estimate]` = calculated/modelled or derived, not measured on a part
`[unverified]` = stated by a forum post without stating method, or conflicting sources

**Confidence note.** No OEM engineering drawing, no OEM STEP/IGES, and no measured external envelope (L×W×H) of the stock rear silencer was found anywhere public. Stock geometry has to be rebuilt from (a) the BMW M development paper's volumetric numbers, (b) forum pipe measurements, (c) photographs. Expect the silencer can envelope to remain a fitment-driven estimate.

---

## 1. CAD / 3D models

### 1.1 What exists (paid, usable)

| Asset | Vendor | Format | Price | What it is | Label |
|---|---|---|---|---|---|
| BMW E46 M3 S54 **exhaust manifold** 3D scan (front + rear/OEM banks) | ExactForm3D | STL only | $15.00 | scan of an original OEM S54 exhaust manifold, both banks, "cleaned and aligned" | `[advertised]` |
| BMW E46 M3 S54 intake manifold 3D scan | ExactForm3D | STL | — | not exhaust, but same scan pipeline; useful for engine-bay packaging | `[advertised]` [8] |
| S54 cylinder head scan (`S54_CylinderHead_Rev3.rar`, 89 MB) | GitHub AlecMoody | STL/scan | free | port length/volume source | `[unverified]` |
| **CSL (Euro) header** bank-2 scan (`CSLHeader_Bank2_Decimated.obj`, 8.9 MB) | GitHub AlecMoody | OBJ | free | the only publicly downloadable OEM-spec header geometry found | `[unverified]` |
| Manzo headers scan (18.7 MB obj), Megan Racing headers scan (12.3 MB) | GitHub AlecMoody | OBJ | free | aftermarket comparators, not OEM | `[unverified]` |
| Kromer Kraft header scan exports | GitHub AlecMoody | rar | free | aftermarket | `[unverified]` |
| E36 chassis packaging scan (500k/1M/3M) | GitHub AlecMoody | rar | free | E36, not E46 — no E46 underbody in repo | `[unverified]` |
| Pipemax header calc outputs + `.PMW` project for stock-cam S54 | GitHub AlecMoody | txt | free | includes primary/collector targets | `[estimate]` |

Exact quotes (ExactForm3D listing [7]):
> "High-accuracy 3D scan of a real OEM BMW E46 M3 S54 exhaust manifold"
> "What's Included - 3D scan–based geometry of an original OEM Exhaust manifold Front - 3D scan–based geometry of an original OEM Exhaust manifold Rear"
> "Scan accuracy: approximately ±0.02 mm"
> "File formats: STL"
> "This is scan data, not a redesigned CAD model"

Caveat: the listing does not say US-spec (integrated 200/400-cell cat) or Euro/CSL, nor model year. Ask the vendor before relying on it for a cat-in-header model.

GitHub repo (author's own description [11]):
> "Eventually I will put everything up up in a github, including all scans and any cad files."

### 1.2 Negative results (checked, nothing found)

- **GrabCAD** — no E46 M3 exhaust, muffler, mid-pipe or S54 header model. The `e46` tag page holds chassis/interior/printable items only [16].
- **Sketchfab** — API search for `e46 m3 exhaust`, `bmw m3 e46 muffler`, `s54 exhaust`, `bmw e46 exhaust` returned zero exhaust-system models (only an S54 exhaust *camshaft*). Closest usable geometry: "BMW 3-series E46 body / chassis 3D scan" and the 14-model "BMW E46 scans and references" collection [14][15].
- **Thingiverse / Printables / MakerWorld / Creality Cloud** — E46 models are cosmetic/scale-printable bodies; no exhaust or silencer internals.
- **TurboSquid / CGTrader** — categories exist ("automobile exhaust", 166 items [18]; "Exhaust" 2,442 items [17]) but nothing E46-M3-specific; hits are generic mufflers and other cars.
- **Alibaba / AliExpress / Etsy** — no E46 M3 exhaust scan or dimensioned CAD; listings are physical stainless cat-back kits (e.g. $279 quad-tip kits) with no drawings.
- **No OEM parts-catalogue geometry** (RealOEM/ETK gives part numbers, weights, not dimensions).
- **Community CAD indexes** checked: NAM3Forum's "e46 M3 Community-designed CAD files Master List" [10] and "E46 M3 3D Data source thread" [13] — both are print-part oriented (tools, brackets, bezels); neither lists an exhaust, muffler, or header model. ExactForm3D's full 109-item catalogue [9] has no rear silencer, mid-pipe, or cat-back scan product.

### 1.3 What CAD therefore has to be built from
1. `CSLHeader_Bank2_Decimated.obj` + S54 head scan → header routing (mirror for bank 1).
2. ExactForm3D manifold STL (US-spec check needed) → header + cat can.
3. Everything from the catalyst section rearward: **no CAD exists** — must be modelled from the measurements in §3 plus the volumetric constraints in §4.

---

## 2. Aftermarket manufacturer published specs

| Claim | Value | Label | Source |
|---|---|---|---|
| Supersprint US-version headers, standard ("Sport") | "2 x Ø60mm" collectors, "Compatible with the stock front section" | `[advertised]` | [21] |
| Supersprint stepped headers | "2x63.5mm Collectors" | `[advertised]` | [22] |
| Supersprint Quad Sonic cat-back | "76mm single pipe system combines with a multiple-resonator, free-flow muffler" | `[advertised]` | [20] |
| Supersprint stepped section 1 | "Dual 2.5"" (63.5 mm) | `[advertised]` | [22] |
| Dinan muffler weight | "Weight was reduced from 58 to 43 lbs." | `[advertised]` (their own scale) | [19] |
| Dinan backpressure | "reducing backpressure by 82% at only .2 PSI" | `[advertised]` | [19] |
| Stock muffler backpressure (Dinan's tap) | "1.1 PSI at peak power (333 hp @ 7900 rpm)" | `[measured]` (Dinan) | [19] |
| Dinan tip layout | "utilizes the two outlets on the right side of the muffler only" (2 into 4 tips) | `[advertised]` | [19] |
| Rogue Diablo | "Only 30 lbs., 26 lbs. lighter than the factory muffler! (factory is 56 lbs.)", "57mm tubing", "80mm, Double wall, slash-cut, staggered tips" | `[advertised]` | [23] |
| Rogue Diablo CALIENTE | "Weighs only 28 lbs.", "muffler body, 21.25" wide (0.75" shorter than standard Diablo)" → standard Diablo body 22.0" wide, "Tubing increased to 63.5mm (2.5"" ) | `[advertised]` | [24] |
| Eisenmann Sport muffler | "83mm Tips" | `[advertised]` | [30] |
| OEM cat cell density | 200-cell (Buildjournal) vs "400-CPI E46 M3 OEM catalyst" (Supersprint) | `[unverified]` — **conflict** | [28][29] |

Not found / not published: Eisenmann, Remus, Milltek, Borla, Active Autowerke, MagnaFlow do **not** publish muffler can L×W×H, internal volume, wall thickness, chamber count, or scanned geometry in their consumer listings. Only weight, tip size, tubing diameter, and dB claims appear. Dead end for external envelope dimensions.

---

## 3. Forum / community caliper measurements

### 3.1 Pipe diameters and flanges (section 2 / mid section)

> "My rough measurements have the piping at 60mm OD and the BCD at 80mm. I guess that puts the factory piping at 2 3/8"."

> "The tri-bolt flange is where I'm going to try and join. I'm thinking the pipe is 60mm OD and the bolt hole circle is 80mm, but I need to remove the flange for proper measurement."

- Section 2 pipe OD ≈ **60 mm** (`[measured]`, rough, author says flange still fitted), three-bolt flange, **80 mm bolt-circle diameter** (`[measured]`, rough) — [3]
- Confirms the flange sits "just after the resonator (rear resonator section 2)" — i.e. the 60 mm/80 mm BCD joint is at the **section-2→section-3 interface**, not at the front of section 2. `[measured]` [3]
- Stock diameter "2.25"" (57.15 mm) quoted repeatedly as stock cat-back/header outlet size `[unverified]` — [2][4] (in [4] an owner reports the cat-back he fitted "was 2.25" stock ... expanded to 2.5" going into" the muffler)
- Aftermarket convention matching OEM: 60 mm OD (Supersprint "2 x Ø60mm", Rogue "57mm tubing" = 57 mm OD/2.25") — `[advertised]` [21][23]

### 3.2 Tips

> "The tips on my M3 stock muffler are right around 63mm outer d..."

- Stock tip **OD ≈ 63 mm** `[measured]` (caliper, poster reports E46 M3) — [5]
- Aftermarket tips for reference: 80 mm (Rogue, double-wall)`[advertised]` [23], 83 mm (Eisenmann)`[advertised]` [30]

### 3.3 Component weights (scale, not bathroom-floor)

| Part | Weight | Label |
|---|---|---|
| Headers (US, with cats) | 18.5 lb / 8.39 kg | `[measured]` [6] |
| Section 1 | 14.0 lb / 6.35 kg | `[measured]` [6] |
| Section 2 | 20.5 lb / 9.30 kg | `[measured]` [6] |
| Muffler (section 3) | 53.15 lb / 24.1 kg | `[measured]` [6] |
| Muffler (section 3) | 56 lb | `[measured]`/`[unverified]` [2][23] |
| Muffler, RealOEM catalogue | "24kg, 53lbs" | `[advertised]` [6] |
| Whole system incl. manifold | "under 50 kg" | `[advertised]` (BMW dev paper) [1] |
| Aftermarket comparators | SS V1 15.5 lb; SS S1 w/ race cats 18 lb; SS oversized resonated S2 23.5 lb; Dinan muffler 44.05 lb; Megan headers 14.4 lb | `[measured]` [6] |

Note the 56 lb vs 53.15 lb vs 24 kg spread (53–56 lb / 24–25.4 kg) — treat stock muffler mass as 24 kg nominal, and remember mass matters for the sim only via wall thickness/alloy choices, which are unpublished.

### 3.4 Section breakdown (for pipe routing/layout)

> "There is a factory H-Pipe crossover in the beginning of this section, and a tiny straight through resonator halfway down on this section."
> "The stock muffler weighs 56lbs ... The muffler is not valved internally and is a very good flowing muffler. It features perforated tubes and one crossover chamber."

- Section 2 = two parallel pipes, **H-pipe crossover at the front end of section 2**, one small straight-through resonator roughly mid-section `[unverified]` (no printed dimension) — [2]
- US cars: one resonator in section 1; Euro cars: 200-cell cats in section 1, EGT bungs `[unverified]` — [2][25]
- Section 1 = "a pair of parallel S-pipes" `[unverified]` — [2]
- **No measured H-pipe location (mm from flange) and no measured H-pipe crossover diameter** was found in any thread. `[gap]`

### 3.5 Header primaries / collector

- No owner caliper measurement of OEM S54 primary OD or collector outlet OD found in Bimmerforums, M3Forum, E46Fanatics, NAM3Forum, r/BMWM3. `[gap]`
- What exists is modelled, not measured: Pipemax output for a stock-cam S54 suggesting 2-step primaries 1st 40.556 mm / 2nd 43.731 mm, total primary length 555–646 mm, collector 64.2–70.5 mm dia and 499 mm best length, H-pipe location 499 mm or 250 mm "measured from Primary Tube ends inside the Collector" `[estimate]` — [11]
- Aftermarket primaries for comparison: aFe "1.625" 16-gauge" `[advertised]` [28]; 5150 1.75" `[advertised]`.
- The author explicitly requests OEM numbers: "Important measurements are: Runner lengths measured as well as is reasonable Primary ID and (and OD too for completeness). Collector/secondary ID dimensions" — i.e. even the community's own S54 header thread did not have OEM figures [11].

### 3.6 Catalyst can

- US: cat is **inside the header** (twin 200/400 cpsi monoliths, 1 EGT + 2 pre + 2 post O2 bungs per side) `[unverified]` [2][28]
- Euro: cats in section 1 §3.4
- No measured monolith diameter, length, or can diameter anywhere. `[gap]`

---

## 4. Stock rear silencer internals

This is the best-documented part of the system.

**BMW's own development paper (ArvinMeritor/Saint-Gobain-authored, published via unofficialbmw) [1]:**
- "The M3's rear silencer was therefore mainly designed as an **absorption silencer**"
- "the facto "X" should not be less than **12 times the swept volume**" (S54 = 3.246 L → ≥ 38.95 L)
- "a large-volume rear silencer (**40 dm³**) be located across and behind the differential at the rear of the car" → **measured/advertised internal volume 40 L** `[advertised]` (OEM figure, consistent with the 12× rule) [1]
- "Although the volume of the silencer has been increased by over 50 percent compared with the previous model (E36 M3)" `[advertised]` [1]
- plus a reflection chamber used as a resonator: "With the aid of the reflection chamber, it was possible in particular to optimize the outlet noise level" `[advertised]` [1]
- "The motor-sport type of exhaust sound that is a feature of the new BMW M3 was obtained at the intermediate silencer" `[advertised]` [1]
- backpressure "300 mbar at 8000 rpm" `[advertised]` [1] (cf. Dinan's 1.1 psi ≈ 76 mbar `[measured]` [19])
- external noise development target: "Compliance with an external noise limit of **75 dB(A)**", measured "Tailpipe right of 50cm/45 degrees" `[advertised]` [1]
- two rubber mounts mid-system, three at the rear silencer; tailpipes have a crumple zone and are individually replaceable `[advertised]` [1]

**Layout / chamber count from the community:**
- "It features **perforated tubes and one crossover chamber**" and "is **not valved** internally" `[unverified]` [2]
- Rogue Engineering shows the stock chamber and describes it: "The image above shows a stock exhaust, and the highlighted "chamber" which exhaust gases flow. After these gases collect in the chamber, they exit through the exhaust tips. This **chambered collection area** allow for backpressure to build" `[unverified]` (photo: `e46m3_stockexhaust.jpg` / `stockchamber.jpg`) [23]
- Dinan: "requiring exhaust gasses to make **180 and 360 degree turns** within the stock muffler's internal chamber results in a large increase in back-pressure" → so gas path is at least one U-turn plus a loop inside the can `[unverified]` (Dinan marketing, pressure-tap backed) [19]
- Cut-open photos/videos exist (e.g. "E46 M3 Exhaust Baffle Mod" videos, `stockchamber.jpg`), but **no published photo set with dimensions, and no published chamber volumes/partitions**.

**Synthesis for the sim** (all `[estimate]`): four tailpipes fed from one trailing chamber; twin 60 mm inlets; absorption packing (glass-fibre) around perforated tubes; at least one 180°/360° turnaround; ~40 L total internal volume; 1 mm-class stainless shell (sheet thickness not published).

---

## 5. Acoustic data

### 5.1 Published / regulatory
- External noise limit for the E46 M3 programme: **75 dB(A)** drive-by (ECE/Lex F style), microphone "Tailpipe right of 50cm/45 degrees" `[advertised]` [1]
- Backpressure: 300 mbar @ 8000 rpm `[advertised]` [1]; 1.1 psi at 333 hp/7900 rpm `[measured]` [19]
- No SAE J1169, ECE R51, or EPA pass-by **measured** figure for a stock US E46 M3 was found. `[gap]`

### 5.2 Measured dB values (static/track-side, method varies — not comparable across rows)

| Config | Reading | Label |
|---|---|---|
| 100% stock (cats, S1, S2, OEM muffler) | "Idle shows 92dB" | `[measured]`, method unstated (likely tailpipe at idle) [24] |
| Stock + Re Diablo | "Idle shows 94dB" | `[measured]` [24] |
| Stock + Diablo CALIENTE | "Idle shows 99-100dB" | `[measured]` [24] |
| Eisenmann Sport backbox, stock centre/cats | "94.8db(A) at 5500rpm measured at Bedford Autodrome" | `[measured]` [26] |
| Stock manifolds, SS 100-cell cats, SS centre, SS road backbox | "86 db static" (Snetterton) | `[measured]` [26] |
| SS non-res centre pipes, rest stock | "84db @ Combe" | `[measured]` [26] |
| Eisenmann Race + mid pipe | "+3db" vs backbox alone | `[advertised]` [26] |

### 5.3 Drone
- Milltek cat-back owner: "It's. **2.4-2.7k rpm** drone." `[measured]` (owner-reported, seat/ear) [27]
- Cause of rasp traced by owners to the OEM centre section: "Its the OEM centre section that gives it the rasp" `[unverified]` [27]; BMW's paper confirms the intermediate silencer sets the motorsport sound [1]
- **No measured Hz/order analysis** (e.g. "drone at 90 Hz / 3rd order at 2.5k rpm") was found for stock or aftermarket. `[gap]` — for reference 2.4–2.7k rpm on a 6-cyl 4-stroke at 3rd order = 60–67 Hz, 2nd order = 40–45 Hz `[estimate]`.

---

## 6. Consolidated geometry ledger (what the model can be built on today)

| Feature | Value | Label | Ref |
|---|---|---|---|
| Section 2 / mid pipe OD | 60 mm (2.36") | `[measured]` rough | [3] |
| Tri-bolt flange BCD at S2/S3 joint | 80 mm | `[measured]` rough | [3] |
| Flange bolt count | 3 | `[measured]` | [3] |
| Stock tip OD | ≈63 mm | `[measured]` | [5] |
| Post-cat system nominal ID | 2.25" (57 mm) | `[unverified]` | [2][23] |
| Rear silencer internal volume | 40 dm³ | `[advertised]` | [1] |
| Rear silencer shell layout | absorption + reflection/resonator chamber, 4 tailpipes from one chamber, ≥180°+360° turns | `[unverified]` | [1][2][19][23] |
| Rear silencer mass | 24 kg nominal (53.15–56 lb) | `[measured]` | [6][2] |
| Header (US) mass | 8.39 kg | `[measured]` | [6] |
| Section 1 / Section 2 mass | 6.35 / 9.30 kg | `[measured]` | [6] |
| H-pipe position | front of section 2 ("beginning of this section") | `[unverified]` | [2] |
| Mid resonator | one small straight-through, mid section 2 | `[unverified]` | [2] |
| Header primary OD/ID, collector OD | **no OEM figure found**; Pipemax suggests 40.6/43.7 mm stepped, collector ~64–70 mm | `[estimate]` | [11] |
| Cat monolith/can dims | **no figure found** | — | — |
| Rear silencer external L×W×H | **no figure found** | — | — |

---

## 7. Gaps and how to close them (ranked)

1. **Rear silencer envelope (L×W×H) and chamber layout** — nothing public. Highest-value fix: buy a used OEM muffler (~$100–200), cut it open, measure and photograph with a scale; or 3D-scan one (a full underbody scan would also yield H-pipe location, pipe centreline heights, and bumper exit geometry).
2. **Header primary/collector OD** — free win: `CSLHeader_Bank2_Decimated.obj` [12] already contains it; scale it against the S54 head scan and read the tube diameters off the mesh. Fills a gap that the S54 header-design community itself listed as missing [11].
3. **OEM tube wall thickness and alloy** — unpublished. Assume 1.0–1.5 mm austenitic stainless `[estimate]`; BMW paper only confirms "high-temperature resistant austenitic stainless steel" for all metal parts except monoliths [1].
4. **Cat can/monolith dimensions** — needs a US-spec header (ExactForm3D scan at $15 covers the manifold+cat can if it is US spec; confirm with vendor [7]).
5. **Acoustic baseline** — no calibrated drive-by/idle/WOT measurement with method. `[1]`'s 75 dB(A) is a limit, not a measurement. Would need a phone-SPL or properly logged recording; the 92 dB stock idle figure [24] is the only stock datum and its method is unknown.
6. **Drone frequency** — only rpm (2.4–2.7k) reported; convert to Hz per order, or measure with a mic + FFT if a real car is available.

---

## Sources

1. https://unofficialbmw.com/images/BMW_M3_Exhaust_System.pdf — "The Exhaust System for the New BMW M3" (BMW M development paper; mirror of the ArvinMeritor/Saint-Gobain white paper)
2. https://www.bimmerforums.com/forum/showthread.php?2163080-E46-M3-Definitive-Exhaust-Guide
3. https://www.bimmerforums.com/forum/showthread.php?1186848-E46-M-Exhaust-Fabrication-Measurements
4. https://www.bimmerforums.com/forum/showthread.php?398222-Diameter-of-M3-exhaust-piping-from-cat-to-muffler
5. https://www.bimmerforums.com/forum/showthread.php?2484856-Exhaust-Tip-Size
6. https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/67786-m3-weight-data-thread
7. https://exactform3d.com/products/bmw-e46-m3-s54-exhaust-manifold-3d-scan-stl
8. https://exactform3d.com/collections/intake-exhaust-manifolds
9. https://exactform3d.com/collections/all?page=2
10. https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/271707-e46-m3-community-designed-cad-files-master-list
11. https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/323893-s54-header-design-talk
12. https://github.com/AlecMoody/AlecMoody_BMW
13. https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/78218-e46-m3-3d-data-source-thread
14. https://sketchfab.com/OsamaMaddani/collections/bmw-e46-scans-and-references-fceb3e675adf4b62aa18d650bc55de87
15. https://sketchfab.com/3d-models/bmw-3-series-e46-body-chassis-3d-scan-11cb6c0433254eb58398cc0732ab0185
16. https://grabcad.com/library/tag/e46
17. https://www.cgtrader.com/3d-models/exhaust
18. https://www.turbosquid.com/3d-model/automobile-exhaust
19. https://documents.holley.com/d660-4604_white_paper.pdf — Dinan "Dinan's E46 M3 Exhaust" white paper
20. https://www.supersprint.com/en-us/supersprint-performance-sport-exhaust-bmw-e46-m3.aspx
21. https://www.supersprint.com/en-ww/bmw-e46-m3/supersprint-performance-sport-exhaust-bmw-e46-m3-v1/manifoldbrreplaces-oem-catalytic-converter.aspx
22. https://ind-distribution.com/products/supersprint-bmw-e46-m3-stepped-front-pipe-for-63-5mm-headers
23. https://www.rogueengineering.com/Rogue-Engineering-E46-M3-Diablo-Exhaust_p_84.html
24. https://www.rogueengineering.com/Rogue-Engineering-E46-M3-Diablo-CALIENTE-Exhaust-_p_399.html
25. https://forums.m3cutters.co.uk/threads/e46-m3-definitive-exhaust-guide.108281/
26. https://forums.m3cutters.co.uk/threads/exhaust-noise-db-a.49025/
27. https://www.pistonheads.com/gassing/topic.asp?h=0&f=181&t=960340&i=20
28. https://thebuildjournal.com/reviews/e46-m3-header-guide/
29. https://www.supersprint.com/public/file/485-15395-155951.pdf — "Exhaust Anatomy: Part 2", 400-CPI OEM catalyst photo
30. https://www.bimmerworld.com/Exhaust/BMW-Eisenmann-Exhaust/Eisenmann-Sport-Exhaust-83mm-Tips-E46-M3.html

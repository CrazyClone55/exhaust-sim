# E46 M3 stock exhaust — back-pressure, tip/silencer hardware and cam profile: second web pass (2026-12-30)

Scope: the rows that `docs/provenance.md` still tags **assumed** or **measured (single vendor
point)**, in the priority order set for this pass:

1. stock S54 exhaust back-pressure vs rpm/flow,
2. stock tip / tailpipe dimensions incl. the four-tip spacing,
3. stock rear silencer shell dimensions and internal layout,
4. stock centre resonator shell diameter / length,
5. stock exhaust cam lift-vs-angle,
6. header primary OD/wall and collector outlet OD.

Method: `web_search` + `web_extract` + `curl` + `pymupdf` on 2026-12-30. Every number below was
read in the fetched document, not in a search snippet, unless the row says "snippet only".
Access date for every URL is 2026-12-30. This note registers six new exhaust sources
(`[stk 27]`–`[stk 32]`) and one engine mirror (`[eng 25]`); `research/e46m3_geometry_update.md`
(2026-12-28) had cited two of them as its own local items #6 and #9 without registering them
in `research/e46m3_exhaust_stock.md`.

**Headline.** Two primary-source numbers that the corpus did not have: BMW's own system
back-pressure figure (**300 mbar at 8000 rpm**, MTZ [stk 1]) and the swept-volume sizing rule
for the rear silencer (**40 dm³ ≥ 12 × 3.246 dm³**). Both were already in the MTZ text on disk
but had never been extracted. The 300 mbar figure conflicts 4× with the preset's Dinan-based
0.076 bar and moves the model by ~1.1–1.6 dB SPL (§3). Nothing was adopted: no preset value,
no code. Tip pitch, silencer bounding box and the stock cam curve are confirmed **absent** from
the public corpus after a third search pass.

---

## 1. Sources fetched (new registrations)

| Ref | URL | What it is | Date | What it gave |
|---|---|---|---|---|
| [stk 1] (re-read) | http://www.unofficialbmw.com/images/BMW_M3_Exhaust_System.pdf | BMW M GmbH / ArvinMeritor, MTZ 3/2001 | pub. 2001 | "pressure loss has been kept down to 300 mbar at 8000 rpm … 40 percent better than … E36 M3"; "A wall thickness of only 1 mm is sufficient for the exhaust manifold"; "The intermediate silencer has a volume of 1.8 dm3. The one-piece outer casing is double-walled."; "the factor 'X' should not be less than 12 times the swept volume"; "large-volume rear silencer (40 dm3)"; "one chamber of the rear silencer acts as a resonator. The twin exhaust flows are divided to obtain the four tailpipes in this chamber"; "Only glass (Advantex) is used as an absorption material"; "the tailpipes can be easily replaced individually"; §8.1 "all pipes and silencers are single-walled except the intermediate silencer" |
| [stk 27] | https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/4278-review-supersprint-twin-tube-2x-2-5-section-2?p=6024 | NA M3 Forums, review of Supersprint twin-tube (2×2.5") section 2 | thread, read 2026-12-30 | pipe spacing "about 9/16\" between the two" (aftermarket part); "that factory resonator is straight-through and not a crossover design" |
| [stk 28] | https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/241999-replacement-exhaust-tips-for-stock-section-3 | NA M3 Forums, replacement tips for stock section 3 | thread | "70mm is too small though - 76mm minimum for e46 imo, 83mm maximum"; no stock tip dimension or pitch |
| [stk 29] | http://www.unofficialbmw.com/images/E46%20M3%20press%20release.pdf | BMW M GmbH "The new BMW M3" press kit, exhaust section (mirror) | pub. 2000/2001 | "stainless-steel walls only 1 mm thick"; "true dual system through a large, L-shaped muffler/resonator at the rear, which occupies half the under-trunk space"; "four polished outlets"; "imposes fully 40% less back pressure … than that of its European-version predecessor"; "two elaborately snaking stainless-steel headers"; U.S. header carries the cat; "four Lambda (oxygen) sensors" |
| [stk 30] | https://www.hackengineering.co.uk/product/burkhart-engineering-70mm-slash-cut-exhaust-tips-e46-m3/ | Hack Engineering shop, Burkhart Engineering 70 mm slash-cut tips (E46 M3) | product page | "Direct swap for the original riveted tips" — the stock tips are **riveted onto** the muffler outlets and a 70 mm tip is sold as the stock-diameter replacement |
| [stk 31] | https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/67786-m3-weight-data-thread | NA M3 Forums "M3 Weight Data Thread" | post 2020-11-16, ed. 2022-06-19 | "Headers (US): 18.5 lbs / Section 1: 14 lbs / Section 2: 20.5 lbs / Muffler: 53.15 lbs / Dinan Muffler: 44.05 lbs" (owner weighings) |
| [stk 32] | https://www.supersprint.com/public/file/485-15395-155951.pdf | Supersprint "Exhaust Anatomy — step on the gas" | 2020s | measured back-pressure 0.3–0.4 bar upstream of the primary cats on an **E92 M3 (S65)** at 6000 rpm (different engine; magnitude cross-check only) |
| [eng 25] | https://www.billswebspace.com/MS54B32TrainingModule.pdf | BMW NA "M Engines — S54B32" training module, alternate host | mirror | same text as [eng 1]; re-read for the valve-train rows quoted in `research/e46m3_geometry_update.md` §1 |

Blocked / empty again (do not retry blindly): reddit `r/E46M3` section-1/2 thread (no
content); burkhart-engineering.com product page (JS/empty); bmwfans.info parts catalogue
(HTTP 429 today from this host); bimmerforums thread pages via curl (HTTP 403 — the site is
only readable through the extractor); realoem.com (extractor timeout, previous pass);
catcams CAMSETUP_id=1530 (HTTP 422, previous pass).

---

## 2. Value table

Confidence key: **primary** = OEM document (BMW M publication, parts catalogue); **measured** =
an owner's caliper/scale/pressure-tap figure with method stated; **inferred** = derived here
from tagged inputs.

### 2.1 Back-pressure (priority 1)

| # | Value | Unit | What it is | Source | Confidence | Conflict with preset |
|---|---|---|---|---|---|---|
| 1 | **300** (0.300 bar, 4.35 psi) at 8000 rpm | mbar | Total pressure loss of the stock exhaust system at rated power, "standard operating conditions" | [stk 1], §5 "Exhaust Back-pressure" | primary | **Yes, 4.0×** the preset `p_back_bar = 0.076` (Dinan). Measurement location is not stated (BMW's `Druckverlust` is a flow loss, almost certainly manifold/collector side) |
| 2 | "40 percent better than on the previous model (E36 M3)" | – | The 300 mbar relative to the E36 M3 system (~500 mbar implied) | [stk 1]; "40% less back pressure … than that of its European-version predecessor" [stk 29] | primary (two BMW documents agree) | none |
| 3 | 1.1 psi (76 mbar, 7.6 kPa) at 333 hp / 7900 rpm | psi | Dinan "pressure-tap" measurement of the stock system | [stk 15] | measured (vendor, tap position not stated) | this is the preset value; conflicts with row 1 |
| 4 | "at lower engine speeds … back pressure is so insignificant that it can't even be measured" | – | Dinan's statement about stock systems at low rpm | [stk 15] | vendor claim, no numbers | supports the preset's `p_back` scaling with load (`source.py` `p_port = P_ATM + p_back·1e5·load`), i.e. ≈0 at idle/part load |
| 5 | no curve | – | Back-pressure vs rpm or vs flow: **no source found** (third pass) | – | – | the preset has one point, no curve |
| 6 | 0.3–0.4 bar upstream of the primary cats, 6000 rpm | bar | E92 M3 (S65) measured, not S54 | [stk 32] | measured, different engine | magnitude cross-check: BMW's 300 mbar sits in the same range, which makes row 1, not row 3, the plausible whole-system figure; a rear-silencer-only tap would read ~76 mbar |

Reading: the two figures are not necessarily in conflict if they were taken at different
points — 1.1 psi is a *system* number in Dinan's text ("pressure-tap measurements … at peak
power") but 76 mbar is only 25 % of BMW's 300 mbar, and Supersprint's S65 data (0.3–0.4 bar
upstream of the cats) is the same order as BMW's figure. Until a tap location is published the
preset keeps the Dinan number and `docs/provenance.md` records both.

### 2.2 Tip / tailpipe dimensions and four-tip spacing (priority 2)

| # | Value | Unit | What it is | Source | Confidence | Conflict with preset |
|---|---|---|---|---|---|---|
| 7 | 63 | mm | Stock tip OD, **E36** M3, owner caliper ("right around 63mm outer diameter") | [stk 19] | measured, wrong car | none (brackets) |
| 8 | 65 OD, 2.5 wall | mm | CSL tailpipe measured by owner | [stk 18] | measured | `tailpipe.d = 60` → 60 + 2×2.5 = 65 OD, consistent |
| 9 | 70 | mm | Smallest aftermarket tip sold as a direct swap for the stock riveted tips | [stk 30] | vendor | implies stock tip OD ≤ 70 mm; consistent with 63–65 |
| 10 | "two pairs of cylindrical, chrome-plated exhaust tailpipes in two cutouts of the bumper trim"; "crumple zone of suitable length inside the tailpipes"; "can be easily replaced individually" | – | Tip construction, fitment and the 15 km/h impact behaviour | [stk 1] §4.2.4 | primary | confirms `n_per_side = 2`; no lengths or Ø |
| 11 | tips are **riveted** to the outlets (slip-on replacement, rivet or weld) | – | Attachment method | [stk 30], forum [stk 28] | vendor / forum | none |
| 12 | no value | – | **Tip sheet thickness**: no source found | – | – | `muffler.wall` is already "assumed (unused)" |
| 13 | no value | – | **Tip pair centre-to-centre pitch (horizontal), tip vertical spacing, cutout size**: no source found (third pass) | – | – | `y_pitch = 0.14 m`, `z_tip = 0.35 m`, `y_tip = 0.68 m` stay assumed |
| 14 | no value | – | **Tailpipe length** (protrusion or stub inside the can): no source found | – | – | `tailpipe.L = 160` stays estimate |

### 2.3 Rear silencer shell and internals (priority 3)

| # | Value | Unit | What it is | Source | Confidence | Conflict with preset |
|---|---|---|---|---|---|---|
| 15 | **40** | dm³ | Rear silencer volume; installed "across and behind the differential", enabled by an M3-specific floor-pan modification | [stk 1] §4.2.3 | primary | already the basis of `muffler.L/width/height` |
| 16 | **X ≥ 12 × swept volume** → 12 × 3.246 = 38.95 dm³ | dm³ | BMW's sizing rule for silencing without loss of performance; the 40 dm³ can is the smallest that satisfies it | [stk 1] §4.2.3 | primary (rule) / inferred (38.95) | **supports** 40 dm³ and rules out a much smaller can |
| 17 | 1 mm | mm | Header ("exhaust manifold") wall thickness, hydro-formed stainless | [stk 1] §4.2.1; "stainless-steel walls only 1 mm thick" [stk 29] | primary | **conflict** with the measured US header 40 OD / 37 ID = 1.5 mm wall [stk 10]: ECE hydro-formed header 1 mm vs US cat-in-header part thicker. `header.primary_d = 37` keeps the US measurement |
| 18 | "two deep-drawn sheet-metal half-shells … welded together after the internal components have been installed"; swage-lines; **Advantex** glass; "one chamber of the rear silencer acts as a resonator. The twin exhaust flows are divided to obtain the four tailpipes in this chamber" | – | Internal layout as stated by BMW M | [stk 1] §4.2.3 | primary | **refines** the "one crossover chamber" wording [stk 7]: BMW describes a *resonator* chamber that *divides* two flows into four tailpipes. No source describes the two flows **mixing** (an X crossover) inside the can — see §4 |
| 19 | "mainly … an absorption silencer"; reflection + absorption sections; all pipes and silencers **single-walled except the intermediate silencer** | – | Acoustic type | [stk 1] §4.2.3, §8.1 | primary | `muffler.wall = 1.0` is consistent with "single-walled" but the sheet gauge itself is still unpublished |
| 20 | "all pipes from manifold to rear silencer are hydro-formed" | – | Manufacturing (limits wall thickness choices) | [stk 1] §9; [stk 29] | primary | none |
| 21 | no value | mm | **Shell bounding box (L × W × H)**: no source found; no Klarius/Ernst/IMASAF/Bosal catalogue entry for 18107831783/18107832313 surfaced with dimensions | – | – | `1200 × 200 × 175` envelope is 42.0 dm³ gross; 40 dm³ inside a 1 mm wall + rounded ends ⇒ the box is volume-consistent to ~5 % |

### 2.4 Centre resonator (priority 4)

| # | Value | Unit | What it is | Source | Confidence | Conflict with preset |
|---|---|---|---|---|---|---|
| 22 | **1.8** | dm³ | Volume of the intermediate silencer | [stk 1] §4.2.2 | primary | `resonator.L = 230`, `body_d = 100` give 1.81 dm³ |
| 23 | double-walled, one-piece outer casing; no absorption wool ("gives the motor-sport sound"); pipes IH-moulded in the rear-axle area | – | Construction and acoustic role | [stk 1] §4.2.2, §8.1 | primary | the preset's `loss_a = 4.0` assumes a *packed* straight-through resonator; BMW says the intermediate silencer has **no** absorption material → the damping should be reflective/geometric, not absorptive. Not changed here |
| 24 | 1.8 dm³ at L = 230 ⇒ Ø ≈ 100 mm (Ø 57 would need L ≈ 705 mm) | mm | Arithmetic from row 22 | inferred | inferred | confirms `body_d = 100`; a 57 mm body at 230 mm (an older note value) is inconsistent with the published volume |
| 25 | no value | mm | Shell Ø or length directly measured: no source found | – | – | both remain estimates |

### 2.5 Cam lift-vs-angle (priority 5)

| # | Value | Unit | What it is | Source | Confidence | Conflict with preset |
|---|---|---|---|---|---|---|
| 26 | no curve | – | **Stock S54 exhaust cam lift-vs-angle**: no source found in a third pass (BMW docs; CatCams/Schrick; forum "cam doctor" threads; German MTZ engine-paper searches) | – | – | `flank_v = 0.22`, `lift_power = 1.5`, `dur_seat = 263` all stay assumed |
| 27 | 260°@0.1 mm / 222°@1.0 mm, 11.5 mm lift | deg, mm | Closest published S54 lobe to stock (CatCams 1301809) | CatCams datasheet, quoted in `e46m3_geometry_update.md` §3 (its item #3); CatCams is aftermarket, not stock | supplier spec | mean flank (11.5−1.0)/(222/2) = 0.095 mm/deg; preset 0.22 is ~2.3× that |
| 28 | 12.0 mm lift both cams, "duration and lift … the same on both camshafts", exhaust clearance 0.28–0.33 mm | mm | Stock valve train as BMW states it | [eng 25] (= [eng 1]) | primary | matches `ev.lift_mm`; the lash means BMW's 260° is not a zero-lash seat duration |
| 29 | 46° (exhaust) / 60° (intake) VANOS adjustment span | deg | Press-kit statement of the VANOS range | [stk 29] | primary | 46° vs 128−83 = 45° in the training module: 1° rounding difference, no action |

### 2.6 Header primary / collector (priority 6)

| # | Value | Unit | What it is | Source | Confidence | Conflict with preset |
|---|---|---|---|---|---|---|
| 30 | 40 OD / 37 ID / 246 mm runner, 3-into-1 | mm | US header measured by owner | [stk 10] | measured | `header.primary_d = 37`, `primary_L = 316` |
| 31 | 1 mm wall, single-piece hydro-formed, 3 cylinders per header, U.S. version carries the cat in the header | – | Header construction | [stk 29][stk 1] | primary | wall conflict as row 17 |
| 32 | no value | mm | **Collector outlet OD / ID, collector length**: no source found | – | – | `collector_d = 56`, `collector_L = 120` stay assumed |

### 2.7 Part numbers and weights (side results)

| # | Value | Unit | What it is | Source | Confidence | Comment |
|---|---|---|---|---|---|---|
| 33 | 18107831783 rear muffler; 18107832313 intermediate pipe (section 2); 18107832909 section 1 (US); 18307832488 / 18307836508 Euro front section with cats | – | Real parts numbers | [stk 4][stk 3][stk 5] | primary (catalogue) | the numbers quoted in the task and in earlier notes — **18107831727 / 18107831728** (silencer) and **18107831713 / 18107831714** (resonator) — do not resolve in any catalogue; three searches returned only SEC filings and unrelated hits, so they appear to be wrong guesses. The rear silencer is one part, 18107831783, not two half-shell numbers |
| 34 | 18.5 / 14 / 20.5 / 53.15 lb = 8.4 / 6.35 / 9.3 / 24.1 kg (Dinan can 44.05 lb = 20.0 kg) | lb, kg | Owner weighings per section | [stk 31] | measured | muffler 24.1 kg agrees with 25.4 kg [stk 7] and with the 40 dm³ / < 50 kg system target [stk 1]; not a model parameter |

---

## 3. Model sensitivity: what the 300 mbar figure would do

Run in the working copy with only `engine.p_back_bar` changed in a scratch preset
(`scratch/e46m3_stock_pback300.json`); no repository preset or code touched.
`python3 -m exhaustsim analyze --rpm R --load L`, 2026-12-30.

| rpm / load | preset, 0.076 bar: SPL / dBA (order 3, order 6) | BMW 0.300 bar: SPL / dBA (order 3, order 6) | Δ |
|---|---|---|---|
| 8000 / 1.0 | 103.7 / 97.4 (102.8, 104.5) | 102.1 / 96.6 (98.2, 104.1) | −1.6 / −0.8 |
| 6000 / 1.0 | 107.0 / 98.3 (105.9, 107.8) | 105.6 / 97.6 (102.5, 107.3) | −1.4 / −0.7 |
| 6000 / 0.5 | 103.8 / 96.7 (—, 106.7) | 102.6 / 95.6 (87.0, 105.5) | −1.2 / −1.1 |
| 4500 / 0.5 | 98.4 / 90.0 (—, 98.7) | 97.1 / 89.3 (—, 97.4) | −1.3 / −0.7 |

So the back-pressure disagreement is a **−1.1 to −1.6 dB SPL** term in the ±6 dB absolute-level
budget, concentrated in the half-order content (order 3 loses 3.4 dB at 6000 rpm while order 6
loses 0.5 dB). It is much smaller than the 4× ratio of the two figures suggests, because
`p_back` enters as a mean port-pressure offset (`p_port = P_ATM + p_back·1e5·load`) and the
pulse height scales sub-linearly with it. Not adopted: the preset's value is a measurement too,
and which tap point it represents is unresolved. `docs/validation.md`'s absolute-level budget
should list this as a ±1.5 dB systematic.

---

## 4. Before / after gap list

| Gap (as of 2026-12-28) | Before | After this pass | Status |
|---|---|---|---|
| Stock back-pressure vs rpm/flow | one vendor point (1.1 psi, Dinan) | one vendor point **plus** BMW's own 300 mbar @ 8000 rpm [stk 1]; no curve; low-rpm ≈ 0 stated qualitatively [stk 15] | **partly closed**: magnitude and conflict documented, curve still open |
| Rear silencer shell L × W × H | 40 dm³ + estimate | unchanged (40 dm³ + 12× V_swept rule), no bounding box | open |
| Rear silencer internals | "perforated tubes and one crossover chamber" | BMW: absorption can, two welded half-shells, Advantex, **one resonator chamber that divides the two flows into the four tailpipes**; no source for flows *mixing* | **partly closed** (layout refined, "crossover" unsupported) |
| Centre resonator shell Ø × L | 1.8 dm³ + estimate | 1.8 dm³ (primary) ⇒ Ø100 × 230 consistent; **no absorption wool**; double-walled casing | **partly closed** (volume primary, dims inferred) |
| Tip OD | 63 mm (E36) / 65 mm (CSL) | same, plus 70 mm direct-replacement vendor tip and "riveted" attachment; no E46 stock tip OD from BMW | open (bracket 63–70 mm) |
| Tip pitch / height / lateral position, cutout size | none | none | open |
| Tailpipe length | none | none | open |
| Four-tip spacing | none | none | open |
| Stock exhaust cam lift-vs-angle | none | none (third pass); bound: 0.095 mm/deg mean flank from CatCams 1301809 | open |
| Header primary OD/wall | 40/37 mm measured (1.5 mm wall) | + 1 mm wall for the hydro-formed ECE header [stk 1][stk 29] — a **conflict**, US part keeps 1.5 mm | documented conflict |
| Collector outlet OD / length | none | none | open |
| Camshaft / silencer part numbers in earlier notes | 18107831727/28, 18107831713/14 | do not resolve; real numbers 18107831783 / 18107832313 / 18107832909 | **closed (corrected)** |
| Section weights | 56 lb muffler | 18.5 / 14 / 20.5 / 53.15 lb per section [stk 31] | closed (measured, non-model) |

---

## 5. What would still close the open rows

1. **Back-pressure curve**: a pressure-tap log on a stock car (pre-cat and mid-pipe) or BMW's
   own measurement report; the 4× conflict must be settled by tap location before the number
   is used for absolute level.
2. **Four-tip layout**: one photo of the rear valance with a steel rule, or the bumper cut-out
   drawing; a pair of calipers on the tips (OD, sheet, pitch) closes three rows at once.
3. **Silencer box and internals**: one cut-up can (they sell used); the 40 dm³ volume is now
   bounded by BMW's own sizing rule, so a tape measure on the shell is enough to pin L × W × H.
4. **Cam curve**: one used stock S54 exhaust cam on a Cam Doctor / Adcole; no public document
   exists.
5. **Collector**: header outlet caliper (ID at the 3-into-1) on a stock US or ECE manifold.

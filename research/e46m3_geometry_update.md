# E46 M3 stock exhaust geometry & S54 valvetrain — web update (2026-12-28)

Scope: the parameters that `docs/provenance.md` still tags **assumed** and that the model is
most sensitive to:

* `hpipe.L = 250 mm`, `hpipe.d = 57 mm`, `hpipe.loss_a = 1.5` (the n = 3 / 1.5×-rev mode),
* `resonator.L = 230 mm`, `resonator.body_d = 57 mm`,
* `muffler` 1200 × 200 × 175 mm, two absorber halves (`loss_a` 4.8, `loss_p` 1.2),
* `ev.dur_seat = 263°`, flank `flank_v = 0.22 mm/deg` / `flank_ramp_deg = 48°`, `lift_mm = 12.0`,
* `tailpipe.L = 160 mm`, `tailpipe.d = 60 mm`, `tailpipe.y_pitch = 0.14 m`, `tailpipe.z_tip = 0.35 m`,
* backpressure `p_back_bar = 0.076` (Dinan 1.1 psi).

Method: web_search + web_extract (text) on 2026-12-28; the BMW training module PDF was
downloaded and read locally (`scratch/web_research/s54tm.pdf`, pymupdf). Every value below
carries the URL that was actually fetched and the sentence it came from. **Nothing in this note
is inferred from a title or a search snippet**; where only a search-result snippet was available
that is said explicitly and the value is not promoted into `docs/provenance.md`.

**Headline.** No measured stock crossover position, stock crossover bore, stock resonator shell
size, muffler bounding box, tip pitch or stock lift-vs-angle curve exists in the public corpus
(§6 lists each as "no source found"). Two real numbers were found that the corpus did not have:

1. the two parallel pipes of a 2.5 in twin-tube section 2 (direct replacement for the stock
   part) sit **9/16 in (14 mm) apart**, centre-to-centre ≈ 77 mm — i.e. a stock-layout H spool
   is ~75–100 mm long, not 250 mm;
2. the "factory resonator is straight-through and not a crossover design", and the stock
   silencer is **56 lb**, with "perforated tubes and one crossover chamber".

Both change the reading of the model but neither was adopted: a 77 mm `hpipe.L` makes the
measured n3 − n6 (+4.6 dB at 4000 rpm) fail by 9 dB (§5), so the 250 mm figure is a fitted
*effective* stub length, not a geometry statement, and the conflict is now documented rather
than hidden.

---

## 1. Sources fetched

| # | URL | What it is | What it gave |
|---|---|---|---|
| 1 | https://www.billswebspace.com/MS54B32TrainingModule.pdf | BMW NA "M Engines – S54B32" training module (mirror of [eng 1]) | 35 / 30.5 mm valves, 12 / 12 mm lift, spread 70–130° / 83–128°, default stop = exhaust advanced 83°, exhaust clearance 0.28–0.33 mm, "duration and lift (12 mm) of the lobes are the same on both camshafts", hollow cast-iron cams, finger followers, 9 mm shims |
| 2 | http://www.catcams.com/products/camshafts/datasheet.aspx?ENGINE_id=302&CAMSETUP_id=1533&Language=english | CatCams S54 set 1301803 (fast-road, 288/280) | dur @0.1 mm 288°/280°, @1.0 mm 250°/242°, lift 12.75/12.5 mm, lobe 132°(72°) / **83°(128°)**, lift @ TDC **6.55 mm (0.70 mm)**, timing @1.0 mm 24°/38° |
| 3 | http://www.catcams.com/products/camshafts/datasheet.aspx?ENGINE_id=302&CAMSETUP_id=2530&Language=english | CatCams S54 set 1301809 (turbo, 260°) | dur @0.1 mm **260°**, @1.0 mm **222°**, lift 11.5 mm, lobe 83°(128°), lift @ TDC 5.00 mm (0.37 mm) |
| 4 | http://www.catcams.com/products/camshafts/datasheet.aspx?ENGINE_id=302&CAMSETUP_id=2484&Language=english | CatCams S54 set 1301808 (full race) | 312/304 @0.1, 274/266 @1.0, 14.5/13.75 mm, lift @ TDC 7.95 (1.80) — context only |
| 5 | https://www.bimmerforums.com/forum/showthread.php?2163080-E46-M3-Definitive-Exhaust-Guide | "E46 M3 Definitive Exhaust Guide" (already [stk 7]) | "There is a factory H-Pipe crossover in the beginning of this section, and a tiny straight through resonator halfway down"; "The stock muffler weighs 56lbs … perforated tubes and one crossover chamber"; "Replaces stock section 2, 2.25", eliminates factory cross-over and factory resonator" |
| 6 | https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/4278-review-supersprint-twin-tube-2x-2-5-section-2?p=6024 | NA M3 Forums, "Review: SuperSprint Twin tube (2×2.5") Section 2" | "that factory resonator is straight-through and not a crossover design"; "I modified a cheap $35 x-pipe to fit with the relatively **close pipe spacing (about 9/16" between the two)**"; "Low end/mid range torque … if the crossover/merge is not in the correct (RE: stock) location" |
| 7 | https://documents.holley.com/d660-4604_white_paper.pdf | Dinan white paper (already [stk 15]) | "requiring exhaust gasses to make 180 and 360 degree turns within the stock muffler's internal chamber"; "Our pressure-tap measurements indicated **1.1 PSI at peak power (333 hp @ 7900 rpm)**"; "a 'split' within the single muffler case in order to feed the four tips" |
| 8 | https://www.bimmerforums.com/forum/showthread.php?2484856-Exhaust-Tip-Size | "Exhaust Tip Size" (already [stk 19]) | "The tips on my M3 stock muffler are right around 63mm outer diameter" (E36 M3 owner) |
| 9 | https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/241999-replacement-exhaust-tips-for-stock-section-3 | NA M3 Forums, "Replacement exhaust tips for stock section 3" | "70mm is too small though - 76mm minimum for e46 imo, 83mm maximum"; 76 mm and 82 mm aftermarket tips named; no stock dimension or pitch |
| 10 | https://nam3forum.com/forums/forum/main-forum/e46-2001-2006/3543-exhaust-tip-placement-w-csl-rear-bumper | NA M3 Forums, tip placement w/ CSL bumper | aftermarket tip sizes 76/80/82/83/90 mm; no stock spacing |
| 11 | https://www.supersprint.com/public/file/485-15395-155951.pdf | Supersprint "Exhaust Anatomy" | measured back-pressure 0.3–0.4 bar upstream of the primary cats on an **E92 M3 (S65)** at 6000 rpm, 0.2 bar on an RS4 — different engine, not usable for the S54 |
| 12 | https://www.supersprint.com/en-us/supersprint-performance-sport-exhaust-bmw-e46-m3.aspx | Supersprint E46 M3 programme (already [stk 11]) | "2 x Ø60mm" system, "65mm factory-like tips" |

Blocked / unusable (recorded so nobody retries blindly):

| URL | Result |
|---|---|
| https://www.reddit.com/r/E46M3/comments/14cb0wb/section_1_and_2_optimal_diameters_and_resonator/ | extract failed (no content) |
| https://burkhart-engineering.com/en/exhaust-tips-for-e46-m3-bmw/ | extract failed (no content); a web_search snippet of the Hack Engineering shop lists "Burkhart Engineering 70mm Straight-Cut Exhaust Tips (E46 M3)" — snippet only, not fetched, not used |
| http://www.catcams.com/…CAMSETUP_id=1530 | HTTP 422, no extractable text |

---

## 2. Exhaust geometry

| Parameter | Value found | Unit | Source | Status | Confidence | Conflict / comment |
|---|---|---|---|---|---|---|
| H-pipe axial position | "in the beginning of this section [section 2]" | – | [1](#1) (#5) | qualitative (teardown-photo guide) | medium | Consistent with the preset, which puts the junction at the start of section 2. No mm-from-flange figure anywhere. |
| Pipe-to-pipe spacing, section 2 | 9/16 in = 14.3 mm gap; with 63.5 mm (2.5 in) pipes → **c/c ≈ 77–78 mm** | mm | #6 | owner measurement (forum), aftermarket part | low–medium | Measured on a SuperSprint 2.5 in twin-tube that replaces the stock section 2 (same tunnel, same flanges). If the stock 60 mm pipes sit with the same gap, c/c ≈ 74 mm. The stock part was not measured. |
| Implied H spool length (stock layout) | ≈ 75–100 mm (c/c 74–78 mm + end correction at the tee) | mm | #6 + [stk 14] | derived estimate | low–medium | Directly contradicts the preset's 250 mm — see §5 for the model test. |
| H-pipe bore (stock) | not found | mm | – | **no source found** | – | Aftermarket section 2 pipes are 60 mm (stock, [stk 14]) and 63.5 mm (SS, #6). No published crossover bore. `hpipe.d = 57` stays an estimate. |
| Stock centre resonator type | straight-through, **not** a crossover design | – | #6, #5 | forum/teardown description | medium | Supports the preset's straight-through core, `body_d` = bore. |
| Stock centre resonator size | "tiny straight through resonator halfway down the section"; ~1.8 dm³ body (MTZ, [stk 1]) | – | #5, [stk 1] | qualitative / spec | medium | No shell Ø or length measured; `resonator.L = 230 mm` stays an estimate. |
| Stock silencer mass | 56 lb = 25.4 kg | kg | #5 | forum (guide) | medium | Not a model parameter (no mass in the network); useful as a sanity check against the 40 dm³ estimate. |
| Stock silencer internals | "perforated tubes and one crossover chamber" (#5); "180 and 360 degree turns within the stock muffler's internal chamber"; "a split within the single muffler case in order to feed the four tips" (#7) | – | #5, #7 | vendor white paper + guide | medium | Confirms a directional, multi-chamber can; the preset's two absorber halves are a lumped stand-in, unchanged. |
| Stock silencer bounding box | not found | mm | – | **no source found** | – | No teardown with a tape measure; 1200 × 200 × 175 stays an estimate. |
| Tailpipe / tip OD | 63 mm OD (E36 M3 stock, owner) #8; "65 mm OD, 2.5 mm wall" CSL tailpipe [stk 18]; OEM-style replacement tips sold for the E46 M3 stock section 3 are 70 mm (search snippet only); forum view: "70 mm is too small, 76 mm minimum" #9 | mm | #8, #9, [stk 18] | measured (E36) / owner | low | 60 mm bore with a 2.5 mm wall = 65 mm OD sits inside the 63–70 mm range. No change proposed. |
| Tip pitch (pair c/c) | not found | mm | – | **no source found** | – | `y_pitch = 0.14 m` stays assumed; nobody publishes the pair spacing, only "the tips nearly touch" style comments. |
| Tip lateral position / height | not found | mm | – | **no source found** | – | `y_tip`, `z_tip` stay assumed. |
| Tailpipe length | not found | mm | – | **no source found** | – | `tailpipe.L = 160` stays an estimate. |

Notes on #5 vs the photos already in the corpus: the guide's "tiny straight through resonator
halfway down section 2" and "H-pipe at the beginning" is a *layout* statement and adds no
dimension, but it is independent confirmation that the H and the resonator are not co-located
(the preset puts them in series with `mid_front` 550 mm between them).

---

## 3. S54B32 valvetrain

| Parameter | Value found | Unit | Source | Status | Confidence | Comment |
|---|---|---|---|---|---|---|
| Exhaust valve head Ø | 30.5 (intake 35) | mm | #1 (p. 4 spec table) | spec | high | Matches `ev.diam_mm = 30.5`. |
| Valve lift | 12 / 12 (intake / exhaust) | mm | #1 p. 4; also p. 14: "The duration and lift (12 mm) of the lobes are the same on both camshafts" | spec | high | Matches `ev.lift_mm`. |
| Cam spread angles | intake 70–130°, **exhaust 83–128°** | deg | #1 p. 15 table | spec | high | Matches `vanos_center_btdc` end points. |
| Default (no VANOS) stop | intake retarded 130°, **exhaust advanced 83°** | deg | #1 p. 21 | spec | high | Reference point for the schedule. |
| Exhaust valve clearance | 0.28–0.33 | mm | #1 p. 4, p. 16 | spec | high | Matters for the seat-duration definition: BMW's "seat" is with ~0.3 mm lash, so a 0-lash seat duration is longer still. |
| Camshaft construction | hollow cast iron, finger followers, 9 mm shims | – | #1 p. 14, 16 | spec | high | No acoustic parameter attached. |
| Duration (stock) | 260° at an unstated lift [eng 3]; no lift-vs-angle curve found | deg | [eng 3] | spec (value) / **no source** for the curve | – | See §6. |
| "Fast road" S54 exhaust lobe (CatCams 1301803) | 280° @0.1 mm, 242° @1.0 mm, 12.5 mm valve lift, lobe 83°(128°), lift @ TDC 6.55 mm (0.70 mm) | deg, mm | #2 | supplier spec | high (for that part) | Mean flank between 1 mm and the nose: (12.5−1.0)/(242/2) = **0.095 mm/deg**; peak flank ≈ 0.15–0.18 mm/deg for a parabolic nose. Preset `flank_v` = 0.22. |
| "Turbo 260°" S54 exhaust lobe (CatCams 1301809) | 260° @0.1 mm, 222° @1.0 mm, 11.5 mm lift, lift @ TDC 5.00 (0.37) mm | deg, mm | #3 | supplier spec | high (for that part) | A 260° S54 exhaust lobe still has 222° at 1.0 mm and ~278–280° at 0.1 mm; the preset's 263° seat for a 260°@1 mm duration is short by ~20° if BMW's 260° is the 0.1 mm figure. |
| Lift at TDC, stock | not published | mm | – | **no source found** | – | CatCams gives 5.00/0.37 mm (260°) and 6.55/0.70 mm (280°) for its grinds over the same 45° VANOS range. |

Reading: the stock 12 mm lift with a ~260° figure cannot be steeper than the CatCams
1301809 (11.5 mm, 260° @0.1 mm) — and that lobe's mean flank from 1 mm to the nose is
10.5 / 111 = 0.095 mm/deg. The preset's 0.22 mm/deg constant-velocity flank is therefore
about 2× the *mean* flank of the closest real S54 lobes; it is a shape parameter chosen for
the 1/n² roll-off (`docs/pulse_shape.md`), not a measured velocity. §5 tests the analogue.

---

## 4. Backpressure

| Parameter | Value | Unit | Source | Status | Comment |
|---|---|---|---|---|---|
| Stock exhaust back-pressure at peak power | 1.1 (7.6 kPa) at 333 hp / **7900 rpm** | psi | #7 | measured (vendor pressure tap) | Already `p_back_bar = 0.076` [stk 15][eng 18]. The paper's own wording is "peak power (333 hp @ 7900 rpm)". |
| Back-pressure vs rpm / flow curve | not found | – | – | **no source found** | Nobody publishes a stock E46 M3 back-pressure-vs-rpm trace; the Supersprint figures (#11) are for the S65 (E92 M3, 0.3–0.4 bar before the primary cats at 6000 rpm) and a different system. |
| Muffler internal restriction | 180°/360° turns, split into four tips | – | #7 | vendor description | qualitative; the `loss_a 4.8 / loss_p 1.2` and `junction_mdot_floor` remain assumed. |

---

## 5. Model tests of what was found (proposals only — nothing adopted)

Both runs: `data/e46m3_stock.json` in the working copy, everything else at the preset values;
`scratch/web_research/base_*.txt` vs `scratch/web_research/prop_hpipe77/` and `prop_cam/`.

### A. `hpipe.L` 250 → 77 mm (from the 9/16 in inter-pipe gap + 60 mm pipes → c/c ≈ 74–78 mm)

| metric | preset (250 mm) | proposed (77 mm) | Δ |
|---|---|---|---|
| 6000 rpm / 1.0, tonal | 106.8 dB SPL / 99.0 dBA | 106.1 / 98.9 | −0.7 / −0.1 |
| 6000 rpm / 1.0, total | 107.0 dB SPL / 99.8 dBA | 106.3 / 99.7 | −0.7 / −0.1 |
| anchor 5925 rpm / 0, total | 97.7 dB SPL / 88.6 dBA | 95.9 / 88.4 | −1.8 / −0.2 |
| 4000 rpm, n3 / n6 | 105.2 / 100.6 → **n3−n6 = +4.6 dB** | 95.7 / 100.2 → **−4.5 dB** | **−9.1 dB** |
| 8000 rpm, n3 / n6 | 96.4 / 102.1 | 87.8 / 102.9 | |
| `validate_spectrum` | 5 PASS, 0 WARN, 10 FAIL | 4 PASS, 1 WARN, 10 FAIL | |
| `max(n3−n6)` WOT | +4.84 dB @4500 | −2.67 dB @4500 | |
| 1.5× series rms (75 %) | 21.0 dB | 27.9 dB | |

So the measured +4.6 dB n3 − n6 at 4000 rpm is reproduced only by a stub ~3× longer than the
pipe spacing allows. **Not adopted.** The honest statement is that 250 mm is an effective
length absorbing something the 1-D stub does not model (tee end correction / inertance of the
cross-flow, or a compensating error elsewhere in the section-1/section-2 split); the measured
geometry says the real spool is ~75–100 mm, which in this network gives n3 ≈ n6. Deciding
between "fix the H model" and "the n3−n6 anchor is not comparable" is a modelling decision
above this task; the preset is left at 250 mm and `docs/provenance.md` now says so.

### B. Cam analogue: `dur_seat` 263 → 285°, `flank_v` 0.22 → 0.17 mm/deg (CatCams 1301803/1301809)

| metric | preset | analogue |
|---|---|---|
| 6000 rpm / 1.0, tonal | 106.8 / 99.0 | 105.9 / 98.1 |
| 6000 rpm / 1.0, total | 107.0 / 99.8 | 106.1 / 99.1 |
| anchor 5925 rpm / 0, total | 97.7 / 88.6 | 98.0 / 89.1 |
| `max(n3−n6)` WOT | +4.84 dB @4500 | +4.70 dB @4500 |
| order-comb decay 3x→9x (75 %) | measured +2.8, model +2.4 (PASS) | measured +2.8, model −2.7 (**FAIL**) |
| `validate_spectrum` | 5 PASS, 0 WARN, 10 FAIL | 4 PASS, 0 WARN, 11 FAIL |

The level effect is small (−0.7 dB SPL, +0.1 dBA) but the 75 % order-comb gate flips. The
preset's flank pair was fitted to the measured roll-off, so a slower, longer lobe is not an
improvement in this model. **Not adopted.**

---

## 6. Still assumed — no source found

* `hpipe.L` (250 mm): a stock measurement would settle it (cut a section 2, measure the spool
  and the distance from the front flange); the only new evidence is the 9/16 in inter-pipe gap
  of an aftermarket replacement, and applying it breaks the n3 − n6 anchor (§5A).
* `hpipe.d` (57 mm), `hpipe.loss_a` (1.5), `hpipe.loss_p` (1.2), `hpipe.flow_frac` (0).
* `resonator.L` (230 mm), `resonator.body_d` (57 mm), `resonator.loss_a` (4.0) / `loss_p` (1.1):
  only "straight-through, tiny, 1.8 dm³, halfway down the section".
* `muffler.L / width / height` (1200 × 200 × 175), the two absorber halves and their `loss_a`
  4.8 / `loss_p` 1.2, `muffler.wall`: no teardown with dimensions; 56 lb mass and the
  "perforated tubes / one crossover chamber / 180°–360° turns" description are the only facts.
* `tailpipe.L` (160 mm), `tailpipe.y_pitch` (0.14 m), `tailpipe.y_tip` (0.68 m),
  `tailpipe.z_tip` (0.35 m): no public measurement of the four-tip layout; tip OD evidence
  (63–70 mm) brackets the 65 mm OD implied by `tailpipe.d = 60` + 2.5 mm wall.
* `ev.dur_seat` (263°), `flank_v` (0.22), `flank_ramp_deg` (48°), `lift_power` (1.5): no stock
  lift-vs-angle curve, no stock cam card; supplier data for S54 grinds is in §3.
* `ev.cd` (0.62), `ev.port_mm` (38 mm, single forum quote), `p_back_bar` curve vs rpm,
  `junction_mdot_floor` and the junction `loss_a` values: no measured S54 flow / back-pressure
  trace beyond Dinan's single 1.1 psi at 7900 rpm point.

## 7. What would close the gaps

1. **One cut-up stock section 2** (they sell used for ~£100): spool length, spool ID, distance
   from the front flange, resonator shell Ø × L. That is the whole `hpipe`/`resonator` block.
2. **n3 − n6 with the H-pipe cut and re-welded at 75 mm vs 250 mm** on the same car: separates
   "stub geometry" from "the anchor is a different car".
3. **A stock S54 exhaust cam on a Cam Doctor / Adcole** (one used cam, ~£150): 1° lift table.
   Until then `flank_v` is a fit to the roll-off, and the CatCams 1301803/1301809 datasheets
   (280°/242°, 260°/222° @0.1/1.0 mm, lift @ TDC 6.55/0.70 and 5.00/0.37 mm) are the best
   bracketing data.
4. **Four-tip layout**: a photo of the rear valance with a rule (pitch and height), or the
   bumper cut-out drawing.

# Branch 6 — `feat/vibroacoustic-pipe-shell`: wall vibration and metallic shell radiation from thin-wall exhaust pipes

**Status:** spec only. No code on `feat/vibroacoustic-pipe-shell` at the time of writing;
everything numeric below was produced with throwaway prototypes
(`shell_proto{1..8}.py`, kept outside the tree in the session scratch directory) driven
through the *existing* network (`geometry.build_network`, `network.compute_response`,
`sweep._frame_transfer_single`, `noise.flow_state`) so the numbers in §4 are the numbers the
branch will produce, not hand estimates.

**Roadmap objective (verbatim):** *"Simulate structural wall vibration and metallic sound
radiation from thin steel and titanium exhaust pipes."*

**Target files (verbatim):** `exhaustsim/shell_vib.py` (new), `exhaustsim/audio.py`,
`data/*.json`.

**Implementation (verbatim):** *"Add material properties (wall_thickness_mm,
youngs_modulus_gpa, density, structural_damping) to preset pipe sections (e.g., 304 stainless
steel vs. thin-wall titanium). Couple internal fluid pressure fluctuations to a modal
structural vibration filter that radiates shell-borne sound to the listener mic with air-path
propagation delay."*

**Acceptance criteria (verbatim):** *"Thin-walled stainless/titanium presets exhibit distinct
high-frequency metallic ring compared to thick-wall mild steel configurations."*

Provenance labels used throughout, as in Branch 5: **[measured]** from a measurement quoted in
the cited source, **[literature]** textbook/handbook value, **[estimated]** derived here from
first principles or a prototype, **[fitted]** tuned to match a reference; **[spec]** is a
decision of this document.

### Revision 3 — Drive A absolute level re-derived from first principles (2027-01-01)

The implementation written from (P-23) and Table A disagreed by **73 dB** in the 4–8 kHz band
(Table A: `ss304` −57.3 dB; the modal sum as specified: +16.6 dB). A dimensional audit shows
that the table was wrong, not the sum. Three independent errors in the prototype that
generated Table A, plus one in the printed (P-23):

| # | what changed | Revisions 1–2 | Revision 3 | effect on the numbers |
|---|---|---|---|---|
| 1 | factors of `ρ_a c_a` in (P-20)+(P-21) | Revision 2 deleted one, reading the prototype's `(ρ_a c_a)²` as a double count | **both are required**: `Π_rad = ρ_a c_a σ A_s⟨v²⟩` [W] then `p² = ρ_a c_a Π_rad/(4πr²)` [Pa²]. The first turns a mean-square velocity into a radiated power (through the radiation impedance `ρ_a c_a`), the second turns an acoustic intensity into a mean-square pressure | every Table A entry **+26.15 dB**, i.e. back to the Revision 1 arithmetic |
| 2 | band statistic | band **mean** of the spectrum | band **integral** `∫|p(f)|²df`, i.e. the rms level over the band — what "band SPL" means everywhere else in this repo | **+36.02 dB** at 4–8 kHz (the mean of a Q = 100 resonant response sits that far below its in-band rms) |
| 3 | modal normalisation | `⟨v²⟩ = Σ_mn w_n|H|²|F|²/(μ A_s w_n)²` (P-23 as printed; the prototype had a further ⟨v²⟩/4) | `⟨v²⟩ = Σ_mn g_n |H|²|F|²/(μ A_s)²`, `g_n = A_s/N_mn = 2 (n = 0), 4 (n ≥ 1)`, `N_mn = ∫ψ_mn² dA = A_s/2 (n = 0), A_s/4 (n ≥ 1)` | **+6.0 dB** (prototype) / **−4…−5.6 dB** (the shipped `w_n` code, which over-weighted n = 2, 3 and under-weighted n = 0) |
| 4 | `sim.shell.tonal` default | `false`, "≈ 100 dB below the air path" | `false` still, but the margin is **28–33 dB** | no acceptance number moves (§4.3) |

The switch chain, measured at 4–8 kHz on `ss304` (band integral, `p̂ = 1 Pa`, r_mic = 1.27 m):
published **−57.3** → +26.15 (second `ρ_a c_a`) → +36.02 (band integral) → +6.02 (⟨v²⟩
normalisation) → +5.1 (prototype mode bank: `c_n = π` for n ≥ 1, n ≤ 3, its own `σ_ring(f_m)`)
→ **+16.00 dB**.

What the corrected table says physically: a 94 dB *in-band* internal pressure on a
0.35 m × 57 mm `ss304` section radiates **+16.0 dB SPL** at 1.27 m over 4–8 kHz
(`Π_rad` = 2.6e-13 W, band-averaged `⟨v²⟩` = 1.09e-12 m²/s² = 10.1 dB *below* the mass law
`p²/(ωμ)²`, because the wall is stiffness-controlled below its 28 kHz ring frequency), and
`ti_thin` **+21.1 dB**. A 94 dB internal field cannot radiate 110 dB, so the pre-Revision 3
implementation's "+16.6 dB" was not the error it looked like — but its `⟨v²⟩` was still 4–5 dB
off the normalisation of (P-23) that obeys the mass law.

Two things to be explicit about, because they decide what this revision does **not** change:

* Errors 1 and 2 are **strictly multiplicative and common to every alloy** (+26.15 and
  +36.02 dB for all six rows), so they leave every delta and the alloy ordering untouched.
  Error 3 is **not** common (`g_n` depends on the circumferential mix of the modes in the
  band), so the Drive A deltas move by ≤ 2 dB: `ti_thin − mild_16ga` at 4–8 kHz +8.3 → **+7.4**;
  `ti_thin − ss304` +5.6 → **+5.1**; `ss304 − mild_16ga` +2.7 → **+2.3**. The ordering is
  unchanged (`ti_thin > ti > ss304 > ss304_125 > ss304_15 > mild_16ga`). None of these is an
  acceptance quantity.
* **No acceptance number changes.** A1 (+15.2 dB), A2 (+6.9 dB), A3 (strict ordering), the
  `gains_db = 0` total-band deltas (+1.338 dB `ti`, +0.224 dB `mild`), Table B and every
  §4.2/§4.3 entry come from Drive B, whose chain (P-18) → `⟨v²⟩ = Π_in/(ωημA_s)` → (P-20) →
  (P-21) was already consistent with the two `ρ_a c_a` factors. `tbl_far_field` now calls the
  same `far_field_p2` helper as the tonal path, numerically identical to 1e-15, so the
  broadband numbers are bit-for-bit unchanged.
* (P-23) is reprinted below in the `g_n` form; the old `/(μ A_s w_n)²` denominator could not
  be right, since `F_mn` already carries `w_n` — the modal mass is `μ N_mn`, independent of
  the drive weights. The `g_n` form is the one that returns `p̂²/(ωμ)²` for a uniform pressure
  far above `f_ring` (test `test_modal_sum_mass_law_limit`, measured +0.56 dB at 120–240 kHz,
  η = 0.05).

### Revision 2 — reconciled with `research/e46m3_exhaust_wall_materials.md` (2027-01-01)

A parallel materials survey (387 lines, sourced; reference 15) cross-checked the Revision 1
material block. Revision 2 adopts its numbers and removes the alloy-dependent damping. What
changed, and which numbers moved:

| # | what changed | Revision 1 | Revision 2 | effect on the numbers |
|---|---|---|---|---|
| 1 | Ti modulus / density / ν | 114 GPa, 4500 kg/m³, ν 0.34 | **105 GPa, 4510 kg/m³, ν 0.35** (the CP1/CP2 tube actually sold; 114 GPa kept as the Gr2/Gr5 upper bound) | `c_L` 5352 → 5151 m/s; `f_ring` 29.5 → 28.4 kHz; Ti levels −0.5 dB |
| 2 | mild-steel rows | `mild` 1.2 mm + `mild_thick` 2.0 mm | **one row `mild_16ga` = 1.52 mm** (16 ga, the thickest commercial aluminised tube found; the 2.0 mm row is deleted, the id changed) | reference 4–8 kHz 19.4 → 14.5 dB; A1 +16.8 → **+15.2 dB** |
| 3 | `structural_damping` | alloy-dependent 0.002 / 0.004 / 0.005 / 0.008 | **one value per build class: η = 0.01 pipes, 0.02 can shells, all alloys** (§2.4) | deletes 6.0 dB of the Revision 1 Ti-vs-mild contrast; every shell level −3 dB (pipes) / −4 dB (cans); **T60 is now identical for all alloys and A4 is replaced** |
| 4 | Table A arithmetic | prototype multiplied by ρ_a c_a twice (in `Π_rad` and again in the pressure conversion) | *wrong at the time and superseded by Revision 3*: one factor of ρ_a c_a is required in *each* of (P-20) and (P-21) | Revision 2 itself took −26.1 dB off every Table A entry; **Revision 3 puts it back (+26.15 dB)** and fixes the two further errors (band mean, normalisation). `sim.shell.tonal` still defaults **off** |
| 5 | mode-table census | built-ins `ss304, ss304_thin, ti, ti_thin, mild, mild_thick` | `ss304, ss304_125, ss304_15, ti, ti_thin, mild_16ga` | §2.1, §2.3, §4 tables re-derived from (P-7)–(P-8) |

Net effect: the acceptance criterion is still met on the shell component and the margins are
unchanged in sign, but the model is less generous than Revision 1 said — the modeled Ti shell
sits **19.7 dB** (not 13.3 dB) below the air path in the 4–8 kHz band, the total-band delta at
`gains_db = 0` is **+0.04 dB** (not +0.19 dB), and reaching +3 dB of total-band delta now needs
`gains_db` ≈ **+20 dB** (not +15 dB). A1 = **+15.2 dB** (threshold ≥ +10), A2 = **+6.9 dB**
(≥ +3), A3 = the strict ordering of §4.4, A4 = a damping-independent μ / f_c assertion.

**Four places where this spec does not follow the materials note** (all minor; recorded so the
two files can be read side by side):

| # | the note says | this spec does | why |
|---|---|---|---|
| 1 | "shell radiation for a given internal excitation scales with 1/(ρh)" — mass law, 6 dB/doubling; Ti 0.8 mm is "~8 dB" (§7.3.1, and a `−8.2 dB` entry under a "Δ mass-law level" column in §5.1, where the sign convention runs opposite to the sentence) | `p² ∝ μ^{-5/4} D^{-3/4} ∝ h^{-3.5}` in the sub-convective TBL-driven branch (P-18a) → **10.5 dB per doubling** of `h`, 15.2 dB for `ti_thin` vs `mild_16ga` | the wall is not a pure mass: bending stiffness and the sub-ring `σ(f)` enter with the same sign as mass, so the thickness lever is ~1.75× stronger than `1/(ρh)`. Direction (thin = louder) agrees; the exponent does not |
| 2 | stock preset `wall_thickness_mm` 1.2, E 200, ρ 7700 (§7.2) | built-ins keep `ss304` at 1.0 mm / E 193 / ρ 7900, with the 1.5 mm-pipe / 1.0 mm-can proxy only in a note (§1.3) | the built-ins are *aftermarket* presets (1.0–1.5 mm tube is the vendor range); the stock 1.2 mm scalar is reported as the uncertainty-band mid-point, and the two acceptance fixtures are built on 16 ga and 0.8 mm anyway |
| 3 | damping band 0.004–0.03 (§5.2) | 0.004–0.04 (×2–4 around 0.01) | Irvine Table 3 top row is "large-diameter piping, ξ 0.02–0.03" → η 0.04–0.06 before the pipe is even bolted to a car; ±8 dB / −6 dB on the absolute level is the honest asymmetry |
| 4 | ν(304) 0.265–0.275; use 0.28 (§5.1) | `ss304` ν = 0.29 | `c_L` and `f_c` move 0.2–0.4 % between 0.28 and 0.29 — below the ±1 % test tolerance; chosen to match the Revision 1 numbers so no other table had to move for nothing |

What is adopted without reservation: 105 GPa / 4510 / 0.35 for CP titanium, 16 ga = 1.52 mm as
the mild-steel reference, one η per build class (0.01 pipes, 0.02 cans) with no alloy gap, the
muffler-can-as-welded-panel argument (§2.4), and the f_c-based "ring" framing of §7.3.3, which
is the same physical story as A1 here (the thin, low-mass alloy keeps radiating efficiently to a
higher frequency, and `σ(f)` is the term that carries it).

---

## 0. Position in the tree, and what this branch does not do

The existing model chain is: `sweep._frame_transfer_single` → `sweep.bank_source` →
geometry `OpPoint` → `geometry.build_network(params, op, mode=…)` → `network.compute_response`
→ `H (nf, n_src, n_tail)` [Pa per m³/s, peak] → far-field factors → order amplitudes `A` →
`audio` (frames, WAV) or the TD solver (`sweep.td_frame`, `td.*`, `td_torch.advance_batch`).
Branch 6 adds **one more acoustic path** to that chain:

1. the *air path* already there: tail-mouth monopole → mic, with the existing directivity,
   ground reflection and `R_MIC` spreading;
2. the *shell path* (new): the internal pressure field on the pipe wall → bending-wave
   response of the wall (modal bank) → radiation from the wall surface → the same mic, with
   its own (shorter or longer) propagation distance.

Non-goals for this branch:

* no FEM/BEM, no 3-D shell elements, no fluid–structure coupling of the *mean* flow (the
  aeroelastic flutter of a thin pipe is out of scope; the wall is driven by, and does not
  change, the internal acoustic field);
* no change to the mean-flow or acoustics solver (`network.py`, `td.py` are read-only here);
* no attempt to model radiation from the *muffler can internals* (baffles, perforated skin),
  only the outer wall of each pipe/cavity section that `build_network` already exposes as an
  `Edge`;
* the ground reflection of the shell field is off by default (§2.8).

---

## 1. Preset schema

### 1.1 What already exists (so the additions do not collide)

`data/e46m3_stock.json` already carries wall-thickness-like numbers:

| key | where | value | meaning | used by |
|---|---|---|---|---|
| `muffler.wall` | `exhaust.muffler.*`, `exhaust.mid_rear` | `1.0` | baffle-plate wall [mm] | Branch 5 perforated/Helmholtz edges |
| `hpipe.main_od` | `exhaust.*` | `60` | header primary **outer** diameter [mm] | Branch 3 header |
| `tailpipe.d` | `exhaust.tailpipe` | `60` | tip diameter [mm] (outer, presentational) | `geometry` tail node |
| `sim.mic.dist` / `.offset` / `.height` | `sim` | `1.0` / `0.0` / `0.0` | mic geometry [m] | `exterior.tail_factor` |
| `sim.T_amb_K`, `sim.T_wall_frac`, `sim.spl_cal_db` | `sim` | `293.0`, `0.0`, `0.0` | operating point + calibration | `sweep`, `network`, `audio` |

`muffler.wall` is reused as the shell thickness for **cavity** sections (§1.3), so a can
that already declares `wall: 1.0` needs no new key.

### 1.2 The new block

Per pipe section, four keys, exactly as the roadmap names them:

```json
"exhaust": {
  "pipe_materials": {
    "main":     {"wall_thickness_mm": 1.0, "youngs_modulus_gpa": 193.0,
                 "density": 7900.0, "structural_damping": 0.01, "grade": "304"},
    "mid_rear": {"wall_thickness_mm": 0.8, "youngs_modulus_gpa": 105.0,
                 "density": 4510.0, "structural_damping": 0.01, "grade": "CP-Ti"},
    "tailpipe": {"wall_thickness_mm": 0.8, "youngs_modulus_gpa": 105.0,
                 "density": 4510.0, "structural_damping": 0.01, "grade": "CP-Ti"},
    "muffler":  {"wall_thickness_mm": 1.0, "youngs_modulus_gpa": 200.0,
                 "density": 7700.0, "structural_damping": 0.02, "grade": "409/304 can"}
  }
}
```

| key | unit | required | default resolution order |
|---|---|---|---|
| `wall_thickness_mm` | mm | no | `pipe_materials.<sec>.wall_thickness_mm` → `muffler.wall` (cavity sections) → `sim.shell.default_material` → 1.0 |
| `youngs_modulus_gpa` | GPa | no | `pipe_materials.<sec>.*` → `sim.shell.default_material` → 193.0 (304) |
| `density` | kg/m³ | no | same chain → 7900.0 |
| `structural_damping` | – (loss factor η) | no | same chain → **0.01 for pipes (any alloy), 0.02 for cavity/can shells** (§2.4); pick the class from the section, not from the material |
| `grade` | – | no | free-text label, echoed in reports; never parsed |

`<sec>` is the *section name*, not a component name: `main` (header primaries), `collector`
(collector / `exhaust.collector` if present), `mid_rear` (`exhaust.mid_rear` and the plain
`exhaust.mid` pipe), `muffler` (the can shell of `exhaust.muffler`), `tailpipe`
(`exhaust.tailpipe`). Resolution is done once, in `geometry.build_network`, so the shell code
never reads the JSON.

`sim.shell` — the switch, **absent ⇒ off ⇒ bit-identical legacy output** (this is the parity
contract, §3.7):

```json
"sim": { "shell": {} }
```

| key | unit | default | meaning |
|---|---|---|---|
| `on` | bool | `true` when `sim.shell` present, else `false` | master switch for the whole branch |
| `default_material` | – | `"ss304"` | one of the built-ins in §1.3 (`ss304`, `ss304_125`, `ss304_15`, `ti`, `ti_thin`, `mild_16ga`) |
| `gains_db` | dB | `0.0` | calibration knob on the shell path, see §4.3 |
| `tbl` | bool | `true` | include the turbulent-wall-pressure drive (§2.7) |
| `tonal` | bool | **`false`** (Revision 2) | include the internal-acoustic-pressure drive (§2.6); **28–33 dB** below the air path when it is on (Revision 3), see §4.1 |
| `n_max`, `m_max` | – | 8, 400 | circumferential / axial mode truncation (§2.3) |
| `ground` | bool | `false` | specular ground reflection on the shell field (§2.8) |
| `sigma_mode` | – | `"szechenyi"` | radiation-efficiency law, see §2.5 |

`gains_db` is 0 by default because the uncalibrated prediction is what §4 reports; it exists
so a user can lift the shell path into audibility without editing physics (§4.3 quantifies it).

### 1.3 Built-in materials (the numbers, with provenance)

| id | grade | `wall_thickness_mm` | `youngs_modulus_gpa` | `density` | `structural_damping` | provenance |
|---|---|---|---|---|---|---|
| `ss304` | 304 stainless, aftermarket tube (default) | 1.0 | 193 | 7900 | 0.01 | h [vendor: 16 ga 304 turbo-back]; E, ρ, ν=0.29 [literature]; η [literature], §2.4 |
| `ss304_125` | 304 stainless, 1.25 mm | 1.25 | 193 | 7900 | 0.01 | h [vendor: 1.25 mm listed 304 tube]; rest as `ss304` |
| `ss304_15` | 304 stainless, stock pipe gauge | 1.5 | 193 | 7900 | 0.01 | h 1.5 mm [estimated] for a stock system (heavy-wall end of the catalogue range); rest as `ss304` |
| `ti` | CP titanium tube (CP1/CP2) | 1.0 | 105 | 4510 | 0.01 | h 1.0 mm [vendor: 1.0 mm CP tube]; E, ρ, ν=0.35 [literature, CP Ti]; η [literature] |
| `ti_thin` | CP titanium tube, thin end | 0.8 | 105 | 4510 | 0.01 | h 0.8 mm **[assumed]** (below the thinnest catalogue tube found, 1.0 mm); rest as `ti` |
| `mild_16ga` | aluminised mild steel, 16 ga | 1.52 | 210 | 7800 | 0.01 | h 16 ga = 1.52 mm [vendor]; E/ρ, ν=0.31 [literature]; η [literature] |

Notes on the table:

* **Titanium modulus.** `105 GPa` is the CP1/CP2 tube value (Ticon / TMS CP tube); the Osaka
  Ti-6Al-4V (TP304/TP408) tube is 110 GPa. `114 GPa` is quoted for Grade 2 in some handbooks
  and is kept here as the upper bound of the range 100–114 GPa [literature]; at 114 GPa
  `c_L` is 5352 m/s and `f_ring` 29.5 kHz, i.e. +0.5 dB on the Ti shell bands — no decision
  in §4 moves.
* **Gauge, not grade, is where the contrast lives.** With CP Ti at 105 GPa,
  `c_L(Ti)` = 5151 m/s and `c_L(304)` = 5165 m/s agree to 0.3 %, so `f_ring` and `f_c` are the
  same for `ti` and `ss304` to 1 %; the equal-gauge alloy contrast is pure density
  (7.90 vs 4.51 kg/m² → **+4.9 dB**). Everything above that is wall thickness (§4.2).
* **`mild_thick` is gone: its id is renamed `mild_16ga` and the value fixed at 1.52 mm.** The
  2.0 mm wall exceeds any commercial aluminised mild-steel exhaust tube found (the thickest
  stocked tube is 16 gauge = 1.52 mm); `mild_16ga` is now the thick-wall control and the
  A1/A2 reference. A 1.0–1.2 mm mild tube can still be entered as a custom block.
* **`ss304_thin` → `ss304_15`.** A 1.5 mm wall is *thicker*, not thinner; the id is kept only
  because the test matrix in §5 uses it as the "same grade, thicker gauge" control; clean
  names were preferred in Revision 2. **A thin 304 wall (0.8 mm) is deliberately not in the
  built-in table** — the roadmap's contrast is *material* (stainless vs titanium) at the
  gauges actually sold, and a 0.8 mm 304 wall would land 4.9 dB below `ti_thin`
  (density only), which leaves the acceptance unambiguous only because the pair A1 tests is
  titanium vs mild (§4.4).
* **Stock proxy.** The stock system's can/tube alloy is unresolved between 409 and 304; the
  best single proxy for it is E 200 GPa, ρ 7700 kg/m³, ν 0.28, h 1.5 mm pipes / 1.0 mm can,
  η 0.01 / 0.02 — within 0.5 dB of `ss304_15` and `ss304` at 4–8 kHz.

Ranges that the built-ins must cover: exhaust tube wall 0.8–1.52 mm [vendor catalogues;
0.7–1.5 mm in the wider aftermarket]; mild steel 1.52 mm (16 ga) to 1.0 mm [vendor];
E(steel) 193–210 GPa, E(Ti) 105–114 GPa (range 100–114), ρ 7700–7900 / 4510 kg/m³, ν 0.29 /
0.31 / 0.35 [literature].

### 1.4 Worked preset diffs

`data/e46m3_ti_shell.json` = `e46m3_stock.json` plus:

```json
"sim": {"shell": {"gains_db": 0.0}},
"exhaust": {"pipe_materials": {
    "main":     {"wall_thickness_mm": 1.0, "youngs_modulus_gpa": 193.0, "density": 7900.0,
                 "structural_damping": 0.01, "grade": "304"},
    "mid_rear": {"wall_thickness_mm": 0.8, "youngs_modulus_gpa": 105.0, "density": 4510.0,
                 "structural_damping": 0.01, "grade": "CP-Ti"},
    "muffler":  {"wall_thickness_mm": 1.0, "youngs_modulus_gpa": 200.0, "density": 7700.0,
                 "structural_damping": 0.02, "grade": "409/304 can"},
    "tailpipe": {"wall_thickness_mm": 0.8, "youngs_modulus_gpa": 105.0, "density": 4510.0,
                 "structural_damping": 0.01, "grade": "CP-Ti"}}}
```

`data/e46m3_mild_shell.json` = the same structure with every **pipe** section at
`wall_thickness_mm` 1.52, `youngs_modulus_gpa` 210, `density` 7800, `structural_damping` 0.01;
the muffler can is left identical to the Ti fixture (1.0 mm, η 0.02) so that the can
contributes equally to both and cancels in the delta.

That pair is the acceptance fixture: the two files differ **only** in the three pipe-section
material keys `wall_thickness_mm` / `youngs_modulus_gpa` / `density` — `structural_damping` is
identical (0.01) everywhere in both, so no part of the delta can come from damping (§2.4).

### 1.5 Builder contract (`geometry.build_network` → `meta["shells"]`)

`build_network` already returns `(net, src_nodes, tails, meta)`. Add:

```python
meta["shells"] = [ {"sec": "mid_rear", "edge": 12, "a": 0.710, "node_a": 3, "node_b": 7,
                    "L": 0.71, "d": 0.057, "T": 812.0, "mdot": 0.0281,
                    "side": -1, "cls": "pipe", "h": 0.0008, "E": 105e9, "rho": 4510.0,
                    "nu": 0.35, "eta": 0.01, "x_mid": (1.21, -0.31, 0.28),
                    "r_mic": 1.31, "A": 0.1282}, ... ]
```

Built only when `sim.shell` is present. `side` follows the tail/bank convention already used
for the `signs` vector (so the symmetric/antisymmetric bank weighting in
`_frame_transfer_single` applies unchanged). `cls` is the **build class** that selects the
default loss factor — `"pipe"` → η 0.01, `"can"` → η 0.02 (cavity/muffler sections) — and it
comes from the section, never from the alloy (§2.4). `T` is the section mean gas temperature
(edge `T_in`/`T_out` mean, the same one the wall heat-transfer uses), `mdot` the edge mean
mass flow (`0` for cavity branches that carry no mean flow — those sections get the tonal
drive only).

---

## 2. Physics contracts

All quantities SI (m, kg, s, Pa). Symbols: `a` mean shell radius, `h` wall thickness,
`L` section length, `d` section bore diameter, `E` Young's modulus, `ν` Poisson ratio,
`ρ_s` wall density, `μ = ρ_s h` mass per area, `D = E h³ / (12(1-ν²))` bending stiffness,
`c_a` ambient speed of sound (343), `c_g` gas speed of sound inside the pipe (temperature
dependent, ~520 at 800 K), `f` frequency, `ω = 2πf`.

### 2.1 Shell geometry and the two frequency scales

```
a   = d/2 + h/2                                                      (mean radius)
μ   = ρ_s h                        [kg/m²]                           (P-1)
D   = E h³ / (12 (1 − ν²))         [N·m]                             (P-2)
c_L = sqrt( E / (ρ_s (1 − ν²)) )   [m/s]   longitudinal (plate) speed (P-3)
f_ring = c_L / (2π a)              [Hz]    ring frequency            (P-4)
f_c    = (c_a² / 2π) sqrt(μ/D)     [Hz]    acoustic coincidence      (P-5)
       = c_a² sqrt(12) / (2π h c_L)        (equivalent thin-plate form)
f_c,tbl= (U_c²  / 2π) sqrt(μ/D)    [Hz]    aerodynamic coincidence   (P-6)
```

(P-4) is the breathing frequency of the infinite cylinder: the wall moves radially in phase,
and it is also the frequency at which the *n = 0* branch of the dispersion relation (2.7) has
its minimum. (P-5) is Cremer's coincidence frequency of a flat plate of the same `μ`, `D`;
for a cylinder of radius `a` it is the frequency at which the free bending wavenumber equals
`k_a = ω/c_a`. (P-6) is the same with the convective speed `U_c = 0.7 U` of the turbulent
boundary layer — the frequency at which the bending wave is *supersonic relative to the
TBL*, the pipe analogue of coincidence for flow excitation.

Numbers for a 57 mm bore tube (mean radius `a` = 28.9–29.3 mm), §4.0:

| id | h [mm] | μ [kg/m²] | D [N·m] | c_L [m/s] | f_ring [kHz] | f_c [kHz] |
|---|---|---|---|---|---|---|
| `ss304` | 1.00 | 7.90 | 17.6 | 5165 | 28.3 | 12.6 |
| `ss304_125` | 1.25 | 9.88 | 34.3 | 5165 | 28.2 | 10.0 |
| `ss304_15` | 1.50 | 11.85 | 59.3 | 5165 | 28.1 | 8.4 |
| `ti` | 1.00 | 4.51 | 10.0 | 5151 | 28.3 | 12.6 |
| `ti_thin` | 0.80 | 3.61 | 5.1 | 5151 | 28.4 | 15.7 |
| `mild_16ga` | 1.52 | 11.86 | 68.0 | 5458 | 29.7 | 7.8 |

**The single most important fact in this table:** `f_ring` is *not* a discriminator between
steel and titanium — 28.1–29.7 kHz for every case, and with CP Ti at 105 GPa it is not even a
material number: `c_L(Ti)` = 5151 m/s vs `c_L(304)` = 5165 m/s (0.3 % apart), so at equal
gauge `ti` and `ss304` have the same `f_ring` (28.3 kHz) and the same `f_c` (12.6 kHz) to 1 %.
The discriminators are `μ` — density only, 7.90 vs 4.51 kg/m² → **+4.9 dB at equal gauge** —
and `h`, the gauge, which supplies the rest of the contrast. `η` is the same for every alloy
by construction (§2.4). Every regime in the audio band (20 Hz–20 kHz) is therefore
**sub-ring** and mostly **sub-coincidence**: nothing in the exhaust pipe rings at its
breathing frequency, but everything in the 2–8 kHz band is in the "metallic" regime where
`σ < 1` and modes are isolated (§2.4).

### 2.2 Dispersion relation and mode numbering

Donnell–Mushtari (DM) before ring frequency:

```
ω²_mn = (D/μ) (k_m² + k_n²)²  +  (c_L² / a²) · k_m⁴ / (k_m² + k_n²)²      (P-7)
k_m   = m π / L     m = 1, 2, …  (axial, simply-supported-like at the section ends)
k_n   = n / a       n = 0, 1, …  (circumferential; n = 0 breathing, n = 1 ovalising)
```

Check the limits: `k_m → 0`, `n = 0` gives `ω = c_L/a` = `2π f_ring` (P-4); the
`k_m → ∞` branch gives `ω = (D/μ)^½ k_m²` = the flat-plate bending branch. The `n = 0` branch
is bounded below by `f_ring`, so no breathing modes exist in the audio band; the modes that
the microphone hears below 8 kHz are `n ≥ 1` with `k_m` large (i.e. many axial nodes), which
is why a short pipe (L = 0.35 m) has few modes (§2.3).

Mode-shape convention: `ψ_mn(x,θ) = sin(k_m x) · cos(n θ)`; the circumferential index `n`
carries the amplitude weight `w_n = 1` for `n = 0`, `0.5` for `n ≥ 1` (the ring integral
`∫cos²(nθ) dθ = π` vs `2π`), and the modal mass is `M_mn = μ A_s w_n` with `A_s = 2π a L`.

Truncation: `n ≤ n_max = 8`, `m ≤ m_max = 400`, and `f_mn ≤ f_cut = 1.3 f_max` (10.4 kHz for
the CLI's default `--fmax 8000`; the prototype tables in §4 were cut at 12 kHz). Modes are
enumerated per shell section at build time: `O(n_max · m_max)` per section, `≈ 4000`
evaluations, `≈ 0.3 ms` in numpy.

### 2.3 Modal density and modal overlap

The model uses the **exact count** from (P-7):

```
N(Δf) = #{ (m, n) : f_mn ∈ Δf }  ,   n(f) = N(Δf)/Δf  [modes/Hz]     (P-8)
```

For reference, the flat-plate asymptote above `f_ring` is
`n(f) → (A_s/2)·sqrt(μ/D)` [literature, Fahy]; below `f_ring` the cylinder is
membrane-stiffened and has *far fewer* modes than a flat plate of the same area. Measured
ratio here (4–8 kHz): `ss304` 0.0043 vs 0.0214 modes/Hz (0.20×); `ti_thin` 0.0043 vs 0.0267
(0.16×); `mild_16ga` 0.0030 vs 0.0134 (0.22×). Counts for a 0.35 m × 57 mm bore section
(`n ≤ 6`, `m ≤ 600`, `f ≤ 12 kHz`; the `n ≥ 7` family starts at 13.8 kHz for this bore, so
the census is insensitive to `n_max`):

| id | N(2–4 kHz) | N(4–8 kHz) | n(f) in 4–8 kHz [1/Hz] | modal overlap Mor(4–8 kHz) = η n f (at 6 kHz, η = 0.01) |
|---|---|---|---|---|
| `ss304` | 5 | 17 | 0.0043 | 0.26 |
| `ss304_125` | 4 | 12 | 0.0030 | 0.18 |
| `ss304_15` | 3 | 12 | 0.0030 | 0.18 |
| `ti` | 5 | 17 | 0.0043 | 0.26 |
| `ti_thin` | 9 | 17 | 0.0043 | 0.26 |
| `mild_16ga` | 1 | 12 | 0.0030 | 0.18 |

**Contract P-9 (why a modal bank, not SEA):** `Mor = η n(f) f ≤ 0.26` for every pipe row at
6 kHz (0.52 for a can shell at η = 0.02), i.e. the resonances are *isolated* — overlap below
1, though only by a factor 2–4 now that η = 0.01 is a single value. It crosses 0.43 at
10 kHz (pipes) and 0.86 (cans), so above ~8 kHz the modal picture starts to wash out on its
own. The response to a periodic drive is therefore a comb of narrow resonances — the "ring" —
and SEA band-power averaging would erase exactly the feature the acceptance criterion asks
for. §2.7 uses SEA power only to *calibrate the broadband input power level*; the shaping and
the tonal response come from the modal bank. Note also that `N(2–4 kHz)` is 1 for `mild_16ga`
and 9 for `ti_thin`: the low-band counts are quantised, which is why the acceptance is written
on the band-averaged Drive B (§4.2) and not on the modal sum (§4.1).

### 2.4 Damping: one loss factor per build class, no alloy dependence

`η` in the preset is the **total** structural loss factor of the installed section: material
hysteresis + welded/flanged joints + hangers + heat shields. Revision 1 gave each alloy its
own value (0.002 Ti / 0.004–0.005 304 / 0.008 mild). `research/e46m3_exhaust_wall_materials.md`
finds no evidence for an alloy gap once a pipe is welded into a car: bare-material loss
factors are 1e-4 … 3e-3 for both steel and titanium, while *assemblies* — welded pipework,
flanges, hangers, heat shields — sit at 0.01–0.02 (Irvine Table 3), an order above the
material term and common to every alloy. And the Revision 1 split was doing real work: a
0.002-vs-0.005 gap alone moves every modal peak by 4.0 dB (∝ 1/η) and its T60 by 2.5×, plus
6.0 dB of the Ti-vs-mild delta (0.002 vs 0.008) — numbers nothing supports.
**Decision [spec]: one η per build class, identical for all alloys.**

| element | η | provenance |
|---|---|---|
| steel or titanium, bare material (hysteresis) | 1e-4 … 3e-3 | [literature] Cremer/Heckl; Irvine |
| welded pipework, flanges, hangers (assembly) | 0.01 … 0.02 | [literature] Irvine Table 3 (ξ = 0.01–0.02) |
| **pipes, all alloys (default)** | **0.01** | [literature] mid-assembly; uncertainty ×2–4 either way (0.004–0.04) |
| **muffler can shell (default)** | **0.02** | [literature] large welded panel, heavier jointing; same ×2–4 band |

Damping enters three places, and this is the contract:

```
half-power bandwidth   Δf_3dB = η f                                  (P-10)
decay                  p(t) ∝ exp(−η ω t / 2) ⇒ T60 = 6.91/(η ω) = 1.1/(η f)  [s]  (P-11)
modal transfer         H_mn(ω) ∝ 1/(ω_mn² − ω² + i η ω_mn ω)         (P-12)
total modal loss       η_tot = η + η_rad ,  η_rad = ρ_a c_a σ(f)/(ω μ)                (P-13)
```

(P-13) is the radiation damping addition: at 4 kHz with `σ = 0.0046`, `η_rad =
1.2·343·0.0046/(25133·7.9) = 0.95e-4` — 1 % of `η`, so radiation damping is negligible for
these pipes and **the preset `η` alone sets the modal bandwidth**. The worst built-in is
0.8 mm Ti at 8 kHz (`σ = 0.0145`, `μ = 3.61`): `η_rad = 3.3e-5`, i.e. 0.33 % of `η` — it
became *more* negligible in Revision 2 because `η` rose.

Numbers at 4 kHz: **every pipe row** `Δf_3dB = 40 Hz`, `T60 = 27.5 ms`; a can shell
(`η = 0.02`) `Δf = 80 Hz`, `T60 = 13.8 ms`. They are identical across alloys, and that is the
point: **decay is not a discriminator between stainless and titanium any more, and the
acceptance does not use it** (A4 in §4.4 is now a mass-per-area / coincidence-frequency
assertion). The "metallic ring" the criterion asks for is carried by (i) the *level* of the
shell band, which is mass and gauge driven, and (ii) the resolved modal comb (Mor ≤ 0.26 →
lines 40 Hz wide at 4 kHz), not by a longer decay. `thiele_small_ring` still reports T60 for
the CLI, but no test gates on it, and if a measurement ever shows a Ti pipe decaying 3×
slower than a steel one, that is evidence *against* the whole-pipe-η assumption rather than a
reason to re-introduce the alloy split (§7).

### 2.5 Radiation efficiency `σ(f)`

Sub-ring, sub-coincidence cylinders radiate badly; `σ → 1` above coincidence. Three regimes
are needed for a pipe, from Maidanik (1962) and Szechenyi (1971), in the compact form the
prototype used:

```
σ(f) = σ1 · (f/f_ring)^p                                  f <  f_ring   (P-14a)
σ(f) = σ1 + (1 − σ1)(1 − exp(−(f/f_ring − 1)/0.3))        f ≥  f_ring   (P-14b)
σ1 = 0.12 ,  p = 5/3   [fitted to the Szechenyi/Maidanik sub-ring curve]
clip σ to [1e-6, 1.0]
```

Values at the band centres (f_ring ≈ 28.3 kHz): σ(2 kHz) = 0.0015, σ(4 kHz) = 0.0046,
σ(5.66 kHz) = 0.0082, σ(8 kHz) = 0.0146. Sanity: `σ(f) ∝ f²` is the acoustic-short-circuit
behaviour of a sub-critical dipole-like radiator (Maidanik), the `p = 5/3` is the cylinder
correction [estimated]; the absolute level of `σ` in the 2–8 kHz band is realistically
2e-3 … 1e-2 at `f/f_ring ≈ 0.05–0.25` for a 57 mm tube.

**Contract P-15 (monotonicity):** `dσ/df > 0` on `[20 Hz, 20 kHz]` for every built-in
material, and `σ(f_ring) = 0.12`, `σ(f → ∞) → 1`. Both are asserted in the unit tests (§5.1).
`sim.shell.sigma_mode` allows `"maidanik"` (slope `∝ f/λ_c`, i.e. `σ ∝ f²` to coincide then
plateau) for comparison; the default stays `"szechenyi"`.

### 2.6 Drive A — internal acoustic pressure, plane wave

The network gives the node pressures `P (nf, n_node, n_src)` and the section-end pressures
`p_a`, `p_b`. The pressure field on the wall is a travelling wave
`p(x, θ) = p̂ e^{i k_g x}` with `k_g = ω/c_g` (`c_g` = the section's gas speed of sound, from
its mean `T`). Projecting on the mode shape (the only thing that matters is the axial
projection; the circumferential field of a plane wave is uniform, `n = 0`, and `n ≥ 1` is
excited only by higher-order duct modes):

```
F_mn(f) = ∮∮ p(x,θ) ψ_mn dA  =  p̂ · 2π a · w_n · I_m(k_g)             (P-16)
I_m(k)  = ∫_0^L e^{i k x} sin(a_m x) dx = a_m ((−1)^m e^{i k L} − 1) / (k² − a_m²)   (P-16b)
a_m     = m π / L
|I_m|   = L/2 at k = a_m (axial resonance),   |I_m| ≈ 2 a_m / k²  for k ≫ a_m  (P-16c)
p̂       = (p_a + p_b)/2  (section mean; a travelling-wave decomposition is the refinement, §7)
```

The resonant denominator of (P-12) is what makes the response a ring: `F_mn` is smooth in
`f`, but `H_mn` blows up at `f_mn`. Note `I_m` is normalised so that `p̂` at 1 Pa rms gives a
modal force in N: the `2π a` surface integral is what makes the pipe *area* (not just its
pressure) enter the coupling.

Circumferential weights for the *tonal* drive when higher-order spinning duct modes are
present (`k_n = n/a < k_g`, i.e. above the duct cut-off `f_c,duct = n c_g/(2π a)`):

```
w_n: n=0 → 1.00, n=1 → 0.25, n=2 → 0.12, n=3 → 0.06, n≥4 → 0   [fitted, prototype 3]
```

These weights are a *closure model* for the azimuthal coherence of the internal field (a
plane wave has none of it); they are applied to the section-mean pressure only. Above the
first duct cut-off (`n = 1`, `f = c_g/(2π a)` ≈ 2.9 kHz with the network's hot-gas `c_g` =
520 m/s) the true internal field is no longer a plane wave; the weights are the surrogate.
Label [estimated], flagged in §7.

**This drive alone is not enough — and after Revision 3 the margin is 28 dB, not 100** (see
§4.1). With `η = 0.01` and the two-factor conversion (P-20)+(P-21), a 1 Pa rms internal field
(94 dB, *in-band*) puts the plane-wave tonal shell at **+21.1 dB SPL** for `ti_thin` at 4–8 kHz
and +16.0 dB for `ss304`, against 49.4 dB for the whole air path: **28–33 dB below**. The
reason it is not louder is physical: at 4–8 kHz the 1 mm wall is stiffness-controlled
(`f_ring` = 28 kHz), so the band-averaged `⟨v²⟩` is 10 dB *below* the mass law
`p̂²/(ωμ)²` (`1.1e-12` vs `1.1e-11 m²/s²` for `ss304`), and at 4 kHz the axial projection of
a mode is only `|I_m| ≈ 0.04 m` (vs `L/2` at axial resonance, because the circumferential
index carries most of the wavenumber). It is kept because it is exact, cheap and it is the
only drive that survives below ~200 Hz where the TBL spectrum `s(q) ∝ q²` vanishes, but
**[spec] Revision 2 defaults `sim.shell.tonal` to `false`** and Table A is a diagnostic, not a
level. The audible 4–8 kHz shell is Drive B (§2.7) plus the tonal *comb* that the same modal
bank imposes on it.

### 2.7 Drive B — turbulent wall pressure (the real source above ~1 kHz)

Wall pressure of the turbulent pipe flow: `p_w,rms = k_TBL · τ_w` with `k_TBL = 3` [literature,
Bies & Hansen; Blake], `τ_w = f_D ρ U²/8`, `f_D` from Blasius (`0.3164 Re^-0.25` laminar-turbulent
transition ignored), `Re = ρ U d/ν(T)`, `U = mdot/(ρ π d²/4)`, `ρ = p_ATM/(R T)`.
A 6000 rpm WOT stock point (95.6 g/s per bank, section `T` 1050–1114 K, 54–57 mm bores):
`U = 112–129 m/s`, `τ_w = 11.1–14.2 Pa`, `p_w,rms = 33–42 Pa` (124–126 dB), `f_p = 390–480 Hz`;
the muffler can (120–149 mm bore) sees `U = 16–26 m/s`, `τ_w = 0.3–0.7 Pa` — i.e. the flow
noise source is the front pipes and the can is quiet, which is what the per-section ranking
of §4.2 shows.

Spectrum shape (Chase's overlap region is the point: the wall-pressure PSD falls only as
`f^-0.9`, *not* like the jet-noise far-field spectrum, so there is real energy at 4–8 kHz):

```
S_pp(f) = C · p_w,rms² ·  s(f/f_p)  ,  f_p = 0.2 U/d  (Strouhal 0.2)          (P-17)
s(q)    = q²            q < 1        (large-scale region)
        = q^(−0.9)      q ≥ 1        (Chase overlap region, [literature])
C normalises ∫S_pp df = p_w,rms²
```

This shape choice matters by ~20 dB in the 4–8 kHz band relative to re-using
`noise.noise_shape_power` (which is a *far-field* jet spectrum, `f^-4` above `f_pk`); §7
records it as a risk because it is the single largest modelling lever in the branch.

Input power to the shell (Lyon & DeJong SEA, sub-convective and super-convective branches;
`U_c = 0.7U`):

```
Π_in = A_s S_pp(f) / (2π f μ) · (U_c/c_p)³ [ 1/6 + (U_c/(2π f a_x))² ]     U_c <  c_p   (P-18a)
Π_in = A_s S_pp(f) / (π² f μ)  · (U_c/c_p)                                 U_c ≥  c_p   (P-18b)
c_p  = (ω² μ / D)^(−1/4) · … = (ω (D/μ)^½)^½ = bending phase speed            (P-19)
a_x  = 0.3  (axial Corcos/streamwise correlation length factor, ×2πf)         [fitted]
```

(P-18a) is the "light loading / sub-convective" form used in the Irvine SEA appendix; the
`A_s S_pp(f)/(2πfμ)` factor is the mass-law mean-square velocity times mass, the bracket is
the wavenumber-matching loss. `Π_in` is used **only** to set the level of the broadband shell
drive (the modal bank is then driven with the equivalent modal forces that reproduce
`⟨v²⟩ = Π_in/(ω η μ A_s)` in the band, so the tonality comes from (P-12) and the level from
(P-18)); it is not used for the tonal orders.

Radiated power and far-field pressure from the *band-averaged* field (§2.9):

```
Π_rad = ρ_a c_a σ(f) A_s ⟨v²⟩                     [W]                        (P-20)
p_rms²(r) = ρ_a c_a Π_rad / (4π r²)   (free field, 4π spreading)  [Pa²]      (P-21)
```

Both factors of `ρ_a c_a` are required and neither is a double count (Revision 3): (P-20) is
the radiation resistance `R_rad = ρ_a c_a σ A_s` [N·s/m] times `⟨v²⟩` [m²/s²] → [W]; (P-21) is
the free-field intensity `I = Π_rad/(4πr²)` [W/m²] times `ρ_a c_a` [Pa·s/m] → [Pa²].

Continuity with the tonal path: (P-20)/(P-21) are the same radiation model as the modal sum
of (P-22); the modal sum is exact per mode, (P-20) is its band average. The two paths agree
because (P-23) is normalised so that a uniform pressure returns `⟨v²⟩ → p̂²/(ωμ)²` above
`f_ring` (Revision 3, §2.8).

### 2.8 Far field, distances, delay, and how the two paths are combined

Each shell section radiates from its own surface centre `x_s` to the mic position `x_mic`
(the same `sim.mic` geometry `exterior.tail_factor` already uses):

```
r_s   = |x_mic − x_s|
τ_s   = r_s / c_a                     (air-path propagation delay of the shell field)
p_shell(f) = Σ_s  Σ_mn  H_mn(f) F_mn(f) ·  e^{−i ω r_s/c_a} · (ρ_a c_a σ(f) A_s )^½ / (4π r_s^½) …
```

Concretely, the modal sum per section gives a complex volume-velocity-equivalent
`Q_s(f) = i ω A_s ⟨v(f)⟩` and then the existing far-field machinery is *not* reused (the
shell is a distributed source, not a tail mouth) — the shell uses (P-21) directly:

```
p_shell(f) = Σ_s  ρ_a c_a · ( σ(f) A_s ⟨|v_s(f)|²⟩ )^½ / (4π r_s²)^½ · e^{−i 2π f r_s/c_a}   (P-22)
⟨|v_s(f)|²⟩ = Σ_mn g_n |H_mn(f)|² |F_mn(f)|² / (μ A_s)²   (modal sum, [m²/s²])       (P-23)
g_n = A_s / N_mn = 2 (n = 0), 4 (n ≥ 1);  N_mn = ∫ ψ_mn² dA = A_s/2, A_s/4   (P-23b)
```

`N_mn` is the mode-shape normalisation (axial half-sine gives `A_s/2`; axial half-sine ×
`cos nθ` gives `A_s/4`), so `⟨|v|²⟩ = Σ_mn |H_mn|² |F_mn|² / (μ² A_s N_mn)`: the modal mass is
`μ N_mn` and does **not** contain the drive weights `w_n` — those sit in `F_mn` only (P-16).
Revision 3: Revisions 1–2 printed `/(μ A_s w_n)²`, which put the weight in the modal mass as
well and could not obey the mass law. `g_n` is the form that does: at a lone resonance
`⟨|v|²⟩ = |H|² |F|² / (μ² A_s N_mn)`, and for a uniform pressure (`k_g → 0`, `n = 0` only)
`Σ_m |F_m|²/N_m = p̂² A_s` → `⟨|v|²⟩ → p̂²/(ωμ)²`.

Sign convention and phase: **do like the existing code** — everywhere else the convention is
`A[1:] = U * G` with the far-field factor in `network.tail_far_field_factor`; the shell path
uses `e^{−iωr_s/c_a}` (a delay, so the *advance* convention of the existing harmonic transfer
is preserved). Practical rule [spec]: the shell harmonic is added to the air-path harmonic
with the **same** delay convention, i.e. multiply by `exp(−i 2π f (r_s − r_ref)/c_a)`;
`r_ref` is the tail-mouth distance so the *relative* delay between the two paths is what the
ear hears (a 0.3 m path difference is 0.9 ms, a phase shift of 180° at 560 Hz — audible as
comb filtering, which is intended).

Addition rules [spec]:

| component | rule | where |
|---|---|---|
| tonal shell (harmonics of the periodic cycle) | **coherent** complex sum with the air-path harmonic `A_n += A_n^shell` | `sweep._frame_transfer_single`, `A` array |
| broadband TBL shell | **incoherent** power sum with the broadband noise level | `audio.combine_spl` (`combine_spl(tonal, noise)`) |
| shell-induced modulation of the air path | none (the wall does not couple back into the gas) | — |

Ground: `sim.shell.ground = false` by default. The shell is a distributed source whose image
would be the pipe mirrored in the road; at 1.27 m and 0.3 m source height the image
contributes ≤ 2 dB and its interference nulls are a modelling artefact for a source that is
0.7 m long. Contract: the shell path uses free-field 4π spreading and **no** ground factor,
and this is *different* from the air path on purpose (documented in §7 as a known
inconsistency to revisit if a measurement becomes available).

### 2.9 Numerical contracts

1. **No double counting.** The air-path harmonics must not change by more than 0.01 dB when
   `sim.shell` is added (asserted in `tests/test_shell_vib.py`): the shell is additive.
2. **Floors.** `⟨v²⟩` is floored at `1e-30 m²/s²` (i.e. −150 dB re 1e-9) to avoid `log(0)`;
   `σ` clipped to `[1e-6, 1.0]`; `r_s ≥ 0.1 m`.
3. **Frequency grid.** Shell evaluation happens on the `freqs` the caller passes
   (`sweep` uses the order grid `n·f_cycle`, `nf = n_max+1`). The modal sum is evaluated
   directly on that grid — no interpolation — so order-to-order phase is preserved.
4. **Cost.** `n_max·m_max` modes × `nf` orders × `n_shells`: for 8 sections, 24 modes below
   8 kHz, 160 orders → 31 k complex ops → sub-millisecond in numpy; the prototype built the
   whole stock solution (network + shells) in 1.4 s, of which the shell was 0.03 s.
5. **Temperature.** `c_g` and `ρ` per section from its mean `T` (the section's `T_in/T_out`
   mean); wall properties are temperature-independent (E drops ~5 % at 400 °C for steel —
   not modelled, §7).

---

## 3. `exhaustsim/shell_vib.py` and the delivery paths

### 3.1 Public API (new module, ~250 lines)

```python
MATERIALS: dict[str, dict]                 # §1.3 table, keyed by id
@dataclass class ShellSection              # a, L, d, h, E, rho, nu, eta, A, c_g, T, mdot,
                                           #   r_mic, side, x_mid, modes (arrays m, n, f, k2)
def material_from_sim(sim, sec: str) -> dict        # §1.2 resolution chain
def shell_sections(params, net, sim, mic) -> list[ShellSection]   # called by geometry
def mode_table(sec: ShellSection, n_max=8, m_max=400, f_cut=12000.0) -> dict   # (P-7),(P-8)
def sigma(f, f_ring, mode="szechenyi") -> np.ndarray                            # (P-14)
def modal_transfer(sec, freqs, p_hat, ...) -> np.ndarray     # complex far-field (nf,), tonal
def tbl_input_power(sec, freqs) -> np.ndarray                # (P-17),(P-18)
def tbl_far_field(sec, freqs) -> np.ndarray                  # (P-20),(P-21) broadband
def shell_band_levels(params, op, freqs) -> dict             # reporting / CLI / tests
def thiele_small_ring(sec, f0) -> dict                       # T60, bandwidth, Mor (P-10),(P-11) — reporting only
```

### 3.2 numpy path

Pure numpy, no scipy: the mode table is a vectorised `sqrt` over `(n_max+1, m_max)`; the
modal sum is `einsum` over that grid and the order vector; `sigma` is `np.where`. The one
loop is over sections (`≤ 12`).

### 3.3 torch / batched path

`batched.transfer_batch` builds `H` for a batch of operating points on the chosen backend
(`backend.solve_batch`, `_NumpyOps` / `_TorchOps`). The shell columns are appended *after*
the batch transfer (in the host, per point), because the modal table depends on the section
temperature which changes per point:

```
H[:, :, n_tail:] = shell_columns(batch_op, H, freqs)      # torch tensors → numpy via .cpu()
```

Contract: the shell is **never** inside the torch kernel (no new torch code, no new parity
surface); it is a post-step that consumes `H` and the section state. Consequence: the
`tests/test_js_parity.py` reference is unaffected because it runs with `sim.shell` absent
(§3.6).

### 3.4 Linear (harmonic) delivery

In `sweep._frame_transfer_single`, after `H = network.compute_response(...)`:

```python
if sim.get("shell"):                       # absent → nothing happens (bit-identical)
    from . import shell_vib
    Hsh = shell_vib.columns(params, net, P, tails, freqs, sim)   # (nf, n_src)
    # appended as extra "tails" with their own side signs, so the existing
    # einsum("fit,t->fi", H, signs) and w_sym/w_anti weighting work unchanged
```

The cleanest wiring [spec]: `geometry.build_network` returns the shell sections *in* `tails`
as extra entries with `"shell": {...}`, `rad: False`, `node_b: <b>`; then
`network.compute_response` grows one branch — "if `t.get('shell')`: `H[:, :, j] = shell_vib.column(t, P_node, freqs, sim)`" — and `solve_node_pressures` skips them for radiation.
Everything downstream (`signs`, `w_sym`, `w_anti`, `Gp`, `A`) is then untouched code.

### 3.5 TD delivery path

`sweep.td_frame` returns `(A, state, info)` where `A` is the far-field harmonics of the
periodic cycle. The TD shell therefore needs no new time-domain filter and no new settle
logic [spec]: take the section pressures at the shell sections over the final cycle, DFT
them to the same order harmonics (`extract_harmonics` machinery), and run the *same*
frequency-domain modal filter:

```
p̂_s(n) = DFT_n[ p_s(t) ]   →   A_shell(n) = modal_transfer(sec, n f_cycle, p̂_s(n))
```

Because the TD cycle is exactly periodic and (P-12) is linear, this is exact within the
`n_max` truncation, and it makes the two solvers agree in the linear limit by construction
(a TD-vs-linear parity check at small `load` is one of the tests, §5).

### 3.6 audio.py

Two additions:

1. **Tonal**: nothing to do — the shell harmonics are in `A` and flow through
   `audio.frame_levels`, `audio.order_analysis`, `synthesize` unchanged.
2. **Broadband TBL**: `audio.broadband_from_flow` / `broadband_frame_levels` return
   `(spl, dba, f_pk)` from `noise.flow_state`. Add an optional shell term:

```python
def broadband_frame_levels(fd, params):
    ...
    if params.get("sim", {}).get("shell"):
        lvl_shell = shell_vib.tbl_far_field_bands(params, fd)      # dB per 1/3 oct
        # level is added in power, using the same combine_spl; the per-band shape is
        # shell_vib's, not noise_shape_power's, so the two are combined per band
```

The binaural/noise synthesis (`noise.flow_noise`) gains one extra shaped-noise source when
enabled; it must use its own RNG seed (documented) so that the tonal render of a
`sim.shell`-off preset is unchanged.

### 3.7 JS mirror / parity

`tests/test_js_parity.py` compares the Python `_frame_transfer` with the JS `frameTransfer`
(`web/studio.html` CORE block) at a set of reference points, and `web/ref.json` is generated
by `web/ref.py`. Contract [spec]:

* `sim.shell` absent ⇒ **no** shell columns ⇒ the parity reference points must not move.
  `web/ref.py --write` must reproduce the checked-in `web/ref.json` byte-for-byte
  (assertion: the file hash is in the test, not a tolerance).
* **The JS mirror is not required for this branch.** `web/studio.html` stays silent on the
  shell: the studio renders the air path only and `web/ref.json` is unchanged. The parity
  test then passes *trivially* — which is the point. If the branch later wants the studio to
  show a shell level, the `analyze --shell` path (§5) already emits the numbers as JSON and a
  `web/shell_*.json` snapshot can be generated the same way `ref.json` is; that is a
  follow-up, not part of the acceptance.
* Guard test: `assert not (preset with sim.shell) implies changed H` is *not* a parity
  requirement; only the `sim.shell`-absent case is.

CLI/UI: no studio change, no new HTML. New flags only in the two places that already exist:

```
python -m exhaustsim analyze --preset … --rpm 6000 --load 1 --fmax 8000 --shell
python -m exhaustsim sweep   --preset … --solver linear|td --shell
```

`--shell` (default off) forces `sim.shell = {}` for presets that do not set it, so the
acceptance fixtures can be a **pair of files that differ only in the material block**
(§1.4) without editing the stock preset for the legacy path.

---

## 4. Predictions: what the acceptance criterion is worth in dB

Reference state for every number below: `data/e46m3_stock.json`, 6000 rpm, load 1.0 (WOT),
`sim.mic.dist = 1.0` (mic at 1.27 m from the tail mouth: the `r` and `R_MIC` in the prototypes
are the same geometry the model computes), 25 shell sections, `spl_cal_db = 0`, SPL in
dB re 20 µPa at the mic.

### 4.0 The baseline: air path only

| band | air-path band SPL [dB] |
|---|---|
| 1–2 kHz | 81.9 |
| 2–4 kHz | 59.2 |
| 4–8 kHz | 49.4 |

10 log10 Σ|A|²/2 over the orders in each band; the tonal spectrum falls steeply, which is why
the 4–8 kHz band is 32 dB below 1–2 kHz. This matters for §4.3: **the shell must compete with
a 49 dB band level at 4–8 kHz**, not with an A-weighted total.

### 4.1 Drive A only (internal pressure, plane wave + `w_n`) — Table A

Shell-only band SPL [dB re 20 µPa] for a **94 dB** internal pressure (`p̂ = 1 Pa` **in the
band**), one 0.35 m × 57 mm section, `c_g = 520 m/s`, mic at `r = 1.27 m`, modes to 12 kHz
(`n ≤ 8`, `m ≤ 400`), `η = 0.01`, coherent to the mic, band **integral** of (P-23) into
(P-20)+(P-21) (Revision 3 numbers; the Revision 1–2 rows were 73 dB lower, see the Revision 3
table):

| id | 0.5–1 kHz | 1–2 kHz | 2–4 kHz | 4–8 kHz |
|---|---|---|---|---|
| `ss304` | +1.7 | +25.9 | +25.3 | **+16.0** |
| `ss304_125` | −3.5 | +22.0 | +20.6 | +15.2 |
| `ss304_15` | −6.5 | +18.3 | +15.5 | +14.7 |
| `ti` | +6.7 | +30.8 | +30.2 | +20.9 |
| `ti_thin` | +18.4 | +34.0 | +34.8 | **+21.1** |
| `mild_16ga` | −8.2 | +14.5 | +11.0 | +13.7 |

Deltas (2–4 kHz / 4–8 kHz): `ti_thin − mild_16ga` = **+23.8 / +7.4 dB**; `ti − mild_16ga` =
+19.2 / +7.2; `ss304 − mild_16ga` = +14.3 / +2.3; `ti_thin − ss304` = +9.5 / +5.1;
`ss304_15 − mild_16ga` = +4.5 / +1.1. (The band **means** — integral/bandwidth, the statistic Revisions 1–2
reported — are 27.0 / 30.0 / 33.0 / 36.0 dB below these numbers for the four bands.)

Reading the numbers: a 1 Pa in-band internal field is a *loud* internal field (94 dB at the
wall, 28 dB below the 49.4 dB air-path band level of §4.0). Because the `Q` = 100 resonances
concentrate the power into `η f`-wide peaks, the band integral is 36 dB above the band mean
of the same spectrum — a single 2 Hz point can read anywhere from −10 to +40 dB around it.

Two conclusions to carry forward:

* In this diagnostic drive the contrast is **7–24 dB**, but the low-band number is quantised by
  the mode count (`N(2–4 kHz)` = 9 for `ti_thin`, 1 for `mild_16ga`) — a single mode more or
  less in the band moves it by several dB. The 4–8 kHz `+7.4 dB` is the honest tonal contrast
  and it is *smaller* than Drive B's 15.2 dB because the tonal sum rewards mode density, not
  just mass. The robust statement is therefore the ordering, not the magnitude. The ordering
  (`ti_thin > ti > ss304 > ss304_125 > ss304_15 > mild_16ga`) is the same as Revision 2's.
* The *absolute* level is **+21.1 dB** (`ti_thin`) / **+16.0 dB** (`ss304`) for a 94 dB in-band
  internal field, against 49.4 dB for the air path — the plane-wave drive puts the shell
  **28–33 dB below** the air path, which is still why `sim.shell.tonal` is defaulted off (§2.6).
  Table A's 94 dB reference is the section pressure, not the tail-mouth pressure, so it cannot
  be read as a level for any real order. For orientation: `⟨v²⟩` = 1.09e-12 m²/s² band-averaged
  (`ss304`, 4–8 kHz), i.e. 10.1 dB below the mass law `p̂²/(ωμ)²`, `Π_rad` = 2.6e-13 W.

### 4.2 Drive B (TBL) — Table B, the branch's headline prediction

Full stock system, all 25 sections, `k_TBL = 3`, Chase `f^-0.9` spectrum, SEA input power
(P-18), band-averaged radiated level (P-20/P-21), `gains_db = 0`, η = 0.01 pipes / 0.02 cans:

| id | 1–2 kHz | 2–4 kHz | 4–8 kHz | Δ(4–8) vs `mild_16ga` | shell − air (4–8) |
|---|---|---|---|---|---|
| `ss304` | 31.9 | 26.6 | 21.4 | +6.9 | −28.0 |
| `ss304_125` | 28.5 | 23.3 | 18.1 | +3.6 | −31.3 |
| `ss304_15` | 25.8 | 20.6 | 15.4 | +0.8 | −34.0 |
| `ti` | 36.8 | 31.5 | 26.3 | +11.8 | −23.1 |
| `ti_thin` | 40.1 | 34.9 | **29.7** | **+15.2** | **−19.7** |
| `mild_16ga` | 25.0 | 19.7 | 14.5 | 0.0 (ref) | −34.9 |

Per section at 4–8 kHz (`ss304`, stock): collector 9.5 dB, `mid_rear` 15.0 dB, tailpipe
−14.5 dB; `mild_16ga`: 2.6 / 8.0 / −21.4. The ranking follows `mdot`/`U` (the collector sees
the hottest, fastest gas) — i.e. the model says the *front* pipe rings, not the tailpipe,
which is consistent with the sheaths/heat-shields on real systems and gives the branch a
natural "which section dominates" report.

The headline: **`ti_thin` rings 15.2 dB louder than `mild_16ga` at 4–8 kHz**, but the shell is
still **19.7 dB below** the air path at that band, so the *total* band delta is only
+0.04 dB (§4.3). This is the honest state of the model, and the acceptance criterion has to be
written against the shell component, not against the total (§4.4).

Where the 15.2 dB comes from, since it is no longer damping. In the sub-convective branch
(P-18a) the band level scales as `p² ∝ σ A_s S_pp μ^{-5/4} D^{-3/4} η^{-1}`, i.e. as `h^{-3.5}`
at fixed grade (10.5 dB per doubling of wall). Between `ti_thin` and `mild_16ga` the factors
decompose to 6.5 dB from mass (μ ratio 3.29), 8.4 dB from bending stiffness (D ratio 13.3), of
which 6.3 dB is gauge (`h³`) and **2.2 dB is the modulus term** (mild steel 210 GPa vs CP Ti
105 GPa), +0.3 dB from σ (the lower Ti `f_ring` buys back a little efficiency at 4–8 kHz) and
−0.05 dB from the slightly larger mean radius of the thicker wall. Sum 15.2 dB.

Two things follow. First, this is *not* the textbook mass law: at equal excitation that would
give `10 log μ` = 5.2 dB (or `20 log μ` = 10.3 dB for a prescribed-pressure drive), against the
15.2 dB the model produces. Sub-convective
excitation is stiffness-sensitive, so a thin wall is punished twice, for mass and for bending
rigidity — that is the physical content of "thin-walled". Second, **titanium's low modulus works
against it**: the CP alloy is softer than mild steel (105 vs 210 GPa) and loses 2.2 dB on that
account; its 15 dB of advantage comes from being light (4510 vs 7800 kg/m³ → 6.5 dB) and,
above all, from being thin (6.3 dB at the gauges actually sold). Raise a Ti pipe to 1.52 mm with the
same η and the delta falls from 15.2 to **5.6 dB** (density 3.0 dB + modulus 2.2 dB + σ 0.3 dB)
— the thickness axis is the dominant one.

### 4.3 The mix: what `gains_db` does

Total 4–8 kHz band SPL with `gains_db = β` applied to the shell path (power sum with the air
path of §4.0):

| β [dB] | total 4–8 kHz, `ti_thin` | total, `mild_16ga` | Δ total (ti − mild) | Δ total `ss304` − `mild_16ga` |
|---|---|---|---|---|
| 0 | 49.43 | 49.38 | **+0.04** | +0.01 |
| +6 | 49.56 | 49.39 | +0.17 | +0.02 |
| +10 | 49.82 | 49.39 | +0.43 | +0.05 |
| +15 | 50.64 | 49.42 | +1.22 | +0.17 |
| +20 | 52.53 | 49.52 | **+3.01** | +0.50 |
| +30 | 60.05 | 50.60 | +9.45 | +2.92 |

A "distinct metallic ring" in the *total* signal needs β ≈ **+20 dB** (3 dB band delta, which
is audible with the tonal comb of §2.3 on top); +30 dB gives 9.5 dB. That β is **not** to be
spent in this branch: it would be a fudge factor. It is exposed as `sim.shell.gains_db` and
defaulted to 0, and §7 records "calibrate β against a measurement of a titanium vs mild-steel
system" as the top follow-up. Note how little headroom the air path leaves: because the shell
starts 19.7 dB down, the first 10 dB of β buys only 0.4 dB of total-band delta.

### 4.4 The acceptance criterion as numbers

Wording → eight assertions, all computed from `shell_vib.shell_band_levels` (so they are
independent of `gains_db` and of the air path):

| # | assertion | threshold | predicted | why this threshold |
|---|---|---|---|---|
| **A1** | shell-only 4–8 kHz band SPL, `ti_thin` − `mild_16ga` (same engine, same schedule, `--shell`) | **≥ +10 dB** | **+15.2 dB** | 15.2 dB is the model's mechanical prediction: 6.5 mass + 8.4 stiffness (6.3 gauge, 2.2 modulus) + 0.3 σ − 0.05 radius, with η identical on both sides so none of it is damping. 10 dB leaves room for the ±2 dB uncertainty of §6 and stays clearly audible |
| **A2** | shell-only 4–8 kHz band SPL, `ss304` (1.0 mm) − `mild_16ga` (1.52 mm) | **≥ +3 dB** | **+6.9 dB** | the roadmap's own comparison, "thin-walled stainless … compared to thick-wall mild steel"; 3 dB = clearly audible |
| **A3** | shell-only 4–8 kHz band SPL ordering `mild_16ga (14.5) < ss304_15 (15.4) < ss304_125 (18.1) < ss304 (21.4) < ti (26.3) < ti_thin (29.7)`, and `ss304_15 − ss304 ≤ −2 dB per 0.25 mm` | **strict**, and gauge step | −6.1 dB per 0.5 mm | monotonicity in gauge and grade; catches sign errors in the mass/stiffness scaling |
| **A4** | damping-independent structure: `μ(ti_thin)/μ(mild_16ga) ≤ 0.35`, `f_c(ti_thin)/f_c(mild_16ga) ≥ 1.8`, and every pipe row carries `structural_damping` = 0.010 with every can row 0.020 | inequalities + exact | 0.304, 2.01, 0.010/0.020 | replaces the Revision 1 T60-ratio gate: the contrast must come from mass per area and coincidence frequency, and no alloy-specific η may reappear |
| **A5** | the *total* 4–8 kHz band delta at `gains_db = 0` | **reported only** (no gate) | +0.04 dB | see §4.3; a gate here would demand β > 0 and hide the calibration question |
| **A6** | `σ(f)` strictly increasing on 20 Hz–20 kHz; `σ(f_ring) = 0.12 ± 0.01`; `σ(20 kHz)/σ(2 kHz) ≥ 5` | unit test | 46× | physics contract P-15 |
| **A7** | `f_ring` from (P-4) matches the prototype for all six materials | ±1 % | exact | unit test |
| **A8** | legacy guard: with `sim.shell` absent, `_frame_transfer_single` output is bit-identical (same `md5`) to the pre-branch value at 3 reference points | exact | — | parity contract §3.7 |
| **A9** | damping independence, end to end: rerun A1 with `structural_damping` set to 0.02 on **both** fixtures | Δ changes by ≤ 0.05 dB | change 0.00 dB (both rows fall 3.0 dB) | proves the 15.2 dB cannot be a damping artefact — the property that the Revision 1 acceptance was missing |

`A1`–`A3` are what "distinct high-frequency metallic ring" means here — louder because lighter
and thinner, not because less damped; `A4` + `A9` are what makes that claim checkable, and `A5`
is the frank statement that the mix needs calibration.

---

## 5. Test plan and the exact commands

New: `tests/test_shell_vib.py` (unit, no CLI), `tests/test_shell_acceptance.py` (the table
above, driven by the two fixture presets). No test may import `torch` (the shell is numpy-only).

### 5.1 Unit tests (`tests/test_shell_vib.py`)

| test | asserts | tolerance |
|---|---|---|
| `test_f_ring` | (P-4) at `h` = 0.8/1.0/1.25/1.5/1.52 mm × {304, Ti, mild} equals the table in §2.1; monotone in `h`; `f_ring` spans 28.1–29.7 kHz for the six built-ins | 1 % |
| `test_f_ring_vs_preset` | `mode_table` computes `f_ring` from the preset's 4 keys and not from module constants | exact |
| `test_dispersion_limits` | (P-7): `n=0, k_m→0` → `f_ring`; large `k_m` → `(D/μ)^½ k_m²/2π` | 2 % |
| `test_modal_density` | `N(4–8 kHz)` = 17 / 12 / 12 / 17 / 17 / 12 for `ss304` / `ss304_125` / `ss304_15` / `ti` / `ti_thin` / `mild_16ga`; `N(2–4 kHz)` = 5 / 4 / 3 / 5 / 9 / 1; `n(f)` ≤ flat-plate asymptote below `f_ring` | exact count |
| `test_modal_overlap_small` | `Mor ≤ 0.26` at 6 kHz for every pipe row (η = 0.01) and ≤ 0.52 for a can shell (η = 0.02) (P-9) | exact |
| `test_sigma_monotone` | `σ` strictly increasing on `[20, 20000]` Hz; `σ(f_ring) = 0.12`; clip behaviour | rel 1e-9 |
| `test_sigma_scale` | `σ(4 kHz)` ∈ [1e-3, 2e-2] for every built-in (order-of-magnitude anchor) | range |
| `test_t60` | (P-11): `T60(4 kHz)` = 27.5 ms ± 1 for **every** pipe row, 13.8 ms ± 1 for a can shell — i.e. identical across alloys (P-11 is now an equality test, not a discriminator) | 1 ms |
| `test_damping_bandwidth` | `Δf_3dB = η f` (P-10): 40 Hz at 4 kHz for pipes, 80 Hz for cans, consistent with `T60` | 1 % |
| `test_damping_uniform` | every pipe id in §1.3 has `structural_damping` = 0.010 and every can entry 0.020; no alloy-dependent η exists in `MATERIALS` (A4) | exact |
| `test_damping_independence` | recomputing the A1 delta with η = 0.02 on both fixtures changes it by ≤ 0.05 dB (A9) | 0.05 dB |
| `test_acoustic_drive_only_present_pressure` | zero drive → zero shell field, linearity in `p̂`, and `sim.shell.tonal` defaults to `False` | exact |
| `test_table_a_absolute_level_revision3` | Table A (Revision 3): a 1 Pa in-band section pressure gives the tabulated band SPL to 1.0 dB for all six alloys in all four bands (`ss304` +16.0, `ti_thin` +21.1 at 4–8 kHz), on a 2 Hz band integral of (P-23) | 1.0 dB |
| `test_far_field_p2_dimensional_chain` | (P-20)+(P-21): `Π_rad = 0.2635 W` at `⟨v²⟩` = 1 m²/s², σ = 0.01 on the reference section; `p² = ρ_a c_a Π_rad/(4πr²)`; doubling `ρ_a` doubles `Π_rad` and **quadruples** `p²` | rel 1e-12 / 1 % |
| `test_tonal_path_is_far_field_p2_of_the_modal_velocity` | (P-22) identically: `|p(f)| = sqrt(far_field_p2(v², σ(f)))` for the tonal path, and `tbl_far_field` for the broadband path | rel 1e-9 |
| `test_modal_sum_mass_law_limit` | (P-23) obeys the mass law: uniform pressure (`c_g → ∞`, `n = 0`), 120–240 kHz, η = 0.05 → `⟨v²⟩/⟨p̂²/(ωμ)²⟩` within **2 dB** (measured +0.56 dB; a factor-2 slip reads −3.0 dB and fails) | 2 dB |
| `test_modal_normalisation_single_mode` | (P-23b): at a lone `n ≥ 1` resonance `⟨v²⟩ = |H|²|F|²/(μ² A_s N_mn)` with `N_mn = A_s/4` | rel 5 % |
| `test_tbl_spectrum_normalisation` | ∫`S_pp` = `p_w,rms²`; slope `-0.9` above `f_p` | 1 % |
| `test_tbl_input_power_bounds` | `Π_in > 0`, `Π_in ∝ A_s`, `Π_in ∝ S_pp`, `Π_in → 0` as `U → 0` | exact |
| `test_no_double_counting` | adding `sim.shell` changes the air-path band SPL by < 0.01 dB | 0.01 dB |
| `test_legacy_bit_identical` | `sim.shell` absent: `md5` of `_frame_transfer_single` at 6000/1.0/160 equals the recorded constant (A8) | exact |
| `test_delay_phase` | shell harmonic phase equals `−2πf r_s/c_a` (mod 2π) at 3 frequencies | 1e-9 rad |
| `test_td_linear_agreement` | `td_frame` with `amplitude_scale = 0.05` (linear limit) gives shell harmonics within 1 dB of `_frame_transfer_single` | 1 dB |

### 5.2 Acceptance tests (`tests/test_shell_acceptance.py`)

Reads `data/e46m3_stock.json`, and the two fixtures `data/e46m3_ti_shell.json` /
`data/e46m3_mild_shell.json` (§1.4); calls

```python
frame = sweep._frame_transfer_single(preset, eng, 6000.0, 1.0, 160)      # n_max 160 = 8 kHz
sh    = shell_vib.shell_band_levels(preset, op_6000_WOT, freqs)          # shell-only, per band
```

and asserts A1–A3 (15.2 dB ≥ +10, 6.9 dB ≥ +3, the six-row ordering) on `sh["band_4_8k"]`, A4
(μ ratio 0.304, f_c ratio 2.01, η 0.010/0.020), A9 (Δ unchanged when η = 0.02 on both fixtures),
and A5 as a *printed* report line (no assert). Also asserts that the pair of fixtures differs
**only** in `exhaust.pipe_materials.{wall_thickness_mm,youngs_modulus_gpa,density}` —
`structural_damping` must be equal in both, so the delta cannot come from anything else (this
is the direct guard against the Revision 1 alloy-damping split coming back) — and that
`e46m3_stock.json` + `--shell` gives the `ss304` column of Table B to 1 dB (regression pin on
the stock numbers).

### 5.3 Regression / parity

`tests/test_js_parity.py` runs unchanged (no `sim.shell` in its presets), and
`tests/check_presets.py` must accept the two new fixture presets as valid (they are the stock
file with one extra block; `check_presets` iterates its `FILES` list, so it is the branch's
job to add the fixtures there if it wants them validated — do not rename or reorder existing
entries).

### 5.4 Commands

```bash
# unit tests for the new module
python -m pytest tests/test_shell_vib.py -q

# acceptance: the 4 presets / 3 assertions
python -m pytest tests/test_shell_acceptance.py -q

# parity + preset contract must stay green
python -m pytest tests/test_js_parity.py -q
python tests/check_presets.py

# eyeball the two paths at the acceptance point (geometry, sections, band levels)
python -m exhaustsim analyze --preset data/e46m3_ti_shell.json   --rpm 6000 --load 1 --fmax 8000 --shell
python -m exhaustsim analyze --preset data/e46m3_mild_shell.json --rpm 6000 --load 1 --fmax 8000 --shell
python -m exhaustsim analyze --preset data/e46m3_stock.json      --rpm 6000 --load 1 --fmax 8000 --shell

# TD path at the same point (shell added by §3.5), and a sweep for the WAV path
python -m exhaustsim analyze --preset data/e46m3_ti_shell.json --rpm 6000 --load 1 --fmax 4000 \
       --solver td --shell
python -m exhaustsim sweep --preset data/e46m3_ti_shell.json --solver linear --shell \
       --schedule dyno --fs 48000 --out out/ti_shell.wav

# the full suite (what CI runs)
python -m pytest -q
```

`analyze --shell` prints, in its JSON-ish line, `"shell": {"band_1_2k": …, "band_2_4k": …,
"band_4_8k": …, "t60_4k_ms": …, "sigma_4k": …, "mor_4_8k": …}` per preset, plus the per-section
breakdown that §4.2 quotes (collector / mid_rear / tailpipe).

---

## 6. Uncertainty and provenance

| item | value used | label | uncertainty | effect |
|---|---|---|---|---|
| `E`, `ρ`, `ν` of 304 / CP Ti / mild | §1.3 | [literature] | ±2 %; Ti `E` 100–114 GPa is the full handbook range | `f_ring` 27.7–29.5 kHz, `f_c` ±6 % → < 1 dB on band levels |
| wall gauges | 1.00/1.25/1.50 (304), 0.80/1.00 (Ti), 1.52 (16 ga mild) mm | [estimated] / [vendor] | the *user's* choice | band level ∝ `h^{-3.5}` → **10.5 dB per doubling of `h`**; this is the dominant lever and it is now the *only* discriminator (A1) |
| `structural_damping` | **0.01 pipes / 0.02 cans, all alloys** | [literature] (Irvine Table 3; welded assembly 0.01–0.02) | ×2–4 either way (0.004–0.04) | absolute level ∝ 1/η → −6 / +6 dB; **0 dB on the alloy delta** (common to both rows); `T60` ∝ 1/η |
| `k_TBL = p_w,rms/τ_w` | 3 | [literature] | 2–4 | ±3 dB, common to all rows |
| TBL spectrum shape | `f^-0.9` above `f_p` | [literature] (Chase overlap) | the largest lever; ±6 dB in 4–8 kHz | §7 risk 1 |
| `σ(f)` law | (P-14) | [fitted] to Szechenyi/Maidanik | ×2–3 in absolute `σ`; 1/3 slope above `f_ring` | ±5 dB, common to all rows |
| SEA input power (P-18) | `a_x = 0.3` | [literature] form, `a_x` [fitted] | 2–3 in power | ±5 dB, common to all rows |
| `w_n` (tonal, n≥1) | 1.0/0.25/0.12/0.06 | [fitted] | affects only the sub-2 kHz tonal path | small |
| ground on shell | off | [spec] | ≤ 2 dB | §2.8 |
| wall temperature dependence of `E` | ignored | [estimated] | E −5 % at 400 °C → f_ring −2.5 % | negligible |

Stacking the independent ±5 dB terms in quadrature gives **±10 dB on the absolute shell
level** and **±2 dB on the ti-vs-mild delta**. The delta is better determined in Revision 2
than in Revision 1: `η`, `k_TBL`, the `σ`-law scale and the spectrum shape all multiply both
fixtures identically and cancel, so the delta depends only on `μ`, `D` and `f_ring` — i.e. on
E, ρ and h, the best-known quantities in this table. That is why the acceptance thresholds
(§4.4) are written on the delta with a 5 dB margin (A1) / 4 dB margin (A2), and why the
absolute level carries a `gains_db` knob.

---

## 7. Follow-ups and open risks

1. **TBL spectrum shape (highest risk).** Everything audible in the shell path at 2–8 kHz
   comes from the drive. The prototype first used the far-field jet-noise shape
   (`noise.noise_shape_power`, `f^-4`), which put the shell 35 dB below the air path and made
   the branch pointless; switching to Chase's `f^-0.9` overlap region raised the 4–8 kHz
   shell level by ~20 dB and is the number in §4.2. Validate (or replace) `S_pp(f)` against a
   measured wall-pressure spectrum for a 50–110 m/s pipe flow — a single microphone in the
   pipe wall + FFT would settle it.
2. **Calibrate `gains_db` (β) against a measurement.** §4.3 shows the mix needs β ≈ **+20 dB**
   (3 dB of total-band delta) now that the shell sits 19.7 dB down; +15 dB buys only 1.2 dB.
   Do not bake β in as a default. The measurement needed: band SPL at 1 m, 2–8 kHz, for the
   same engine with a Ti vs mild system (or a pipe-only rig), plus the 4–8 kHz band of the
   air path alone (tail-mouth) so the two terms can be separated.
3. **Aero coincidence and the SEA branch switch.** `f_c,tbl` (P-6) is 2–6 kHz for these
   pipes at 100 m/s, i.e. *inside* the acceptance band, so (P-18a) vs (P-18b) is a real
   branch in the code. The prototype used (P-18a) (`U_c < c_p` at 4–8 kHz since `c_p ≈
   200 m/s` vs `U_c = 78 m/s`); the branch must switch on `U_c/c_p` and be tested at both.
4. **Higher-order duct modes.** The `w_n` closure (§2.6) is a stand-in for the true
   circumferential pressure field above the first duct cut-off (~2.9 kHz at 800 K). A proper
   treatment needs the duct-mode amplitudes from the network, which `network.compute_response`
   does not compute (it solves the plane-wave TMM). Flagged as out of scope; the tonal shell
   path is therefore upper-bounded in credibility above ~3 kHz and the branch should say so
   when it reports tonal shell levels.
5. **Ground reflection asymmetry** (§2.8): the shell uses free-field 4π and the air path uses
   the existing half-space/ground model. Revisit if a measurement shows the shell's low-mic
   nulls.
6. **`web/studio.html`.** Deliberately not mirrored (§3.7). If the studio should show the
   shell level, generate `web/shell_ref.json` the way `web/ref.json` is generated and add a
   `frameShell` function beside `frameTransfer` — a separate branch, not this one.
7. **Preset hygiene.** The two acceptance fixtures are full copies of the stock file
   (11.7 kB each). If the preset dir gets crowded, move the *material block* into
   `data/materials.json` and reference it by `grade` — but do NOT change the four key names,
   they are the roadmap's.
8. **Muffler internal walls / heat shields.** A perforated Branch-5 can has an *inner* skin
   plus an outer shell; only the outer shell is a radiator. `geometry.build_network` exposes
   the can as one `Edge` today, so the model treats the can wall as a single 1.0 mm section:
   a lower bound (a double-wall can radiates less). Follow-up: a `wall_layers` count.
9. **Mode-shape boundary conditions.** (P-7) assumes simply supported (`sin(mπx/L)`) ends;
   real exhaust sections are continuous pipes with clamped-ish welds. Evidence that this
   matters little: the contrast survives in both models — 7–24 dB in the tonal one (Table A,
   where mode shapes *do* matter) and 15.2 dB in the SEA one (Table B, where they do not).
10. **`audio.py` broadband shape.** The shell TBL broadband must bypass
    `noise.noise_shape_power` (that is the far-field jet shape). If it reuses it, the 4–8 kHz
    level collapses by ~20 dB and A1 will pass while the *audio* is still wrong — the unit
    test `test_tbl_spectrum_normalisation` must pin the shape, not only the level.
11. **Damping is now unobservable in the model.** With one η per build class, A4/A9 forbid any
    decay difference between alloys, so the model cannot predict one; if a ring-down
    measurement of a Ti pipe shows a clearly longer decay than a steel one, that is evidence
    against the whole-pipe-η assumption behind §2.4 (Irvine Table 3, welded assembly
    0.01–0.02) and would need a measured η per joint type — not a return to the Revision 1
    alloy split (0.002 Ti vs 0.005 304), which never had a source.

---

## 8. References

1. Fahy, F. & Gardonio, P., *Sound and Structural Vibration: Radiation, Transmission and
   Response*, 2nd ed., Academic Press, 2007 — ring frequency (P-4), modal density of plates
   and shells, radiation efficiency of cylinders, modal energy balance. (§2.1–§2.4)
2. Cremer, L., Heckl, M. & Petersson, B.A.T., *Structure-Borne Sound*, 3rd ed., Springer,
   2005 — bending-wave speed, coincidence frequency (P-5), material loss factors (§2.4).
3. Junger, M.C. & Feit, D., *Sound, Structures, and Their Interaction*, 2nd ed., MIT Press,
   1986 — cylindrical shell equations of motion and their radiation (§2.2, §2.5).
4. Norton, M.P. & Karczub, D.G., *Fundamentals of Noise and Vibration Analysis for
   Engineers*, 2nd ed., Cambridge University Press, 2003 — pipe-wall radiation, coincidence
   in pipes carrying flow, turbulent-boundary-layer excitation (§2.6, §2.7).
5. Szechenyi, E., "Modal densities and radiation efficiencies of unstiffened cylinders using
   statistical methods", *J. Sound and Vibration* 19(2), 1971 — the sub-ring σ(f) curve
   behind (P-14).
6. Maidanik, G., "Response of ribbed panels to reverberant acoustic fields", *J. Acoust.
   Soc. Am.* 34(6), 1962 — radiation efficiency of resonant modes below coincidence (P-14).
7. Chase, D.M., "Modeling the wavevector-frequency spectrum of turbulent boundary layer wall
   pressure", *J. Sound and Vibration* 70(1), 1980 — the f^-0.9 overlap region used in
   (P-17).
8. Corcos, G.M., "The structure of the turbulent pressure field in boundary-layer flows",
   *J. Fluid Mechanics* 18, 1964 — streamwise correlation decay (`a_x` in P-18).
9. Willmarth, W.W. & Wooldridge, C.E., "Measurements of the fluctuating pressure at the wall
   beneath a thick turbulent boundary layer", *J. Fluid Mechanics* 14, 1962 — wall-pressure
   rms and spectra (§2.7).
10. Lyon, R.H. & DeJong, R.G., *Theory and Application of Statistical Energy Analysis*,
    2nd ed., Butterworth-Heinemann, 1995 — the input-power/modal-energy relation behind
    (P-18) and (P-20).
11. Irvine, T., "SEA Parameters" (vibrationdata.com, `SEA_parameters_revAB.pdf`) — the
    worked TBL input-power form (Appendix K) and the ring/critical-frequency formulas
    (Appendix B) used in the prototypes.
12. Bies, D.A. & Hansen, C.H., *Engineering Noise Control: Theory and Practice*, 4th ed.,
    Taylor & Francis, 2009 — the `p_w,rms ≈ 3 τ_w` closure and pipe-flow noise practice.
13. Blake, W.K., *Mechanics of Flow-Induced Sound and Vibration*, Vol. II, Academic Press,
    1986 — turbulent wall-pressure models and flow-excited pipe vibration (§2.7).
14. Material data (§1.3): E, ρ, ν from standard handbook values (ASM / MatWeb: 304 stainless
    193–200 GPa, 7900–8000 kg/m³, ν 0.29; CP titanium 105 GPa, 4510 kg/m³, ν 0.35, with
    Ti-6Al-4V at 110–114 GPa and Grade 2 up to 114 GPa as the upper bound; aluminised mild
    steel 200–210 GPa, 7800 kg/m³, ν 0.31); wall gauges from commercial thin-wall welded
    exhaust-tube catalogues (0.8–1.5 mm wall, 5–130 mm OD, steels and Ti).
15. `research/e46m3_exhaust_wall_materials.md` (this repo, 387 lines, sourced) — the materials
    survey that Revision 2 adopts: 304 exhaust tube at 1.0 / 1.25 / 1.5 mm, CP1/CP2 titanium
    tube at 1.0 mm (Ticon / TMS) and 0.8 mm, aluminised mild steel 16 ga = 1.52 mm (the
    thickest commercial gauge found), bare-material loss factors 1e-4 … 3e-3 for steel and
    Ti alike, and welded-pipework assemblies at η 0.01–0.02 (Irvine Table 3) with **no**
    alloy-dependent damping gap. (§1.3, §2.4)

All prototype numbers in §2 and §4 were produced with the sequence
`geometry.build_network` → `network.compute_response` / `network.solve_node_pressures` →
`sweep._frame_transfer_single` on `data/e46m3_stock.json` at 6000 rpm WOT, with the shell
code written from (P-1)–(P-23) exactly as specified here; the commands that reproduce them
once the module exists are in §5.4.

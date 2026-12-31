# Branch 5 — `feat/complex-muffler-networks`: multi-pass muffler graphs

Status: **implemented** on branch `feat/complex-muffler-networks` (parent Branch 4 `50efb0f`);
open regression recorded in `research/e46m3_exhaust_internals.md` §7.4 (half-can topology
detunes the antisymmetric mode: 113 Hz/Q 3.3 -> 162.5 Hz/Q 11.2, five tests marked
`xfail(strict=False)`). Roadmap objective: replace the single-duct / stage-chain muffler with true multi-pass internal
geometry. Target files: `exhaustsim/geometry.py`, `exhaustsim/physics.py`, `data/e46m3_*.json`
(+ `network.py`, `sweep.py`, `td.py`, `web/studio_template.html` for consistency).
Acceptance: Helmholtz side-branches give sharp geometry-accurate transmission-loss notches at
target drone frequencies (100–150 Hz); all 6 E46 presets pass `tests/check_presets.py` with
realistic tonal differences between chambered, packed and straight-through designs.

## 1. Preset schema (`exhaust.<component>.topology`)

Any component that today is a linear stage chain (`resonator`, `muffler`, and optionally a new
`exhaust.mid_rear.topology`) may instead carry a directed graph. When `topology` is absent the
existing code path runs and its output must stay bit-identical (hash test).

```json
"muffler": {
  "enabled": true, "L": 1200, "width": 200, "height": 175,
  "inlet_d": 57.0, "outlet_d": 60.0,
  "topology": {
    "in": "m_in", "out": "m_out",
    "elements": [
      {"type": "duct", "a": "m_in", "b": "q1", "L": 150, "d": 57, "nseg": 2,
       "loss_a": 0.05, "loss_p": 1.2},
      {"type": "chamber", "a": "q1", "b": "q2", "L": 400,
       "width": 150, "height": 175, "nseg": 4, "loss_a": 0.1, "loss_p": 1.2,
       "baffle": "none" | "reversal"},
      {"type": "perforated", "a": "q2", "b": "q3", "L": 400, "d": 57, "nseg": 4,
       "porosity": 0.25, "hole_d": 3.0, "wall_mm": 1.0,
       "cavity": {"width": 150, "height": 175},
       "packing": {"loss_a": 4.0, "loss_p": 1.2}},
      {"type": "helmholtz", "at": "q1", "neck_L": 40, "neck_d": 30, "volume_L": 2.0,
       "loss": 0.0},
      {"type": "quarter_wave", "at": "q2", "L": 350, "d": 38, "nseg": 2,
       "loss_a": 0.1, "loss_p": 1.2}
    ]
  }
}
```

All lengths in mm, volumes in litres, diameters inner. Elements may occur in any order; the
builder resolves them by node name (arbitrary directed graph: parallel paths, series, dead-end
stubs, multiple `helmholtz`/`quarter_wave` at one node). `in`/`out` are the external ports: the
upstream pipe enters at `in`, the tailpipe junction leaves from `out` (for `muffler`, the
outlet still splits into `tailpipe.n_per_side` tails). A graph must be connected and every node
except `in`/`out` must have degree ≥ 1. Node names are local to the topology.

`baffle: "reversal"` (multi-pass chamber) is modelled as an expansion chamber with both ports on
the same end wall: area expansion (`Borda–Carnot` loss from `_res_ac`) + a 180° turn loss
`K = 1.0` + end correction on both ports; document it as an estimate, not a validated 3-D result.

## 2. Physics contracts (`physics.py` + `network.py`)

Every element becomes one or more `Edge`s in `AcousticNetwork`, so the existing node-admittance
assembly (`_network_admittance`), `compute_response`, `field_at_cells` keep working. Two new
edge kinds are required:

* **Lumped one-port shunt to a closed node** (`helmholtz`, perforate leak, `baffle` turn loss):
  a series impedance `Z(f)` between node `n` and a new dead-end node (dead-end node ⇒ U = 0 ⇒
  the edge is a shunt `1/Z(f)` at `n`). `Z(f)` returns complex `[Pa·s/m³]`.
* **Lumped two-port** for anything that is not a duct (optional; a series impedance edge is
  enough for the perforate coupling and the baffle loss).

Formulas to implement and cite (state measured/fitted/literature for each constant):

* **Helmholtz side branch**: `Z(f) = R + jωM + 1/(jωC)`, `M = ρ L_eff/S_n`,
  `L_eff = L_n + 1.7 a_n` (unflanged-neck end correction; document the flanged alternative),
  `C = V/(ρ c²)`, `ρ, c` from the local gas temperature at the branch node. Neck viscothermal
  resistance from the Kirchhoff boundary layer (`~ ρ c (k_n)^2 ...`, or the equivalent
  `R = sqrt(2 ρ μ ω) L_eff/(S_n a_n)` form; pick one, cite it). Optional nonlinear/orifice
  loss only if the `loss` key is given; default 0 (linear model).
* **Quarter-wave stub**: ordinary `duct` edge to a dead-end node (no new physics), with the
  existing `loss_a/loss_p` packing model.
* **Perforated core** (Sullivan & Crocker 1975 / Bies & Hansen). Split the element into `nseg`
  core duct cells. At each segment the core couples to an annular cavity duct (same length,
  area = cavity section − core area, closed at both ends, optional `packing` loss) through a
  distributed perforate impedance: specific transfer impedance per unit length
  `z_p(f) = (1/φ)[R + jωρ(t_w + 0.85 d_h)]`, with the standard flow term (grazing Mach number
  from the operating-point `mdot`) added only if you can cite it; segment shunt
  `Z_seg = z_p(f) / (π d_core · ℓ_seg)` (derive the area/perimeter normalisation carefully and
  say so). Document the sign/phase convention: positive `R`, inductive `jω` term.
* **Chamber**: existing `chamber` stage logic (area expansion, `diam_eq_rect`), plus optional
  parallel `core` (already in the code), plus `baffle: "reversal"` as above.

Constraints: all `Z(f)` must be vectorisable over frequencies (numpy complex arrays), causal and
passive (`Re Z ≥ 0` for `ω > 0`), and must work with the batched backend (`backend.py`) and the
linear solver's `edge_admittance` path. `edge_transfer_matrix` must handle the new edges so
`field_at_cells` (TD warm start) and `--solver linear` both work; `field_at_cells` may skip
lumped elements with a documented note.

## 3. Time-domain (`td.py`)

`build_td_grid` must accept a network with arbitrary graph edges: ducts → cells, dead-end nodes
closed (zero-flux wall), multi-way junctions via the existing 0-D junction rule. Lumped
one-ports get scalar ODE states per branch: neck mass flux `Q̇ = (p_node − p_cav − R Q)/M`,
cavity pressure `ṗ_cav = (ρ c²/V) Q` (the Helmholtz state), and the perforate leak uses the same
form with `R,L` from `Re/Im Z_p`; these states are advanced inside the RK2 stage and are included
in `U`-like state bookkeeping. If a topology contains an element that cannot be mapped with
fidelity (e.g. `baffle: "reversal"` in TD), `--solver td` must raise a clear error naming the
element rather than silently degrading. Linear-limit parity for a quarter-wave stub and a
Helmholtz branch vs the linear network: report numbers.

Also raise the TD harmonic extraction default `n_per_cycle` from 64 to 256 (updates the order
Nyquist from 32 to 128 orders at 6000 rpm; cost is negligible) and update the CLI help + tests.

## 4. Presets and provenance

Research real internals (sources already in `research/e46m3_exhaust_*.md` and public teardown
photos/threads; record every number with a source URL and label `[measured]/[estimate]/[fitted]`):
stock E46 M3 rear silencer (dual-inlet can, internal baffles/chambers, perforated pipes), the
resonator (straight-through perforated with packing), and the aftermarket variants. Update all 6
E46 presets (`stock`, `muffler_delete`, `cat_back`, `resonator_delete`, `sport`,
`straight_through_race`) so that chambered/packed/straight-through differences come from geometry
rather than `loss_a` placeholders where the geometry is known; keep `loss_a` only where it is
genuinely fitted and say so in the preset `note`.

Acceptance: `tests/check_presets.py` passes; ladder at 6000 rpm WOT stays ordered
(stock < resonator_delete < sport < cat_back < muffler_delete < straight_through_race in SPL),
and the Helmholtz-tuned resonator sits near the 100–150 Hz drone target (S54 firing order 6 at
~100 Hz at 1000 rpm; 150 Hz at 1500 rpm).

## 5. Studio JS mirror

`web/studio_template.html` must implement the same graph elements (`duct`, `chamber`,
`perforated`, `helmholtz`, `quarter_wave`) with the same formulas so `tests/test_js_parity.py`
stays within 0.15 dB tonal / 0.30 dB total; rebuild with `python3 web/build.py`.

## 6. Tests to add

`tests/test_muffler_graph.py`: (a) Helmholtz notch frequency vs the analytic
`f_H = (c/2π)√(S_n/(V L_eff))` within 2 % and V^{-1/2} shift; (b) quarter-wave stub notch at
`c/(4L)` within 2 %; (c) lossless expansion-chamber TL peak vs the analytic 1-D formula within
1 dB below the plane-wave limit; (d) reciprocity and passivity of every new element; (e) graph
builder errors (disconnected, dangling, unknown type); (f) non-topology presets bit-identical
(hash of the analyze JSON); (g) perforated core TL compared with a published curve for the same
geometry (state the source; if only digitised/estimated, label it); (h) TD parity for stub and
Helmholtz; (i) all 6 presets pass `check_presets`.

## 7. Branch 4 findings folded into Branch 5

1. **GPU frame batching + progress logging** (`td_torch.py`, `sweep.py`, `td.py`): stack the
   unique operating points of a sweep into `[F, n_cells]` tensors and advance them in one
   vectorised rhs/step (numpy 2-D and torch, `torch.compile` optional/guarded; per-frame
   `T0/c/rho`, valve waveforms, warm-start fields and lumped-branch states along dim 0; common
   `dt` or per-frame substep masks; early-converged frames frozen). CLI progress lines per frame
   (frame index, rpm/load, cycles, periodic residual, elapsed; stderr, flush). The single-frame
   path stays identical; linear path bit-identical. This container has torch 2.16.0+cpu and no
   CUDA: CPU timings measured, CUDA path stated as untested.
2. **Full audible bandwidth** (`td.py`, `sweep.py`, `__main__.py`): default `--td-n-per` 64 → 256
   (order Nyquist 32 → 128, 1.6 → 6.4 kHz at 6000 rpm) and `--td-direct-audio`: audio written
   directly from the time-domain tail pressure waveform (final periodic cycle, resampled to
   `--fs`, same far-field/radiation factor, `--spl-ref` scaling, noise/overrun mixing) instead of
   per-frame harmonic synthesis.
3. **Multi-pass mufflers, Helmholtz chambers, asymmetric headers** (`geometry.py`, `td.py`,
   `data/e46m3_*.json`): as §1–§4, plus `header.primary_L` (and `primary_d`) accept a 3-element
   per-primary list or `header.primary_spread_mm` (±15–35 mm, deterministic) so the two-bank
   cancellation at orders 3/9/12 … is broken as on a real header; muffler attenuation stays
   reactive-first (low-frequency 50–150 Hz loss from area expansions and side-branch reactance,
   packing `loss_a` only the ≥400 Hz dissipative term).
4. **Broadband & ambient radiation check** (`noise.py`, `td.py`): TD far-field uses ambient air
   density `ρ_ambient` in `p = ρ_ambient (dQ/dt)/(4π r)`; the broadband model uses the same
   radiation convention and observer slant distance as the tonal path (review finding C: tones
   4π free field, noise 2π half space and 1.0 m axial instead of 1.345 m slant); TD-path
   broadband scaling checked against the TD tonal level at 6000 rpm WOT and exposed as a
   labelled fitted knob if needed.


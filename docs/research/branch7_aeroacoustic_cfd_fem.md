# Branch 7 — `feat/3d-aeroacoustic-cfd-fem`: 3-D LES/LBM + FEM shell + BEM exterior above the plane-wave cutoff

Status: **design only, not started** (roadmap line in `docs/TODO.md`; parent Branch 6
`feat/vibroacoustic-pipe-shell` is also still roadmap). Roadmap text, verbatim:

> Objective: Achieve full 3-D multi-physics fidelity above the 1-D plane-wave cutoff
> (> 1.7-2.9 kHz). Target Files: `exhaustsim/cfd3d/` (new module), `assets/*.stl`,
> `exhaustsim/sweep.py`. Implementation: Implement a GPU-accelerated 3-D compressible Large
> Eddy Simulation (LES) or Lattice Boltzmann (LBM) aeroacoustic solver operating on 3-D CAD
> meshes of headers, merge collectors, and muffler internals. Couple the fluid boundary
> directly to a 3-D Finite Element (FEM) structural shell solver and a Boundary Element (BEM)
> exterior acoustic propagator around a 3-D vehicle underbody mesh. Acceptance Criteria:
> Resolves transverse acoustic modes above 3 kHz, direct turbulent eddy shedding at sharp
> bends/louvers, and 3-D underbody/bumper acoustic shielding without empirical noise_k or
> loss_a tuning constants.

Everything in this branch is **opt-in**: with `sim["cfd3d"]["enabled"] == false` (the default)
every existing code path — linear network, TD numpy, TD torch, `exterior.tail_factor` — must
stay bit-identical (hash test on `analyze` JSON, as in Branch 5 §1). This document is the
feasibility and compute budget; it fixes the numbers the implementation is judged against.

## 0. Verdict first

| Claim in the roadmap | Verdict from the arithmetic below |
|---|---|
| "plane-wave cutoff (1.7–2.9 kHz)" | **Not the pipes.** The muffler chamber (200 × 175 mm) cuts on at 1.16 kHz, (1,1) 1.75 kHz, (0,2) 2.64 kHz, (1,2) 2.88 kHz at 551 K — that *is* the 1.7–2.9 kHz band. The 57–80 mm pipes cut on at **3.39–4.75 kHz hot** (§1.1). 70 and 80 mm do not occur in any preset (max 64 mm). |
| "resolves transverse modes above 3 kHz" | Feasible for the chamber/resonator/cat, at 3–4 mm cells, on the 8 GB laptop. Not for a 57 mm pipe below 4.75 kHz — no transverse mode exists there to resolve. |
| "direct turbulent eddy shedding at sharp bends/louvers" | Only with a **wall-modelled** LES and only for the Strouhal-scale (large) eddies. 2 mm cells = 30 cells across the 60 mm bore, shear-layer scales of 4–8 mm. Wall-resolved LES (y⁺ = 1 → a 3.5 µm first cell, §2.6) is 3–4 orders of cells out of reach on 8 GB. |
| "3-D underbody/bumper shielding" | Feasible for a **rear-quarter sub-assembly** (≈ 2 m², 10 k elements, ≤ 4 kHz, 3.2 GB). The full 8 m² underbody at λ/6 at 4 kHz is 40 k elements = 25 GB dense — 3× over the card; needs FMM/ACA (not in the repo, not in numpy). |
| "without empirical noise_k or loss_a" | Achievable as a *replacement*: every fitted constant becomes a resolved field + a [literature] closed form (§6). But there is **no measured datum above 299 Hz in the repo** (§6.6), so the replacement can be validated only against analytic benchmarks and the single A-weighted D1 anchor. |
| CPU-only CI | Can verify numerics (dispersion, cut-on, conservation, SDF cell counts, a 2 k-element BEM, a 20-mode shell) — **cannot** run any flow case on real geometry. Numbers in §2.7. |

## 1. Physics contract — where the 1-D model dies

### 1.1 Cut-on arithmetic

For a rigid circular duct of diameter `D`, the first non-plane mode (m,n) = (1,1) has
`k_c a = j'_{1,1} = 1.8412`, so (identical to the invariant in
`docs/research/enginelab_realism_upgrade_v2.md` §3 and to JASA 158, 4560 eq. 7):

    f_c = 1.84118 · c / (2π a) = 1.84118 · c / (π D)

Two speeds of sound are in play and they differ by 1.9 %: the roadmap's 471 m/s is γ = 1.4 at
551 K; `physics.c_sound(551)` with the code's `GAMMA = 1.35` gives **462.1 m/s**. Ambient:
343 m/s (γ = 1.4, as `exterior.C_AIR`) vs 337.0 m/s (γ = 1.35). Both columns below, so the
table is unambiguous whichever one the reader's code uses.

| D (mm) | 37 primary | 54 | 56 collector | 57 mid | 60 tail | 64 sport | 70 | 80 | 98 shell | 120 cat |
|---|---|---|---|---|---|---|---|---|---|---|
| **551 K, c=471** | 7460 | 5112 | 4929 | 4843 | 4601 | 4313 | 3943 | 3450 | 2817 | 2300 |
| **551 K, c=462** | 7319 | 5015 | 4836 | 4751 | 4514 | 4231 | 3869 | 3385 | 2763 | 2257 |
| **293 K, c=343** | 5433 | 3723 | 3590 | 3527 | 3350 | 3141 | 2872 | 2513 | 2051 | 1675 |
| first *radial* (0,1), 3.8317·c/(πD), 551 K | 15526 | 10638 | 10258 | 10078 | 9574 | 8976 | 8207 | 7181 | 5862 | 4787 |

Diameters are the preset values ([measured-model]: `data/e46m3_*.json`); 70/80 mm are
**hypothetical** — no preset has a duct above 64 mm, so those two rows exist only because the
roadmap names them, and a 3-D case for them would first need a preset that has the geometry.

**Rectangular chamber** (muffler `width 200`, `height 175`, fluid `f = (c/2)√((m/W)²+(n/H)²)`),
at 551 K:

| mode | (1,0) | (0,1) | (1,1) | (2,0) | (0,2) | (2,1) | (1,2) |
|---|---|---|---|---|---|---|---|
| c=471 | 1178 | 1346 | **1788** | 2355 | **2691** | **2712** | **2938** |
| c=462 | 1155 | 1320 | **1754** | 2310 | **2640** | **2661** | **2882** |
| c=343 | 858 | 980 | 1302 | 1715 | 1960 | 1975 | 2139 |

Other cut-ons that sit in or near the roadmap band:
annular cavity gap of the resonator (98 mm shell, 57 mm core → h = 20.5 mm), radial quarter-wave
`c/4h` = **5744 Hz hot / 4183 Hz cold** (the preset `note` already quotes 4110 Hz at 293 K);
twin-tailpair pitch `y_pitch = 0.14 m`, `c/2·0.14` = **1682 Hz hot / 1225 Hz cold** — the
antisymmetric mode of the two pipes on one side.

### 1.2 Checking the roadmap's "1.7–2.9 kHz"

Three readings, all computable, and only one of them is right:

1. **57–80 mm pipes at 551 K: 3.39–4.75 kHz.** Not 1.7–2.9. The roadmap band is *below* the
   true pipe cut-on, so the roadmap is conservative there — a 3-D pipe model is not needed
   until 4.5 kHz at 60 mm.
2. **The band is what you get if `D` is substituted for the radius**: `1.841·c/(2πD)` at 471 K
   gives 1.73 kHz (80 mm) … 2.42 kHz (57 mm), and 2.94 kHz at 47 mm. That is the likely origin
   of the number: a factor-2 slip in the same formula. It is wrong by 2× in the unsafe
   direction (it claims 1-D dies early).
3. **The band is the muffler chamber**: (1,1) 1.75, (2,0) 2.31, (0,2) 2.64, (2,1) 2.66,
   (1,2) 2.88 kHz at 551 K. Five successive transverse modes fall inside 1.7–2.9 kHz. This is
   the only reading that reproduces the band *and* is physically the place where 1-D fails
   first — the 200 × 175 mm can is the largest cross-section in the system.

**Conclusion to put in the roadmap:** rewrite the cutoff line as "chamber transverse modes from
1.2 kHz ((1,0)) / 1.75 kHz ((1,1)); cat body 2.26 kHz; resonator shell 2.76 kHz; 60 mm tailpipe
4.5 kHz; 57 mm mid pipe 4.75 kHz — all at 551 K". The 1.7–2.9 kHz figure happens to be the
muffler's band and should be attributed to it, not to a pipe diameter.

### 1.3 Which regions are full 3-D

| Region | volume (fluid) | first cut-on (551 K) | asymmetric exciter present | 3-D required from |
|---|---|---|---|---|
| 3 × 37 mm primaries | 1.02 L | 7.3 kHz | header length spread ±20 mm, merge angle | above ~6 kHz only — skip in Phases 1–4 |
| merge collector 56 × 120 mm | 0.30 L | 4.8 kHz | **3-into-1, off-axis** | above ~1.5 kHz as a *source* region (transverse content exists below cut-on as evanescent, and is regenerated at the junction) |
| h-pipe 57 mm T-junction | 0.20 L | 4.75 kHz | 90° T | as a source region |
| cat 120 × 260 mm (×2) | 5.9 L gross | **2.26 kHz** | monolith channels (porous) | above 1.7 kHz |
| resonator 98 mm shell, 2 × 57 cores | 1.74 L gross | **2.76 kHz** | two cores side-by-side, 0.22 porosity | above 2 kHz |
| **muffler can 1.2 × 0.2 × 0.175** | 42 L gross | **1.16 kHz (1,0) / 1.75 (1,1)** | baffle reversal, 180° bend, off-centre perforate, 4 tips | **above 1.2 kHz — this is the 3-D region** |
| 4 × 60 mm tailpipes | 1.81 L | 4.51 kHz | exit radiation, 0.14 m pair | always for the *exterior* (mouth radiation is 3-D at any frequency) |
| vehicle underbody / bumper | — | — | — | always (exterior scattering) |

The rule the implementation must encode: a module gets `cfd3d` when
`f_max_claimed > 0.8 · f_c(module)`; below that the plane-wave solution is used and the 3-D
result must agree with it (Phase 1 test).

### 1.4 The 1-D → 3-D handover: characteristic boundary conditions

The coupling is at a *plane cross-section* in a straight run of pipe, and it is a
characteristic (impedance) condition on the 3-D boundary, not a prescribed pressure:

* **Inflow (3-D inlet)** — prescribe the incoming acoustic characteristic from the 1-D state,
  i.e. the plane-wave transfer condition `p_3D = p_1D + Z_c (u_n,3D − u_1D)` with
  `Z_c = ρ c` evaluated at the node temperature; equivalently in LODI/NSBC form
  (Poinsot & Lele 1992, `L_1` set so that the incoming `p'` amplitude equals the 1-D one) with
  the entropy and the two transverse velocity characteristics also taken from the 1-D state
  (uniform in the cross-section). This is non-reflecting for the outgoing 3-D waves and
  reproduces the 1-D incident wave exactly when the field is plane.
* **Outflow (3-D outlet into the next 1-D element)** — characteristic condition with the
  incoming `L_1` taken from the downstream 1-D element's admittance; the 3-D result is fed back
  to the 1-D solver only as the *area-averaged* (m = 0) pressure and volume flux.
* **Two-way coupling** — a fixed-point iteration on the cycle, not a time-accurate co-simulation:
  run 1-D over the cycle with the current 3-D interface waveform as the terminal impedance,
  run the 3-D module to a periodic state with that 1-D waveform at the inlet, return the
  interface waveform, repeat. Converges in 2–4 iterations (the interface reflection coefficient
  is small because both sides are the same duct); stop at `‖Δp‖/‖p‖ < 1e-3`. One-way
  (1-D → 3-D, no return) is the Phase 1 default and must be flagged in the output JSON.
* **Placement rules** — the interface plane must be (i) ≥ 3D straight, (ii) ≥ 3D away from any
  geometric discontinuity (so evanescent modes have decayed: at 4 kHz the slowest evanescent
  decay length is `1/√(k_c²−k²)`; at `k_c` 4.75 kHz and f = 4 kHz that is 1/(√(k_c²-k²)) ≈
  0.10 m, so 3D = 0.18 m suffices), and (iii) not on a cut-on mode of the larger side.
* **Mode projection at the interface** — the 3-D pressure on the interface is decomposed into
  an azimuthal Fourier series `p_m(y,z)` (m = 0,1,2,…) so that the 1-D hand-over uses only
  m = 0 and the transverse content is *measured* rather than discarded. This is the instrument
  for the Phase 2 acceptance test.

---

## 2. Solver choice and grid budget

### 2.1 Choice: D3Q19 weakly-compressible LBM, TRT collision, WALE SGS, isothermal

**Chosen: 3-D Lattice Boltzmann, D3Q19, two-relaxation-time collision (magic parameter
Λ = 3/16, the standard aeroacoustic choice: free bulk viscosity, low acoustic damping),
WALE sub-grid model on the relaxation times, implicit mid-grid bounce-back on cut-cell
surfaces with a fraction `φ`, isothermal (one speed of sound per module, see below).**

Why not the alternatives, with the numbers:

*Bandwidth is the binding constraint, not flops.* D3Q19 needs `19·2·4 + 16 = 168 B/cell` in
fp32 (92 B/cell in-place). A 3-D MUSCL/HLLC LES needs ≈ 200 B/cell for 5 conservative
variables in RK2 plus gradients. On this card (384 GB/s, §2.4) both routes saturate at
≈ 2 G cell-steps/s. LBM therefore wins on the two things that matter here — **least memory
per cell** and **no Riemann solver to write, verify and guard in three dimensions** (the
repo has a 5-equation HLLC in 1-D only, no 3-D flux code anywhere). MLUPS numbers for this
class of GPU are published and reproducible (FluidX3D benchmark table, §7).
*Why not compressible FV LES as the primary:* temperature. The full 5-equation system handles
the 551→900 K gradient natively; LBM at D3Q19 is isothermal. We accept that for Phase 1–3
because (i) the acoustic *cut-on* depends on c(x) only, and a module-constant c from the 1-D
node temperature is what the 1-D model already uses (551 K at the rear silencer, 690 K at the
resonator at 6000 rpm WOT, per the preset notes), with a declared ±10 % c error inside a
module; (ii) entropy modes and hot-jet mixing noise above 4 kHz are **out of scope** and must
be listed as such. Revisit only if a case needs Ma > 0.3 or a resolved entropy field.
*Why not thermal LBM:* double-distribution LBM with variable c needs a stretched lattice (the
streaming links change length) which destroys the simple kernel; it is a Phase 5 item at best.
*Why not a commercial/embedded solver:* no new dependency (`numpy`, `scipy`, `torch` optional
only — README §2). `trimesh`, `gmsh`, `skimage`, `numba`, `h5py` are all **not installed**
(checked) and none may become a hard requirement.

Design point: Ma ≈ 0.15 in the primaries at 6000 rpm WOT (≈ 70–90 m/s, c ≈ 620 m/s at 1000 K)
→ lattice velocity `u_lat = Ma/√3 ≈ 0.09`, comfortably inside D3Q19 stability (u_lat < 0.2).
Pulsation amplitude in-duct ≈ 1–2 kPa on 101 kPa (Δρ/ρ ≈ 1.5 %): the "weakly compressible"
approximation is being asked for 1.5 % density variation, which is the regime LBM is good at.

### 2.2 Cells

Cell count = `1.35 · V_fluid / dx³` (the 1.35 is the cut-cell/staircase waste for a 57–60 mm
bore in a Cartesian grid ≈ 1.27 and a boxy can ≈ 1.05, plus the sponge; `[estimated]`).

| Geometry | fluid volume | 5 mm | 4 mm | 3 mm | 2 mm |
|---|---|---|---|---|---|
| manifold module (3 primaries + collector + 2×550 mm pipes) | 4.12 L | 45 k | 87 k | 206 k | 695 k |
| reduced chamber (400 × 150 × 175 mm — Phase 2 rig) | 10.5 L | 114 k | 221 k | 525 k | 1.77 M |
| **muffler module** (can + 1.0 m of 60 mm duct — the reference budget case) | 44.8 L | 484 k | 946 k | **2.24 M** | **7.6 M** |
| whole system (headers + cats + mid + resonator + can + 4 tails) | 60.9 L | 658 k | 1.28 M | 3.05 M | 10.3 M |

Volumes are computed from the preset dimensions (`e46m3_stock.json`); the cat monolith and the
muffler packing are counted at *gross* volume but are **not** resolved — see §2.2 note.

*Unresolved, by construction:* (a) the 3 mm perforate holes (would need dx ≤ 1 mm → 60 M cells
for the module) — handled as a Robin impedance BC on the core wall reusing
`physics.perforate_specific_impedance`; (b) the glass-fibre packing — a Brinkman/Darcy drag
term per cell with `σ` from the material data (§6), not a mesh; (c) the cat monolith —
porous, same treatment; (d) the acoustic boundary layer, 0.2 mm at 1 kHz — a wall impedance
BC (§6), never a mesh.

### 2.3 Timestep, CFL, sampling — the arithmetic

LBM sets `dt` by mapping the lattice speed of sound `c_s = 1/√3` onto the physical `c`:

    dt = dx / (√3 · c)       (c = 462.1 m/s at 551 K)

so the lattice Mach is `u_lat = u/(√3 c) = Ma/√3` and the only stability limits are u_lat and
the TRT/SGS viscosity positivity — there is no separate CFL number to tune. The explicit-FV
alternative `dt = CFL·dx/(|u|+c)` with CFL 0.5 lands 25 % *below* the LBM dt at the same dx,
so the two routes agree on the budget to within 25 % — the tables below are route-independent.

| dx | dt = dx/(√3·462) | steps per sim-second | lattice u (Ma 0.15) | steps per 40 kHz output sample |
|---|---|---|---|---|
| 5 mm | 6.25 µs | 160 000 | 0.087 | 4 (exact) |
| 4 mm | 5.00 µs | 200 000 | 0.087 | 5 (exact) |
| 3 mm | 3.75 µs | 267 000 | 0.087 | 6.67 → run 7 = 38.1 kHz |
| 2 mm | 2.50 µs | 400 000 | 0.087 | 16 (exact) |

**Sampling.** The requirement is 20–40 kHz *output*; the native rate is 160–400 kHz and the
output is a decimation (integer at 5/4/2 mm, 38.1 kHz at 3 mm). 40 kHz gives a 20 kHz Nyquist
against a claimed band of ≤ 6–8 kHz: 2.5× margin. **Dispersion**: at 4 mm the acoustic
wavelength is 116 mm at 4 kHz = 29 cells, 77 mm at 6 kHz = 19 cells; second-order LBM phase
error at 19 cells/λ is ≈ 0.9 % in phase speed, i.e. 0.9 % in the apparent cut-on frequency.
That is inside the ±10 % c-error already declared and is the reason 4 mm is the default and
3 mm the "fidelity" setting.

### 2.4 Throughput, memory, wall clock (RTX 5070 Laptop 8 GB, CUDA 12.8)

Hardware (`[literature]`, §7): 4608 CUDA cores, 23.2 TFLOP/s fp32, 8 GB GDDR7, **384 GB/s**
(notebookcheck quotes 512 GB/s — take 384). Published D3Q19 throughput on this class of GPU,
fp32, in-place streaming: 5.2–5.8 MLUPS per GB/s of bandwidth (RTX 4090 5624 MLUPS at
1008 GB/s; RTX 2080 Ti 3194 at 616; RTX 3090 Ti 5717 at 1008) → **≈ 2 000 MLUPS ceiling**
with a hand-tuned kernel, at 85 % of bandwidth. Our own reference path is a PyTorch mirror
(`torch` is already an optional dep, td_torch.py precedent): PyTorch eager does 19 separate
elementwise kernels per step instead of one fused sweep, so it will land **1–2 orders below**
the ceiling. Budget on three throughputs: 50 and 200 MLUPS (PyTorch, `[estimated]`) and
2000 MLUPS (Triton/custom kernel, `[estimated]` from the published bandwidth scaling).

Memory per cell (fp32): 92 B in-place (one population + 4 macro), 168 B two-population,
**276 B PyTorch working set** (three live 19-component tensors) → **8 GB card ⇒ ≈ 14 M cells
in PyTorch, ≈ 43 M cells in a fused in-place kernel** (4 GB working set, leaving room for
the display).

Wall clock per **0.3 s of simulated time** (15 firing cycles at 6000 rpm; see §2.5) for the
muffler module:

| dx | cells | LU per 0.3 s | 2000 MLUPS | 200 MLUPS | 50 MLUPS | 0.8 MLUPS (CPU) |
|---|---|---|---|---|---|---|
| 5 mm | 484 k | 2.3 × 10¹⁰ | **12 s** | 116 s | 465 s | 8 h |
| 4 mm | 946 k | 5.7 × 10¹⁰ | **28 s** | 284 s | 19 min | 20 h |
| 3 mm | 2.24 M | 1.8 × 10¹¹ | **90 s** | 15 min | 60 min | 62 h |
| 2 mm | 7.6 M | 9.1 × 10¹¹ | **7.6 min** | 76 min | 5.1 h | 316 h |

Memory at those four sizes (in-place / two-population / PyTorch): 45/81/133 MB,
87/160/262 MB, 206/376/618 MB, 700/1277/2098 MB.

Reading: **3 mm on the muffler module is 90 s per operating point** at the tuned-kernel
ceiling and ~1 h on the PyTorch path; **2 mm is the 8 GB ceiling for this geometry**
(7.6 M cells, 2.1 GB in PyTorch) and buys 30 cells across the bore, the LES minimum. A whole-system
2 mm run (10.3 M, 2.8 GB) also fits. A 60 mm-pipe transverse-mode study therefore costs
**minutes per operating point**, not hours — the budget is not the blocker; the *measured
anchor* is (§6.6).

Measured on *this* container (CPU, 16 cores, torch 2.16.0+cpu, 64³ grid, `np.roll` streaming,
BGK, fp32) — `[measured]`: **0.8 MLUPS** (numpy fp64 0.7, torch fp32 0.8, torch fp64 0.2).
A 32³ grid for 100 steps = 4.1 s. That number sets the CPU CI budget in §2.7.

### 2.5 Initialisation: periodic steady state (phase-averaged / DTW)

The 1-D TD solver already reaches a periodic state by cycle iteration and has a warm start
(`field_at_cells`, `test_td_warm_start.py`); reuse that idea rather than cold-starting:

1. **Cycle-0 initial field**: initialise ρ = p_1D(x)/(R T(x)), u = u_1D(x) from
   `network.field_at_cells` evaluated on the 3-D cut-cell centres (the same function that
   seeds the TD warm start), v = w = 0, and `ν_t` from the WALE model at that field. Cost: one
   numpy evaluation, no run.
2. **Spin-up**: run 3 cycles at the target operating point before any recording. The slowest
   transient is the *chamber* resonance decay: with Q ≈ 10–20 a 137 Hz mode decays in
   `Q/(πf)` ≈ 25–50 ms = 1.3–2.5 cycles; the system's slowest acoustic loop (header → tail,
   4 m round trip at 462 m/s = 8.7 ms) settles in < 1 cycle. 3 cycles is ≥ 2 e-folds of
   margin for everything except a very high-Q Helmholtz branch, hence step 3.
3. **Periodic convergence gate**: iterate cycles until
   `‖p_cycle − p_cycle−1‖_rms / ‖p‖_rms < 1e-3` on the interface probes, max 12 cycles at
   6000 rpm (0.24 s). Report the achieved residual in the JSON. Refuse a result that has not
   converged rather than silently returning the last cycle (house rule from Branch 5 §3).
4. **Phase averaging**: for an operating point whose *forcing* is phase-locked (the firing
   order), average over the final 5 cycles in the stator frame → the deterministic tonal
   content; the residual (single-cycle minus phase-mean) is the resolved turbulent
   contribution. This split is exactly the 3-D analogue of the `noise_k` broadband term (§6)
   and is the number that replaces it.
5. **DTW**: for comparing *time series* between the 3-D result and the 1-D waveform (different
   periods because the 1-D cycle is resampled to the harmonic grid), align on the firing-order
   phase by DTW — it is a diagnostic, not part of the solve.

Sampling record: the last 5 cycles at 40 kHz = 0.1 s = 4 000 samples per probe, FFT with a
Hann window → 10 Hz resolution at 50 Hz cycle rate; 200-order bandwidth at 6 kHz.

### 2.6 What the 8 GB card cannot do (and what it can)

* **Wall-resolved LES**: at 551 K, ν ≈ 1.0 × 10⁻⁴ m²/s (ρ 0.64, μ 3e-5 at 551 K → ν = 4.7e-5;
  take 5 × 10⁻⁵); `u_τ ≈ 0.05 U ≈ 3.5 m/s` at 70 m/s → y⁺ = 1 is **y = 3.5 µm**. Even a
  wall-function grid with the first cell at y⁺ = 30 is 0.2 mm; the boundary layer is ~ 5 mm.
  Not possible by 3 decades of cells. **WMLES (Spalding/log law wall model, `[literature]`)
  is mandatory**, and the acoustic wall loss comes from the Kirchhoff impedance BC, not from
  the grid.
* **Broadband spectrum to 10 kHz**: 4 mm cells at 6 kHz is 19 cells/λ (0.9 % phase error),
  acceptable for tonal work; a *broadband* spectrum with 100 spectra averages needs 50–100
  cycles = 10–20× the budget above → hours at 2–3 mm. Phase 4 only, once the tonal path works.
* **Full underbody BEM** at 4 kHz: 40 k elements, 25 GB dense (§3.3).
* **A sweep**: 30 rpm × load points × 15 min = 7.5 h at 2 mm PyTorch; 2 positions per day. The
  3-D path is a *design tool for specific points*, not a sweep engine — `sweep.py` integration
  must call it for the ≤ 5 points that matter and interpolate the rest.

### 2.7 CPU-only CI budget (what can actually be tested)

`[measured]` 0.8 MLUPS, 16 cores. A 3-D job of 32³ = 32 768 cells at 100 steps = 4.1 s; 48³
at 200 steps = 66 s. On that base:

| test | cells | steps | CI time | feasible? |
|---|---|---|---|---|
| dispersion / phase speed in a periodic box (FFT) | 32³ | 100 | 4 s | **yes** |
| standing-wave eigenfrequency in a box vs analytic k | 48³ | 200 | 66 s | yes (one) |
| Taylor–Green vortex decay (viscous, analytic) | 32³ | 400 | 16 s | yes |
| mass/momentum/energy conservation | 32³ | 200 | 8 s | yes |
| SDF → cell count / volume fraction (no solve) | — | — | < 1 s | yes |
| 1-D ↔ 3-D coupling with a mocked plane wave (2-D slice) | 64×64 | 100 | 1 s | yes |
| BEM, 2 000 elements × 50 frequencies | — | — | ~3 s | yes |
| shell FEM, 15 k DOF, 20 modes | — | — | ~10 s | yes |
| **reduced chamber + flow, 4 mm, 0.3 s** | 221 k | 60 k | **4.6 h** | **no** |
| **muffler module, 4 mm, 0.3 s** | 946 k | 60 k | **20 h** | **no** |
| **BEM, 10 k elements × 200 freq** | — | — | **23 min** | no (mark slow, `-m slow`) |

CI therefore guards *numerics and interfaces*; every statement about real geometry or a real
flow is a `pytest.mark.slow` / GPU-gated test that reports "skipped: no CUDA" (`-m "not slow"`
stays green). This is the same pattern as `test_td_torch.py` (guarded torch import, parity
only).

---

## 3. FEM shell, BEM exterior, and the mic model

### 3.1 The chain (one-way, frequency domain)

    LBM (time domain)  →  p_wall(x,t), p_interface(x,t)
        ↓ FFT (0.1 s, 10 Hz bins)
    FEM shell (freq domain)   (K − ω²M + iωC) w = f_int(ω) + p_fluid·n
        ↓ normal velocity v_n = iω w
    BEM exterior (freq domain)  incident (FW-H) + scattered (BEM) on the underbody
        ↓ Green's function to sim.mic
    exterior.far_field_from_bem(f)   ← drop-in replacement for tail_factor(f)

Each stage is decoupled in time (a *sequential* multiphysics chain, not a co-simulation),
which is the only thing that is affordable: the LBM is 200 k steps/s, the shell responds at
1–4 kHz, the BEM is per-frequency. The one concession is that the interior pressure must be
*phase-averaged over the last 5 cycles* before the FFT, otherwise the shell sees a noisy load.

### 3.2 FEM shell

Model: the muffler can as a 1 mm steel shell (`muffler.wall = 1.0`, `[measured-model]` from
`docs/provenance.md` row "Shell wall"), 0.97 m² of surface, 10 mm elements → **9 700 shell
elements**, 6 DOF/node → ≈ 58 k DOF. Material E = 210 GPa, ν = 0.3, ρ = 7850 kg/m³
`[literature]`.

* Bending stiffness `D = Eh³/(12(1−ν²)) = 19.2 N·m`, `ρh = 7.85 kg/m²`.
* First simply-supported 200 × 175 mm panel mode: `f₁₁ = (π/2)√(D/ρh)·(1/W² + 1/H²)
  = 142 Hz` `[estimated, analytic]` — **inside the 100–150 Hz drone band and within 4 % of
  the muffler Helmholtz branch (137 Hz at 293 K)**. This is the reason the FEM shell exists at
  all: a 1 mm wall is not rigid at the drone frequency, and wall compliance moves the velocity
  of sound in the cavity and therefore the notch. It is *not* a radiation problem — the mass
  law TL is 36 dB at 1 kHz, 48 dB at 4 kHz, and coincidence is at ≈ 12 kHz, so the can wall
  radiates poorly and the 3-D far field is dominated by the four tips.
* Mode count below 4 kHz: `A k_B²/4π` with `k_B = 127 rad/m` → **≈ 1 240 modes** (flat plate;
  the real can has stiffening beads and ribs, so fewer — do not use that number as a target).
  Truncate to ≤ 2 kHz (≈ 310 modes) for the coupled solve and say so.
* Cost: 58 k DOF, shift-invert Lanczos (`scipy.sparse.linalg.eigsh` + `splu`), bandwidth
  ≈ 250 → fill ≈ 15 M entries, ≈ 0.3–0.6 GB `[estimated]`; **cache the modal basis to
  `out/cfd3d/<geometry_hash>_modes.npz`** (`h5py` is not installed) and reuse. Forced response
  per frequency is then a 310-mode sum — milliseconds.
* Dependency: **Branch 6** (`feat/vibroacoustic-pipe-shell`) owns the shell model. Branch 7
  must *call* it if it is a 3-D model, and only adds `cfd3d/fem_shell.py` if Branch 6 stops at
  an analytical conical shell. Do not build two shell models.

### 3.3 BEM exterior

Formulation: incident + scattered. The incident field at the scatterer comes from the FW-H
surface (a permeable box around the four tailpipe tips, §3.4), the scatterer is the rear
geometry treated as acoustically rigid (`∂p/∂n = 0`), the ground is the existing Miki
impedance applied as a surface admittance on a ground patch *or*, cheaper and consistent with
`exterior.py`, the half-space Green's function with the source image and the existing
`ground_Q(f, σ, r₂, cos_g)` factor on the image term (`sim.ground.sigma = 2.0e7` `[measured]`).
The latter reuses code that is already validated (Branch 3 acceptance) — take it.

Element size ≤ λ/6 at the top frequency: 14 mm at 4 kHz, 29 mm at 2 kHz. Underbody/bumper
area and element count:

| scatterer | area | λ/6 size | elements | dense matrix (complex128) | fits 8 GB? |
|---|---|---|---|---|---|
| rear quarter (valance + bumper + floor patch) to 4 kHz | 2.0 m² | 14 mm | 10 200 | 1.6 GB (+ LU copy → 3.2 GB) | **yes** |
| full underbody + sides to 2 kHz | 8.0 m² | 29 mm | 10 000 | 1.6 GB | yes |
| full underbody to 4 kHz | 8.0 m² | 14 mm | 40 000 | 25.6 GB | **no** (needs FM-BEM) |

Cost per frequency, dense LU: `N³/3` complex flops; for N = 10 200 that is 3.5 × 10¹¹ flops →
≈ 7 s at 50 GFLOP/s (LAPACK, 16 cores) `[estimated]` → 200 frequencies ≈ **23 min**. For
N = 2 000: 2.7 × 10⁹ → 0.05 s → 50 frequencies ≈ 3 s (CI-feasible, §2.7). Above ~10 k elements
the only route is FMM/ACA, which is a research code with no numpy implementation — **out of
scope; state it**.

### 3.4 FW-H for the tailpipe near field

The LBM domain cannot contain the vehicle, so the far field outside the tailpipe needs a
hybrid step: an **Ffowcs Williams–Hawkings permeable surface** on a box surrounding the four
tips, `[literature]`. The Lighthill tensor `T_ij = ρu_iu_j + (p − c²ρ)δ_ij` is evaluated on the
surface from the resolved field, and the four tips are, per `docs/validation.md` §4, a
**1.36 m-wide coherent array** whose coherent sum exceeds the power sum by +5.0 dB at order 3
and +2.9 dB at order 6 at the 1 m/42° mic — a 3-D effect the 1-D per-tail `comb` only partly
captures. This is a good reason to do Branch 7 at all, and it makes the cross-tail coherence
an acceptance quantity (Phase 4).

### 3.5 Where it plugs into `exterior.py`

Add one function, keep the old one:

    far_field_from_bem(freqs, mic, sim, bem) -> complex ndarray, same shape as tail_factor()

* Inputs: `sim["mic"]` (`dist 1.0`, `offset 0.9`, `height 0.35` → slant 1.345 m, 42°),
  `sim["ground"]` (Miki, σ), the BEM solve at the same frequencies.
* Output: the complex multiplier that replaces `tail_factor(freqs, tail, sim)` in
  `compute_response`'s far-field factor, so A-weighting, `--spl-ref`, `noise/overrun` mixing,
  `dba` and the studio JS path are **untouched**.
* Selection: `sim["cfd3d"]["bem"] = "assets/e46_underbody_rear.stl"` → BEM path; absent →
  `tail_factor`, bit-identical (hash test). The per-tail `D1 + Q·(r1/r2)·D2·e^{-ik(r2−r1)}`
  direct+image structure is *replaced* by the BEM Green's function (which contains both), so
  the two must not be multiplied together.
* Ground: keep the `Q` factor on the image term only; do not double-count it in the BEM
  Green's function (document the choice in the docstring; `exterior.py` has a whole
  "Sign conventions" block for exactly this trap and it must be extended, not duplicated).

---

## 4. Mesh route: preset JSON → `assets/*.stl`

### 4.1 What exists now

**`assets/` does not exist.** There is no STL, no CAD, no mesh, no vehicle geometry, and no
mesh library (`trimesh`, `gmsh`, `meshio`, `pyvista`, `skimage` all absent). The only
vehicle-referenced numbers in the repo are in the presets: tailpipe tips at `y_tip 0.68`,
`z_tip 0.35`, `y_pitch 0.14`, and the mic at 1.0 m / 0.9 m offset / 0.35 m height. **The
underbody mesh is a new asset that cannot be derived from anything in the repository** — it
must be authored as a documented parametric generic rear end, and labelled `[estimate]`
(no E46 CAD, no measurement). This is the single largest scope risk in the branch (§8).

### 4.2 Exhaust geometry: analytic SDF, no mesh needed

The `topology` graph already carries the semantic solids: `duct`(L, d) → cylinder;
`chamber`(L, width, height) → box; `perforated`(d, cavity, hole_d, wall_mm) → cylinder inside
a box; `helmholtz`(neck_L, neck_d, volume_L) → cylinder + box; `baffle: "reversal"` → the
chamber is split by an internal wall with a 180° return. So the fluid domain is a **CSG tree
of analytic primitives** (`∪`, `∩`, `¬`), and the exact signed distance is available in closed
form per primitive — no marching cubes, no STL, no dependency:

    sdf.py:  preset → SDF(x,y,z)  (numpy, vectorised)
    grid.py: SDF → φ per cell = volume fraction from 4×4×4 sub-samples (cut-cell)
             → also records the wall-normal and the distance to the wall

That gives sub-cell geometry accuracy (a 57 mm bore in a 4 mm grid has a 0.6 % area error at
4×4×4 sub-sampling) and, more importantly, **exact cut-on frequencies** despite the staircase
— which is what the Phase 2 test needs. STL is *not* on the path for Phases 1–3.

### 4.3 `assets/*.stl` — what it is for, and its contract

STL is needed only where an external surface is the geometry: the BEM scatterer (Phase 4) and
the FEM shell mid-surface. Both are *surfaces*, and both are parametric for the exhaust (plane
panels of the can, cylinders of the pipes) → a direct triangulation generator, ~100 lines of
numpy, and an STL writer is 80-byte header + 50 bytes/triangle (binary) — no library.

Contract if the roadmap insists on `assets/*.stl`:
`assets/` — binary STL, **millimetres**, vehicle frame (x aft, y lateral, z up), origin at
the rear axle centreline, watertight per body, no internal faces, outward normals; file naming
`e46_underbody_rear.stl`, `e46_muffler_shell.stl`; each file has a sidecar `.json` with the
provenance label, area, triangle count and the source of every dimension (`assets/README.md`).
Acceptance: closed-surface check (every edge shared by exactly 2 triangles), area within 5 %
of the analytic value, and a `git`-tracked checksum.

---

## 5. Staged delivery with numeric acceptance tests

Every phase ends with a **gate**: the tests below must pass before the next phase starts.
"GPU" = needs CUDA; "CI" = runs in the default `pytest` on CPU.

### Phase 1 — 3-D manifold only, validated against 1-D below the cutoff (~3 weeks, GPU for the flow cases)

Geometry: manifold module (4.12 L, 87 k cells at 4 mm — the cheapest real case).

| test | gate | runs |
|---|---|---|
| 1.1 cut-cell volume | SDF cell sum for the manifold = 4.12 L ± 3 % at 4 mm; 57 mm bore area ± 1 % | CI |
| 1.2 straight-duct consistency | 57 mm × 1 m pipe, plane-wave drive, 100 Hz–2 kHz: phase error ≤ 1 % per wavelength (≤ 2° / 0.5 m), attenuation within 10 % of the Kirchhoff α | GPU (or 2-D CI) |
| 1.3 dispersion | periodic box: phase speed error ≤ 1 % at 20 cells/λ | **CI** |
| 1.4 evanescent decay | azimuthal dipole below f_c: (1,1) amplitude decays as exp(−√(k_c²−k²)·z) over 3 radii, ±15 % | GPU |
| 1.5 **1-D parity below cutoff** | merge-collector reflection \|R\|(f) vs the linear `network` result at the 1st–6th orders (100–600 Hz): \|Δ\|R\|\| ≤ 0.05, phase ≤ 10°, mean Δp ≤ 10 % | GPU |
| 1.6 conservation | no flow, rigid walls: acoustic energy conserved ±2 % over 0.1 s; mass flux balance ±0.1 % | **CI** |
| 1.7 periodicity | cycle residual < 1e-3 within 6 cycles at 6000 rpm WOT; reported in JSON | GPU |
| 1.8 TGV | Taylor–Green 32³ 400 steps: kinetic-energy decay vs the analytic viscous curve ≤ 2 % | **CI** |
| 1.9 torch/numpy parity | `cfd3d/lbm.py` vs `lbm_torch.py` on 32³, 50 steps: max \|Δu\| ≤ 1e-6 (fp64) | **CI** |

Gate: 1.3, 1.6, 1.8, 1.9 green on CI; 1.2, 1.5 green on the laptop. **Nothing about transverse
modes in Phase 1** — this phase is "the 3-D solver agrees with 1-D where 1-D is right".

### Phase 2 — transverse-mode excitation (~3 weeks; GPU only for the physics)

Rig: the reduced chamber (400 × 150 × 175 mm, 221 k cells at 4 mm) with a single off-centre
57 mm inlet (asymmetric, so m = 1 exists) and a 3 mm-wide slot or an azimuthal dipole at the
inlet plane. This is where the cut-on table in §1.1 stops being decorative.

| test | gate | runs |
|---|---|---|
| 2.1 cut-on frequency | m = 1 amplitude vs frequency: 50 % amplitude point at f_c = 1.75 kHz (4 mm grid) ± 5 %; no m = 1 above the cut-on by more than ±8 % | GPU |
| 2.2 dispersion above cut-on | axial wavenumber k_z of the (1,1) mode vs √(k² − k_c²): ≤ 3 % in the 2–4 kHz band | GPU |
| 2.3 chamber TL vs 1-D | transmission loss of the chamber, 1 kHz–4 kHz: 1-D is *expected to fail* here; record the deviation and show it grows above 1.2 kHz (no pass/fail — this is the evidence for the branch) | GPU |
| 2.4 mode content of the real can | m = 0,1,2 azimuthal energies at the chamber outlet plane; report the m = 1 share at order 6 (300 Hz) and at 1.8 kHz | GPU |
| 2.5 grid convergence | (1,1) frequency within 2 % between 3 and 4 mm | GPU |
| 2.6 **1-D limit** | with a *symmetric* inlet, m = 1 energy < 1 % of m = 0 at all frequencies — the asymmetry must be the source, not numerical noise | GPU |

Gate: 2.1, 2.2, 2.6. **Not on CI** (a 221 k-cell flow run is 4.6 h on 16 cores).

### Phase 3 — LES eddy shedding (~4 weeks; GPU only)

Rig: reduced chamber with the `baffle: "reversal"` 180° turn, 2 mm cells (1.77 M, 450 MB
PyTorch), WALE + wall model. This is the phase where the answer may be "not on 8 GB" — the
gate below is written so that a negative result is a *result*.

| test | gate | runs |
|---|---|---|
| 3.1 shear-layer resolution | ν_t/ν ≥ 1 in the separated shear layer downstream of the baffle edge; the resolved TKE fraction (resolved/total) ≥ 80 % | GPU |
| 3.2 shedding frequency | Strouhal number of the dominant wall-pressure peak at the edge: St = f·h/U = 0.2–0.5 (the sharp-edge range, `[literature]`), ± 15 %; and it must scale with U (two speeds) | GPU |
| 3.3 broadband floor | the phase-mean-subtracted rms pressure at the chamber outlet probe: report the 1/3-octave spectrum 200 Hz–6 kHz. **Gate: the spectrum slope is within ±3 dB/octave of a −5 dB/octave (p²) decay between 500 Hz and 4 kHz** | GPU |
| 3.4 spectrum convergence | 5 vs 10 phase-averaged cycles: 1/3-octave band levels stable to ±1.5 dB in 200 Hz–2 kHz | GPU |
| 3.5 no-noise_k check | the implied Lighthill constant `K = P_ac c⁵/(ρ₀ U⁸ D²)` from the resolved field lands in 1e-4–1e-2 (the pipe-exit range, §6.1). If it does not, the fitted `noise_k = 0.0075` is not a Lighthill constant and must be re-labelled in the 1-D model | GPU |

Gate: 3.1–3.4. If 3.1 fails at 2 mm on 8 GB, the honest output is "WMLES resolves St but not
the 3–6 kHz band" and Phase 3 closes as a negative result with the numbers attached.

### Phase 4 — FEM shell + BEM exterior (~4 weeks; GPU for the flow, CPU for FEM/BEM)

| test | gate | runs |
|---|---|---|
| 4.1 shell eigenfrequencies | first 10 modes of the 1 mm can vs the analytic plate formula (± 8 %), first panel mode ≈ 142 Hz ± 10 % | **CI** (15 k DOF, 20 modes) |
| 4.2 wall compliance shift | FEM-coupled vs rigid-wall Helmholtz notch: the notch frequency moves by a *computed* amount; the two models must agree with the coupled FEM-fluid result within 5 %. The 1-D model cannot do this — that is the point | CI |
| 4.3 BEM vs analytic | pulsating sphere / baffled piston: BEM far field vs the closed-form within 1 dB, 100 Hz–4 kHz | **CI** (2 k elements) |
| 4.4 BEM vs the 1-D tail model | rigid sphere absent, open field: BEM Green's function vs `tail_factor` within 1.5 dB (they must agree when there is nothing to scatter) | CI |
| 4.5 shielding | insertion loss of the rear-quarter scatterer at 2–4 kHz: ≥ 3 dB in the shadow zone behind the bumper, and the *sign* of the directivity change vs `tail_factor` | slow / GPU |
| 4.6 4-tip coherence | the coherent sum vs power sum at the 1 m/42° mic: +5.0 dB at order 3, +2.9 dB at order 6 (± 1.5 dB) — the `validation.md` §4 number, recovered from the 3-D field | GPU |
| 4.7 end-to-end anchor | the D1-condition A-weighted level (5925 rpm, load 0) from the 3-D chain: 87.0 dB(A) free field / 90.0 half-space, ± 3 dB. This is the *only* measured absolute anchor for the 3-D chain (§6.6) | GPU |

Gate: 4.1–4.4 on CI, 4.5–4.7 on the laptop. If 4.7 misses by > 3 dB, the branch reports the
3-D chain as *not calibrated* rather than adding a fudge factor — the house rule from
Branch 5 (`loss_a` only where genuinely fitted and said so).

**Cross-cutting:** `cfd3d` results are written to `out/cfd3d/<case>.json` + `.npz`; `sweep.py`
gains `--cfd3d-dx`, `--cfd3d-cycles` and a per-case progress line (frame index, dx, cycle,
periodic residual, elapsed) following the Branch 4 progress-log convention. The linear/TD
solver output stays bit-identical when `cfd3d` is off.

---

## 6. Constants the 3-D chain replaces, and their validation

### 6.1 `noise_k` (0.0075, `[fitted]`)

In 1-D it is a Lighthill-type broadband constant: `P_ac = K ρ₀ U⁸ D²/c⁵`, tuned so the
broadband sits 10–15 dB below the tonal level at 6000 rpm WOT. In 3-D there is no constant:
the source is the resolved field, the far field is FW-H (§3.4), and the *broadband* is the
cycle-phase-mean residual (§2.5 step 4). The validation is a **prediction**: extract
`K = P_ac c⁵/(ρ₀ U⁸ D²)` from the 3-D run and check it falls in the accepted pipe/valve-exit
range 1e-4–1e-2. If it does, `noise_k = 0.0075` was a Lighthill constant and the 1-D model can
keep it with that label; if it does not (3.5 above), `noise_k` is a *fitted shape term*, not a
physical constant, and the label in `docs/provenance.md` must say so.

### 6.2 `loss_a` / `loss_p` (`[fitted]` — packing 4.0/4.8, `loss_p` 1.1–1.2)

Replaced by a porous-medium drag in the packing cells: Brinkman–Darcy
`∂p/∂x = −(μ/k)u − ρ C_f |u| u` with the permeability from `σ` (flow resistivity): `k = μ/σ`.
`σ` for glass wool is a **material property** in the literature range 5.8–28 kPa·s/m²
(product table: glass wool 5 800–27 000 rayl/m; rock wool 7 000–28 000 rayl/m), with
muffler packings typically 10–15 kPa·s/m². Validation: (i) the 1-D `loss_a = 4.0` must map
onto a `σ` inside 5.8–28 kPa·s/m² — if it does not, the 1-D fit is absorbing something else
(the perforate, the wall, the reverse flow); (ii) 3-D TL of the packed chamber vs the 1-D
`perforated` element at 690 K, 400–2000 Hz, within 2 dB.

### 6.3 Wall loss: `loss_a` on ducts (0.05) and chambers (0)

The 3-D chain gets the viscothermal wall loss from the **Kirchhoff boundary-layer impedance**
(closed form, `[literature]`): for a duct of radius `a`, the attenuation constant is
`α = (1/(a c))√(νω/2)·[1 + (γ−1)/√Pr]`, and the corresponding wall impedance
`Z_w = ρc[1 + (1−i)/√2 · δ_v/a ·(...)]` is applied as a Robin BC. This is the closed-form
validation target for test 1.2 (straight pipe, attenuation within 10 % of α over 1 m). The
0.05 in the 1-D model is then checked against α at 300 Hz: if α is smaller, the 0.05 is a
bend/routing loss in disguise and should be renamed.

### 6.4 Perforate and the 180° baffle turn

* The perforate impedance is **already literature** (`physics.perforate_specific_impedance`:
  Sullivan & Crocker, `0.85 d_h` end correction, Kirchhoff `R`). Branch 7 adds only the
  grazing-flow term (Melling-type, `[literature]`) using the 1-D mean Mach, applied as a Robin
  BC on the core wall. The 3-D run then *tests* it instead of fitting it.
* `BAFFLE_TURN_K = 1.0` (`[literature/estimate]`, Idelchik) becomes a *resolved* 180° turn.
  Branch 5 §1 promised "document it as an estimate, not a validated 3-D result" — this is the
  branch that supplies the 3-D result. Validation: loss coefficient from the 3-D mean pressure
  drop vs K = 1.0 within ± 30 %, and report it as the first resolved value.

### 6.5 Stochastic knobs

`cycle_jitter_amp = 0.03`, `cycle_jitter_deg = 0.5`, `noise_pulse_mod`, `cycle_jitter_seed`
are the 1-D *substitutes* for resolved turbulence. The 3-D run measures the cycle-to-cycle
variation directly; the 1-D values should be checked to lie inside the measured 3-D
distribution (a distribution test, not a fit).

### 6.6 What the existing anchors can and cannot validate

| anchor | value | what it can test |
|---|---|---|
| **D1** type approval (BMW, ISO 5130-type), 5925 rpm, no load | 93.0 dB(A) @ 0.5 m/45° = **87.0** at 1 m free field = **90.0** half-space; model 88.6 at the preset mic (1.345 m/42°) → −1.6 / +1.4 | **the only absolute anchor.** One number, A-weighted, tonal-dominated. Tests the Phase 4 end-to-end chain to ±3 dB, nothing finer |
| 6000 rpm WOT, 1-D linear / TD | 109.4 dB SPL / 102.2 dBA linear; 108.1 / 101.0 TD, 42.7 s | an *internal consistency* target only (no measurement) |
| **SwRI narrowband**, 100 % and 75 % load | 1.4–299 Hz, 1.4 Hz lines, 206 points (`research/swri_nb_100pct.csv`) | half-order / 1.5× content at **low** frequency — 5–10× below the cut-off. **Nothing above 300 Hz exists in the repo** |
| `tests/validate_spectrum.py` | 7 PASS / 3 WARN / 6 FAIL vs the diesel reference | low-frequency shape gates only |
| `docs/validation.md` §4, 4-tip array | coherent vs power sum +5.0 dB (n3), +2.9 dB (n6) | **a 3-D effect already known from the model** — the one thing Phase 4 can hit numerically |

**Consequence, stated plainly: there is no measured datum above 299 Hz anywhere in this
repository.** A 3-D solver above the cut-off cannot be *validated against measurement*; it can
be (a) verified against analytic solutions (cut-on, dispersion, evanescent decay, Kirchhoff,
sphere scattering), (b) checked for continuity with the 1-D model where the 1-D model is
right (Phase 1), and (c) tested against one A-weighted anchor (D1). Any claim of "3-D fidelity"
beyond that requires a new measurement (a microphone at 0.5–1 m on a dyno, 1/3-octave to
10 kHz, or an in-duct pressure transducer pair). **Recommend the roadmap add that measurement
as a prerequisite for accepting Phase 4**, because otherwise the acceptance criterion
"without empirical noise_k" is untestable in absolute terms.

---

## 7. Provenance and citations

Labels used in this document (same convention as `physics.py` and `docs/provenance.md`):

* `[measured]` — from a measurement or a declared type-approval value, with the source.
* `[measured-model]` — a value read out of the repo's own presets/results (not a measurement).
* `[estimated]` — an engineering estimate, derived in this document with the arithmetic shown.
* `[literature]` — a published closed form, cited below.
* `[fitted]` — tuned to data (kept only where Branch 5 keeps it).

| Item | Label | Source |
|---|---|---|
| j'₁,₁ = 1.8412, f_c = 1.8412·c/(2πa) | `[literature]` | JASA 158(6) 4560 (2025) review, eq. 7 & §"cut-on": https://pubs.aip.org/asa/jasa/article/158/6/4560/3374614 ; also Springer, *Three-Dimensional Enclosures* §13.5.4: https://link.springer.com/chapter/10.1007/978-3-030-44787-8_13 |
| radial (0,1) = 3.8317 (the `exterior.KA_CUTOFF` value) | `[literature]` | arXiv:1302.4382 §"Plane wave propagation restriction" (1.84 / 3.05 / 3.80 for the first three modes): https://arxiv.org/pdf/1302.4382 |
| chamber modes (m,n) = (c/2)√((m/W)²+(n/H)²) | `[literature]` | Munjal, *Acoustics of Ducts and Mufflers*, 2nd ed., ch. 2 (rectangular ducts) |
| 462.1 m/s at 551 K (γ = 1.35) | `[measured-model]` | `physics.c_sound`; preset `note` "c = 462 m/s at 551 K" |
| 471 m/s at 551 K (γ = 1.4); 343 m/s ambient | `[literature]` | roadmap text; `exterior.C_AIR = 343.0` |
| 551 K rear silencer / 690 K resonator at 6000 rpm WOT | `[measured-model]` | `data/e46m3_stock.json` `note` fields |
| LBM D3Q19 + TRT (Λ = 3/16), bounce-back, weakly compressible | `[literature]` | Krüger et al., *The Lattice Boltzmann Method*, Springer 2017, doi:10.1007/978-3-319-44649-3 |
| GPU MLUPS vs bandwidth (5.2–5.8 per GB/s), 5624 MLUPS on RTX 4090 at 1008 GB/s | `[literature]` | FluidX3D single-GPU benchmark table: https://github.com/ProjectPhysX/FluidX3D (and doi:10.3390/computation10060092) |
| RTX 5070 Laptop: 4608 cores, 8 GB, 384 GB/s, compute 12.8 | `[literature]` | NVIDIA laptop GPU compare table https://www.nvidia.com/en-us/geforce/laptops/compare/ ; notebookcheck specs (512 GB/s figure) https://www.notebookcheck.net/ |
| WALE SGS (ν_t ∝ y³, no damping, local) | `[literature]` | Nicoud & Ducros, *Flow Turbul. Combust.* 62 (1999) 183–200: https://doi.org/10.1023/A:1009995426001 ; https://gibbs.science/les/handouts/nicoud_ducros_1999.pdf |
| characteristic BCs / LODI / NSBC for the 1-D–3-D interface | `[literature]` | Poinsot & Lele, *J. Comput. Phys.* 101 (1992) 104–129: https://doi.org/10.1016/0021-9991(92)90046-2 |
| FW-H permeable surface | `[literature]` | Ffowcs Williams & Hawkings, *Phil. Trans. R. Soc. A* 264 (1969) 321: https://doi.org/10.1098/rsta.1969.0031 |
| Kirchhoff boundary-layer attenuation α and wall impedance | `[literature]` | Pierce, *Acoustics*, §10.4; the repo's Kirchhoff `R` in `physics.py` |
| perforate impedance, 0.85 d_h, grazing-flow term | `[literature]` | Sullivan & Crocker 1975; Bies & Hansen §8.5 (already in `physics.py`) |
| glass-wool flow resistivity 5.8–28 kPa·s/m² | `[literature]` | JASK silencer study, Table 1 (glass wool 5800–27 000 rayl/m): https://www.jask.or.kr/articles/xml/7YRk/ ; typical 15 000 in hal-00811106: https://hal.science/hal-00811106/document |
| BEM dense vs FMM (why 40 k elements fails on 8 GB) | `[literature]` | DLR coupled DG + FM-BEM, *Eng. Appl. Comput. Fluid Mech.* 16 (2022) 1690: https://doi.org/10.1080/19942060.2022.2098827 ; https://arxiv.org/pdf/2201.12050 |
| 4-tip coherent array +5.0 / +2.9 dB | `[measured-model]` | `docs/validation.md` §4 (term 2) |
| D1 anchor 93.0 / 87.0 / 90.0 dB(A), model 88.6 | `[measured]` / `[measured-model]` | `docs/validation.md` §1, D1 row and §4 |
| SwRI narrowband 1.4–299 Hz | `[measured]` | `research/swri_nb_100pct.csv`, `research/swri_nb_75pct.csv` |
| coefficients 1.0e-3–1.0 like `noise_k = 0.0075` | `[fitted]` | `data/e46m3_stock.json` `sim.noise_k` |
| 0.8 MLUPS CPU (this container, 64³, torch 2.16.0+cpu) | `[measured]` | measured for this document with a D3Q19 `np.roll` kernel; not a repo test |
| 142 Hz first panel mode, 36 dB mass-law TL at 1 kHz, 12 kHz coincidence | `[estimated]` | computed in §3.2 from E=210 GPa, h=1 mm, 200×175 mm panel |

---

## 8. Risks, with kill criteria

1. **No underbody geometry, no measurement above 299 Hz** (highest). The asset is authored,
   not derived; the validation is analytic + one A-weighted number. *Kill:* if the roadmap
   will not accept analytic-only validation, Phase 4 has no acceptance basis — defer it and
   keep Phases 1–3 (which are verified against closed forms).
2. **The 8 GB / 3-D LES mismatch.** 2 mm is the ceiling (7.6 M cells, 2.1 GB PyTorch). If the
   first real run needs 1 mm anywhere (a sharp baffle edge), that is 30 M cells → 8 GB fails.
   *Kill:* a 1 mm local patch with a nested-grid (2-level) refinement around the baffle edge,
   or stop at "St resolved, high-frequency band not resolved".
3. **Isothermal LBM vs the 551→1000 K gradient.** A module-constant c is a ±10 % error on the
   cut-on; the real c(x) must come from the 1-D node temperatures. *Kill:* require the 1-D
   temperature field at the module's two ends to agree within 10 % before claiming a cut-on,
   otherwise the phase 2 gate is meaningless.
4. **PyTorch throughput.** The 50–200 MLUPS range is `[estimated]`; the measured CPU number
   (0.8) says nothing about CUDA. *Mitigation:* a 20-line benchmark as the first commit of
   Phase 1, recording the achieved MLUPS in the JSON; the whole budget table is re-derived
   from it (all four columns are linear in MLUPS).
5. **BEM memory cliff at 10 k elements** (1.6 GB matrix + 1.6 GB LU). *Kill:* stay at the
   rear-quarter sub-assembly; do **not** attempt a full-underbody 4 kHz solve without FMM.
6. **Branch 6 dependency.** If Branch 6 lands an analytical shell, `cfd3d/fem_shell.py` must
   be written and will duplicate its concepts. *Mitigation:* define the shell interface now
   (modal basis in, pressure loads out) and let Branch 6 own it.
7. **Scope**: this is four solvers (LBM, 1-D coupling, FEM, BEM) plus a geometry route and a
   mesh export — a 3–4 month branch at one engineer, not a one-week feature. Phase 1 alone is
   the whole of a normal branch. *Recommendation:* land Branch 7 as **four separate branches**
   (`feat/3d-lbm-manifold`, `feat/3d-transverse-modes`, `feat/3d-les-baffle`,
   `feat/3d-fem-bem`), each with the gate above, and treat this document as the shared spec.

## 9. Open questions for the roadmap owner

1. Is the 1.7–2.9 kHz figure meant to be the *chamber* (true, §1.2) or the *pipes* (not true)?
   If it is meant to be the pipes, the roadmap target "above 1.7–2.9 kHz" is already met by
   1-D up to 3.4 kHz and the branch is over-scoped at the bottom.
2. Does 70/80 mm need a preset first (no preset exceeds 64 mm)?
3. Is a new measurement (1/3-octave, 0.5–1 m, to 10 kHz) available to anchor Phase 4? Without
   it, Phase 4 passes on one A-weighted number.
4. May the vehicle underbody be an authored generic rear end (labelled `[estimate]`), or is
   there an E46 mesh to be supplied?
5. Branch 6: will it deliver a 3-D shell, or only the analytical conical shell?

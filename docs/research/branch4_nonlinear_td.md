# Branch 4 research: nonlinear 1-D time-domain Euler solver as the primary path

> **Implementation status (2026-12-31):** implemented in `exhaustsim/td.py` (+ `td_torch.py`)
> and wired as `--solver td` (README "Nonlinear time-domain solver", `docs/physics.md` §8).
> Implemented: quasi-1-D Euler, MUSCL/minmod, HLLC, SSP-RK2, well-balanced area source,
> wall heat-transfer ODE, 0-D junctions, valve inflow from `source.bank_source`, radiating
> tail (real part of the radiation impedance at `f_ref` + inertance end correction),
> FD harmonic warm start (`network.field_at_cells`), cycle harvest + harmonic extraction,
> torch mirror of rhs/step.
> Not implemented / approximations: single relaxation time for wall loss instead of
> per-order α(f) (the main source of the residual linear-limit gap at order 3, −8.5 dB /
> +0.5° at 6000 rpm); no reactive tail impedance or FIR reflection filter (measured ≤ 0.5 dB);
> no backflow enforcement on negative valve flow; no dispersion term on the TD path;
> 0-D junction without its own density/energy equation; the harvest loop runs on numpy, the
> torch path is a kernel-level hook; timing 42.7 s per operating point at 184 cells, 8 cycles.
> Validation results and residuals: `docs/physics.md` §8 and `tests/test_td_integration.py`.


Design reference for `exhaustsim`, written to be pasted into Python. `[n]` → **Sources** at the end. **†** = computed here from the formula
(`~/.hermes/cache/scratch/branch4_numbers.py`); **⚠** = estimate or out-of-validity extrapolation, re-check numerically; **(repo)** = read from this repo on
`feat/exterior-acoustics-and-intake`. Conventions as in the code: `γ = 1.35`, `R = 287.05`, `p_amb = 101325 Pa`; `U = [ρ, ρu, ρE]` area-weighted; mean flow
port → tailpipe in `+x`.

## 0. What the code does today (and the gaps Branch 4 closes)

| item | where | current behaviour |
|---|---|---|
| duct model | `network.py`, `geometry.build_network` | 21 nodes / 20 edges, **4.705 m** of duct + 0.05 m of end corrections = 4.755 m (repo), each edge an *analytic* 2-port — no grid, no `dx` in the primary solve |
| mean flow | `network._seg_matrix` | only via convected wavenumbers `ω/(c ± u)`: linearised, first order in `M` |
| losses | `physics.alpha_viscothermal` + `packing_attenuation(loss_a, loss_p)` | frequency-domain `exp(-αx)`; `cat 1.5`, `resonator 4.0`, `muffler 4.8 Np/m` are **assumed** (provenance.md) |
| source | `source.exhaust_pulse` / `bank_source` | 0-D cylinder ODE; the orifice discharges into a **fixed** `p_port = P_ATM + p_back_bar·1e5·load`, `p_back_bar = 0.076 bar` measured at a tap |
| shock steepening | — | impossible: every transfer function is amplitude-independent |
| TD reference | `tests/fdtd_crosscheck.py` | a **linear** ladder (series `L_e`,`R_e`; shunt `C`), `dx = 4 mm` → 1191 cells (repo), leapfrog, anechoic / lumped `R+jωM` ends; agrees with the FD to **1.4–3.6 %** (`audit_numerics.md`) |
| spectrum state | `docs/spectral_validation.md` | 7 PASS / 3 WARN / 6 FAIL; the FAILs are dominated by the **half-order family** (model 0.0 % vs measured 27.3 %) — a source/dispersion failure (§11) |

Branch 4 does not upgrade a working nonlinear model — there is none. And the two most important *assumed* inputs, `loss_a` and the `p_port` the valve
discharges into, are exactly the two things a nonlinear TD solver makes emergent.

## 1. Why nonlinear, quantified †

| quantity | value | how |
|---|---|---|
| mean-flow Mach, 54 mm section | **0.23** (u = 146 m/s, T = 1050 K, ρ = 0.336) | `mdot_bank = 0.1122 kg/s` (repo) |
| mean-flow Mach, 60 mm tailpipe | **0.37** (u = 236 m/s, T = 1051 K) | both banks, 0.2244 kg/s |
| mean-flow Mach at the 37 mm port | **0.51** | 0.1122 kg/s, T = 1159 K, c = 670 m/s |
| **peak** port velocity, blowdown | **791 m/s, M = 1.18** | `exhaust_pulse.udot.max() = 0.850 m³/s` ÷ A_port |
| harmonic ripple at the port node, n ≤ 40 | **405 Pa peak** (0.4 % of p0) | sum of `compute_response` at `pc0`; collector 351 Pa, tailpipe 23 Pa |
| shock distance, 405 Pa at 300 Hz | **102 m** (pipe path is 4.05 m) | `x_s = ρc³/(β ω p′)`, β = (γ+1)/2 [23][24] |
| shock distance, full blowdown (1.6 bar, ≈70 Hz ⚠) | **≈ 1.1 m** | same, `p′ = ρc·791 m/s` |

(i) The 40-harmonic *acoustic* field is linear (0.4 % of ambient, `x_s` 25 × the pipe): a TD solver must reproduce the FD there, and §8.2 is that test —
steepening of the resonant field is not what Branch 4 buys. (ii) The *blowdown* is deeply nonlinear (`M = 1.2` at the port, shock inside the 556 mm of
primary + collector); the linear model prescribes that pulse from a cylinder seeing a constant backpressure, into an amplitude-independent network, and
truncates at `n_max` — the roadmap's "real backpressure dynamics".

## 2. Governing equations and source terms

### 2.1 Quasi-1-D Euler with variable area

`U = A·[ρ, ρu, ρE]ᵀ`, `F = A·[ρu, ρu²+p, u(ρE+p)]ᵀ`, `∂U/∂t + ∂F/∂x = S`, `E = e + u²/2`, `p = (γ−1)ρe`, `e = c_v T`; area-weighted, conservative [1] Ch.
16, [13], [11]. Per unit length:

```
S = [ 0 ,  p·∂A/∂x − τ_w·P_w ,  q_w·P_w ]ᵀ   (+ porous drag, §2.4) ,  P_w = πD
```

`A(x)`, `D(x)` piecewise constant per cell from the same preset the FD uses, so both models share one geometry source. Injection via a cell source would add
`[ṁ, ṁu, ṁh0]ᵀ/Δx`; the recommended treatment is a boundary flux (§3.5).

### 2.2 Wall friction

`τ_w = f_D·ρ·u·|u|/8` (Darcy `f_D`, not Fanning `4f`), `f_D` from Colebrook [25] / Haaland [26], laminar `64/Re` below `Re = 2300`, roughness floor
`k_s ≤ 15 µm` ⚠ (drawn tube). At §1's numbers `Re ≈ 1.5e5`, `f_D ≈ 0.019`, so `τ_f = 2D/(f_D u) ≈ 8 ms` — three orders above `dt`: **explicit** is stable.

### 2.3 Wall heat transfer

`h` from Annand [27] / Woschni [28] near the port and Dittus–Boelter [29] / Gnielinski [30] in the pipes (`Nu = 0.023 Re^0.8 Pr^0.4`). The wall temperature
is a **state**:

```
C_w·dT_w/dt = q_gas + q_outer ,  q_outer = h_o(T_amb − T_w) + εσ(T_amb⁴ − T_w⁴)
```

`h ≈ 500 W/m²K` ⚠ → `τ_h = ρc_v D/(4h) ≈ 1.4 s`, non-stiff. This replaces the assumed `sim.T_wall_frac = 0.85` and `sim.L_cool_m = 4.0`: the gas-side `T(x)`
stops being an imposed exponential and becomes a solved field, with thermal soak as a side effect.

### 2.4 Porous sections (catalyst monolith, absorber packs, perforated core)

The TD counterpart of the fitted `loss_a/loss_p` is volume-averaged drag (Zwikker & Kosten [31]; Delany–Bazley [32] / Miki [33] give the same material's FD
surface impedance):

```
S_mom += -[ μ·u/K_D + C_F·ρ·|u|·u/√K_D ]        Darcy + Forchheimer, per unit length
```

Two numbers per element replace two numbers per element, so the tuning count does not fall — the *kind* changes: `K_D` is flow-bench measurable [32], no
fitted frequency exponent is needed, and the drag depends on mean flow (linearising about `u0` gives an acoustic resistance that grows with load, which
`loss_a` cannot express; `docs/resonance_100hz_analysis.md` attributes 77 % of the 100 Hz damping to `loss_a`).

### 2.5 Valve / port: coupling the pipe back to the cylinder

Stage 1 (parity, no new physics): prescribe the existing `bank_source` `mdot(t)`, `T_port` as the inflow flux, `p_port` as today. Stage 2 (**the** target):
run the 0-D cylinder ODE of `source.exhaust_pulse` **online**, its downstream pressure replaced by the solver's instantaneous first-cell pressure —
`mdot = orifice_mdot(p_cyl, T_cyl, p_cell0(t), A_valve(φ), cd, γ)` (existing function). The cycle-mean port pressure then *is* the backpressure:
`p_back_bar` becomes a **prediction**, checked against the measured 0.076 bar tap and BMW's conflicting 0.300 bar figure (`provenance.md`). One scalar ODE
per cylinder per sub-step — free next to 478 cells.

## 3. Numerical scheme

### 3.1 Grid

Non-uniform cell-centred FV, `n_i = ceil((L_i + ec_i)/dx)` per edge with the FD's end correction:

| `dx` (mm) | 16 | 12 | 10 | 8 | 6 | 4 |
|---|---|---|---|---|---|---|
| cells † | 302 | 404 | 478 | 598 | 798 | 1191 |
| `dx_min` (mm) † | 13.8 | 9.2 | 9.2 | 6.9 | 5.5 | 3.9 |
| cells per λ at 7 kHz (c = 670) † | 7.0 | 10.4 | 10.4 | 13.9 | 17.4 | 24.4 |

Of the 20 edges, 6 carry `length = 0` (lumped `R_ac` discontinuities) and have to become either a one-cell resistance or a node flux coupling — the grid
builder cannot assume every edge is a duct. `dx = 4 mm` **is** the existing crosscheck grid, so the two TD solvers are directly comparable. Default for the
primary path `dx = 10 mm` (10.4 cells/λ at the top reported order), `dx` a preset knob, `8 mm` the convergence production point.

### 3.2 Flux: HLLC, not Roe

```
S_L = min(u_L − c_L, u_roe − c_roe) , S_R = max(u_R + c_R, u_roe + c_roe)      Einfeldt [4]
S* = [p_R − p_L + ρ_L u_L(S_L−u_L) − ρ_R u_R(S_R−u_R)] / [ρ_L(S_L−u_L) − ρ_R(S_R−u_R)]
p* = p_L + ρ_L(S_L−u_L)(S*−u_L)
U*_K = ρ_K (S_K−u_K)/(S_K−S*)·[1, S*, E_K/ρ_K + (S*−u_K)(S* + p_K/(ρ_K(S_K−u_K)))]
F = F_K + S_K(U*_K − U_K)  for S_K < 0 ≤ S*  (mirror S* < 0 ≤ S_K)            HLLC [2]
```

Why not Roe [6]: it loses positivity in the low `p`, `ρ` states the blowdown expansion and valve backflow produce, where HLLC with Einfeldt speeds does not
[5]; HLLC resolves the contact exactly, and the entrained hot/cold interface sets `T` — hence `c`, hence every resonance; and it needs no eigenvector
matrices (branch-free, GPU-friendly). A Roe option **must** carry Harten's entropy fix [7] and a positivity limiter: the blowdown is a transonic expansion.

### 3.3 Reconstruction: MUSCL + minmod

Primitive `(ρ, u, p)`, MUSCL [8] with minmod [9]: `q_{i+1/2}^L = q_i + ½·minmod(q_i − q_{i−1}, q_{i+1} − q_i)`,
`minmod(a,b) = ½(sgn a + sgn b)·min(|a|,|b|)`. Floors `p ≥ 10⁻⁴ p_ref`, `ρ ≥ 10⁻⁶ ρ_ref` after reconstruction with a per-cell `order ∈ {1,2}` fallback flag
so a trip is diagnosable. Monotonicity matters more than nominal order: a limiter that clips extrema shaves the 1.6 bar front. Ship `minmod`;
`van Albada`/`MC` as a switch settled by §8.3.

### 3.4 Time integration

SSP-RK2 (Heun) [10], 2 flux evaluations per sub-step (SSP-RK3 optional), sources integrated in the same stages — 2nd order, no splitting, because §2.2–2.3
show they are non-stiff. `float64` required (§5.4).

### 3.5 Boundary and junction conditions

| boundary | treatment |
|---|---|
| **valve / port** | inflow flux, `ρuA = mdot(t)`, `T` from the cylinder; subsonic → two conditions plus the outgoing invariant from cell 0; fully prescribed flux when `\|u\| ≥ c`. Backflow (`mdot < 0`, overrun) enters at `T_cyl` through the same orifice relation |
| **junction** (3 primaries → collector, H-pipe tee) | 0-D node: one pressure, mass and stagnation enthalpy conserved, characteristic form [13][14]: `Σ_j A_j u_j = 0` with `u_j = u_j^int + (p_J − p_j^int)/(ρ_j c_j)` → `p_J = Σ A_j(p_j/(ρ_j c_j) − u_j) / Σ A_j/(ρ_j c_j)`, then each branch takes its star state; `A ≫ A_branch` is the chamber limit. **No `sym/anti` split is needed** — the bank modes emerge from geometry |
| **closed end** | mirror ghost cell, `u = 0`, `J⁻ = J⁺` — exactly the nodes `build_network` returns as `grounded` |
| **open end / tailpipe** | anechoic (`J⁺_out = J⁻_in`) **plus** the radiation impedance as a TIBC, §3.6 |

### 3.6 Tailpipe end condition matching the FD's unflanged radiation impedance

The FD uses `physics.radiation_impedance_norm` [19]: `R = 0.25ka²/(1+0.25ka²)`, `X = 0.6133ka/(1+0.75ka²)`, whose docstring records a 17 % shortfall against
the Levine–Schwinger table at `ka = 1`. Pure anechoic gets `R` right only as `ka → 0` and misses the `0.6133a` end correction — the term that dominates
150–300 Hz and that the FD carries via `end_corr`. Design: a time-domain impedance boundary condition (TIBC) [20][21] per radiating tail,
`p_b(s) = Z_0 z(s) u_b(s)`, `z = R + sL` from vector fitting [34] to 2–3 poles over 50 Hz–8 kHz at the tail's own `c`, as a 3-state ODE in the boundary
cell, closed by the outgoing characteristic (one closed-form solve per step). Acceptance: the reflection coefficient `(z−1)/(z+1)` within 1 % of the FD's
from 50 Hz to 4 kHz — the target is the *repo's* fit; do not tune the TD to beat a 17 %-wrong function without changing both models.

The far field stays frequency-domain: extract the mouth volume velocity `U_m(t)`, project one cycle, apply `compute_response`'s `iωρ/(4π)·Y_rad·e^{-ikr}/r`
and the whole Branch 3 exterior model (ground reflection, directivity) to those complex amplitudes. Branch 3 needs no change and remains the only
implementation of the exterior physics.

## 4. `dt` / CFL / sample-rate budget

`CFL = 0.4`, worst-cell `c = 670 m/s` (T = 1159 K):

| `dx` (mm) | cells | `dt_CFL` † (µs) | `n_sub` = ceil(fs⁻¹/dt_CFL) | `dt` used (µs) | CFL † |
|---|---|---|---|---|---|
| 16 | 302 | 8.21 | 3 | 6.94 | 0.34 |
| 10 | 478 | 5.47 | 4 | 5.21 | 0.38 |
| 8 | 598 | 4.10 | 6 | 3.47 | 0.34 |
| 4 | 1191 | 2.34 | 9 | 2.31 | 0.39 |

* **Integer sub-steps per audio sample**, `dt = 1/(fs·n_sub)`: the state is already at 48 kHz, no interpolating resampler in the output. `n_sub` is
  fixed per preset from `max(c_i)max(1/dx_i)` and held for the whole render (a mid-render change is a phase jump).
* One 720° cycle is `(720/360)·(60/rpm)·fs = 120·fs/rpm` samples — **960** at 6000 rpm, **6621** at 870 rpm (†) — non-integer in general, so harmonic
  extraction is a **projection at the exact order frequencies** `A_n = 2/N Σ p(t_k)e^{-inω_c t_k}`, not an `rfft`; the same thing `source.py` does on its
  own 720° grid, so the two agree term by term.
* Source tables are on `dφ = 1°` → 27.8 µs at 6000 rpm = 5.3 `dt` †: cubic interpolation onto the sub-step base, never zero-order hold (a 36 kHz
  step). `dt` is uniform across a batch, so one tensor step advances every frame; each frame stops recording at its own cycle end. Other audio rates only
  re-derive `n_sub`.

## 5. GPU batching design

### 5.1 What is batched; the steady-map algorithm

`B` = operating points (the `(rpm, load)` keys `_render_batched` already dedupes), later × jitter draws. Per frame, a "steady map" — what the FD computes
implicitly:

1. **FD warm start**: rebuild the field `(p(x), u(x), T(x))` per cell from the FD harmonic solution (new `network` helper evaluating edge 2-ports
   at cell centres; `compute_response` only returns tails today). Necessary, not decorative: the slowest mode is the quarter-wave at `c/(4L) ≈ 35 Hz`,
   `τ = Q/(πf) ≈ 0.3 s` ⚠ → **1.3 s ≈ 250 k sub-steps** to decay 40 dB cold. Warm, only the nonlinear correction settles: a few transit times (7 ms) and a
   couple of cycles → ≈80 k sub-steps at idle (the slow case), 12 k at 6000 rpm.
2. **Settle** `N_set` cycles (default 2 — ~40 transit times; the steepening takes ~1 m, not cycles), then **record** one 720° cycle.
3. **Extract** `A_n` at the exact orders to `n_max = floor(f_max/f_cycle)` from the mouth, apply the far-field and exterior factors in the
   frequency domain, return `list of (n_max+1,) complex` — **the same contract as `batched.transfer_batch`**.

Fail loudly: report the periodicity residual `max|p(t+T) − p(t)|/p′_rms` per frame and refuse the frame above `−20 dB`; run 10 frames cold in CI to show the
warm start lands on the same branch.

### 5.2 Tensors

```
U (B,N,3) f64 conserved   F (B,N+1,3) fluxes    W (B,N,3) RK scratch    T_w (B,N) wall (a state)
geom (1,N,k≈9) f64  A, dx, P_w, dA/dx, k_s, φ, K_D, C_F, C_w, h_o, ε   src (B,2,Nφ) f64  mdot, T_port
probe (B,3,Nrec)    mouth p, mouth U, one spare — one cycle
```

Elementwise over `(B, N)`; the only gather/scatter is the static junction index (`index_add`, as in `batched._TorchOps`). Reuse the `_NumpyOps`/`_TorchOps`
shim so numpy and torch stay one code path — `tests/test_batch_parity.py` then extends to the TD solver unchanged in spirit.

### 5.3 Runtime budget for a 5 s dyno pull (251 frames, `--fmax 7000`)

Repo baselines: **5.1 s** batched FD end-to-end, 40.6 s legacy per-frame; Branch 1 target **2 s**.

| path | sequential sub-steps | wall time ⚠ | vs 2 s |
|---|---|---|---|
| steady-map TD, warm (`dx 10 mm`, `n_sub 4`, settle 2 + record 1 cycle, idle-dominated) | ~80 k for the whole batch | **0.8–1.6 s** | inside |
| steady-map TD, cold | ~250 k | 2.5–5 s | 1–2.5× over |
| continuous TD of the 5 s schedule (`B = 1`) | 5·48000·4 = 960 k | **10–19 s** | 5–10× over |

Assumes 10–20 µs per batched step (one CUDA-graph replay of ~20 elementwise kernels at 478 cells); **no GPU was available to time this**. Batching across
operating points is what buys the target, as in Branch 1: the clock is the number of *sequential* steps, not cells. So the drop-in path is the steady map
and must meet 2 s; a continuous 48 kHz nonlinear render cannot and must be opt-in (`sim.solver = "td-continuous"`); and `detect_backend` must not silently
fall back to a CPU TD (⚠ an order slower) — it returns the FD path and says so.

### 5.4 Memory and precision

Worst batch: `251·478·3·8 B = 2.9 MB` per field, ×5 ≈ **15 MB** — a non-issue (the FD batch already holds `(P, nf, 21, 21)` complex128). Precision is the
constraint: at idle the perturbation is **17 Pa** on `p = 101325 Pa` (repo) — 5 significant digits — and float32's 7 give a ~1e-3 relative floor per
operation, too little for a `1e-5` periodicity residual after 1e5 steps. Use `float64`. If throughput later demands float32, solve `p = p_ref(x) + p̃`.

## 6. Fitting it into the code (behind the existing backend switch)

`exhaustsim/td.py` is the only new implementation module: grid builder from the preset + `build_network`, op-shim reuse, `rhs`, `step`,
`transfer_batch_td(...)`; `network.py` gains a read-only per-cell field reconstruction for the warm start (hence `network.py` and `geometry.py` are Branch 4
target files in the roadmap). `backend.detect_backend` grows one name: `auto | numpy | torch` stay the FD path, `td` / `td-torch` / `td-numpy` select the
nonlinear solver with the same device logic, and `backend_name()` returns `td-torch-cuda` etc., so the `solver` field in the `sweep` JSON reports the path
with no schema change. The **single** call site is `sweep._render_batched`: `if bk.is_td(): A_list = td.transfer_batch_td(...)`; `FrameData`, `synthesize`,
`report`, `noise`, `compare` are untouched. `EXHAUSTSIM_BACKEND=auto` keeps the FD default until §9 passes.

Signature and cache: `batched._signature(...)` groups frames sharing one batched solve; the TD key must add everything that changes a shape or a time step —
`dx` (→ `n_i`), `n_sub`, limiter, and the edge lengths themselves (a preset edit changes cell counts, so the group must be **re-grouped**). Worse, **the
cache key stops being a pure function of `(rpm, load)`** the moment §2.3 exists, because `T_w(x)` carries memory. Two options, Branch 4's real architectural
change:

* **two-pass (recommended)**: a cheap wall-thermal pass over the schedule (251 frames × `N` wall ODEs, sub-millisecond) yields a `T_w` profile per
  frame; the key becomes `(rpm, load, hash(T_w) rounded to 1 K)` and `T_w` rides into the batch as `(B, N)`;
* **one-pass**: march `T_w` with `U` continuously — no cache, no frame batching, §5.3 row 3.

`dispersion` power-averaging in `_render_batched` works unchanged on the returned `A_n`; it just triples the batch (§5.3 scales with `3P`, not `P`).

## 7. Calibration changes

| parameter today | value / status | replaced by | residual fit |
|---|---|---|---|
| `loss_a`, `loss_p` (cat, sections, h-pipe, resonator, muffler) | assumed; `1.5–4.8 Np/m @1 kHz`, exponents 0.5–1.5 | `K_D` + `C_F` per element, `f_D`, `h`, rational relaxation fit of the gas-side `α(ω)` [31][33] | **one** physical `K_D` per element (flow-bench measurable) instead of two constants plus an exponent |
| `sim.T_wall_frac = 0.85`, `sim.L_cool_m = 4.0` | assumed | `C_w`, `h_o`, `ε`; `T(x)` solved (§2.3) | 2–3 numbers, none acoustic |
| `engine.p_back_bar = 0.076 bar` | measured at a tap; conflicting 0.300 bar | **not an input** — output of stage-2 coupling (§2.5) | — (becomes a validation target, §9.9) |
| `sim.noise_k = 0.0045` | assumed K in `W = KρU_pk^8 D²/c^5` | **not replaced**: a 1-D inviscid solver carries no broadband turbulence; what changes is that `U_pk` and its shape (`noise_pulse_*`) are now *resolved* | `noise_k` stays the only free level constant until a 3-D/jet-noise branch |
| `sim.spl_cal_db`, `dispersion`, `cycle_jitter_*` | 0 / fitted / assumed | unchanged on the steady-map path | — |

Net: 6+ acoustic constants → one physical resistance per porous element plus the thermal trio, and the level becomes a *prediction* rather than a target
`loss_a` was tuned to. Expect a visible low-frequency recalibration — `loss_a` carries 77 % of the 100 Hz damping today (repo), so removing it moves the
resonance Q. Keep the ±6 dB level frame.

## 8. Validation plan

1. **Code verification.** Sod shock tube [1] (exact solution, L1 error, measured order); a quasi-steady nozzle with an analytic solution to
   exercise `p∂A/∂x` and well-balancedness across area jumps [12]; an area-jump case against `network._seg_matrix` (the 0.6 r inertive term). Order ≥ 1.8 on
   a smooth packet, ≥ 1 through the shock, positivity asserted.
2. **Low-amplitude parity with the FD.** Scale `mdot(t)` by `ε = 10⁻³` (`p′ ≈ 0.4 Pa`), compare `A_n`, n ≤ `n_max`. Tolerances chained honestly:
   the linear ladder agrees to **1.4–3.6 %** at `dx = 4 mm`, so require **≤ 3 % amplitude, ≤ 3° phase to 3 kHz** against the FD *and* agreement with the
   ladder itself — a second code path catches a bug shared by construction.
3. **Convergence study.** `dx ∈ {16, 12, 10, 8, 6, 4} mm` at 6000 rpm WOT; error in `A_n` (n ≤ 20, ≤ 3 kHz) with Richardson extrapolation; publish
   the table and the `dx` where the answer moves < 1 dB. Plus `n_sub` refinement at fixed `dx` (CFL must not show) and minmod vs van Albada.
4. **Shock steepening.** At 6000 rpm WOT track front thickness, peak-to-peak amplitude and the harmonic envelope at port, collector, mid-front and
   tailpipe. Expected: steepening to a shock within ≈1 m, then a **sawtooth** with `p_n ∝ 1/n` at high n [23][24] — the high-order envelope flattens from
   exponential to −6 dB/oct in n; falsifiable station-to-station, and where the TD differs from the FD's 40-harmonic truncation. A shock also dissipates, so
   the TD should exceed the FD at 7 kHz while the total stays inside the measured tilt.
5. **Energy conservation.** Closed duct, no radiation/friction (`h = 0`): `∫(ρE)dV` constant to `1e-12` relative over 10⁴ steps; friction-only:
   entropy monotone, `dE/dt = ∫τ_w u P_w dx` to round-off; with the TIBC on, radiated `∮pu dA` equals `−dE/dt` to < 1 %.
6. **Runtime.** Measure the three §5.3 rows on CPU numpy and CUDA if present; report `elapsed_s` (already in the JSON) and a table in
   `docs/audit_numerics.md` after the gates.

## 9. Acceptance tests (concrete; they gate the default flip)

| # | test | pass criterion |
|---|---|---|
| 1 | `test_td_parity.py`, numpy vs torch, `dx = 10 mm` | `max\|ΔA_n\|/\|A_n\| ≤ 1 %`, phase ≤ 1° |
| 2 | linear-limit parity (§8.2), `ε = 1e-3`, n ≤ 20 | ≤ 3 % / 3° vs FD; ≤ 2 % vs the ladder at `dx = 4 mm` |
| 3 | convergence order, smooth packet / Sod | L1 order ≥ 1.8 (limiters on), ≥ 1.0 through the shock |
| 4 | Sod shock tube | peak within 2 % of exact, post-shock oscillation ≤ 1 % of the jump |
| 5 | positivity | zero reconstruction-floor trips over a 5 s WOT run (count asserted) |
| 6 | steady-map periodicity | residual ≤ −20 dB on 100 % of the 251 frames |
| 7 | conservation (§8.5) | 1e-12 relative, 10⁴ steps, closed duct |
| 8 | TIBC vs the FD's `(z−1)/(z+1)` | ≤ 1 % to 4 kHz, ≤ 5 % to 7 kHz |
| 9 | emergent backpressure (§2.5) | cycle-mean `p_port − P_ATM` at 8000 rpm WOT within ±0.02 bar of the measured 0.076 bar; the 0.300 bar case reported, not hidden |
| 10 | shock signature (§8.4) | high-order tailpipe envelope within 6 dB of −6 dB/oct in n; ≥ 3 dB above the FD at 6 kHz |
| 11 | 5 s dyno pull, steady-map TD, CUDA | **≤ 2.0 s** end-to-end (`elapsed_s`) |
| 12 | spectrum gates | `tests/validate_spectrum.py` no worse than today's 7 PASS / 3 WARN / 6 FAIL after recalibration; no new FAIL |
| 13 | regression | `--backend auto` still selects FD until 1–11 pass; `EXHAUSTSIM_BACKEND=td` changes only `solver` in the JSON; `test_batch_parity` untouched |

## 10. Sources

1. E. F. Toro, *Riemann Solvers and Numerical Methods for Fluid Dynamics*, 3rd ed., Springer, 2009. · 2. E. F. Toro, M. Spruce, W. Speares, "Restoration of the contact surface in the HLL-Riemann solver", *Shock Waves* **4**, 1–6 (1994).
3. A. Harten, P. D. Lax, B. van Leer, "On upstream differencing and Godunov-type schemes", *SIAM Review* **25**(1), 35–61 (1983). · 4. B. Einfeldt, "On Godunov-type methods for gas dynamics", *J. Comput. Phys.* **78**, 273–289 (1988).
5. B. Einfeldt, C.-D. Munz, P. L. Roe, B. Sjögreen, "On Godunov-type methods near low densities", *J. Comput. Phys.* **92**, 273–305 (1991). · 6. P. L. Roe, "Approximate Riemann solvers, parameter vectors, and difference schemes", *J. Comput. Phys.* **43**, 357–372 (1981).
7. A. Harten, "High resolution schemes for hyperbolic conservation laws", *J. Comput. Phys.* **49**, 357–393 (1983) — entropy fix, TVD. · 8. B. van Leer, "Towards the ultimate conservative difference scheme V", *J. Comput. Phys.* **32**, 101–136 (1979).
9. P. K. Sweby, "High resolution schemes using flux limiters", *SIAM J. Numer. Anal.* **21**(5), 995–1011 (1984). · 10. S. Gottlieb, C.-W. Shu, "Total variation diminishing Runge–Kutta schemes", *SIAM J. Numer. Anal.* **35**(6), 2440–2467 (1998).
11. R. J. LeVeque, *Finite Volume Methods for Hyperbolic Problems*, CUP, 2002. · 12. R. J. LeVeque, "Balancing source terms and flux gradients in high-resolution Godunov methods", *J. Comput. Phys.* **146**, 346–365 (1998).
13. D. E. Winterbone, R. J. Pearson, *Theory of Engine Manifold Design: Wave Action Methods for IC Engines*, 2nd ed., PEP, 2000. · 14. G. P. Blair, *Design and Simulation of Four-Stroke Engines*, SAE, 1999.
15. J. B. Heywood, *Internal Combustion Engine Fundamentals*, McGraw-Hill, 1988 — exhaust blowdown. · 16. T. J. Poinsot, S. K. Lele, "Boundary conditions for direct simulations of compressible viscous flows", *J. Comput. Phys.* **101**, 104–129 (1992).
17. M. B. Giles, "Nonreflecting boundary conditions for Euler equation calculations", *AIAA J.* **28**(12), 2050–2058 (1990). · 18. K. W. Thompson, "Time-dependent boundary conditions for hyperbolic systems", *J. Comput. Phys.* **68**, 48–68 (1987).
19. H. Levine, J. Schwinger, "On the radiation of sound from an unflanged circular pipe", *J. Acoust. Soc. Am.* **20**(2), 95–99 (1948). · 20. C. K. W. Tam, L. Auriault, "Time-domain impedance boundary conditions for computational aeroacoustics", *AIAA J.* **36**(6), 913–921 (1998).
21. K.-Y. Fung, H. Ju, "Broadband time-domain impedance boundary condition for computational aeroacoustics", *J. Acoust. Soc. Am.* **116**(1), 105–117 (2004). · 22. A. D. Pierce, *Acoustics*, McGraw-Hill, 1981.
23. M. F. Hamilton, D. T. Blackstock (eds.), *Nonlinear Acoustics*, Academic Press, 1998 — Burgers, shock distance, sawtooth spectra. · 24. G. B. Whitham, *Linear and Nonlinear Waves*, Wiley, 1974.
25. C. F. Colebrook, "Turbulent flow in pipes", *J. Inst. Civ. Eng.* **11**, 133–156 (1939). · 26. S. E. Haaland, "Simple and explicit formulas for the friction factor in turbulent pipe flow", *J. Fluids Eng.* **105**, 89–96 (1983).
27. W. J. D. Annand, "Heat transfer in the cylinders of reciprocating internal combustion engines", *Proc. IMechE* **177**, 973–990 (1963). · 28. G. Woschni, "A universally applicable equation for the instantaneous heat transfer coefficient in the internal combustion engine", SAE 670931 (1967).
29. F. W. Dittus, L. M. K. Boelter, *Univ. California Publ. Eng.* **2**, 443–461 (1930). · 30. V. Gnielinski, "New equations for heat and mass transfer in turbulent pipe and channel flow", *Int. Chem. Eng.* **16**, 359–368 (1976).
31. C. Zwikker, C. W. Kosten, *Sound Absorbing Materials*, Elsevier, 1949. · 32. M. E. Delany, E. N. Bazley, "Acoustical properties of fibrous absorbent materials", *Applied Acoustics* **3**, 105–116 (1970).
33. Y. Miki, "Acoustical properties of porous materials — modifications of Delany–Bazley models", *J. Acoust. Soc. Jpn. (E)* **11**(1), 19–24 (1990). · 34. B. Gustavsen, A. Semlyen, "Rational approximation of frequency domain responses by vector fitting", *IEEE Trans. Power Delivery* **14**(3), 1052–1061 (1999).
35. Repo: `docs/audit_numerics.md`, `docs/spectral_validation.md`, `docs/provenance.md`, `docs/resonance_100hz_analysis.md`, `tests/fdtd_crosscheck.py`, `README.md`.

## 11. Open items / low-confidence claims

* **The measured spectra do not show a shock.** The idle comb decays −14.1 dB over 20 lines where a developed sawtooth gives −26 dB, and the *linear*
  model already matches (−14.8 dB). "S54 rasp = shock steepening" is not supported by this repo's data: §8.4 is model-internal and WOT-only, and acceptance
  #10 may legitimately fail. If it does, the conclusion is that the rasp lives in the half-order (firing-dispersion) family no 1-D model produces (0.0 % vs
  27.3 %), not in shocks. **Branch 4 should not be sold as fixing the rasp.**
* **The shock distance rests on an assumption.** §1 uses `p′ = ρc·u_peak` from a *linearised* source and an assumed 70 Hz frequency ⚠; 1.1 m is
  order-of-magnitude and needs a 5-line check of real blowdown smoothness before scheme work.
* **The warm start is a hypothesis** — it assumes the nonlinear steady state is unique and reachable from the linear field. A limit cycle or a
  phase-shifted branch would invalidate it, and with it the 2 s target.
* **The porous TD model may hide a fit**: no flow resistivity is measured for the stock pack (provenance: "no acoustic measurement of a stock S54 cat
  found"), so `K_D` may end up fitted to the same SPL gate. The viscothermal relaxation fit is the genuinely new half and is implementation work, not
  research.
* **`h`, `T_w`, `C_w`, `h_o`, `ε`** are unmeasured here; `T_wall_frac` was acoustically insensitive (corr < 0.01 over 0.5–1.0) — encouraging for the
  sound, silent about the thermal soak. **No in-pipe pressure trace exists**, so steepening can only be checked against the 1 m spectrum and the
  backpressure tap; one fast transducer in the collector makes acceptance #10 a measurement — the cheapest high-value measurement in the roadmap.
* **GPU runtime is unmeasured**: §5.3 is launch-count arithmetic ⚠; "the 2 s target survives" is a claim about step counts. **float32** would double
  throughput and is blocked by the 17 Pa idle perturbation; the hydrostatic split is the escape.
* **Area jumps / end corrections.** `end_corr` (0.6 r) has no unique FV counterpart; carrying it as a gap length must be tested against the FD (the
  37→56 and 57→120 mm steps dominate the error in `audit_numerics`); a variable-area Riemann solver is the principled alternative. `test_batch_parity.py`
  should gain a two-`dx` case pinning that groups never mix.
* **Scope.** Stage 2 (§2.5) is what delivers "real backpressure dynamics" and it changes `source.py`'s contract (`p_port` becomes an input). Stage 1
  alone is a shock-capturing reformulation of a linear model and will barely move level or spectrum. Sequence grid + scheme + parity first, online cylinder
  second.

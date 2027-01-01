# Branch 7 Phase 1a — D3Q19 TRT + WALE LBM core: validation and measured budget

Status: **done** 2026-01-01. Deliverables: `exhaustsim/lbm3d.py` (kernel),
`tests/test_lbm3d.py` (10 tests, 8.4 s), `scratch/lbm3d_budget.py` (+ `.json`).
Environment: 16 cores, 7 GB, CPU only (`torch 2.16.0+cpu`, `cuda False`),
`OMP_NUM_THREADS=1`, numpy 2.6.0; no existing module or test modified.

## 1. What the module provides

`LBM3D(mask, dx_m, T, gamma, p0, nu_SI|nu, Lambda, sgs="wale"|"smagorinsky"|None,
Cw, Cs, nu_min, dtype, backend=None, periodic=(False,False,False))`

* D3Q19, TRT, per-cell `sgs` eddy viscosity (WALE / Smagorinsky), halfway
  bounce-back no-slip on `mask == False`, optional Guo body force.
* `set_inlet(axis, side, kind="pressure"|"velocity", u, rho, rho_amp, freq,
  phase)` — Dirichlet + non-equilibrium extrapolation; `freq` (lattice) makes
  the boundary pulsate, `u` carries the mean Mach. `set_outlet(axis, side, rho)`
  — pressure outlet. `add_sponge(axis, side, thickness, sigma_max, power, u,
  rho)` — ramp `sigma_max (d/thickness)^power`, `f += sigma (f_eq - f)`.
* `add_probe(ix,iy,iz)`, `run(n, record=True) -> {"t","rho","u"}` (lattice),
  `set_equilibrium`, `macroscopic`, `diagnostics`, `to_SI`/`from_SI`,
  `si_scales`, `duct_mask`, `equilibrium`, `linear_dispersion(k, nu)`.
* `backend="torch"` mirrors the same operator order in torch tensors, selected
  through `lbm_backend()` (`EXHAUSTSIM_BACKEND`, same pattern as
  `exhaustsim/backend.py`); body force is NumPy-only (`NotImplementedError`).

## 2. Nondimensionalisation (lattice units inside the kernel)

    dx_lat = 1, dt_lat = 1, c_s = 1/sqrt(3), rho0_lat = 1

| quantity | mapping | at dx = 4 mm, T = 551 K, gamma = 1.35 |
|---|---|---|
| speed of sound | `c = sqrt(gamma R T)` | 462.08 m/s |
| time step | `dt = dx / (sqrt(3) c)` | 4.9978e-6 s (200 088 steps/s) |
| velocity scale | `U0 = dx/dt = sqrt(3) c` | 800.3 m/s |
| density / pressure | `rho0 = p0/(R T)`, `p' = rho0 c^2 (rho_lat-1)` | 0.6406 kg/m3, 1.3679e5 Pa |
| viscosity | `nu_lat = nu_SI dt/dx^2`, Sutherland at 551 K | 4.45e-5 -> 1.390e-5 |
| lattice velocity | `u_lat = Ma / sqrt(3)` | Ma 0.15 -> 0.0866 |
| lattice frequency | `f_lat = f_SI dt` | 1 kHz -> 0.005 |
| 0.3 s of physical time | `0.3/dt` | 60 027 steps (spec 60 000) |

Constants, tagged in code: `Lambda = 3/16`, `C_w = 0.325`, `C_s = 0.17`,
`c_s = 1/sqrt(3)`, Sutherland `SUTH_MU/T` and `GAMMA_DEFAULT = 1.35` all
[literature]; `nu_min = 1e-6` [estimated] guard on `tau_+ > 1/2`. TRT uses the
ratio convention `tau_- = 1/2 + (tau_+ - 1/2)/Lambda`. Nothing was fitted.

## 3. Validation (measured vs analytic)

`tests/test_lbm3d.py`: 10 tests, 8.4 s, single thread, deterministic.

| # | case | reference | measured | dev. | tol |
|---|---|---|---|---|---|
| 0 | scales / SI round trip | `sqrt(gRT)`, `dx/(sqrt3 c)` | exact | 0 | 1e-12 |
| a | Poiseuille, ny 14 (H 12), nu 0.05, a 1e-6, 3 000 steps | `a/2nu (y-.5)(ny-1.5-y)`, 48/Re | u_max 3.5659e-4 vs 3.5750e-4, L_inf 0.255 %, f 833.82 vs 833.59 | 0.26 % / 0.03 % | 1 % / 2 % |
| b1 | plane wave, periodic 32x4x4, lambda 16, nu 0.01, 1 200 steps | `linear_dispersion`: c 0.574880, alpha 1.542e-3 (c_s 0.577350) | c 0.574838, decay 1.5287e-3 | 0.007 % / 0.86 % (0.44 % vs c_s) | 1 % / 10 % |
| b3 | first cut-on, square duct 16x16 walls, 600 steps | `c_s pi/H` = 0.113362 | omega 0.11079 | 2.27 % | 5 % |
| c | Taylor-Green 24x24x4, nu 0.003, 300 steps, fp32, WALE | finite, decaying, bounded nu_t | KE 0.7569, nu_t 1.05e-3 (0.35 nu), rho dev 4.1e-3 | bounded | - |
| c | same, Smagorinsky | " | KE 0.7322, nu_t 6.35e-4 (0.21 nu) | bounded | - |
| c | channel + walls + WALE, 2 000 steps | finite, symmetric | nu_t > 0 at walls, profile symmetric 1e-3 | - | - |
| d | `mesh3d.voxelize(collector, 8 mm)` mask (16,11,11), 900 fluid, inlet/outlet/sponge, 600 steps | steady, flux balance | q_in 1.4180, q_out 1.3796 (-2.7 %), mass drift 6.7e-4 | 2.7 % | 5 % |
| e | determinism, two 150-step runs (random rho seed) | bit-identical | `array_equal` True (rho, u) | 0 | exact |
| f | torch vs numpy, 16x8x8 duct, WALE, outlet+sponge, fp64, 25 steps | 1e-6 / 1e-9 | du 2.7e-16, drho 1.0e-15, dprobe 5.6e-16 | 0 | 1e-6 |

Development cross-checks (not in the test file): uniform flow conserved to
1e-16; shear mode decays as `exp(-nu k^2 t)` to 1 %; Guo force advances momentum
by exactly `a` per step; mass/momentum conserved to round-off. The Poiseuille
reference uses the halfway wall (y = 0.5 and ny - 1.5, H_eff = ny - 2 = 12),
hence the 0.26 % offset from `a H^2/(8 nu)`; the cut-on mode is 2.3 % low from
the wall-displaced effective width plus dispersion, as expected.

## 4. Measured compute budget

`scratch/lbm3d_budget.py --steps 20`, fp32, `nu_lat = 1.39e-5`, one numpy
thread. `cells` = bounding-box voxels (solid ones are updated too), `fluid` =
voxels inside the mask.

| case (4 mm) | mask | cells | fluid | SGS | ms/step | MLUPS | s / 0.3 s | h / 0.3 s |
|---|---|---|---|---|---|---|---|---|
| manifold | (402,38,32) | 488 832 | 66 693 | WALE | 244 | 2.00 | 14 648 | 4.1 |
| manifold | " | " | " | none | 89.5 | 5.46 | 5 374 | 1.5 |
| muffler | (551,51,45) | 1 264 545 | 672 815 | WALE | 1 106 | 1.14 | 66 388 | 18.4 |
| muffler | " | " | " | none | 310 | 4.08 | 18 582 | 5.2 |

`mesh3d` budget cells: manifold 90 036 (spec 87 k), muffler 908 300 (spec 946 k)
— the masks reproduce the spec's cell counts. Peak RSS 411 MB / 701 MB.
Run-to-run spread ~15 % (box load ~8 from other work); numbers are the best of
two runs. MLUPS_fluid is 7.5x lower because only 14 % / 53 % of the box is
fluid: an active-cell kernel would buy 6-7x on the manifold immediately.

**EXTRAPOLATION (not a measurement) to the RTX 5070 Laptop 8 GB**, using the
spec's §2.4 arithmetic only: 168 B/cell two-population fp32, 384 GB/s, 5.2-5.8
MLUPS per GB/s -> 2000 MLUPS tuned-kernel ceiling, 200 MLUPS PyTorch eager
[estimated], 50 MLUPS low column [estimated]:

| case | LU per 0.3 s | 2000 MLUPS | 200 MLUPS | 50 MLUPS |
|---|---|---|---|---|
| manifold (0.489 M cells) | 2.93e10 | 14.7 s | 147 s | 587 s |
| muffler (1.265 M cells) | 7.59e10 | 38 s | 380 s | 1 518 s |
| spec's claim (946 k, 2000 MLUPS) | 5.7e10 | 28 s | 284 s | 19 min |

This kernel moves 0.92 GB/s of the 168 B/cell traffic, i.e. it is bound by
numpy temporaries, not bandwidth, so scaling the measured number by bandwidth
would be meaningless; the extrapolation is a table lookup in the spec's
throughput columns and stays [estimated]. Bottom line: **the spec's 28 s per
0.3 s is a GPU-target number** that this CPU path cannot reach (muffler 18.4 h,
manifold 4.1 h here); reaching that column needs the CUDA/Triton path (Phase 1c
at the earliest). Phase 1b on this box is manifold-scale, short windows only
(a 0.02 s manifold window = 4 000 steps ~ 16 min).

## 5. Deviations from the spec

1. **Layout**: one flat `exhaustsim/lbm3d.py` with the torch mirror inside it,
   not an `exhaustsim/cfd3d/` package (`lbm.py` + `lbm_torch.py`). The backend
   switch follows `backend.py`'s `EXHAUSTSIM_BACKEND` pattern. Gate 1.9's file
   names differ; the gate itself (<=1e-6 fp64) passes at 3e-16.
2. **torch is a mirror, not the default**, and body force is NumPy-only
   (documented `NotImplementedError`); all measurements use NumPy.
3. **Bounding-box iteration**: solid voxels are updated then overwritten by
   bounce-back, so the spec's budget table implicitly assumes an active-cell
   kernel (see §4).
4. **One sponge per solver** (`add_sponge` overwrites) and its target is a
   fixed `(rho=1, u=0)`: on the collector case it acts as a partial blockage
   and leaves a bounded steady mass offset (+19 of 900 cells, flux balance
   still 2.7 %). Inlet+outlet absorption, or a sponge targeting the local
   running mean, needs the API extended.
5. **`pytest.mark.slow` is not registered** in this repo (no ini/pyproject, no
   `markers` in `tests/conftest.py`); the new tests avoid it.
6. **CI-scale gates only**: full-size 1.2 (57 mm x 1 m pipe vs Kirchhoff
   alpha), 1.4, 1.5 (merge collector vs `network`), 1.6, 1.7 (cycle residual)
   and 1.8 at 32^3/400 are not in this phase's test file. A small-duct cut-on
   check (1.4 frequency) and the 1.9 parity check are.

## 6. What Phase 1b still needs

* **Rig BCs**: the 4 mm manifold mask has fluid on one z face only (z 0/64,
  x 0, y 0), so inlet/outlet cannot sit on bounding-box faces — needs a port
  plane inside the mask, or a re-oriented rig, plus a second sponge.
* **Cycle iteration**: warm start from the 1-D field, 3 cycles spin-up then
  record; the `out/cfd3d/<case>.json` + `.npz` plumbing and the
  `sim["cfd3d"]["enabled"]` guard (default off, other paths bit-identical) do
  not exist yet; `sweep.py` needs `--cfd3d-dx` / `--cfd3d-cycles`.
* **Acoustic post-processing**: probes -> p(t) in SI, SPL per tone, DTW against
  the 1-D trace, far-field radiation (no 3-D far-field model yet), 40 kHz
  decimation (every 5th step at 4 mm).
* **Missing BC physics**: Robin impedance for 1 mm baffles / 3 mm perforates
  (`physics.perforate_specific_impedance`), wall acoustic boundary layer
  (0.2 mm, never a mesh), Darcy/Brinkman drag for packing — all cell-wise
  source terms still to add.
* **Performance**: active-cell list (skip solid voxels) and a GPU run of the
  torch path; the WALE gradient block is ~2.7x the rest of the step.

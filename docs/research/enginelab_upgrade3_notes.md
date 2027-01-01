# EngineLab Upgrade 3 — slice 1: engine-block / cylinder-head structural radiation

Status: **implemented**, default ON. New module `exhaustsim/mechanics.py`; flag `--mech-nvh` /
`--no-mech-nvh` (also `sim.mech_nvh.on`). No change to the network / TD solver architecture.
Spec: `docs/research/enginelab_realism_upgrade_v2.md` §Upgrade 3; continues
`enginelab_upgrade2_notes.md`.

## 1. Role and integration

A second, purely structural source of mic pressure, summed in the *same* complex harmonic domain
as the exhaust and intake paths (phase-coherent, `e^{-i k r}` delay convention of `sweep`), added
in Pa before every downstream stage (`synthesize`, envelope, `--raw-pa` output):

    p_mic(n) = p_exhaust(n) + p_intake(n) + p_block(n)

Files: `exhaustsim/mechanics.py` (new), `sweep.py` (`_mech_on`, `_x_total`, `_mech_frame`,
hooks in `_frame_transfer_single`, `_frame_transfer`, `td_frame` with `force_scale`),
`batched.py` (`transfer_batch`), `__main__.py` (flag), `web/studio_template.html` +
`web/studio.html` (JS `mechFrame` mirror), `web/ref.json` (re-baselined),
`tests/test_mechanics.py` (new, 15 tests, 10 s).

## 2. Force model (per cylinder, 720° cycle)

    F(theta) = A_p [p_cyl(theta) - p_amb]                       gas            [N]
             + m_recip r omega^2 [cos theta + lam cos 2 theta]  inertia        [N]
    T(theta) = [p_cyl(theta) - p_amb] dV/dtheta                 gas torque     [N m / rad]

| symbol | value | label |
|---|---|---|
| A_p = pi b^2/4 | 5.945e-3 m^2 | measured (b = 87 mm) |
| r = stroke/2 | 45.5 mm | measured (stroke 91 mm) |
| lam = r / l_rod | 0.3273 (l_rod 200.4 mm) | preset `rod_ratio` 1.527 |
| m_recip = m_piston + m_rod/3 | 0.483 kg (0.30 + 0.55/3) | **[estimated]** — parts not weighed |
| p_cyl(theta) | closed phase IVC→TDC re-integrated isentropic + same Wiebe as `cylinder0d` (a=5, m=2, 55°, SOC=0); open phase from `cyc["p_cyl"]` | from the 0-D solve, no new correlation |
| firing phases | `source.bank_tdc(eng)` → 1-5-3-6-2-4, 120° spacing, 6 fires / 720° | **reused**, not duplicated |

Gas / inertia peaks per cylinder: 870/0 5.81 / 0.24 kN · 3000/1 17.31 / 2.88 kN ·
6000/1 17.36 / 11.52 kN · 8000/1 16.01 / 20.49 kN. Inertia overtakes gas at 8000 rpm.

## 3. Modal bank — 16 modes (block + head + oil pan)

Material [literature]: block **cast iron** (S54B32 bare block ≈ 48 kg, `research/s54b32_engine.md`)
E 100 GPa, rho 7150, nu 0.26; head aluminium E 70 GPa, rho 2680, nu 0.33; sump steel E 210 GPa,
rho 7850. Geometry [estimated]: L_b = 6·91 = 0.546 m, wall height 0.20 m, width 0.22 m,
block wall 6 mm, head deck 10 mm, pan 1.5 mm, 3 sump bays; masses block 48 [lit], head 25 [est],
pan 3.5 [est] kg; zeta 2 % global/head, 3 % side walls, 5 % pan [est, 1-3 % band].
Deduced (not fitted): A_struct 0.547 m², a_eq 0.209 m, J_p 0.845 kg m², mass 76.5 kg.

| mode | f [Hz] | zeta | mass | psi(rms) | area [m²] | f_c [Hz] | sigma law |
|---|---|---|---|---|---|---|---|
| rigid_tx | 0 (mass 76.5 kg) | – | 76.5 kg | 1.000 | 0.547 | – | compact (ka)²/2 |
| rigid_roll | 0 (J 0.845) | – | 0.845 kg m² | 1.000 | 0.547 | – | compact |
| bend_1 | 2906.8 | 0.020 | 4.06 | 0.187 | 0.547 | – | compact |
| bend_2 | 8012.6 | 0.020 | 2.53 | 0.111 | 0.547 | – | compact |
| tors_1 | 2365.7 | 0.020 | 0.42 kg m² | 0.707 | 0.547 | – | compact |
| tors_2 | 4731.4 | 0.020 | 0.42 kg m² | 0.707 | 0.547 | – | compact |
| side_11/21/31/12 | 298.8 / 404.8 / 581.5 / 1089.1 | 0.030 | 7.64 | 0.707 | 0.218 | 2791 | Maidanik (f/f_c)² |
| head_11/21/31/12 | 589.6 / 836.6 / 1248.4 / 2111.3 | 0.020 | 4.20 | 0.707 | 0.120 | 1198 | Maidanik |
| pan_11/21 | 187.5 / 521.5 | 0.050 | 1.40 | 0.637 | 0.040 | 7975 | Maidanik |

Frequencies: plate (Kirchhoff) for the panels, Euler-Bernoulli beam for bend, thin-walled
closed-section torsion for tors. One geometric normalisation per drive channel
(`participation_scale`, gauge not a fit): `sum_m psi_m²/mass_m = 1/M_dp`, M_dp = 0.5·M_tot.

Share of radiated power: 870/0 rigid roll 79 %, rigid tx 21 % · 3000/1 rigid 75 %, side_11 11 %,
head_11 9 % · 6000/1 side_11 53 %, head_11 29 %, rigid 15 % · 8000/1 side_11 53 %,
rigid roll 29 %. The 300 Hz side-wall panel lands on the 6000 rpm firing order (300 Hz).

## 4. Modal response and radiation chain (reuses the Branch-6 conventions)

`H(f) = 1 / [m (w_n² - w² + i·2 zeta w_n w)]` — the `shell_vib.modal_transfer` form, exposed here
as `mechanics.modal_transfer`. Modal force per order = force harmonic × firing phasor sum
`Σ_c psi_c exp(-i 2 pi n tdc_c/720)`; |q| peaks at f_n, −3 dB at f_n(1 ± zeta), 1/w² above
(both tested).

Radiation (Branch-6 chain, `sigma` → `Pi_rad` → far field):

    v_pk = w |q| s_ratio ;  Pi_m = rho c sigma A v_pk² / 2 ;  p_rms² = rho c Pi_tot / (n_pi r²)
    p(n) = sqrt(2 p_rms²) · e^{i arg(coh)} · (ext/ext0) · exp(-i k r) / r

rho = 1.204 kg/m³, c = 343 m/s [literature]; n_pi = 2 (ground on, half space) or 4 (free field);
r = |block centre − mic| = x_total + d_mic in the `exterior.py` coordinate frame (4.910 m at
`mic.dist` 1.0 + x_total 3.826 m); ground pattern = `exterior.tail_factor` normalised to its
DC limit so the image doubling is counted once.

## 5. Silence

`force_scale = 0`, or an all-zero force waveform: every harmonic is exactly `0.0`
(`np.all(out == 0.0)` asserted, not a tolerance). No un-driven oscillator: the two rigid modes
(`f = 0`) respond only to the harmonic force, there is no free running sine. `--no-mech-nvh`
reproduces the exhaust-only frame bit-for-bit (`test_mechanics.py`).

## 6. Levels vs the exhaust path (same mic, SPL / dBA re 20 µPa, 20 Hz-5 kHz orders)

| point | nmax | exhaust-only | block-only | total | dSPL | dBA |
|---|---|---|---|---|---|---|
| 870/0 | 689 | 82.32 / 63.60 | 73.65 / 48.95 | 80.01 / 63.68 | −2.31 | +0.08 |
| 749.3/1.0 | 800 | 108.82 / 85.13 | 81.43 / 49.13 | 108.68 / 85.11 | −0.14 | −0.02 |
| 3000/1.0 | 200 | 114.09 / 100.31 | 84.52 / 75.13 | 114.16 / 100.41 | +0.08 | +0.10 |
| 6000/1.0 | 100 | 107.10 / 97.02 | 91.46 / 86.55 | 107.31 / 97.59 | +0.21 | +0.58 |
| 8000/1.0 | 75 | 108.64 / 103.98 | 86.98 / 81.45 | 109.06 / 104.37 | +0.41 | +0.39 |
| 5925/0 | 101 | 98.49 / 91.48 | 72.65 / 67.35 | 98.50 / 91.50 | +0.01 | +0.02 |
| 8000/0 | 75 | 97.01 / 90.81 | 82.64 / 74.58 | 96.64 / 90.61 | −0.36 | −0.21 |

Ordering is the physically sane one: the block sits 30 dB (3000 WOT), 15.6 dB (6000) and 21.7 dB
(8000) below the tailpipe at WOT, and only 8.7 dB below at idle — the block share is largest at
idle, as in the literature. The idle SPL *drops* 2.31 dB because the block centre is 3.83 m
further from the mic and the 43.5 Hz firing line there lands near half a wavelength out of phase
with the tailpipe (a deterministic comb effect of the block position, dBA barely moves).
The half-order (n mod 6 ≠ 0) content is the mode-shape-weighted cylinder phasor sum, 35-45 dB
below the firing lines — the exhaust source itself has none.

## 7. Known limits (do not fit; slice 2)

* **Cylinder peak pressure.** The 0-D charge peaks at 30 bar at TDC (Wiebe adds a broad hump to
  28 bar at 30° ATDC) against 60-80 bar for a real S54 at WOT, so the gas force is ~2× low and
  the block level is likely ~6 dB low. Cutting the fuel does *not* silence the block
  (`q_tot = 0` still leaves the compression force); exact silence needs zero force.
* **Rigid-body radiation.** Net-force / net-torque rigid modes radiate as dipoles
  (σ ∝ (ka)⁴); the compact monopole law (ka)²/2 over-predicts the rigid share (79 % of the power
  at idle) by ~12 dB at 43.5 Hz.
* **Global modes too high.** bend_1 2.9 kHz, tors_1 2.4 kHz vs 150-600 Hz reported for inline-6
  blocks: the thin-wall box section ignores the crank/bearing compliance. Mid-band power is
  dominated by the panels, so the level effect is small, but the frequencies are not trustworthy.
* Not in this slice: combustion-excitation variability (cycle-to-cycle, per-cylinder), structure
  → tailpipe re-radiation, engine-bay geometry and shielding, accessories, oil-pan accompaniment.
* Uncertain absolute level: ±6 dB is realistic; only the *relative* ordering is claimed.

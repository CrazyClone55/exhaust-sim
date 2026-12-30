# `exhaust-sim` EngineLab Realism Upgrade Guide (v2 — GPU time-domain edition)

> **Status: DEFERRED.** Implement after `feat/nonlinear-1d-td-solver` (Branch 4) is complete,
> on a dedicated branch `feat/enginelab-dynamics-and-mastering`. Captured verbatim from the
> user's guide, 2026-12-30. Supersedes the earlier 4-upgrade capture in
> `docs/research/enginelab_realism_upgrade.md` (that one is kept for its two-way scavenging
> recipe, which v2 expands into Upgrade 1).
>
> Open `main` check items from v1 that are still valid: keep `--raw-pa --mono --solver linear`
> green (`test_js_parity.py`, `test_batch_parity.py`, `validate_spectrum.py`), vectorise in
> PyTorch/CUDA with NumPy fallback, expose `--master` / `--stereo` in
> `web/studio_template.html` and rebuild via `python3 web/build.py`.

## Objective
Integrate the proven physical and psychoacoustic mechanisms from **EngineLab**
(`thermoacoustic-architecture.md`) onto `exhaust-sim`'s GPU-accelerated time-domain solver
(`Branch 4+`). Because `exhaust-sim` runs offline on a GPU (RTX 5070) rather than fighting a
strict 4.167 ms real-time CPU callback, we can run full-band compressible Euler wave physics
without EngineLab's 1.5 kHz multirate crossover compromises while adopting its best
thermodynamic, mechanical, and radiation laws.

Execute sequentially on a dedicated branch (`feat/enginelab-dynamics-and-mastering`) after
`feat/nonlinear-1d-td-solver` (Branch 4) is complete.

---

## Critical Physics Invariants (Learned from EngineLab Audits)
Enforce these three rules across all branches to avoid known acoustic traps:
1. **Ambient Density Tailpipe Radiation (`ρ_ambient`):** Volume velocity `Q` is continuous across the hot-to-cold gas interface at the tailpipe exit. Far-field monopole pressure `p = ρ_ambient · (dQ/dt) / (4πr)` **must** use cold ambient air density (`ρ_ambient`), never hot exhaust gas density (which under-predicts volume by 4–12 dB).
2. **Reactive-First Muffler Attenuation:** Never apply heavy linear broadband damping inside a closed collector-to-outlet feedback loop—it compounds on every wave reflection and erases low-end bass fundamentals (`50–150 Hz`). Attenuate primarily via **reactive area expansion ratios and Helmholtz side-branches**, keeping resistive wall damping strictly physical (Kirchhoff thermo-viscous + perforated impedance).
3. **Plane-Mode Cutoff Filter (`f_c`):** Apply a 4th-order Butterworth low-pass filter per pass at each duct's physical transverse cut-on frequency `f_c = 1.8412 · c / (2π · r)` so higher-order transverse modes scatter naturally instead of ringing artificially in 1-D tubes.

---

## Upgrade 1: Two-Way 0D Cylinder Chamber & Characteristic Valve Coupling
**Why:** Currently, `source.py` injects a one-way blowdown pulse without feeling backpressure waves reflecting from the collector or muffler. Real low-end rumble (`0.5x` and `1.0x` engine orders) comes from exhaust reflections interacting with open exhaust valves during overlap.
- **Target Files:** `exhaustsim/source.py`, `exhaustsim/network.py`
- **Implementation:**
  - Replace the one-way blowdown ODE with a **0D finite cylinder reservoir** (tracking instantaneous chamber pressure `P_cyl`, temperature `T_cyl`, volume `V(θ)`, and species mass: air, fuel, burned gas).
  - Solve bidirectional compressible isentropic nozzle flow (subcritical and choked) across the intake and exhaust valves coupled directly to the live time-domain boundary pressure `P_port(t)` in the adjacent runner cell at every time step (`dt = 1 / fs`).
  - Carry residual burned gas fraction and trapped mass into the next firing cycle so collector pressure waves dynamically modulate subsequent combustion pulses.
- **Verification:** Idle and low-RPM sweeps generate natural sub-harmonic (`0.5x` and `1.0x` order) growl from collector wave scavenging without artificial jitter hacks.

---

## Upgrade 2: Coupled 1-D Pre-Cylinder Intake & Plenum Simulation
**Why:** Static `ve_curve` lookups miss ram-air charging peaks, intake manifold vacuum drop on throttle lift-off, and the distinct acoustic signature of Individual Throttle Bodies (E46 M3 S54) vs. single-throttle plenums (350Z / Audi S4).
- **Target Files:** `exhaustsim/intake.py`, `exhaustsim/source.py`, `data/*.json`
- **Implementation:**
  - Extend the 1-D compressible time-domain solver upstream of the intake valves: `Ambient Snorkel -> Airbox Plenum -> Throttle Body (per-cylinder ITBs vs. single plenum throttle) -> Individual Intake Runners -> Intake Valve`.
  - Compute cylinder trapped air mass dynamically by integrating instantaneous mass flow across the intake valve (`m_trapped = ∫ mdot_intake dt`), capturing Helmholtz ram-charging torque peaks and intake reversion pulses.
  - Couple live manifold vacuum (`P_plenum`) into combustion and overrun logic so snapping the throttle shut drops cylinder pressure into deep vacuum (`< 35 kPa`), triggering natural lean afterfire pops.
  - Add an optional compressor + intercooler volume + pressure-ratio-triggered bypass/dump valve block for forced-induction presets (`audi_s4`).
- **Verification:** Removing static `ve_curve` overrides still produces realistic torque curves via runner ram-tuning, and throttle lift-off triggers realistic intake suction + vacuum-driven exhaust burbles.

---

## Upgrade 3: Modal Structural Radiation of Engine Block & Cylinder Heads
**Why:** Real engine recordings include mechanical block/head vibration and combustion knock/thump radiating from the engine bay alongside exhaust and intake sound.
- **Target Files:** `exhaustsim/mechanics.py` (new), `exhaustsim/audio.py`, `data/*.json`
- **Implementation:**
  - Compute instantaneous piston gas force, reciprocating inertia force, bearing reaction, and side thrust per cylinder at each time step.
  - Evolve a bank of `12–16` damped modal oscillators (`q'' + 2ζωq' + ω²q = F_modal / m_modal`) representing engine block and cylinder head structural modes (inferred from bore, stroke, cylinder count, and material, or read from preset `structural_nvh` tables).
  - Radiate structural surface velocity to the virtual microphone with `1/r` decay and path delay (`r / c`), avoiding synthetic crankshaft sine oscillators or fake rattle noise.
- **Verification:** Mechanical block radiation scales physically with cylinder pressure and RPM, adding authentic engine-bay punch under load while producing exact silence when combustion force is zero.

---

## Upgrade 4: Dynamic Crankshaft Inertia & Drivetrain Schedules
**Why:** Pre-scripted linear RPM ramps (`1500 -> 8000 RPM`) sound artificially smooth ("on rails"). Real engines accelerate in discrete combustion pulses and exhibit flywheel inertia, rev-hang, and shift dynamics.
- **Target Files:** `exhaustsim/dynamics.py` (new), `exhaustsim/sweep.py`, `exhaustsim/__main__.py`
- **Implementation:**
  - Add `--schedule dynamic` (alongside `dyno`/`gears`/`json`) that integrates instantaneous crankshaft angular velocity `ω(t)` from firing cylinder combustion torque minus pumping/friction losses, flywheel inertia (`J_flywheel`), and gearbox/aerodynamic drag.
  - Allow instantaneous crank speed ripple (`Δω` per firing stroke) at low RPM (`< 1500 RPM`) to modulate firing intervals organically, creating authentic idle lope/chop.
  - Support automated downshift rev-match throttle blips and brief WOT upshift ignition-cut torque drops (DCT/SMG shift *brap*).
- **Verification:** Idle exhibits organic rotational lope, and multi-gear pulls show realistic rev-drop and shift transients.

---

## Upgrade 5: Psychoacoustic Mastering & Binaural Stereo Spatialization
**Why:** Raw physical pressure waveforms have sharp transient spikes that leave average loudness low (`-17 dBFS`) and sound dry/clinical on consumer headphones compared to finished recordings.
- **Target Files:** `exhaustsim/exterior.py`, `exhaustsim/audio.py`, `exhaustsim/__main__.py`
- **Implementation:**
  - **Scientific vs. Mastered Modes:** Enable `--master --stereo` by default for WAV rendering, while preserving `--raw-pa --mono` for scientific SPL validation and parity tests.
  - **Sub-Bass Body & Soft Saturation:** Add a phase-coherent low-shelf warmth boost (`50–130 Hz`), a soft-knee `tanh` microphone-capsule saturation stage above `115 dB SPL` (rounding sharp shock peaks into warm analog growl), and a slow-attack (`50 ms`) broadcast compressor.
  - **True Dual-Ear Stereo Observer:** Compute independent geometric path delays (`r / c`), `1/r` decay, `ka` directivity, and Miki porous asphalt ground reflections for **Left Ear** and **Right Ear** mic positions (`0.18 m` head spacing) so dual tailpipes, front intake, and single-bank overrun pops have natural 3-D width without artificial panning.
  - **Optional Outdoor Impulse Response:** Support convolving with a short early-reflection outdoor/asphalt IR (`sim.reverb_wet = 0.12`).
- **Verification:** `--raw-pa --mono` passes all existing `tests/check_audio.py` checks; `--master --stereo` outputs rich, wide, clip-free 2-channel 48 kHz WAVs with full low-end rumble.

---

## Global Rules for AI Agent
1. **Preserve Parity & Scientific Modes:** Keep `--solver linear --raw-pa --mono` functional so `tests/test_js_parity.py`, `tests/test_batch_parity.py`, and `tests/validate_spectrum.py` remain 100% green.
2. **GPU Execution:** Implement all new time-domain boundary solvers, modal oscillator banks, and stereo convolution passes in vectorized PyTorch/CUDA (`backend.py`) with NumPy CPU fallback.
3. **Web Studio Sync:** Expose `--master` and `--stereo` controls in `web/studio_template.html` and rebuild `web/studio.html` via `python3 web/build.py`.

# `exhaust-sim` EngineLab Realism Upgrade Guide

> Deferred roadmap: implement sequentially on a dedicated branch
> `feat/enginelab-dynamics-and-mastering` after Branch 4
> (`feat/nonlinear-1d-td-solver`) and the remaining roadmap branches are done.
> Captured verbatim from the user's guide (2026-12-30).  Status: **not started**.

## Objective
Integrate the four core perceptual and physical mechanisms that make **EngineLab** sound organic, warm, and dynamic—without sacrificing `exhaust-sim`'s superior compressible Euler gas dynamics, Miki ground reflection, or calibrated SPL accuracy.

Execute these upgrades sequentially on a dedicated branch (`feat/enginelab-dynamics-and-mastering`) after `feat/nonlinear-1d-td-solver` (Branch 4) is complete.

---

## Upgrade 1: Two-Way Cylinder Scavenging & Backpressure Coupling
**Why:** Currently, `source.py` injects a one-way blowdown pulse into the exhaust header without feeling pressure waves reflecting back from the collector, H-pipe, or muffler. In real engines (and EngineLab), exhaust backpressure waves interact with the open exhaust valve, creating organic pulse-to-pulse scavenging variations and deep low-end burble.
- **Target Files:** `exhaustsim/source.py`, `exhaustsim/network.py` (time-domain boundary condition)
- **Implementation:**
  - Couple the cylinder blowdown ODE directly to the live time-domain pressure `P_port(t)` in the first spatial cell of each primary runner at every time step (`dt = 1 / fs`).
  - Calculate instantaneous mass flow through the exhaust valve using the true pressure ratio `P_port(t) / P_cyl(t)` (supporting both choked sonic flow and subsonic/reverse scavenging flow when `P_port > P_cyl` during valve overlap).
  - Ensure cylinder residual gas fraction and trapped mass carry over into the next firing cycle so header reflections subtly modulate subsequent combustion pressures.
- **Verification:** Low-RPM idle and partial-load sweeps exhibit natural sub-harmonic (`0.5x` and `1.0x` order) low-frequency growl caused by real collector wave scavenging.

## Upgrade 2: Dynamic Crankshaft Inertia & Throttle-Blipped Schedules
**Why:** Linear RPM ramps (`1500 -> 8000 RPM` in a straight line) sound artificially smooth ("on rails"). EngineLab simulates rotational crankshaft dynamics so individual cylinder torque pulses micro-accelerate the flywheel at low RPM, and throttle blips/shifts have realistic rev-hang and mechanical bounce.
- **Target Files:** `exhaustsim/dynamics.py` (new), `exhaustsim/sweep.py`, `exhaustsim/__main__.py`
- **Implementation:**
  - Add an optional physics-based drivetrain/flywheel integrator (`--schedule dynamic` or `--throttle-curve`) alongside existing `dyno`/`gears` schedules.
  - Integrate instantaneous crankshaft angular velocity `ω(t)` from firing cylinder combustion torque minus pumping/friction losses, flywheel inertia (`J_flywheel`), and aerodynamic/gearbox load.
  - Allow instantaneous crank speed ripple (`Δω` per firing stroke) at idle (`< 1500 RPM`) to modulate firing intervals organically, eliminating mechanical metronome pacing.
- **Verification:** Idle audio exhibits authentic rotational lope/chop, and gear shifts (`--schedule gears`) show realistic rev-drop dynamics rather than linear interpolation.

## Upgrade 3: Psychoacoustic Warmth, Soft Saturation & Sub-Harmonic Body
**Why:** Raw, unmastered physical pressure waveforms (`audio.py`) have sharp needle-like transient peaks that force low average loudness (`peak_dbfs: -17 dB`) and sound thin/clinical on consumer headphones and speakers compared to EngineLab's warm, full-bodied output.
- **Target Files:** `exhaustsim/audio.py`, `exhaustsim/__main__.py`
- **Implementation:**
  - Add a toggleable mastering chain (`--master` on by default for WAV playback, `--raw-pa` to preserve uncalibrated linear Pascal export for scientific validation).
  - **Sub-bass body enhancement:** Apply a gentle, phase-coherent low-shelf / dynamic harmonic warmth filter (`50–140 Hz`) that restores chest-thump rumble on standard playback gear without clipping.
  - **Asymmetric tube/microphone saturation:** Apply a soft-knee hyperbolic tangent (`tanh`) microphone-capsule saturation stage above `115 dB SPL` so sharp shock peaks round off into warm analog growl instead of harsh digital clicks, boosting perceived loudness safely toward `-3 dBFS`.
  - **Dynamic range leveling:** Add a slow-attack (`50 ms`), program-dependent broadcast compressor so quiet idle (`65 dBA`) and screaming redline (`115 dBA`) are both rich and audible in a single sweep.
- **Verification:** `tests/check_audio.py` continues to pass in `--raw-pa` mode; `--master` WAVs sound noticeably fuller, warmer, and punchier across laptop speakers and headphones without digital clipping.

## Upgrade 4: True Stereo Binaural / Dual-Tip Spatialization & Outdoor Reverb
**Why:** Exporting mono WAVs collapses the dual-bank stereo image (left vs. right exhaust tips, driver-side intake vs. rear tailpipes) into a flat center point.
- **Target Files:** `exhaustsim/exterior.py`, `exhaustsim/audio.py`, `exhaustsim/__main__.py`
- **Implementation:**
  - Add `--stereo` (2-channel WAV export, keeping `--mono` available for legacy parity tests).
  - Compute independent complex transfer functions and path delays (`R1_L`, `R1_R`, plus left/right asphalt ground reflections) for **Left Ear** and **Right Ear** listener positions separated by head width (`0.18 m`) + interaural time/level difference (ITD/ILD).
  - Pan Bank A / Left tailpipe, Bank B / Right tailpipe, and the front intake tract accurately in 3-D space so single-bank overrun pops ping-pong naturally across the stereo field.
  - Convolve the exterior output with a short, parameterized outdoor/street acoustic impulse response (early asphalt/wall reflections decaying over `120–250 ms`, dry/wet mix knob `sim.reverb_wet = 0.15`).
- **Verification:** Stereo WAV output (`2 channels, 48 kHz`) renders with clear spatial width between intake induction, dual tailpipes, and overrun pops.

---

## Global Rules for AI Agent
1. **Preserve Scientific Mode:** Always keep `--raw-pa --mono --solver linear` functional so `tests/test_js_parity.py`, `tests/test_batch_parity.py`, and `tests/validate_spectrum.py` remain 100% green.
2. **GPU Acceleration:** Run the new time-domain boundary coupling and convolution/reverb passes in PyTorch/CUDA (`backend.py`) so 5-second sweeps continue rendering faster than real time.
3. **Update Web Studio:** Expose `--master` and `--stereo` toggles in `web/studio_template.html` and rebuild `web/studio.html` via `python3 web/build.py`.

# Fluid-dynamics visualization exporter (deferred feature spec)

> **Status: DEFERRED** (user 2026-12-30: "for later, we should implement these at some point,
> maybe after we finish the branches"). Implement on its own branch after Branch 4 (the
> source of the fields) and preferably after the EngineLab branch, because the pressure /
> temperature / velocity arrays come straight out of `exhaustsim/td.py`.

## Ask (verbatim from the user)
Add a fluid-dynamics visualization exporter (`exhaustsim/viz.py` + `--viz-mp4 out/pull.mp4`
CLI flag) powered by the Branch 4 time-domain solver fields:
1. Record downsampled (60 fps) spatial arrays of pressure `P(x, t)`, gas temperature
   `T(x, t)`, and flow velocity `u(x, t)` along every pipe segment, plus instantaneous mic
   waveform/spectrogram.
2. Render a synchronized multi-panel animation (using Matplotlib + ffmpeg/imageio) showing:
   - Top panel: Schematic of the dual-bank exhaust system colored live by gas temperature and
     glowing shockwave pressure pulses traveling through the headers, H-pipe, muffler, and
     tailpipes.
   - Middle panel: Live Space-Time (x-t) wave diagram showing forward blowdown pulses and
     backward muffler reflections colliding in real time.
   - Bottom panel: Scrolling acoustic waveform + live RPM/load/dBA telemetry, muxed directly
     with the rendered WAV audio into a playable MP4 video.
3. Also update the `web/studio.html` exhaust schematic to animate real pressure-wave colormaps
   from the solver frames.

## Design notes to keep when implementing
- **Source of truth:** the Branch 4 TD solver state `U = [ρ, ρu, ρE]` per cell per sub-step.
  Record at 60 fps (`fs / 60 = 800` audio samples per frame) — i.e. sample the state every
  `n_sub * 800` sub-steps, not interpolated post-hoc. Derive `p = (γ−1)(ρE − ½ρu²)`,
  `T = p/(ρR)`, `u` from the conserved state. Keep a per-frame snapshot + cell map
  (bank, segment name, x coordinate, area) so the schematic can lay cells out along the pipe
  drawing and the x-t diagram can use arc length `s` from the valves.
- **Memory:** full two-bank grid ≈ 478 cells at `dx = 10 mm`; 60 fps × 8 s = 480 frames ×
  478 cells × 3 fields × float32 ≈ 2.7 MB — trivial. Store as `.npz` so a render can be
  re-plotted without re-running the solver (`--viz-from-cache`).
- **Panels:** Matplotlib (`Agg`), three `GridSpec` rows. Top: pipe schematic drawn from the
  preset geometry (same coordinates as the studio SVG), `imshow`/`LineCollection` colored by
  `T`, overlaid marker/glow scaled by `p − p_amb`. Middle: `pcolormesh` of `p(s, t)` history
  (append a column per frame, keep last ~2 s window or full pull). Bottom: scrolling mic
  waveform + text telemetry (rpm, load, dBA from `report`/`audio.a_weight`).
- **Muxing:** write frames to ffmpeg via `imageio-ffmpeg` or `ffmpeg -f rawvideo` stdin at
  60 fps, H.264 `yuv420p`, mux the WAV (`out.m4a`/WAV) with `-shortest`; if ffmpeg is absent,
  fall back to GIF or `.mp4`-less PNG sequence with a clear message (do NOT silently produce
  a broken file).
- **Studio:** `web/studio_template.html` schematic gets a pressure-wave colormap animation
  from a small solver-frame JSON (or procedural approximation from the existing JS mirror
  when the TD frames are absent); rebuild `web/studio.html` with `python3 web/build.py`.
- **CLI:** `--viz-mp4 PATH`, optional `--viz-fps 60`, `--viz-fields p,T,u`; should compose
  with `--schedule dyno|gears|dynamic`; keep all existing flags and parity tests untouched
  (`--viz-mp4` is opt-in, does not change the WAV or JSON).
- **Tests:** a small `tests/test_viz.py` that runs a 0.5 s render with `--viz-mp4` and
  asserts the mp4 exists, has 2 video+audio streams / duration ≈ render duration, and the
  recorded `.npz` arrays have the right shapes and finite values.

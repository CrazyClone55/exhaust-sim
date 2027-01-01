# Fluid-dynamics visualization exporter (implemented)

> **Status: IMPLEMENTED** (branch `feat/fluid-viz-exporter`). `exhaustsim/viz.py` +
> `--viz-mp4/--viz-cache/--viz-from-cache/--viz-fps/--viz-size/--viz-fields` in
> `exhaustsim/__main__.py`; tests in `tests/test_viz.py`; results at the end of this file.
> The web-studio half of the ask (live schematic animation in `web/studio.html`) is **not**
> done and remains deferred (see "Left for later" at the bottom).

Original spec (kept verbatim for the record) below.

> **Status (original): DEFERRED** (user 2026-12-30: "for later, we should implement these at some point,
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

## Results (implementation, branch `feat/fluid-viz-exporter`)

**What was built**
- `exhaustsim/viz.py` — `record()` (TD state recorder), `record_and_render()`,
  `render_from_cache()`, `find_ffmpeg()`; CLI `--viz-mp4 PATH`, `--viz-cache PATH`,
  `--viz-from-cache PATH`, `--viz-fps 60`, `--viz-fields p,T,u`, `--viz-size 1280x720`
  (all `--solver td`, `sweep`). The recorder is only entered when `--viz-mp4` or
  `--viz-cache` is given: `tests/test_viz.py::test_recorder_is_noop` checks the WAV is
  byte-identical with and without the flag.
- Recording: one animation frame = `fs/fps` = 800 audio samples of marching
  (`n_sub · 800` solver substeps, `n_sub` ≈ 441–883 at `dx = 0.15 m`, `cfl = 0.9`), and
  `p = (γ−1)(ρE − ½ρu²)`, `T = p/(ρR)`, `u = ρu/ρ` are taken from the conserved state `U`
  at the frame boundary. Nothing is interpolated between frames.
- `.npz` cache: `p`, `T`, `u` as `(frames, cells) float32`, `rpm`, `load`, `dba`, `spl`,
  `t`, the embedded WAV, the static cell map (`cell_bank`, `cell_label`, `cell_x`
  (arc length from the valves, left-to-right per bank), `cell_area`, `cell_dx`) and a JSON
  `meta` (preset, schedule, fps, fs, dt, substeps/frame, grid, floor counters, limiter
  diagnostics). `--viz-from-cache PATH` re-renders with no solver run and no WAV.
- Render: Matplotlib `Agg` + `GridSpec(3, 1)`; frames piped as rawvideo to `ffmpeg`
  (libx264, `yuv420p`, AAC audio from the rendered WAV, `-shortest`). Without ffmpeg the
  renderer writes a PNG sequence and says so.

**Measured (2.5 s dyno pull, 1500→8000 rpm, `--viz-fps 60`, 1280x720)**
```
command: sweep --solver td --schedule dyno --rpm 1500 8000 --dur 2.5 --frame-dt 0.25 \
         --td-dx 0.15 --td-dx-dia 0.05 --td-cfl 0.9 --td-cycles 2 --td-min-cycles 2 \
         --td-n-per 48 --out out/viz_dyno_pull.wav \
         --viz-mp4 out/viz_dyno_pull.mp4 --viz-cache out/viz_dyno_pull.npz --viz-fps 60
grid          126 cells (2 banks), dx = 0.15 m, dx_dia = 0.05 m
timing        6 min 51 s total = 19.6 s TD frames (11 frames, 2 cycles each)
              + 347.6 s recording march (98 448 substeps, avg 2.3 s per 60 fps frame)
              + 36.6 s MP4 encode (150 frames, 0.24 s/frame)
cache         730 728 B  (150 x 126 float32 x 3 fields + cell map + 120 001-sample WAV)
mp4           1 085 514 B (1.09 MB), h264 yuv420p 1280x720, 150 frames @ 60 fps,
              duration 2.500 s, AAC 48 kHz, 2.496 s
fields        T 914–1162 K over the acoustic cells (h_stub lumped branch pinned at the
              display ceiling 2577 K), p 72–114 kPa, |u| up to 264 m/s, all finite,
              solver floors 0/0/0
limiter       238 cell-frame hits over 150 x 126 cells (0.013 %), 12 cells touched
```

**Recording-path caveat (documented, display-side only)**
The Branch 4 TD state is only valid over the 2–4 valve cycles the audio path marches from
a linear-field warm start. Marching it continuously at full load, the lumped dead-end
branches (`h_stub`, `s1`, perforate cavities, `dia` orifices) leave the physical band
after ~0.5 s and the run eventually floors out to the ambient state (measured with
`dx = 0.15, cfl = 0.9`: `p` up to 213 kPa and `T` to 2470 K at `h_stub` at t ≈ 0.7 s, NaN
by t ≈ 1.0 s). The recorder therefore (a) re-warms the TD state from the linear field at
the current operating point every `restart_s = 0.25 s` (the same warm start the sweep uses
per frame; 9 restarts in the 2.5 s pull, recorded in `meta`), and (b) holds `T`, `ρ`, `u`
inside a physical band as a safety net, reporting the hit count in
`meta["march"]["limiter"]`; cells ever touched are drawn neutral grey in the schematic and
excluded from the x-t map. Neither measure touches the acoustic model, `source.py`,
`sweep.py`, `noise.py` or `network.py`, and neither is active in the audio path.

## Left for later
- **Web studio animation** (ask item 3, explicitly optional in this pass): the schematic in
  `web/studio_template.html` is untouched; `web/studio.html` not rebuilt. A natural next
  step is to read the `.npz` cache from `web/` and drive the existing SVG pipe cells with
  the recorded `T`/`p` frames.

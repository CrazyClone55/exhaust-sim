# HRTF / head-shadow notes (EngineLab Upgrade 5, slice 2)

Companion to `exhaustsim/stereo.py` slice 2 (`hrtf_*`, `head_model`,
`apply_head_shadow`, `apply_head_pair`), the JS mirror in
`web/studio_template.html` (`HRTF`, `hrtfAlpha`, `hrtfWoodworthDelay`,
`hrtfShadowCoeffs`, `hrtfDelayCorrection`, `hrtfAngles`, `hrtfApplyPair`) and
the slice documentation in `docs/research/enginelab_upgrade5_notes.md`.

Confidence tags used throughout, as in the rest of the repo:
`[literature]` = published value or equation; `[estimated]` = the model
evaluated on this simulator's own geometry (no free parameter fitted to the
renders); `[measured]` = a number read off a render.

## Why a head at all

Slice 1 (`rendered ears`) already produces a true dual-ear pair: two observer
positions 0.18 m apart, each ear with its own 1/r, air delay, ka mouth
directivity and Miki porous-asphalt ground reflection, summed coherently. That
captures the geometry-only interaural difference, and its ILD is bounded by the
1/r term: `20 log10(r_R/r_L) = 0.23 dB` for the near tailpipe of the stock
preset (`[measured]` in slice 1: 0.1-0.9 dB broadband, growing only to ~1 dB
above 4 kHz where directivity and the ground comb add to it).

A real head is an obstacle. Above `ka ~ 1` the shadowed ear is fed by
diffraction round the sphere rather than by the direct wave, so the ILD is
5-15 dB at 4-8 kHz for a source at 90 deg azimuth `[literature]` (the standard
summary number for human heads). The stock geometry is a *small* azimuth case -
the tailpipes sit ~8.5 deg off the median plane (0.15 m lateral at 1.0 m
range) - so the physically expected ILD here is 3-4 dB at 4-8 kHz, not 10 dB;
the slice-1 geometry alone gives 0.2-1 dB there.

## The model: Brown & Duda (1998) rigid sphere

C. P. Brown and R. O. Duda, "A structural model for binaural sound synthesis",
IEEE Trans. Speech Audio Process. 6(5), 476-486, 1998.

Pieces used, with `a` the head radius and `theta` the angle at the head centre
between the source direction and **that ear's own axis** (theta = 0: source
straight out along the ear axis, the ear is the bright spot; theta = pi/2:
source in the median plane; theta = pi: source at the opposite ear):

| piece | equation | status |
|---|---|---|
| head-shadow filter | `H(s, theta) = (1 + alpha s/(2 w0)) / (1 + s/(2 w0))`, `w0 = c/a` | `[literature]` |
| high-frequency gain | `alpha(theta) = (1 + alpha_min/2) + (1 - alpha_min/2) cos(pi * min(theta/theta_min, 1))` | `[literature]` |
| arrival time | `tau(theta) = -(a/c) cos(theta)` (theta <= pi/2); `(a/c)(theta - pi/2)` (theta > pi/2) | `[literature]` (Woodworth arc delay) |
| head radius | `a = 0.0875 m` | `[literature]` adult mean |
| shadow floor | `alpha_min = 0.1` (-20 dB) | `[literature]` |
| shadow edge | `theta_min = 150 deg` | `[literature]` |
| speed of sound | `c = 343.0 m/s` | repo constant (`stereo.C_AMB`) |

Nothing in the list above is fitted to this simulator, to the E46 M3, or to any
render. The only choices that belong to *this* port are:

- **which source direction** feeds theta: the dominant (nearest) tailpipe tip
  of the bank, `stereo.head_direction` / `head_angles`. `[approximation]` -
  the ear signal also carries the other bank's tips, the ground-reflected
  path, the intake mouth and block radiation; a full solution would filter
  each path with its own H(theta_i). Flagged in the code, and it is the
  largest known model error away from the small-azimuth case.
- **the clamp** `min(theta/theta_min, 1)`: alpha stays at alpha_min for
  theta >= 150 deg (the back of the head is the deepest shadow, it does not
  recover). `[literature]` (the paper's interpolation is clamped).
- **which part of the arrival time to apply**: the free-field ears in slice 1
  already carry the straight-line chord delay, which equals `-(a/c) cos(theta)`
  to first order. The residual arc delay `dtau(theta) = tau(theta) + (a/c) cos
  theta` is 0 for theta <= pi/2 and `(a/c)(theta - pi/2 + cos theta)` above it:
  at most `(a/c)(pi/2 - 1) = 0.146 ms` at theta = pi, and 0.14 us = 0.0067
  samples on the shadowed ear of the stock preset `[estimated]`. So the slice-1
  ITD is preserved (to within 0.01 samples) rather than double-counted; the
  model's own ITD lives in the H filter phase and in the chord geometry.

Model numbers that follow from the constants above, with no free parameter:

| quantity | value | tag |
|---|---|---|
| pole of H | `c/(pi a) = 1247.8 Hz` | `[estimated]` |
| shadow starts (alpha = 1) | `theta_flat = 77.5 deg` | `[estimated]` |
| alpha(0), bright spot | 2.0 = +6.0 dB | `[literature]` |
| alpha(pi/2), median plane | 0.7564 = -2.4 dB | `[estimated]` |
| alpha(theta >= 150 deg) | 0.1 = -20 dB | `[literature]` |
| Woodworth ITD, 90 deg azimuth | `(a/c)(pi/2 + 1) = 0.656 ms = 31.5 samples @ 48 kHz` | `[literature ~0.66 ms]` |
| straight chord ITD, 90 deg azimuth (what slice 1 gives) | `0.18/343 = 0.525 ms = 25.2 samples` | `[estimated]` |
| head ILD at 90 deg azimuth | 1.8 dB @ 500 Hz, 4.2 dB @ 1 kHz, 6.6 @ 2 kHz, 7.9 @ 4 kHz, 8.3 @ 8 kHz | `[literature 5-15 dB @ 4-8 kHz]` |

## Digital realisation

`hrtf_shadow_coeffs(theta, fs)` maps `H(s)` through the bilinear transform
`s = K (1 - z^-1)/(1 + z^-1)`, `K = 2 fs`:

```
b0 = (2 w0 + alpha K) / (2 w0 + K)
b1 = (2 w0 - alpha K) / (2 w0 + K)
a1 = (2 w0 - K)     / (2 w0 + K)       y[n] = b0 x[n] + b1 x[n-1] - a1 y[n-1]
```

DC gain 1, high-frequency gain alpha, stable pole at `|a1| = 0.849`. The
pole is at `c/(pi a) = 1.25 kHz` in the analog filter; the bilinear warp moves
it to `fs/pi * arctan(pi f_p / fs)` and tracks `H(jw)` to 0.01 dB for a lit ear
at all frequencies, to 0.05 dB at 2 kHz, 0.17 dB at 4 kHz and 0.57 dB at 8 kHz
in the deepest shadow (`theta = 180 deg`) - i.e. the warp only matters where
alpha is already 0.1 `[measured]`. The residual arc delay is a 4-tap Lagrange
fractional delay (not paraunitary: 0.007 samples keeps 97.9 % of an impulse's
energy).

`apply_head_shadow` is a plain causal IIR (Python loop; the JS mirror is the
same recursion) followed by that fractional delay. It is linear, so the ear
sum is filtered once and each reported component (`tonal`, `pops`, `noise`)
with the same filter, which keeps the component levels adding up to the file.

## What it does to the renders

Measured on the stock preset (`data/e46m3_stock.json`: tailpipe L/R at
y = 0.68 m, two tips per side at 0.61 m and 0.75 m, mic at y = 0.9 m, 1.0 m
away): head source = nearest tip, `y = 0.75 m`, range 1.011 m; ear angles
81.47 deg (left) and 98.53 deg (right) `[estimated]`; both ears are inside the
shadow region (alpha 0.922 and 0.601) because the source is nearly in the
median plane. Head-only ILD `[estimated]`: 0.31, 0.99, 2.19, 3.18, 3.59 dB at
500 Hz, 1, 2, 4, 8 kHz.

Before/after numbers on the dyno pull and the 3000 rpm steady probe are in
`docs/research/enginelab_upgrade5_notes.md`, slice 2.

## Known limitations (reported, not tuned away)

1. **Single source direction** for the head angle (nearest tailpipe tip, theta
   at the head centre: 81.5 deg left / 98.5 deg right `[estimated]`). This is
   the largest known model error: the other bank's two tips, 1.51 m and 1.65 m
   away on the opposite side, sit at 33.5 deg / 31.2 deg from the LEFT ear
   axis but 146.5 deg / 148.8 deg from the RIGHT ear axis, i.e. behind the
   head, where alpha clamps at 0.1. The far bank is 5.2 dB weaker (1/r), but
   at 4-8 kHz the right ear's true shadow is deeper than the single-direction
   model says: weighting the four tips by 1/r and averaging alpha coherently
   gives alpha_eff = 1.28 (left, +2.1 dB) and 0.38 (right, -8.3 dB) instead of
   0.92 / 0.60, i.e. a head ILD of about 10.5 dB at HF instead of 3.6 dB, and
   an rms-power average gives 8.7 dB `[estimated]`. The delivered model
   therefore sits at the conservative (low) end of the band; per-path head
   filtering (filter each tip's contribution with its own theta) is the
   slice-3 job and needs a per-source decomposition of the field that the
   synthesised ear signal no longer carries.
2. **No pinna, no torso, no shoulder reflection, no elevation cue.** The model
   is a rigid sphere: front/back and up/down are indistinguishable, and the
   pinna notches that make vertical cues are absent. Below ~1.2 kHz (the
   filter pole) the model is the identity apart from the chord geometry, so
   the low-frequency ITD is still the slice-1 geometry.
3. **The shadow filter is minimum-phase**, so the model's interaural delay is
   the chord-plus-arc arrival time of the paper's `tau(theta)` *plus* the phase
   of `H(s, theta)` on the shadowed ear (group delay ~30-40 us near the knee).
   Interaural `tau` for the stock angles is 74.5 us = 3.57 samples, equal to
   the straight-chord ITD the slice-1 ears already have (they agree to first
   order), and the H-phase adds ~1.9 samples. Measured on the 3000 rpm probe:
   broadband ITD moves from -3.38 to -5.33 samples (-70.5 to -111.0 us)
   `[measured]`, and -8.88 to -10.78 samples on the mastered dyno pull; the
   composite agrees with the paper's total to 0.2 samples. The fine structure
   is that the ITD now varies with frequency (real heads do too). The boundary
   of this claim is measured, not tuned: only 0.007 samples of it is the
   explicit arc-delay term.
4. **The rendered ear signal is a coherent sum of a few discrete paths**
   (two tips, ground reflection, intake, block). At 4-8 kHz the ground comb
   fringes of the two ears are offset, so a per-band ILD of a narrow-line
   signal swings by +-10 dB with the exact frequency of the harmonics. That
   fringing is present before and after the head filter. A 600 Hz-smooth
   (about one auditory filter) ILD is the meaningful summary for a line
   spectrum, and it rises by the head-only amount at every band.
5. **Not a measured HRTF.** No KEMAR/Neumann dataset is used or reshaped.
   Adding one would be a different, measurement-driven upgrade.

## References

- C. P. Brown, R. O. Duda, "A structural model for binaural sound synthesis",
  IEEE Trans. Speech Audio Process. 6(5):476-486, 1998.
  <https://www.ee.columbia.edu/~dpwe/papers/BrownD98-binsynth.pdf>
- R. O. Duda, "Range dependence of the response of a spherical head model",
  J. Acoust. Soc. Am. 104(5):3048-3058, 1998.
- W. M. Hartmann, *Signals, Sound, and Sensation* (ITD, Woodworth's
  approximation, head-shadow scales), AIP Press, 1997.
- H. Miki porous-asphalt ground impedance: `exhaustsim/exterior.py`
  (slice 1, unchanged).

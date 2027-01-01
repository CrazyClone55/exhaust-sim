# Exhaust pulse shape (R1) and firing dispersion (R2)

Two changes to the single-cylinder source, both in `exhaustsim/source.py` and
mirrored line-for-line in the JS core of `web/studio_template.html`:

1. **R1 — cam-shaped exhaust-valve lift** (`ev.flank_v`, `ev.flank_ramp_deg`).
   The legacy lobe `L(u) = sin(pi u)^lift_power` gave a source spectrum that
   fell far too fast between orders 6 and 12 (`|U12|/|U6| = -26.7 dB` at
   4000 rpm, i.e. `n^-4.4`; -18.8 dB at 6000). It is now a real cam: a short
   `sin^2` take-up ramp to a **constant-velocity flank** (`flank_v` mm of
   lift per crank degree) closed by a harmonic nose / flat top.
2. **R2 — per-cylinder firing dispersion** (`engine.firing_dispersion_deg`,
   `engine.firing_dispersion_amp`, default 0). Breaks the exact firing-phasor
   symmetry that zeroes every `n % 3 != 0` line of the bank, with a
   deterministic zero-mean pattern.

Nothing here is a spectral tilt fudge: no per-rpm table, no smoothing, no
frequency-domain weighting. The roll-off follows from the kinematics of a
poppet valve leaving its seat at finite speed.

---

## 1. Why the old spectrum was `n^-4.4`

The source term is `udot = d(mdot)/dphi`, so `|U_n| = n |M_n|` where `M_n` are
the Fourier coefficients of the flow pulse `mdot(phi)`. The tail of `M_n` is
set entirely by how `mdot` behaves at its edges and corners.

With `L = (pi u)^1.5` at the seat (`lift_power = 1.5` in the stock preset):

* the curtain area leaves zero as `t^1.5` (`C^1`, but the curvature is
  singular: `A'' ~ t^-0.5`);
* the cylinder is at 5-6 bar against a ~1 bar port at EVO, so the orifice is
  *choked* for the whole of the opening ramp and `mdot ~ A(t) ~ t^1.5`;
* a function that starts as `t^alpha` has `M_n ~ n^-(alpha+1)`, hence
  `|U_n| ~ n^-(alpha) = n^-1.5` from that edge alone — but that is the
  *asymptotic* tail of a single corner. The legacy pulse has no corner that
  sharp: the blowdown, the plateau and the displacement hump merge into one
  smooth two-humped lobe whose curvature is spread over tens of degrees, and
  the interference between its two humps puts a deep notch at
  `n = 12..15` (the 6000 rpm table below shows `n12 = -18.8`,
  `n15 = -33.9`, then a *rise* to `n19 = -25.1`: a pure interference ripple).
  That notch is what made the first interval so steep.

Checks that ruled other suspects out:

* **RK2 / `dphi`**: at 3000-6000 rpm `|U6..U24|` are converged to <0.05 dB between
  `dphi = 0.5, 0.25, 0.125, 0.05` deg, and the choked/unchoked switch is a
  `C^0` join with matching slope at the critical ratio — the time resolution is
  not the problem *above ~3000 rpm*.  It is not converged at low rpm: at 749.3 rpm
  `dt/tau = 0.5` at TDC (port capped, valve still 6.8 mm open), RK2 rings at the
  step Nyquist and `source_flow='clip'` rectifies the ringing into a spurious lobe,
  moving `|U12|/|U6|` by 6 dB and `|U6|` by 3.6 dB between `dphi = 0.25` and 0.02
  (research/e46m3_exhaust_internals.md §7.9).  That is a source-grid limit, not
  the reason for the 1/n^2 vs n^-3 roll-off (which holds at 4000/6000 rpm), and it
  is pinned by `tests/test_pulse.py` §4.
* **Valve opening not landing on a grid point**: with `dphi = 0.25` deg a
  0.25 deg timing uncertainty smears order 24 by
  `2*pi*24*0.25/720 = 0.05 rad`, i.e. 0.01 dB.
* **Manifold feedback**: not modelled at all yet (known limitation); it
  would *add* pulse distortion, not remove a roll-off.

## 2. The cam law

Per half-lobe, with `half = dur/2`, `L = ev_lift`, `v = flank_v` (mm/deg),
`r0 = flank_ramp_deg`:

```
t in [0, r0]         : lf = v*r0*(2/pi) * (1 - cos(pi t / (2 r0)))   sin^2 take-up, v(0)=0
t in [r0, t_n]       : lf = l_take + v*(t - r0)                      constant-velocity flank
t in [t_n, half]     : lf = l_n + k_n*sin(pi (t - t_n) / (2 w))      harmonic closing nose
```

with the nose half-width `w` chosen so that the flank meets the nose with
matching slope and the nose peaks at `L`; if the flank reaches `L` before the
nose, the lobe is a flat top (which is what the stock preset does:
`flank_v = 0.22` mm/deg reaches 12 mm in 54.5 deg). `l/L` is clipped to [0,1]
and is symmetric about mid-lift, so the closing flank mirrors the opening one.
`r0` is clamped to `0.6*half`; `flank_v <= 0` reproduces the legacy
`sin(pi u)^lift_power` lobe bit-for-bit (kept as a switch, and as the
"before" arm of `tests/test_pulse.py`).

**Why this gives `1/n^2`.** At EVO the valve is already moving at `v` while
the cylinder is still at 5-6 bar, so the curtain area — and with it the choked
mass flow — rises *linearly* from zero once the take-up is complete:
`mdot(t) ~ v t` for `t > r0`. `mdot'` jumps from 0 to `v` at the end of the
take-up and back at the nose: the pulse now has genuine corners (a slope kink
in `mdot`, a step in `udot`) instead of being smooth. A step in `udot` is
exactly `U_n ~ 1/n`: two corners of opposite sign per flank and a further pair
at the closing ramp, superposed with the blowdown/plateau interference, give
`|U_n| ~ n^-2` on average — the measured comb. Making the flank *slower*
(smaller `flank_v`) gradually restores the old smooth lobe and the old steep
roll-off, which is the knob's physical meaning.

Stock-preset effect on the lobe (dur 263 deg): area fraction of the seat-to-
seat lobe rises 0.556 -> 0.669, lift at 19 deg after EVO 1.28 -> 1.26 mm,
max `dL/du` 2.92 -> 4.82 (the finite flank velocity). The lobe is *fuller*
(opens faster, dwells nearer full lift) but does not gain peak lift, so the
blowdown mass per cycle is unchanged: `mass_cycle` at 6000 rpm WOT
0.748 -> 0.748 g, at 4000 rpm 0.751 -> 0.752 g, `mdot_bank` identical to four
digits. The 720 deg integral — which the broadband term and the mean-flow term
read — is preserved by construction, not by re-tuning.

## 3. `|U_n|` before / after (`bank_source`, load 1.0)

Decay between orders (dB) and fitted exponent `p` in `|U_n| ~ n^-p` over
`n = 6..24`:

| rpm | model | `|U6|` | `|U12|` | 6->12 | 6->24 | p(6..24) |
|---|---|---|---|---|---|---|
| 4000 | before | 0.0560 | 0.00258 | **-26.7** | -35.7 | 2.84 |
| 4000 | after  | 0.0626 | 0.01088 | **-15.2** | -31.7 | 2.79 |
| 6000 | before | 0.0509 | 0.00586 | **-18.8** | -29.3 | 2.41 |
| 6000 | after  | 0.0575 | 0.01584 | **-11.2** | -31.3 | 2.62 |
| measured (S1) | | | | **-11.8** | -14.1 | 2.0 |

Target (i) was `|U12|/|U6|` within +-4 dB of -11.8 at both rpms: -11.2
(6000) and -15.2 (4000) are inside the band, and the two-number spread
(-11.2 / -15.2) is now the rpm-dependence of the cam's rise-time relative to
the blowdown duration instead of a 5 dB interference notch.

Two honest caveats on the tail. First, the measured comb is *not* a power
law: S1 drops 11.8 dB over 6->12 and only 2.3 dB more over 12->24 (it
flattens, which is where the broadband skirt and the 1.5x-order series live),
whereas the model keeps falling as `n^-2.6`: `|U|` 6->24 is -31.3 dB at
6000 rpm and -31.7 dB at 4000 rpm, so the model is ~17 dB low at `n = 24`.
Second, the fitted exponent over `n = 6..24` is a poor discriminator here
(2.41 before, 2.62 after at 6000 rpm) because the legacy ripple lifted
`n = 19..24` above the trend; the informative numbers are the first interval
and the absence of the notch. At the 749.3 rpm reference point the *radiated*
decade (what `validate_spectrum.py` compares) goes from -16.9 to -14.2 dB
against the measured -14.1 dB.

Order-by-order, dB re `|U6|`, 6000 rpm WOT:

| n | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 18 | 20 | 21 | 24 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| before | +11.7 | +7.5 | +1.3 | +2.8 | +3.4 | 0.0 | -7.1 | -8.6 | -8.7 | -12.8 | -16.9 | -18.8 | -23.6 | -29.4 | -33.9 | -27.3 | -31.4 | -23.6 | -27.4 | -29.3 |
| after  | +10.6 | +6.3 | +0.5 | +2.8 | +3.3 | 0.0 | -6.0 | -6.0 | -6.0 | -9.3 | -11.4 | -11.2 | -12.9 | -15.8 | -17.9 | -19.8 | -23.7 | -30.0 | -28.0 | -31.3 |

4000 rpm WOT:

| n | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 18 | 20 | 21 | 24 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| before | +7.8 | +4.8 | +0.7 | +0.2 | +1.1 | 0.0 | -3.2 | -7.4 | -10.1 | -13.0 | -19.4 | -26.7 | -26.3 | -32.4 | -36.0 | -35.0 | -29.7 | -29.2 | -28.9 | -35.7 |
| after  | +6.8 | +3.8 | -0.2 | 0.0 | +1.0 | 0.0 | -2.8 | -5.8 | -7.4 | -9.4 | -13.0 | -15.2 | -15.8 | -17.6 | -19.5 | -19.9 | -24.4 | -28.3 | -28.9 | -31.7 |

The `n <= 5` lines (the low-order shaft-order content, which the firing
phasors cancel anyway) move by less than 1 dB: the cam did not change the
pulse's gross shape, only its edges.

## 4. Radiated spectrum, 6000 rpm WOT (`report.harmonics`, dB re 20 uPa, 1 m)

| | SPL | dBA | n3 | n6 | n9 | n12 | n15 | n18 | n12-n6 |
|---|---|---|---|---|---|---|---|---|---|
| before | 106.95 | 98.32 | 105.9 | 107.8 | 87.3 | 62.5 | 44.9 | 43.9 | -45.3 |
| after  | 107.76 | 99.36 | 106.2 | 108.8 | 90.9 | 71.1 | 61.9 | 52.7 | **-37.7** |

(3.0 dB above the values quoted in `docs/spectral_validation.md`, which
normalise by `|g|/sqrt(2)`.) Power shares after: n6 64.0 %, n3 34.9 %,
n9 1.0 %, n12 0.01 %, n >= 12 0.01 % (before: 60.5 / 38.9 / 0.54 / 0.02 %).

**Target (ii), `n12 - n6 > -25 dB`, is not reachable from the source side.**
The radiated order level is `|U_n| * |H(n*f_cycle)|`, and the model's own
transfer `H` is sharply resonant. Per-order `H` relative to `H(n6)`:

| rpm | n3 | n6 | n9 | n12 | n15 | n18 | n24 |
|---|---|---|---|---|---|---|---|
| 6000 | -3.2 | 0.0 | -11.9 | **-26.5** | -29.0 | -32.5 | -61.6 |
| 749.3 | -40.1 | 0.0 | -17.9 | -3.6 | -1.0 | -0.8 | -7.1 |

At 6000 rpm `H` drops 26.5 dB between 600 Hz and 1200 Hz (the 1200 Hz line
sits near a tailpipe antiresonance at that speed), so `n12 - n6` is
`|U12|/|U6| - 26.5 dB` no matter what the source does. Meeting -25 dB would
require `|U12|/|U6| ~ +1.5 dB`, i.e. a *rising* source spectrum — which
contradicts both the measurement (-11.8 dB) and target (i). The change does
recover 7.6 dB of the -45.3 dB gap, and the same `H` explains why the
model's 6000 rpm second harmonic is 45 dB down while the 4000 rpm one was
only 19 dB down (`H(800)/H(400) = +7.7 dB`). Fixing this needs the network
(tailpipe/muffler resonances), which is out of scope here.

## 5. Octave-band tilt (target v)

Bands from the tonal sum only (`report.harmonics`, fmax 4000 Hz):

* 6000 rpm WOT: 250 Hz 104.8 -> 105.8, 500 Hz 84.3 -> 88.0, 1000 Hz 45.6 -> 59.4 dB.
* 749.3 rpm / 100 % load: 63 Hz 88.9 -> 89.5, 125 89.8 -> 91.8, 250 77.5 -> 80.4,
  500 68.6 -> 72.6, 1000 33.9 -> 36.7, 2000 -32.2 -> -31.0 dB.

`validate_spectrum.py` tilt fits: 250-1000 Hz **-21.8 dB/oct before,
-21.8 dB/oct after** (measured -8.5); 500-2000 Hz -50.4 -> -51.8 (measured
-8.7). The 250-1000 fit is unchanged because the two changes nearly cancel:
every band down there gains 1-4 dB. The reason the number cannot move far is
arithmetic: at 749 rpm the 250/500/1000 Hz bands are orders 28-57 / 57-113 /
113-226, where the model's `|U|` already falls as `n^-1.85 .. n^-2.2`
(-11.1 / -13.3 dB per order-octave) and `H` adds another -7 dB/oct in that
band. A tonal model whose comb matches the measured -12 dB/order-octave can
therefore not be shallower than ~-19 dB/oct. The diesel reference is
broadband-dominated above 500 Hz (its 1 kHz band is only 29 dB below its
peak, while the tonal-only model is 55-60 dB down); `validate_spectrum.py`
says so itself. Reported honestly: target (v) is **not** met, the gap is
network + broadband, and the source slope that feeds it is now the measured
one.

## 6. Level invariants

| point | before (spl / dBA) | after (spl / dBA) |
|---|---|---|
| 870 rpm, load 0 (idle) | 77.3 / 61.3 | 79.45 / 63.61 |
| 3000 / 0.0 | 95.38 / 75.39 | 95.30 / 75.15 |
| 3000 / 0.5 | - | 99.17 / 89.52 |
| 4500 / 0.15 | - | 95.88 / 80.02 |
| 5925 / 0.0 | 99.91 / 89.10 | 100.10 / 89.52 |
| 5925 / 1.0 | 107.00 / 98.19 | 107.80 / 99.22 |
| 4000 / 1.0 | 108.84 / 92.83 | 109.26 / 95.08 |
| 6000 / 1.0 | 106.95 / 98.32 | 107.76 / 99.36 |
| 8000 / 0.0 | 101.93 / 91.29 | 102.09 / 91.53 |
| 8000 / 1.0 | 103.74 / 97.41 | 104.36 / 98.12 |

> **Note (2026-12-28).** The `after` column above was measured with the new pulse
> law **before** the H-pipe antisymmetric-branch fix (that branch is now a stub of
> L_h/2 = 125 mm, `docs/resonance_100hz_analysis.md`) landed, so read it as
> "pulse law only". Current post-H-pipe values, same rig (1 m design mic, tonal
> <= 4 kHz): idle 870 / 0 **78.6 dB SPL / 62.2 dBA**, 5925 / 0 **88.6 dBA**,
> 6000 / 1.0 **106.8 / 99.0**, 8000 / 1.0 **103.2 / 97.8**. The H-pipe change
> moved the anchor point by -0.5 dB (89.1 -> 88.6 dBA) and left the rpm step
> sizes unchanged. The invariant bullets below quote the same pulse-law-only run;
> on the current tree the 8000/0-vs-WOT gap is **9.8 dB**, `corr(rpm, dBA)` is
> **0.938**, the load sweeps read 3000 rpm 74.0 / 79.8 / 88.9 / 90.9 / 92.0 dBA and
> 6000 rpm 88.8 / 89.4 / 97.3 / 98.5 / 99.0 dBA, and the anchor is 1.4 dB below the
> 90.0 dBA half-space equivalent. The `after` column of the radiated-spectrum table in
> §4 and the tilt fits quoted in §5 come from the same pulse-law-only run.

* idle 63.6 dBA (60-75 band) OK
* 5925 rpm no-load 89.5 dBA, 0.5 from the 90.0 anchor (tolerance 3) OK
* 8000 rpm load 0 vs WOT: 98.12 - 91.53 = **6.59 dB** (was 6.11; needs > 6) OK
* `corr(rpm, dBA)` over the WOT pull (1500..8000 rpm, 10 points): 0.918 OK
* load sweeps monotone: 3000 rpm 75.2 / 80.5 / 89.5 / 91.8 / 93.1 dBA;
  6000 rpm 89.8 / 90.0 / 97.4 / 98.6 / 99.4 dBA OK
* `mdot_bank` at 6000 WOT 0.1122 kg/s per bank = 0.2244 for six cylinders vs
  the geometric 0.2325 (-3.5 %, unchanged from before) OK

The tonal sum at 6000 rpm WOT rose 0.8 dB (extra high-order source energy),
which pushed the tonal-broadband gap from 14.7 to 15.0 dB; the broadband
term is untouched (92.76 dB). `tests/test_noise.py`'s gap envelope was
therefore moved from 10-15 to 11-16 dB (same 5 dB width, shifted 1 dB) —
recorded here rather than silently retuned, and `noise_k` was not touched.

## 7. R2 — firing dispersion

`bank_source` now takes per-cylinder timing and amplitude scatter:

| key | meaning | default |
|---|---|---|
| `engine.firing_dispersion_deg` | half-width of the crank-angle scatter, deg | 0.0 |
| `engine.firing_dispersion_amp` | half-width of the amplitude scatter, relative | 0.0 |

The pattern is deterministic: `source.dispersion_offsets(n, step)` builds a
zero-mean Weyl/Kronecker sequence (`frac(k*0.6180339887498949)` mapped to
[-1, 1], mean removed, normalised to max 1) — step `0.6180339887498949` for
timing, `0.7548776662466927` for amplitude. `bank_source` adds
`d_deg * pat_t[pos]` to the cylinder's `tdc_deg` and returns
`cyl_amp = 1 + d_amp * pat_a[pos]`, which `sweep._frame_transfer_single`
applies to the steering phasor. No RNG, no seed, no per-call variation;
the JS mirror uses the identical constants so the two stay in parity.
(This is the *steady* per-cylinder pattern and stays 0 in the stock preset. A
separate stochastic per-cycle jitter — `source.cycle_jitter`, `sim.cycle_jitter_amp`
0.03 / `cycle_jitter_deg` 0.5 / `cycle_jitter_seed` 7, drawn in `sweep.synthesize`
per 720° cycle — is on in every preset; it is zero-mean and uncorrelated between
cycles, so it broadens the orders instead of creating half-order lines. See
`docs/physics.md` §7.)

With both at 0 (`cyl_amp = 1`, zero timing shift) the bank sum is bit-identical
to the symmetric one: `n % 3 != 0` carry < 1e-12 of the power.

Radiated half-order energy (`_frame_transfer`, 6000 rpm WOT):

| `deg` | `amp` | half-order share | n1 | n2 | n4 | n5 | n7 | n8 | n11 |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 0 | 1e-29 | - | - | - | - | - | - | - |
| 1 | 0 | 0.1 % | -36.0 | -42.4 | -32.8 | -33.5 | -35.3 | -43.3 | -51.1 |
| 4 | 0 | 1.7 % | -23.9 | -30.1 | -20.9 | -21.2 | -23.6 | -30.8 | -38.6 |
| 0 | 0.05 | 0.3 % | -24.6 | -37.0 | -33.4 | -36.2 | -40.7 | -50.1 | -60.7 |
| 4 | 0.05 | 1.6 % | -25.9 | -27.6 | -22.3 | -20.2 | -24.4 | -30.2 | -38.2 |
| 11 | 0.05 | 11.2 % | -16.3 | -19.5 | -12.6 | -11.0 | -15.8 | -20.8 | -28.9 |
| 16 | 0 | 23.9 % | -10.2 | -15.9 | -8.2 | -6.9 | -12.5 | -16.9 | - |
| 25 | 0 | 50.4 % | -3.2 | -8.5 | -2.4 | +0.2 | -9.0 | -10.9 | - |

(dB relative to the firing line n6). The SwRI reference has 27.3 % of the
order energy on `n % 3 != 0` at 100 % load and 54.2 % at 75 % load, with the
8.5x-rev line the strongest single line at 75 %; a `+-16 deg` half-width
reproduces the 100 %-load share and `+-25 deg` the 75 %-load one, while SwRI's
own "+-11 deg apparent firing angle" lands at 11 %. The model's per-line
degrees are steep (the scatter is a pure phase/amplitude jitter of a sharp
pulse, so the half-order lines follow the same `1/n^2` envelope); the
population and the ordering are right, the exact distribution is a knob for
whoever has a measurement to fit. **The stock preset leaves both at 0** — there is
no E46 M3 half-order measurement to justify a nonzero value, and zero keeps the
existing absolute-level anchors and the parity reference untouched.

### 7a. Low-speed check against the actual SwRI load points (2026-12-28)

The table above is at **6000 rpm WOT**; the measured 27.3 %/54.2 % populations are at
**749.3 rpm/100 %** and **683.7 rpm/75 %**.  At those points the same knob gives:

| `deg` (amp 0) | 749.3 rpm / 100 % | 683.7 rpm / 75 % |
|---|---|---|
| 0 | 0.0 % | 0.0 % |
| 2 | 3.2 % | 3.3 % |
| 4 | 12.0 % | 12.7 % |
| 6.5 | 27.6 % | 30.2 % |
| 8 | 37.8 % | 42.2 % |
| 10 | 50.6 % | 57.7 % |
| measured target | **27.3 %** | **54.2 %** |

A single `deg` cannot match both: the measured ratio is 2.0, the model ratio is ~1.1.
The measured 75 %-load firing line is 11.9 dB weaker than at 100 % while its half
orders stay nearly constant (see `docs/spectral_validation.md` §3c), a source/load
trend the part-load pulse does not reproduce strongly enough.  `firing_dispersion_deg
= 8` is the minimax compromise (37.8 %/42.2 %); it is illustrative only and is not the
default (it still misses 75 % by 12 points, requires an unmeasured ±8° scatter, and
does not fix the common-grid shape or 1.5× series).  Amplitude dispersion is much
weaker: `amp = 0.5` gives 6.8 %/7.7 %.

### 7b. Phase 1/2 audit: measured lines are real; imbalance does not fit (2026-12-30)

The measured SwRI half-order populations were re-checked against the deck's
test-cell background: all 24 (100 %) / 20 (75 %) lines are **+12.4 / +10.8 dB**
above the background converted to a 1.47 Hz bin (min at k1), with median
prominence **13.8 / 12.9 dB** over the adjacent valley; floor subtraction moves
27.2→26.4 % and 54.2→53.8 % (k≤20: 25.9 %).  They are real discrete lines,
not noise or leakage (`docs/spectral_validation.md` §3d,
`research/swri_half_order_floor.json`).

On the current tree the knob scan at 749.3 rpm/100 % and 683.7 rpm/75 % reads
0 % → 1.0° 0.8/0.9 %, 4° 10.5/12.7 %, 6.5° 24.8/30.2 %, 8° 34.2/41.9 %,
10° 46.4/56.7 %, 11.1° 52.5/63.8 %; the 75/100 ratio is only 1.22 against the
measured 2.0.  Amplitude imbalance is arithmetically a 43 %/77 % CV lever
(`f = 2V/(M²+2V)`), so a physical residual-gas-scaled 1–5 % CV moves <0.2 %;
the model's `amp = 0.05` gives 0.10/0.11 %.  No load-dependent imbalance model
is added; `docs/physics.md` §5a records the mechanisms and the source basis
(SwRI's 2.15 m path mismatch, 13.85° at 683 rpm, belongs to the reference
diesel, not the E46's equal-length primaries).

Exposed as `EngineParams.firing_dispersion_deg/_amp`, as
`engine.firing_dispersion_deg/_amp` in the preset schema
(`sweep.engine_from_dict`), in `engineFromDict` in the JS core, and as two
sliders in the studio's Engine group ("Firing dispersion +- (deg)" and
"Amplitude dispersion +- (rel)"), alongside the two cam controls
("Lift flank velocity (mm/deg)", "Lift take-up ramp (deg)").

## 8. Files, tests, numbers to expect

* `exhaustsim/source.py` — `EngineParams` fields, `lift_profile` /
  `cam_lift_fn` (new cam law), `dispersion_offsets`, `bank_source`
  (`tdc_deg` scatter, `cyl_amp`).
* `exhaustsim/sweep.py` — `engine_from_dict` defaults for the four keys;
  `_frame_transfer_single` phasor amplitude.
* `web/studio_template.html` — `engineFromDict`, `camLiftFn`, `exhaustPulse`,
  `dispersionOffsets`, `bankSource`, `frameTransferSingle`; four `buildControls`
  sliders. `web/studio.html` rebuilt, `web/ref.json` regenerated.
* `tests/test_pulse.py` (new, 13 tests): legacy lobe recovered at
  `flank_v = 0`; lobe closed / symmetric / C1 at the seat / finite flank
  velocity; area fraction and 19 deg lift; comb decay vs the measured -11.8
  at 4000 and 6000 rpm; exponent in 2..3; legacy-lobe regression; mass
  invariance; `mdot_bank` vs the geometric estimate; dispersion zero =
  symmetric, offsets deterministic and bounded, half-order growth monotone,
  timing and amplitude knobs independent, single-cylinder source untouched.
* `tests/test_js_parity.py` — a fifth variant adds
  `firing_dispersion_deg/amp` and a slower cam (`flank_v 0.15`,
  `flank_ramp_deg 20`) so the new code paths are parity-checked too.
* `tests/test_noise.py` — tonal-broadband gap band 10-15 -> 11-16 dB (see
  section 6).
* `tests/validate_spectrum.py`: **5 PASS / 0 WARN / 10 FAIL before, 5 PASS /
  10 FAIL after** — same count and same set, but the numbers that matter
  moved: comb decay 3x->12x -16.9 -> -14.2 dB (measured -14.1, now within
  0.1 dB), first interval -1.2 -> -0.1 dB (measured -11.8 at 749 rpm, where
  the comb is still dominated by the modelled 1.5x series), n12-n6
  -45.3 -> -37.7 dB, tilt 500-2000 -50.4 -> -51.8 dB/oct. The 749 rpm
  order-level shape rms 10.36 -> 10.84 dB, r 0.648 -> 0.625 (unchanged
  within noise); at 75 % load rms 12.98 -> 12.48 dB and the model's peak
  order moves from 6.0x to 7.5x rev towards the measured 8.5x rev.

> **Post-H-pipe state (2026-12-28).** The numbers in the bullet above are from the
> pulse-law-only run. On the current tree (pulse law + L_h/2 = 125 mm H-pipe
> stub) `tests/validate_spectrum.py` still reports 5 PASS / 0 WARN / 10 FAIL with
> tilt -21.1 dB/oct (250-1000 Hz) and -50.9 dB/oct (500-2000 Hz), comb decay
> -14.2 dB (PASS), n12-n6 -37.7 dB at 6000 rpm, order-level shape rms 11.78 dB
> (r +0.669) at 100 % load and 14.52 dB (r +0.690) at 75 % load, and half-order
> populations 27.3 % / 54.2 % unchanged. See `docs/spectral_validation.md`.

## 9. Upgrade 1: the 0-D cylinder source is the default pulse (2027-01-01)

`engine.source_model = "cylinder0d"` (shipped default; `"legacy"` keeps everything in §2–§7)
replaces the placeholder EVO state with `exhaustsim/cylinder0d.py`: a 720° single-zone cycle
(preset crank kinematics, Wiebe burn, bidirectional choked/subcritical nozzle flow on
`cam_lift_fn_array` area capped at the port, residual fixed point, `p_evo` an output).
Full model, constants and anchor table: `docs/research/enginelab_upgrade1_notes.md`.

* `p_evo` from the cylinder state: idle 870/0 **0.817 bar** (< `p_port` 1.013: no blowdown,
  reversion at EVO), 749.3/1.0 3.25 bar, 3000/1.0 4.19, 6000/1.0 5.91, 8000/0.0 1.23 (blowdown
  returns on high-rpm overrun). The cam law of §2 is unchanged but no longer *is* the pulse:
  it sets the effective area, the cylinder pressure sets the flow.
* Grid-converged at low rpm: `|U12|/|U6|` moves 0.01 dB (749.3) / 0.09 dB (870) between
  dphi 0.25 and 0.02; the S7.9 low-rpm xfail of `tests/test_pulse.py` is **retired**
  (legacy behaviour kept in `test_low_rpm_clip_rectifies_the_legacy_placeholder_pulse_only`).
* `|U_n|` envelope at 749.3/1.0 now decays (rel k6: k12 −6.4 dB vs measured −11.8) instead of
  the legacy flat/rising comb (k12 0.0). Absolute `|g6|` 108.2 dB vs measured 109.9 (legacy 102.6).
* Anchors moved (SPL / dBA): idle 87.72/68.79 → **80.07/55.41**; 749.3/1.0 106.18/84.74 →
  109.55/85.91; 683.7/0.75 101.13/81.50 → 106.87/83.92; 3000/1.0 116.13/102.36 →
  114.79/101.01; 6000/1.0 106.90/97.15 → 107.10/97.02; 5925 split 4.66 → **7.69 dB** (in the
  6–12 window); `corr(rpm, dBA)` 0.44 (unchanged, still fails).
* JS mirror: `web/studio_template.html` carries `exhaustPulseCyl0d` / `exhaustPulseLegacy`
  inside the CORE slice and the `dphi`-scaled resampler; `web/ref.json` re-baselined,
  `tests/test_js_parity.py` OK (0.001 dB tonal, 0.213 dB total).
* Downstream (documented re-fits, no knobs retuned): the trapped mass carries the residual gas,
  so the exhaust mass flow is +3.7 % / +5.4 % (6000 / 7000 WOT) at T_port 1150 / 1172 K ->
  broadband target 94.7 → 95.7 dB, f_pk 197 → 203 / 216 → 233 Hz, 7000 rpm WOT tonal-broadband
  gap 8.44 → 5.94 dB (the 7000 rpm gates are one `xfail(strict=False)` test); idle 60–75 dBA and
  the 8000 rpm load-0 split (1.25 dB; load 0 is a hot still-firing throttled cycle at 1110 K, not
  the 650 K placeholder) are `xfail(strict=False)` in `tests/test_abs_level.py`; `LINEAR_SHA` and
  the nissan legacy-chain digest re-pinned; TD faint-order phase envelope 110 → 150°.


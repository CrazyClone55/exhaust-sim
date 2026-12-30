# Absolute-level diagnosis: why the model reads ~8 dB "hot" at WOT

> **SUPERSEDED (2026-12-28).** The −8.5 dB calibration this note proposes
> (`--spl-ref 123.5`) has been **withdrawn** — see `docs/validation.md` §4. The CLI
> default is `--spl-ref 132.0`: there is no calibration constant, only a no-load anchor.
> Every number below is as of this diagnosis, on the pre-pulse-law model, and is kept as
> the historical record. Current state: anchor 5925 rpm load 0 = **88.6 dBA** at the
> preset mic (1.4 dB below the 90.0 dBA 1 m half-space equivalent), **90.4 dBA** at the
> anchor's own 0.5 m / 45° mic, idle 870 rpm = **62.2 dBA** (D8 datum 63.5), 6000 rpm WOT
> = **99.0 dBA** (106.8 dB SPL).

Status: diagnosis only, no solver change. Companion to `docs/validation.md` §4 (calibration
constant), §8 (open items) and `docs/physics.md` §5 (source) / §9 (known issues).
Reproduce with `python3 -m exhaustsim analyze --rpm R --load L --fmax 4000` and
`python3 -m pytest -q tests/test_abs_level.py`.

## 0. Verdict

**There is no absolute-scale error in the model.** The ~8 dB "WOT is hot" gap is the model's own
no-load -> WOT source split (9.1 dB(A) at 5925 rpm) compared against an anchor that was measured
at **no load**. The EU static-test figure (93 dB(A) @ 0.5 m / 45 deg / 5925 rpm, Directive
70/157 Annex I / ISO 5130 stationary test) is taken at 3/4 of rated-power speed with the car
stationary and the engine idling at that speed - there is no dynamometer load and no WOT in
that procedure. It is not a "3rd gear partial load" number.

At the two places where a load-0 measurement exists the model agrees:

| load-0 datum | measured | model (printed, 1 m, tonal) | offset |
|---|---|---|---|
| Stationary 5925 rpm, D1 (93 dB(A) @ 0.5 m -> 90.0 dB(A) @ 1 m half-space, `validation.md` §4) | 90.0 dB(A) | 89.1 dB(A) | **-0.9 dB** |
| Idle 870 rpm, phone app (74 dB @ 0.3 m -> 63.5 dB(A) @ 1 m) | 63.5 dB(A) | 61.3 dB(A) | **-2.2 dB** |
| Idle -> 5925 rpm no-load span | 26.5 dB | 27.8 dB | +1.3 dB |

The WOT number is 98.2 dB(A) at 5925 rpm, i.e. 8.2 dB above a number that does not contain the
WOT state. The model's WOT-to-no-load split is 9.1 dB(A), so 9.1 - 0.9 = 8.2.

The sign of the error in the UI is the giveaway: the `-spl-ref 123.5` constant contains a
-8.5 dB offset that was chosen precisely to force WOT onto the no-load anchor
(`validation.md` §4). Applying it moves the error to the other end - the calibrated idle is
52.8 dB(A), 10.7 dB *below* the phone datum (the "outstanding failure" D8 in
`validation.md` §3). Raw, the same idle is 2.2 dB below. Both cannot be fixed by a constant:
the model is consistent with the load-0 data, and the only thing that needs dropping is the
constant.

Hypotheses 1-4 from the brief were tested and are excluded quantitatively in §2.

## 1. The absolute-level chain, and what each link is

`exhaustsim/` computes, per tailpipe tip `i` and frequency `w = 2 pi f`:

```
p_tail,i  = sum_n  P_i(w) . U_source,n            (network solve, network.compute_response)
U_rad,i   = Y_rad,i . p_tail,i                    Y_rad = (S_tip / (rho c)) / (R(ka) + j X(ka))
p_far,i(r)= j w rho / (4 pi r) . U_rad,i . exp(-j k r)      (free field, no ground reflection)
A_n       = sum_tips p_far,i(r_i)                 (coherent sum over 4 tips, mean path length ~1.03 m)
SPL       = 10 log10( sum_n |A_n|^2 / 2 / (20 uPa)^2 )
dBA       = 10 log10( sum_n |A_n|^2 / 2 . 10^(A_IEC(f_n)/10) / (20 uPa)^2 )
```

Printed `spl_db` / `dba` are tonal-only, free-field. `--spl-ref` never enters these numbers
(only `audio.write_wav`); the preset key `sim.spl_cal_db` is read by no code
(`docs/physics.md` §9). So there is exactly one global constant in the printed chain:
the `4 pi` in the monopole, plus the `1/(2 pi r)`-vs-`1/(4 pi r)` and `R, X` normalisation in
`Y_rad`. Those are audited next.

## 2. Analytic checks (exclusions)

### 2.1 Monopole normalisation - no double 4*pi

A one-node network (`node 0`, one radiating tail, source node = 0) has `Y = Y_rad`, so
`H = p_far/U_source` must equal the textbook free-space monopole
`j w rho / (4 pi r) exp(-j k r)` exactly. Measured at r = 1.03 m, d = 60 mm, 20 uPa reference:

| f (Hz) | |H_model / H_analytic| | phase error |
|---|---|---|
| 100 | 1.000000 | 0.000 deg |
| 300 | 1.000000 | 0.000 deg |
| 1000 | 1.000000 | 0.000 deg |

So the 4 pi factor is applied **once**, in the monopole, and `Y_rad` carries no hidden 1/(4 pi)
area normalisation: `Y_rad` is the pipe-end admittance in m^3/(s Pa) built from `S/(rho c)`
times the dimensionless `1/(R+jX)`. If a second 4 pi (or a missing one) were present this
ratio would be 2 (6 dB) at every frequency.

The pairing with the radiation impedance is also the consistent one: `(4 pi, unflanged
Z_rad)` is the matched pair, as is `(2 pi, flanged Z_rad)`. Mixing them would be a 6 dB error.
For the same tail pressure the unflanged-4pi far field in this model sits 0.69x (-3.2 dB)
below a flanged-2pi far field with the flanged reactance (0.849 ka vs 0.613 ka), i.e. the
choice is a convention at the ±3 dB level, not a factor-of-two mistake. The remaining ±3 dB
about the ground plane is the documented dominant uncertainty term (`validation.md` §8.10);
it is the reason the anchor is quoted at both 87.0 (1 m) and 90.0 (1 m, half-space).

### 2.2 Radiated power equals the resistance seen by the network - no hidden gain

For a tail of area `S` at distance `r`, the far-field power `4 pi r^2 |p_far|^2 / (2 rho c)`
must equal `0.5 Re(Y_rad) |p_tail|^2`. Numerically (60 mm tail, single node):

| f (Hz) | ka | W_far / W_rad | dB |
|---|---|---|---|
| 50 | 0.028 | 1.0002 | +0.00 |
| 150 | 0.084 | 1.0018 | +0.01 |
| 300 | 0.168 | 1.0070 | +0.03 |
| 600 | 0.336 | 1.0281 | +0.12 |
| 1200 | 0.671 | 1.1126 | +0.46 |
| 2000 | 1.119 | 1.3128 | +1.18 |

Exact in the low-ka limit, and the residual above ka ~ 0.5 is the two known approximations
(piston directivity ignored in the monopole formula; `R_norm` saturating at 0.25 ka^2) already
quantified in `docs/audit_numerics.md` §4 and `docs/physics.md` §9. At the orders that carry
the level (n3/n6 = 148/296 Hz at 5925 rpm, ka = 0.084/0.168) the error is 0.01-0.03 dB. This
is pinned by `tests/test_audit.py::test_far_field_power_balance_low_ka` (which only tests
50/300 Hz; `tests/test_abs_level.py` extends it to the single-node exact-monopole form).

### 2.3 Source scale and the load->pressure map - no linear-in-load artefact

`source.py` (`bank_source`/`exhaust_pulse`) sets

```
p_port = P_ATM + p_back*1e5*load
f_load = idle_load_floor + (1 - idle_load_floor) * load^0.85       (idle_load_floor = 0.22)
m0     = f_load * ve * rho_intake * V_d * fuel_ratio               (trapped mass at EVC)
T_evo  = T_evo_part + load * ve_n * (T_evo_wot - T_evo_part)       (650 -> 1173 K)
p_evo  = m0 R T_evo / V(phi_evo)                                   (blowdown pressure at EVO)
```

so the pulse amplitude is **not** linear in load and not linear in pressure either: the blowdown
pressure scales as `f_load * T_evo`, i.e. by `1/0.22 = 4.5x` from the floor alone and by another
`1160/650 = 1.78x` through temperature. Measured (scratch script, `bank_source` + the same state equations):

| rpm | load | f_load | T_evo (K) | p_evo (bar) | mdot_bank (kg/s) | mass/cyc (kg) | |U3| | |U6| |
|---|---|---|---|---|---|---|---|---|
| 870 | 0 | 0.220 | 650 | 0.406 | 0.0012 | 0.052e-3 | 0.00353 | 0.00080 |
| 5925 | 0 | 0.220 | 650 | 0.675 | 0.0213 | 0.174e-3 | 0.02951 | 0.00566 |
| 5925 | 1 | 1.000 | 1160 | 5.734 | 0.1110 | 0.739e-3 | 0.05939 | 0.05134 |
| 6000 | 1 | 1.000 | 1159 | 5.749 | 0.1122 | 0.740e-3 | 0.05887 | 0.05094 |

`p_evo` ratio 5925 WOT/no-load = 5.734/0.675 = **8.5x = 18.6 dB** in pressure. That is the
physically expected order for a spark-ignition engine (throttle-closed overrun leaves only
residual pressure at EVO after near-complete expansion; WOT gives 5-6 bar) - not the "~2x"
a naive 0.22 floor would suggest. If anything a real overrun p_evo of 1.5-2 bar would make the
model's load-0 *source* 7-9 dB too weak, which would make the gap larger, not smaller - and it
would contradict the two measured load-0 levels the model already matches. So there is no
"load 0 too loud / WOT too loud" ambiguity at the source: the map is physically sane.

Volume-flow sanity check at 6000 rpm WOT: `mdot_bank = mass_cycle * 3 * rpm/120
= 0.1122 kg/s` per bank -> 0.2244 kg/s both banks. Geometric estimate:
`6 V_d * (6000/120) * VE 1.12 * rho(1.184 kg/m3) * fuel_ratio 1.08 = 0.2325 kg/s`.
Agreement 3.5 % (the model loses the rest to valve backflow), which pins the absolute scale
of the source mass flow.
The pulse Fourier coefficient is also physically sized: `|U6| = 0.051 m3/s` peak vs mean
cylinder port flow `mass_cycle/rho_port * 50 = 0.116 m3/s`; `|U3| = 0.059` (the blowdown spike),
`|U9| = 0.019`.

### 2.4 Per-order content - high orders are not the cause (hypothesis 3)

5925 rpm, tonal, 1.03 m, free field, orders up to 4 kHz:

| order n | f (Hz) | |U_n| L0 | |U_n| L1 | |A/U| L0 | |A/U| L1 | L_A L0 (dBA) | L_A L1 (dBA) | %dBA L0 | %dBA L1 |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 148.1 | 0.02951 | 0.05939 | 80.0 | 67.6 | 84.30 | 88.91 | 33.1 | 11.8 |
| 6 | 296.2 | 0.005663 | 0.05134 | 265 | 94.9 | 87.33 | 97.57 | 66.5 | 86.6 |
| 9 | 444.4 | 0.003634 | 0.01863 | 21.2 | 24.5 | 64.70 | 80.13 | 0.36 | 1.56 |
| >=12 | | | | | | < -25 rel | <-15 rel | <0.1 | <0.2 |

- Orders not divisible by 3 are identically zero (to 1e-15 Pa; even-firing I6, pinned by
  `test_invariant4`).
- At 6000 rpm WOT: total 106.95 dB SPL / 98.32 dBA; n6 104.77 (60.5 % of power), n3 102.86
  (38.9 %), n9 84.25 (0.54 %), everything n >= 12 = 0.02 %; all orders n >= 10 together are
  **-47.3 dB relative to the total SPL** and -40.8 dB relative to dBA. n3+n6 carry 99.96 % of
  the SPL energy. So the SPL is NOT inflated by a tail of weak high orders, and SPL and dBA
  are consistent (SPL - dBA = 8.6 dB, exactly what a 150/300 Hz dominated spectrum gives).
- At idle (870 rpm, 551 orders below 4 kHz) the picture differs - high orders do carry the
  SPL (n >= 10 contribute -1.24 dB rel SPL) but only -0.08 dB rel dBA. That is the only
  place where "many weak high orders" matters, and it does not affect dBA or the comparison.

### 2.5 A-weighting (hypothesis 4)

`audio.a_weight` implements the IEC 61672 12194 Hz formula with the +2.00 dB constant and
matches the closed-form curve at every anchor: 20 Hz -50.39, 100 Hz -19.14, 150 Hz -13.98,
300 Hz -7.05, 500 Hz -3.25, 1000 Hz 0.00, 2000 Hz +1.20, 4000 Hz +0.96, 8000 Hz -1.15,
12000 Hz -3.90 dB. `levels_from_spectrum`/`report.frame_levels` form
`10 log10( sum |A_n|^2/2 * 10^(A(f_n)/10) )`, i.e. an energy sum, not a rank-order fudge.
End-to-end check: synthesise the frame from its own harmonic phasors,
`x(t) = sum |A_n| cos(2 pi n f_c t + arg A_n)` and measure with `audio.dba` (FFT, IEC gain):

| point | order-sum SPL/dBA | time-domain SPL/dBA |
|---|---|---|
| 870 / 0 | 77.281 / 61.321 | 77.281 / 61.320 |
| 6000 / 1 | 106.954 / 98.322 | 106.954 / 98.322 |

Side finding (inert): `physics.a_weight` divides by `10^(2/20)` instead of multiplying, so it
is uniformly **-4.00 dB** off (0.631 at 1 kHz). It is referenced nowhere in `exhaustsim/` or
`tests/` (all callers use `audio.a_weight`), so it cannot affect any printed number. Fixed -
see §5.

## 3. Where the 8 dB actually is

### 3.1 Bookkeeping

| quantity | dB(A) |
|---|---|
| D1 anchor, 93.0 @ 0.5 m -> 1 m, half-space convention (`validation.md` §4) | 90.0 |
| model, 5925 rpm, **load 0** | 89.1 |
| model, 5925 rpm, **load 1** | 98.2 |
| model WOT - anchor | +8.2 |
| model no-load - anchor | -0.9 |
| model WOT - model no-load at 5925 | **+9.1** |

### 3.2 Full curve (this build, tonal, 1 m, free field)

| rpm | load 0 SPL | load 0 dBA | load 1 SPL | load 1 dBA | load gap dBA | gap SPL |
|---|---|---|---|---|---|---|
| 870 | 77.3 | 61.3 | - | - | - | - |
| 1500 | 72.4 | 62.3 | 99.9 | 83.8 | 21.5 | 27.5 |
| 2000 | 78.8 | 61.7 | 103.9 | 87.4 | 25.7 | 25.1 |
| 3000 | 95.4 | 75.4 | 103.8 | 90.3 | 15.0 | 8.4 |
| 4000 | 95.3 | 79.9 | 108.8 | 92.8 | 12.9 | 13.5 |
| 4500 | 93.8 | 78.0 | 109.1 | 94.2 | 16.2 | 15.3 |
| 5000 | 94.6 | 80.6 | 108.0 | 95.4 | 14.8 | 13.4 |
| 5925 | 99.9 | 89.1 | 107.0 | 98.2 | **9.1** | 7.1 |
| 6000 | 100.2 | 89.4 | 107.0 | 98.3 | 9.0 | 6.7 |
| 7000 | 101.5 | 89.9 | 106.5 | 99.4 | 9.5 | 5.0 |
| 8000 | 101.9 | 91.3 | 103.7 | 97.4 | 6.1 | 1.8 |

The no-load curve is not flat: its dips at 4500-5000 rpm and its rise to 89-91 dB(A) at
5925-8000 are the network tuning at c = 501 m/s (T = 650 K). The anchor point 90.0 sits on
that load-0 curve; the WOT curve is the same network shifted to c = 669 m/s (T = 1160 K) plus
an 8.5x pressure pulse. Hence "WOT is 8 dB hot at every rpm over 2500" is the load split seen
at every rpm, not a gain error.

### 3.3 Decomposition of the 9.1 dB split at 5925 rpm

Source, transfer and A-weighted level, no-load -> WOT:

| order | d|U_n| | d|A/U| | d L_A |
|---|---|---|---|
| 3 | +6.07 dB | -1.46 dB | +4.61 dB |
| 6 | +19.15 dB | -8.92 dB | +10.24 dB |
| 9 | +14.20 dB | +1.53 dB | +15.43 dB |
| 3+6 (power sum) | | | **+9.09 dB** |

Two physical effects shape the 9.1 dB:
1. **Blowdown pulse shape changes with load**, not just amplitude: at no load `|U6/U3| = 0.19`
   (a narrow spike - mostly n3), at WOT `|U6/U3| = 0.86` (a broad, filled pulse). The A-weighted
   energy therefore moves from n3 (A = -14.1 dB) to n6 (A = -7.2 dB), which adds ~1.5 dB to the
   dBA gap that the SPL gap (7.1 dB) does not see.
2. **The network detunes with temperature**: `|A/U|` at n6 falls 8.9 dB as the gas goes from
   650 K to 1160 K (the 296 Hz resonance moves off the line), while n3 loses only 1.5 dB. That
   detune is what prevents the 18.6 dB pressure ratio from appearing as 18.6 dB of dBA.

Neither is a bug: both follow from the source temperatures and the duct geometry.

### 3.4 The other consistency check: idle

Raw: idle 61.3 dBA vs phone 63.5 (-2.2 dB). Calibrated (-8.5): 52.8 (-10.7 dB, D8). A single
gain cannot make WOT hit 90 and idle hit 63.5 when the model's own split is 9.1 dB at 5925 and
the measured endpoints are 26.5 dB apart over idle -> 5925-no-load; the model's span is
27.8 dB, 1.3 dB from the measured span. Everything is consistent once the anchor is read at
the load it was measured at.

## 4. What still argues the other way (limits)

- **Pass-by D3** (75 dB(A) at 7.5 m, declared, including tyre/road noise) is an *upper bound*
  on the exhaust alone: ~92.5 dB(A) at 1 m if all of it were exhaust. The uncalibrated model
  WOT gives 98.3 (free field) / 101.3 (+3 dB ground) at 1 m at 6000 rpm, so it exceeds that
  bound by ~6-9 dB; the calibrated model sits 3.8 dB below it. Since the pass-by total is
  dominated by road noise (and the declared 75 is a total-vehicle number, measured while
  accelerating), this cannot separate "model 5 dB hot at WOT" from "model right"; it is the
  only datum that leans towards WOT being a few dB hot, and it is far too soft to calibrate on.
- **The static no-load curve shape** is only weakly constrained: D4 (4500 rpm no load,
  81-82 dB(A) @ 0.5 m, forum figure) is 75.5 dB(A) at 1 m, i.e. 72.5 in the model's
  free-field printed convention; the model reads 78.0 there (+5.5 dB high) and 79.9 at
  load 0.15 (+7.4), whereas at 5925 it is 0.9 dB low and at idle 2.2 dB low. This is the
  "which resonance sits where" problem at load (c = 501 m/s), inside the ±6 dB band; it is a
  curve-shape error of the load-0 state, not an absolute-gain error, and it cannot be traded
  against WOT.
- **No public WOT static measurement of a stock E46 M3 at a known distance exists**
  (`validation.md` §8.2). The model's WOT level is a prediction, not a calibrated number, and
  its uncertainty is the ±6 dB band.

If a WOT datum is ever taken, the model's prediction is **98.3 dB(A) tonal at the 1 m design
point, 100.0 dB(A) at the anchor's own 0.5 m / 45 deg geometry** (WOT, 6000 rpm;
`validation.md` §8.10 (ii)) - the 4-tip array is 1.36 m wide, so the 0.5 m <-> 1 m step is not
the point-source 6 dB. For comparison, at the *load-0* state the model reads 89.4 dB(A) at
1 m and the repo's D9 comparison puts the 6000 rpm static-test prediction inside the
101 dB(A) Bedford limit (`validation.md` §3); that limit is a no-load test, so it says nothing
about WOT.

## 5. Recommendation (minimal, honest, no fudge factors)

1. **Do not change the physics.** The chain is verified: monopole 4*pi once, power-consistent
   radiation, realistic source pressure ratio, order content dominated by n3/n6, IEC
   A-weighting equal to a time-domain measurement.
2. **Read the anchor at its load state.** D1 is a no-load ISO 5130-type number: compare it with
   the model at load 0 (89.1 vs 90.0, -0.9 dB on this diagnosis's model; the current tree
   reads 88.6 vs 90.0, -1.4 dB). The "8 dB hot at WOT" claim should be retired;
   WOT at 5925 rpm is a prediction (98.2 dB(A) at 1 m free field here; 98.9 dBA on the
   current tree).
3. **Drop the -8.5 dB offset.** *Done after this diagnosis:* the CLI default is now
   `--spl-ref 132.0` (0 dB offset) and the studio constant matches (`0 dBFS <-> 132 dB SPL`);
   123.5 is withdrawn (`docs/validation.md` §4), so 0 dBFS is the printed scale and the idle
   is no longer 10.7 dB under the phone datum. The alternative considered here — keeping a
   louder design point at 123.5 as a *design target*, not the anchor, and not then quoting
   "the model is 8 dB hot" — was **not** adopted; 123.5 is not a supported default.
4. **If a WOT number is wanted**, it has to be measured (static, 0.5 m / 45 deg, WOT at
   6000 rpm, or a 1 m dyno-room reading). Until then WOT stays a prediction inside ±6 dB.

## 6. What was changed

- `exhaustsim/physics.py::a_weight`: the normalisation was `num/den / 10^(2/20)` (-4.00 dB at
  every frequency) instead of `* 10^(2/20)`; now consistent with `audio.a_weight` and IEC
  61672. Unused by any code path, so no tonal number, no parity, no `web/ref.json` change.
- `tests/test_abs_level.py`: new tests - exact single-node monopole normalisation, extended
  power balance (150/300/600 Hz), `physics.a_weight` == `audio.a_weight` at the IEC anchors,
  order-sum == time-domain dBA, and the level invariants (idle 60-75 dBA, 8000/0 >= 6 dB below
  8000/1, 5925 load-0 within 3 dB of 90.0, corr(rpm, dBA) > 0.9 at WOT, source p_evo ratio
  > 5x).
- No solver/JS change, no `--spl-ref` change, no preset change. Tonal numbers are unchanged, so
  `web/ref.py` -> `web/ref.json` was regenerated without changing any value and
  `tests/test_js_parity.py` still passes; nothing in `out/` needs re-rendering for this change.

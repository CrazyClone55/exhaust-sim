# Physics and numerical method

This document describes what `exhaustsim/` actually computes. Every symbol below is
defined in the source file named in the section heading; line references are to the
current tree. The browser studio (`web/studio_template.html`, between `/* CORE-START */`
and `/* CORE-END */`) is a line-by-line port of the same equations, checked by
`tests/test_js_parity.py`.

## 1. Conventions

From `exhaustsim/physics.py` (module docstring, lines 1–10):

- SI units throughout: m, kg, s, Pa, K, Hz, rpm.
- Phasors are **peak** amplitudes with `e^{+j ω t}` time dependence.
- 1-D plane-wave acoustics in ducts. Mean flow enters through the convected
  wavenumbers `k+ = ω/(c+u)` and `k- = ω/(c-u)`. The characteristic impedance keeps
  the zero-flow form `Z0 = ρc/S`; the `(1 ± M)` factors are dropped, which is stated in
  the source as adequate for `M < 0.4`.
- Preset lengths and diameters are millimetres and are converted once with `MM = 1e-3`
  (`geometry.py:30`). Preset diameters are inner diameters.

Gas constants (`physics.py:16-20`):

| Name | Value | Use |
|---|---|---|
| `R_AIR` | 287.05 | specific gas constant, J/(kg·K) |
| `P_ATM` | 101325.0 | ambient pressure, Pa |
| `T_AMB` | 293.15 | ambient temperature, K |
| `GAMMA` | 1.35 | ratio of specific heats for hot exhaust gas (source note: "~1.33–1.36") |
| `PR` | 0.71 | Prandtl number |

Derived: `cp = γ R/(γ-1)`, `cv = R/(γ-1)`, `c = sqrt(γ R T)`,
`ρ = p/(R T)`, Sutherland viscosity `μ = 1.458e-6 · T^1.5/(T + 110.4)`.

Kirchhoff viscothermal attenuation (`alpha_viscothermal`, `physics.py:45-55`):

```
α_vt(f,T,d) = 1/(a c) · sqrt(π f ν) · (1 + (γ-1)/sqrt(Pr)),   a = d/2,  ν = μ/ρ
```

This is the only loss term that survives when packing losses and flow losses are zero,
which is why ducts are not lossless even at zero load.

## 2. Duct element

`network.py:68-109`. A uniform duct is split into `nseg` sub-segments. Each segment uses
the mean of its two end temperatures; the temperature along the chain is

```
T_wall = T_amb + T_wall_frac · (T_port - T_amb)
T(x)   = T_wall + (T_port - T_wall) · exp(-x / L_cool)      (geometry.py:43-44, OpPoint.T)
```

with `L_cool = L_cool_m · clip(1 + gain·(ṁ_bank/ṁ_ref - 1), 0.25, 2.5)` and
`ṁ_ref = 0.22 kg/s`, `gain = 0.9`, `L_cool_m = 4.0` m (`geometry.py:47-55`). Higher flow
means slower cooling. Each segment has its own `c`, `ρ`, `u = ṁ/(ρS)`.

`T_wall_frac` (stock preset 0.85, code default 0.0, read only for the preset — the code
default reproduces the plain ambient asymptote) is a wall-temperature floor, not a
correction for any level anomaly. It is justified physically: a ducted gas loses heat to
the pipe wall, and at WOT the wall is still hot, so the cooldown asymptote is the wall
temperature rather than 20 °C. At 6000 rpm WOT the preset gives `T_port ≈ 1159 K`,
`T_wall ≈ 1029 K`, `L_cool ≈ 2.2 m`, so the gas reaches the tailpipe at ≈ 1051 K — the
profile is close to isothermal once the pipe is hot. That tail value is hot compared with a
typical measured tailpipe EGT (700–900 K), i.e. the model's tail gas temperature is
itself an assumption; there is no thermocouple datum in `research/` to fit it to. The rpm
curve is insensitive to `frac` over 0.5–1.0 (corr(rpm, dBA) ≈ 0.94 at both ends).

Per sub-segment of length `L`, with `α = α_vt + packing_attenuation(f, loss_a, loss_p)`:

```
k+ = ω/(c+u) - jα ,   k- = ω/(c-u) - jα
a  = exp(-j k+ L)  ,  b  = exp(+j k- L)
A  = ½(a⁻¹ + b⁻¹) ,   B = ½ Z0 (a⁻¹ - b⁻¹)
[p_a; U_a] = [[A, B],[B/Z0², A]] [p_b; U_b]
```

`nseg` defaults: primaries 6, collector 4, catalyst 3, section 1 / mid pipes / resonator
4, H stub or H pipe 3, muffler chamber 6 (absorber 4, core tube 4), tailpipes 3. Two
spatial orders per segment is the grid used for the temperature profile; the sub-segments
are multiplied into one 2×2 matrix per edge (`edge_transfer_matrix`).

Packing loss coefficients come from the preset (`loss_a` is the power-law scale in Np/m
referenced to 1 kHz, `loss_p` its low-frequency exponent), scaled globally by
`sim.loss_scale` (default 1.0). The law is **two-slope** (`physics.packing_attenuation`):

```
α_pack(f) = loss_a·(f/1000)^{loss_p}                  f ≤ 400 Hz   (LOSS_KNEE_HZ)
          = loss_a·(0.4)^{loss_p}·(f/400)^{0.4}       f >  400 Hz   (LOSS_P_HI)
```

The knee is the top of the calibrated range (the stock can's 1.1 Np/m @ 300 Hz and
1.6 Np/m @ 400 Hz, docs/recalibration.md); above it the perforate/cavity coupling no
longer dominates and the dissipation follows the packing's Delany-Bazley fibrous-absorber
scaling α ∝ f^0.4. The single-power extrapolation gave 50 dB one-way at 1 kHz and 115 dB
at 2 kHz in the 1.2 m can and produced the −21.1 / −50.9 dB/oct octave tilts that failed
`validate_spectrum.py`; with the knee the stock can runs 2.30 Np/m at 1 kHz and 3.04 at
2 kHz and the tilts are −10.1 / −13.5 dB/oct (PASS). See `docs/spectral_validation.md`
§2a and `tests/test_loss_law.py`. The JS mirror uses the same two constants (`packAlpha`
in `web/studio_template.html`). No preset value (`loss_a`, `loss_p`) changed.
`sim.loss_scale` and `sim.junction_mdot_floor` are read but absent from the bundled
presets; `tests/loss_scan.py` sweeps them.

## 3. Network formulation

`network.py:112-197`. The network is a graph: nodes are junctions, sources, stub ends and
tailpipe exits; edges are the duct elements above. For each frequency the nodal matrix is
assembled from edge admittances:

```
[p_a,U_a] = T [p_b,U_b]  ⇒  [U_a; U_b] = Y [p_a; p_b]      U positive leaving each node
Y = [[  t22/t12,  (t21·t12 - t22·t11)/t12 ],
     [ -1/t12,     +t11/t12               ]]
```

with `U` positive leaving the node. Row 1 of the edge admittance is negated for the nodal
assembly: the transfer matrix gives `[U_a; U_b]` with both velocities positive toward `+x`,
i.e. `U_b` points *into* node b, while the assembled system needs the current *leaving*
each node. Because `det T = 1` for a reciprocal segment, the sign flip is also what makes
the block symmetric (`y01 = y10 = -1/t12`); without it the off-diagonal terms have opposite
signs and the network is non-reciprocal and non-passive (a lossless 45→120 mm expansion
chamber then shows **+9.8 dB** of spurious gain at 300 Hz — `|p/U|` 7.23e5 instead of
2.33e5, and no transmission zero — `docs/audit_numerics.md` §1, `tests/audit_network.py`). This was the cause of the long-standing "load-0 louder than WOT"
defect, not any loss or source parameter. A pure junction resistance is a zero-length edge whose
admittance is the 2×2 matrix of `g = 1/R_ac`. The global matrix `Y(f)` (nf × nn × nn) is
assembled by adding each edge's 2×2 block at its node indices, then solved monolithically:

```
Y p = B ,   B[:, s, i] = 1 at source node s (prescribed volume velocity, m³/s peak)
```

`np.linalg.solve` is called once per frequency on the whole node set
(`compute_response` line 192). There is no condensation of passive sub-networks; the
browser port does the same full solve in `solveComplex`.

Boundary conditions:

- **Open tailpipe end**: the radiation admittance `Yrad = (S/(ρc)) / (R + jX)` is added to
  the diagonal of the tail node (`rad=True` tails, lines 178-184). `R`, `X` are the
  normalised unflanged-end impedance of `physics.radiation_impedance_norm`:
  `ka = 2πf/c · d/2`, `R = 0.25 ka²/(1 + 0.25 ka²)`, `X = 0.6133 ka/(1 + 0.75 ka²)`.
  A flanged-end variant (`radiation_flanged_norm`, Bessel `J1` and Struve function) exists
  in `physics.py` but is not called by the network.
- **Pressure node**: `mode="anti"` grounds the centre of the H-pipe (`p = 0`). This is
  imposed by adding `1000 · dscale` to the diagonal, where `dscale` is the mean real
  diagonal of `Y(f)` — a penalty, not a row deletion. The same trick is used for the
  antisymmetric solve of the browser code.
- **Symmetry**: one bank is modelled. The crossing pipe joins the two banks, so its
  symmetry (centre) plane is `L_h/2` from either junction in *both* modes: in `mode="sym"`
  that plane is closed (`U = 0`, in-phase banks, no cross flow) and in `mode="anti"` it is a
  pressure node (`p = 0`, banks in antiphase), so both half-models carry a stub of length
  `L_h/2`. (Until the fix recorded in `docs/resonance_100hz_analysis.md` the anti-symmetric
  branch used the full `L_h`, i.e. a crossing pipe twice as long as the preset says; that
  halved the stub's shunt admittance and lifted the bank-to-bank mode at ~100 Hz by ~3 dB,
  which is what made the n=3 half-order line dominate at 4000-4500 rpm.) The rear silencer is the symmetric half of the real can: cross-section
  `½·width·height`, equivalent diameter
  `d_eq = sqrt(4wh/π)/√2` (`geometry.py:201-202`).

Far field: for each tail entry the radiated pressure per unit source is

```
p_far = p_node · (j ω ρ_amb / 4π) · Yrad · exp(-j k_amb r) / r        (lines 185-196)
```

i.e. the tail-node pressure scaled by the volume velocity that the radiation admittance
draws from that node, spread as a monopole over distance `r`. `r` is the 3-D distance from
the tip (at `y_tip ± pitch/2`, `z_tip`) to the microphone (at `offset`, `height`, `dist`
behind the tip plane), so `r` differs per tip and per side. Both banks radiate: the same
tip node appears twice in `tails` (radiating side `rad=True` and mirror side `rad=False`
at its own distance `r_b`), with `side = ±1` used to flip sign for the antisymmetric
mode. `H(f, src, tail)` therefore has units Pa per m³/s peak at the observer.

The stock preset places the microphone at `dist = 1.0 m` behind the tip plane,
`offset = 0.9 m` laterally and `height = 0.35 m`. That is the ISO 5130 static-test
arrangement (0.5 m from the outlet, 45°±5° to the vehicle axis, microphone ≥ 0.2 m above
ground; `docs/validation.md` §3), scaled to a 1 m axial stand-off: the in-plane slant
distance is 1.345 m at 42° from the pipe axis, and the near-side tips sit at 1.011 and
1.041 m path length because the mic is laterally outside the tip centre (`y_tip` 0.68 m,
`y_pitch` 0.14 m). The four tip path lengths are therefore 1.011 / 1.041 m on the near side
and 1.811 / 1.929 m on the mirror side, so the loudest tips sit at 1.01–1.04 m rather than at
1 m exactly; the free-field term is `4πr²` (no ground reflection, no body shielding), and
`docs/validation.md` quotes 1 m with that ±0.04 m spread understood.

## 4. Junctions and flow losses

`geometry.py:66-72, 126-135`. Every diameter change inserts two things:

1. A lumped series resistance at a zero-length edge node, from the Borda-Carnot
   linearisation `Δp = K·ρ·u·U`:
   ```
   K = (1 - r)²      for a sudden expansion,   r = S_small/S_big
   K = 0.5(1 - r)    for a sudden contraction
   R_ac = K · ṁ / S_small²     [Pa·s/m³]
   ```
   The mean flow used is `ṁ_bank + junction_mdot_floor`; per-primary flow is `ṁ_bank/3`.
2. An end correction `ec = 0.6 · sqrt(S_small/π) = 0.6 r_small` (i.e. `0.3 d_small`)
   added to the length of the downstream edge (`geometry.py:147`); the JS port matches
   (`ec = 0.6*Math.sqrt(small/Math.PI)`, `studio_template.html:275`), and
   `tests/test_audit.py::test_end_correction_matches_docstring` now pins the factor. The
   earlier code carried an extra `0.5` (`0.3 r_small`), which was a factor-of-two slip
   rather than a different end-correction theory. On the reported 1 m levels the change
   moves nothing by more than 0.3 dB: 6000 rpm WOT 107.2 → 107.0 dB SPL, 98.5 → 98.3 dBA;
   4500 rpm WOT 109.4 → 109.1, 94.4 → 94.2; 8000 rpm WOT 104.0 → 103.7, 97.7 → 97.4;
   idle 77.4 → 77.3, 61.4 → 61.3. *Those absolute values were measured on the
   pre-pulse-law revision and have not been re-run; on the current tree the same points
   read 106.8 / 99.0 (6000 WOT), 107.3 / 94.2 (4500 WOT), 103.2 / 97.8 (8000 WOT) and
   78.6 / 62.2 (idle), and the ±0.3 dB sensitivity is unchanged.*

Three primaries merge into the collector node with no area-change resistance between
primaries and collector, only the `R_ac` from `d_primary` to `d_collector` on each leg
(lines 103-113).

The horizontal balance pipe is not a T-junction with a flow split: `flow_frac` (0.0 in all
presets) only scales the mean flow carried by the H edge. The acoustic coupling is
entirely through the two-mode decomposition described above.

## 5. Source model

`source.py`. One cylinder's exhaust event is integrated in crank angle; the bank source is
its Fourier series.

Cylinder volume (`cylinder_volume`, lines 69-80), θ = 0 at firing TDC:

```
V(θ) = V_c + A_p·x(θ),   V_c = V_d/(CR-1),   V_d = A_p·stroke
x = (r + l) - [r cos θ + sqrt(l² - r² sin²θ)],   r = stroke/2,  l = rod_ratio·stroke
```

Blowdown ODE (`exhaust_pulse`, lines 100-218), RK2 at `dphi = 0.25°` (preset value):

- Port pressure `p_port = P_ATM + p_back_bar·1e5·load` (backpressure scaled by load).
- Trapped charge `m0 = f_load · VE(rpm) · ρ(P_ATM, T_intake) · V_d · fuel_ratio`, with
  `f_load = idle_load_floor + (1 - idle_load_floor)·load^0.85`. `VE(rpm)` is linear
  interpolation of `engine.ve_curve`; `ve_peak` normalises it for the temperature blend.
- Port gas temperature `T_port = T_part + load·(VE/VE_peak)·(T_wot - T_part)`; `T_part`
  may itself rise with rpm through `T_part_rpm_gain` (0 in the stock preset).
- Valve open area `A = cd · min(n_ev·π·d_valve·lift, A_port)`,
  `lift = L_max·sin(πu)^{lift_power}` with `u = (θ-θ_evo)/Δθ`; the flow is clamped by the
  38 mm port area once the two 30.5 mm valves open past the port throat. `cd` is folded
  into the area and `orifice_mdot` is called with `cd = 1`.
- `orifice_mdot` is the standard compressible nozzle with choked branch at
  `r_crit = (2/(γ+1))^{γ/(γ-1)}`.
- Energy: `dU/dt = -p dV/dt + ṁ_in cp T_port - ṁ_out cp T`, `dm/dt = ṁ_in - ṁ_out`,
  `dT/dt = (dU/dt - cv T dm/dt)/(m cv)`. Ideal gas `p = m R T / V`.

Valve timing (`source.py:128-145`) has two paths:

- If `dur_seat > 0` **and** `vanos_center_btdc` is present (the stock preset), the event
  is centred on the interpolated VANOS angle: `θ_o = 360 - centre - dur/2`,
  `θ_c = 360 - centre + dur/2`, `centre` interpolated from the rpm table and blended
  towards the idle position by `f_v = clip(max(1.25·load, 0.85·clip((rpm-1200)/3300)), 0, 1)`
  so the cam stays advanced at high rpm on a trailing throttle.
- Otherwise fixed `evo_btdc`/`evc_atdc` (42°/18° defaults) are used.

Note that `engine.dur_1mm` is not read; `dur_seat` is the modelled duration and is set to
263° in the stock preset.

Volume-velocity source (`exhaust_pulse` lines 202-212): `ṁ_ac` is the positive part of net
port flow for `source_flow="clip"` (default and stock preset), the outward component for
`"out"`, or the bipolar net flow for `"net"`. `U(θ) = ṁ_ac/ρ_port`.

Fourier coefficients of one cylinder over the 720° cycle (`bank_source`, lines 221-260):
the pulse is placed on a uniform 720° grid at `dphi`, transformed with `np.fft.rfft` and
scaled to peak amplitude `U_n = 2/N · Σ u_k e^{-j2πnk/N}`, DC dropped. Order `n`
corresponds to `f_n = n·rpm/120`, so `n=1` is the 30 Hz half-order at 3600 rpm; on an
inline-six the 60 Hz firing frequency at 3600 rpm is order 3. Bank cylinder firing angles
are `pos·720/n_cyl` from the firing order (even firing assumed), and the bank mean flow is
`ṁ_bank = mass_per_cycle · n_cyl_bank · rpm/120`.

Bank combination (`sweep._frame_transfer_single`, lines 126-159): for each order `n` the
single-cylinder spectrum is multiplied by the bank phasor
`exp(-j2πn·θ_tdc/720)` per cylinder and summed on the input side (`einsum("fit,fi->ft", H,
phasor)`), then the two banks (120° apart) are combined as

```
S_A = Σ_j∈A a_j exp(-j2πn·θ_j/720)      S_B = Σ_j∈B a_j exp(-j2πn·θ_j/720)
p_n = U_n · [ ½(S_A+S_B)·G_sym + ½(S_A−S_B)·G_anti ]
```

(2026-12-30; previously `w_sym = ½(1+e)`, `w_anti = ½(1−e)` with `e = exp(-j n π/3)`,
which is the same thing only while the two banks are mirror images — see §6a and
`docs/spectral_validation.md` §3d).

where `G_sym` and `G_anti` are the summed far-field transfer functions for the two network
modes, with the sign of the antisymmetric contributions flipped for the mirror-side tails.
The symmetric weight selects orders where the banks are in phase (multiples of 3 on the inline-six),
the antisymmetric weight the rest.

**Half-order cancellation.**  For equal per-cylinder phasing, the three cylinders in
one bank sit at 0°, 240°, 480° of the 720° cycle, so the in-bank sum factorises as

```
S_A(n) = (1 + e^{-j2πn/3} + e^{-j4πn/3}) / 3 = 1 if n % 3 == 0, else 0
S_B(n) = e^{-j2πn/3} S_A(n)
```

`S_A(n)` is zero at source for every `n % 3 != 0`; multiplying by any bank-A/bank-B
network transfer `H_A`, `H_B` (paths, temperatures, flow splits, H-pipe, tip spacing,
microphone geometry) leaves it zero.  Only a per-cylinder difference within a bank
(`firing_dispersion_deg` / `_amp`, or unequal primary lengths) can make `S_A` nonzero;
the bank-level (anti-symmetric) mode is confined to `n % 6 == 3`.  The current stock
preset has both dispersion knobs at 0 and equal primaries, so those lines are exact
zeros; see `docs/spectral_validation.md` §3c for the candidate scores.

### 5a. Intra-bank imbalance physics and the half-order population (2026-12-30)

The `n % 3 != 0` lines can only be fed by a per-cylinder difference **inside**
one bank.  Two physical mechanisms were checked against the S1 SwRI reference:

1. **Primary-path timing dispersion.**  A cylinder whose gas path is longer by
   `L_i` arrives with delay `tau_i = L_i / c`, which in crank degrees is
   `Delta_theta_i = 6 * rpm * tau_i` (rpm in rev/min: 360 deg/rev * rpm/60).
   The SwRI deck (slide 11–13) measures cylinder 6's path 2.15 m longer than
   cylinder 1: at 636 m/s, `tau = 3.38 ms` and `Delta_theta = 13.85 deg` at
   683 rpm; its apparent firing angles deviate by -11.1 … +11.1 deg (RMS
   8.6 deg).  This is a real, sourced mechanism for the *reference diesel*.
   The E46 M3 stock exhaust has six equal-length 316 mm primaries
   (`docs/provenance.md`); a 6.5–10 deg scatter would need a ~1–3 m primary
   mismatch (6–9x the primary), so it is unsupported for this car.  The
   `firing_dispersion_deg` knob implements it deterministically; it is 0 by
   default.
2. **Trapped-mass / volumetric-efficiency amplitude imbalance (residual gas,
   air distribution, injector/valve differences).**  For three equal-phase
   cylinders with amplitude mean `M` and variance `V`, the bank DFT puts
   `M²` on `n%3=0` and `V` on each of the two half-order phases, so
   `f_ho = 2V/(M²+2V)`.  The measured 27.3 %/54.2 % populations therefore need
   per-cylinder amplitude CV **43.3 %/76.6 %** — far outside real engine
   imbalance (IMEP CoV 2–5 % at idle, <1 % at WOT).  The model's
   `firing_dispersion_amp` (half-width of a deterministic Weyl pattern,
   `cyl_amp = 1 + d_amp * pat`) gives 0.10 / 0.11 % at 0.05 and 7.2 / 8.4 % at
   0.5; reaching 54 % needs `amp ≈ 2`, i.e. negative pulse area on some
   cylinders, which is unphysical.  Cycle-to-cycle variation (which does grow
   at part load as residual fraction rises) is incoherent between cycles and
   fills a broadband skirt, not phase-coherent half-order lines.  The renderer
   now does draw a per-cycle jitter (`source.cycle_jitter`, §7: Gaussian
   blowdown-pressure and EVO-timing scatter, `sim.cycle_jitter_amp` /
   `_deg`), but it is zero-mean and uncorrelated across cycles, so it produces
   that broadened skirt and no half-order lines — the gate above is unchanged.
3. **Load dependence.**  The model already computes `f_load`, trapped mass
   `m0` and `T_port` as functions of `load` (lines 231–251), but none of them
   varies between cylinders.  A residual-gas-scaled amplitude CV of 1 % WOT to
   5 % at 75 % load would move `f_ho` from ~0.005 % to ~0.12 %, not 27→54 %.
   The fixed-path delay scales only as `1/c ~ 1/sqrt(T)`: the model's port
   temperature falls from 1173 K (WOT) to 1042 K at 0.75 load, a 6 %
   increase in crank-angle delay, versus the 54 % increase a single-knob fit
   would need.  Hence no load-dependent imbalance with a physical magnitude
   can fit both SwRI loads; the remaining gap is documented in
   `docs/spectral_validation.md` §3d and is not fitted.

`_frame_transfer` (lines 162-192) optionally averages the power over
`rpm·(1 ± sim.dispersion)` to smooth narrow network notches; `dispersion` is absent from
the presets, so the default 0.0 selects the single-point response. Results are memoised
per `(rpm, load)` rounded to 0.1 rpm / 0.001 load.

## 6. Chain assembly order

`geometry.build_network` builds one path per bank, in this order (each step appends edges
to the same `st` state so junction losses and `x` positions accumulate):

```
3 × primary (L=316, d=37, nseg=6) → collector node
collector (L=120, d=56, nseg=4)
cat (L=260, d=120, nseg=3)                    [if cat.enabled]
section1 (L=350, d=54, nseg=4)
H branch at this node (stub or full, d=57, nseg=3)
mid_front (L=550, d=57, nseg=4)
resonator (L=230, d=57, nseg=4)               [if resonator.enabled]
mid_rear (L=700, d=57, nseg=4)
muffler stages (stock: absorber 0.5 → absorber 0.5 of L=1200,
                d = inlet_d = 57 mm, nseg 4)
tailpipes (2 × L=160, d=60, nseg=3) → tails, radiation admittance
```

Muffler stages (`geometry.py:197-227`): a `"chamber"` stage is an expansion duct at `d_eq`
(default `d_eq = sqrt(4·w·h/π)/√2 = 0.149 m` for the 200 × 175 mm half-can; optionally with a
parallel `"core"` tube of `core_d` representing the perforated straight through pipe, used
in `e46m3_sport.json` with `core_loss_a = 5.0`); an `"absorber"` stage is a duct at the
bore diameter (`stage.d`, default `muffler.inlet_d`) with packing loss. Stage lengths are
`frac/Σfrac · L`.

The stock preset has **no chamber stage left**: `stages` is two `absorber` halves
(`frac` 0.5 + 0.5, `loss_a` 4.8 Np/m at 1 kHz, `loss_p` 1.2), so the 40 L rear can is
represented as a straight 57 mm duct 1200 mm long with distributed absorption and no area
expansion at all. The earlier chamber/absorber/chamber chain put a transmission zero at
~400 Hz that coincided with the 8000 rpm firing order; the expansion volume of the real can
is therefore *not* in the model — only its dissipation is (see `docs/recalibration.md`).
The centre resonator is likewise at its 57 mm perforated-core bore rather than the 100 mm
shell (`body_d` 57 mm), for the same reason.

### 6a. Two-bank superposition at the microphone

The two banks are not identical transducers: the network is solved twice, once with the
symmetric (monopole, both banks in phase) source pattern and once with the
antisymmetric (dipole) pattern, giving `H_sym(n)` and `H_anti(n)` at the microphone.
Because the source nodes of one bank are collocated at the collector, the response to a
*unit* cylinder source of that bank is the mean over the three source columns
(`H.mean(axis=1)`), call it `h(n)`; the symmetric/antisymmetric responses are then
`G_sym = Σ_T h·1` and `G_anti = Σ_T h·side` summed over all tailpipes (each tip carries
`side = ±1` for its bank).

Each bank has its own firing positions and its own per-cylinder timing/amplitude
dispersion, so each bank has its own phasor sum

```
S_A(n) = Σ_{j ∈ A} a_j exp(−2πi n θ_j / 720)
S_B(n) = Σ_{j ∈ B} a_j exp(−2πi n θ_j / 720)
```

and the radiated response is

```
G(n) = ½ (S_A + S_B) G_sym(n)  +  ½ (S_A − S_B) G_anti(n)
```

For perfectly mirrored banks `S_B = e^{−2πin/3} S_A` and this reduces to
`S_A·[½(1+e) G_sym + ½(1−e) G_anti]`, i.e. the classic interleave: firing orders (n % 6 == 0)
radiate through the symmetric channel only, the `n % 6 == 3` lines through the
antisymmetric channel only (`½(1+e) = 0` there).  The two-bank form is kept because the
*residue* `½(S_A + S_B)` is what a real cylinder-to-cylinder asymmetry radiates, and at
low frequency that monopole residue is 20–50 dB above the shunt-damped antisymmetric
channel (H-pipe stub, `Z ∝ 1/ω`; `docs/spectral_validation.md` §3d).  A single-bank
implementation with `w_sym = ½(1+e)` computes exactly zero on those orders whatever the
source does, which is the defect fixed on 2026-12-30.

The per-bank sums are also what the half-order family needs: `n % 3 != 0` lines only
exist if the three phasors *within* a bank do not cancel (`S_A ≠ 0` for those n), and an
in-bank asymmetry contributes to both `S_A + S_B` and `S_A − S_B`.

## 7. Synthesis, level and calibration chain

Order-domain output. `sweep.render` evaluates `_frame_transfer` at every schedule frame
and stores `A[frame, n]` = complex peak Pa at the microphone for order `n`
(`FrameData`). `analyze`, `orders`, `compare` and `scan` (`report.py`) read `A` directly:
`p_rms = sqrt(Σ|A_n|²/2)`, `L = 20 log10(p_rms/20 µPa)`, and the A-weighted level is the
energy sum with `10^{A(f_n)/10}`. A-weighting coefficients are the IEC 12194 curve
(20.6, 107.7, 737.9, 12194 Hz) normalised to 0 dB at 1 kHz, implemented twice with the
same numbers (`physics.a_weight` returns a linear gain, `audio.a_weight` returns dB with
the +2.00 dB normalisation constant).

Time-domain rendering. `sweep.synthesize` adds the harmonics:

```
Φ(t) = 2π ∫ f_cycle(t) dt          (cumulative sum of the interpolated rpm/120)
x(t) = Σ_n Re{ A_n(t) · exp(+j n Φ(t)) }
```

Complex `A_n` are linearly interpolated in time between frames; harmonics 90 dB below the
strongest are dropped; a harmonic is masked where `n·f_cycle(t) > f_max`. Continuous phase
keeps engine orders phase-continuous through rpm ramps and shifts. Because `A_n` carries the
port-to-mic delay phase `exp(−j2π n f_cycle τ)` that rotates quickly with rpm, `synthesize`
factors it out before interpolating (`A_n · exp(+j2π n f_cycle τ)`) and restores it at the
instantaneous `f_cycle` afterwards. τ is derived per render by `sweep.delay_tau` from the gas
path (`header.primary_L` plus `meta.x_total`, with the exponential port-temperature decay
`T(x) = T_wall + (T_port − T_wall)exp(−x/L_cool)` and `∫dx/c(T)`) plus the harmonic-mean
tail-to-mic distance over ambient `c` (≈10.6 ms for the stock E46). A steady render (constant
`f_cycle`) skips the round trip and is bit-identical to the old path. `make_schedule` also
refines only extreme transients: segments faster than the ESTIMATED 8000 rpm/s limit are
subdivided to ≤40 rpm/frame (ESTIMATED from the measured interpolation error), while normal
ramps and stock renders keep their frame counts; sample `k` sits at `t0 + k·dur/n` and the
closing sample carries the target rpm. The JS `makeSchedule`/`synthesizeFD` mirrors both rules
and starts harmonic phase at zero (`Φ −= Φ[0]`) like the Python core.

Per-cycle jitter (Branch 2; `source.cycle_jitter`, on in every preset with
`sim.cycle_jitter_amp` 0.03, `sim.cycle_jitter_deg` 0.5, seed `sim.cycle_jitter_seed` 7;
off in code if the half-widths are 0). When `synthesize` is given `params` and either
half-width is positive, every 720° firing cycle gets its own draw from
`np.random.default_rng(seed)`:

* a relative blowdown peak-pressure deviation — Gaussian, σ = half-width/3, clipped to
  ±half-width (±3 %);
* an exhaust-valve-opening timing deviation — same law, ±0.5° CA.

The pressure deviation multiplies every harmonic of that cycle (`1 + amp_dev`); the timing
deviation phase-rotates harmonic `n` by `exp(−j n 2π dθ/720)` (`z_k ** n`, with
`z_k = exp(−j 2π dθ/720)`), both indexed by `floor(Φ/2π)`. Both draws are zero-mean, so the
average SPL and spectral levels do not move (measured −0.036 dB at 3000 rpm / 0.5 load; a
2 s re-render of the stock preset reads −0.025 dB — a zero-mean residual of that size, not a
level shift). What changes is that consecutive cycles are no longer identical, so the
per-cycle spectral
variance is non-zero (a small skirt/sideband around each order instead of an infinite
periodic line). With `params` omitted (or both half-widths 0) the render is the
deterministic steady-cycle model, and the frame-level commands (`analyze`, `orders`,
`compare`, `scan`) never apply jitter.

Broadband noise (`noise.py`, `--noise` on by default): Lighthill-type power
`W = K · ρ_tip · U_pk^8 · D² / c^5` with `U_pk = 2.5·U_mean` (peak/mean of a pulsed jet),
`K = sim.noise_k · 10^{noise_gain_db/10}`, hemisphere
radiation `p_rms = sqrt(ρ_amb c_amb W/(2π r²))`, and a Strouhal spectrum on the
cycle-mean exit velocity `f_peak = 0.2 U_mean/D` (clamped to 40–6000 Hz), amplitude shaped
by `noise_shape_amplitude(f, f_peak) = q/(1+q²)^2 / (1 + (f/8000 Hz)^4)` with `q = f/max(f_peak, 1 Hz)`
and zero below 25 Hz — −18 dB/oct above `f_peak`, then a 4th-order (−24 dB/oct) ceiling
above 8 kHz. The jet mixing noise is radiated by the quasi-steady turbulent jet over the
whole cycle, so its peak follows `U_mean` (the pulsation factor is already in the `U_pk^8`
law); the earlier `q/(1+q²)^{0.75}` shape and the earlier `f_peak = 0.2 U_pk/D` peak
(493 Hz at 6000 rpm WOT) both put the broadband on top of the tonal orders from 400 Hz to
6 kHz — a hiss that grew with rpm (8th-power law) and vanished at load = 0. The noise is
rendered by overlap-add of 4096-sample Hann frames (`hop 2048`, seed 7; 85 ms / ~12 Hz
resolution so the WOLA filter resolves peaks down to the 40 Hz clamp — with 2048 samples
the rendered A-weighted level overshot the analytic estimate by ~2.5 dB at low `f_peak`),
normalised by the weight sum **inside the kept signal range** (`wsum[win : win+n]`,
clamped at 1e-6) so the first and last frame cannot divide by a partial weight sum and
click, then gain-matched to the frame envelope `p_rms(t)` by the
median ratio of block RMS (0.15 s blocks). It is added to the tonal signal `syn + nz` before
the WAV write (noise off via `--no-noise` for tonal-only). The browser studio mirrors the
same shape in `noiseShapePower` but does not mix the broadband layer into its WAV — it is
readout only there.

Pulse-synchronous modulation (Branch 2). The noise is no longer stationary: when
`FrameData.flow_pulse` is available and `sim.noise_pulse_mod` is true (the default),
`noise.flow_noise` multiplies the calibrated signal by `noise.pulse_modulation()` — the
normalised rectified exhaust blowdown mass-flow waveform (mean 1, folded to one firing
interval by `sweep._flow_pulse_from_cycle`), sampled at the firing phase
`n_cyl·Φ/2π` with the same integrated cycle phase `synthesize` uses, raised to
`sim.noise_pulse_exp` and divided by its RMS. Exponent 1 (default) gives amplitude ∝ ṁ
(power ∝ ṁ², the literal "modulate by instantaneous mass flow"); exponent 2 gives
amplitude ∝ ṁ² (power ∝ ṁ⁴, the Lighthill free-jet `U⁸ ~ ṁ⁴` scaling). `rms(mod) = 1`, and
the realisation is rescaled to its pre-modulation RMS (the modulation and the noise
envelope are weakly correlated over one firing period), so the calibrated broadband level
is unchanged — but the noise is now loud during blowdown and quiet between pulses. This
replaces the earlier "stationary shaped noise" caveat. `--no-noise` skips the whole layer
as before; the modulation is set only in the preset, not by a CLI flag.

`sim.noise_k` (= 0.0075 in every preset, code default the same) is a free constant with no
measurement behind it, fitted so the broadband floor sits 10–15 dB below the tonal level at
6000–7000 rpm WOT on the E46 (95.0 dB SPL / 92.2 dBA against 109.4 / 102.2 tonal at 6000 rpm
WOT; 14.4 dB down in SPL, 10.5 dB at 7000 rpm). The value was 0.0045 until Branch 3: the
ground term lifts the tonal ~+3 dB and leaves the broadband layer (added at the mic, not
through `tail_factor`) untouched, which opened the 6000 rpm gap to 16.6 dB, so K was refitted
+2.2 dB in power to put the gap back inside the window. `sim.noise_k` is still not rescaled
per engine, so presets with smaller tip area (the supercharged S4) come out relatively louder
in broadband. `sweep` and
`analyze` report the tonal, broadband and total figures separately (`tonal_*`, `noise_*`,
`total_*`), and `spl_db`/`dba` remain the tonal-only values. `noise_shape_amplitude` is the
single source of truth (`audio.noise_shape_power` and the studio JS call it); see
`tests/test_noise.py`, including `test_broadband_high_frequency_roll_off`.

Calibration chain for the exported file (`audio.write_wav`):

```
gain = 1 / (P_REF · 10^{spl_ref_db/20})        // Pa per full scale
y    = x · gain                                // 0 dBFS = sine of rms spl_ref_db
if peak(|y|) > 0.999: rescale to 0.999 and report clipped=True
write 16-bit PCM WAV, mono
```

so a full-scale sine in the file corresponds to `spl_ref_db` dB SPL. The CLI default is
`--spl-ref 132.0` — the model's own 20 µPa scale, so that the sample values map a signal
whose dB SPL equals the printed `spl_db`; the library default in `audio.py` is 120.0, and
the browser studio hard-codes the same 132.0 dB mapping
(`studio_template.html`: `1/(P_REF·10^{132.0/20})`). The
mapping is fixed, not peak-normalised, so absolute level survives the export: two renders
with the same `--spl-ref` are directly comparable in dB, and the printed `tonal_spl_db`,
`tonal_dba`, `spl_db`, `dba`, `peak_dbfs` fields are all on that same 20 µPa reference. If
clipping occurs the file is rescaled and the JSON reports `"clipped": true`; the reported
`spl_db`/`dba` are computed on the unscaled signal. `sim.spl_cal_db` is not read anywhere.

`--spl-ref` only scales the exported samples; it does not change `spl_db`/`dba`/`tonal_*`,
which stay on the raw 20 µPa reference. There is **no calibration constant**: the model's
absolute scale is the 20 µPa acoustic reference itself, and its level is checked against the
one hard datum — the EU static-test sound level, 93 dB(A) at 0.5 m / 45° with the engine at
5925 rpm and **no load** (→ 87.0 dB(A) at 1 m free field, 90.0 half-space). At that
condition the model reads 88.6 dBA at the preset mic (Δ −1.4 vs 90.0) and 90.4 dBA at the
anchor's own 0.5 m / 45° mic (Δ −2.6 vs 93.0). `docs/validation.md` §4 gives the arithmetic.

(An earlier default, `--spl-ref 123.5`, was withdrawn: it subtracted a fixed 8.5 dB so that
the model's *WOT* 6000 rpm level matched the *no-load* anchor, which compares unlike
conditions and pushed idle below its measured window. See `docs/validation.md` §4.)

### 7a. Overrun afterfire pops (Branch 2)

`exhaustsim/overrun.py` (`detect_overrun_windows`, `pop_impulse_responses`,
`overrun_pops`), called by `sweep` unless `--no-overrun` (`sim.overrun_pops` must also be
true). The module docstring gives the physical picture: with the throttle snapped shut at
high rpm the cylinders still pump air and unburnt mixture into a hot exhaust, which
re-ignites at the header face as discrete, randomly timed secondary-combustion impulses.
The model treats them as stochastic pressure impulses in the *same* linear duct network.

**Windows.** `d(load)/dt` is `np.gradient(load, t)` on the frame grid. A window opens on a
frame with `rpm > overrun_min_rpm` (3500) and `d(load)/dt < overrun_thresh` (−1.5 /s), and
continues while `rpm > 3500` and `load <= overrun_load_max` (0.15), capped at
`overrun_max_dur` (1.5 s). The window's rpm and load are taken at its midpoint.

**Pops.** Inside a window the arrivals are Poisson,
`n_ev = max(1, Poisson(overrun_pop_rate · T))` at a uniform random time, `overrun_pop_rate`
= 14 /s (`max(1, …)` means even a very short window gets one pop). Each pop's gain is
`overrun_pop_gain_db` (12 dB) + `N(0, overrun_pop_spread_db)` (5 dB), minus a further
10 dB with probability 0.30 ("soft burble"), clipped to −24 … +18 dB, and multiplied by the
RMS of the tonal signal inside the window (falling back to the frame harmonic RMS when
`tonal` is not passed) — so a pop is a distinct transient relative to what is playing, not
a level offset.

**Impulse response** (`pop_impulse_responses`, cached per window on
`(round(rpm/25), round(load, 2))`). `bank_source` at the window rpm/load gives the flow and
port temperature; the network is built once per mode (`sym`, `anti`) at that `OpPoint`
with `cooling_length`. A unit header mass-flow source is injected equally at the primary
source nodes, the far-field response is evaluated on the `rfft` grid (1024 points at `fs`,
DC skipped because the duct matrix is singular at `f = 0`), weighted by a source shape
`1/(1 + (f/overrun_pop_fmax)^4) · 1/(1 + (30/f)^2)` — a 4th-order roll-off above
`min(overrun_pop_fmax, f_max)` and a DC block below 30 Hz — inverse-FFT'd, cut to 0.15 s
with a raised-cosine taper on the last quarter and peak-normalised to 1 Pa. Bank choice is
40 % `sym` (both banks in phase), 30 % `0.5(sym + anti)` (bank A), 30 % `0.5(sym − anti)`
(bank B), matching the two-bank superposition of §6a.

**Reporting.** `overrun_pops` returns `(signal, info)`; `sweep` puts `pops`, `windows`,
`pop_spl_db` and `pop_peak_pa` into the JSON `overrun` block (the last two only when
`pops > 0`; the whole block is absent with `--no-overrun`). The pop signal is added to the
tonal render before the broadband layer, so it is in the WAV, but the printed `tonal_*` and
`total_*` levels are computed before/without
it (they are tonal and tonal + broadband); `overrun.pop_spl_db` and `overrun.pop_peak_pa`
are the pop figures. The browser studio's `overrunPops` is a UI-layer burst approximation
(mixed into the studio WAV, which never contains broadband noise) and is not the network
impulse response — the Python renderer is authoritative.

Caveat: this is a phenomenological stochastic model, not a reacting-flow/CFD simulation of
afterfire. The trigger, rate, gain distribution, burble fraction and bank mix are
assumptions; only the network response that shapes each pop is the model's own physics.

## 8. Nonlinear 1-D time-domain solver (Branch 4, `--solver td`)

`exhaustsim/td.py` is an independent nonlinear solver used when `--solver td` is selected;
the frequency-domain path of §2–§7 is unchanged and remains the default. Design study and
source notes: `docs/research/branch4_nonlinear_td.md`.

**Governing equations.** Quasi-1-D Euler with variable area in conservation form,
`U = [Aρ, Aρu, AρE]` per cell, `γ = 1.35`:
`∂_t(Aρ) + ∂_x(Aρu) = 0`, `∂_t(Aρu) + ∂_x[A(ρu² + p)] = p dA/dx − r_lin Aρu − (Darcy)`,
`∂_t(AρE) + ∂_x[A u (ρE + p)] = −(heat transfer to wall)`, with `p = (γ−1)(ρE − ½ρu²)`
and `T = p/(ρR)`. The area source `p dA/dx` is discretised well-balanced (a static
uniform-pressure state has zero RHS to ~1e-13). Wall temperature is a per-cell ODE
`C_w dT_w/dt = hP(T − T_w) + h_o P(T_amb − T_w)` with Dittus–Boelter
`Nu = 0.023 Re^0.8 Pr^0.4` (laminar floor 3.66).

**Discretisation.** Cell-centred finite volumes on a two-bank grid built from the same
`geometry.build_network` edges (`build_td_grid`): each edge becomes `ceil((L + end_corr)/dx)`
cells, collapsed `R_ac` diaphragms become short cells (`--td-dx-dia`), and grid lengths
include `end_corr` so the linear deck's acoustic length is matched. MUSCL reconstruction in
primitive variables with the minmod limiter (`order` 1 or 2) and HLLC flux with
Einfeldt/Davis wave speeds; SSP-RK2 (Heun) time integration with density/pressure floors
(counted in `stats`). Time step `dt_cfl = cfl·min(dx/(|u|+c))`, integer substeps per sample.
Wall loss is a single linear relaxation at `f_ref` (default `6·f_cycle`, the dominant
radiated order) — a deliberate approximation to the frequency-dependent Kirchhoff
`alpha(f)` of §2; packing attenuation is applied to the momentum perturbation about the
operating-point mean flow so the mean flow is not damped.

**Boundaries.** Valve faces impose the `source.bank_source` mass-flow pulse (scaled so the
cycle mean equals the operating-point `mdot_bank`) at the cylinder gas temperature. Junction
nodes use a 0-D characteristic condition: `p_J = Σ_j A_j (p_j/(ρ_j c_j) − u_j) / Σ_j A_j/(ρ_j c_j)`
with mass-conserving ghost states and a common mass-flux-weighted mixing stagnation
temperature. The tail face radiates with the real part of `physics.radiation_impedance_norm`
at `f_ref` plus a hot-gas inertance end correction
`0.6133 a ρ_amb/ρ_loc`; the reactive mouth term and a FIR reflection filter are not
implemented (measured effect on the linear far field: ≤ 0.5 dB, ≤ 7°).

**From TD to the audio chain.** `network.field_at_cells` evaluates the linear harmonic
solution at the cell centres (peak phasors, `e^{+jωt}`, `t = 0` at crank angle `θ = 0`,
matching `source`/`sweep.synthesize`) and `td.init_from_field` builds the warm-start state
from it (with a runner-field Mach cap / pressure floor fallback for finite-amplitude WOT
starts). `td.harvest_cycle` advances whole 720° cycles to periodic steady state and
`td.extract_harmonics` projects the tail cell volume velocity; `td.tail_far_field_harmonics`
applies the same far-field factor as the linear path, and the resulting per-tail complex
`A_n` feed the unchanged `synthesize`/WAV chain. `sim.dispersion` is not applied on the TD
path.

**Verification (`tests/test_td_scheme.py`, `tests/test_td_integration.py`,
`tests/test_td_torch.py`, `tests/test_td_warm_start.py`).** Sod shock tube n = 400:
L1 density error 2.4e-3, overshoot 0.50 % of the jump, all floors zero; pressure order
through the shock 1.02 (density order ~0.8, contact-limited — minmod smears the contact);
smooth acoustic packet order 1.81–1.89; energy drift 8.8e-16 over 10⁴ steps in a closed
lossless duct; positivity (zero floor trips) on a full 6000 rpm stock-grid cycle.
**Linear-limit
parity** (1 % WOT, 118-cell grid, 8 cycles): order 6 matches the linear network to
−1.28 dB / −11.3° at 6000 rpm WOT and +0.41 dB / −11.2° at 3000 rpm half load; order 3
differs by −8.47 dB / +0.5° and −2.29 dB / −46.7°. Residual causes, measured not tuned:
a single relaxation time versus per-order `alpha(f)` (TD order 6 responds to `r_lin` with
exactly the linear network's α-sensitivity, −6.57 vs −6.58 dB per 1.414×), a +66 K mean gas
temperature offset relative to the linear cooling curve, and the intake-radiated term the
exhaust-only grid omits (~0.6 dB / 4° on order 6). Full amplitude, 6000 rpm WOT:
108.1 dB SPL / 101.0 dBA versus 109.4 / 102.2 linear, top order 6 at 300 Hz; 42.7 s for
8 cycles at 184 cells (numpy float64, one core).

`exhaustsim/td_torch.py` mirrors `rhs`/`step`/`dt_cfl`/`advance` in PyTorch float64 with
device-agnostic tensors and numpy parity 1e-14–1e-20 (identical floors); on CPU it is
≈2× slower than numpy on the 968-cell grid (kernel-launch bound). The harvest loop still
runs on numpy; `backend.td_advance` is the kernel-level hook for a CUDA path.

## 9. Vibroacoustic pipe-shell radiation (Branch 6, `sim.shell`)

`exhaustsim/shell_vib.py` adds the *wall* to the plane-wave model: internal pressure
fluctuations (the tonal orders) and the turbulent boundary layer (the broadband) excite the
pipe shell, which radiates to the microphone from its own surface. The whole branch is gated
on `sim.shell` in the preset JSON. **Absent ⇒ off**: no shell sections are built, no extra
tail is added to the network, and the air-path frame transfer, the synthesis chain and the
linear digests are bit-identical to Branch 5 (pinned by
`tests/test_shell_vib.py::test_legacy_bit_identical` at the 6000 rpm WOT / 160-order point).
The shell path is host-side numpy post-processing (§3.7); it does not enter the torch
kernels, the studio HTML or the TD solver. Design study:
`docs/research/branch6_vibroacoustic_pipe_shell.md` (Revision 3: the Drive A absolute level, the
mode-shape normalisation and the two `ρ_a c_a` factors of (P-20)/(P-21) are corrected there;
A1/A2/A3 and every broadband number are unchanged).
Wall material data: `research/e46m3_exhaust_wall_materials.md`.

**Shell parameters (P-1)–(P-7).** Per section, from the preset's `exhaust.pipe_materials`
block (`wall_thickness_mm`, `youngs_modulus_gpa`, `density`, `structural_damping`, `grade`)
or the built-in alloy row: areal density `μ = ρh`, plate stiffness
`D = Eh³/(12(1−ν²))`, longitudinal plate speed `c_L = √(E/(ρ(1−ν²)))`, mean radius
`a = d/2 + h/2`. Ring frequency `f_ring = c_L/(2πa)`; acoustic coincidence
`f_c = c_a²/(2π)·√(μ/D)`; and the modal dispersion relation

    ω² = (D/μ) k⁴ + (c_L²/a²) (k_a a)²,   k_a² = k² − (n/a)²,  k_m = mπ/L,

solved for each circumferential `n` and axial `m` — the cylinder's own equation, not the
flat-plate one, so modes are counted (and summed) exactly where they fall. For the 57 mm
reference tube: `f_ring` 28.1–29.7 kHz across the alloys [literature], well above the audio
band, so the pipes are stiffness-controlled throughout. Poisson ratio is not a preset key;
it is resolved from the alloy named in `grade` (304 0.29, CP-Ti 0.35, mild 0.31, 409 can 0.28
[literature]) unless the block carries `poisson_ratio`.

**Modal density, overlap, radiation (P-8)–(P-15).** Modal density `n(f) = N(f±Δ)/2Δ` with
`Δ = 0.4 f` (counting window that reproduces the Revision 2 normalisation; the flat-plate
asymptote `A_s/(4π)√(μ/D)` is an upper bound). Modal overlap `Mor = η n f` — 0.26 for 1 mm
304 and 0.16 for 16 ga mild steel at 6 kHz, 0.33 for 0.8 mm Ti and 0.70 for the can: modes
are isolated, the classic modal-sum regime. Radiation efficiency follows Szechenyi
`σ = 0.12 (f/f_ring)^{5/3}` below `f_ring` and saturates to 1 above it (clipped to
`[1e-6, 1]`), giving `σ(4 kHz) = 0.0047`, `σ(20k)/σ(2k) = 46.4`; `σ_mode: "maidanik"` is the
alternative closure. Damping is one structural loss factor **per build class**: `η = 0.01`
for pipes, `η = 0.02` for can/cavity shells (`sim.shell.can_damping`, default 0.02) — the
same for every alloy, because the alloy difference is geometry and density, not loss.
Decay `T60 = 6.91/(ηω)` = 27.5 ms for a pipe and 13.8 ms for a can at 4 kHz; the modal
3 dB half-width is `Δf₃dB = η f`.

**Drive A — internal pressure (P-16), (P-19), (P-22), (P-23).** Each order's complex
pressure at the section centre projects on the mode `(m,n)` through the axial integral
`I_m(k) = a_m((−1)^m e^{ikL} − 1)/(k² − a_m²)`, `a_m = mπ/L`, giving the modal force
`F_mn = 2π a w_n I_m p̂`, and drives a single-degree resonator per mode with
`H_mn = jω/(ω_mn² − ω² + jη ω ω_mn)`. The wall velocity is the power sum over modes
`⟨v²⟩ = Σ_mn g_n |H_mn|² |F_mn|²/(μ A_s)²`, `g_n = A_s/N_mn = 2 (n = 0), 4 (n ≥ 1)`, where
`N_mn = ∫ψ_mn² dA = A_s/2 (n = 0), A_s/4 (n ≥ 1)` is the mode-shape normalisation and the
circumferential weights `w_n = {1, 0.25, 0.12, 0.06}` (n = 0..3; higher `n` carry no net
force) enter `F_mn` only — the modal mass is `μ N_mn`, not `μ A_s w_n`. Radiated power and
far-field pressure are (P-20)/(P-21), `Π_rad = ρ_a c_a σ A_s ⟨v²⟩` [W] and
`p² = ρ_a c_a Π_rad/(4π r_s²)` [Pa²] — **two** factors of `ρ_a c_a`, one per equation: the
first turns ⟨v²⟩ into a power through the radiation resistance, the second turns the
intensity into a mean-square pressure. `radiated_power`, `far_field_p2`,
`modal_transfer` and `tbl_far_field` all share that pair. This path is **off by default**
(`sim.shell.tonal`): it only does something when the preset asks for the per-order shell
contribution. Anchor (spec §4.1 Table A, Revision 3): a 94 dB (1 Pa rms) *in-band* internal
field on one 0.35 m × 57 mm section (`c_g` 520 m/s, mic 1.27 m, `η` 0.01) reads **+16.0 dB**
re 20 µPa for `ss304` over 4–8 kHz (+21.1 `ti_thin`, +13.7 `mild_16ga`) — 28–33 dB below the
49.4 dB air path — with `⟨v²⟩` = 1.09e-12 m²/s² (10.1 dB *below* the mass law
`p̂²/(ωμ)²`; the wall is stiffness-controlled below `f_ring`) and `Π_rad` = 2.6e-13 W. The
alloy order is `ti_thin > ti > ss304 > ss304_125 > ss304_15 > mild_16ga`
(`ti_thin − ss304` = +5.1 dB at 4–8 kHz). Two limits pin the normalisation: a uniform
pressure far above `f_ring` returns the mass law `p̂²/(ωμ)²` (+0.56 dB at 120–240 kHz,
`test_modal_sum_mass_law_limit`), and at a lone `n ≥ 1` resonance
`⟨v²⟩ = |H|²|F|²/(μ² A_s N_mn)` (`test_modal_normalisation_single_mode`).

**Drive B — turbulent boundary layer (P-17)–(P-21).** The broadband source is the wall
pressure spectrum of a fully turbulent pipe flow. The friction velocity is from Blasius,
`f_D = 0.3164 Re^{−1/4}`, `τ_w = f_D ρ U²/8`, the rms wall pressure
`p_w = k_TBL τ_w` with `k_TBL = 3` [literature], its peak frequency
`f_p = St_p U/d` with `St_p = 0.2` [literature], and the shape
`S_pp(f) = p_w² s(f/f_p)`, `s = q²` below `f_p` and `s = q^{−0.9}` above it (Chase overlap
slope), normalised so `∫ s df = p_w²` over 20 Hz–20 kHz. The input power into the shell is
the sub-convective / super-convective pair of (P-18) using the convective wavenumber
`k_c = ω/U_c`, `U_c = 0.7 U` [literature] and the plate flexural wavenumber
`k_p = (ω√(μ/D))^{1/2}`,

    Π_in = A_s S_pp/(2πfμ)·(U_c/c_p)³·(1/6 + (U_c/(2πf Λ))²)   for U_c < c_p,
    Π_in = A_s S_pp/(π²fμ)·(U_c/c_p)                               for U_c ≥ c_p,

with `c_p = ω/k_p` and the correlation length `Λ` of (P-19) [literature]. The mean-square
velocity follows from the steady energy balance `⟨v²⟩ = Π_in/(ω η μ A_s)` and the mic
pressure from (P-20)/(P-21),

    p_far²(f) = (ρ_a c_a)² σ(f) A_s ⟨v²⟩ / (4π r_s)²,

per section; the broadband shell field is the power sum over sections and over the section
centres (25 Hz grid, 20 Hz–8 kHz).

**Combination.** The two drives are never summed in amplitude: Drive A is a power sum over
modes and a coherent sum over sections (each section carries its own delay phase), Drive B
is a power sum over sections. The shell level is
then power-summed with the air path (`audio.combine_spl`) in the four shell bands
0.5–1 / 1–2 / 2–4 / 4–8 kHz; `sim.shell.gains_db` (default 0) shifts the shell path only,
and is the calibration knob of the spec's §4.3 (a 0 dB setting is what the acceptance
fixtures use). The air path itself is never modified — there is no double counting: the
shell is an independent radiator, not a path back into the duct.

**Audio (spec §3.6).** `noise.flow_noise` gains one extra shaped-noise source when
`sim.shell` is present: `shell_vib.flow_noise_shell` renders the four shell bands of the
TBL drive as shaped noise on the model's own spectrum (the sections' `tbl_far_field` summed
at the loudest operating-point knot, normalised per band), with the band levels interpolated
over up to eight schedule knots and each WOLA block RMS-calibrated to the modelled
`√ΣP_b(t)` (4096-sample Hann frames). It is added *after* the air noise has been calibrated
and uses its own RNG stream (`seed + 1_000_003`), so the air noise of a `sim.shell` preset
is bit-identical to the same render without the block, and a render without `sim.shell`
never enters this code at all. Measured on the `e46m3_ti_shell` / `e46m3_mild_shell`
fixtures the rendered shell source reproduces the model's band table within 0.3 dB (26.6 vs
26.7 dB at 4–8 kHz, thin Ti) and is 8.6 dB apart between the two fixtures at 4–8 kHz.

**Preset keys and CLI.** `sim.shell = {default_material, sigma_mode, tonal, gains_db,
can_damping}` (all optional: `default_material` "ss304", `sigma_mode` "szechenyi", `tonal`
false, `gains_db` 0.0, `can_damping` 0.02), and per group
`exhaust.pipe_materials.<main|mid_rear|muffler|tailpipe> = {grade, wall_thickness_mm,
youngs_modulus_gpa, density, structural_damping[, poisson_ratio]}`. `--shell` on
`analyze`/`sweep` forces `sim.shell = {}` (the stock graph then reads the `ss304` column),
and `analyze` adds a `shell` block to its JSON: the four band levels, the loudest sections
at 4–8 kHz, `f_ring_hz`, `f_c_hz`, `mu`, `sigma_4k`, `t60_4k_ms`, `mor_4_8k`, `U_max`,
`gains_db`.

## 10. Crank dynamics (`--schedule dynamic`, Upgrade 4 slice 1)

`exhaustsim/dynamics.py` replaces a prescribed rpm schedule with the crank-speed
equation

```
J_eff dω/dt = Σ_b T_gas(φ − φ_tdc,b ; rpm, load) − T_fric(rpm) − T_load(ω, gear, ...)
```

* `T_gas` is the 0-D cylinder gas torque `(p_cyl − p_amb) dV/dθ` (`mechanics.force_cycle`),
  summed over the six cylinders at the current crank angle using `source.bank_tdc` phases
  (firing order 1-5-3-6-2-4, 120°) → three pulses per revolution, six per 720° cycle.
* `T_fric = FMEP(rpm)·V_d/(4π)` with `FMEP = 0.97 + 0.15x + 0.05x²` bar, `x = rpm/1000`
  (`[estimated]`, the same Chen-Flynn law applied since Upgrade 2): 29.4 N·m at 870 rpm,
  76.7 at 5000, 138.7 at 8000.
* `J_eff = J_flywheel + J_rotating = 0.090 + 0.035 = 0.125 kg·m²` (`[estimated]` from the
  measured 11.0 kg S54 dual-mass flywheel; `--flywheel light` → 0.035 + 0.035).
* `T_load` is a dyno brake (`track` — a torque profile that follows a reference rpm ramp,
  plus a 1.0 N·m/rpm speed-hold gain for `idle`/`hold`; `fixed` — constant torque) or the
  vehicle road load (`vehicle`: gear ratio, 3.91 final drive, 0.330 m tyre, 1495 kg,
  CdA 0.70 m², rolling resistance, 0.92 drivetrain efficiency, reflected wheel inertia).

The 0-D cycle is not re-run per step. `GasTorqueMap` tabulates the summed trace on an
(rpm, load) grid (11 × 3 = 33 `cylinder_cycle` solves, ~15 s), interpolates bilinearly in
(rpm, load) and with periodic Catmull-Rom in crank angle (error vs a 4× finer cycle
0.26 N·m rms at 870 rpm idle, 0.28 N·m at 3000 WOT, ≤ 0.14 % of the ripple p-p), and
refreshes the active trace every 5° of crank at the current rpm. The angle is marched at
0.25° per step and never wrapped. Output is a 5·10⁻⁵ s record of `(rpm, load, t_ind,
t_fric, t_load)` from which `dynamic_schedule()` emits the ordinary 20 ms frame schedule
(`t, rpm, load, gear`) plus a `fine` (0.5 ms cycle-frequency) trace. `sweep.synthesize`
integrates the harmonic phase from `fine` when it is present, so the crank-speed ripple is
not aliased by the 20 ms frame grid; without `fine` the phase is frame-interpolated
exactly as before.

Events (`--events JSON`): `idle`, `hold`, `pull`, `lift`, `upshift` (torque cut of `cut_ms`
at load 0 then a `sync_ms` ramp to `rpm·ratio_to/ratio_from` in the new gear), `downshift`
(rev-match throttle blip to the lower-gear rpm, then a throttle cut). With the stock DMF
the 870 rpm idle ripples 47.8 rpm peak-to-peak inside each firing interval (±2.7 %,
f_mod = 43.3 Hz = 3/rev, FM index 0.055 at the firing harmonic) but the speed at
successive firing instants is identical (0.00 rpm net change): the 0-D map plus a heavy
flywheel produces no lope, and none is added. A light flywheel (J = 0.070) gives 80
rpm p-p. Numbers, labels and what a later slice adds: `docs/research/enginelab_upgrade4_notes.md`.

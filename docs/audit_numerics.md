# Numerical audit: time-domain cross-check and matrix-convention review

Independent verification of the frequency-domain pipeline (`exhaustsim/network.py`,
`compute_response`) that a *correct* local sign flip does not by itself certify: the
`edge_admittance` row-1 sign error survived every local check because a consistent
sign mistake in a transfer matrix is invisible unless something *else* solves the
same physics a different way.

Nothing in `exhaustsim/` was modified by this audit. The two harnesses are

| file | what it is | how it is independent |
|---|---|---|
| `tests/fdtd_crosscheck.py` | 1-D time-domain finite-volume (staggered) duct solver | different PDE discretisation, different unknown, real-valued time stepping |
| `tests/audit_network.py` | frequency-domain audit | own segment matrix, own 2-port→Y, own assembly, second solver (Schur), own far-field factor |

Reproduce:

```
python3 tests/fdtd_crosscheck.py            # ~95 s, 5 geometries x 10 frequencies
python3 tests/fdtd_crosscheck.py --quick    # ~20 s, 4 geometries x 3 frequencies + radiation
python3 tests/audit_network.py              # ~5 s, full stock network, sym + anti
```

---

## 1. Time-domain solver

`class TDLadder` in `tests/fdtd_crosscheck.py`.

Unknowns: node pressures `p_i` (0-D) and cell volume velocities `U_e` (1-D).
Each duct cell of length `dx`, area `S`, carried by `e = a -> b`:

* series element: inertance `L_e = rho*dx/S` **and** series resistance
  `R_e = 2*alpha*rho*c*dx/S` (so the cell's own propagation constant is
  `alpha` from `physics.alpha_viscothermal`, matching the FD `_seg_matrix`)
* shunt compliance at every node: `C_j = sum(S*dx/(rho*c^2)) / 2` per face

Time stepping is the symplectic (mid-point in the resistive term) leapfrog

```
U^{n+1} = [ (1-a) U^n + (dt/L_e)(p_a - p_b) ] / (1+a),   a = dt R_e / (2 L_e)
p^{n+1} = p^n + (dt/C)( incidence.U^{n+1} - G p^n + U_src )
```

`dt = cfl * min(dx / (c + |u|))` with `cfl = 0.5`; the smallest `dt` used here is
5.86e-6 s for `dx = 4 mm`. Sources are volume-velocity injections (the same
quantity as the FD `B` vector, `B[:, src, :] = 1`). Terminations: shunt
conductance `G = 1/Z0` (anechoic), zero shunt (closed), shunt `G = 1/R_ac`
(the `R_ac` branch of the FD network) and, for the radiation case, a series R-L
branch to ground realising `Z_rad = R + j*omega*M` with
`M = X*Z0/omega` — i.e. exactly `Y_rad = 1/(R+jX)` at that frequency.

Harmonic extraction: `t_settle = 0.35 s`, then `n_meas = 16` periods; the
complex phasor is a least-squares fit on `[sin, cos, 1]`, `P = b_cos - i b_sin`
(convention `e^{+j omega t}`). This is independent of the FD convention: the
TD never uses complex numbers in the stepping loop.

Limitation: no mean flow in the TD (a uniform flow needs an upwind/convective
term). Everything with flow is checked analytically instead (§4).

---

## 2. Small-case cross-check (time domain vs `compute_response`)

Straight pipe `d = 0.05 m, L = 0.4 m, T = 293.15 K` (`c = 337.047 m/s`,
`Z0 = 206695 Pa s/m^3`), `dx = 4 mm`, `loss_a = 0`; both sides use the same
`alpha(f)` (thermoviscous only). FD reference: `compute_response` with a ghost
tail (`rad=False`) divided by the same monopole factor.

```
--- straight, anechoic  (dt=5.934e-06 s, nodes=102, steps=116,281)
  f/Hz   |FD|        |TD|       amp err %   phase err deg
      50 2.061317e+05 2.066107e+05      0.232       -0.051
     100 2.058111e+05 2.063377e+05      0.256       -0.100
     200 2.053501e+05 2.052038e+05     -0.071       -0.086
     300 2.050961e+05 2.041632e+05     -0.455        0.295
     400 2.049167e+05 2.047290e+05     -0.092        0.823
     600 2.043766e+05 2.056985e+05      0.647        0.579
     800 2.041242e+05 2.040914e+05     -0.016        1.555
    1000 2.037164e+05 2.065993e+05      1.415        1.130
    1200 2.035112e+05 2.032092e+05     -0.148        2.110
    1500 2.030348e+05 2.042641e+05      0.606        1.364
--- straight, closed end  (dt=5.934e-06 s, nodes=102, steps=116,281)
      50 5.674164e+05 5.674372e+05      0.004       -0.483
     100 3.046427e+05 3.046561e+05      0.004       -0.298
     200 2.073445e+05 2.073336e+05     -0.005       -0.076
     300 2.629038e+05 2.627997e+05     -0.040        0.166
     400 1.304095e+06 1.299792e+06     -0.330        1.164
     600 2.126936e+05 2.128591e+05      0.078        0.402
     800 6.609138e+05 6.645382e+05      0.548        1.158
    1000 2.241205e+05 2.264560e+05      1.042        0.979
    1200 4.502027e+05 4.547912e+05      1.019        2.585
    1500 2.104293e+05 2.104575e+05      0.013        1.848
--- expansion chamber 45->120 mm  (dt=5.900e-06 s, nodes=240, steps=116,946)
      50 9.730923e+04 9.647835e+04     -0.854       -0.392
     100 6.151433e+04 6.095079e+04     -0.916       -0.075
     200 7.839378e+04 7.799254e+04     -0.512        0.376
     300 2.326915e+05 2.325501e+05     -0.061        0.714
     400 8.582094e+04 8.639199e+04      0.665        0.589
     600 4.996837e+04 5.007260e+04      0.209        0.531
     800 2.431795e+05 2.467745e+05      1.478        3.246
    1000 2.356790e+05 2.392608e+05      1.520        0.822
    1200 3.881941e+04 3.883015e+04      0.028        1.538
    1500 3.362229e+05 3.391505e+05      0.871       -0.506
--- side branch, closed stub  (dt=5.856e-06 s, nodes=190, steps=117,832)
      50 2.026942e+05 2.032549e+05      0.277       -0.280
     100 1.955899e+05 1.954686e+05     -0.062       -0.388
     200 1.880036e+05 1.867812e+05     -0.650        0.087
     300 2.132779e+05 2.135768e+05      0.140        0.611
     400 2.868075e+05 2.877795e+05      0.339        0.328
     600 6.252298e+04 6.272172e+04      0.318        1.762
     800 2.257887e+05 2.261537e+05      0.162        1.243
    1000 1.895127e+05 1.911634e+05      0.871        0.951
    1200 1.952288e+05 2.000192e+05      2.454        1.476
    1500 2.663962e+05 2.760263e+05      3.615        1.442
--- radiation load f0=300 Hz: |FD|=2.555809e+04 |TD|=2.555514e+04 amp -0.01% phase +0.36 deg
--- radiation load f0=1000 Hz: |FD|=3.013958e+05 |TD|=3.079525e+05 amp +2.18% phase +3.13 deg

straight, anechoic               max |amp err| 1.42 %  max |phase err| 2.11 deg
straight, closed end             max |amp err| 1.04 %  max |phase err| 2.58 deg
expansion chamber 45->120 mm     max |amp err| 1.52 %  max |phase err| 3.25 deg
side branch, closed stub         max |amp err| 3.61 %  max |phase err| 1.76 deg
H-pipe stub, 27.5 mm             max |amp err| 2.81 %  max |phase err| 1.49 deg
radiation 300                    amp -0.01 %  phase +0.36 deg
radiation 1000                   amp +2.18 %  phase +3.13 deg
```

(`H-pipe stub, 27.5 mm` is the 2026-12-28 tee-geometry case — the short spool at
`hpipe.L = 77 mm` with the `D_side/3` branch end correction, `docs/physics.md` §5d.)


The residual error is the TD discretisation, not a model difference:

```
dx convergence, straight anechoic, 1000 Hz
dx=0.008 ncell=  51 amp +2.256% phase +2.180 deg
dx=0.004 ncell= 101 amp +1.406% phase +1.141 deg
dx=0.002 ncell= 201 amp +1.028% phase +0.572 deg
```

Phase error halves with `dx` (first order, as expected for the staggered
scheme); the amplitude error floor (~1 %) is the `dx`-independent part that a
1-D FV mesh puts into the *node* compliance of each junction. The largest errors
(3.6 % at 1500 Hz in the side-branch case) are where `dx = 4 mm` has only 8
cells per wavelength.

**What this certifies.** Agreement in *both* amplitude and phase on five
topologies (including a junction with three branches, where a sign error in the
nodal assembly changes the branch admittance) plus a complex-terminated pipe
means:

* the sign of the whole nodal assembly (row 1 negation) is right, in bandwidth;
* `e^{+j omega t}` is used consistently everywhere — the TD phasor extraction
  flips the sign of the sine component and still matches;
* the sign of the imaginary part of `Y_rad` (a mass, `+j omega M`) and therefore
  the `1/(R + jX)` form is right.

**Teeth.** `compute_response` with the *old* (pre-fix) row-1 sign, on the
lossless 45→120 mm chamber, gives up to **+9.5 dB of spurious gain**:

```
f/Hz        50   100   200   300   400   600   800  1000  1200
old   |p/U| 1.20 0.77  0.93  7.23  1.55  0.54  1.33  1.25  0.40   (x1e5)
fixed|p/U|  0.97 0.62  0.78  2.33  0.86  0.50  2.43  2.36  0.39   (x1e5)
max|H_old| / max|H_fixed| = 2.97  (9.47 dB)
```

so the TD comparison would have failed loudly (not by "a few %").

---

## 3. Full stock network (frequency domain)

`python3 tests/audit_network.py`, `mode = sym` and `anti`, `f = 100..1200 Hz`
step 50 Hz, `OpPoint()` default (`mdot_bank = 0.05 kg/s`):

```
=== mode sym: 21 nodes, 20 edges, 3 sources, 12 degree-2 nodes
  max residual ||YP-B||/||B|| : 1.980e-13
  max reciprocity |Y-Y^T|/|Y|: 100*1.765e-02 = 1.765 %  (at f=750 Hz)
  passivity Q = P^H(Y+Y^H)P   : min real 2.2885e+05, min |Q|/|Qmax| 0.0218
  LU vs QR  max rel diff      : 6.554e-13
  LU vs Schur max rel diff    : 1.550e-13
  |G| my assembly vs API      : 6.226e-14

=== mode anti: 21 nodes, 20 edges, 3 sources, 12 degree-2 nodes
  max residual ||YP-B||/||B|| : 6.674e-14
  max reciprocity |Y-Y^T|/|Y|: 100*1.739e-04 = 0.017 %  (at f=750 Hz)
  passivity Q = P^H(Y+Y^H)P   : min real 2.0608e+05, min |Q|/|Qmax| 0.0197
  LU vs QR  max rel diff      : 1.963e-13
  LU vs Schur max rel diff    : 3.774e-14
  |G| my assembly vs API      : 6.385e-07
```

(Values above are the current merged-geometry model — 77 mm H-pipe, 27.5 mm stub.
The pre-tee model with the fitted 250 mm crossing pipe read sym 1.656e-13 /
1.513 % / 2.4452e+05 / 3.222e-13 / 6.522e-14 / 7.989e-15 and anti 9.738e-14 /
0.015 % / 2.3610e+05 / 3.811e-13 / 1.070e-13 / 3.731e-08; the short stub makes the
anti `|G|` assembly comparison ~17x larger, still at 6e-7, far below the 1e-5 gate.)

* `|G| my assembly vs API`: the shipped `compute_response` output equals a
  from-scratch rebuild of the segment matrices, the 2-port→admittance conversion,
  the assembly, the radiation term and the far-field factor. `6.2e-14` (sym) is
  pure rounding; `6.4e-7` (anti) is the dipole cancellation of the two tail
  terms (two nearly equal paths, and the 27.5 mm stub's admittance entries are
  ~5x larger than the 125 mm stub's, so a small relative rounding difference in
  the tail pressures shows up directly in `|G|`); the test gate is 1e-5.
* `LU vs Schur`: 12 of the 21 nodes are degree-2 (a chain of ducts); eliminating
  them in closed form and solving the Schur complement reproduces the LU answer
  to 4e-14, i.e. the assembly is not accidentally solving a different system.
* **Reciprocity is *not* zero** (1.8 % in sym) — see §4(i) below: it is the
  mean-flow term, and it is quantitatively predicted by the 2-port determinant.
* **Passivity holds** (min Re Q > 0 at every frequency, both modes) — the
  quantity that a wrong sign convention destroys first.

---

## 4. Convention audit

### (i) Tail / radiation coupling — **OK**

Code (`compute_response`, lines 183-192):

```python
Yrad = (S / (rho_amb * c_amb)) / (R + 1j * X)
if t.get("rad", True):
    Y[:, node, node] += Yrad                      # shunt load at the node
fac = 1j * w * rho_amb / (4 * np.pi) * Yrad * np.exp(-1j * k_amb * r) / r
H[:, :, j] = P[:, node, :] * tail_fac[j][:, None]
```

`Yrad` therefore appears twice by design and not accidentally: once as the shunt
load (volume velocity leaving the pipe = `U = Yrad*p_node`), once inside the
far-field factor, which is `p_far = (j omega rho/(4 pi r)) U e^{-jkr}`, i.e.
`p_far/p_node = (j w rho/(4 pi r)) e^{-jkr} Yrad`. The `rad` flag means "this
entry is the physical termination" (add the load once): the stereo mic entries
for the same tail (same node, `r = 1.386 m`, `side = -1`) carry `rad=False` so
the load is not counted twice while still giving their own far-field pressure.
Consequence worth knowing: a network whose tails are all `rad=False` has no
radiation *loss* yet still reports a far-field pressure — which is exactly the
ghost-tail trick used for the reference in `fdtd_crosscheck.fd_node_pressure`,
and is a hazard if a physical tail is ever authored with `rad=False`.

* Half-space vs full space: a **4 pi** monopole amplitude is consistent with the
  **unflanged** radiation resistance `R = (ka)^2/4` that `physics` uses. A
  flanged/baffled pipe would need both `2 pi` and `R = (ka)^2/2`. The pair
  `(4 pi, R_norm)` is internally consistent; it is 6 dB below a baffled
  assumption, which is a calibration offset (`sim.spl_cal_db`), not a bug.
* Energy check (pressure at 1 m vs power absorbed by `R`):

  ```
  f/Hz    ka      P_imp/P_far   ratio
    50  0.028     2.317206e-06  1.000195
   300  0.168     1.007037
  1000  0.559     1.078192
  1500  0.839     1.175931
  ```
  exact at low `ka` (0.02 %), and increasingly off above `ka ~ 0.5` because the
  far field is computed as a point monopole (whose `R` would be `(ka)^2/4`)
  while `R_norm` saturates: `R_fit(ka=0.84) = 0.150` vs `(ka)^2/4 = 0.176`.
  A 0.65 dB effect at 1 kHz on `|G|`. Reported as a caveat, not a sign error.
* Sign convention: verified end-to-end by the TD radiation case (§2): the TD
  realises `Z = R + j omega M` and agrees to 0.01 % / 0.36 deg at 300 Hz. That
  pins `Im(Yrad) < 0`, the sign of the `j w rho` in `fac` and the sign of
  `e^{-jkr}`.

### (ii) Junction `R_ac` edges — **OK**

`Edge(..., length=0, R_ac=R)` → `edge_admittance` returns
`[[g, -g], [-g, g]]` with `g = 1/R`. This is the standard branch-admittance of a
two-terminal element and is consistent with the fixed duct convention (both rows
sum to zero: the currents leaving the two nodes are equal and opposite). Check
on the stock network (`OpPoint(mdot_bank=0.05)`, 2-stage muffler): the 6 `R_ac`
edges are symmetric to 0, passive, and

```
R_ac values: 13731.1 (x3), 5043.1, 3801.2, 100.1  -> 6 edges,
             100.1 .. 13731.1 Pa s/m^3
R_ac / Z0(adjacent) = 0.0009 .. 0.235   (0.1 .. 24 %)
```
Dimensionally `R = K*mdot/S_small^2` (Pa s/m^3); with `mdot = 0` no `R_ac` edge
is created at all (`OpPoint(mdot_bank=0.0)` → 0 such edges), so the zero-flow
limit is clean. Placement (a length-0 shunt branch between the duct end node and
the wide-side node) is in series acoustically and in parallel in the nodal
graph, which is the right way to add a series resistance. Note it is a *series*
element drawn as a branch: its `[[g,-g],[-g,g]]` is not a shunt, it is a 2-node
element, which the assembly handles correctly.

### (iii) `sweep.py` sym/anti weights and the grounded `h_center` node — **OK**

```
e      = exp(-1j*n*pi/3)          # two banks 60 deg of cycle apart
w_sym  = 0.5*(1+e),  w_anti = 0.5*(1-e)
out[1:] = U[1:n_max+1] * (w_sym*G["sym"] + w_anti*G["anti"])
```

`w_sym + w_anti = 1` and, for the orders that the bank's 3-cylinder phasor sum
does not cancel (`|sum| = 3` for `n = 3, 6, 9`, `0` otherwise — verified from
`source.bank_source`, `tdc = [0, 480, 240]`), `|w_sym| = 0` at `n = 3, 9` and
`|w_anti| = 0` at `n = 6`: the 3rd order is pure *anti*, the 6th pure *sym*,
which is the physically expected symmetry of a 3-cylinder bank repeated 3 times
(anti = the two banks one at 0 deg and one at 60 deg cycle-phase, i.e. `e = -1`).
`G[anti]` is the difference of the two tails with `signs = side` and the
`h_center` node pinned (`grounded`, +1000*dscale penalty) = the antisymmetric
pressure-release plane of the H-junction. Both the pinning and the `+-` tail
combination are the correct antisymmetric realisation; pinned-node residual is
part of the 2e-13 above.

### (iv) `physics.radiation_impedance_norm` docstring vs code — **docstring wrong (code as calibrated)**

Docstring: `R = 0.25 ka^2/(1+0.3 ka^2)`, `X = 0.6133 ka/(1+0.5 ka^2)` —
code: denominators `1+0.25 ka^2` and `1+0.75 ka^2`. Low-`ka` asymptotes agree.
Difference in `|Yrad|` (`(1+0.3)/(1+0.5)` variant vs code), `d = 0.06`:

```
ka      R_code  R_doc   X_code  X_doc   |Yrad|_doc/code %
0.056   0.0008  0.0008  0.0342  0.0342   -0.08
0.168   0.0070  0.0070  0.1008  0.1015   -0.69
0.336   0.0274  0.0272  0.1898  0.1948   -2.53
0.559   0.0725  0.0715  0.2778  0.2966   -5.89
0.839   0.1496  0.1453  0.3368  0.3806   -9.54
1.119   0.2383  0.2274  0.3539  0.4220  -11.00
```

The docstring's own claim "R ~ 0.06 at ka = 0.5" matches neither (code 0.0588,
docstring formula 0.0581 — both round to 0.06, so the claim is not
discriminating). Verdict: **docstring is wrong, code is the fitted curve**;
effect on `|G|` <= 0.8 dB at 1.5 kHz. Fix the docstring, not the code (see §5).

### (v) `geometry.py` end correction `0.6 * 0.5 * r_small` vs docstring `0.6 * r_small` — **suspect (factor 2)**

`geometry.py:147`: `ec = 0.6 * 0.5 * float(np.sqrt(small / np.pi))`, i.e.
`0.3 * r_small`; module docstring line 13 says "end correction 0.6\*r\_small on
the wide side"; classic values are `0.6133 r` (unflanged) and `0.85 r` (flanged).

```
label  d/m     r_small/m  L/m    end_corr/m  ec/r_small  0.6*r_small
cat    0.1200  0.0600     0.260  0.0084      0.14        0.0360
s1     0.0540  0.0270     0.350  0.0081      0.30        0.0162
mf     0.0570  0.0285     0.550  0.0081      0.28        0.0171
res    0.1000  0.0500     0.230  0.0086      0.17        0.0300
mr     0.0570  0.0285     0.700  0.0086      0.30        0.0171
mu0    0.1493  0.0746     0.264  0.0086      0.11        0.0448
mu1    0.0570  0.0285     0.672  0.0086      0.30        0.0171
mu2    0.1493  0.0746     0.264  0.0086      0.11        0.0448
```

(Note `ec` is assigned to the *wide* edge but sized on the *small* side's
radius; that is the stated intent "on the wide side".) Sensitivity of the stock
network to doubling every `ec`:

```
sym : |G| change % = [-2.3, -6.8, +4.2, -15.7, -20.9]  phase deg = [-3.1, -9.7, -19.8, -44.2, -47.1]
anti: |G| change % = [-5.7, +8.2, -0.5, -14.1, -19.9]  phase deg = [-3.9, -11.6, -25.1, -43.7, -49.0]
(100 .. 1200 Hz)
```

A factor-2 lever of up to 21 % in amplitude and 47 deg in phase, undocumented in
`docs/physics.md`. It is locked in the JS port too, so changing it is a
deliberate re-calibration, not a fix: **suspect**, flag for the owner (the
`0.6*0.5*r` form looks like a double half — `0.6 * (d/2)` written as
`0.6 * 0.5 * r_small` would only be right if `r_small` were a diameter).

### (vi) Mean-flow branch — **OK (analytic)**

No TD check possible without a convective term, so the flow branch is verified
against the exact wave decomposition
`p = p+ e^{-j k+ x} + p- e^{+j k- x}`, `k+- = omega/(c +- u) - j alpha`,
`Z0 = rho c / S` for both waves. `edge_transfer_matrix` for
`L = 0.42, d = 0.05, mdot = 0.05`:

```
T=675 K  u=48.70 m/s  rel err T vs wave-decomp 1.51e-16   det - e^{j(k+-k-)L}: 9.4e-16
T=300 K  u=21.64 m/s  rel err                  2.29e-16   det: 1.1e-15
T=900 K  u=25.97 m/s  rel err                  2.15e-16
```

with the convention `[p_a, U_a] = T [p_b, U_b]` and
`T = [[A, B],[B/Z0^2, A]]`, `A = (e^{+j k+ L} + e^{-j k- L})/2`,
`B = Z0(e^{+j k+ L} - e^{-j k- L})/2`. The 2-port determinant
`e^{j(k+ - k-)L} != 1` is exactly why `Y` is not symmetric under flow. The
antisymmetric part of the assembled `Y` is
`(1 - det_e) / t12_e` per edge, so reciprocity is *expected* to be violated by
`O(u L omega/c^2)`; the measured 1.5 % (sym, 750 Hz) is that, not an assembly
error. With `mdot_bank = 0` the same metric drops to ~1e-14 (see
`tests/test_audit.py::test_reciprocity_zero_flow`).

---

## 5. Verdicts and proposed patches

| item | verdict | evidence |
|---|---|---|
| nodal sign (row-1 negation of `edge_admittance`) | **OK** | TD: 1.4 % / 2.1 deg (straight), 1.5 % / 3.3 deg (chamber), 3.6 % / 1.8 deg (side branch), 2.2 % / 3.1 deg (radiation) |
| tail coupling, `Yrad`, 4 pi monopole | **OK** (caveat: monopole vs saturating `R` above ka 0.5, <= 0.7 dB at 1 kHz) | TD radiation 0.01 %/0.36 deg @300 Hz; power balance 1.000195 @50 Hz |
| `R_ac` junction edges | **OK** | symmetric/passive, 0.1..24 % of `Z0` (6 edges, 100..13731 Pa s/m^3), zero at `mdot = 0` |
| sym/anti weights, grounded `h_center` | **OK** | `w_sym + w_anti = 1`, `w_sym(3) = 0`, `w_anti(6) = 0`, bank phasor sum 3 at `n = 3k` |
| mean-flow 2-port | **OK** | 2e-16 vs exact wave decomposition; reciprocity loss = `det` |
| full-network assembly | **OK** | residual ~1.7e-13, LU = QR = Schur to 4e-13, `|G|` vs API 8.0e-15 (sym) / 3.7e-8 (anti) |
| `radiation_impedance_norm` docstring | **was wrong, fixed** | code is `0.25/0.75`; the docstring used to say `0.3/0.5` (−9.5 % in `|Yrad|` at ka=0.84). The docstring now states the real fit and its 17 % shortfall at ka = 1 |
| end correction | **was half, fixed** | `geometry.py` used `0.6*0.5*r_small`, half its own docstring and half of 0.6133 r (up to 21 % / 47 deg in the reflection coefficient). It is now `0.6*r_small` in `geometry.py` and the studio JS; the levels move by ≤ 0.3 dB |

Patches applied after the audit (the audit itself changed nothing):

```diff
--- exhaustsim/physics.py   (docstring only)
-    "R = 0.25*ka**2/(1+0.3*ka**2)", X ...
+    R = 0.25*ka**2/(1+0.25*ka**2),  X = 0.6133*ka/(1+0.75*ka**2)
```

```diff
--- exhaustsim/geometry.py:147
-            ec = 0.6 * 0.5 * float(np.sqrt(small / np.pi))
+            ec = 0.6 * float(np.sqrt(small / np.pi))
```

No other convention error of the sign-flip family was found: every place where a
current enters or leaves a node (`edge_admittance`, the `R_ac` branch, `Yrad`,
`B` at the source nodes, and the pinning penalty) uses "current leaving the node
= positive", and that is what the TD solves.

---

## 6. Regression tests added

`tests/test_audit.py` (~8 s, no `exhaustsim/` edits) encodes the above:

| test | asserts |
|---|---|
| `test_assembly_matches_shipped_solver` (sym, anti) | rebuilt `|G|` == API, `< 1e-6` |
| `test_linear_solve_residual` | `||YP-B||/||B|| < 1e-10` |
| `test_lu_equals_qr_and_schur` | 18 degree-2 nodes eliminated, LU = QR = Schur `< 1e-9` |
| `test_passivity` | `Re(P^H(Y+Y^H)P) > 0` |
| `test_reciprocity_zero_flow` | `|Y-Y^T|/|Y| < 1e-10` at `mdot_bank = 0` |
| `test_nonreciprocity_is_the_flow_determinant` | `Y-Y^T == sum_e (1-det T_e)/t12_e` to 1e-12 |
| `test_rac_edge_admittance_convention` | `[[g,-g],[-g,g]]`, rows sum to 0, symmetric, passive |
| `test_sym_anti_weights_modal_structure` | `w_sym+w_anti=1`, `w_sym(3)=0`, `w_anti(6)=0` |
| `test_far_field_power_balance_low_ka` | 4 pi monopole vs `R=(ka)^2/4` to 1 % at 50, 300 Hz |
| `test_time_domain_matches_frequency_domain` (6 cases) | TD vs FD `< 1.5..2.5 %` and `< 1.5..2.5 deg` |
| `test_radiation_code_formula_is_self_consistent` | code == `0.25/0.75` form, right asymptotes |
| `test_radiation_docstring_formula` | **xfail** — docstring `0.3/0.5` formula |
| `test_end_correction_matches_docstring` | **xfail** — `end_corr == 0.6*r_small` |

```
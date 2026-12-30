# Branch 3 research: exterior acoustics (ground reflection, directivity) + intake tract

Design reference for `exhaustsim`. Everything is written so it can be pasted into Python.
`[n]` markers resolve to the **Sources** list at the end. **†** = derived here by running the
formula (script kept in `~/.hermes/cache/scratch/{dir_ls,asph2,qcheck,throttle}.py`); **⚠** =
estimate or out-of-validity extrapolation, re-check before trusting numerically.

Conventions used throughout (match the code): time dependence `e^{+iωt}`, outgoing wave
`e^{-ikr}`, `Z = p/v` with `Im Z > 0` for a mass-like (inertive) termination. This is *not* the
convention in which the standard outdoor-propagation papers [1][2] are printed, see §1.4.

---

## 0. What the code does today (and the gaps)

| item | where | current behaviour |
|---|---|---|
| mic geometry | `geometry.build_network`, preset `sim.mic.{dist,offset,height}` | `data/e46m3_stock.json` has 1.0 m behind, 0.9 m lateral, h = 0.35 m; tail `z_tip = 0.35` m |
| two tailpipes | `tails` list built in `build_network` | 2 real entries (`side = ±1`, `y = ±0.9`) + 2 "ghost" mirror entries with `rad=False` that re-use the same node pressure but the opposite-side geometry |
| mouth termination | `network.compute_response` | `Yrad = S/(ρc) / (R + iX)` from `physics.radiation_impedance_norm`; far field `H *= 1j·ω·ρ/(4π)·Yrad·e^{-ikr}/r`, so `r` is the only geometric term |
| broadband | `noise.py` | "half-space radiation" already folded into the calibration constant at `r = dist` |

There is **no** microphone height above ground, **no** reflection, and **no** directivity factor.
With the default preset (`dx = 1.0`, `dy = 0.9`, `h_tip = h_mic = 0.35`) the mirror path is only
0.17 m longer than the direct path, so the missing ground term is worth up to ±6 dB and puts the
first comb null at ≈1.00 kHz — it is not a subtle correction.

---

## 1. Half-space image source over a locally reacting ground

### 1.1 Geometry

Source at `(0, y_s, h_s)`, receiver at `(d, y_m, h_m)`, mirror source at `(0, y_s, -h_s)`:

```
R1 = sqrt(d² + (y_s-y_m)² + (h_s-h_m)²)        direct
R2 = sqrt(d² + (y_s-y_m)² + (h_s+h_m)²)        image
cosθ_g = (h_s+h_m)/R2                          incidence angle from the ground normal (θ_g from grazing: sin)
ΔR = R2 - R1 ,  f_null1 = c/(2ΔR)              first comb null of an ideal (-1) reflector
f_+6   = c/(4ΔR)                               below this kΔR < π/2  ->  coherent +6 dB
```
Radiation direction (for the directivity term, §3) is measured from the tailpipe axis, which
points along −x: `cosθ_dir1 = d/R1`, and for the reflected path `cosθ_dir2 = d/R2` (the mirror
receiver sits at `z = −h_m`, so `R2` is its distance).

### 1.2 Coherent sum

```
p(r) = e^{-ikR1}/(4π R1) + Q · e^{-ikR2}/(4π R2)            (monopole of unit volume velocity)
level re free field:  ΔL = 20·log10 | 1 + Q·(R1/R2)·e^{-ikΔR} |   [dB]        (Salomons Eq. 3.4 [2])
```
The two paths are **coherent** for a tonal/harmonic source — and our source is harmonic (order
lines), so this is the correct model for every `report.harmonics` / sweep frame. Consequence:
the nulls are bounded by the amplitude mismatch, `|1 − R1/R2|` → for the default preset
`20log10(1−1.345/1.517) = −19.0 dB`†, i.e. "−19 dB notches", not −∞.

**When the incoherent / pressure-doubling approximations apply.** The incoherent (power) sum
`|p|² ∝ 1/R1² + |Q|²/R2²` is only valid when the two contributions are uncorrelated:
broadband noise averaged over a band wider than the comb period `c/(2ΔR)` (≈1 kHz here), a swept
or multi-cylinder source with random relative phases, or a spatially extended source/mic.
It gives +3 dB (power doubling) rather than +6 dB between nulls and no nulls at all.
Pressure doubling (`Q = +1`, i.e. `p = 2×free field`, +6 dB) is the `kΔR ≪ 1` limit — valid for
`f ≪ c/(4ΔR)` (≈500 Hz here) or when both heights satisfy `kh ≪ 1`; it is what the standard
"half-space" radiation assumption means, and it is *not* valid at 1–4 kHz in a 1 m measurement.
`Q = 1` is also exact for a rigid ground at any frequency (`Z → ∞`).

### 1.3 Spherical-wave reflection coefficient (finite impedance)

Plane-wave Fresnel coefficient (needed as the starting point):
```
R_p = (Z_g·cosθ_g − 1)/(Z_g·cosθ_g + 1)          Z_g = normalised ground impedance  Z_s/(ρc)
```
Curvature of the wavefront gives the *spherical-wave* coefficient — Chien & Soroka [3] form,
written by Nijs & Lee [4] and Salomons [2]; by Attenborough Eq. 2.40a/c [1]:
```
Q  = R_p + (1 − R_p)·F(w)
F(w) = 1 + i·√π·w·e^{-w²}·erfc(−i w)  ≡ 1 + i√π w·wofz(w)         (scipy.special.wofz)
w  = sqrt(i·k·R2/2)·(cosθ_g + 1/Z_g)
```
`F` is the boundary-loss / ground-wave term: it keeps the field finite at grazing incidence
(`R_p → −1` at grazing, where the plane-wave model would predict silence). At `R2 = 1.5 m` and
`f = 1 kHz` `|w| ~ 1`, so `F` is *not* negligible at 1 m measurement distances. At normal
incidence (`cosθ_g → 1`) `w` is large, `F → 1`, `Q → R_p`.

### 1.4 Sign convention — read this before coding

[1][2] are written in `e^{-iωt}` with `Im Z_g > 0` for a passive (absorbing) ground; the
Delany-Bazley / Miki output (§2) is in `e^{+iωt}` with `Im Z_g < 0`. So:
```
Zs_sal = conj(Z_miki)                 # flip the reactance sign
Q_sal  = R_p + (1-R_p)*F(w)           # exactly as printed in [1][2]
Q_ours = conj(Q_sal)                  # flip back for the code's e^{+iωt} field
```
Equivalently `Q_ours(f) = conj(Q_sal(f))` and the field is `e^{-ikR1}/R1 + Q_ours e^{-ikR2}/R2`.
Sanity anchors (verified numerically, `qcheck.py`†): `Z_g → ∞` gives `|Q| = 1.000` and the rigid
comb; `Im(Z_g) > 0` in our convention would be *active* and must be rejected.

### 1.5 Numbers for the default preset (h_s = h_m = 0.35, d = 1.0, dy = 0.9)

```
R1 = 1.345 m   R2 = 1.517 m   ΔR = 0.1712 m   cosθ_g = 0.462   θ_dir = 42.0° off axis
f_null1 = 1.002 kHz   next nulls 3.00, 5.01 kHz ;  +6 dB plateau below ≈0.50 kHz
```
| f (Hz) | rigid (ΔL dB) | dense asphalt σ=2e7 (ΔL dB, \|Q\|) | porous σ=3e4 (\|Q\|) | porous σ=1e5 (\|Q\|) |
|---|---|---|---|---|
| 125 | +5.35 | +5.33 (1.00) | 0.85 | 0.93 |
| 500 | +2.52 | +2.31 (0.99) | 0.44 | 0.65 |
| 850 | −6.89 | −7.75 (0.98) | 0.34 | 0.50 |
| 1002 | −18.93 | −16.55 (0.97) | 0.32 | 0.46 |
| 2000 | +5.52 | +5.31 (0.95) | 0.29 | 0.34 |
| 3003 | −18.87 | −13.81 (0.94) | 0.29 | 0.30 |
| 6000 | +5.52 | +5.05 (0.90) | 0.30 | 0.28 |

† computed with the code in §1.6 using Miki (extrapolated for the dense case, see §2.2). With a
porous surface the reflection fades (`|Q| ≈ 0.3`, α ≈ 0.9) and the combs wash out. With dense
asphalt the nulls stay but are 2–5 dB shallower than the rigid case (−16.6 vs −18.9 dB at 1 kHz,
−13.8 vs −18.9 at 3 kHz); at 850 Hz the dense case is 0.9 dB *deeper* purely because arg(Q)
shifts the null a few Hz sideways.

### 1.6 Reference implementation

```python
def ground_Q(f, sigma, R2, cos_theta, thickness=0.0):
    """Complex image coefficient in the code's e^{+iwt} convention. thickness=0 -> semi-infinite."""
    Z = porous_Z(f, sigma, thickness)          # e^{+iwt}, Im<0  (§2)
    Zs = np.conj(Z); k = 2*np.pi*f/c0
    Rp = (Zs*cos_theta - 1)/(Zs*cos_theta + 1)
    w  = np.sqrt(1j*k*R2/2)*(cos_theta + 1/Zs)
    F  = 1 + 1j*np.sqrt(np.pi)*w*wofz(w)
    return np.conj(Rp + (1-Rp)*F)

def tail_geometry_map(f, d, dy, h_s, h_m):
    R1 = np.sqrt(d*d + dy*dy + (h_s-h_m)**2)
    R2 = np.sqrt(d*d + dy*dy + (h_s+h_m)**2)
    return R1, R2, (h_s+h_m)/R2, d/R1, d/R2
```

---

## 2. Ground impedance and absorption of asphalt

### 2.1 Delany-Bazley and Miki

With `X = 10³·f/σ` (f in Hz, σ in Pa·s/m²) and `e^{+iωt}` [5][6][7]:
```
Delany-Bazley (1970):  Zc/(ρc) = 1 + 9.08 X^{-0.75} − i·11.9 X^{-0.73}
                       kc/(ω/c) = 1 + 10.8 X^{-0.70} − i·10.3 X^{-0.59}
Miki (1990):           Zc/(ρc) = 1 + 5.50 X^{-0.632} − i·8.43 X^{-0.632}
                       kc/(ω/c) = 1 + 7.81 X^{-0.618} − i·11.41 X^{-0.618}
```
Miki's revision exists because the real part of the DB surface impedance goes negative at low
frequency (non-physical) [6]. Use Miki; it is the same cost. Mathematically identical forms with
`X' = ρf/σ` (so `X = X'·10³/ρ`) circulate, e.g. `1 + 0.0699 X'^{-0.632} − i·0.1071 X'^{-0.632}` —
**pick one and stay with it**, the σ→α map shifts ~20 % if you mix them. **Validity** (Delany &
Bazley's own bound, restated by Miki and by Matelys [7]): `0.01 < 10³f/σ < 1`. At 1 kHz that is
σ ∈ [10⁶, 10⁸] Pa·s/m². Note which side that puts things on:
* dense asphalt (σ ≈ 2·10⁷) — **inside** the fitted band ✔
* porous asphalt (σ ≈ 3·10⁴–10⁵) — **outside** (X = 10–33), an extrapolation ⚠ that
  nevertheless reproduces the measured absorption (§2.3); Miki notes his form stays well behaved
  below `X = 0.01`, but with X<1 the reactance can still be off.
* if you ever feed σ < 10⁴, clamp and warn.

Semi-infinite surface impedance `Z = Zc`; layer of thickness `t` on a rigid backing:
```
Z_s = −i·Zc·cot(kc_layer·t) ,  kc_layer = (ω/c)·(kc/(ω/c))        e^{+iωt}
α_normal = 1 − |(Z_s − ρc)/(Z_s + ρc)|²
```
(the `−i cot` form is the one used in Matelys' own script [7]).

### 2.2 Flow-resistivity numbers

| surface | σ [Pa·s/m²] | source |
|---|---|---|
| very hard (dense concrete / dense asphalt, "very hard road surface") | 2·10⁸ | Nord2000 Table 7 ("200 000 kPas/m²") [8] |
| normal dense road | 2·10⁷ | Nord2000 Table 7 ("20 000") [8] |
| ISO 10844 test-track surface | 2·10⁶ | Nord2000 Table 7 ("ISO surface 2 000") [8] |
| porous asphalt (SMA-porous/low-noise) | 3·10⁴ – 1·10⁵ | ⚠ generic literature range; my own choice of the two σ values in the tables below |
| porous road | Hamet model (two-layer), not a single σ | Nord2000 Table 7 [8] |

ISO 10844:2014 does **not** state a flow resistivity in the 2014 edition; it constrains the
surface by absorption: drive lane must be dense asphalt concrete with **α ≤ 8 % in every
1/3-octave band 315–1600 Hz**, propagation area **average α ≤ 10 %** over the same bands;
wearing course ≥ 30 mm, MPD 0.5 ± 0.2 mm, 8 mm chipping [9]. CNOSSOS-EU does not publish an
impedance either — it uses per-category emission correction coefficients w.r.t. a reference
road [10], so it is not usable here.

### 2.3 Derived normal-incidence absorption tables †

Miki, semi-infinite, `α_normal`:

| σ [Pa·s/m²] | 125 | 250 | 500 | 1k | 2k | 4k |
|---|---|---|---|---|---|---|
| 3·10⁴ (porous) | 0.44 | 0.58 | 0.73 | 0.84 | 0.92 | 0.96 |
| 1·10⁵ (porous, tighter) | 0.23 | 0.34 | 0.47 | 0.62 | 0.76 | 0.87 |
| 2·10⁶ (ISO 10844 surface) | 0.04 | 0.06 | 0.09 | 0.14 | 0.20 | 0.30 |
| 2·10⁷ (dense road) | 0.009 | 0.014 | 0.021 | 0.032 | 0.050 | 0.077 |
| 2·10⁸ (very hard) | <0.01 | <0.01 | <0.01 | 0.012 | 0.02 | 0.03 |

Miki, 50 mm layer on rigid backing (the realistic porous-asphalt stack), σ = 3·10⁴:
`α = 0.11 / 0.31 / 0.67 / 0.90 / 0.91 / 0.97` at 125…4k; σ = 1·10⁵:
`0.18 / 0.34 / 0.49 / 0.62 / 0.76 / 0.87`. Measured porous-asphalt layers of 25–50 mm give a first
absorption maximum of 0.8–1.0 between 500 Hz and 1 kHz — up to "almost 100 % at 800 Hz in a narrow
band" [11] — so the extrapolated Miki numbers land in the right place; that agreement is the
justification for using them ⚠.

**Fallback if you want to avoid any porous model:** dense asphalt is effectively rigid.
`|Q| = 1` at all frequencies, or a hand table `α = [0.02, 0.02, 0.03, 0.04, 0.05, 0.08]` over the
same bands, `|Q| = sqrt(1-α)` with `arg Q = π + small` (phase from a 2-parameter fit is not worth
it). That is consistent with the ISO 8 % limit and with the σ = 2·10⁷ row above.

---

## 3. Directivity of the tailpipe mouth

### 3.1 Two reference radiators

*Flanged piston* (half-space; infinite baffle) [12]:
```
D(θ) = |2 J1(ka sinθ)/(ka sinθ)|      D(0)=1
G(0) = (ka)²/2      (on-axis power gain re monopole of the same U)   → DI = 3 dB as ka→0
Z/ρc = 1 − J1(2ka)/(ka) + i·K1(2ka)/ka
```
*Unflanged pipe* (Levine & Schwinger 1948 [13]; high-precision re-evaluation in [14]):
```
|R| = e^{-(ka)²/2}·[1 + (ka)⁴/6·( ln(1/(γ ka)) + 19/12 )] ,  γ = 1.781     ka ≲ 1   (err +1.9 %)
|R| = √(πka)·e^{-ka}·[1 + 3/(32(ka)²)]                                    ka ≳ 1   (err +2.6 %)
ℓ/a = 0.6127  (static end correction; [14] confirms 0.612701, not the 0.6133 printed in [13])
Z/ρc = (1+R)/(1−R),  R = −|R|·e^{2ikℓ}
valid for plane waves only: 0 < ka < j_1,1 = 3.8317  (cut-off; above it the 1-D model is invalid)
G_p(0) = √( ka²/(1−|R|²) )   on-axis pressure gain re low-ka monopole of the same U
```
Directivity index table from [14] (their Fig. 4c, exact LS):

| ka | pipe | baffled piston | spherical cap θ0=π/8 |
|---|---|---|---|
| 0 | 0 | 3.0 | 0 |
| 1 | 2.9 | 3.7 | 3.7 |
| 2 | 6.7 | 5.9 | 6.4 |
| 3 | 9.8 | 9.2 | 9.4 |

(my own evaluation of the LS integral gives 1.12 / 3.09 / 6.58 / 9.65 dB at ka = 0.5 / 1 / 2 / 3
and 11.69 dB at ka = 3.83†, i.e. within 0.2 dB of the published table — the small offsets are the
|R| fit, not the integral).

### 3.2 Cheap closed form that is good enough

Corrected LS Eq. (VII.5) — the printed bracket `(1−cos²θ)|R|²` is a misprint, it must be
`(1−cosθ)²|R|²`, "only then does the normalisation ∫G sinθ dθ = 2 hold" [14]; with that fix the
pattern is within 0.7 dB (ka ≤ 1) and 1.6 dB (ka ≤ 3) of exact at **all** angles:

```
D(θ,ka)² = [ (1+cosθ)² + 2·sin²θ·|R|·cos(2kℓ) + (1−cosθ)²·|R|² ] / 4        (D(0)=1, D(π)=|R|)
kℓ = 0.6127·ka
```
The exact LS integral (if wanted; needs `iv`/`kv` from scipy and a quadrature):
```
G(θ) = 2√(2ka/π)·J1(ka sinθ)/(sinθ·√(1+cosθ)) · R/(1−R²) · e^{ka cosθ − T(θ)}
T(θ) = (1/π)∫₀^∞ arctan( kv₁(x)/(π·iv₁(x)) )· x/( √(x²+ka²)·(√(x²+ka²)+ka cosθ) ) dx
```
Confirmed against the exact integral† (normalised pressure amplitude D = √(G/G(0))):

| ka | 0° | 45° | 90° | 135° | 180° |
|---|---|---|---|---|---|
| 0.5 | 1.00 | 0.95 | 0.86 | 0.85 | 0.90 |
| 1 | 1.00 | 0.88 | 0.67 | 0.60 | 0.71 |
| 2 | 1.00 | 0.68 | 0.33 | 0.25 | 0.35 |
| 3 | 1.00 | 0.49 | 0.13 | 0.09 | 0.15 |
| 5 | 1.00 | 0.13 | 0.04 | 0.01 | 0.03 |

Notes for implementers: (i) the unflanged pattern has **no nulls** for `ka < 3.83` (J₁ > 0) and a
weak back lobe `D(π) = |R|` — the flanged piston, by contrast, is omni-ish at the rear
(`D(180°) = 1`), which would over-predict the rear by 10–20 dB at ka ≥ 2; (ii) the flanged formula
is a 3-line cheap alternative and is what the code's `radiation_flanged_norm` already alludes to;
(iii) **our mic sits 42° off axis by default** (`d = 1.0`, `dy = 0.9`), so the directivity is a
real 3–8 dB effect there, not a formality; (iv) the reflected path has its own emission angle
(§1.1) and must use its own `D`.

### 3.3 ka → frequency for real tailpipes (c = 343 m/s)

| tip Ø | ka = 1 | ka = 3 | ka = 5 | cut-off ka = 3.8317 |
|---|---|---|---|---|
| 50 mm | 2.18 kHz | 6.55 kHz | 10.9 kHz | 8.37 kHz |
| 60 mm | 1.82 | 5.46 | 9.10 | 6.97 |
| 70 mm | 1.56 | 4.68 | 7.80 | 5.98 |
| 80 mm | 1.37 | 4.09 | 6.82 | 5.23 |

So the plane-wave model is good over most of the audible band for a 60 mm tailpipe, and above
~5 kHz for an 80 mm one **the radiation model and the 1-D duct model both fail** (first
transverse mode); cap or flag `f > 3.83c/(2πa)` in the report.

---

## 4. Intake tract

### 4.1 Airbox Helmholtz resonance

Lumped compliance `C = V/(ρc²)` with a neck of area `S`, length `L` and end corrections
`0.85a` (flanged/baffled end) or `0.61a` (free end) [15]:
```
f_H = (c/2π)·√( S / (V·L_eff) ) ,   L_eff = L + 1.7a  (both ends flanged) or  L + 0.85a + 0.61a (one of each)
admittance of the airbox node:  Y_box = i·ω·V/(ρc²)          (shunt at the airbox node)
```
† With a 0.30 m long, 70 mm Ø snorkel: f_H = 56.5 Hz for V = 10 L, 51.6 Hz for 12 L, 72.9 Hz for
6 L. The Helmholtz mode of the box is a **sub-audio / first-order** feature; do not expect it to
explain 100 Hz boom (that comes from the runners, below).

### 4.2 Runners / ducts

Open-open quarter-wave and half-wave (hard termination at the valve when closed, so the runner
length sets the "ram" peaks):
```
f_λ/4 = c/(4 L_eff) ,  f_λ/2 = c/(2 L_eff) ,  f_3λ/4 = 3c/(4 L_eff)      L_eff = L + end corrections
```
† L = 0.25 m → 343 / 686 / 1029 Hz; S54 peak torque sits near 4900 rpm (≈163 Hz for a 6-cyl
4-stroke: 4900/60·3 = 245 Hz 3rd order, 122 Hz 6th) so a ~0.25–0.35 m runner is the right order.
Rather than model this analytically, the existing network already does it correctly if the runner
is an `Edge` — that is the recommended route (see §5).

### 4.3 Throttle plate as a variable restriction

Geometric open area of a butterfly valve with shaft dia `d` in a bore `D` (`a = d/D`,
`φ0` = closed angle, `φ` = angle from closed) [16][17]⚠ (both quote the same geometry; also
Heywood's standard appendix derivation):
```
A(φ)/A_bore = 1 − cosφ/cosφ0 + (2/π)·[ a·arcsin(a·cosφ0/cosφ) − a·√(1−a²) + arcsin(a) ]
```
† For a = 8/50 = 0.16, φ0 = 5°: A/A_bore = 0.030 @10°, 0.049 @15°, 0.076 @20°, 0.151 @30°,
0.315 @45°, 0.533 @60°. **Clamp the arcsin argument to ±1** (it exceeds 1 near 90° and returns NaN).
Mass flow (orifice equation, compressible; isentropic Cd):
```
ṁ = Cd·A·p0/√(R T0) · √( 2γ/(γ−1) · [ (p/p0)^{2/γ} − (p/p0)^{(γ+1)/γ} ] )    (choked if p/p0 < 0.528)
```
`Cd ≈ 0.64` is the default used here ⚠ — a typical bench value for a production throttle body
(0.6–0.7 at WOT, falling to 0.4–0.5 at small openings); `Cd` is a function of both `φ` and the
pressure ratio and the Brunel thesis fits it to engine data [18]. No single authoritative table
was found, and §4.3's part-load conclusion does not depend on the value.
S54 check†: 3.246 L, VE ≈ 1.0 → ṁ = 0.032 kg/s @1000 rpm WOT, 0.096 @3000, 0.192 @6000,
0.252 @7900; mean velocity in the six 50 mm ITB bores at 6000 rpm WOT ≈ 14 m/s (so the throttle
is barely a restriction at WOT, and the throttle flow is nowhere near choked).

As a network element the throttle is *already* expressible: a zero-length `Edge` with `R_ac`,
since the code's `R_ac = K·ṁ/S²` maps exactly onto a loss coefficient `ζ`:
```
Δp = ζ·½ρu²  →  R_ac = ζ·ṁ/S_bore² ,   ζ(φ) = (A_bore/(Cd·A(φ)))² − 1
```
† At 3000 rpm / 25 % load (ṁ = 0.024 kg/s) that gives `R_ac` = 7.3·10⁴ (φ=20°), 1.8·10⁴ (30°),
4.1·10³ (45°) Pa·s/m³ against a bore characteristic impedance of `ρc/S = 2.1·10⁵`, so at part
load the throttle is a strong resistance and attenuates the intake path through the *network*,
with no extra fudge factor.

### 4.4 Where the intake noise comes from (scaling)

* Model: unsteady flow through a sharp-edged aperture = Howe's vortex-sound problem [19]. The
  key number is the **Rayleigh conductivity** of a thin circular aperture, `K_R = 2a`
  (equivalently an inertial effective length `L_eff = S/K_R = πa/2`, i.e. `πa/4` end correction
  per face, for a zero-thickness orifice) [20][21];
  with a mean flow the aperture becomes an *active* element and the acoustic power is
  proportional to `ρ₀·U³·K_R·(...)`. That fixes the functional form, not the constant.
* Empirical law: aeroacoustic power at an orifice follows `Π ∝ U^n` with `n` between **4 and 6**
  depending on geometry and how the flow separates [22] (n = 5 is the standard "orifice/valve
  noise" dipole-type value; Lighthill's U⁸ only applies to free turbulence). For a *flow
  through a restriction* the more useful practical form is `Π ∝ (Δp)^{5/2}·A` (since U ∝ √Δp),
  so SPL = 10·log10(Δp^{2.5} A) + const.
* Measured anchor points (these are the numbers to calibrate against) [23]:
  - intake-orifice acceptance target: **90 dBA overall at 100 mm, 90° off-axis, 1000 rpm WOT**,
    rising **5 dBA per 1000 rpm** to a **max 115 dBA at 6000 rpm**; firing-order component
    105 dB(lin) at low drive-away, 100 dB at moderate, 105 dB at high; other orders 95/90/95.
    (Note 115−90 = 25 dB over a 6× rpm rise ⇒ implied exponent ≈ 3.2 effective, less than 4–6:
    the target includes A-weighting and the spectrum moving up with rpm, so do not read it as U^n.)
  - pass-by target table (7.5 m, acceleration, dBA) for a passenger car: **intake 63** vs
    **exhaust 69** vs engine 69 vs tyres 68 → the intake is ≈ **6 dB below the exhaust** at WOT
    (light truck 63/70/72, heavy truck 65/70/77: intake 5–12 dB below exhaust) [23].

### 4.5 S54 dimensions (mostly ⚠)

| item | value | status |
|---|---|---|
| cylinders / bore / stroke / displacement | 6 / 87.0 / 91.0 mm / 3246 cm³ | spec (see `research/s54b32_engine.md`) |
| throttles | 6 individual throttle bodies, one per cylinder | spec (`research/s54b32_engine.md`) |
| intake valve Ø | 35.0 mm, 12 mm lift | spec |
| trumpet Ø (stock) | 50 mm | aftermarket measurement [24] |
| trumpet Ø (CSL/Karbonius) | 51.5 mm, sixth runner redesigned | aftermarket measurement [24] |
| airbox volume | 6–12 L (stock at the low end, CSL/carbon at the high end) | ⚠ **estimate** — no published figure found; "larger volume lowers the Helmholtz resonance" is the only qualitative claim available |
| runner length (throttle → valve) | 0.25–0.35 m | ⚠ estimate |
| snorkel | 0.07 m Ø, 0.3 m rough | ⚠ estimate |
| throttle bore | 50 mm, shaft 8 mm | ⚠ estimate (matches the trumpet Ø) |

---

## 5. Model plan for exhaustsim

### 5.1 New/extended preset knobs

```json
"sim": {
  "mic":  {"dist": 1.0, "offset": 0.9, "height": 0.35},          // height already used; add "z_tip" per tail
  "ground": {
    "on": true, "model": "miki",                // "rigid" | "miki" | "delany" | "table"
    "sigma": 20000000.0,                        // dense asphalt (Nord2000 "normal road")
    "thickness": 0.0,                           // 0 = semi-infinite; 0.05 = porous layer
    "coherent": true                            // false -> power sum (broadband/noise path only)
  },
  "directivity": {"on": true, "kind": "unflanged"},   // "none" | "piston" | "unflanged"
  "intake": {
    "on": false, "cylinders": 6, "firing_orders": [3, 6],
    "airbox_volume_l": 10.0, "snorkel_diam": 0.07, "snorkel_len": 0.30,
    "runner_diam": 0.050, "runner_len": 0.30, "trumpet_diam": 0.050,
    "throttle_bore": 0.050, "throttle_shaft": 0.008, "throttle_closed_deg": 5.0,
    "throttle_deg": 90.0, "cd": 0.64,
    "gain_db": -6.0,                            // intake-vs-exhaust offset at WOT, to be calibrated
    "ground_on": true, "mic_side": -1           // intake mouth at the opposite end of the car
  }
}
```
Defaults chosen so that turning everything on with `e46m3_stock` reproduces §1.5: first comb null
at 1.0 kHz, |Q| = 0.97 at 1 kHz. Everything except `mic` is off by default so existing
`out/manifest.json` results do not shift.

### 5.2 Functions

| function | module | signature / purpose |
|---|---|---|
| `porous_Z(f, sigma, thickness=0.0, model="miki")` | `physics.py` (or new `exterior.py`) | normalised `Z_s/(ρc)` in `e^{+iωt}`; `Zc` if `thickness==0` else `−i·Zc·cot(kc·t)` |
| `ground_Q(f, sigma, R2, cos_theta, thickness=0.0)` | `exterior.py` | §1.6; returns complex `Q` in `e^{+iωt}` |
| `pipe_directivity(theta, ka, kind="unflanged")` | `exterior.py` | normalised amplitude `D`, `D(0)=1`; LS VII.5 corrected + `|R|` fits, `piston` = `2J1(x)/x`, `none` = 1 |
| `pipe_gain0(ka, kind)` | `exterior.py` | `sqrt(ka²/(1−|R|²))` (unflanged) or `sqrt(ka²/2)` (piston) |
| `exterior_factor(f, geom, sim)` | `exterior.py` | returns `D1·e^{-ikR1}/R1 + Q·D2·e^{-ikR2}/R2`; replaces `exp(-1j k r)/r` |
| `build_intake(...)` | `geometry.py` | adds the intake sub-network to the same `nodes/edges` lists |
| `throttle_R_ac(phi, mdot, bore, shaft, phi0, cd)` | `exterior.py` | §4.3, returns `ζ·ṁ/S²` |

### 5.3 Hooks (minimal diff, no change to the solve)

1. **`geometry.build_network`**: add `"z": z_tip` to each `tails` entry (it already carries
   `node, diam, side, rad, y`), and store `mic["height"]` + the `ground`/`directivity` blocks in
   the returned object so `compute_response` can see them.
2. **`network.compute_response`**: the tail far-field term is currently
   `tail_fac = 1j·ω·ρ/(4π)·Yrad·e^{-ikr}/r`. Replace `e^{-ikr}/r` with
   `exterior_factor(...)` per tail entry (each entry keeps its own `r`, `y`, `side`, so the
   ghost/mirror tails stay correct and the two image sources never double count). The `Yrad`
   mouth coupling is unchanged: the reflection acts *after* the mouth, as it must.
3. **Audio/sweep**: unchanged, because the factor is a complex scalar per frequency per tail —
   it composes with `sweep` frames exactly like `tail_fac` does (do it inside the same loop).
4. **`noise.py` broadband**: if `ground.coherent` is false use the power sum
   `1/R1² + |Q|²/R2²`; else the broadband path can keep the existing half-space constant (it is
   already averaged over the combs).
5. **`report.py`**: add a `comb_null_report` that prints `R1, R2, ΔR, f_null1, f_+6` and warns
   when `f > 3.83c/(2πa)` (plane-wave limit) — this is the acceptance test for "notches match
   tip height".

### 5.4 Intake as a second network in the same solve

Topology (all standard nodes/edges, no new element type except the shunt compliance):

```
atmosphere ──[snorkel Edge, length 0.30, Ø70]── (airbox node)
      (radiating mouth: reuse tail machinery with its own diam/directivity/ground, H taken with
       the intake sign and its own mic side)
(airbox node) ── C = V/(ρc²)  shunt at the node  ──   (Helmholtz compliance, §4.1)
(airbox node) ──[runner Edge, Ø50, L 0.30]── (plenum/throttle node) ──[throttle: zero-length
                 Edge with R_ac(φ) from §4.3]── [trumpet Edge Ø50, L 0.06] ── (valve node, source)
```
* **Source**: reuse the existing `source.py` excitation at the valve node (or at each of 6 ports
  with the firing phases), amplitude scaled so that the mouth SPL at the mic equals the exhaust
  SPL when `gain_db = −6` (target ratio from [23]) at WOT. Keep the same `harmonics()` frequency
  grid so the two spectra sum at the mic.
* **Throttle dependence** then comes out of the network for free (§4.3 numbers: `R_ac` rises
  ~20× from 45° to 20°), plus an optional source-side scaling `∝ (ṁ/ṁ_WOT)²` so the roar *also*
  drops with load rather than only being filtered. Recommended: both, with the source scaling as
  the primary knob and the throttle resistance as the physical mechanism.
* **Summation at the mic**: add the two complex pressures (intake mouth + tailpipe) before
  `abs()`. Do *not* add powers: at orders that coincide (~100–250 Hz) the two are coherent and
  the phase matters (the intake tract is a quarter-wave away from the exhaust one).
* **Acceptance test**: comb nulls at `f_null1` for at least two `mic.height` values (0.25/0.50 m
  → 1.38/0.72 kHz†), and intake `A`-weighted level dropping ≥ 5 dB when `throttle_deg` goes
  90° → 20° at fixed rpm.

### 5.5 Defaults I would ship

| knob | default | basis |
|---|---|---|
| `ground.on` | true | — |
| `ground.model` | `miki` | [6][7], fits the ISO 8 % limit |
| `ground.sigma` | 2·10⁷ | Nord2000 "normal road" [8] |
| `ground.thickness` | 0.0 | dense road = semi-infinite |
| `directivity.kind` | `unflanged` | [13][14], error ≤1.6 dB |
| `mic.height` | 0.35 | preset (must stay, it is the *measured* value) |
| `intake.airbox_volume_l` | 10.0 ⚠ | estimate |
| `intake.runner_len` | 0.30 ⚠ | estimate |
| `intake.cd` | 0.64 | [18] |
| `intake.gain_db` | −6.0 | intake 63 vs exhaust 69 dBA at 7.5 m [23] |

---

## 6. Sources

1. Attenborough, K. & Van Renterghem, T. (2021) *Predicting Outdoor Sound*, 2nd ed., CRC Press — Eq. 2.40a/c (spherical-wave reflection, boundary-loss factor). https://doi.org/10.1201/9780429470806
2. Salomons, E. M. (2001) *Computational Atmospheric Acoustics*, Kluwer — Eq. 3.2, 3.4, D.57–D.60. (formula reproduced verbatim at https://tangled.org/jmrp.eu/phonometry/tree/main/docs/environment/propagation/ground-barriers.md)
3. Chien, C. F. & Soroka, W. W. (1980) "A note on the calculation of sound propagation along an impedance plane", *J. Sound Vib.* 69(2), 340–343 (and 1975, *JSV* 43, 9–20).
4. Nijs, L. & Lee, J. J. (1989) "A theoretical study of the effect of a finite impedance ground on the sound field of a point source", *Acustica* — the spherical-wave `Q`, `F(w)` form used here; it is restated in [1] (Eq. 2.40a/c) and [2] (Eq. D.58). No open-access copy located, so the equations were taken from [1][2] and from the implementation note at https://tangled.org/jmrp.eu/phonometry/blob/main/docs/environment/propagation/ground-barriers.md (which states the same three equations and the convention warning). ⚠ bibliographic details (volume/pages) not verified.
5. Delany, M. E. & Bazley, E. N. (1970) "Acoustical properties of fibrous absorbent materials", *Applied Acoustics* 3(2), 105–116. https://doi.org/10.1016/0003-682X(70)90031-9
6. Miki, Y. (1990) "Acoustical properties of porous materials — modifications of Delany-Bazley models", *J. Acoust. Soc. Jpn. (E)* 11(1), 19–24.
7. APMR / Matelys, "Delany-Bazley-Miki model" (coefficients + the rigid-backing script + the validity bound 0.01 < X < 1) — https://apmr.matelys.com/PropagationModels/MotionlessSkeleton/DelanyBazleyMikiModel.html
8. Nord2000 "Users' Guide Nord2000 Road", Table 7 (default road impedance / flow resistivity) — https://egra.cedex.es/EGRA-ingles/I-Documentacion/National_Methods/Users_Guide_Nord2000_Road.pdf
9. ISO 10844:2014, §4.2–4.3 (absorption ≤ 10 % / ≤ 8 %, dense asphalt concrete, 30 mm, MPD 0.5 ± 0.2 mm) — https://law.resource.org/pub/us/cfr/ibr/008/iso.10844.2014.pdf
10. CNOSSOS-EU road-surface handling (emission correction coefficients, no impedance): https://www.degruyterbrill.com/document/doi/10.1515/noise-2025-0017/html
11. Measured porous-asphalt absorption: "Acoustical characterisation and life-cycle of porous road surfaces", Acoustics 2008 — https://www2.conforg.fr/acoustics2008/cdrom/data/articles/001862.pdf ; and *Scientific Reports* 10 (2020) on a two-layer absorbing pavement ("almost 100 % of the incident sound energy is absorbed" at 800 Hz for conventional porous asphalt) — https://pmc.ncbi.nlm.nih.gov/articles/PMC7085059/
12. Morse, P. M. & Ingard, K. U. (1968) *Theoretical Acoustics*, §7.3 (baffled piston directivity, `Z/ρc = 1 − J1(2ka)/ka + i K1(2ka)/ka`).
13. Levine, H. & Schwinger, J. (1948) "On the radiation of sound from an unflanged circular pipe", *Phys. Rev.* 73, 383–406. https://doi.org/10.1103/PhysRev.73.383
14. Aarts, R. M. et al. (2026) "Sound radiation from an unflanged circular pipe: full-range approximations, benchmarks and comparison with other radiators", arXiv:2612.01816 — https://arxiv.org/abs/2612.01816 (|R| fits, ℓ/a = 0.612701, DI table, the LS VII.5 misprint note, the "no nulls, weak back lobe" statement). Related: Silva, F. et al. "Approximation formulae for the acoustic radiation impedance of a cylindrical pipe", https://hal.science/hal-00226659
15. Kinsler, L. E. et al. *Fundamentals of Acoustics*, 4th ed., §10.8 (Helmholtz resonator, end correction per open end = 0.85a flanged / 0.61a unflanged). The same pair, with the "effective length = physical length + both end corrections" statement, is in the supplementary material of *Scientific Reports* 10 (2020) 67608 — https://pmc.ncbi.nlm.nih.gov/articles/instance/7330050/bin/41598_2020_67608_MOESM1_ESM.pdf
16. US 6,591,667 B1, eq. (13) (butterfly throttle open-area fraction, shaft parameter `a = d/D`) https://patents.google.com/patent/US6591667B1/en
17. "Analytical Study on the Valve/Throttle Plate Opening Area…", *MARS* 14(12) 2021 https://doi.org/10.7537/marsnys141221.04
18. Discharge coefficient of a throttle plate: `Cd` is a function of throttle angle and pressure ratio; the Brunel thesis "Studies on SI engine simulation and air/fuel ratio control systems design" (ch. throttle body) fits `Cd(φ)` to measured data — https://bura.brunel.ac.uk/bitstream/2438/8342/1/FulltextThesis.pdf . The value 0.64 used as the default is a typical bench value for a production throttle body ⚠ (no single authoritative table found; treat 0.6–0.7 at WOT and 0.4–0.5 at small openings as the band).
19. Howe, M. S. (1979) "On the theory of unsteady high Reynolds number flow through a circular aperture", *Proc. R. Soc. A* 366, 205–223. https://doi.org/10.1098/rspa.1979.0048
20. Rayleigh conductivity of a thin circular aperture in the no-flow limit `K_R = 2a`, i.e. an effective length `L_eff = S/K_R = πa/2` for a zero-thickness orifice, `πa/4` per face: DAGA 2018, "A simple model for estimation of sound absorption of perforated plates" (Howe's model, `le = l + 2δ₀`) — https://pub.dega-akustik.de/DAGA_2018/data/articles/000151.pdf
21. Howe, M. S. (1998) *Acoustics of Fluid-Structure Interactions*, CUP, ch. 5 (vortex sound at apertures/orifices, `K_R`, aperture with mean flow).
22. Velocity-power law for orifice / flow noise `Π ∝ U^n`, `n ≈ 4…6`: Southampton eprints P2673 https://eprints.soton.ac.uk/198723/1/P2673.pdf (§1.5); see also DTIC ADA-077211 ("Noise Radiation from Subsonic Airflow through Single and Multiholed Orifice Plates") for measured exponents.
23. Harrison, M. *Vehicle Refinement*, Elsevier/Butterworth (ISBN 978-0-7506-6129-4), sample chapter: Table 1.3 (intake 63 vs exhaust 69 dBA target at 7.5 m) and §1.6.2.2 (intake-orifice target 90 dBA @100 mm/1000 rpm WOT, +5 dBA/1000 rpm, max 115 dBA at 6000 rpm) https://booksite.elsevier.com/samplechapters/9780750661294/9780765058.PDF
24. Karbonius E46 M3 CSL carbon airbox (51.5 mm trumpets vs 50 mm stock, redesigned sixth runner) https://ind-distribution.com/products/karbonius-e46-m3-csl-s54-carbon-airbox
---

## 7. Open items / low-confidence claims

* **σ for porous asphalt** (3·10⁴–10⁵) is a generic range, not a measured CNOSSOS/ISO class value;
  a proper in-situ measurement (ISO 13472-2) or a Hamet two-layer fit would be needed for a
  defended number. Marked ⚠ in the tables.
* **Miki beyond its validity band** for porous material (X = 10–33) is an extrapolation; it
  agrees with the measured porous-asphalt curve at 1 kHz [11], but the low-frequency α (125–250 Hz)
  is the least trustworthy part.
* **No published S54 airbox volume or runner length** was found (only trumpet diameters); 6–12 L
  and 0.25–0.35 m are estimates.
* **Cd vs throttle angle**: 0.64 is a bench-typical value, not a sourced measurement for this
  throttle [18]⚠; the part-load fall-off (0.4–0.5) is experience, no citation. The intake
  part-load attenuation result therefore rests on the geometric `ζ` scaling, not on the exact Cd
  curve.
* **Intake-vs-exhaust ratio** is sourced only at the pass-by target level (−6 dB) [23]; the
  100 mm intake-orifice dBA targets are separate acceptance limits, not a ratio. If we need
  WOT-at-1 m number, calibrate `gain_db` against a measured car.

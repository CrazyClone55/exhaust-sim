# 1-D plane-wave exhaust acoustics — formula reference (TMM, mean flow, losses)

Compiled for `/root/projects/exhaust-sim`. Everything below is written so it can be
transcribed straight into Python. Inline `[n]` numbers resolve to the **Sources** list at the
end. Items marked **⚠** are uncertain / transcribed from a secondary copy and must be
re-checked against the primary text before they are trusted numerically.

---

## 0. Conventions, symbols, units

| symbol | meaning | unit |
|---|---|---|
| `p` | acoustic pressure (perturbation) | Pa |
| `u` | particle velocity | m/s |
| `v = S·u` | volume velocity (volume flow) | m³/s |
| `S` | cross-sectional area | m² |
| `a, r` | duct radius (`D = 2a`) | m |
| `c0` | speed of sound (local, hot gas) | m/s |
| `ρ0` | mean density | kg/m³ |
| `μ` | dynamic viscosity | Pa·s |
| `ν = μ/ρ0` | kinematic viscosity | m²/s |
| `γ` | ratio of specific heats (1.4 cold, ≈1.33 hot) | – |
| `Pr = μ cp/κ_th` | Prandtl number (0.71 air) | – |
| `ω = 2πf` | angular frequency | rad/s |
| `k0 = ω/c0` | lossless wavenumber | 1/m |
| `M = U/c0` | mean-flow Mach number | – |
| `Y = ρ0 c0/S` | characteristic impedance (p/v) | Pa·s/m³ |
| `Z = 1/Y` | characteristic admittance | m³/(Pa·s) |
| `ζ = Z_s/(ρ0 c0)` | specific (normalised) impedance | – |

**Time convention used throughout: `e^{+jωt}`**, so a downstream wave is
`p = p̂ e^{-jkx}` and `Im(k) < 0` for a decaying wave: `α [Np/m] = -Im(k)`,
`α [dB/m] = 8.686·α [Np/m]`. Sign of the reactance changes if you use `e^{-jωt}`
(one of the most common porting bugs: `+j X` ↔ `-j X`). State vector everywhere is

```
[p ; v] = [p ; S·u]      (v = volume velocity).  Bies/Kinsler use [p ; S·u]; Munjal [1] uses [p ; u]
                                                      (then Z = ρ0c0, and areas appear in the matrices).
```

Four-pole cascade: `T_tot = T1·T2·…·TN`, always ordered **upstream → downstream**.

---

## 1. Duct segment with mean flow and viscothermal losses

### 1.1 Wave equation and the two wavenumbers

1-D lossless convected wave equation (uniform `M`), `e^{+jωt}`:

```
jω p + U ∂p/∂x = -ρ0 c0² ∂u/∂x
jω u + U ∂u/∂x = -(1/ρ0) ∂p/∂x        [1]
```

Two solutions (acoustic wave numbers, **lossless**; replace `k0 → k` of §1.3 for
viscothermal):

```
k_+ = k/(1+M)        downstream  (k_+ > 0)
k_- = k/(1-M)        upstream    (k_- < 0, wave travels -x)
p(x) = A·e^{-j k_+ x} + B·e^{+j k_- x}
u(x) = (A·e^{-j k_+ x} - B·e^{+j k_- x}) / (ρ0 c0)      (p/u = ±ρ0 c0  — NO (1±M) factor)
```

⚠ Note: the classic `Z_± = ρ0c0(1±M)` factors appear **only** in Munjal's "aeroacoustic"
variables (§1.5), not in physical `p/u`. Mixing the two conventions is the usual source of
wrong TL.

### 1.2 Transfer matrix of a straight duct of length `L` with flow

Use `k_c = k/(1-M²)` (the "convected" wavenumber). Then the whole solution is the no-flow
solution at `k_c` multiplied by the phase factor `e^{-j M k_c L}` [1,2]:

```
T = e^{-j M k_c L} · [ cos(k_c L)      j·Y·sin(k_c L) ]      Y = ρ0 c0 / S
                     [ j·sin(k_c L)/Y  cos(k_c L)     ]
k_c = k/(1-M²),   k = complex viscothermal wavenumber (§1.3)
```

Derivation check: `k_+ = k_c(1-M)`, `k_- = -k_c(1+M)` ⇒
`p = e^{-jMk_c x}[A e^{-jk_c x} + B e^{jk_c x}]`, same `(p,u)` pair with `Z = ρ0 c0`.
The scalar `e^{-jMk_cL}` cancels exactly in TL (`|·|²`), but keep it: it is needed for
IL/LO and for any time-domain synthesis.

`M → 0` reproduces the classical matrix [21,22]:

```
T = [ cos(kL)    j Y sin(kL) ]
    [ j sin(kL)/Y  cos(kL)   ]
```

Alternative (Munjal aeroacoustic) form: same matrix **without** `e^{-jMk_cL}`, at the price
of using `[p_e ; v_e]` and `Y_e = Y(1±M)` — see §1.5.

### 1.3 Viscothermal losses — Kirchhoff / narrow-tube wavenumber

Shear number: `s_h = a·√(ω/ν)` (large ⇒ thin boundary layer). Kirchhoff's first-order
result (`s_h ≳ 10`, i.e. the whole plane-wave band of any exhaust pipe) [1,4,22]:

```
k = k0 · [ 1 + (1-j)/√2 · (1/s_h) · (1 + (γ-1)/√Pr ) ]          [e^{+jωt}]
  = k0 · [ 1 + (1-j)·√(ν/(2ω))·(1/a)·(1 + (γ-1)/√Pr ) ]

α = -Im(k) = k0/(√2·s_h) · (1 + (γ-1)/√Pr)                      [Np/m]
α_dB = 8.686 · α
```

Constants that matter: `1/√2 = 0.7071`, `(γ-1)/√Pr = 0.4/0.843 = 0.4747` (cold air),
`√Pr = 0.843`. Everything else is `ν(T)`, `c0(T)` (both need a hot-gas model).

Equivalent second-order form used in [4] (same to O(s_h⁻¹)):

```
k = k0 [ 1 + (1-j)/√2·(1/s_h)(1+(γ-1)/√Pr) - j(γ-1)/(2 s_h² Pr) ]   (last term = dispersion)
```

Validity / limits:
* `s_h ≳ 10` ⇒ error ~1 % on α. `s_h < 3` (very small pipe, very low `f`) ⇒ use the exact
  Zwikker–Kosten / Tijdeman solution instead of the series [1,22].
* The formula is **low-Mach**: the boundary-layer/flow interaction (Ronneberger–Ahrens
  minimum, shear-wave damping) is not included. Above M ≈ 0.1, add the turbulent damping
  correction (Howe's model, see [4]) or simply keep the Kirchhoff value — for exhaust
  tailpipes α is small (≈0.05–0.4 dB/m for a ≈ 25 mm pipe) compared with radiation and
  reactive effects.
* Sanity check (air 300 K, a = 25 mm, ν = 1.568e-5, s_h = a·√(ω/ν)):
  α = 0.073 dB/m @50 Hz, 0.104 dB/m @100 Hz, 0.232 dB/m @500 Hz, 0.328 dB/m @1 kHz.
  (the 1/√2 in α = k0/(√2·s_h)·(1+(γ-1)/√Pr) is easy to drop — that makes the result 41 % high)

Hot-gas property inputs (needed, not in the cited books' tables):

```
c0(T) ≈ 20.05·√T  [m/s, T in K]        ρ0 = P/(R·T), R = 287 J/(kg K)
μ(T)  ≈ 1.46e-6·T^1.5/(T+110.4)  [Pa·s, Sutherland]      ν = μ/ρ0
γ ≈ 1.40 - 0.0001·(T-300) (rough, lean).  Exhaust γ ≈ 1.33, Pr ≈ 0.72
```

### 1.4 Characteristic impedance with mean flow

Physical variables: `p/u = ±ρ0c0`, `p/v = ±ρ0c0/S` — independent of `M` (see §1.1).
Losses: `ρ0c0 → ρ0 ω / k` (complex); in practice use `Y = ρ0 c0/S` with real `ρ0c0` and put
the losses in `k` only (consistent with the Kirchhoff matrix above).

### 1.5 Munjal's aeroacoustic variables (needed for the flow-corrected junctions)

```
p_e = p + M·Y·v          "perturbation of total pressure"
v_e = v + M·p/Y          "perturbation of mass velocity"          [1,2]

[p_e ; v_e] = [[1, M·Y],[M/Y, 1]] · [p ; v]
[p ; v]     = 1/(1-M²) · [[1, -M·Y],[-M/Y, 1]] · [p_e ; v_e]
```

In these variables `p_e/v_e = ±Y(1±M)`, the duct matrix loses the `e^{-jMk_cL}` factor, and
the area-discontinuity matrices take the simple forms of §2.2. TL then reads [2,9]:

```
TL = 10·log10[ (S_in/S_out) · ((1+M_in)/(1+M_out))² · | (T_A+T_B+T_C+T_D)/2 |² ]
```
(valid when `T` is the 2×2 matrix acting on `[p ; ρ0c0·u]` in aeroacoustic variables; with the
§1.2 physical-variable matrix and `[p;v]` use instead:)

```
TL = 20·log10 | (A + B/Y_n + Y_1·C + (Y_1/Y_n)·D) / 2 |  +  10·log10(Y_n/Y_1)
Y_1 = ρ0c0/S_in,  Y_n = ρ0c0/S_out,  T = [[A,B],[C,D]]
```
The single-element case `T = I` gives `TL = 20log10[(1+S_in/S_out)/2] + 10log10(S_in/S_out)`
= `10log10[(1+m)²/(4m)]` with `m = S_out/S_in` ✔ (reduces to the classic sudden-expansion formula).

---

## 2. Area discontinuities and end corrections

### 2.1 Scattering matrix (zero-length junction, low frequency, no loss)

`m = S_2/S_1` (1 = upstream), pressure reflection/transmission:

```
R  = S_11 = (S_1 - S_2)/(S_1 + S_2) = (1-m)/(1+m)
T  = S_21 = 2·S_1/(S_1 + S_2) = 2/(1+m)                (pressure, downstream)
S_12 = 2·S_2/(S_1 + S_2),  S_22 = (S_2 - S_1)/(S_2 + S_1)
volume velocity: v_t/v_i = 2m/(1+m) = 1 - R
```
Equivalent two-port: `T = [[1,0],[0,1]]` (p and v continuous) — the TL comes entirely from
the impedance mismatch (§1.5 formula). With mean flow use `Y_1, Y_2` from §1.5 and the same
`T = I`; the flow-corrected O(M) terms are §2.2.

### 2.2 Flow-corrected junction matrices (Munjal / Panicker–Munjal) ⚠

Transcribed from the scanned original [2] (OCR + image read; subscripts are soft).
`N = S_1/S_2` for a sudden expansion, `N = S_1/S_3` for a contraction; `M_s, Y_s` = Mach and
impedance of the **smaller** (upstream) pipe; `Z_3 = -j·Y_2·cot(k·l_2)` is the annular
end-chamber shunt impedance; `A = A_s/Y_2²` is a parameter (`A_s` = shunt admittance at the
annular cavity mouth).

```
(1) sudden contraction          T = [[1, 0],[0, 1]]
(2) extended outlet             T = [[1, 0],[1/Z_3, 1]]
(3) sudden expansion            T = [[1, M_s·Y_s·(1-N)²],[0, 1]]
(4) extended inlet              T = 1/(1+2N·A) · [[1+A, M_2Y_2(1-2N+N²(+N³A))],
                                                   [1/Z_2, 1+N²A]]
```
⚠ The last term of the (4,2) entry is `N²A` in the text extraction and `N³A` in the image
read; the `M_s/Y_s` subscripts are `1`-or-`2`-or-`s` depending on the reading. Verify against
Munjal 2nd ed. Table 3.2 before numerics. Magnitude of these terms: O(M) — they matter above
M ≈ 0.1; below that, using `T = I` plus an end-correction duct (§2.3) is equivalent to
within a few tenths of a dB.

### 2.3 End corrections (lumped model, the practical route)

Model the correction as an extra duct segment of length `δ` with the **smaller** pipe's area,
inserted immediately upstream of the jump:

```
sudden expansion  (S1→S2, S2≫S1):  δ = 0.6·a1   (= 0.6·r_small)  [1,11]
sudden contraction (S1→S2, S2≪S1): δ = 0.6·a2   (on the small side)
flanged pipe end                   : δ = 0.85·a          (§5.1)
unflanged pipe end                 : δ = 0.6133·a        (§5.1)
side-branch / Helmholtz neck       : δ = 0.85·a per open end (flanged) / 0.6133·a (unflanged)
```
(i.e. "0.6·radius / 0.85·radius" as asked; `0.85 d` in the literature is `0.85·2a/2` — guard
against the radius-vs-diameter confusion.)

Finite area ratio — Fok function (circular aperture of radius `a_1` in a baffle of radius
`a_2`, `σ = a_1/a_2`):

```
f_int = 1 - 1.47·√σ + 0.47·σ^1.5                (Fok / Ingard, used for perforates [9,10])
δ     = 0.6133·a_1 · f_int   (→ 0.6133·a_1 as σ→0)
```
Karal's correction replaces `0.6133` by a frequency- and area-ratio-dependent factor; the
tabulated engineering values 0.6a (expansion) / 0.85a (flanged end) are the two limits.

### 2.4 Extended inlet / outlet tube (quarter-wave tuning) corrections

The annular cavity of length `l_a` behaves as a shunt `Z_3 = -j·Y_ann·cot(k·l_a)` at the
junction (§2.2 eq. (2)/(4)). The acoustic length is `l_a + δ_a`, with `δ_a` the end correction
of the **annular** opening. Values: `δ_a ≈ 0.6·a` for a single extended tube into a large
chamber; for a thin annulus the correction is larger — [11] report that at 100 % porosity
(no perforate bridge) the correction tends to `≈ 0.6 × (inner tube diameter)`:
`δ_a ≈ 0.6·D_inner = 1.2·a_inner`. ⚠ These two numbers (0.6a vs 0.6D) differ by 2×; pick
by geometry and validate: 0.6·a for a wide annulus, 0.6·D for a thin annulus / 100 %
porosity. A monotone interpolation in `S_ann/S_tube` is defensible.

### 2.5 Plane-wave validity (cut-on)

```
circular duct, rigid:  first non-plane (1,0) mode at  k·a = 1.841
                       f_c = 1.841·c0/(2π·a) = 0.586·c0/D      [3,9]
rectangular: f_c = c0/(2·largest_dim)
```
Band values of `k·a` at cut-on (Schepens fig. 3.2 [3]): 1.84 (1,0), 3.05, 3.83 (0,1 radial),
5.33, 6.71, 7.02, 8.54, 9.97. For `D = 100 mm`, cold: `f_c ≈ 2.0 kHz`; hot (`c = 550 m/s`):
`f_c ≈ 3.2 kHz`. Also require `k·L` small enough that the element is lumped (Helmholtz) —
lumped validity: `k·l_n ≪ 1` and `k·a_cavity < 1`.

---

## 3. Expansion chamber, multi-chamber, resonators

### 3.1 Simple expansion chamber (no flow, no loss)

```
m = S_exp/S_duct = (D_exp/D_duct)²
TL = 10·log10[ 1 + ¼·(m - 1/m)²·sin²(k·L) ]                      [8,21]
TL_max = 10·log10[ 1 + ¼·(m - 1/m)² ]   at kL = π/2, 3π/2, …  →  f = c0/(4L), 3c0/(4L), …
TL = 0                                   at kL = nπ           →  f = n·c0/(2L)
```
Check `m = 9 ([D 50→150 mm])`: `TL_max = 13.17 dB`; `L = 400 mm`, cold → peaks at 217, 651 Hz.
With mean flow, replace `sin` by the §1.2 matrix cascade — the chamber resonances move to
`f = c0(1-M²)/(4L)` and peak TL drops slightly.

### 3.2 Multi-chamber / cascaded elements

Just multiply: `T = T_duct(L1)·T_exp·T_duct(L2)·T_exp2·…`. Two rules:
* two identical chambers separated by a short neck do **not** simply add; the interior
  resonance adds a trough;
* always insert the end-correction duct (§2.3) on both sides of each jump, otherwise the
  predicted peak frequencies sit low by 5–15 %.

### 3.3 Extended-tube (quarter-wave) chamber

`T = T_duct·T_junction·T_shunt(Z_3)·T_junction·T_duct`, with
`Z_3 = -j·Y_ann·cot(k·(l_a+δ_a))` (annular cavity), `Y_ann = ρ0c0/S_ann`. Peak attenuation
when `k(l_a+δ_a) = π/2`:

```
f_qw = c0 / (4·(l_a + δ_a))
```
Read the TL from the cascade; there is no simple closed form once both an expansion and a
shunt are present. The classic lumped approximation of the extended-inlet chamber at low
`k` is the "side-branch quarter-wave" formula of §3.5.

### 3.4 Helmholtz resonator side branch

Lumped (k·l_n ≪ 1, k·a_c ≪ 1):

```
Z_b = R_b + j·( ω·ρ0·l_eff/S_n  -  ρ0·c0²/(ω·V_c) )
    = R_b + j·ω·ρ0·l_eff/S_n · [ 1 - (ω_r/ω)² ]
ω_r = c0·√( S_n / (V_c · l_eff) ),     f_r = (c0/2π)·√(S_n/(V_c·l_eff))
l_eff = l_n + δ_t + δ_c ,  δ = 0.85·a_n (flanged) | 0.6133·a_n (unflanged) | 0.85·a_n·f_int (perforate)
```
Sanity: `a_n = 15 mm (S_n = 7.07e-4), l_n = 20 mm, V_c = 2 L`, both ends flanged:
`l_eff = 0.02+2·0.85·0.015 = 45.5 mm` → `f_r = 154 Hz`.

As a shunt element: `T = [[1, 0],[1/Z_b, 1]]` [8]; TL (with `Y_1 = Y_n = ρ0c0/S`):

```
TL = 10·log10[ 1 + (Y_1·Z_b... ) ]  →  exactly:  TL = 20·log10 | 1 + Y_1/(2·Z_b) |  ... 
```
Use the general §1.5 formula (safer). For a resonant shunt the peak TL is set by `R_b`:
`TL_peak ≈ 20log10|2·Z_b·Y_1|`; with `R_b → 0` the model gives infinite TL at `f_r` — always
give `R_b` a physical value:

```
R_b = R_visc + R_rad + R_nl
R_visc ≈ (1/S_n)·√(8·μ·ω·ρ0)·(l_n/a_n + 1)      (neck boundary layer, cf. §4.1)
R_rad  ≈ (ρ0·ω²)/(2π·c0)                         (radiation from an open end; small)
R_nl   ≈ ρ0·|u_n|/(2·C_d²·S_n)                    (Ingard–Ising high-amplitude loss; see §7)
```

Flow effects on the resonance (no closed-form theory; empirical/CFD):
* grazing flow **reduces** the neck end correction (`δ: 0.85a → ~0.6a` at `M ≈ 0.1`, →`0.22a`
  for a hot jet at low Strouhal) and adds a shear-layer resistance ⇒ `f_r` **shifts up**
  typically 5–15 % at `M = 0.05–0.1`, and the peak TL drops. [18,19]
* bias (through) flow through the neck similarly raises `R_b` ∝ `M_b`.
* Recommended in code: `δ_eff = δ·(1 - 0.35·M_g)` (**⚠ engineering guess**, calibrate), keep
  `V_c` unchanged (the cavity compliance is insensitive to the through-flow).

Also `f_r` is **amplitude dependent** (nonlinear, §7): at high level the neck reactance
drops (end correction shrinks) and `R_nl` grows, so the resonance moves up and broadens.

### 3.5 Quarter-wave side branch

```
Z_b = -j·(ρ0·c0/S_b)·cot(k·L_b)   (open end: + end correction L_b → L_b+0.6133·a_b,
                                    closed end: none)
f_qw = c0/(4·(L_b+δ))   ;  odd harmonics 3f, 5f, …
```
Same shunt insertion `T = [[1,0],[1/Z_b,1]]`; gives a narrowband notch in TL at `f_qw`.

### 3.6 Herschel–Quincke (HQ) tube

Two parallel paths of lengths `L_1, L_2` between two junctions (a bypass loop). With equal
areas `S` in both paths:

```
Z_parallel = (Z_path1 · Z_path2)/(Z_path1 + Z_path2)   with Z_i = -j·Y·cot(k·L_i)
ΔL = L_2 - L_1  →  destructive interference at  k·ΔL = (2n+1)·π  →  f_n = (2n+1)·c0/(2·ΔL)
```
i.e. the classic HQ notches. Implement as: 3-port junction matrices in series
(`T_junction(S_in, S_1, S_2)`) — a symmetric three-port with `v_in = v_1 + v_2`, `p` common;
the two-port relation for the pair is the parallel combination above. Flow in the two legs
is split (usually equal areas → equal M), which detunes the notches by `(1-M²)`.

---

## 4. Perforated tube and packed (dissipative) mufflers

### 4.1 Specific (transfer) impedance of a perforate, `ζ = (p1-p2)/(ρ0c0·u_hole)`

Zero mean flow (`T_p` plate thickness, `D_h` hole diameter, `σ` porosity = open area / wall area):

```
Sullivan & Crocker (1978) [9,23]:   ζ = [ 0.006 + j·k·(T_p + 0.75·D_h) ] / σ
Bauer [9]:                          ζ = [ √(8·ν·ω)/c0·(1 + T_p/D_h) + j·k·(T_p + 0.25·D_h) ] / σ
Bento Coelho [9]:                   R = (1/σ)[ ρ0(d'/d'')√(8ν ω) + (ρ0/8c0)(ω D_h)² ]/ρ0c0
                                    X = (ωρ0/σ)( d'' + d'·(D_h... ) )  → use d' = T_p+D_h,
                                    d'' = T_p + (8/3π)·D_h·(1 - 0.7·√σ)
```
Note `(8/3π)·D_h = (8/3π)·2a_h = 1.697·a_h` — the flanged-end end correction `0.85·a_h`
written in diameter form (0.85·2a/π·…): equivalently `X = (ωρ0/σ)·(T_p + 0.85·a_h·…)`.

Grazing flow (Rao & Munjal empirical, quoted in [23]) ⚠:

```
ζ_R = [ 7.337e-3·(1 + 72.23·M) ] / σ
ζ_X = [ 2.2245e-5·(1 + 51·T_p/D_h)·(1 + 204·D_h·f) ] / σ        (f in Hz, D_h in m)
```

Unified (bias + grazing + viscous + radiation) model — Elnady/Åbom/Allam, as reproduced in
[9] and [10]:

```
ζ = θ + jχ
θ = Re{ (j·k/(σ·C_d))·[ T_p/F(μ_o′) + δ_re·F(μ_o)·f_int ] }
    + (1/σ)·[ 1 - 2·J1(k·D_h)/(k·D_h) ] + 0.3·M_g/σ + 1.15·M_b/(σ·C_d)
χ = Im{ (j·k/(σ·C_d))·[ T_p/F(μ_o′) + 0.5·D_h·F(μ_o)·f_int ] }

F(K·D_h) = 1 - 4·J1(K·D_h/2)/(K·D_h·J0(K·D_h/2))
K  = √(-j·ω/ν) = √(-j·ω·ρ0/μ)        K′ = √(-j·ω/ν′)     μ_o′ = 2.179·μ_o
δ_re = 0.2·D_h + 200·D_h² + 16000·D_h³        (units: m, m², m³ — i.e. δ_re = 0.2D+200D²+16000D³)
f_int = 1 - 1.47·√σ + 0.47·σ^1.5
```
`C_d` = orifice discharge coefficient (Elnady correlation; `≈0.7–0.9`); `M_g` grazing Mach
(pipe flow), `M_b` bias Mach **inside the holes** (= `v_perforate/(σ·S_hole_total)`).
⚠ constants transcribed from a thesis rendering [9] of the original; verify the `δ_re`
polynomial powers (they are dimensionally `m + m² + m³`, only consistent if the coefficients
carry units) and the `0.5·D_h` factor against Elnady, Åbom & Allam.

### 4.2 Coupled two-duct equations and the perforated element

Sullivan & Crocker's coupled equations (`x` along the inner tube, 1 = inner duct, 2 = annulus,
`v_p = (u_1-u_2)` perforate velocity, `ζ` **per hole area**):

```
∂p1/∂x = -jωρ0·u1 - (4/d_1)·ρ0c0·ζ·(u1-u2)
∂p2/∂x = -jωρ0·u2 + (4/d_1)·ρ0c0·ζ·(u1-u2)·(S_1/S_ann)
∂u1/∂x = -jω·p1/(ρ0c0²) - (4/d_1)·(u1-u2)
∂u2/∂x = -jω·p2/(ρ0c0²) + (4/d_1)·(u1-u2)·(S_1/S_ann)
```
(the `4/d_1` = perforate area per unit length / tube area = `π d_1 σ/(π d_1²/4)` with the `σ`
absorbed into `ζ`; if `ζ` is defined per **wall** area, replace `4/d_1 → 4σ/d_1` and
`ζ → ζ/σ`. Keep this convention straight — it is the other classic bug.)
If `ζ` is normalised per wall area then the momentum equation reads
`∂p1/∂x = -jωρ0u1 - (4σ/d_1)·ρ0c0·ζ_wall·(u1-u2)`.

Solve as a 4×4 state-space system `dY/dx = A·Y`, `Y = [p1,p2,u1,u2]`, `T = expm(A·L)`
(or eigen-decomposition). Munjal's decoupled analytic version (state matrix, 2-duct,
with `k_a² = k0² - 4jk0·ξ/d_1`, `k_b² = k0² - 4jk0·ξ/(d_2²-d_1²)·d_1`): [2,9]

```
A = [[ -α1, -α3, -α2, -α4 ],
     [ -α5, -α7, -α6, -α8 ],
     [  1 ,  0 ,  0 ,  0  ],
     [  0 ,  1 ,  0 ,  0  ]]
α1 = -jM1/(1-M1²)·(k_a²+k0²)/k0 ,  α2 = k_a²/(1-M1²)
α3 = -jM1/(1-M1²)·(k_a²-k0²)/k0 ,  α4 = -(k_a²-k0²)/(1-M1²)
α5 = -jM2/(1-M2²)·(k_b²-k0²)/k0 ,  α6 = -(k_b²-k0²)/(1-M2²)
α7 = -jM2/(1-M2²)·(k_b²+k0²)/k0 ,  α8 = k_b²/(1-M2²)
```
then `T` is built from the eigenvector matrix `ψ` and `β_i`: `A1i = ψ3i e^{βi x}`,
`A2i = ψ4i e^{βi x}`, `A3i = -e^{βi x}/(jk0+M1βi)`, `A4i = -ψ2i e^{βi x}/(jk0+M2βi)`,
`P = A(0)·A(1)⁻¹`, and the perforated expansion/contraction assembly of [2,9] eqs. (2.15)–(2.17).

For most exhaust work the **lumped** alternative is enough and far more robust: split the
perforated length into N segments of `Δx`, and at each segment shunt the two ducts with
`T_seg = [[1,0],[1/Z_p,1]]` acting on the **difference** mode; `Z_p = ρ0c0·ζ/(σ·(perforate
area/Δx))`. Convergence with N ≈ 20–50 for `Δx < λ/10`.

Engineering shortcut worth coding first: treat a perforated-tube chamber as a **packed
chamber** (§4.3) if it is filled, or as a simple expansion chamber with a series resistance
`R_p = Re(ζ)·ρ0c0/(σ·S_p)` if it is empty.

### 4.3 Packed cavity (fibreglass) as an equivalent fluid

Delany–Bazley (1970) [12], `X = ρ0·f/R_f`, `R_f` = flow resistivity [Pa·s/m² = Rayl/m]:

```
0.01 ≤ X ≤ 1 :
Z_c = ρ0c0·[ 1 + 0.0571·X^(-0.754) - j·0.087·X^(-0.732) ]
k_c = k0·[ 1 + 0.0978·X^(-0.700) - j·0.189·X^(-0.595) ]
```
(pure empirical, no porosity factor — accuracy ±15 % in impedance, adequate for TL trends).
Then use `Z_c, k_c` in place of `ρ0c0, k` inside the packed segment's matrix (§1.2) and in the
area-jump impedances.

Typical `R_f` (⚠ ranges from manufacturer data — verify by measurement if it matters):

```
loose fibreglass batting (density 20–30 kg/m³)   R_f ≈  3 000 – 10 000 Pa·s/m²
denser matt / needled (40–80 kg/m³)              R_f ≈ 10 000 – 30 000
rockwool / E-glass "muffler packing"             R_f ≈  5 000 – 20 000
```
`R_f` rises with gas temperature (μ↑) and with compression of the packing. For basalt/
E-glass, `R_f(T) ≈ R_f(300K)·(T/300)^0.6` is a serviceable scaling (**⚠ engineering fit**).

Total wall-to-wall attenuation of a **fully packed** chamber, one-third-octave estimate:

```
IL_pack ≈ 1.05 · (P/S) · α_s · L      [dB]        (Sabine-type lined-duct law, [19,22])
P = wetted (absorbing) perimeter, S = clear area of the gas path, α_s = Sabine absorption
coefficient of the packing (0.6–0.95 above ~500 Hz for 50 mm of fibreglass), L = length
```
Typical: `D = 50 mm, L = 0.5 m`, `α_s = 0.8` → `1.05·(4/0.05)·0.8·0.5 = 33 dB` at mid/high
frequency (upper bound — the real perforated-tube design gives 10–20 dB). **⚠** One source
writes `α_s^1.4` instead of `α_s`; with `α_s = 0.8` that is 27.6 dB vs 33 dB. Use the
`α_s^1.4` variant as the conservative one.

### 4.4 Perforated-tube + packed combination (the real muffler)

Model: inner duct (perforated wall, §4.2) + outer annulus filled with the equivalent fluid of
§4.3 (`Z_c, k_c` of the packing, `ρ_c = Z_c·k_c/ω` for the packing density, `S_ann` reduced
by the packing's porosity if you have it). This is exactly §4.2 with the annulus wavenumber
`k_b → k_c,pack` and impedance `Y_b → S_ann/Z_c`. Do not forget the perforate `ζ` must then
use the **packed-cavity** end correction `f_int` of §4.1 and the higher resistance
(Kirby & Cummings modification).

---

## 5. Radiation, directivity, and the source spectrum

### 5.1 Radiation impedance of an open pipe end (no flow)

`Z_r` normalised by `ρ0c0/S`, `ka = 2πf·a/c0`:

```
unflanged (sharp-edged thin wall, Levine & Schwinger 1948) [5,7]:
    Z_r = R + jX,  R = (ka)²/4 ,  X = 0.6133·ka            (ka < 1)
    |R_refl| = exp(-(ka)²/2)   (equivalently Re(Z_r) = -½ ln|R_refl|)
    end correction δ = 0.6133·a   (exact LS constant 0.612701·a — see [6] ⚠)

infinitely flanged:
    Z_r = (ka)²/2 + j·(8/(3π))·ka = (ka)²/2 + j·0.849·ka
    δ = 0.85·a
```
Numbers (a=25 mm, cold, f=100 Hz, ka=0.0453): unflanged `R = 5.1e-4, X = 0.0278`;
flanged `R = 1.03e-3, X = 0.038`.

Wide-`ka` (up to first mode cut-on) causal approximations: [5] gives
`R(ω) = -(1 - j·ka/α)^{-(ν+1)}` and a Padé form
`Z_r = [(d1-n1)·jka - d2(jka)²]/[2 - (d1+n1)·jka + d2(jka)²]`.

Flow: with a hot exhaust jet the end correction shrinks (a jet is acoustically "transparent"
at low Strouhal number): `δ → 0.22·a` at low M and low Strouhal **⚠** [5 discussion], and
`R` grows. Simple model used in practice: `δ_eff = 0.6133·a·(1-0.5M)` (**⚠** engineering fit).

### 5.2 Directivity

```
baffled piston (flanged end):  D(θ) = 2·J1(ka·sinθ)/(ka·sinθ)      (on axis: 1)
unflanged, ka < 1:             D(θ) ≈ 1  (monopole; the LS solution has the same monopole
                               limit; on-axis gain → 4 over an infinite baffle was quoted by
                               [5] — treat as ~1 for exhaust work)
```

### 5.3 Radiated power from volume velocity, and far-field pressure

```
monopole, free field (full space):
    p_rms(r) = ρ0·ω·Q_rms/(4π·r)          (Q = S·|u|, rms)
    p_rms(r) = ρ0·ω·Q_rms/(2π·r)          (half space, i.e. exhaust at the ground)
    W = ρ0·ω²·Q_rms²/(4π·c0)              (free field)   [W]     W_half = 2×
    L_W = 10·log10(W/1e-12)   [dB re 1 pW]

via radiation impedance (must agree):
    W = Re(Z_rad)·|Q_rms|² = (ρ0c0/S)·(ka)²/4·|Q_rms|²   → identical to the monopole W ✔
```
Sanity: `Q_rms = 10 L/s = 0.01 m³/s`, f = 100 Hz, free field, r = 1 m → `p = 1.18 Pa`,
`Lp = 95.4 dB`. (The `p ~ ωQ/r` scaling means +6 dB per octave for constant Q.)

### 5.4 Engine-order spectrum of an exhaust pulse train

```
f_fire = N_cyl·RPM/120   (4-stroke)    = N_cyl·RPM/60  (2-stroke)
order  = f/(RPM/60)      firing order = N_cyl/2 (4-stroke even firing)
half orders present ⇔ consecutive engine revolutions differ (uneven firing, split-bank
4-cyl/V6 with a single tailpipe, or any cycle-to-cycle difference) → period 2 rev,
fundamental = RPM/120 → 0.5, 1.5, 2.5, 3.5 … orders all non-zero
```
Fourier series with period `T = 1/f_fire`:

```
p(t) = Σ_n C_n·e^{j·n·ω0·t} ,  C_n = (1/T)·∫₀ᵀ p(t)·e^{-j·n·ω0·t} dt ,  ω0 = 2π·f_fire
harmonic amplitude (single-sided) |p_n| = 2·|C_n|
```
Blowdown pulse model (exponential decay, open for `t_v`):

```
p(t) = P0·e^{-t/τ} for 0 ≤ t < t_v ;  0 otherwise
C_n = (P0/T)·[ 1 - e^{-(1/τ + j·n·ω0)·t_v} ] / (1/τ + j·n·ω0)
|C_n| → P0/(T·n·ω0) for n·ω0 ≫ 1/τ      ⇒  −6 dB/octave envelope (≈1/n)
```
Add the half-order set by summing two pulses per cycle with different amplitudes, or simply
run the Fourier transform on a 720° measured/CFD trace. Then drive the TMM: for each order
apply `TL(f_n)` and the radiation monopole of §5.3.

---

## 6. Flow noise (turbulent exhaust noise)

Scaling laws (all are *empirical*, all have `U`-exponents that differ by source):

```
Lighthill (free jet, quadrupole):  W ∝ ρ0·U⁸·D²/c0⁵ ,  p_rms ∝ ρ0·U⁴/c0²·(D/r)   [17]
                                     "8th-power law"
Davies & Ffowcs Williams (1953) / Reethof (1978), ducted flow:
    W ∝ ρ0·U⁶·D²/c0³   (plane-wave duct mode) — 6th power, not 8th  [14,15,16]
Reethof pipe-flow model:  W = K·ρ0·U⁶·D²/c0³ ,  K ≈ O(1e-4…1e-3) (empirical, ⚠ not retrieved
    in closed form; the Annual Review paper is the reference)
```
Empirical automotive correlation — Green & Smith (IMechE C17/88), as used in GT-POWER [13,23]:

```
Lw = Ew + 10·log10(P_at·0.0075) - 17.5·log10(T) + 20·log10(D) + 45·log10(U) - 26.9
     [dB re 1e-12 W]
P_at in Pa (the 0.0075 makes 10log10(...) = 28.8 for 1 atm)  —  equivalently
     +10·log10(P_at[bar]·750)  (identical number: 1.01325·750 = 760)
T in K, D in m (pipe diameter), U in m/s (mean flow)
Ew = "efficiency factor of the rear muffler", dB — a per-silencer calibration constant, NOT a
     loss. With Ew = 0 the formula predicts only ~5 dB for U=60 m/s, D=50 mm, T=800 K, so
     fitted Ew values are of order +70…+100 dB. Use it as: Ew = Lw_measured − (rest),
     one value per muffler design/speed point.
```
⚠ Two independent renderings of this equation exist (Scribd/GT-POWER and a journal paper);
they agree numerically, but check units before use. `U^4.5` (not `U^6`) is the fitted
automotive exponent — set expectations accordingly.

Shape of the flow-noise spectrum (needed to apply `TL(f)`): broadband, peak at
`St = f·D/U ≈ 0.2` (`f_peak ≈ 0.2·U/D`), falling `≈ −5 dB/octave` above the peak; the
tailpipe resonance colours it. Practical synthesis:

```
Lw(f_k) = Lw_total - 10·log10(N_bands) - (5/3)·log2(f_k/f_peak)      (per-band, ⚠ shape model)
Lw_after = Lw_source(f) + TL(f)   for the muffler
```
How a muffler "attenuates flow noise": strictly it filters the broadband source by its
`TL(f)` (which is why a flow-noise sum needs a 1/3-octave `TL` curve, not a single number);
the Green–Smith `Ew` lumps that filtering plus source-side effects into one number. In
practice one observes −15…−30 dB from a good rear muffler, i.e. much *less* attenuation than
the reactive TL peak, because the flow noise is generated **downstream** of most of the
muffler volume and its spectrum is dominated by the tailpipe.

---

## 7. Where the linear plane-wave model breaks down

| failure mode | criterion | what to do |
|---|---|---|
| higher-order modes | `k·a > 1.841` → `f > 0.586·c0/D` [3] | stop the TMM there; use 3-D FE/BEM or modal TMM |
| mean flow | `M > 0.3` | `k_c = k/(1-M²)`, the aeroacoustic transform and the junction matrices all drop `O(M²)`/`O(M³)` terms; add entropy-noise (Mungur–Gladwell) and the momentum-balance pressure jump; better: use a time-domain 1-D gas-dynamics code |
| amplitude | `p_rms/(ρ0c0²) ≳ 0.02` (≈ `u_a/c0 > 0.1`, `Lp > 160 dB`) | nonlinear: shock steepening, nonlinear orifice resistance |
| sharp gradients / area jumps | `L/D < 1–2` | end corrections §2.3, or 3-D |
| high temperature | `T > 800 K` | `c0, ρ0, ν, γ` vary axially: segment the TMM with local properties, add a "temperature gradient" element |

Nonlinear steepening (lossless, plane progressive wave, `β = (γ+1)/2`, `β = 1.2` for γ=1.4):

```
x_shock = ρ0·c0³/(β·ω·p_a)          [m]   (Blackstock; p_a = peak pressure amplitude)
Gol'dberg number:  Γ = x/x_shock = β·ω·p_a·x/(ρ0·c0³)    (Γ ≥ 1 ⇒ shock formed)
```
For a pulse of amplitude `P0` and rise time `τ`: `x_shock ≈ ρ0 c0³·τ/(β·P0)` (replace
`1/ω → τ`). Numbers: `P0 = 10 kPa`, `ρ0c0² = 1.4e5 Pa`, `c0 = 500 m/s`, f = 100 Hz:
`x_shock = ρ0c0³/(β ω P0) = (1.18·1.25e8)/(1.2·628·1e4) = 19.6 m` — so a 10 kPa / 100 Hz
pulse does **not** shock inside a 1 m muffler, but a 1 bar blowdown pulse (`x_shock ≈ 2 m`
at 100 Hz, and far less at 1 kHz) does.

Practical treatments used in engine-sim codes:
1. **Hybrid**: compute the source (port pressure/velocity trace) with a nonlinear 1-D
   gas-dynamics code, FFT it into the engine orders (§5.4), then propagate those orders with
   the linear TMM. This is the standard industrial approach and is what the numbers here
   support — the linear model is used as a *filter*, not as a source model.
2. **Amplitude-dependent orifice/perforate resistance** (quasi-steady Bernoulli): `Δp = K·ρu|u|/2`
   ⇒ `R_nl = ρ0·|u_amp|/(2·C_d²·A_hole²)` per hole (this is the `R_nl` of §3.4). It is the
   main reason measured TL falls as level rises.
3. **Amplitude-dependent end correction** (Ingard): `δ` shrinks with level ⇒ resonances move
   up, peaks flatten.
4. **Numerical dissipation** in a shock-capturing 1-D solver replaces the (absent) linear
   damping at high frequency; do **not** try to reproduce this with Kirchhoff `α`.

---

## 8. Levels, SPL, A-weighting

```
L_p  = 20·log10( p_rms / 2e-5 Pa )            [dB re 20 µPa]
L_W  = 10·log10( W / 1e-12 W )                [dB re 1 pW]
L_I  = 10·log10( I / 1e-12 W/m² )
p_rms (monopole, free field) = ρ0·ω·Q_rms/(4π·r)      (§5.3)
L_p = L_W + 10·log10(1/(4π·r²)) = L_W - 20·log10(r) - 11   [free field]
L_p = L_W - 20·log10(r) - 8                                [half space / on the ground]
L_p = L_W - 20·log10(r) - 11 + DI(θ)                      [with directivity index]
```
A-weighting (IEC 61672, exact analytic form):

```
R_A(f) = (12194²·f⁴) /
         ( (f²+20.6²)·√((f²+107.7²)·(f²+737.9²))·(f²+12194²) )
A(f)   = 20·log10(R_A(f)) + 2.00     [dB]
C(f)   = 20·log10( (12194²·f⁴)/((f²+20.6²)(f²+12194²)) ) + 0.06
```
Check values (computed): 100 Hz −19.14, 125 −16.19, 250 −8.67, 500 −3.25, 1 k 0.00, 2 k
+1.20, 4 k +0.96 — matches the standard table.

---

## 9. Numeric self-checks (use these as unit tests)

```
1. Duct, M=0, no loss, L such that kL=π/2: T=[[0, jY],[j/Y, 0]] → TL = 0 (transparent) ✔
2. Sudden expansion T=I, S_out/S_in=9 → TL = 13.17 dB ✔
3. Simple chamber, m=9, L=0.4, c=347 → TL_max 13.17 dB at 216.9 Hz, 0 at 433.8 Hz ✔
4. Kirchhoff α: a=25 mm, 300 K → 0.147 dB/m @100 Hz, 0.463 @1 kHz ✔
5. Unflanged radiation: ka=0.0453 → R=5.12e-4, X=0.0278; flanged X=0.0384 ✔
6. Helmholtz: Sn=7.07e-4, V=2e-3, l_eff=0.0455, c=347 → 153.9 Hz ✔
7. Reciprocity/energy: for any lossless cascade, TL(S1→S2) computed both directions must be
   equal; check with the §1.5 formula. Lossless elements must satisfy |det T| = (Y1/Y2)…
   (det T = 1 for the symmetric Y-normalised matrix).
8. Monopole vs radiation-resistance power (§5.3) must agree to machine precision.
```

---

## 10. Open items / warnings (read before coding)

1. **Convention bleed** between Munjal's `[p;u]`, `[p;v]`, `[p_e;v_e]` and Bies' `[p;S·u]`, and
   between `e^{+jωt}` and `e^{-jωt}`. Pick one and write it in the module docstring.
2. §2.2 junction matrices: subscripts and one exponent uncertain (⚠). They are O(M)
   corrections; for `M < 0.1` the `T=I` + end-correction route is adequate.
3. Extended-tube end correction: 0.6a vs 0.6D conflict (§2.4) — validate against a measurement
   before trusting the tuning frequency.
4. Perforate impedance: the Elnady/Åbom/Allam `δ_re` polynomial, `C_d` and the `σ` convention
   need verification against the primary paper; the Rao–Munjal constants came from an OCR'd
   table (⚠).
5. Green–Smith `Ew` is a calibration constant of the order of +70…+100 dB, **not** an
   attenuation. Do not subtract it.
6. Radiation end correction with flow is not covered by the LS theory; 0.22a (hot jet) vs
   0.6133a (cold, no flow) is a 3× difference at the tailpipe → the strongest sensitivity in
   the whole model.
7. Packing `R_f` values are ranges; the packed-chamber result is an order-of-magnitude tool.
8. A-weighting is defined for *levels*; do not A-weight the transfer matrix, A-weight the
   spectrum and sum.

---

## Sources

1. M. L. Munjal, *Acoustics of Ducts and Mufflers*, 2nd ed., Wiley (2014), ISBN 9781118443125,
   https://doi.org/10.1002/9781118443125 — four-pole method, aeroacoustic variables,
   perforate coupling, TL/IL definitions.
2. K. S. Panicker & M. L. Munjal, "Aeroacoustic analysis of mufflers — I", *J. Indian Inst.
   Sci.*, https://journal.iisc.ac.in/index.php/iisc/article/download/3711/3749/10363 —
   aeroacoustic junction matrices (Eqs. 3–6), `Y=ρc/S`.
3. H. W. J. A. Schepens, *Exhaust System Modelling*, TU/e DCT report 2008.014,
   https://pure.tue.nl/ws/portalfiles/portal/211133783/DCT_2008.014_H.W.J.A._Schepens.pdf —
   1-D wave equation, cut-on `β` list, TL/IL/LO.
4. I. Tiikoja, F. Auriemma, J. Lavrentjev, "Damping of acoustic waves in straight ducts and
   turbulent flow conditions", SAE 2016-01-1816, https://arxiv.org/abs/1812.11063 — Kirchhoff
   wavenumber Eq. (6), turbulent damping, Ronneberger–Ahrens.
5. F. Silva, Ph. Guillemain, J. Kergomard, B. Mallaroni, A. N. Norris, "Approximation
   formulae for the acoustic radiation impedance of a cylindrical pipe",
   https://arxiv.org/abs/0811.3625 — flanged/unflanged reflection-coefficient fits, causal forms.
6. "Sound radiation from an unflanged circular pipe: full-range approximations, benchmarks",
   https://arxiv.org/abs/2612.01816 — unflanged static end correction `0.612701·a` vs the
   copied `0.6133·a`; on-axis gain vs baffled piston.
7. H. Levine & J. Schwinger, Phys. Rev. 73, 383 (1948), https://doi.org/10.1103/PhysRev.73.383 —
   original unflanged radiation impedance.
8. phonometry.dev, "Silencers — reactive silencer four-pole model",
   https://phonometry.dev/reference/api/noise_control/silencers/ — duct/shunt matrices, TL
   (Munjal Eq. 3.27), expansion-chamber closed form, Bies Eq. (8.141) erratum.
9. University of Toronto thesis, *Aeroacoustic Noise Prediction and Acoustic Optimization of
   Mufflers*, https://utoronto.scholaris.ca/server/api/core/bitstreams/744562ba-fe05-476c-9602-dff218100fd9/content
   — Sullivan/Bauer/Bento-Coelho zero-flow models, Elnady unified perforate model (Eqs.
   2.26–2.29), 4×4 decoupled element (§2.2), TL with flow (Eq. 2.20).
10. K. M. Kumar, PhD thesis, IISc Mech. Eng.,
    https://mecheng.iisc.ac.in/wp-content/uploads/2024/05/K-M-Kumar_05-07-00-10-12-13-1-10875_Mechanical_PhD-Thesis.pdf
    — perforate Re/Im expressions (6.45)–(6.48), `δ_re` and `f_int` coefficients.
11. Chaitanya & Munjal, "Tuning of the extended concentric tube resonators", *Int. J. Acoust.
    Vib.* 16(3) (2011),
    https://www.iiav.org/ijav/content/volumes/16_2011_1739941303237209/vol_3/241_fullpaper_1763251320253130.pdf
    — end correction ≈0.6×inner-tube diameter at 100 % porosity.
12. M. E. Delany & E. N. Bazley, "Acoustical properties of fibrous absorbent materials",
    *Applied Acoustics* 3, 105–116 (1970), https://doi.org/10.1016/0003-682X(70)90031-9.
13. Green & Smith, "Gas Flow Noise and Pressure Loss in Heavy Vehicle Exhaust Systems",
    IMechE C17/88 (1988) — quoted in GT-POWER documentation and
    https://www.scribd.com/document/322832636/Exhaust-Ric (formula reproduced, units ambiguous).
14. G. Reethof, "Turbulence-Generated Noise in Pipe Flow", *Annu. Rev. Fluid Mech.* 10, 333–367
    (1978), https://doi.org/10.1146/annurev.fl.10.010178.002001.
15. P. O. A. L. Davies & J. E. Ffowcs Williams, "Aerodynamic sound generation in a pipe",
    *J. Fluid Mech.* (1953),
    https://resolve.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/aerodynamic-sound-generation-in-a-pipe/63F9B33B34C855297099E8D093703C90
    — pipe/diæd flow noise ∝ U⁶.
16. P. Laffay et al., *J. Sound Vib.*, https://acoustique.ec-lyon.fr/publi/laffay_jsv20.pdf —
    "SPL in ducted configuration is proportional to the 6th power of velocity instead of the 8th".
17. M. J. Lighthill, "On sound generated aerodynamically I", *Proc. R. Soc. A* 211, 564 (1952),
    https://doi.org/10.1098/rspa.1952.0181 — U⁸ law.
18. NASA CR-134912 / NTRS 19790023885, https://ntrs.nasa.gov/citations/19790023885 — resonator
    resistance/reactance with grazing flow, end-correction reduction.
19. Acoustics 2023 (Euracoustics) paper, "…liner attenuation…",
    https://dael.euracoustics.org/confs/fa2023/data/articles/000887.pdf — lined-duct
    attenuation `1.05·α·(P/S)·L` (Sabine), `α^1.4` variant.
20. Wikipedia/IEC 61672, "A-weighting", https://en.wikipedia.org/wiki/A-weighting (analytic
    constants; verified against the standard table in §8).
21. D. A. Bies, C. H. Hansen, C. J. Howard, *Engineering Noise Control*, 5th ed. — four-pole
    matrices §8.8–8.9, Eq. (8.143) duct, (8.144) shunt, (8.111) expansion chamber.
22. L. E. Kinsler et al., *Fundamentals of Acoustics*, 4th ed., and L. L. Beranek & I. L. Ver,
    *Noise and Vibration Control Engineering*, 2nd ed. — viscothermal attenuation, monopole
    radiation, lined-duct attenuation.
23. "A hybrid method technique for design and optimization of Formula race car exhaust muffler"
    (academia.edu copy) and the JMSTT shape-optimization paper — Rao–Munjal grazing-flow
    perforate constants, Green–Smith equation (secondary renderings).

---

## Appendix: minimal code skeleton

```python
import numpy as np, scipy.linalg as sla

def kirchhoff_k(f, a, c, rho, mu, gamma=1.4, Pr=0.71):
    w = 2*np.pi*f; k0 = w/c; nu = mu/rho; s = a*np.sqrt(w/nu)
    return k0*(1 + (1-1j)/np.sqrt(2)/s*(1 + (gamma-1)/np.sqrt(Pr)))

def duct_T(k, L, S, rho, c, M=0.0):
    kc = k/(1-M**2); Y = rho*c/S; th = kc*L
    T = np.array([[np.cos(th), 1j*Y*np.sin(th)],
                  [1j*np.sin(th)/Y, np.cos(th)]])
    return np.exp(-1j*M*kc*L)*T

def area_T():                      # lossless junction (p, v continuous)
    return np.eye(2, dtype=complex)

def shunt_T(Z):                    # side branch / Helmholtz / quarter-wave
    return np.array([[1, 0], [1/Z, 1]], dtype=complex)

def TL(T, Y1, Yn):
    A,B,C,D = T[0,0],T[0,1],T[1,0],T[1,1]
    return 20*np.log10(abs((A + B/Yn + Y1*C + (Y1/Yn)*D)/2)) + 10*np.log10(Yn/Y1)

def helmholtz(f, Sn, ln, V, rho, c, delta=None, Rb=1e-2):
    w = 2*np.pi*f
    if delta is None: delta = 0.85*np.sqrt(Sn/np.pi)
    leff = ln + delta
    return Rb + 1j*(w*rho*leff/Sn - rho*c**2/(w*V))

def rad_unflanged(f, a, rho, c):   # Z_r normalised to rho*c/S
    ka = 2*np.pi*f*a/c
    return ka**2/4 + 1j*0.6133*ka

def p_monopole(Qrms, f, r, rho, c, halfspace=False):
    return rho*2*np.pi*f*Qrms/((2 if halfspace else 4)*np.pi*r)

def A_weight(f):
    f = np.asarray(f, float)
    RA = 12194.0**2*f**4/((f**2+20.6**2)*np.sqrt((f**2+107.7**2)*(f**2+737.9**2))
                          *(f**2+12194.0**2))
    return 20*np.log10(RA) + 2.00
```

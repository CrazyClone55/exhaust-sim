# Low-frequency 1.5×/3-multiple orders (n3, n9, n15, n21): diagnosis and fix

2026-12-30, work tree `/root/projects/exhaust-sim-shape` (copy of
`/root/projects/exhaust-sim`).  Patch: `CHANGES.patch` (diff -u vs the main tree).

## 0. Verdict in one paragraph

The measured 1.5× lines are **real** (12–22 dB above the local digitised trough,
11.5 dB above the deck's 63 Hz octave background, and order-locked in frequency).
The transmission and radiation chain is **not** the cause: the monopole channel
`|G_sym|` follows the ω¹ monopole law (28.0 → 33.4 dB over 18.7 → 93.7 Hz) and the
radiation impedance is flat over 5–200 Hz; the antisymmetric channel is low by
35–53 dB at these orders because of the **physical H-pipe stub shunt**
(`Z ∝ 1/ω`, −43 dB at 18.7 Hz), which is correct physics and was left untouched.
The 20+ dB deficit was in the **bank-sum weight**: the code hard-wired
`w_sym = ½(1+e^{−iπn/3}) ≡ 0` on `n % 6 == 3`, so those orders could only travel
the shunt-damped antisymmetric path, whatever the source did.  The measured
family tracks `G_sym` (shape residual 2.9 dB vs 15.5 dB for `G_anti`) and is flat
in order, i.e. an *amplitude*-type in-bank asymmetry.  **Fixed:** the bank sum is
now the exact two-bank phasor sum `½(S_A+S_B)G_sym + ½(S_A−S_B)G_anti` (Python +
JS), which is a no-op (≤ 2e-14 relative) for the shipped presets and unlocks the
1.5× family for any real bank asymmetry.  **Left open (source side):** the
residual offset is a cylinder-to-cylinder *amplitude* scatter of ±67 % (100 %
load) to ±120 % (75 %), which the existing `firing_dispersion_amp` knob reaches
only at a +1.8 … +4.0 dB cost in the 6000 rpm total — outside the ±1 dB anchor —
so it is handed over rather than adopted.

## 1. Are the measured lines above the floor?

Panel B is 0–300 Hz narrowband (1.454 Hz bins).  From the digitised traces
(`scratch/nb_100pct.csv`, `scratch/nb_75pct.csv`):

| load | line | f (Hz) | band level (dB) | local trough (±4.5 Hz) | margin |
|---|---|---:|---:|---:|---:|
| 100 % / 749.3 rpm | k=3 | 18.73 | 87.58 | 65.5 | **+22.1** |
|  | k=9 | 56.20 | 89.97 | 67.7 | **+22.3** |
|  | k=15 | 93.66 | 91.57 | 79.8 | **+11.8** |
|  | k=21 | 131.13 | 94.63 | 80.3 | **+14.3** |
| 75 % / 683.7 rpm | k=3 | 17.09 | 88.23 | 68.3 | **+19.9** |
|  | k=9 | 51.28 | 84.86 | 64.8 | **+20.1** |
|  | k=15 | 85.46 | 88.87 | 73.1 | **+15.8** |

Also: the 63 Hz octave background box on the deck (76.1 dB) is 11.5 dB below the
k=3 line, and k=3 moves from 18.73 to 17.09 Hz with rpm (ratio 0.912 = the rpm
ratio) so it is order-locked, not a resonance or mains hum.  **The criterion is a
real target**; `tests/test_lf_shape.py::test_measured_1p5x_lines_are_above_the_floor`
asserts ≥ 10 dB over the trough and ≥ 8 dB over the octave background.

## 2. Attribution of the model's low-frequency 3-multiples

Network at the orders of 749.3 rpm, load 1.0, unit single-bank source
(`|G(n)|`, dB — `tests/test_lf_shape.py::_channels`):

| n | Hz | \|G_sym\| (monopole) | \|G_anti\| (dipole) | total stock model, dB rel. n6 |
|---:|---:|---:|---:|---:|
| 3 | 18.7 | +28.0 | −24.9 | −59.7 |
| 9 | 56.2 | +30.3 | −4.8 | −37.5 |
| 15 | 93.7 | +33.4 | +18.7 | −14.1 |
| 21 | 131.1 | +28.9 | +16.3 | −22.3 |

* **Radiation term:** flat (5–200 Hz dense split) — no separate low-frequency
  roll-off.  `|G_sym|` rises 5.9–8.0 dB/oct = the ω¹ monopole far-field law.
* **Network term:** `G_anti` is 53 dB below `G_sym` at 18.7 Hz.  Disabling the
  H-pipe lifts `|G_anti(3)|` from −24.9 to +18.2 dB (43 dB) while `|G_sym|`
  moves < 1 dB: the 27.5 mm stub is a 1/ω shunt.  Not fitted, not changed.
* **Bank-sum term (the culprit):** `w_sym = ½(1+e^{−iπn/3})` is *identically
  zero* on `n % 6 == 3`, so the whole family was routed through the shunted
  antisymmetric channel.  The measured series follows `G_sym` with one constant
  offset (residual 2.9 dB) and not `G_anti` (15.5 dB).

Measured series: −22.3 / −19.9 / −18.3 / −15.3 dB rel. firing (100 %), −9.8 /
−13.2 / −9.2 (75 %).  Nearly flat in order ⇒ amplitude asymmetry
(`T_sym(n) = Σ(−1)^j a_j`, n-independent), not timing (`∝ n`).

## 3. What changed

1. `exhaustsim/source.py::bank_source` — builds bank B with its own firing
   positions and its own dispersion offsets (`tdc_b_deg`, `cyl_amp_b`); at
   `d_deg = d_amp = 0` bank B is exactly 120° crank from bank A.
2. `exhaustsim/sweep.py::_frame_transfer_single` — exact two-bank sum:
   `h = H.mean(axis=1)` (unit single-source response), `G[mode] = Σ_T h·signs`,
   `S_A` / `S_B` per-bank phasor sums, `G = ½(S_A+S_B)G_sym + ½(S_A−S_B)G_anti`
   (fallback `tdc_b = t + 720/(2·len(tdc))` if a caller supplies no bank B).
3. `web/studio_template.html` — `bankSource` (`tdcB`, `ampB`) and
   `frameTransferSingle` (two-bank `SA`/`SB`) mirrored; `web/ref.json` and
   `web/studio.html` regenerated (`web/ref.py`, `web/build.py`).
4. `tests/test_lf_shape.py` — new, 10 tests pinning: floor margins, series
   flatness, monopole slope, H-pipe shunt, `G_sym` vs `G_anti` shape fit, the
   exact bank sum reducing to the ideal interleave (1e-6), the symmetric
   residual of an asymmetric source, and reachability of the measured 1.5×
   series with the existing knobs.
5. `tests/test_half_orders.py`, `tests/test_pulse.py` — the exact bank sum makes
   the dispersion residue ~1.5× smaller in amplitude, so the three constants
   that encoded the old (inflated) residue were re-derived: knob values
   6.5/9.8 → 9.7/13.8 deg for the measured populations (0.273 / 0.542, untouched),
   amplitude-lever bound 0.10 → 0.15 (now 0.091 / 0.106), and the 4-deg half-order
   level bound −35 → −48 dB (now −43.6 dB).  No measured quantity was changed.
6. `tests/validate_spectrum.py` — the 1.5× series print no longer says "the mean
   agrees" (it never did); it now states the floor margins and the per-line rms.
7. Docs: `docs/spectral_validation.md` §3d (floor, attribution, bank sum,
   source-side trade-off) + §3c table re-cast for the exact bank sum +
   `docs/physics.md` §6a (two-bank superposition) and §5 updated.

Not changed: `data/e46m3_*.json` (dispersion knobs stay 0), the H-pipe tee, the
network, radiation, packing law, calibration.

## 4. Verification (before → after, `exhaust-sim` → `exhaust-sim-shape`)

| check | before | after |
|---|---|---|
| `tests/validate_spectrum.py` | 7 PASS / 3 WARN / 6 FAIL | **7 PASS / 3 WARN / 6 FAIL — gate lines byte-identical** |
| `pytest tests` | 99 passed | **109 passed** (10 new) |
| `tests/test_js_parity.py` | OK, 0.066 dB | **OK, 0.066 dB** (tol 0.15 / 0.3) |
| `tests/recalibrate.py` | 10 PASS / 0 FAIL, anchor 88.4 dBA | **10 PASS / 0 FAIL**, anchor 88.4 dBA, 6000 WOT 106.0 / 98.9, idle 62.0 |
| `tests/check_presets.py` | 1 FAILURES block | identical output to main (pre-existing preset-data keys, not touched) |
| `tests/check_audio.py` | not runnable in main (`out/manifest.json` absent) | **ALL 55 CHECKS PASSED** after `tests/render_all.py` in this copy |
| `tests/audit_network.py` | — | **identical to main** (residual 1.7e-13 / 6e-14, anti assembly 6.4e-7 < 1e-5) |
| `tests/fdtd_crosscheck.py` | — | **identical to main** (max 3.61 % amp, H stub 2.81 %) |
| `web/ref.json` levels | 106.00 dB / 98.93 dBA (6000 WOT), idle 62.02 dBA | identical; file differs only in ≤ 2e-14 relative float noise |

The gate tally is unchanged because the fix is a numeric no-op for the shipped
presets (all keep `firing_dispersion_* = 0`); it removes the *structural*
blocker.  What the harness reads when the source knobs are set is in §5.

## 5. Residual gap and handover

With the exact bank sum, `firing_dispersion_deg = 2.0, firing_dispersion_amp =
0.9` gives: 100 % half-order population 26.5 % (measured 27.3 %), 1.5× series
rms 3.2 dB, order-shape rms 5.65 dB (r = 0.792); 75 % population 29.7 %
(measured 54.2 %, still FAIL), 1.5× rms 4.8 dB, shape rms 3.12 dB (r = 0.947) —
harness **12 PASS / 3 WARN / 1 FAIL** — but the 6000 rpm total rises 106.0 →
110.0 dB and idle 62.0 → 63.4 dBA, i.e. outside the ±1 dB anchor.  Physically
the measured flat 1.5× family needs a *constant* `|T_sym(3)|/|T_sym(6)| = 0.18`
(100 %) / 0.32 (75 %), which for the existing golden-ratio pattern means
`d_amp ≈ 0.67` / `1.2` (±67 % / ±120 % single-cylinder amplitude) — an
amplitude scatter large enough to radiate +1.8 … +4 dB more broadband power.
That is a source-model / calibration decision (a second, load-dependent
asymmetry degree of freedom), not a transmission fix; the numbers are in
`docs/spectral_validation.md` §3d for whoever takes it.

`out/` was re-rendered in this copy only (`render_all.py`, 4 wavs + manifest,
levels unchanged); it is excluded from `CHANGES.patch`.

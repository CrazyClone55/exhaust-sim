"""Induction (intake) broadband noise: airbox / throttle-inlet roar.

The S54's induction roar is the broadband noise of the air drawn through the
throttle bodies and the airbox inlet, coloured by the airbox/plenum and runner
resonances and pulsating with the induction events.  This module is the
companion of :mod:`exhaustsim.noise` (exhaust broadband) for the intake side:

    throttle/plenum flow (intake0d cycle)  ->  U, W
    airbox/plenum/runner resonances        ->  spectral colouring
    intake-valve event train               ->  pulse modulation
    exterior.tail_factor at the mouth      ->  4*pi monopole at the observer

It is a separate additive radiation path, mixed into the total the same way
the exhaust broadband is (``stereo.mix_channel`` / ``audio.broadband_at_point``
/ the JS studio), so every render with ``sim.intake_noise.on = false`` (the
stock preset default, see below) is bit-identical to the pre-intake-noise
output.

Flow driver
-----------
The cycle-mean air mass flow comes from the *same* lumped 0-D intake tract the
cylinder model uses (``cylinder0d.throttle_manifold_ratio`` for the throttle
area + ``intake0d.IntakeTract`` / ``intake0d.solve_plenum`` for the plenum
pressure balance), evaluated with fresh charge only (``m_res = 0``,
``T_ivo = T_intake * (V_ivo/V_ivc)**(gamma-1)``); residual dilution (~3 %) is
not modelled in the broadband amplitude.  The radiating aperture is the single
airbox inlet mouth of the intake network (``intake.intake_cfg`` geometry:
``mouth_diam``, ``snorkel_len``, ``airbox_volume_l``), so

    A_mouth = pi * mouth_diam**2 / 4
    U       = mdot_air / (rho_amb * A_mouth)          [cycle-mean inlet speed]

At 6000 rpm WOT the 0-D cycle gives 0.226 kg/s air -> U = 49.6 m/s; at 870 rpm
idle 0.008 kg/s -> U = 1.8 m/s, i.e. the level falls ~85 dB from WOT to idle
(induction roar is a high-load phenomenon).

Power law
---------
A compact dipole (Curle) law, exponent n = 6:

    W = K * rho_amb * U**6 * D**2 / c_amb**3          [W]

D = mouth_diam and c_amb the ambient speed of sound.  docs/research/
branch3_exterior_intake.md section 4.4 gives n = 4..6 for an orifice/valve
dipole (Howe vortex sound, Pi ~ (dp)^2.5 A) with Lighthill U**8 only for free
turbulence; the exhaust module uses U**8 (free jet), the intake is a compact
dipole so U**6 is used here.  K (``k`` in the preset, default ``K_INTAKE``) is
[fitted] to the induction-orifice acceptance target of section 4.4 (see
``K_INTAKE``); ``sim.intake_noise.gain_db`` is a plain SPL knob (default 0).

Radiation
---------
The mouth is one monopole radiating into the half space above the ground:

    p_rms**2 = rho_amb * c_amb * W / (4 pi) * F,
    F = < |tail_factor(f)|**2 >_noise / r**2

with the *same* observer geometry as the tonal intake path
(``intake._tail``: mouth at ``dist`` 1.5 m, ``z_mouth`` 0.6 m, mic height from
``sim.mic``) and the same ``exterior.tail_factor`` (coherent ground image -
Miki impedance - plus unflanged mouth directivity), power-averaged over the
1/3-octave noise bands with the coloured spectral shape.  This mirrors
``noise.broadband_radiation_factor`` for the exhaust tips.

Spectrum and airbox colouring
-----------------------------
Base broadband shape: the exhaust shape of ``noise.noise_shape_amplitude``
(q/(1+q**2)**2, 4th-order ceiling at 8 kHz, zero below 25 Hz) with the
Strouhal peak

    f_pk = STROUHAL * U / D,  STROUHAL = 0.2

on the cycle-mean inlet speed (same convention as the exhaust module).
The airbox and runners colour it with three Lorentzian amplitude modes:

    | colour(f) = 1 + sum_k a_k / sqrt(1 + (Q_k (f/f_k - f_k/f))**2) |

    k = helmholtz   f_H = intake.helmholtz_frequency(cfg, c_amb)   (59.7 Hz)
                    Q = Q_HELMHOLTZ = 1.6  [measured, branch3 section 7.3
                    network pole of the shipped 10 L box at 6000 rpm WOT]
    k = runner_qw   f = intake.quarter_wave_runner(cfg, c_amb)     (272 Hz)
                    Q = Q_RUNNER = 7.6     [measured, branch3 section 7.3]
    k = runner_hw   f = 2 * f_qw                                   (544 Hz)
                    Q = Q_RUNNER

Mode frequencies are the closed forms of :mod:`exhaustsim.intake` (the same
functions the tonal intake path reports in ``intake_report``); the mode
weights a_k are [estimated] relative couplings (the network poles the doc
quotes are 57.4 Hz / Q 1.6 and 230.2 Hz / Q 7.6).  A-weighted offsets are
computed from the coloured shape with the same 1/3-octave method as
``audio.noise_aweight_offset``.

Pulse modulation
----------------
The 0-D intake event trace (runner column flow vs crank angle between IVO and
IVC, ``solve_plenum(trace=True)``) is tiled once per 720 deg cycle for each of
the six cylinders at 120 deg spacing to give the cycle-resolved airbox inlet
flow pulse table.  The pulses are weighted 1 + HALF_ORDER_DEPTH * (-1)**i
(HALF_ORDER_DEPTH [estimated], the front/rear antisymmetric plenum mode),
which is what makes the half-order (1.5, i.e. 3 per 720 deg) line appear next
to the firing line (order 3, 6 per 720 deg): an evenly-weighted inline-6 sum
is periodic at 120 deg and carries the firing frequency only.  The rendered
noise is multiplied by (p(t)/mean)**exponent with exponent
``sim.intake_noise.pulse_exp`` (default 1.0), unit mean square, so the
calibrated mean level is untouched:

    mod(t) = p(phi(t))**exponent / rms(...)

sampled at the integrated cycle phase (``sum(f_cycle)/fs``), the same phase
convention as ``noise.pulse_modulation`` / ``sweep.synthesize``.

Stock preset default
--------------------
``sim.intake_noise.on = false`` in ``data/e46m3_stock.json``: the intake noise
is a *separate additive path*, so enabling it by default would move the
published totals (analyze/sweep ``total_*``, the manifests, check_audio) and
the intake-vs-exhaust balance (section 4.4: intake ~6 dB below exhaust at WOT)
has not been signed off by the calibration owner yet.  The CLI forces it on
with ``--intake-noise``; ``--no-intake-noise`` forces it off.
"""
from __future__ import annotations

import numpy as np

from . import audio, exterior, intake, physics as ph
from .sweep import FrameData  # noqa: F401  (annotation / parity with noise.py)

# ---------------------------------------------------------------------------
# constants
# ---------------------------------------------------------------------------
STROUHAL = 0.20            # [literature] shear-layer Strouhal number (noise.STROUHAL)
U_EXP = 6.0                # [literature] Curle compact-dipole power law: W ~ rho U^6 D^2 / c^3
Q_HELMHOLTZ = 1.6          # [measured] branch3 s7.3 network pole, 10 L box, 6000 rpm WOT
Q_RUNNER = 7.6             # [measured] branch3 s7.3 runner pole, 6000 rpm WOT
A_HELMHOLTZ = 0.3          # [estimated] Helmholtz mode coupling weight (box pressure mode radiates weakly at 59 Hz)
A_RUNNER_QW = 3.0          # [estimated] runner quarter-wave coupling weight (induction honk)
A_RUNNER_HW = 1.2          # [estimated] runner half-wave coupling weight
HALF_ORDER_DEPTH = 0.15    # [estimated] front/rear antisymmetric plenum mode depth
K_INTAKE = 0.07957         # [fitted] W = K rho U^6 D^2 / c^3; see _calibrate_k() below
PULSE_GRID = 720           # 1 deg crank grid of the inlet-flow pulse table
F_HI_HZ = 8000.0           # same 4th-order ceiling as noise.F_HI_HZ

DEFAULTS = {"on": False, "gain_db": 0.0, "k": K_INTAKE,
            "pulse_mod": True, "pulse_exp": 3.0}   # amplitude ~ U^3 (power ~ U^6)


# ---------------------------------------------------------------------------
# configuration and airbox resonances
# ---------------------------------------------------------------------------
def cfg(params) -> dict:
    """Defaults merged with ``params['sim']['intake_noise']``."""
    c = dict(DEFAULTS)
    blk = ((params or {}).get("sim") or {}).get("intake_noise")
    if isinstance(blk, dict):
        c.update(blk)
    c["on"] = bool(c.get("on", False))
    return c


def is_on(params) -> bool:
    """True when ``sim.intake_noise.on`` is set (stock preset default false)."""
    return cfg(params)["on"]


def geometry(params) -> dict:
    """Intake geometry (the tonal path's ``sim.intake`` block, doc s5.1)."""
    return intake.intake_cfg(params)


def _c_amb(params) -> float:
    T_amb = float((params or {}).get("sim", {}).get("T_amb_K", ph.T_AMB))
    return float(np.sqrt(ph.GAMMA * ph.R_AIR * T_amb))


def resonance_modes(params, c_amb: float | None = None):
    """[(name, f_hz, Q, weight)] of the airbox/plenum/runner colouring modes."""
    g = geometry(params)
    c = _c_amb(params) if c_amb is None else float(c_amb)
    f_h = intake.helmholtz_frequency(g, c)
    f_q = intake.quarter_wave_runner(g, c)
    return [("helmholtz", f_h, Q_HELMHOLTZ, A_HELMHOLTZ),
            ("runner_qw", f_q, Q_RUNNER, A_RUNNER_QW),
            ("runner_hw", 2.0 * f_q, Q_RUNNER, A_RUNNER_HW)]


def colour_amplitude(f, modes) -> np.ndarray:
    """Amplitude colouring of the broadband shape by the airbox modes."""
    f = np.asarray(f, float)
    h = np.ones_like(f)
    for _name, fr, q, a in modes:
        r = f / fr - fr / np.maximum(f, 1e-6)
        h = h + a / np.sqrt(1.0 + (q * r) ** 2)
    return h


def shape_amplitude(f, f_pk, modes) -> np.ndarray:
    """Amplitude shaping filter: exhaust shape * airbox colouring."""
    from . import noise as _noise
    return _noise.noise_shape_amplitude(f, f_pk) * colour_amplitude(f, modes)


def shape_power(f, f_pk, modes) -> np.ndarray:
    """Power shaping filter (mirror of shape_amplitude for band weighting)."""
    f = np.asarray(f, float)
    a = shape_amplitude(f, f_pk, modes)
    return np.where(f < 25.0, 0.0, a * a)


def modulation_weights(tab, exponent: float = 3.0, max_k: int = 24) -> np.ndarray:
    """Power-spectrum weights |c_k|^2 of the periodic dem pulse waveform.

    One cycle of the pulse table (uniform 1 deg grid, mean 1) raised to
    ``exponent``: the result is periodic at the cycle frequency f_cycle, so its
    Fourier series has harmonics k * f_cycle (k = 6 is the firing frequency
    on the 6-cylinder S54).  p[0] is the DC weight, p[k] the per-side weight of
    the k-th harmonic, normalised to p[0] + 2 sum(p[1:]) = 1.
    """
    m = np.maximum(np.asarray(tab, float), 1e-9) ** float(exponent)
    M = np.fft.rfft(m) / len(m)
    p = np.abs(M) ** 2
    p = p[: min(max_k + 1, len(p))]
    tot = float(p[0]) + 2.0 * float(np.sum(p[1:]))
    if tot <= 0.0:
        return np.array([1.0])
    return p / tot


def _spread_power(f, f_pk, modes, f_cyc=None, mod_w=None) -> np.ndarray:
    """Coloured shape power convolved with the pulse-modulation sidebands.

    Multiplying a noise by a periodic modulation of power weights p_k
    (unit mean square) moves power to f +- k f_cycle:

        S(f) = p_0 S0(f) + sum_k p_k [S0(f - k f_cyc) + S0(f + k f_cyc)]

    which is exactly what the rendered, pulse-modulated noise has; the
    level-only path must use the same spectrum so its dBA matches the render.
    """
    pw = shape_power(f, f_pk, modes)
    if f_cyc is None or mod_w is None or len(mod_w) < 2:
        return pw
    out = float(mod_w[0]) * pw
    for k in range(1, len(mod_w)):
        sh = k * float(f_cyc)
        if sh <= 0.0:
            continue
        out = out + float(mod_w[k]) * (shape_power(f - sh, f_pk, modes)
                                       + shape_power(f + sh, f_pk, modes))
    return out


def _band_power_weights(f_pk: float, modes, f_cyc=None, mod_w=None) -> np.ndarray:
    """Coloured noise power per 1/3-octave band (5-point band integration)."""
    centers = np.asarray(audio.NOISE_BANDS, float)
    k = 2.0 ** (1.0 / 6.0)
    lo, hi = centers / k, centers * k
    fpts = lo[:, None] * (hi / lo)[:, None] ** (np.arange(5) / 4.0)[None, :]
    pw = _spread_power(fpts, f_pk, modes, f_cyc, mod_w)
    return np.mean(pw, axis=1) * (hi - lo)


def aweight_offset(f_pk: float, modes, f_cyc=None, mod_w=None) -> float:
    """A-weighting offset [dB] of the coloured (and modulated) intake spectrum."""
    centers = np.asarray(audio.NOISE_BANDS, float)
    wgt = _band_power_weights(f_pk, modes, f_cyc, mod_w)
    acc = float(np.sum(wgt))
    if acc <= 0.0:
        return 0.0
    aw = 10.0 ** (audio.a_weight(centers) / 10.0)
    return float(10.0 * np.log10(max(float(np.sum(wgt * aw)) / acc, 1e-30)))


def dba(noise_spl_db: float, f_pk: float, modes, f_cyc=None, mod_w=None) -> float:
    return float(noise_spl_db) + aweight_offset(f_pk, modes, f_cyc, mod_w)


def radiation_factor(params, modes, f_pk: float, c_amb: float | None = None,
                     f_cyc=None, mod_w=None) -> float:
    """Spectral power average of |tail_factor|^2 / r^2 at the intake mouth.

    Same convention as ``noise.broadband_radiation_factor`` (4*pi free-field
    monopole times exterior.tail_factor) but with the single intake mouth
    observer geometry of :func:`exhaustsim.intake._tail`.
    """
    sim = (params or {}).get("sim", {})
    g = geometry(params)
    tail = intake._tail(g, params)
    c = _c_amb(params) if c_amb is None else float(c_amb)
    centers = np.asarray(audio.NOISE_BANDS, float)
    e2 = np.abs(exterior.tail_factor(centers, tail, sim, c)) ** 2
    r2 = max(float(tail["r"]), 1e-6) ** 2
    wgt = _band_power_weights(f_pk, modes, f_cyc, mod_w)
    sw = float(np.sum(wgt))
    if sw <= 0.0:
        return 0.0
    return float(np.sum(wgt * (e2 / r2)) / sw)


# ---------------------------------------------------------------------------
# flow state from the 0-D intake cycle
# ---------------------------------------------------------------------------
def _vol_dvol(eng, th_deg):
    from . import intake0d
    return intake0d._vol_dvol(eng, th_deg)


def _cycle_solve(eng, rpm: float, load: float, p_guess: float | None = None):
    """Solve the lumped intake cycle at one operating point.

    Returns (dict with p_pl/m_air/trace/A_thr, A_thr, tract).  Uses the same
    throttle area law and plenum balance as ``cylinder0d`` (fresh charge,
    m_res = 0), warm-started from the previous frame's plenum pressure.
    """
    from . import cylinder0d, intake0d
    _x_man, A_thr, _x_dem, _thr_open = cylinder0d.throttle_manifold_ratio(
        eng, float(rpm), float(load))
    tract = intake0d.IntakeTract(eng, float(rpm))
    V_ivo, _ = _vol_dvol(eng, tract.phi_iv)
    V_ivc, _ = _vol_dvol(eng, tract.phi_ivc)
    gamma = float(eng.gamma)
    T_ivo = float(eng.T_intake) * (V_ivo / V_ivc) ** (gamma - 1.0)
    ev = intake0d.solve_plenum(tract, A_thr, tract.V_cv, 0.0, T_ivo,
                               p_guess=p_guess, trace=True)
    return ev, A_thr, tract


def pulse_table(eng, rpm: float, load: float, p_guess: float | None = None,
                ev=None, tract=None):
    """Cycle-resolved airbox inlet flow pulse table (720 = 1 deg grid).

    One intake event trace per cylinder, tiled at the firing spacing
    (720/n_cyl deg) with the alternating front/rear plenum weighting
    1 + HALF_ORDER_DEPTH * (-1)**i.  Normalised to mean 1 over the cycle.
    Returns (table, ev).
    """
    if ev is None or tract is None:
        ev, _A, tract = _cycle_solve(eng, rpm, load, p_guess=p_guess)
    tr = ev.get("trace")
    grid = np.linspace(0.0, 720.0, PULSE_GRID, endpoint=False)
    out = np.zeros(PULSE_GRID)
    if tr is not None and len(tr) > 1:
        n_cyl = int(getattr(eng, "n_cyl", 6))
        th_rel = np.asarray(tr[:, 0], float) - float(tract.phi_iv)   # 0..dur
        mdot = np.maximum(np.asarray(tr[:, 1], float), 0.0)
        # mean of the per-cylinder event integrated over the cycle
        dur = max(float(th_rel[-1]), 1.0)
        # resample the event trace onto a 0.25 deg grid for interpolation
        fine = np.linspace(0.0, dur, max(int(dur * 4) + 1, 16))
        m_fine = np.interp(fine, th_rel, mdot)
        for i in range(n_cyl):
            off = i * 720.0 / n_cyl
            w = 1.0 + HALF_ORDER_DEPTH * (1.0 if (i % 2 == 0) else -1.0)
            rel = np.mod(grid - off, 720.0)
            contrib = np.where(rel <= dur, np.interp(rel, fine, m_fine, right=0.0), 0.0)
            out += w * contrib
        m = float(np.mean(out))
        if m > 0.0:
            out = out / m
    return out, ev


def flow_state(fd: FrameData, params: dict) -> dict:
    """Per-frame induction state and target p_rms at the mic.

    Keys: U (inlet speed), f_pk (Strohual peak), mdot_air, A_thr, p_pl,
    p_rms (target envelope), rad_factor, f_helmholtz, f_runner_qw, and the
    pulse tables ``pulse_tables`` (n_frames x PULSE_GRID) for pulse_modulation.
    """
    from .sweep import engine_from_dict
    eng = engine_from_dict(params["engine"])
    c = cfg(params)
    g = geometry(params)
    modes = resonance_modes(params)
    D = float(g["mouth_diam"])
    A_mouth = np.pi * D * D / 4.0
    sim = params.get("sim", {})
    T_amb = float(sim.get("T_amb_K", ph.T_AMB))
    rho_amb = ph.P_ATM / (ph.R_AIR * T_amb)
    c_amb = _c_amb(params)
    K = float(c.get("k", K_INTAKE)) * 10.0 ** (float(c.get("gain_db", 0.0)) / 10.0)

    n = len(fd.t)
    rpm = np.asarray(fd.rpm, float)
    load = np.asarray(fd.load, float)
    U = np.zeros(n)
    f_pk = np.zeros(n)
    mdot = np.zeros(n)
    A_thr_a = np.zeros(n)
    p_pl_a = np.zeros(n)
    p_rms = np.zeros(n)
    rad = np.zeros(n)
    tabs = np.zeros((n, PULSE_GRID))
    aoff = np.zeros(n)

    pulse_on = bool(c.get("pulse_mod", True))
    p_exp = float(c.get("pulse_exp", 3.0))
    cache: dict = {}                 # (rpm, load) -> (p_pl, m_air, A_thr, table)
    rad_cache: dict = {}             # (f_pk, f_cyc, mod_w key) -> rad factor
    p_guess = None
    for i in range(n):
        key = (round(float(rpm[i]), 3), round(float(load[i]), 5))
        hit = cache.get(key)
        if hit is None:
            ev, A_thr, tract = _cycle_solve(eng, rpm[i], load[i], p_guess=p_guess)
            tab, _ev = pulse_table(eng, rpm[i], load[i], p_guess=p_guess, ev=ev, tract=tract)
            p_pl = float(ev["p_pl"])
            m_air = float(ev["m_air"])
            cache[key] = (p_pl, m_air, float(A_thr), tab)
            p_guess = p_pl
            hit = cache[key]
        p_pl, m_air, A_thr, tab = hit
        t_cycle = 120.0 / max(float(rpm[i]), 1.0)
        md = float(eng.n_cyl) * m_air / t_cycle
        u = md / (rho_amb * A_mouth)
        fp = STROUHAL * u / D
        W = K * rho_amb * u ** U_EXP * D * D / c_amb ** 3
        f_cyc = 1.0 / t_cycle
        mod_w = modulation_weights(tab, p_exp) if pulse_on else None
        fp_key = (round(float(np.clip(fp, 40.0, 6000.0)), 1), round(f_cyc, 2),
                  tuple(np.round(mod_w[1:5], 3)) if mod_w is not None else None)
        F = rad_cache.get(fp_key)
        if F is None:
            F = radiation_factor(params, modes, float(np.clip(fp, 40.0, 6000.0)), c_amb=c_amb,
                                 f_cyc=f_cyc if pulse_on else None, mod_w=mod_w)
            rad_cache[fp_key] = F
        U[i] = u
        f_pk[i] = fp
        mdot[i] = md
        A_thr_a[i] = A_thr
        p_pl_a[i] = p_pl
        p_rms[i] = float(np.sqrt(max(rho_amb * c_amb * W / (4.0 * np.pi) * F, 0.0)))
        rad[i] = F
        tabs[i] = tab
        aoff[i] = aweight_offset(float(np.clip(fp, 40.0, 6000.0)), modes,
                                 f_cyc=f_cyc if pulse_on else None, mod_w=mod_w)

    f_h = modes[0][1]
    f_q = modes[1][1]
    return dict(U=U, f_pk=f_pk, mdot_air=mdot, A_thr=A_thr_a, p_pl=p_pl_a,
                p_rms=p_rms, rad_factor=rad, D=D, A_mouth=A_mouth,
                f_helmholtz=f_h, f_runner_qw=f_q, f_runner_hw=modes[2][1],
                modes=modes, rho_amb=rho_amb, c_amb=c_amb, k=K,
                pulse_tables=tabs, pulse_grid=PULSE_GRID,
                aweight_offset=aoff, pulse_on=pulse_on, pulse_exp=p_exp)


# ---------------------------------------------------------------------------
# pulse-synchronous modulation
# ---------------------------------------------------------------------------
def pulse_modulation(fd: FrameData, params: dict, fs: int, n_samp: int,
                     exponent: float = 3.0, tables=None):
    """Intake-flow pulse modulation waveform (unit mean square) or None.

    Samples the cycle-resolved inlet flow table (``flow_state['pulse_tables']``)
    at the integrated cycle phase ``sum(f_cycle)/fs`` (cycles = 720 deg), the
    same phase convention as noise.pulse_modulation and sweep.synthesize.
    """
    if tables is None:
        tables = flow_state(fd, params)["pulse_tables"]
    Mp = int(tables.shape[1])
    if Mp < 2:
        return None
    ts = np.arange(int(n_samp)) / fs
    fcyc = np.interp(ts, fd.t, fd.f_cycle)
    cph = np.cumsum(fcyc) / fs
    cph -= cph[0]
    ph = np.mod(cph, 1.0)
    x = ph * Mp
    k0 = np.floor(x).astype(np.int64) % Mp
    frac = x - np.floor(x)
    i_fr = np.clip(np.searchsorted(fd.t, ts, side="right") - 1, 0, len(fd.t) - 1)
    p = (tables[i_fr, k0] * (1.0 - frac) + tables[i_fr, (k0 + 1) % Mp] * frac)
    mod = np.maximum(p, 1e-6) ** float(exponent)
    rms = float(np.sqrt(np.mean(mod ** 2)))
    if rms <= 0.0:
        return None
    return mod / rms


# ---------------------------------------------------------------------------
# rendering
# ---------------------------------------------------------------------------
def flow_noise(fd: FrameData, params: dict, fs: int = 48000, seed: int = 11):
    """Render the intake broadband noise signal [Pa] (same length as schedule).

    Same WOLA shaping + short-time RMS calibration + pulse modulation as
    ``noise.flow_noise``; own RNG stream (seed 11) so the exhaust and intake
    noise are uncorrelated and exhaust renders are untouched.  Returns
    (signal, info).
    """
    st = flow_state(fd, params)
    st = dict(st)
    modes = st["modes"]
    n_samp = int(round(float(fd.t[-1]) * fs)) + 1
    if np.max(st["p_rms"]) <= 0.0:
        return np.zeros(n_samp), st

    rng = np.random.default_rng(seed)
    win = 4096
    hop = win // 2
    w = np.hanning(win)
    freqs = np.fft.rfftfreq(win, 1.0 / fs)
    x = rng.standard_normal(n_samp + 2 * win)
    n_fr = 1 + (len(x) - win) // hop
    out = np.zeros(len(x))
    wsum = np.zeros(len(x))

    t_fr = (np.arange(n_fr) * hop + win / 2) / fs
    p_fr = np.interp(t_fr, fd.t, st["p_rms"])
    f_pk_fr = np.clip(np.interp(t_fr, fd.t, st["f_pk"]), 40.0, 6000.0)

    for k in range(n_fr):
        s0 = k * hop
        seg = x[s0:s0 + win] * w
        X = np.fft.rfft(seg)
        X *= shape_amplitude(freqs, f_pk_fr[k], modes)
        y = np.fft.irfft(X, win) * w
        out[s0:s0 + win] += y
        wsum[s0:s0 + win] += w ** 2

    out = out[win:win + n_samp] / np.maximum(wsum[win:win + n_samp], 1e-6)

    blk = max(int(0.15 * fs), 512)
    min_blocks = 3
    while blk > 512 and len(out) // blk < min_blocks:
        blk //= 2
    nb = max(1, len(out) // blk)
    rms_act = np.sqrt(np.mean(out[: nb * blk].reshape(nb, blk) ** 2, axis=1))
    t_blk = (np.arange(nb) + 0.5) * blk / fs
    rms_tgt = np.interp(t_blk, fd.t, st["p_rms"])
    ratio = np.ones(nb)
    ok = (rms_act > 0) & (rms_tgt > 0)
    ratio[ok] = rms_tgt[ok] / rms_act[ok]
    t_s = np.arange(len(out)) / fs
    gain = np.interp(t_s, t_blk, ratio, left=ratio[0], right=ratio[-1])
    out *= gain

    c = cfg(params)
    mod = None
    if c.get("pulse_mod", True):
        mod = pulse_modulation(fd, params, fs, len(out),
                               float(c.get("pulse_exp", 3.0)),
                               tables=st["pulse_tables"])
    if mod is not None:
        rms0 = float(np.sqrt(np.mean(out ** 2)))
        out = out * mod
        rms1 = float(np.sqrt(np.mean(out ** 2)))
        if rms0 > 0 and rms1 > 0:
            out *= rms0 / rms1
    st["pulse_mod"] = mod is not None
    st["rms_pa"] = float(np.sqrt(np.mean(out ** 2)))
    st["p_rms_target"] = float(np.sqrt(np.mean(st["p_rms"] ** 2)))
    return out, st


def at_point(params: dict, rpm: float, load: float):
    """Intake-noise level at one steady operating point, or None if off.

    Level-only twin of :func:`flow_noise` (flow_state + A-weight offset); used
    by ``audio.broadband_at_point`` for analyze/scan, like shell_at_point.
    """
    c = cfg(params)
    if not c["on"]:
        return None
    from .sweep import FrameData
    n = 2
    fd = FrameData(t=np.linspace(0.0, 0.02, n), rpm=np.full(n, float(rpm)),
                   load=np.full(n, float(load)), gear=np.ones(n),
                   A=np.zeros((n, 2), complex), n_orders=np.arange(2),
                   f_cycle=np.full(n, float(rpm) / 120.0),
                   mdot_bank=np.zeros(n), T_port=np.full(n, float(ph.T_AMB)))
    st = flow_state(fd, params)
    spl0 = float(20.0 * np.log10(max(float(st["p_rms"][0]), 1e-12) / audio.P_REF))
    return {"spl_db": spl0, "dba": spl0 + float(st["aweight_offset"][0]),
            "f_pk": float(st["f_pk"][0]), "U": float(st["U"][0]),
            "mdot_air": float(st["mdot_air"][0]),
            "f_helmholtz": float(st["f_helmholtz"]),
            "f_runner_qw": float(st["f_runner_qw"]),
            "gain_db": float(c.get("gain_db", 0.0))}


# ---------------------------------------------------------------------------
# calibration helper (not called at runtime)
# ---------------------------------------------------------------------------
def _calibrate_k():
    """K_INTAKE from the induction-orifice acceptance anchor (branch3 s4.4).

    Primary anchor [literature]: branch3 section 4.4 pass-by table, WOT
    intake 63 dBA vs exhaust 69 dBA -> intake = exhaust - 6 dB.  The stock
    preset total at 6000 rpm WOT measured with the current code
    ("analyze --preset data/e46m3_stock.json --rpm 6000 --load 1.0") is
    97.8 dBA, so the target is 91.8 dBA at the stock observer (mouth-mic
    distance r from intake._tail = 1.52 m, ground image + unflanged
    directivity included).  Cross-checks reported alongside: (i) branch3
    section 4.4 induction-orifice acceptance target 115 dBA at 0.1 m,
    90 deg off-axis, 6000 rpm WOT, scaled 1/r to r ->
    115 - 20 log10(r/0.1) = 91.36 dBA free field, +DELTA_TAIL dB for our
    tail factor -> 95.93 dBA (the model is 4.1 dB below that, i.e. the more
    conservative side of the two anchors); (ii) the 6000 rpm intake SPL comes
    out ~1.9 dB below the exhaust total SPL (107.6 dB), so the intake noise
    never dominates the total.
    """
    import json
    import os
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    params = json.load(open(os.path.join(root, "data", "e46m3_stock.json")))
    from .sweep import engine_from_dict
    eng = engine_from_dict(params["engine"])
    g = geometry(params)
    modes = resonance_modes(params)
    c_amb = _c_amb(params)
    D = float(g["mouth_diam"])
    A_mouth = np.pi * D * D / 4.0
    T_amb = float(params["sim"].get("T_amb_K", ph.T_AMB))
    rho_amb = ph.P_ATM / (ph.R_AIR * T_amb)
    ev, _A, tract = _cycle_solve(eng, 6000.0, 1.0)
    tab, _ev = pulse_table(eng, 6000.0, 1.0, ev=ev, tract=tract)
    t_cycle = 120.0 / 6000.0
    f_cyc = 1.0 / t_cycle
    md = float(eng.n_cyl) * float(ev["m_air"]) / t_cycle
    u = md / (rho_amb * A_mouth)
    fp = STROUHAL * u / D
    mod_w = modulation_weights(tab, float(DEFAULTS["pulse_exp"]))
    F = radiation_factor(params, modes, float(np.clip(fp, 40.0, 6000.0)), c_amb=c_amb,
                         f_cyc=f_cyc, mod_w=mod_w)
    r = float(intake._tail(g, params)["r"])
    l_ff = 115.0 - 20.0 * np.log10(r / 0.1)
    delta = 10.0 * np.log10(F * r * r)
    target_dba = 97.8 - 6.0       # pass-by anchor: exhaust total 97.8 dBA - 6 dB
    aw = aweight_offset(fp, modes, f_cyc, mod_w)
    # SPL target from the coloured A-weight offset, then K from W
    spl_t = target_dba - aw
    p_rms = audio.P_REF * 10.0 ** (spl_t / 20.0)
    W = p_rms ** 2 * (4.0 * np.pi) / (rho_amb * c_amb * F)
    K = W * c_amb ** 3 / (rho_amb * u ** U_EXP * D * D)
    return dict(U=u, f_pk=fp, rad_factor=F, r=r, l_free_field=l_ff,
                delta_tail_db=delta, target_dba=target_dba, spl_target=spl_t,
                aw_offset=aw, W=W, K=K,
                f_helmholtz=modes[0][1], f_runner_qw=modes[1][1])


if __name__ == "__main__":
    for k, v in _calibrate_k().items():
        print(f"{k:16s} {v:.6g}")

"""Broadband exhaust flow noise (turbulence / pulsed-jet mixing noise).

The tonal model gives the engine orders only; a real tailpipe also radiates a
broadband roar from the unsteady jet leaving the tips.  This module adds it
with a Lighthill-type scaling

    W = K * rho * U_pk^8 * D^2 / c^5            [W, acoustic power]

evaluated at the tailpipe exit for every schedule frame (U_pk = peak exit
velocity, taken as PULSE_FACTOR x mean), with a Strouhal-shaped spectrum
(f_peak = St * U_mean / D).  The result is a time-varying filtered noise signal
whose short-time RMS follows the frame-by-frame power.

CALIBRATION (BMW E46 M3 stock preset, data/e46m3_stock.json)
* K = sim["noise_k"] = 0.0075 (code default is the same), noise_gain_db = 0.
  Flow state per frame: T_tip from the wall-floor cooling law
  (Tw = T_amb + T_wall_frac (T_port - T_amb), T_wall_frac = 0.85,
  L_cool = 4 m), rho = P_ATM/(R T_tip), U_mean = 2*mdot_bank/(rho*A_tot)
  (both banks, 4 tips of 60 mm), U_pk = 2.5 U_mean (148 m/s at 6000 rpm WOT,
  161 m/s at 7000 rpm WOT), f_pk = 0.2 U_mean/D.  Broadband radiation uses
  the same free-field 4*pi monopole convention and the same per-tip observer
  geometry as the tonal path (see "Radiation convention" below): each tip's
  slant distance r, the ground-image / mouth-directivity factor
  exterior.tail_factor power-averaged over the noise spectrum, and ambient
  air (rho_amb, c_amb) in the far field.
* Rendered levels, 1.2 s steady schedule, fs 48 kHz, f_max 7000 Hz
  (spl / dBA at 1 m; broadband is the noise-only signal, total = tonal+noise
  power sum):

      rpm/load    tonal SPL  broadband  total SPL | tonal dBA  bcast dBA  total dBA
      870/0.00        78.1     -75.1       78.1  |      62.0     -99.3       62.0
      3000/0.25       88.6      27.4       88.6  |      80.2       3.2       80.2
      3000/1.00      102.1      64.9      102.1  |      91.1      45.7       91.1
      6000/1.00      106.0      92.5      106.2  |      98.9      81.4       99.0
      7000/1.00      106.1      95.7      106.5  |     100.3      85.4      100.5
      8000/0.00       91.8      29.1       91.8  |      87.6       4.8       87.6
      8000/1.00      103.3      96.7      104.2  |      98.8      86.5       99.0

  The broadband SPL column is unchanged by the spectrum fix below (the
  calibration matches p_rms, so only the spectral tilt and with it the
  A-weighted column moved: the broadband's dBA fell 90.0 -> 81.4 at 6000 rpm
  WOT, 93.7 -> 85.4 at 7000, 94.8 -> 86.5 at 8000, part load 57.4 -> 45.7).
  (The broadband column here also includes the finding-C radiation-convention
  correction: -0.31 dB at 6000 rpm WOT, -0.41 at 7000, -0.43 at 8000,
  +0.13 at 3000 part load, +0.22 at idle.)

  So at WOT the broadband sits 13.5 dB below the tonal at 6000 rpm and
  10.4 dB below at 7000 rpm, at idle it is inaudible (total dBA = 62.0,
  unchanged from tonal only), and on the 8000 rpm overrun it is 63 dB below
  the tonal.  The 8th-power velocity law makes the broadband rise 3.3 dB
  from 6000 to 7000 rpm while the tonal stays flat, so a single K cannot
  hold one constant gap across the rev range: at 8000 rpm WOT the broadband
  is only ~6.6 dB below the tonal, and at part load (3000/0.25) it is 61 dB
  below.  The preset K is fitted to the 6000-7000 rpm WOT window.

NOTES / CAVEATS
* K is empirical (a single scalar for every operating point): absolute
  broadband levels are an estimate, not a prediction, calibrated to the
  qualitative stock-exhaust observation that the roar sits ~10-15 dB under
  the orders at WOT.
* Lighthill scaling W ~ rho U^8 D^2 / c^5 is the free-jet quadrupole law; the
  exponent is empirical for a pulsed, ducted exhaust jet.  Because the 8th
  power amplifies the wall-floor temperature, T_tip (~1050 K at WOT, from
  T_wall_frac = 0.85) enters twice: once through rho and once through U, and
  U_pk = 2.5 U_mean adds the pulse factor on top.  The resulting peak
  velocity (148-163 m/s) is plausible for an S54 tailpipe at WOT, but the
  WOT broadband level is very sensitive to T_wall_frac and PULSE_FACTOR.
* No pulse-synchronous modulation in the static model: without a flow waveform
  the noise is stationary shaped noise whose envelope follows the frame jet
  state.  With FrameData.flow_pulse available, :func:`pulse_modulation` now
  modulates the broadband amplitude with the instantaneous (rectified) blowdown
  mass-flow waveform, phase-locked to the same cycle phase as the tonal
  synthesis (noise_pulse_mod / noise_pulse_exp in the sim block, default on):
  the jet is loud during blowdown and quieter between pulses, which adds the
  firing-frequency sideband structure a real exhaust shows.  The modulation has
  unit mean square, so the calibrated broadband level is unchanged.
* No duct attenuation is applied to the noise: it is assumed generated at the
  tip and radiated as a monopole, so the muffler/cat only shape the tonal
  orders.  Upstream turbulence noise that the pack absorbs is not modelled.
* RADIATION CONVENTION (review finding C): both the tonal and broadband paths
  use the free-field 4*pi monopole Green's function at the slant distance to
  each tip, times the same exterior.tail_factor (coherent ground-image
  reflection + mouth directivity when enabled).  This is the physically right
  side of the convention pair: an unflanged tailpipe end radiates into full
  space with low-ka radiation resistance R = (ka)^2/4 (physics.
  radiation_impedance_norm), and the 4*pi far pressure follows from acoustic
  power W as p_rms^2 = rho_amb c_amb W / (4 pi r^2).  The old 2*pi "half
  space" form belongs to a flanged piston in an infinite baffle
  (R = (ka)^2/2, power into a hemisphere) and was inconsistent with the
  unflanged pipe and with the explicit ground-image term already applied to
  the tones.  Broadband contributions from the 4 tips and their image paths
  are incoherent (independent turbulence), so the model power-sums
  |tail_factor|^2 / r^2 over the per-tip observer geometry,
  frequency-weighted by the noise spectrum, instead of applying a constant
  +3 dB offset.  That makes the level scale with mic position (distance and
  offset), ground on/off, and directivity on/off exactly as the tonal path
  does.  At the stock 6000 rpm WOT preset the ground/directivity power gain
  (+4.8 dB) nearly cancels the 4*pi-vs-2*pi and per-tip distance changes
  (-3.0 dB and -2.1 dB to the effective 1.272 m), so the calibrated broadband
  level moves by only -0.31 dB there (94.97 -> 94.66 dB target) while the
  scaling with geometry is now correct.
* The 4*pi-to-pressure conversion does NOT use the pipe radiation reactance
  as a narrowband mouth coupling: W is already the radiated acoustic power
  of the turbulent jet, not an internal node pressure driving a mouth volume
  velocity.  The low-ka unflanged resistance R=(ka)^2/4 is the convention
  that links the tonal monopole factor to this free-space power relation.
* At WOT the broadband is still only ~6 dB under the tonal at 8000 rpm (the
  calibrated gap is 14 dB at 6000): the noise reads as a low roar, not hiss.
* Spectrum: Strouhal-shaped amplitude q/(1+q^2)^2 / (1+(f/8000)^4),
  q = f/f_pk, f_pk clamped to 40-6000 Hz for the filter, band limited below
  25 Hz; no directivity.  The Strouhal peak follows the cycle-mean exit
  velocity (197 Hz at 6000 rpm WOT), not the pulse peak: a pulsed jet's
  broadband noise is emitted over the whole blowdown, and peaking at the
  pulse velocity (493 Hz) put the spectrum on top of the tonal harmonics from
  400 Hz to 6 kHz - audible as "static"/hiss that grew with rpm (the 8th-power
  law makes the broadband loudest at high rpm) and vanished at load = 0.
  With the mean-velocity peak and the (1+q^2)^2 tail (-18 dB/oct in power,
  the 8 kHz ceiling another -24 dB/oct) the noise is a low-frequency roar: at
  6000 rpm WOT the octave bands are below the tonal orders throughout the mid
  and high range (noise 78.6 vs tonal 81.8 dB in 0.4-0.8 kHz; 64.7 vs 77.1 in
  0.8-1.6 kHz; 50.7 vs 58.0 in 1.6-3.2 kHz; 35.1 vs 36.9 in 3.2-6.4 kHz), the
  broadband's A-weighted level drops from 90.0 to 81.4 dBA at 6000 rpm WOT
  (85.4 dBA at 7000) with the overall SPL still calibrated to the measured
  gap (92.5 dB SPL at 6000 rpm WOT), and the A-weighted energy of the mix above 1.5 kHz falls
  to -38.5 dB relative to the total (-19.7 dB before).  See
  tests/test_noise.py::test_broadband_high_frequency_roll_off and
  test_broadband_does_not_dominate_mid_high_bands.
* The calibration is a short-time RMS match to the p_rms envelope (see
  flow_noise), so the rendered level follows the target for any render
  length >= ~0.2 s; shorter renders shorten the calibration block further.
"""
from __future__ import annotations

import numpy as np

from . import physics as ph
from .sweep import FrameData

PULSE_FACTOR = 2.5      # peak / mean exit velocity of a pulsed exhaust jet
STROUHAL = 0.2          # f_peak = St * U_mean / D  (free jet mixing noise)
SHAPE_POW = 2.0         # amplitude (1 + q^2)^-p  -> power ~ q^-6, -18 dB/oct above f_pk
F_HI_HZ = 8000.0        # radiation ceiling: amplitude /(1 + (f/F_HI)^4), -24 dB/oct above it


def noise_shape_amplitude(f, f_pk):
    """Amplitude shaping filter of the broadband noise, at one f_pk.

    Rises ~ f below f_pk, peaks at f_pk, then falls as q^-3 in amplitude
    (q = f/f_pk, -18 dB/oct in power) with a 4th-order ceiling at F_HI_HZ.
    Zero below 25 Hz.  f_pk is clamped to (40, 6000) Hz.  Mirrored by
    audio.noise_shape_power and the studio's noiseShapePower.
    """
    f = np.asarray(f, float)
    fp = min(max(float(f_pk), 40.0), 6000.0)
    q = f / max(fp, 1.0)
    a = q / (1.0 + q ** 2) ** SHAPE_POW / (1.0 + (f / F_HI_HZ) ** 4)
    return np.where(f < 25.0, 0.0, a)


# 1/3-octave band centres used both for the broadband A-weighting (audio.py)
# and for power-averaging the radiation factor over the noise spectrum.
NOISE_BANDS = (25.0, 31.5, 40.0, 50.0, 63.0, 80.0, 100.0, 125.0, 160.0, 200.0,
               250.0, 315.0, 400.0, 500.0, 630.0, 800.0, 1000.0, 1250.0,
               1600.0, 2000.0, 2500.0, 3150.0, 4000.0, 5000.0, 6300.0, 8000.0,
               10000.0, 12500.0, 16000.0, 20000.0)


def _shape_power(f, f_pk):
    """Vectorised ``noise_shape_amplitude(f, f_pk)**2`` over an f_pk array."""
    f = np.asarray(f, float)
    fp = np.clip(np.asarray(f_pk, float), 40.0, 6000.0)
    q = f / np.maximum(fp, 1.0)
    a = q / (1.0 + q ** 2) ** SHAPE_POW / (1.0 + (f / F_HI_HZ) ** 4)
    return np.where(f < 25.0, 0.0, a * a)


def _band_power_weights(f_pk):
    """Noise power per 1/3-octave band, shape (len(f_pk), len(NOISE_BANDS)).

    Same 5-point integration across each band (k = 2^(1/6)) that
    audio.noise_aweight_offset uses, so the spectral weighting is consistent
    with the A-weighted level.  Overall normalisation cancels in the factor.
    """
    f_pk = np.atleast_1d(np.asarray(f_pk, float))
    centers = np.asarray(NOISE_BANDS, float)
    k = 2.0 ** (1.0 / 6.0)
    wgt = np.zeros((f_pk.size, centers.size))
    for bi, fc in enumerate(centers):
        lo, hi = fc / k, fc * k
        fpts = lo * (hi / lo) ** (np.arange(5) / 4.0)
        acc = np.zeros(f_pk.size)
        for ff in fpts:
            acc += _shape_power(ff, f_pk)
        wgt[:, bi] = acc / 5.0 * (hi - lo)
    return wgt


def _tail_observers(sim: dict, tp: dict):
    """Per-tip observer geometry, identical to geometry.build_network's tail list.

    geometry._tail_geom is nested inside build_network, so this repeats the
    exact closed form (same defaults and same two entries per tip: the physical
    bank at +y and the mirrored bank at -y).  tests/test_noise.py checks these
    distances against geometry.build_network so the two cannot drift silently.
    """
    mic = sim.get("mic", {}) or {}
    d_mic = float(mic.get("dist", 1.0))
    y_mic = float(mic.get("offset", 0.0))
    z_mic = float(mic.get("height", 0.35))
    n_tips = int(tp.get("n_per_side", 1))
    y_tips = float(tp.get("y_tip", 0.35))
    z_tip = float(tp.get("z_tip", z_mic))
    pitch = float(tp.get("y_pitch", 0.12))
    diam = float(tp.get("tip_d", tp.get("d", 60.0))) * 1e-3

    def geom(y_src):
        dy = y_src - y_mic
        dz = z_tip - z_mic
        up = z_tip + z_mic
        r1 = float(np.sqrt(d_mic ** 2 + dy ** 2 + dz ** 2))
        r2 = float(np.sqrt(d_mic ** 2 + dy ** 2 + up ** 2))
        return {"r": r1, "r2": r2, "cos_g": float(up / r2),
                "cos_d1": float(d_mic / r1), "cos_d2": float(d_mic / r2)}

    out = []
    for i in range(n_tips):
        y_i = y_tips + (i - (n_tips - 1) / 2.0) * pitch
        out.append(dict(diam=diam, side=+1, rad=True, y=y_i, **geom(y_i)))
        out.append(dict(diam=diam, side=-1, rad=False, y=y_i, **geom(-y_i)))
    return out


def broadband_radiation_factor(sim: dict, tp: dict, f_pk, c_amb: float | None = None):
    """Spectral power-average of |tail_factor|^2 / r^2 over the broadband tips.

    Returns F (one value per f_pk entry) such that

        p_rms^2 = rho_amb c_amb W / (4 pi) * F

    where F = mean_j( <|ext_j(f)|^2>_noise / r_j^2 ), j over the physical tips
    (both banks), and the angle brackets are the noise-spectrum power average
    over NOISE_BANDS.  Both the free-field 4*pi monopole and exterior.tail_factor
    are the conventions of network.tail_far_field_factor, so the broadband
    level inherits the tonal observer geometry, distance, ground image and
    mouth directivity instead of a hard-coded 2*pi/r_mic.
    """
    from . import exterior as ext

    obs = _tail_observers(sim, tp)
    if not obs:
        return np.zeros_like(np.atleast_1d(np.asarray(f_pk, float)))
    if c_amb is None:
        T_amb = float(sim.get("T_amb_K", ph.T_AMB))
        c_amb = float(np.sqrt(ph.GAMMA * ph.R_AIR * T_amb))
    centers = np.asarray(NOISE_BANDS, float)
    ext2 = np.empty((len(obs), centers.size))
    for j, t in enumerate(obs):
        e = ext.tail_factor(centers, t, sim, c_amb)
        ext2[j] = np.abs(e) ** 2
    wgt = _band_power_weights(f_pk)
    r2 = np.array([max(float(t["r"]), 1e-6) ** 2 for t in obs])
    m = ext2 / r2[:, None]
    f = (wgt @ m.T) / np.maximum(wgt.sum(axis=1), 1e-30)[:, None]
    return f.mean(axis=1)


def _exhaust_path_length(ex: dict) -> float:
    """Approximate gas path length [m] from the port to the tip."""
    MM = 1e-3
    L = 0.0
    hd = ex.get("header", {})
    raw = hd.get("primary_L", 0.0)
    if isinstance(raw, (list, tuple)):
        # per-primary runner lengths (Branch 4 asymmetry): the downstream path
        # starts at the longest runner, same as geometry.build_network.
        L += (max(float(x) for x in raw) if len(raw) else 0.0) * MM
    else:
        L += float(raw) * MM
    L += hd.get("collector_L", 0.0) * MM
    for k in ("cat", "section1", "mid_front", "resonator", "mid_rear"):
        c = ex.get(k, {})
        if c.get("L", 0.0) > 0 and not (k == "cat" and not c.get("enabled", True)
                                        ) and not (k == "resonator" and not c.get("enabled", True)):
            L += c["L"] * MM
    mu = ex.get("muffler", {})
    if mu.get("enabled", True):
        L += mu.get("L", 0.0) * MM
    tp = ex.get("tailpipe", {})
    L += tp.get("L", 0.0) * MM
    return L


def flow_state(fd: FrameData, params: dict):
    """Per-frame jet state at the tip exit: (Urms_exit, T_tip, rho_tip, c_tip,
    area_total, D_tip, p_rms_target)."""
    ex = params["exhaust"]
    sim = params.get("sim", {})
    tp = ex.get("tailpipe", {})
    d_tip = tp.get("d", 60.0) * 1e-3
    n_tips_total = int(tp.get("n_per_side", 1)) * 2
    A_tot = n_tips_total * np.pi * d_tip ** 2 / 4.0
    x_tot = _exhaust_path_length(ex)
    T_amb = float(sim.get("T_amb_K", ph.T_AMB))

    # cooling length per frame (same law as geometry.cooling_length)
    L0 = float(sim.get("L_cool_m", 4.0))
    ref = float(sim.get("L_cool_mdot_ref", 0.22))
    gain = float(sim.get("L_cool_flow_gain", 0.9))
    ratio = np.maximum(fd.mdot_bank, 0.01) / max(ref, 1e-6)
    L_cool = L0 * np.clip(1.0 + gain * (ratio - 1.0), 0.25, 2.5)
    # wall-temperature floor, same law as geometry.OpPoint.T
    Tw = T_amb + float(sim.get("T_wall_frac", 0.0)) * (fd.T_port - T_amb)
    T_tip = Tw + (fd.T_port - Tw) * np.exp(-x_tot / np.maximum(L_cool, 0.1))
    rho_tip = ph.P_ATM / (ph.R_AIR * T_tip)
    c_tip = np.sqrt(ph.GAMMA * ph.R_AIR * T_tip)

    mdot_tot = 2.0 * fd.mdot_bank                      # both banks
    U_mean = mdot_tot / (rho_tip * A_tot)
    U_pk = PULSE_FACTOR * U_mean
    K = float(sim.get("noise_k", 0.0075)) * 10 ** (float(sim.get("noise_gain_db", 0.0)) / 10.0)
    W = K * rho_tip * U_pk ** 8 * d_tip ** 2 / c_tip ** 5
    T_amb = float(sim.get("T_amb_K", ph.T_AMB))
    rho_amb = ph.P_ATM / (ph.R_AIR * T_amb)
    c_amb = float(np.sqrt(ph.GAMMA * ph.R_AIR * T_amb))
    # Broadband mixing noise is emitted by the quasi-steady turbulent jet over
    # the whole cycle, so its Strouhal peak follows the cycle-mean exit velocity
    # (the pulsation factor is already carried by the U_pk^8 power law above);
    # scaling f_pk with U_pk instead put the peak at ~500 Hz at 6000 rpm WOT,
    # i.e. right in the 0.5-1.5 kHz hiss region (see the module docstring).
    f_pk = STROUHAL * U_mean / d_tip
    # Free-field 4*pi monopole at each tip's observer distance, with the same
    # exterior.tail_factor (ground image + directivity) power-averaged over the
    # noise spectrum and incoherently summed over the tips (review finding C).
    rad_f = broadband_radiation_factor(sim, tp, f_pk, c_amb=c_amb)
    p_rms = np.sqrt(np.maximum(rho_amb * c_amb * W / (4 * np.pi) * rad_f, 0.0))
    return dict(U=U_mean, T_tip=T_tip, rho=rho_tip, c=c_tip, A=A_tot, D=d_tip,
                p_rms=p_rms, f_pk=f_pk, rad_factor=rad_f)


def pulse_modulation(fd: FrameData, fs: int, n_samp: int, exponent: float = 1.0):
    """Instantaneous blowdown mass-flow modulation waveform (or None).

    The frame-level Lighthill p_rms already assumes a pulsed exit velocity
    (U_pk = PULSE_FACTOR * U_mean), but as a *stationary* noise it has no
    pulse-synchronous structure.  A real pulsed exhaust jet is loud during
    blowdown and quieter between pulses: the noise amplitude scales with the
    instantaneous velocity, p_rms ~ U^4 ~ mdot^4 for a free jet (Lighthill), so
    the amplitude modulation is

        mod(t) = p(t)^exponent / rms(p^exponent)

    where p(t) is the normalised instantaneous exhaust mass flow over one firing
    interval (mean 1, FrameData.flow_pulse) sampled at the tonal phase
    n_cyl * Phi(t)/(2 pi) with the same integrated cycle phase synthesize()
    uses.  exponent = 1 (default) -> amplitude ~ mdot, power ~ mdot^2, the literal
    "modulate by the instantaneous mass-flow rate" of the roadmap; exponent = 2
    -> amplitude ~ mdot^2 (power ~ mdot^4, Lighthill free-jet scaling) is also
    available as sim.noise_pulse_exp.  rms(mod) = 1, so the mean broadband power
    (the calibrated level) is unchanged.
    """
    if fd.flow_pulse is None or fd.flow_reps <= 0.0:
        return None
    ts = np.arange(int(n_samp)) / fs
    fcyc = np.interp(ts, fd.t, fd.f_cycle)
    cph = np.cumsum(fcyc) / fs
    cph -= cph[0]                       # cycle phase, same origin as synthesize
    ph = np.mod(fd.flow_reps * cph, 1.0)
    Mp = fd.flow_pulse.shape[1]
    if Mp < 2:
        return None
    x = ph * Mp
    k0 = np.floor(x).astype(np.int64) % Mp
    frac = x - np.floor(x)
    i_fr = np.clip(np.searchsorted(fd.t, ts, side="right") - 1, 0, len(fd.t) - 1)
    p = (fd.flow_pulse[i_fr, k0] * (1.0 - frac)
         + fd.flow_pulse[i_fr, (k0 + 1) % Mp] * frac)
    mod = np.maximum(p, 1e-6) ** float(exponent)
    rms = float(np.sqrt(np.mean(mod ** 2)))
    if rms <= 0.0:
        return None
    return mod / rms


def flow_noise(fd: FrameData, params: dict, fs: int = 48000, seed: int = 7):
    """Render the broadband noise signal [Pa] with the same length as the
    schedule.  Returns (signal, info)."""
    st = flow_state(fd, params)
    n_samp = int(round(float(fd.t[-1]) * fs)) + 1
    if np.max(st["p_rms"]) <= 0:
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
        # spectral shape: rises ~ f, peaks at f_pk, falls ~ q^-3 in amplitude
        # (-18 dB/oct power) with a 4th-order ceiling at F_HI_HZ.  win = 4096
        # (85 ms, ~12 Hz resolution) so that the WOLA filter can resolve a
        # peak as low as the 40 Hz clamp: with 2048 samples the effective
        # filter smeared energy upward and the rendered A-weighted level
        # overshot the noise_aweight_offset estimate by ~2.5 dB at low f_pk.
        X *= noise_shape_amplitude(freqs, f_pk_fr[k])
        y = np.fft.irfft(X, win) * w
        out[s0:s0 + win] += y
        wsum[s0:s0 + win] += w ** 2

    # take the interior of the overlap-add: in the first/last `win` samples only
    # one frame contributes, wsum -> 0, and dividing by it turns the block edges
    # into a broadband click.  The interior is covered by both frames of every
    # Hann pair, so the normalisation is well conditioned.
    out = out[win:win + n_samp] / np.maximum(wsum[win:win + n_samp], 1e-6)

    # calibrate absolute level: short-time RMS vs the target envelope.
    # The nominal analysis block is 0.15 s; on short renders that leaves fewer
    # than three blocks, so shorten the block until there are enough.  The
    # calibration then always runs, so the level no longer depends on duration.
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
    # apply the ratio as a smooth gain envelope (not a single scalar) so the
    # short-time RMS tracks the target through a ramp; for a steady schedule
    # all ratios are equal and this reduces to a constant scale factor.
    t_s = np.arange(len(out)) / fs
    gain = np.interp(t_s, t_blk, ratio, left=ratio[0], right=ratio[-1])
    out *= gain
    # pulse-synchronous modulation by the instantaneous blowdown mass flow
    # (unit mean square -> the calibrated mean level is untouched)
    sim = params.get("sim", {})
    mod = None
    if sim.get("noise_pulse_mod", True):
        mod = pulse_modulation(fd, fs, len(out), float(sim.get("noise_pulse_exp", 1.0)))
    if mod is not None:
        rms0 = float(np.sqrt(np.mean(out ** 2)))
        out = out * mod
        rms1 = float(np.sqrt(np.mean(out ** 2)))
        if rms0 > 0 and rms1 > 0:
            # the modulation has unit mean square, but one realisation can drift
            # a little because the (narrowband) noise envelope is correlated
            # over the firing period; rescale so the calibrated level exact.
            out *= rms0 / rms1
    st["pulse_mod"] = mod is not None
    st["rms_pa"] = float(np.sqrt(np.mean(out ** 2)))
    st["p_rms_target"] = float(np.sqrt(np.mean(st["p_rms"] ** 2)))

    # Branch 6 (spec 3.6): one extra shaped-noise source for the shell-borne
    # broadband (TBL drive).  Only present when the preset carries sim.shell;
    # it is additive and uses its own RNG stream, so every sim.shell-off render
    # above is bit-identical to Branch 5.
    if ((params or {}).get("sim") or {}).get("shell") is not None:
        from . import shell_vib as _sv
        sh = _sv.flow_noise_shell(fd, params, fs=fs, seed=seed, n_samp=len(out))
        st["shell_pa"] = sh
        st["shell_rms_pa"] = float(np.sqrt(np.mean(sh ** 2)))
        out = out + sh
    return out, st

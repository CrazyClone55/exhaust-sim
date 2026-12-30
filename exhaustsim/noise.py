"""Broadband exhaust flow noise (turbulence / pulsed-jet mixing noise).

The tonal model gives the engine orders only; a real tailpipe also radiates a
broadband roar from the unsteady jet leaving the tips.  This module adds it
with a Lighthill-type scaling

    W = K * rho * U_pk^8 * D^2 / c^5            [W, acoustic power]

evaluated at the tailpipe exit for every schedule frame (U_pk = peak exit
velocity, taken as PULSE_FACTOR x mean), with a Strouhal-shaped spectrum
(f_peak = St * U_pk / D).  The result is a time-varying filtered noise signal
whose short-time RMS follows the frame-by-frame power.

CALIBRATION (BMW E46 M3 stock preset, data/e46m3_stock.json)
* K = sim["noise_k"] = 0.0045 (code default is the same), noise_gain_db = 0.
  Flow state per frame: T_tip from the wall-floor cooling law
  (Tw = T_amb + T_wall_frac (T_port - T_amb), T_wall_frac = 0.85,
  L_cool = 4 m), rho = P_ATM/(R T_tip), U_mean = 2*mdot_bank/(rho*A_tot)
  (both banks, 4 tips of 60 mm), U_pk = 2.5 U_mean (148 m/s at 6000 rpm WOT,
  161 m/s at 7000 rpm WOT), f_pk = 0.2 U_pk/D, half-space radiation at
  r = sim["mic"]["dist"] = 1 m.
* Rendered levels, 1.2 s steady schedule, fs 48 kHz, f_max 7000 Hz
  (spl / dBA at 1 m; broadband is the noise-only signal, total = tonal+noise
  power sum):

      rpm/load    tonal SPL  broadband  total SPL | tonal dBA  bcast dBA  total dBA
      870/0.00        77.3     -77.1       77.3  |      61.3     -79.6       61.3
      3000/0.25       94.6      27.0       94.6  |      79.3      24.7       79.3
      3000/1.00      103.7      64.7      103.8  |      90.3      63.4       90.3
      6000/1.00      107.0      92.8      107.1  |      98.3      92.0       99.2
      7000/1.00      106.5      95.9      106.8  |      99.4      95.2      100.8
      8000/0.00      101.9      28.2      101.9  |      91.3      25.9       91.3
      8000/1.00      103.7      96.8      104.6  |      97.4      96.1       99.8

  So at WOT the broadband sits 14.2 dB below the tonal at 6000 rpm and
  10.6 dB below at 7000 rpm, at idle it is inaudible (total dBA = 61.3,
  unchanged from tonal only), and on the 8000 rpm overrun it is 74 dB below
  the tonal.  The 8th-power velocity law makes the broadband rise 3.4 dB
  from 6000 to 7000 rpm while the tonal stays flat, so a single K cannot
  hold one constant gap across the rev range: at 8000 rpm WOT the broadband
  is only ~7 dB below the tonal, and at part load (3000/0.25) it is 68 dB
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
* No pulse-synchronous modulation: the noise is stationary shaped noise whose
  envelope follows the frame jet state.  Real exhaust broadband noise is
  pulsed at the firing frequency (blow-down bursts), which would add sideband
  structure the model does not reproduce.
* No duct attenuation is applied to the noise: it is assumed generated at the
  tip and radiated as a monopole (W / (2*pi*r^2), ambient rho*c), so the
  muffler/cat only shape the tonal orders.  Upstream turbulence noise that
  the pack absorbs is not modelled.
* Spectrum: Strouhal-shaped q/(1+q^2)^0.75, q = f/f_pk, f_pk clamped to
  40-6000 Hz for the filter, band limited below 25 Hz; no directivity.
* The calibration is a short-time RMS match to the p_rms envelope (see
  flow_noise), so the rendered level follows the target for any render
  length >= ~0.2 s; shorter renders shorten the calibration block further.
"""
from __future__ import annotations

import numpy as np

from . import physics as ph
from .sweep import FrameData

PULSE_FACTOR = 2.5      # peak / mean exit velocity of a pulsed exhaust jet
STROUHAL = 0.2          # f_peak = St * U_pk / D  (free jet mixing noise)


def _exhaust_path_length(ex: dict) -> float:
    """Approximate gas path length [m] from the port to the tip."""
    MM = 1e-3
    L = 0.0
    hd = ex.get("header", {})
    L += hd.get("primary_L", 0.0) * MM + hd.get("collector_L", 0.0) * MM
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
    K = float(sim.get("noise_k", 0.0045)) * 10 ** (float(sim.get("noise_gain_db", 0.0)) / 10.0)
    W = K * rho_tip * U_pk ** 8 * d_tip ** 2 / c_tip ** 5
    r_mic = float(sim.get("mic", {}).get("dist", 1.0))
    r_mic = max(r_mic, 0.3)
    T_amb = float(sim.get("T_amb_K", ph.T_AMB))
    rho_amb = ph.P_ATM / (ph.R_AIR * T_amb)
    c_amb = float(np.sqrt(ph.GAMMA * ph.R_AIR * T_amb))
    # hemisphere-ish radiation: I = W / (2 pi r^2), p = sqrt(rho c I)
    p_rms = np.sqrt(np.maximum(rho_amb * c_amb * W / (2 * np.pi * r_mic ** 2), 0.0))
    f_pk = STROUHAL * U_pk / d_tip
    return dict(U=U_mean, T_tip=T_tip, rho=rho_tip, c=c_tip, A=A_tot, D=d_tip,
                p_rms=p_rms, f_pk=f_pk)


def flow_noise(fd: FrameData, params: dict, fs: int = 48000, seed: int = 7):
    """Render the broadband noise signal [Pa] with the same length as the
    schedule.  Returns (signal, info)."""
    st = flow_state(fd, params)
    n_samp = int(round(float(fd.t[-1]) * fs)) + 1
    if np.max(st["p_rms"]) <= 0:
        return np.zeros(n_samp), st

    rng = np.random.default_rng(seed)
    win = 2048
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
        # spectral shape: rises ~ f, peaks at f_pk, falls ~ f^-1.5 in amplitude
        q = freqs / max(f_pk_fr[k], 1.0)
        shape = q / (1.0 + q ** 2) ** 0.75
        shape[freqs < 25.0] = 0.0
        X *= shape
        y = np.fft.irfft(X, win) * w
        out[s0:s0 + win] += y
        wsum[s0:s0 + win] += w ** 2

    out /= np.maximum(wsum, 1e-6)
    out = out[:n_samp]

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
    st["rms_pa"] = float(np.sqrt(np.mean(out ** 2)))
    st["p_rms_target"] = float(np.sqrt(np.mean(st["p_rms"] ** 2)))
    return out, st

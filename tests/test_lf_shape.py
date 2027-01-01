"""Low-frequency (n3 / n9 / n15) order structure: bank sum, transmission, floor.

The measured SwRI order-tracked spectra (749.3 rpm 100 % load, 683.7 rpm 75 %)
carry the odd 1.5x family (k = 3, 9, 15, 21 -> 1.5x, 4.5x, 7.5x, 10.5x rev) at
-22.3 ... -15.3 dB rel. firing (100 %) and -9.8 ... -13.2 dB (75 %), i.e. the
3rd-order content is only 10-19 dB below the firing order.  The stock model
put them 30-35 dB below.  These tests pin the attribution:

  1. the measured lines are above the measurement floor, so the criterion is a
     real target (narrowband digitisation of panel B + the deck's octave bands);
  2. the symmetric (monopole) channel has no low-frequency roll-off: |G_sym|
     rises ~6 dB/oct as a monopole must, so the transmission/radiation chain is
     not the culprit;
  3. the antisymmetric channel is suppressed at low frequency by a physical
     shunt: the H-pipe stub (Z_stub ~ 1/wC), roughly -43 dB at 18.7 Hz;
  4. the measured 1.5x series follows the *symmetric* channel with a single
     constant offset (residual ~3 dB), not the antisymmetric one (~16 dB), so
     the deficit was the modal weight, not the network;
  5. the modal weight was hard-wired to the perfectly symmetric banks
     (w_sym = 0.5(1+e) -> exactly 0 on k % 6 == 3), which discards the
     symmetric residual 0.5*(S_A + S_B) of any source asymmetry.  The bank sum
     is now the explicit two-bank phasor sum and reduces to the old formula to
     machine precision when the banks are symmetric (all shipped presets).

The three low-frequency shape gates (monopole slope, can+tailpipe pole slope,
1.5x series reachability) were xfail under the single Delany-Bazley packing law
and are active again under the two-regime packing law of
exhaustsim/physics.py::packing_attenuation (lumped sleeve resistance x cavity
compliance below 86 Hz, DB plane-wave above).

Run: python3 -m pytest -q tests/test_lf_shape.py
"""
import copy
import json
import pathlib

import numpy as np
import pytest

from exhaustsim import report, sweep
from exhaustsim.geometry import OpPoint, build_network, cooling_length
from exhaustsim.network import compute_response
import exhaustsim.physics as ph
from exhaustsim.source import bank_source
from exhaustsim.sweep import engine_from_dict

ROOT = pathlib.Path(__file__).resolve().parents[1]
STOCK = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
# symmetric-bank identities: undo the Branch 5 +-20 mm primary spread here
# (the asymmetric effect has its own test in test_half_orders.py)
STOCK["exhaust"]["header"]["primary_L"] = 316.0
STOCK["exhaust"]["header"].pop("primary_spread_mm", None)

# --- digitised measurement side -------------------------------------------
# Panel B (0-300 Hz narrowband, 1.454 Hz bins) of the SwRI inline-6 report,
# load 100 %: order levels (dB) and the local inter-line troughs around each
# 1.5x line.  docs/spectral_validation.md section "Measurement floor".
MEAS_100 = {3: 87.58, 6: 109.91, 9: 89.97, 12: 98.13, 15: 91.57, 18: 96.67,
            21: 94.63, 24: 95.84}
MEAS_75 = {3: 88.23, 6: 98.03, 9: 84.86, 12: 99.31, 15: 88.87, 18: 100.88}
# Panel B digitisation (scratch/nb_100pct.csv, nb_75pct.csv): the lowest
# digitised level within +-4.5 Hz of each 1.5x line (the inter-line trough).
TROUGH_100 = {3: 65.5, 9: 67.7, 15: 79.8, 21: 80.3}    # dB, local trough
TROUGH_75 = {3: 68.3, 9: 64.8, 15: 73.1}
OCT_BG = {63: 76.1, 125: 73.9, 250: 72.2}               # deck 1/1-oct background

DB = lambda x: 20.0 * np.log10(np.maximum(np.abs(x), 1e-300))


def _preset(**mods):
    p = copy.deepcopy(STOCK)
    # these tests pin the source/network algebra against free-field references
    # (G from compute_response without a sim block), so the Branch-3 radiation
    # terms are switched off here; the exterior/intake behaviour has its own
    # tests in test_exterior.py / test_intake.py / test_branch3_acceptance.py.
    for blk in ("ground", "directivity", "intake"):
        if blk in p["sim"]:
            p["sim"][blk]["on"] = False
    # ... and the Upgrade 3 block-radiation path (default ON, radiates crank
    # orders through the non-uniform block modes): tests/test_mechanics.py.
    p["sim"].setdefault("mech_nvh", {})["on"] = False
    for path, val in mods.items():
        d = p
        keys = path.split(".")
        for k in keys[:-1]:
            d = d[k]
        d[keys[-1]] = val
    return p


def _op(p, eng, rpm, load):
    src = bank_source(eng, rpm, load)
    sim = p["sim"]
    return OpPoint(rpm=rpm, load=load, mdot_bank=src["mdot_bank"],
                   T_port=src["T_port"], T_amb=sim.get("T_amb_K", ph.T_AMB),
                   L_cool=cooling_length(sim, src["mdot_bank"]),
                   wall_frac=float(sim.get("T_wall_frac", 0.0))), src


def _channels(p, rpm, load, nmax):
    """|G_sym(n)|, |G_anti(n)| per order (unit single-bank source), dB."""
    eng = engine_from_dict(p["engine"])
    op, src = _op(p, eng, rpm, load)
    ns = np.arange(1, nmax + 1)
    f = ns * rpm / 120.0
    out = {}
    for mode in ("sym", "anti"):
        net, sn, tl, meta = build_network(p, op, mode=mode)
        H = compute_response(net, f, sn, tl, grounded=meta["grounded"])
        signs = np.ones(len(tl)) if mode == "sym" else np.array([t["side"] for t in tl])
        out[mode] = (H.mean(axis=1) * signs).sum(axis=1)
    return ns, f, out


# --- 1. the measured lines are above the floor -----------------------------
@pytest.mark.parametrize("load,meas,trough", [
    (1.0, MEAS_100, TROUGH_100), (0.75, MEAS_75, TROUGH_75),
])
def test_measured_1p5x_lines_are_above_the_floor(load, meas, trough):
    for k, ft in trough.items():
        margin = meas[k] - ft
        assert margin > 10.0, f"k={k}: only {margin:.1f} dB above the local trough"
        # ... and above the broadband octave background (63 Hz band) at that freq
        assert meas[k] - OCT_BG[63] > 8.0


def test_measured_series_is_flat_in_order():
    """A pure timing scatter would fall ~n; the measured family is flat, i.e.
    the S1 asymmetry is amplitude-like (constant T_sym on k % 6 == 3)."""
    ks = [3, 9, 15, 21]
    s = np.array([MEAS_100[k] - MEAS_100[6] for k in ks])
    assert np.ptp(s) < 8.0, s


# --- 2./3. transmission: monopole slope, H-pipe shunt ----------------------
def test_symmetric_channel_has_monopole_low_frequency_slope():
    # The claim is about the transmission/radiation chain (docs/
    # resonance_100hz_analysis.md), so evaluate it on the non-topology fallback
    # build: the Branch 5 cavity topology adds the can + tailpipe Helmholtz pole
    # (below, measured at ~37.5 Hz), and below a shunt compliance a flow-source
    # channel rises 12 dB/oct, which is geometry, not a chain defect.
    p = _preset()
    for comp in ("resonator", "muffler"):
        p["exhaust"][comp].pop("topology", None)
    ns, f, G = _channels(p, 749.3, 1.0, 24)
    s = DB(G["sym"])
    # |G_sym| ~ w (monopole far field at fixed volume velocity): 5.9-8 dB/oct.
    # The window ends *on* the peak (the fallback build peaks at 31 Hz and turns
    # over by 37.5 Hz), so this two-octave average tracks the peak position as
    # much as the monopole rise: 5.45 dB/oct at the legacy source's WOT port
    # temperature, 4.92 dB/oct once the 0-D cylinder sets it (749.3 rpm WOT,
    # T_port 992 K, x_res 0.093 -> eta 0.357; the resonance shifts ~2 % down).
    # The bound is a no-roll-off check, not a slope calibration: 4.5-9.5.
    slope = (s[5] - s[2]) / np.log2(f[5] / f[2])
    assert 4.5 < slope < 9.5, f"{slope:.1f} dB/oct over {f[2]:.1f}-{f[5]:.1f} Hz"


def test_topology_adds_the_can_tailpipe_helmholtz_pole():
    ns, f, G = _channels(_preset(), 749.3, 1.0, 24)
    s = DB(G["sym"])
    i_pk = 2 + int(np.argmax(s[2:9]))
    assert 30.0 < f[i_pk] < 45.0, f"can+tailpipe pole at {f[i_pk]:.1f} Hz"
    slope = (s[5] - s[2]) / np.log2(f[5] / f[2])
    assert 10.5 < slope < 14.0, (
        f"below the pole the flow source works into the cavity compliance: "
        f"{slope:.1f} dB/oct (want ~12)")


def test_hpipe_stub_shunts_the_antisymmetric_channel_at_n3():
    p_on = _preset()
    p_off = _preset(**{"exhaust.hpipe.enabled": False})
    _, _, Gon = _channels(p_on, 749.3, 1.0, 6)
    _, _, Goff = _channels(p_off, 749.3, 1.0, 6)
    # stub Z = 1/(jwC): at 18.7 Hz the tee costs the anti channel > 30 dB,
    # while the symmetric channel is barely touched.
    assert DB(Gon["anti"][2]) - DB(Goff["anti"][2]) < -30.0
    assert abs(DB(Gon["sym"][2]) - DB(Goff["sym"][2])) < 1.0


# --- 4. the measured series tracks the symmetric channel -------------------
def test_measured_1p5x_series_matches_the_symmetric_channel_shape():
    p = _preset()
    ns, f, G = _channels(p, 749.3, 1.0, 21)
    ks = [3, 9, 15, 21]
    meas = np.array([MEAS_100[k] - MEAS_100[6] for k in ks])
    off_sym = np.mean(meas - DB(G["sym"])[np.array(ks) - 1])
    off_anti = np.mean(meas - DB(G["anti"])[np.array(ks) - 1])
    res_sym = float(np.std(meas - DB(G["sym"])[np.array(ks) - 1]))
    res_anti = float(np.std(meas - DB(G["anti"])[np.array(ks) - 1]))
    assert res_sym < 6.0 < res_anti, (res_sym, res_anti)
    # the offset is a source-side asymmetry, not a network term: it is a single
    # constant across orders (whatever the bank-to-bank asymmetry is, its
    # symmetric residue radiates through the monopole channel at |G_sym|)
    assert abs(off_anti - off_sym) > 10.0


# --- 5. the bank sum is exact and reduces to the old blend at d = 0 --------
@pytest.mark.parametrize("rpm,load,nmax", [(749.3, 1.0, 24), (6000.0, 1.0, 40)])
def test_two_bank_sum_reduces_to_the_ideal_interleave(rpm, load, nmax):
    p = _preset()
    eng = engine_from_dict(p["engine"])
    A = sweep._frame_transfer_single(p, eng, rpm, load, nmax)
    _, _, G = _channels(p, rpm, load, nmax)
    src = bank_source(eng, rpm, load)
    ns = np.arange(1, nmax + 1)
    e = np.exp(-1j * ns * np.pi / 3.0)          # bank B = 120 deg crank from A
    SA = np.where(ns % 3 == 0, 3.0, 0.0)        # perfectly symmetric banks
    SB = SA * e
    UA = np.asarray(src["U_single"])[1:nmax + 1]
    ref = UA * (0.5 * (SA + SB) * G["sym"] + 0.5 * (SA - SB) * G["anti"])
    scale = np.max(np.abs(ref))
    assert np.max(np.abs(A[1:nmax + 1] - ref)) / scale < 1e-6


def test_bank_sum_keeps_the_symmetric_residual_of_a_source_asymmetry():
    """Old form: w_sym = 0.5(1+e) -> |w_sym| = 0 on k % 6 == 3 whatever the
    source does.  New form: 0.5*(S_A + S_B) is non-zero once the banks differ."""
    eng = engine_from_dict(_preset(**{"engine.firing_dispersion_deg": 9.7})["engine"])
    src = bank_source(eng, 749.3, 1.0)
    ns = np.arange(1, 25)
    pa = np.exp(-1j * 2 * np.pi * np.outer(ns, src["tdc_deg"]) / 720.0)
    pb = np.exp(-1j * 2 * np.pi * np.outer(ns, src["tdc_b_deg"]) / 720.0)
    if src.get("cyl_amp") is not None:
        pa = pa * np.asarray(src["cyl_amp"])[None, :]
        pb = pb * np.asarray(src["cyl_amp_b"])[None, :]
    SA, SB = pa.sum(1), pb.sum(1)
    odd3 = np.array([3, 9, 15, 21]) - 1
    assert np.all(np.abs(SA[odd3]) > 0.05)            # in-bank asymmetry
    w_sym = 0.5 * (SA + SB)
    assert np.all(np.abs(w_sym[odd3]) > 0.02)
    # and it is not the old approximation: |0.5(1+e) SA| differs by > 30 %
    ratio = np.abs(w_sym[odd3]) / np.abs(0.5 * (1 + np.exp(-1j * ns[odd3] * np.pi / 3)) * SA[odd3])
    assert np.all(np.abs(ratio - 1.0) > 0.3), ratio


def test_1p5x_series_is_reachable_once_the_bank_sum_is_exact():
    """With the exact bank sum the existing source knobs reach the measured
    1.5x series (rms <= 6 dB) at the measured half-order population."""
    p = _preset(**{"engine.firing_dispersion_deg": 2.0,
                   "engine.firing_dispersion_amp": 0.9})
    eng = engine_from_dict(p["engine"])
    _fc, nmax, g = report.harmonics(p, eng, 749.3, 1.0, fmax=4000.0)
    ks = [3, 9, 15, 21]
    model = np.array([DB(g[k]) - DB(g[6]) for k in ks])
    meas = np.array([MEAS_100[k] - MEAS_100[6] for k in ks])
    assert float(np.sqrt(np.mean((model - meas) ** 2))) <= 6.0, (model, meas)

"""Packing-loss frequency law covers the full audio range.

The perforated-tube can loss was calibrated on the firing-order balance at
300 Hz (1.1 Np/m) and 400 Hz (1.6 Np/m) [docs/recalibration.md].  Extrapolated
as a single f^1.2 power that becomes ~50 dB one-way at 1 kHz and ~115 dB at
2 kHz and flattens the octave spectrum to -50 dB/oct.  Above the knee the law
now switches to the Delany-Bazley fibrous-absorber scaling alpha ~ f^0.4.
"""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from exhaustsim import physics as ph


def test_low_frequency_calibration_preserved():
    la, lp = 4.8, 1.2
    for f, want in ((300.0, 1.1), (400.0, 1.6)):
        got = float(ph.packing_attenuation(f, la, lp))
        assert abs(got - want) < 0.05, (f, got, want)


def test_continuous_at_knee():
    la, lp = 4.8, 1.2
    fk = ph.LOSS_KNEE_HZ
    lo = float(ph.packing_attenuation(fk * (1 - 1e-9), la, lp))
    hi = float(ph.packing_attenuation(fk * (1 + 1e-9), la, lp))
    assert abs(hi - lo) < 1e-3


def test_high_frequency_is_delany_bazley():
    la, lp = 4.8, 1.2
    a1 = float(ph.packing_attenuation(1000.0, la, lp))
    a2 = float(ph.packing_attenuation(2000.0, la, lp))
    assert abs(np.log2(a2 / a1) - ph.LOSS_P_HI) < 1e-6
    assert ph.LOSS_P_HI == 0.4


def test_stock_can_loss_is_physical():
    p = json.load(open(ROOT / "data" / "e46m3_stock.json"))
    st = p["exhaust"]["muffler"]["stages"][0]
    la, lp = st["loss_a"], st["loss_p"]
    a1k = float(ph.packing_attenuation(1000.0, la, lp))
    a2k = float(ph.packing_attenuation(2000.0, la, lp))
    # alpha in Np/m; the 1.2 m can is the full muffler length (2 x 0.6 m)
    assert a1k < 4.0, a1k
    assert a2k < 4.0, a2k
    assert 20 * np.log10(np.e) * a2k * 1.2 < 40.0   # < 40 dB one-way at 2 kHz

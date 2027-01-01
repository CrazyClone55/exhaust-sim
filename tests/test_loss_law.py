"""Packing-loss frequency law covers the full audio range.

The packing attenuation is a single Delany-Bazley fibrous-absorber power law
alpha(f) = loss_a * (f / 1 kHz) ** 0.405 [literature] (Delany & Bazley 1970:
Im(k_c) ~ f^(1 - 0.595)).  The old two-slope fit below/above a 400 Hz knee
used a 1.2 low-frequency exponent fitted to the legacy staged-can model; on
the Branch 5 topology that left the packed cavity nearly lossless at 150 Hz
and produced the 149.5 Hz whole-line pole (docs/recalibration.md).  `loss_p`,
`f_knee` and the knee remain accepted for backwards compatibility but are
ignored; the stock packing amplitude was refitted to the measured 6000 rpm
WOT anchor for the new law.
"""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from exhaustsim import physics as ph


def test_single_power_law_all_frequencies():
    la = 4.8
    for f in (60.0, 150.0, 300.0, 400.0, 1000.0, 2000.0, 4000.0):
        got = float(ph.packing_attenuation(f, la))
        want = la * (f / 1000.0) ** ph.LOSS_P_HI
        assert abs(got - want) < 1e-12, (f, got, want)


def test_exponent_is_delany_bazley_literature():
    la, lp = 4.8, 1.2
    a1 = float(ph.packing_attenuation(1000.0, la, lp))
    a2 = float(ph.packing_attenuation(2000.0, la, lp))
    assert abs(np.log2(a2 / a1) - ph.LOSS_P_HI) < 1e-6
    assert abs(ph.LOSS_P_HI - (1.0 - 0.595)) < 1e-12


def test_deprecated_knee_and_loss_p_are_ignored():
    # no discontinuity at the retired knee and no dependence on loss_p/f_knee
    fk = ph.LOSS_KNEE_HZ
    lo = float(ph.packing_attenuation(fk * (1 - 1e-9), 4.8, 1.2))
    hi = float(ph.packing_attenuation(fk * (1 + 1e-9), 4.8, 1.2))
    assert abs(hi - lo) < 1e-3
    assert float(ph.packing_attenuation(150.0, 4.8, 1.2, fk)) == \
        float(ph.packing_attenuation(150.0, 4.8, 0.1, 900.0))


def test_stock_can_loss_is_physical():
    p = json.load(open(ROOT / "data" / "e46m3_stock.json"))
    st = p["exhaust"]["muffler"]["stages"][0]
    la = st["loss_a"]
    a1k = float(ph.packing_attenuation(1000.0, la, st["loss_p"]))
    a2k = float(ph.packing_attenuation(2000.0, la, st["loss_p"]))
    # alpha in Np/m; the 1.2 m can is the full muffler length (2 x 0.6 m)
    assert a1k < 4.0, a1k
    assert a2k < 4.0, a2k
    assert 20 * np.log10(np.e) * a2k * 1.2 < 40.0   # < 40 dB one-way at 2 kHz

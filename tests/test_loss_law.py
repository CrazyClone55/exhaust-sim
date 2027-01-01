"""Packing-loss frequency law: two regimes, one physical split.

The packed cavity of the Branch 5 topology is a dead-end cavity branch, not a
through duct.  Above the regime knee the sleeve is a dissipative absorber and
the attenuation is the Delany-Bazley fibrous-absorber plane-wave scaling
alpha(f) = loss_a * (f / 1 kHz) ** 0.405 [literature] (Delany & Bazley 1970:
Im(k_c) ~ f^(1 - 0.595)).  Below the knee the cavity stub is a lumped volume
and its dissipation is set by the sleeve's SURFACE RESISTANCE in series with
the cavity compliance: with the same DB medium, Z_s = -j Z_c cot(k_c t) ->
-j (rho0 c0^2 / (w t)) (N/D), so the shunt loss factor is y = Im(N/D) and
alpha = x(f) * w / c with x = (1 - sqrt(1 - 4 y^2)) / (2 y) (exact lumped
equivalence of a shunt resistance across a compliance).  That branch has
alpha ~ f * Im(N/D) ~ f^1.1-1.7, i.e. it gives the 37.5 Hz can+tailpipe pole
back (alpha(37.5 Hz) = 0.18 Np/m vs 0.37 Np/m for the flat DB law) while the
150 Hz level stays at the DB value that damps the 149.5 Hz whole-line pole.

The knee (86 Hz) is fitted to the measured SwRI 749.3 rpm 1.5x order family;
`loss_a` is untouched (the 6000 rpm WOT anchor fit, [fitted]).  `loss_p`,
`f_knee` and the old 400 Hz knee stay accepted for JSON/call-signature
compatibility but are ignored.
"""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from exhaustsim import physics as ph

FK = ph.LOSS_KNEE_LF_HZ


def test_db_branch_above_the_knee():
    la = 1.38
    for f in (FK, 100.0, 150.0, 300.0, 400.0, 1000.0, 2000.0, 4000.0):
        got = float(ph.packing_attenuation(f, la))
        want = la * (f / 1000.0) ** ph.LOSS_P_HI
        assert abs(got - want) < 1e-12, (f, got, want)


def test_knee_is_continuous_and_does_not_depend_on_loss_p():
    lo = float(ph.packing_attenuation(FK * (1 - 1e-9), 1.38, 1.2))
    hi = float(ph.packing_attenuation(FK * (1 + 1e-9), 1.38, 1.2))
    assert abs(hi - lo) < 1e-6, (lo, hi)
    assert float(ph.packing_attenuation(37.5, 4.8, 1.2, 400.0)) == \
        float(ph.packing_attenuation(37.5, 4.8, 0.1, 900.0))


def test_low_frequency_branch_is_the_lumped_sleeve():
    # alpha(f<FK) = alpha(FK) * x(f) f / (x(FK) FK): geometry-free shape from
    # the DB sleeve resistance, anchored to the DB value at the knee.
    la = 1.38
    ak = la * (FK / 1000.0) ** ph.LOSS_P_HI
    for f in (12.0, 20.0, 37.5, 50.0, 70.0):
        xf = float(ph.db_sleeve_reactance(f))
        xk = float(ph.db_sleeve_reactance(FK))
        want = ak * (xf * f) / (xk * FK)
        got = float(ph.packing_attenuation(f, la))
        assert abs(got - want) < 1e-12 * max(1.0, want), (f, got, want)


def test_low_band_is_less_damped_than_the_db_power_law():
    la = 1.38
    for f in (18.7, 37.5, 60.0, 80.0):
        lo = float(ph.packing_attenuation(f, la))
        db = la * (f / 1000.0) ** ph.LOSS_P_HI
        assert lo < db, (f, lo, db)
    # local exponent over the can+tailpipe pole window (18.7-37.5 Hz)
    a = float(ph.packing_attenuation(18.7, la))
    b = float(ph.packing_attenuation(37.5, la))
    p_lo = np.log2(b / a) / np.log2(37.5 / 18.7)
    assert 1.5 < p_lo < 1.9, p_lo
    # and the pole keeps its sharpness: 37.5 Hz stays well below the 150 Hz value
    a150 = float(ph.packing_attenuation(150.0, la))
    assert b / a150 < 0.32, b / a150
    assert 0.17 < b < 0.19, b


def test_monotone_and_positive_over_the_audio_range():
    f = np.geomspace(10.0, 8000.0, 200)
    a = ph.packing_attenuation(f, 1.38)
    assert np.all(np.isfinite(a)) and np.all(a >= 0.0)
    assert np.all(np.diff(a) > 0.0)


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

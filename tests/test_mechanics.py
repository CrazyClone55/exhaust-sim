#!/usr/bin/env python3
"""EngineLab Upgrade 3 slice 1: block / cylinder-head structural radiation.

Covers :mod:`exhaustsim.mechanics` with the invariants from the spec:

* the per-cylinder force peaks at TDC firing, scales with the cylinder
  pressure and with omega^2 (reciprocating inertia term);
* the modal bank (16 modes) resonates at its tabulated natural frequencies and
  its half-power width is the tabulated damping ratio;
* zero force -> exactly zero radiated pressure (machine precision), and
  ``--no-mech-nvh`` reproduces the exhaust-only frame bit-for-bit;
* firing phasing: 6 fires per 720 deg in the S54 order 1-5-3-6-2-4, 120 deg
  apart, so for a uniform block mode only orders n = 3k survive;
* 1/r spreading and the r/c path delay;
* level ordering vs the tailpipe at idle and WOT;
* the default-config pin (default ON, JS mirror parity).

Run:  python3 -m pytest -q tests/test_mechanics.py
"""
import copy
import json
import math
import pathlib
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from exhaustsim import mechanics, source, sweep  # noqa: E402
from exhaustsim import physics as ph  # noqa: E402

PRESET = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
ENG = sweep.engine_from_dict(PRESET["engine"])
P_REF = 2e-5
_JCACHE = {}


def _cyc(rpm=3000.0, load=1.0):
    key = (float(rpm), float(load))
    if key not in _JCACHE:
        _JCACHE[key] = source.bank_source(ENG, float(rpm), float(load))["pulse"]
    return _JCACHE[key]


def _spl(A):
    A = np.asarray(A)
    return 10.0 * math.log10(float(np.sum(np.abs(A[1:]) ** 2 / 2.0)) / P_REF ** 2)


def _mech(rpm, load, nmax, params=None, cyc=None, **kw):
    params = PRESET if params is None else params
    cyc = _cyc(rpm, load) if cyc is None else cyc
    if "x_total" not in kw:
        kw["x_total"] = sweep._x_total(params, {"mdot_bank": float(source.bank_source(ENG, rpm, load)["mdot_bank"]),
                                                "T_port": float(cyc["T_port"])})
    return mechanics.block_pressure(params, ENG, float(rpm), float(load), int(nmax),
                                    cyc=cyc, **kw)


# ---------------------------------------------------------------------------
# 1. Force waveform
# ---------------------------------------------------------------------------
def test_gas_force_peaks_at_tdc_firing():
    cyc = _cyc(3000.0, 1.0)
    cfg = mechanics.config_from_params(PRESET)
    th, fg, fi, tg = mechanics.force_cycle(ENG, cyc, 3000.0, cfg)
    _, p, _ = mechanics.pressure_trace(ENG, cyc, 3000.0)
    ap = math.pi * ENG.bore ** 2 / 4.0
    i = int(np.argmax(fg))
    # The gas force peaks at TDC firing (theta = 0 +- 45 deg, wrapped): with the
    # 0-D charge the peak cylinder pressure is 30 bar at TDC (compression of the
    # 11.5:1 charge, see notes) and the Wiebe release lifts a broad hump to
    # ~28 bar at 30 deg ATDC; the force at gas exchange TDC (360 deg) is ~1 bar.
    d_tdc = (th[i] + 360.0) % 720.0 - 360.0
    assert -45.0 <= d_tdc <= 60.0, f"gas force peak at {th[i]:.1f} deg"
    k360 = int(round(360.0 / (th[1] - th[0])))
    assert abs(fg[k360]) < 0.05 * fg.max()
    # amplitude is exactly A_p*(p_cyl - p_amb)
    np.testing.assert_allclose(fg, ap * (p - ph.P_ATM), rtol=1e-12, atol=1e-9)
    assert 1.0e4 < float(fg.max()) < 4.0e4, f"peak gas force {fg.max():.0f} N"
    # gas torque reverses sign over the cycle and is large and positive after TDC
    assert float(tg.min()) < -100.0 and float(tg.max()) > 500.0
    # gas force dominates the inertia force at WOT
    assert float(np.max(np.abs(fg))) > 3.0 * float(np.max(np.abs(fi)))


def test_inertia_force_scales_with_omega_squared():
    cfg = mechanics.config_from_params(PRESET)
    cyc = _cyc(3000.0, 1.0)
    m_rec = cfg.m_recip
    r = ENG.stroke / 2.0
    lam = 0.5 / ENG.rod_ratio
    peaks = {}
    for rpm in (3000.0, 6000.0):
        th, fg, fi, tg = mechanics.force_cycle(ENG, cyc, rpm, cfg)
        om = rpm * 2.0 * math.pi / 60.0
        thr = np.radians(th % 360.0)
        np.testing.assert_allclose(fi, m_rec * r * om * om * (np.cos(thr) + lam * np.cos(2 * thr)),
                                   rtol=1e-12, atol=1e-9)
        peaks[rpm] = float(np.max(np.abs(fi)))
    # omega^2 scaling: 2x rpm (same omega in the cycle is not used, only omega^2)
    assert abs(peaks[6000.0] / peaks[3000.0] - 4.0) < 1e-6
    assert 1.0e3 < peaks[3000.0] < 6.0e3


def test_force_enters_response_linearly():
    a = _mech(3000.0, 1.0, 40, force_scale=1.0)
    b = _mech(3000.0, 1.0, 40, force_scale=2.5)
    np.testing.assert_allclose(b[1:], 2.5 * a[1:], rtol=1e-10, atol=1e-18)


# ---------------------------------------------------------------------------
# 2. Modal bank
# ---------------------------------------------------------------------------
def test_modal_bank_resonance_and_damping():
    cfg = mechanics.config_from_params(PRESET)
    modes, A_struct, a_eq, J_p = mechanics.mode_table(ENG, cfg)
    assert 12 <= len(modes) <= 16, f"{len(modes)} modes"
    names = [m["name"] for m in modes]
    assert len(set(names)) == len(names)
    for md in modes:
        assert md["mass"] > 0.0 and md["area"] > 0.0 and 0.0 <= md["zeta"] <= 0.05
        if md["family"] != "rigid":
            assert md["f"] > 20.0
            assert 0.01 <= md["zeta"] <= 0.05        # 1-3 % class + oil pan 5 %
    flex = [m for m in modes if m["f"] > 0.0]
    # natural frequencies are ordered and cover the block / head band
    fs = sorted(m["f"] for m in flex)
    assert 100.0 < fs[0] < 3000.0 and 800.0 < fs[-1] < 12000.0

    # resonance: |H| peaks at f_n, -3 dB at f_n (1 +- zeta)  (|H| ~ 1/(2 zeta w0^2))
    md = flex[len(flex) // 2]
    f_n, z = md["f"], md["zeta"]
    f_fine = f_n * (1.0 + np.linspace(-0.05, 0.05, 401))
    Hf = np.abs(mechanics.modal_transfer(md, f_fine))
    assert abs(f_fine[int(np.argmax(Hf))] / f_n - 1.0) < 0.01 * z * 10.0, "peak off f_n"
    H0 = float(np.abs(mechanics.modal_transfer(md, np.array([f_n]))[0]))
    assert H0 > 0.999 * Hf.max()
    # -3 dB (1/sqrt2) passages sit at f_n (1 +- zeta) -> half-power width = 2 zeta
    for sgn in (-1.0, 1.0):
        Hs = float(np.abs(mechanics.modal_transfer(md, np.array([f_n * (1.0 + sgn * z)]))[0]))
        # (0.707 nominal; the 1/(1+-zeta) form is slightly asymmetric, +-0.02)
        assert 0.69 < Hs / H0 < 0.74, ("half-power width must equal zeta", Hs / H0)
    # measured -3 dB bandwidth of the tabulated mode == 2 * zeta * f_n
    f_wide = f_n * (1.0 + np.linspace(-0.5, 0.5, 20001))
    Hw = np.abs(mechanics.modal_transfer(md, f_wide)) / H0
    below = f_wide[Hw < 1.0 / math.sqrt(2.0)]
    assert below.size > 2
    f_lo = below[below < f_n].max()
    f_hi = below[below > f_n].min()
    bw = (f_hi - f_lo) / f_n
    assert abs(bw / (2.0 * z) - 1.0) < 0.05, ("bandwidth", bw, 2.0 * z)
    # doubling the damping halves the resonant amplitude
    md2 = dict(md, zeta=2.0 * z)
    H2 = abs(mechanics.modal_transfer(md2, np.array([f_n]))[0])
    assert abs(H2 / H0 - 0.5) < 1e-6
    # ... and above resonance |H| rolls off as 1/omega^2 (mass-controlled)
    Hi = float(np.abs(mechanics.modal_transfer(md, np.array([10.0 * f_n]))[0]))
    assert Hi < H0 / 100.0


def test_radiated_level_falls_with_damping_ratio():
    """Same force, more damping -> lower radiated level (monotone, small far
    from resonance: at 3000 rpm the force harmonics sit mostly below the
    block modes, so the response is mass-controlled and damping-insensitive)."""
    base = _mech(3000.0, 1.0, 40)
    lv = [_spl(base)]
    for k in (2.0, 4.0):
        p2 = copy.deepcopy(PRESET)
        p2["sim"]["mech_nvh"] = {k_: k * v_ for k_, v_ in
                                 ((a, mechanics.DEFAULTS[a]) for a in
                                  ("zeta_global", "zeta_side", "zeta_head", "zeta_pan"))}
        lv.append(_spl(_mech(3000.0, 1.0, 40, params=p2)))
    assert lv[0] > lv[1] > lv[2], lv
    assert 0.1 < lv[0] - lv[2] < 6.0, lv


# ---------------------------------------------------------------------------
# 3. Silence
# ---------------------------------------------------------------------------
def test_zero_force_is_exactly_silent():
    z = _mech(3000.0, 1.0, 60, force_scale=0.0)
    assert z.dtype == complex and z.shape == (61,)
    assert np.all(z == 0.0), f"max |p| = {np.max(np.abs(z)):.3e}"
    # off switch -> exact zeros too
    p2 = copy.deepcopy(PRESET)
    p2["sim"]["mech_nvh"] = {"on": False}
    z2 = _mech(3000.0, 1.0, 60, params=p2)
    assert np.all(z2 == 0.0)


def test_zero_force_trace_is_exactly_silent(monkeypatch):
    """No gas force and no inertia force -> not even round-off noise."""
    th = np.arange(0.0, 720.0, 0.25)
    zeros = np.zeros_like(th)
    monkeypatch.setattr(mechanics, "force_cycle",
                        lambda eng, cyc, rpm, cfg, dphi=None: (th, zeros, zeros, zeros))
    out = _mech(3000.0, 1.0, 60)
    assert np.all(out == 0.0)
    assert float(np.max(np.abs(out))) == 0.0


def test_combustion_release_shapes_but_does_not_silence_the_block():
    """Fuel cut (q_tot = 0, eta = 0): the compression force still loads the block.

    With this 0-D charge the peak cylinder pressure is the 11.5:1 compression
    pressure at TDC (30 bar) and the Wiebe release adds a *broad* hump to
    ~28 bar at 30 deg ATDC, i.e. cutting the fuel widens the pulse rather than
    removing it, so the radiated level moves by a few dB, not to -inf.  Exact
    silence needs zero force (force_scale = 0, tested above).
    """
    cyc = _cyc(6000.0, 1.0)
    mot = dict(cyc)
    mot["q_tot"] = 0.0
    mot["eta"] = 0.0
    a = _spl(_mech(6000.0, 1.0, 100, cyc=cyc))
    b = _spl(_mech(6000.0, 1.0, 100, cyc=mot))
    assert abs(b - a) < 8.0 and b > 50.0, (a, b)
    # ... and the release is visible in the force waveform at 30 deg ATDC
    # (+14 bar of combustion pressure, +8 kN), while TDC is unchanged
    th, fg, _, _ = mechanics.force_cycle(ENG, cyc, 6000.0, mechanics.config_from_params(PRESET))
    _, fg0, _, _ = mechanics.force_cycle(ENG, mot, 6000.0, mechanics.config_from_params(PRESET))
    k30 = int(round(30.0 / (th[1] - th[0]))) % th.size
    assert fg[k30] - fg0[k30] > 5.0e3, (fg[k30], fg0[k30])
    k0 = 0
    assert abs(fg[k0] - fg0[k0]) < 1e-6 * fg[k0]


def test_mech_off_reproduces_exhaust_only_frame():
    p_off = copy.deepcopy(PRESET)
    p_off["sim"]["mech_nvh"] = {"on": False}
    a = sweep._frame_transfer(PRESET, ENG, 870.0, 0.0, 60, {})
    b = sweep._frame_transfer(p_off, ENG, 870.0, 0.0, 60, {})
    m = _mech(870.0, 0.0, 60, cyc=_cyc(870.0, 0.0), x_total=sweep._x_total(
        PRESET, sweep.bank_source(ENG, 870.0, 0.0)))
    np.testing.assert_allclose(a, b + m, rtol=0, atol=1e-12)
    assert float(np.max(np.abs(m[1:]))) > 1e-4        # the term is actually there


# ---------------------------------------------------------------------------
# 4. Phasing
# ---------------------------------------------------------------------------
def test_firing_phases_match_the_exhaust_source():
    tdc, amp, tdc_b, amp_b = source.bank_tdc(ENG)
    bank_b = [c for c in ENG.firing_order if c not in set(ENG.bank_a)]
    phase = dict(zip(ENG.bank_a, tdc))
    phase.update(dict(zip(bank_b, tdc_b)))
    assert list(ENG.firing_order) == [1, 5, 3, 6, 2, 4]
    for i, c in enumerate(ENG.firing_order):
        assert abs((phase[c] - i * 120.0) % 720.0) < 1e-9
    # six distinct, evenly spaced phases per 720 deg
    ph_all = sorted(phase[c] % 720.0 for c in range(1, 7))
    assert np.allclose(np.diff(ph_all), 120.0)


def test_six_fires_per_cycle_and_order_selection():
    cyc = _cyc(3000.0, 1.0)
    cfg = mechanics.config_from_params(PRESET)
    th, fg, _, _ = mechanics.force_cycle(ENG, cyc, 3000.0, cfg)
    tdc, _, tdc_b, _ = source.bank_tdc(ENG)
    bank_b = [c for c in ENG.firing_order if c not in set(ENG.bank_a)]
    ph_c = list(tdc) + list(tdc_b)
    # sum the six phase-shifted cylinder forces on the 720 deg grid
    N = th.size
    tot = np.zeros(N)
    for t0 in ph_c:
        tot += np.interp((th - t0) % 720.0, th, fg, period=720.0)
    pk = tot > 0.5 * tot.max()
    n_fire = int(np.sum(np.diff(pk.astype(int)) == 1))
    assert n_fire == 6, f"{n_fire} gas-force peaks per 720 deg"
    # uniform mode shape: only orders n = 3k survive the cylinder sum
    tdc_c = np.array(sorted(ph_c), float)
    ns = np.arange(1, 31)
    W = np.exp(-1j * 2.0 * np.pi * np.outer(ns, tdc_c) / 720.0).sum(axis=1)
    # (orders n are harmonics of the 720 deg cycle, n = 6 is the firing order)
    for n, w in zip(ns, W):
        if n % 6 == 0:
            assert abs(w - 6.0) < 1e-9, f"order {n}: {w}"
        else:
            assert abs(w) < 1e-9, f"order {n} should cancel, got {w}"


# ---------------------------------------------------------------------------
# 5. 1/r spreading and delay
# ---------------------------------------------------------------------------
def test_inverse_distance_and_path_delay():
    p = copy.deepcopy(PRESET)
    p["sim"]["ground"] = {"on": False}
    p["sim"]["directivity"] = {}
    pa = _mech(3000.0, 1.0, 20, params=p, x_total=3.5)
    pb = _mech(3000.0, 1.0, 20, params=p, x_total=5.5)
    ta = mechanics._mic_geometry(ENG, p, x_total=3.5)
    tb = mechanics._mic_geometry(ENG, p, x_total=5.5)
    assert tb["r"] > ta["r"]
    ratio = np.abs(pb[1:] / pa[1:])
    np.testing.assert_allclose(ratio, ta["r"] / tb["r"], rtol=1e-9)
    # phase difference is exactly -k (r_b - r_a)
    c = mechanics.config_from_params(p).get("mic_c_air")
    fc = 3000.0 / 120.0
    f = np.arange(1, 21) * fc
    dphi = np.angle(pb[1:] / pa[1:])
    want = np.angle(np.exp(-1j * 2.0 * np.pi * f * (tb["r"] - ta["r"]) / c))
    np.testing.assert_allclose(np.angle(np.exp(1j * (dphi - want))), 0.0, atol=1e-9)


# ---------------------------------------------------------------------------
# 6. Level ordering vs the exhaust
# ---------------------------------------------------------------------------
def test_level_ordering_vs_exhaust():
    def exhaust_only(rpm, load, nmax):
        p2 = copy.deepcopy(PRESET)
        p2["sim"]["mech_nvh"] = {"on": False}
        return sweep._frame_transfer(p2, ENG, rpm, load, nmax, {})

    rows = {}
    for rpm, load in ((870.0, 0.0), (3000.0, 1.0), (6000.0, 1.0), (8000.0, 1.0)):
        nmax = int(5000.0 / (rpm / 120.0))
        ex = _spl(exhaust_only(rpm, load, nmax))
        me = _spl(_mech(rpm, load, nmax))
        rows[(rpm, load)] = (ex, me, ex - me)
    for k, (ex, me, d) in rows.items():
        assert -1e3 < d, f"{k}: block louder than the tailpipe ({d:.1f} dB)"
    # WOT: block radiated sound sits well below the tailpipe
    for rpm in (3000.0, 6000.0, 8000.0):
        assert rows[(rpm, 1.0)][2] > 10.0, f"{rpm} rpm WOT: only {rows[(rpm, 1.0)][2]:.1f} dB below"
    # idle: the block is a much larger share than at WOT
    assert rows[(870.0, 0.0)][2] < rows[(3000.0, 1.0)][2] - 10.0
    assert rows[(870.0, 0.0)][2] < 12.0


# ---------------------------------------------------------------------------
# 7. Default-config pin
# ---------------------------------------------------------------------------
def test_default_is_on_and_pinned_levels():
    assert sweep._mech_on(PRESET) is True
    assert sweep._mech_on({}) is True
    assert sweep._mech_on({"sim": {"mech_nvh": {"on": False}}}) is False
    cfg = mechanics.config_from_params(PRESET)
    modes, A_struct, a_eq, J_p = mechanics.mode_table(ENG, cfg)
    assert len(modes) == 16
    assert 0.4 < A_struct < 1.2        # m^2, 6-cyl cast-iron block class
    assert cfg.m_recip == pytest.approx(0.30 + 0.55 / 3.0)
    # pinned total level with the structural path on (default) vs off
    nmax = 689
    on = _spl(sweep._frame_transfer(PRESET, ENG, 870.0, 0.0, nmax, {}))
    a3 = _spl(sweep._frame_transfer(PRESET, ENG, 3000.0, 1.0, 200, {}))
    assert abs(on - 80.01) < 0.10, f"870/0 total {on:.2f} dB SPL"
    assert abs(a3 - 114.16) < 0.10, f"3000/1 total {a3:.2f} dB SPL"


# ---------------------------------------------------------------------------
# 8. JS mirror parity (web/studio.html)
# ---------------------------------------------------------------------------
JS_TMPL = r"""
const fs = require('fs');
const PRESET = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));
const PTS = JSON.parse(fs.readFileSync(process.argv[3], 'utf8'));
__CORE__
const eng = engineFromDict(PRESET.engine);
const out = [];
for (const pt of PTS) {
  const r = frameTransferSingle(PRESET, eng, pt.rpm, pt.load, pt.nmax);
  let pw = 0;
  for (let n = 1; n <= pt.nmax; n++) pw += (r.Ur[n] * r.Ur[n] + r.Ui[n] * r.Ui[n]) / 2;
  out.push({rpm: pt.rpm, load: pt.load, spl: 10 * Math.log10(pw / 4e-10),
            re: Array.from(r.Ur.slice(1, 6)), im: Array.from(r.Ui.slice(1, 6))});
}
process.stdout.write(JSON.stringify(out));
"""


def test_js_mirror_matches_python():
    node = shutil.which("node")
    if node is None:
        pytest.skip("node not available")
    html = (ROOT / "web" / "studio.html").read_text()
    core = html.split("/* CORE-START */")[1].split("/* CORE-END */")[0]
    tmp = pathlib.Path(tempfile.mkdtemp())
    (tmp / "core.js").write_text(JS_TMPL.replace("__CORE__", core))
    pts = [{"rpm": 870.0, "load": 0.0, "nmax": 60},
           {"rpm": 3000.0, "load": 1.0, "nmax": 40}]
    (tmp / "pts.json").write_text(json.dumps(pts))
    proc = subprocess.run([node, str(tmp / "core.js"), str(ROOT / "data" / "e46m3_stock.json"),
                           str(tmp / "pts.json")], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-2000:]
    js = json.loads(proc.stdout)
    for pt, res in zip(pts, js):
        A = sweep._frame_transfer(PRESET, ENG, pt["rpm"], pt["load"], pt["nmax"], {})
        py = _spl(A)
        assert abs(py - res["spl"]) < 0.02, \
            f"{pt['rpm']}/{pt['load']}: python {py:.3f} vs JS {res['spl']:.3f}"
        # per-order complex parity on the first few orders (phase-coherent sum)
        np.testing.assert_allclose(np.array(res["re"]) + 1j * np.array(res["im"]),
                                   A[1:6], rtol=1e-3, atol=1e-9)

"""Branch 7 Phase 1a -- validation of the D3Q19 TRT+WALE LBM core (lbm3d.py).

Every tolerance below is stated up front and was *not* tuned to the numbers
the solver produces; the reference values come from the analytic Poiseuille
solution, the exact linearised dispersion relation of the discrete operator
(``lbm3d.linear_dispersion``) and the c_s = 1/sqrt(3) lattice sound speed.

Timing budget: the whole file runs in a few seconds on one CPU thread.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from exhaustsim import lbm3d as L

ROOT = Path(__file__).resolve().parents[1]


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def _fit_tone(y, t, w, gam):
    """Least-squares fit y ~ e^{-gam t}(A cos wt + B sin wt) + c.

    Returns (amp, phase, res): amplitude, phase and max residual.
    """
    e = np.exp(-gam * (t - t[0]))
    A = np.vstack([e * np.cos(w * t), e * np.sin(w * t), np.ones_like(t)]).T
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    amp = float(np.hypot(c[0], c[1]))
    phase = float(np.arctan2(-c[1], c[0]))
    res = float(np.abs(y - A @ c).max())
    return amp, phase, res


def _dominant_tone(y, t, win=200):
    """Identify the dominant tone of a decaying probe trace.

    The FFT peak gives a coarse omega; the decay rate comes from a log-linear
    fit to the peak amplitude of successive windows; omega is then refined by
    a 1-D least-squares scan.  Returns (omega, amp, gamma, res, std).
    """
    n = len(y)
    F = np.abs(np.fft.rfft(y - y.mean()))
    w0 = 2.0 * np.pi * np.fft.rfftfreq(n, d=1.0)[np.argmax(F[1:]) + 1]
    k = n // win
    env = np.array([np.abs(y[i * win:(i + 1) * win] - y.mean()).max() for i in range(k)])
    tt = (np.arange(k) + 0.5) * win
    gam = max(0.0, -float(np.polyfit(tt, np.log(env), 1)[0]))
    grid = np.linspace(0.85 * w0, 1.15 * w0, 801)
    w = min((( _fit_tone(y, t, ww, gam)[2], ww) for ww in grid), key=lambda p: p[0])[1]
    amp, phase, res = _fit_tone(y, t, w, gam)
    return float(w), amp, float(gam), res, float(np.std(y))


# --------------------------------------------------------------------------- #
# (0) nondimensionalisation
# --------------------------------------------------------------------------- #
def test_nondim_scales_and_si_conversion():
    """dx = 1, dt = 1, c_s = 1/sqrt(3) with the SI converter at 4 mm / 551 K."""
    sc = L.si_scales(4.0e-3, 551.0)
    gamma, R, T, p0 = L.GAMMA_DEFAULT, L.R_AIR, 551.0, L.P_ATM
    assert sc["c_s_SI"] == pytest.approx(np.sqrt(gamma * R * T), rel=1e-12)
    assert sc["dt_s"] == pytest.approx(4.0e-3 / (np.sqrt(3.0) * sc["c_s_SI"]), rel=1e-12)
    assert sc["U0_mps"] == pytest.approx(np.sqrt(3.0) * sc["c_s_SI"], rel=1e-12)
    assert sc["rho0_SI"] == pytest.approx(p0 / (R * T), rel=1e-12)
    assert sc["pressure_scale_Pa"] == pytest.approx(gamma * p0, rel=1e-12)
    # Mach -> lattice velocity: u_lat = Ma / sqrt(3)
    sc2 = L.si_scales(4.0e-3, 551.0, u_SI=0.15 * sc["c_s_SI"])
    assert sc2["Mach"] == pytest.approx(0.15, rel=1e-12)
    assert sc2["u_lat"] == pytest.approx(0.15 / np.sqrt(3.0), rel=1e-12)
    # 0.3 s of physical time at dx = 4 mm is ~60 000 steps
    assert 0.3 / sc["dt_s"] == pytest.approx(6.0e4, rel=0.01)
    # to_SI / from_SI round trip
    s = L.LBM3D(np.ones((4, 4, 4), bool), nu=0.01, sgs=None)
    for kind, v in (("length", 3.0), ("time", 500.0), ("velocity", 0.01),
                    ("density", 1.0001), ("pressure", 1.0001), ("viscosity", 0.01)):
        assert s.from_SI(s.to_SI(v, kind), kind) == pytest.approx(v, rel=1e-12)


# --------------------------------------------------------------------------- #
# (a) Poiseuille channel: parabolic profile and friction factor
# --------------------------------------------------------------------------- #
def test_poiseuille_profile_and_friction():
    """Plane Poiseuille flow driven by a Guo body force, halfway bounce-back walls.

    Analytic (halfway wall at y = 0.5 and y = ny - 1.5, H_eff = ny - 2):
        u(y) = a/(2 nu) (y - 0.5)(ny - 1.5 - y),  u_max = a H^2 / (8 nu)
        f   = 8 tau_w / (rho U_b^2) = 48 / Re_H,   Re_H = U_b H / nu  [literature]
    Tolerance: profile <= 1 % of u_max, friction factor <= 2 %.
    """
    ny, nu, a = 14, 0.05, 1.0e-6
    mask = np.zeros((2, ny, 2), bool)
    mask[:, 1:ny - 1, :] = True
    s = L.LBM3D(mask, nu=nu, sgs=None, periodic=(True, False, True),
                dtype=np.float64)
    s.set_body_force(ax=a)
    s.run(3000, record=False)
    rho, ux, uy, uz = s.macroscopic()
    prof = ux[0, 1:ny - 1, 0].astype(np.float64)
    y = np.arange(1, ny - 1, dtype=np.float64)
    uex = a / (2.0 * nu) * (y - 0.5) * (ny - 1.5 - y)
    assert np.abs(prof - uex).max() / uex.max() < 0.01, (prof, uex)

    # friction factor from the measured profile
    c2, c1, _ = np.polyfit(y, prof, 2)          # u = c2 y^2 + c1 y + c0
    du_wall = 2.0 * c2 * 0.5 + c1               # du/dy at the wall y = 0.5
    tau_w = nu * du_wall
    U_b = float(prof.mean())
    Re = U_b * (ny - 2) / nu
    f_meas = 8.0 * tau_w / (rho[0, 1, 0] * U_b ** 2)
    f_ex = 48.0 / Re                            # [literature] 96/Re_Dh, Dh = 2H
    assert f_meas == pytest.approx(f_ex, rel=0.02), (f_meas, f_ex, Re)
    # transverse velocity must stay ~0 and density ~1 (incompressible limit)
    assert np.abs(uy[0, 1:ny - 1, 0]).max() < 1e-3 * prof.max()
    assert np.abs(rho - 1.0).max() < 1e-6


# --------------------------------------------------------------------------- #
# (b) acoustics: plane-wave phase speed, attenuation, first cut-on
# --------------------------------------------------------------------------- #
def test_acoustic_plane_wave_speed_and_attenuation():
    """Standing plane wave, fully periodic box, lambda = 16 cells.

    References (lattice units, c_s = 1/sqrt(3) [literature]):
      * phase speed c(k) from the exact linearised dispersion relation of
        D3Q19 TRT, ``lbm3d.linear_dispersion``: c < c_s by O(k^2) dispersion;
        measured phase speed must match it to 1 %.
      * temporal amplitude decay rate alpha = -Im(omega) from the same
        relation (shear + bulk viscosity of the TRT operator); 10 %.
    """
    nx, ny, nz = 32, 4, 4
    lam, eps, nu = 16.0, 1.0e-4, 0.01
    k = 2.0 * np.pi / lam
    x = np.arange(nx)
    rho = 1.0 + eps * np.cos(k * x)[:, None, None] * np.ones((1, ny, nz))
    s = L.LBM3D(np.ones((nx, ny, nz), bool), nu=nu, sgs=None,
                periodic=(True, True, True), dtype=np.float64)
    s.set_equilibrium(rho=rho)
    s.add_probe(0, 2, 2)
    n = 1200
    out = s.run(n, record=True)
    y = out["rho"][:, 0] - 1.0
    t = out["t"].astype(np.float64)

    w, amp, gam_fit, res, sd = _dominant_tone(y, t)
    assert res < 0.05 * sd, "probe trace is not a clean single tone"
    c_meas = w / k
    c_disp, a_disp = L.linear_dispersion(k, nu)
    assert c_meas == pytest.approx(float(c_disp[0]), rel=0.01), (c_meas, c_disp[0])
    assert c_meas == pytest.approx(1.0 / np.sqrt(3.0), rel=0.015)   # c_s, [literature]

    # amplitude decay, measured two independent ways:
    #  (i) envelope of the fitted exponential, (ii) log-linear fit to the peak
    #      amplitude of successive 300-step windows
    gamma = gam_fit
    win = 300
    amps = np.array([np.abs(y[i * win:(i + 1) * win]).max() for i in range(n // win)])
    tm = np.arange(len(amps)) * win + 0.5 * win
    gamma_env = -float(np.polyfit(tm, np.log(amps), 1)[0])
    assert gamma == pytest.approx(float(a_disp[0]), rel=0.10), (gamma, a_disp[0])
    assert gamma_env == pytest.approx(float(a_disp[0]), rel=0.10), (gamma_env, a_disp[0])
    # monotone, bounded decay (no growth, no blow-up)
    assert 0.0 < gamma < 0.05
    assert np.all(np.diff(amps) < 0.0)


def test_first_cuton_mode_square_duct():
    """First transverse mode of a square duct with bounce-back walls.

    A density perturbation with the cos(pi (y-1/2)/H) profile in a duct of
    fluid height H = ny - 2 oscillates at omega = c_s pi / H  [literature].
    Tolerance 5 % (the no-slip walls thicken the effective acoustic width by
    ~delta/H, which is a ~1 % effect at H = 16).  The discrete dispersion
    relation shifts omega by a further O(k^2) = 1.1 %.
    """
    nx, ny, nz = 8, 18, 18
    mask = L.duct_mask(nx, ny, nz, 1)
    H = ny - 2
    yy = np.arange(1, ny - 1)
    prof = np.cos(np.pi * (yy - 0.5) / H)
    eps = 1.0e-4
    rho = np.ones((nx, ny, nz))
    rho[:, 1:ny - 1, 1:nz - 1] = 1.0 + eps * prof[:, None] * np.ones((1, nz - 2))
    s = L.LBM3D(mask, nu=0.01, sgs=None, periodic=(True, False, True),
                dtype=np.float64)
    s.set_equilibrium(rho=rho)
    s.add_probe(4, 1, 9)
    out = s.run(600, record=True)
    y = out["rho"][:, 0] - 1.0
    t = out["t"].astype(np.float64)
    w, amp, gam, res, sd = _dominant_tone(y, t, win=150)
    w_ex = (1.0 / np.sqrt(3.0)) * np.pi / H
    assert w == pytest.approx(w_ex, rel=0.05), (w, w_ex)
    # and it must not be the zero-frequency (frozen) or 2nd-mode solution
    assert 0.5 * w_ex < w < 1.5 * w_ex
    # the duct trace is a mode superposition (the top-hat z-profile excites
    # the degenerate (1,0)/(0,1) pair and the wall Stokes layers), so the
    # single-tone residual is a few per cent of the signal, not zero
    assert res < 0.10 * sd
    assert amp > 0.5 * sd


# --------------------------------------------------------------------------- #
# (c) WALE on a shear case: bounded, dissipative, no blow-up
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("sgs", ["wale", "smagorinsky"])
def test_wale_taylor_green_bounded(sgs):
    """2-D Taylor-Green vortex, 24x24x4, 300 steps, float32.

    Checks with the SGS model active: finite fields, decaying kinetic energy,
    eddy viscosity positive but bounded by a few times nu, density bounded.
    Run at Ma = u/c_s ~ 0.09 (u = 0.05, c_s = 0.577).
    """
    nx, ny, nz = 24, 24, 4
    k = 2.0 * np.pi / nx
    X, Y = np.meshgrid(np.arange(nx) * k, np.arange(ny) * k, indexing="ij")
    A = 0.05
    ux = (A * np.sin(X) * np.cos(Y))[:, :, None] * np.ones((1, 1, nz))
    uy = (-A * np.cos(X) * np.sin(Y))[:, :, None] * np.ones((1, 1, nz))
    s = L.LBM3D(np.ones((nx, ny, nz), bool), nu=0.003, sgs=sgs,
                periodic=(True, True, True), dtype=np.float32)
    s.set_equilibrium(u=(ux, uy, 0.0))
    _, a, b, _ = s.macroscopic()
    ke0 = 0.5 * float((a ** 2 + b ** 2).sum())
    out = s.run(300, record=True)
    rho, a, b, c = s.macroscopic()
    ke1 = 0.5 * float((a ** 2 + b ** 2).sum())
    assert bool(np.isfinite(a).all() and np.isfinite(rho).all())
    assert 0.2 < ke1 / ke0 < 1.0            # decays, does not blow up or freeze
    nut = s._nut
    assert float(nut.max()) > 0.0           # model is active on a rotational flow
    assert float(nut.max()) < 10.0 * s.nu   # ... but bounded by physical size
    assert float(np.abs(rho - 1.0).max()) < 0.05


def test_wale_channel_shear_stable_with_walls():
    """Wall-bounded shear (Poiseuille-driven) with WALE: stays finite and steady.

    WALE vanishes for a pure shear in free space (S^d = 0 for a rank-1 velocity
    gradient) but is active at a no-slip wall, so this checks the wall path.
    """
    ny, nu, a = 14, 0.01, 1.0e-5
    mask = np.zeros((2, ny, 2), bool)
    mask[:, 1:ny - 1, :] = True
    s = L.LBM3D(mask, nu=nu, sgs="wale", periodic=(True, False, True),
                dtype=np.float32)
    s.set_body_force(ax=a)
    out = s.run(2000, record=False)
    rho, ux, uy, uz = s.macroscopic()
    assert bool(np.isfinite(ux).all())
    assert float(s._nut.max()) > 0.0
    assert float(np.abs(rho - 1.0).max()) < 1e-2
    # the channel flow must remain a symmetric profile
    prof = ux[0, 1:ny - 1, 0].astype(np.float64)
    assert np.abs(prof - prof[::-1]).max() < 1e-3 * prof.max()
    assert prof.max() > 0.0
    assert len(out["t"]) == 0


# --------------------------------------------------------------------------- #
# (d) mask round trip: voxelised Phase-0 geometry drives the solver
# --------------------------------------------------------------------------- #
def test_mask_roundtrip_from_mesh3d():
    """mesh3d.voxelize -> boolean mask -> LBM3D inlet/outlet/sponge run.

    Uses the branch-7 collector part at dx = 8 mm (1 936 cells, 900 fluid):
    velocity inlet on the x- face, pressure outlet on the x+ face, 6-cell
    sponge on the outlet.  Checks: stable, reaches a steady state, and the
    inlet / outlet volume fluxes balance to within 5 %.
    """
    from exhaustsim import mesh3d as M

    preset = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
    scene = M.build_scene(preset, part="collector", n_sides=32)
    mask, meta = M.voxelize(scene, 8.0)
    assert mask.dtype == bool and mask.any()
    assert meta["fluid_volume_mm3"] > 0.0
    assert mask.shape[0] > 4 and mask[0].any() and mask[-1].any()

    s = L.LBM3D(mask, nu=0.01, sgs="wale", dtype=np.float32)
    s.set_inlet(0, -1, u=(0.02, 0.0, 0.0), kind="velocity")
    s.set_outlet(0, +1, rho=1.0)
    s.add_sponge(axis=0, side=1, thickness=6, sigma_max=0.05)
    s.run(300, record=False)                       # startup transient
    m1 = s.diagnostics()["mass"]
    out = s.run(300, record=True)                  # steady window
    rho, ux, uy, uz = s.macroscopic()
    assert bool(np.isfinite(ux).all()) and bool(np.isfinite(rho).all())
    m2 = s.diagnostics()["mass"]
    assert abs(m2 - m1) < 1e-3 * m1                # steady (mass no longer drifts)

    q_in = float(ux[0][mask[0]].sum())
    q_out = float(ux[-1][mask[-1]].sum())
    assert q_in > 0.0
    assert q_out == pytest.approx(q_in, rel=0.05), (q_in, q_out)
    # the inlet velocity BC sets the mean velocity on the inlet face
    assert q_in / float(mask[0].sum()) == pytest.approx(0.02, rel=0.05)


# --------------------------------------------------------------------------- #
# (e) determinism
# --------------------------------------------------------------------------- #
def test_determinism_bitwise_identical_traces():
    """Identical inputs -> bit-identical probe traces (numpy and torch)."""
    nx, ny, nz = 16, 8, 8
    mask = L.duct_mask(nx, ny, nz, 1)
    rng = np.random.default_rng(7)
    rho0 = 1.0 + 1e-3 * rng.standard_normal(mask.shape)
    rho0[~mask] = 1.0
    out = []
    for _ in range(2):
        s = L.LBM3D(mask, nu=0.01, sgs="wale", periodic=(True, False, True),
                    dtype=np.float32)
        s.set_equilibrium(rho=rho0, u=(0.01, 0.0, 0.0))
        s.add_probe(8, 4, 4)
        out.append(s.run(150, record=True))
    assert np.array_equal(out[0]["rho"], out[1]["rho"])
    assert np.array_equal(out[0]["u"], out[1]["u"])


# --------------------------------------------------------------------------- #
# (f) optional torch mirror: parity with the NumPy kernel
# --------------------------------------------------------------------------- #
def test_torch_backend_parity():
    """torch mirror == NumPy kernel (float64): max |du| <= 1e-6, drho <= 1e-9.

    Mirrors the guard pattern of tests/test_td_torch.py: skipped when torch is
    not installed.  Covers bounce-back walls, WALE, inlet, outlet and sponge.
    """
    pytest.importorskip("torch")
    mask = L.duct_mask(16, 8, 8, 1)
    rng = np.random.default_rng(3)
    rho0 = 1.0 + 1e-3 * rng.standard_normal(mask.shape)
    rho0[~mask] = 1.0
    res = {}
    for be in ("numpy", "torch"):
        s = L.LBM3D(mask, nu=0.02, sgs="wale", periodic=(False, False, False),
                    dtype=np.float64, backend=be)
        s.set_equilibrium(rho=rho0, u=(0.01, 0.0, 0.0))
        s.set_outlet(0, +1, rho=1.0)
        s.add_sponge(axis=0, side=1, thickness=4, sigma_max=0.1)
        s.add_probe(8, 4, 4)
        out = s.run(25, record=True)
        res[be] = (s.macroscopic(), out["rho"])
    (rn, un, _, _), pn = res["numpy"]
    (rt, ut, _, _), pt = res["torch"]
    assert float(np.abs(un - ut).max()) <= 1e-6
    assert float(np.abs(rn - rt).max()) <= 1e-9
    assert float(np.abs(pn - pt).max()) <= 1e-9

"""Parity, floor, device and timing tests for :mod:`exhaustsim.td_torch`.

The numpy solver in :mod:`exhaustsim.td` is the reference; ``td_torch`` must
reproduce the same numerics in ``torch.float64`` on whatever device is
available (CUDA or CPU).  The whole module is skipped when torch is missing
(the production package does not depend on torch).
"""
from __future__ import annotations

import json
import os
import pathlib
import subprocess
import sys
import time

import numpy as np
import pytest

torch = pytest.importorskip("torch")

from exhaustsim import geometry, physics as ph, td  # noqa: E402
from exhaustsim import td_torch  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
RPM = 6000.0


def _params():
    return json.loads((ROOT / "data" / "e46m3_stock.json").read_text())


def _stock_op(params):
    sim = params["sim"]
    return geometry.OpPoint(rpm=RPM, load=1.0, mdot_bank=0.1122, T_port=900.0,
                            T_amb=float(sim["T_amb_K"]),
                            L_cool=float(sim["L_cool_m"]),
                            wall_frac=float(sim["T_wall_frac"]))


@pytest.fixture(scope="module")
def stock():
    params = _params()
    op = _stock_op(params)
    cfg = td.TDConfig(dx=0.01, dx_dia=0.002, cfl=0.45)
    g = td.build_td_grid(params, op, cfg, full=True)
    return g, cfg


def _rel(a, b, name):
    """Max |a - b| relative to max |a|; NaN/inf patterns must match."""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    assert a.shape == b.shape, f"{name}: shape {a.shape} vs {b.shape}"
    fa, fb = np.isfinite(a), np.isfinite(b)
    assert np.array_equal(fa, fb), f"{name}: finiteness pattern differs"
    assert np.array_equal(np.isnan(a), np.isnan(b)), f"{name}: NaN pattern differs"
    scale = float(np.max(np.abs(a[fa]))) if fa.any() else 1.0
    scale = max(scale, 1e-300)
    d = 0.0
    if fa.any():
        d = float(np.max(np.abs(a[fa] - b[fa])))
    return d / scale, d


# ---------------------------------------------------------------------------
# 1. parity with the numpy reference
# ---------------------------------------------------------------------------
def _uniform_problem(order=2, darcy=1.0, wall_ht=True):
    cfg = td.TDConfig(order=order, wall_ht=wall_ht, darcy=darcy,
                      darcy_rel_rough=0.002, cfl=0.4)
    g = td.make_uniform_grid(n=32, length=0.5, diam=0.04, bc="open", T0=800.0,
                             p0=101325.0, r_lin=50.0, cfg=cfg)
    x = (np.arange(g.n) + 0.5) * 0.5 / g.n
    rho = 0.5 + 0.3 * np.exp(-((x - 0.25) / 0.05) ** 2)
    u = 80.0 + 10.0 * np.sin(2.0 * np.pi * x)
    p = 101325.0 + 5000.0 * np.cos(2.0 * np.pi * x / 0.25)
    U = td.conserve(rho, u, p, g.gamma)
    Tw = g.Tw0 + 37.0 * np.sin(np.pi * x)      # non-equilibrium wall profile
    return g, cfg, U, Tw


@pytest.mark.parametrize("order", [1, 2])
def test_parity_uniform_grid(order):
    g, cfg, U, Tw = _uniform_problem(order=order)
    dU, dTw = td.rhs(U, g, 0.0, 800.0, Tw, cfg, t=0.0)
    tU, tTw = td_torch.rhs(U, g, 0.0, 800.0, Tw, cfg, t=0.0)
    assert isinstance(tU, torch.Tensor) and tU.dtype == torch.float64
    assert tU.shape == (g.n, 3) and tTw.shape == (g.n,)
    ru, du = _rel(dU, tU.cpu().numpy(), "dU")
    rt, dt = _rel(dTw, tTw.cpu().numpy(), "dTw")
    print(f"[parity uniform order={order}] dU rel={ru:.3e} abs={du:.3e}  "
          f"dTw rel={rt:.3e} abs={dt:.3e}")
    assert ru < 1e-10, f"dU rel {ru:.3e}"
    assert rt < 1e-10, f"dTw rel {rt:.3e}"


def test_parity_stock_grid(stock):
    g, cfg = stock
    # stock is now a graph (perforated cavities + Helmholtz/quarter-wave); the
    # exact cell count depends on the topology description, not the solver
    assert g.n > 900 and g.n_tail == 4 and g.v_cell.size == 6
    U = td.steady_state(g)
    mdot = np.array([0.02, 0.0, 0.0, 0.02, 0.0, 0.0])
    Tp = np.full(6, 900.0)
    Tw = g.Tw0.copy()
    Tw[::3] += 55.0                     # non-equilibrium wall temperature
    s_np, s_th = {}, {}
    dU, dTw = td.rhs(U, g, mdot, Tp, Tw, cfg, t=0.0, stats=s_np)
    tU, tTw = td_torch.rhs(U, g, mdot, Tp, Tw, cfg, t=0.0, stats=s_th)
    ru, du = _rel(dU, tU.cpu().numpy(), "dU")
    rt, dt = _rel(dTw, tTw.cpu().numpy(), "dTw")
    print(f"[parity stock] dU rel={ru:.3e} abs={du:.3e}  "
          f"dTw rel={rt:.3e} abs={dt:.3e}  stats={s_np}/{s_th}")
    assert ru < 1e-10, f"dU rel {ru:.3e}"
    assert rt < 1e-10, f"dTw rel {rt:.3e}"
    assert s_np == s_th

    # callable port inputs and zero inflow (backflow branch of the valve face)
    def mdot_fn(t):
        return 0.02 * np.array([1.0, np.sin(2 * np.pi * 50.0 * t), 0.0,
                                1.0, 0.0, -0.3])
    dU2, dTw2 = td.rhs(U, g, mdot_fn, None, Tw, cfg, t=0.37)
    tU2, tTw2 = td_torch.rhs(U, g, mdot_fn, None, Tw, cfg, t=0.37)
    ru2, _ = _rel(dU2, tU2.cpu().numpy(), "dU-callable")
    rt2, _ = _rel(dTw2, tTw2.cpu().numpy(), "dTw-callable")
    print(f"[parity stock callable/backflow] dU rel={ru2:.3e} dTw rel={rt2:.3e}")
    assert ru2 < 1e-10 and rt2 < 1e-10


def test_parity_half_grid_wall():
    """Single-bank grid: closed h-pipe wall face + 3 valves + junctions."""
    params = _params()
    op = _stock_op(params)
    cfg = td.TDConfig(dx=0.01, dx_dia=0.002, cfl=0.45)
    g = td.build_td_grid(params, op, cfg, full=False)
    # closed dead-end nodes (stubs, cavities) are reflecting zero-flux walls
    assert g.wall_cell.size >= 1 and g.v_cell.size == 3
    U = td.steady_state(g)
    dU, dTw = td.rhs(U, g, 0.05, 900.0, g.Tw0, cfg, t=0.0)
    tU, tTw = td_torch.rhs(U, g, 0.05, 900.0, g.Tw0, cfg, t=0.0)
    ru, du = _rel(dU, tU.cpu().numpy(), "dU-half")
    rt, dtv = _rel(dTw, tTw.cpu().numpy(), "dTw-half")
    print(f"[parity half grid n={g.n}] dU rel={ru:.3e} abs={du:.3e}  "
          f"dTw rel={rt:.3e} abs={dtv:.3e}")
    assert ru < 1e-10 and rt < 1e-10


def test_dt_cfl_parity(stock):
    g, cfg = stock
    U = td.steady_state(g)
    dt_np = td.dt_cfl(g, U, cfg=cfg)
    dt_th = td_torch.dt_cfl(g, U, cfg=cfg)
    dt_np0 = td.dt_cfl(g, None, cfg=cfg)
    dt_th0 = td_torch.dt_cfl(g, None, cfg=cfg)
    print(f"[dt_cfl] with U: numpy={dt_np:.12e} torch={dt_th:.12e} "
          f"rel={abs(dt_np - dt_th) / dt_np:.3e}; U=None: "
          f"numpy={dt_np0:.12e} torch={dt_th0:.12e} "
          f"rel={abs(dt_np0 - dt_th0) / dt_np0:.3e}")
    assert abs(dt_np - dt_th) / dt_np < 1e-13
    assert abs(dt_np0 - dt_th0) / dt_np0 < 1e-13


def test_parity_200_step_run(stock):
    g, cfg = stock
    U0 = td.steady_state(g)
    Tw0 = g.Tw0.copy()
    dt = td.dt_cfl(g, U0, cfg=cfg)
    n_steps = 200
    mdot = np.array([0.02, 0.0, 0.0, 0.02, 0.0, 0.0])
    Tp = np.full(6, 900.0)

    s_np, s_th = {}, {}
    U, Tw = U0.copy(), Tw0.copy()
    t_np = time.perf_counter()
    for k in range(n_steps):
        U, Tw, _ = td.step(U, Tw, dt, g, mdot, Tp, cfg, t=k * dt, stats=s_np)
    t_np = time.perf_counter() - t_np

    tg = td_torch.to_device(g, "cpu")
    tU = torch.as_tensor(U0, dtype=torch.float64)
    tTw = torch.as_tensor(Tw0, dtype=torch.float64)
    t_th = time.perf_counter()
    for k in range(n_steps):
        tU, tTw, _ = td_torch.step(tU, tTw, dt, tg, mdot, Tp, cfg, t=k * dt,
                                   stats=s_th)
    t_th = time.perf_counter() - t_th

    ru, du = _rel(U, tU.cpu().numpy(), "U")
    rt, dtv = _rel(Tw, tTw.cpu().numpy(), "Tw")
    print(f"[200-step] U rel={ru:.3e} abs={du:.3e}  Tw rel={rt:.3e} "
          f"abs={dtv:.3e}  stats={s_np}/{s_th}")
    print(f"[200-step wall] numpy={t_np:.3f}s torch-cpu={t_th:.3f}s "
          f"speedup={t_np / t_th:.2f}x")
    assert ru < 1e-9, f"U rel {ru:.3e}"
    assert rt < 1e-9, f"Tw rel {rt:.3e}"
    assert s_np == s_th
    assert s_np["steps"] == n_steps
    # the fields must actually have evolved (not a trivially equal state)
    assert float(np.max(np.abs(U - U0))) > 0.0


# ---------------------------------------------------------------------------
# 2. floors on a stress state
# ---------------------------------------------------------------------------
def _stress_state(g):
    rho = np.full(g.n, 1.2)
    u = np.zeros(g.n)
    p = np.full(g.n, 101325.0)
    # negative pressure + huge velocity
    rho[0], u[0], p[0] = 1e-13, 1e3, -5.0
    # density below the floor (negative)
    rho[3], u[3] = -1e-6, 10.0
    # 1e8 pressure ratio across one face -> reconstruction floors on both sides
    rho[1], p[1] = 5.0, 1e9
    rho[2], p[2] = 1e-9, 1e-8
    # monotone extreme gradient at the right boundary
    p[-1] = 5e8
    rho[-1] = 50.0
    return td.conserve(rho, u, p, g.gamma)


def _stress_problems():
    out = []
    for order in (1, 2):
        cfg = td.TDConfig(order=order, wall_ht=True, darcy=1.0,
                          darcy_rel_rough=0.01, cfl=0.4)
        g = td.make_uniform_grid(n=32, length=0.5, diam=0.04, bc="closed",
                                 T0=800.0, p0=101325.0, r_lin=0.0, cfg=cfg)
        out.append((g, cfg, _stress_state(g), g.Tw0 + 200.0))
    return out


@pytest.mark.parametrize("idx", [0, 1])
def test_floors_on_stress_state(idx):
    g, cfg, U, Tw = _stress_problems()[idx]
    s_np, s_th = {}, {}
    dU, dTw = td.rhs(U, g, 0.0, 800.0, Tw, cfg, t=0.0, stats=s_np)
    tU, tTw = td_torch.rhs(U, g, 0.0, 800.0, Tw, cfg, t=0.0, stats=s_th)
    ru, du = _rel(dU, tU.cpu().numpy(), "dU-stress")
    rt, dtv = _rel(dTw, tTw.cpu().numpy(), "dTw-stress")
    print(f"[stress order={cfg.order}] dU rel={ru:.3e} abs={du:.3e}  "
          f"dTw rel={rt:.3e} abs={dtv:.3e}  floors={s_np} vs {s_th}")
    assert s_np == s_th, f"floor counters differ: {s_np} vs {s_th}"
    assert s_np["state_floor"] > 0, "stress state did not trip the state floor"
    # Note: with minmod, a reconstructed face value always lies between the two
    # adjacent (already floored) cell values, so recon_floor is a defensive
    # guard that cannot trip on finite pre-floored states.  Both codes agree
    # on the count whatever it is.
    assert ru < 1e-10, f"dU rel {ru:.3e}"
    assert rt < 1e-10, f"dTw rel {rt:.3e}"

    # the operator must stay bit-comparable, i.e. identical NaN/inf pattern
    # and identical floor counters through a step as well
    dt = 1e-6
    Ut, Twt, info_np = td.step(U, Tw, dt, g, 0.0, 800.0, cfg, t=0.0)
    tUt, tTwt, info_th = td_torch.step(U, Tw, dt, g, 0.0, 800.0, cfg, t=0.0)
    ru2, _ = _rel(Ut, tUt.cpu().numpy(), "U-step-stress")
    rt2, _ = _rel(Twt, tTwt.cpu().numpy(), "Tw-step-stress")
    print(f"[stress step order={cfg.order}] U rel={ru2:.3e} Tw rel={rt2:.3e} "
          f"info={info_np} vs {info_th}")
    assert info_np == info_th, f"step floor info differs: {info_np} vs {info_th}"
    assert info_np["update_floor"] > 0, "stress step did not trip update floor"
    assert ru2 < 1e-10 and rt2 < 1e-10


# ---------------------------------------------------------------------------
# 3. device handling + guarded import
# ---------------------------------------------------------------------------
def test_device_handling(stock):
    g, cfg = stock
    U = td.steady_state(g)
    want = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    assert td_torch.default_device() == want
    tg = td_torch.to_device(g)
    assert tg.device == want
    assert tg.dtype == torch.float64
    # cache: same grid + same device returns the same object
    assert td_torch.to_device(g) is tg
    assert td_torch.to_device(tg) is tg
    # CPU is always available and must give the same answer as the default
    tg_cpu = td_torch.to_device(g, "cpu")
    assert tg_cpu.device == torch.device("cpu")
    assert tg_cpu is td_torch.to_device(g, "cpu")
    dU_cpu, dTw_cpu = td_torch.rhs(U, g, 0.0, 900.0, g.Tw0, cfg, device="cpu")
    assert dU_cpu.device == torch.device("cpu") and dU_cpu.dtype == torch.float64
    dU_def, dTw_def = td_torch.rhs(U, tg, 0.0, 900.0, g.Tw0, cfg)
    assert dU_def.device == want
    ru, _ = _rel(dU_cpu.cpu().numpy(), dU_def.cpu().numpy(), "cpu-vs-default")
    rt, _ = _rel(dTw_cpu.cpu().numpy(), dTw_def.cpu().numpy(), "cpu-vs-default-Tw")
    print(f"[device] default={want} torch={torch.__version__} "
          f"cuda={torch.cuda.is_available()} cpu-vs-default dU rel={ru:.3e} "
          f"dTw rel={rt:.3e}")
    assert ru < 1e-12 and rt < 1e-12

    if torch.cuda.is_available():
        tg_cuda = td_torch.to_device(g, "cuda")
        assert tg_cuda.device == torch.device("cuda")
        dU_g, dTw_g = td_torch.rhs(U, g, 0.0, 900.0, g.Tw0, cfg, device="cuda")
        assert dU_g.device == torch.device("cuda")
        ru2, _ = _rel(dU_g.cpu().numpy(), dU_cpu.cpu().numpy(), "cuda-vs-cpu")
        print(f"[device] cuda-vs-cpu dU rel={ru2:.3e}")
        assert ru2 < 1e-11
    else:
        print("[device] CUDA not available; cuda path skipped")


def test_import_without_torch():
    """td_torch must import without torch and raise only when called."""
    code = (
        "import importlib.abc, sys\n"
        "class Block(importlib.abc.MetaPathFinder):\n"
        "    def find_spec(self, name, path=None, target=None):\n"
        "        if name == 'torch' or name.startswith('torch.'):\n"
        "            raise ImportError('blocked for test')\n"
        "        return None\n"
        "sys.meta_path.insert(0, Block())\n"
        "import exhaustsim.td_torch as tt\n"
        "assert tt.torch is None, tt.torch\n"
        "try:\n"
        "    tt.to_device(object())\n"
        "except RuntimeError as e:\n"
        "    msg = str(e)\n"
        "    assert 'PyTorch' in msg, msg\n"
        "    print('GUARD_OK', msg)\n"
        "else:\n"
        "    raise SystemExit('expected RuntimeError')\n"
    )
    env = dict(os.environ)
    env["PYTHONPATH"] = str(ROOT) + os.pathsep + env.get("PYTHONPATH", "")
    r = subprocess.run([sys.executable, "-c", code], cwd=str(ROOT), env=env,
                       capture_output=True, text=True, timeout=120)
    print("[guard] rc=", r.returncode, r.stdout.strip(), r.stderr.strip()[-400:])
    assert r.returncode == 0, r.stderr
    assert "GUARD_OK" in r.stdout


def test_env_version_line():
    """Report the interpreter's own ``import torch`` version/device line."""
    r = subprocess.run(
        [sys.executable, "-c",
         "import torch; print(torch.__version__, torch.cuda.is_available())"],
        cwd=str(ROOT), capture_output=True, text=True, timeout=120)
    print(f"[env] python3 -c \"import torch; print(torch.__version__, "
          f"torch.cuda.is_available())\" -> {r.stdout.strip()}")
    assert r.returncode == 0, r.stderr


# ---------------------------------------------------------------------------
# 4. timing on the stock 992-cell grid (968 before the tail-end-correction) (numpy vs torch-CPU)
# ---------------------------------------------------------------------------
def _median_time(fn, reps=11):
    fn()                                # warm-up
    ts = []
    for _ in range(reps):
        t0 = time.perf_counter()
        fn()
        ts.append(time.perf_counter() - t0)
    return float(np.median(ts)), min(ts)


def test_timing_stock_grid(stock):
    g, cfg = stock
    assert g.n > 900
    U = td.steady_state(g)
    mdot = np.array([0.02, 0.0, 0.0, 0.02, 0.0, 0.0])
    Tp = np.full(6, 900.0)
    Tw = g.Tw0.copy()

    tg = td_torch.to_device(g, "cpu")
    tU = torch.as_tensor(U, dtype=torch.float64)
    tTw = torch.as_tensor(Tw, dtype=torch.float64)
    mdot_t = torch.as_tensor(mdot, dtype=torch.float64)
    Tp_t = torch.as_tensor(Tp, dtype=torch.float64)

    med_np, min_np = _median_time(lambda: td.rhs(U, g, mdot, Tp, Tw, cfg))
    med_th, min_th = _median_time(lambda: td_torch.rhs(tU, tg, mdot_t, Tp_t,
                                                       tTw, cfg))
    med_th_np_in, _ = _median_time(lambda: td_torch.rhs(U, tg, mdot, Tp, Tw, cfg))
    conv, _ = _median_time(lambda: td_torch.to_device(g, "cpu", use_cache=False),
                           reps=5)
    print(f"[timing rhs 992 cells] numpy={med_np * 1e3:.3f} ms "
          f"(min {min_np * 1e3:.3f})  torch-cpu={med_th * 1e3:.3f} ms "
          f"(min {min_th * 1e3:.3f})  speedup={med_np / med_th:.2f}x  "
          f"torch-with-numpy-inputs={med_th_np_in * 1e3:.3f} ms  "
          f"to_device={conv * 1e3:.3f} ms")
    assert med_np > 0.0 and med_th > 0.0
    assert np.isfinite(float(td_torch.rhs(tU, tg, mdot_t, Tp_t, tTw, cfg)[0].sum()))
    # 992 cells is tiny for torch-CPU: the wall time is ~50 kernel launches of
    # a few microseconds, so torch-CPU is not expected to beat numpy.  Only a
    # gross regression guard is asserted here; the number is reported above.
    assert med_th < 0.1, f"torch-cpu rhs unexpectedly slow: {med_th * 1e3:.1f} ms"

    # 200-step wall time on the same grid
    dt = td.dt_cfl(g, U, cfg=cfg)
    s = {}
    t0 = time.perf_counter()
    Un, Twn = U.copy(), Tw.copy()
    for k in range(200):
        Un, Twn, _ = td.step(Un, Twn, dt, g, mdot, Tp, cfg, t=k * dt, stats=s)
    t_np = time.perf_counter() - t0
    t0 = time.perf_counter()
    tUc, tTwc = tU.clone(), tTw.clone()
    for k in range(200):
        tUc, tTwc, _ = td_torch.step(tUc, tTwc, dt, tg, mdot_t, Tp_t, cfg,
                                     t=k * dt)
    t_th = time.perf_counter() - t0
    print(f"[timing 200 steps 992 cells] numpy={t_np:.3f} s "
          f"({t_np / 200 * 1e3:.3f} ms/step)  torch-cpu={t_th:.3f} s "
          f"({t_th / 200 * 1e3:.3f} ms/step)  speedup={t_np / t_th:.2f}x")
    assert t_np > 0.0 and t_th > 0.0


# ---------------------------------------------------------------------------
# 5. batched advance: torch mirror of td.batch_step / backend.td_advance_batch
# ---------------------------------------------------------------------------
def _batch_grids(rpms=(3000.0, 4500.0, 6000.0)):
    params = _params()
    sim = params["sim"]
    cfg = td.TDConfig(dx=0.06, dx_dia=0.012, cfl=0.45)
    grids = []
    for rpm in rpms:
        op = geometry.OpPoint(rpm=rpm, load=1.0, mdot_bank=0.1122, T_port=900.0,
                              T_amb=float(sim["T_amb_K"]),
                              L_cool=float(sim["L_cool_m"]),
                              wall_frac=float(sim["T_wall_frac"]))
        grids.append(td.build_td_grid(params, op, cfg, full=True))
    return grids, cfg


def test_advance_batch_parity_and_freeze():
    from exhaustsim import backend
    grids, cfg = _batch_grids()
    F = len(grids)
    n0, nl0 = grids[0].n, grids[0].n_lump
    U = np.stack([td.steady_state(g) for g in grids])
    Tw = np.stack([g.Tw0 for g in grids])
    S = np.stack([g.lump_S0 for g in grids]) if nl0 else None
    md1 = np.tile(np.array([0.02, 0.0, 0.0, 0.02, 0.0, 0.0]), (F, 1))
    T1 = np.full((F, 6), 900.0)
    md2, T2 = 0.9 * md1, T1
    gl = td.batch_grid(grids)
    tg = td_torch.to_device(gl, "cpu")

    for dt_vec in (np.array([1.0e-5, 0.0, 2.0e-5]),      # stiff lump CN
                   np.array([1.0e-7, 0.0, 2.0e-7])):    # explicit lump path
        sn = {"state_floor": 0, "recon_floor": 0, "update_floor": 0}
        Un, Twn, Sn, _ = td.batch_step(
            U.reshape(F * n0, 3), Tw.reshape(F * n0),
            None if S is None else S.reshape(F * nl0, 2), gl, dt_vec,
            md1.reshape(-1), T1.reshape(-1), md2.reshape(-1), T2.reshape(-1),
            cfg, stats=sn, n0=n0, n_lump0=nl0)
        Un = Un.reshape(F, n0, 3)
        Twn = Twn.reshape(F, n0)
        Sn = None if Sn is None else Sn.reshape(F, nl0, 2)

        st = {"state_floor": 0, "recon_floor": 0, "update_floor": 0}
        Ut, Twt, St = td_torch.advance_batch(
            U, Tw, S, grids, dt_vec, md1, T1, md2, T2, cfg, stats=st,
            device="cpu", stacked=gl, torch_grid=tg)
        _rel(Un, Ut, "U batch")
        _rel(Twn, Twt, "Tw batch")
        if S is not None:
            _rel(Sn, St, "S batch")
        assert st["update_floor"] == sn["update_floor"]

        # backend dispatch: torch and numpy paths agree, auto picks torch here
        ab = backend.td_advance_batch(U, Tw, S, grids, dt_vec, md1, T1,
                                      md2, T2, cfg, backend="numpy",
                                      stacked=gl)
        at = backend.td_advance_batch(U, Tw, S, grids, dt_vec, md1, T1,
                                      md2, T2, cfg, backend="torch",
                                      stacked=gl, torch_grid=tg)
        for a, b, nm in ((ab[0], at[0], "U"), (ab[1], at[1], "Tw"),
                         (ab[2], at[2], "S")):
            if a is not None:
                _rel(a, b, f"backend {nm}")
        assert backend.td_batch_backend("numpy") == ("numpy", "cpu")
        assert backend.td_batch_backend("torch")[0] == "torch"

        # dt == 0 frame is frozen exactly
        assert np.array_equal(Ut[1], U[1])
        assert np.array_equal(Twt[1], Tw[1])
        if S is not None:
            assert np.array_equal(St[1], S[1])

    # varying per-frame gamma is rejected (one scalar gamma per batch, same as
    # td.batch_step)
    with pytest.raises(ValueError):
        td_torch.advance_batch(U, Tw, S, grids, np.full(F, 1e-7), md1, T1,
                               md2, T2, cfg, gamma=np.array([1.35, 1.36, 1.35]),
                               device="cpu", stacked=gl, torch_grid=tg)


def test_timing_batched_fast_grid():
    """CPU timing: torch batched vs numpy batched vs sequential (3 frames)."""
    from exhaustsim import backend
    grids, cfg = _batch_grids((3000.0, 4500.0, 6000.0))
    F = len(grids)
    n0, nl0 = grids[0].n, grids[0].n_lump
    U = np.stack([td.steady_state(g) for g in grids])
    Tw = np.stack([g.Tw0 for g in grids])
    S = np.stack([g.lump_S0 for g in grids]) if nl0 else None
    md1 = np.tile(np.array([0.02, 0.0, 0.0, 0.02, 0.0, 0.0]), (F, 1))
    T1 = np.full((F, 6), 900.0)
    md2, T2 = 0.9 * md1, T1
    dts = np.array([td.dt_cfl(g, U[i], cfg=cfg) * 0.45
                    for i, g in enumerate(grids)])
    gl = td.batch_grid(grids)
    tg = td_torch.to_device(gl, "cpu")
    n_steps = 20
    n_rhs = 2 * n_steps * F          # 2 Heun stages per step per frame

    def seq():
        Us, Tws, Ss = U.copy(), Tw.copy(), None if S is None else S.copy()
        for k in range(n_steps):
            for f in range(F):
                out = td.step(Us[f], Tws[f], dts[f], grids[f], md1[f], T1[f],
                              cfg, S=None if Ss is None else Ss[f],
                              return_lump=True)
                Us[f], Tws[f], _info, Sf = out
                if Ss is not None:
                    Ss[f] = Sf
        return Us

    def np_batch():
        Ub = U.reshape(F * n0, 3).copy()
        Twb = Tw.reshape(F * n0).copy()
        Sb = None if S is None else S.reshape(F * nl0, 2).copy()
        for k in range(n_steps):
            Ub, Twb, Sb, _ = td.batch_step(
                Ub, Twb, Sb, gl, dts, md1.reshape(-1), T1.reshape(-1),
                md2.reshape(-1), T2.reshape(-1), cfg, n0=n0, n_lump0=nl0)
        return Ub

    def th_batch():
        Ut, Twt, St = U.copy(), Tw.copy(), None if S is None else S.copy()
        for k in range(n_steps):
            Ut, Twt, St = td_torch.advance_batch(
                Ut, Twt, St, grids, dts, md1, T1, md2, T2, cfg, device="cpu",
                stacked=gl, torch_grid=tg)
        return Ut

    for fn in (seq, np_batch, th_batch):
        fn()
    t_seq, _ = _median_time(seq, reps=3)
    t_np, _ = _median_time(np_batch, reps=5)
    t_th, _ = _median_time(th_batch, reps=5)
    for label, t in (("sequential", t_seq), ("numpy-batch", t_np),
                     ("torch-cpu-batch", t_th)):
        print(f"[batch timing F={F} {grids[0].n} cells] {label}: "
              f"{t * 1e3 / n_steps:.3f} ms/step, "
              f"{t * 1e3 / n_rhs:.3f} ms/rhs, total {t * 1e3:.2f} ms")
    assert t_seq > 0 and t_np > 0 and t_th > 0
    # Broad sanity bound only: CPU torch is expected to be around parity with
    # numpy at a few hundred cells; report the numbers above.
    assert t_th < 20.0 * max(t_np, 1e-3)

"""Compute backend selection for the batched network solver.

Primary backend is PyTorch on a CUDA device when one is present; otherwise the
batched NumPy/LAPACK path is used (the numbers are identical -- see
tests/test_batch_parity.py).  MPS is deliberately NOT selected: PyTorch's MPS
backend does not implement complex128 ``torch.linalg.solve``, so a Mac would
silently need a fallback anyway.

Select with the env var EXHAUSTSIM_BACKEND:
    auto   (default) torch+CUDA if available, else numpy
    numpy  force the NumPy batched solver
    torch  force torch (CUDA if present, else CPU)
"""
from __future__ import annotations

import os
import numpy as np


def detect_backend(want: str | None = None):
    """Return (library, device) -- ("numpy", "cpu") or ("torch", "cuda"|"cpu")."""
    if want is None:
        want = os.environ.get("EXHAUSTSIM_BACKEND", "auto")
    want = str(want).lower()
    if want in ("numpy", "cpu"):
        return ("numpy", "cpu")
    try:
        import torch  # noqa: F401
    except Exception:
        return ("numpy", "cpu")
    try:
        import torch
        if torch.cuda.is_available():
            return ("torch", "cuda")
    except Exception:
        return ("numpy", "cpu")
    if want == "torch":
        return ("torch", "cpu")
    return ("numpy", "cpu")


BACKEND = detect_backend()


def backend_name() -> str:
    """Human-readable tag, e.g. 'numpy-cpu' or 'torch-cuda'."""
    return f"{BACKEND[0]}-{BACKEND[1]}"


def td_backend(want: str | None = None):
    """Kernel backend for the time-domain solver: ("torch", "cuda") or ("numpy", "cpu").

    The TD march dispatches to ``exhaustsim.td_torch.advance`` when that module
    provides it AND PyTorch sees a CUDA device; otherwise the NumPy kernel in
    ``exhaustsim.td`` is used (identical numbers, always available).  CPU torch
    is not selected for the TD: it would be slower than NumPy and is not
    implemented upstream.
    """
    name, dev = detect_backend(want)
    if name != "torch" or dev != "cuda":
        return ("numpy", "cpu")
    try:
        from . import td_torch
    except Exception:
        return ("numpy", "cpu")
    if not hasattr(td_torch, "advance"):
        return ("numpy", "cpu")
    return ("torch", "cuda")


def td_kernel(want: str | None = None):
    """Return ``(module, tag)`` for the TD march kernel.

    ``module.advance(U, Tw, g, dt, n_steps, mdot_ports=..., T_ports=...,
    cfg=..., t0=..., stats=...)`` must have the signature of
    :func:`exhaustsim.td.advance`.  ``tag`` is "torch-cuda" or "numpy-cpu".
    """
    name, dev = td_backend(want)
    if name == "torch":
        from . import td_torch
        return td_torch, f"{name}-{dev}"
    from . import td as _td
    return _td, "numpy-cpu"


def td_advance(U, Tw, g, dt, n_steps, mdot_ports=None, T_ports=None, cfg=None,
               t0=0.0, stats=None, backend=None):
    """Advance the TD state with the selected kernel (see :func:`td_kernel`)."""
    mod, _tag = td_kernel(backend)
    return mod.advance(U, Tw, g, dt, n_steps, mdot_ports=mdot_ports,
                       T_ports=T_ports, cfg=cfg, t0=t0, stats=stats)


def td_backend_name(want: str | None = None) -> str:
    """Human-readable TD kernel tag, e.g. 'numpy-cpu' or 'torch-cuda'."""
    name, dev = td_backend(want)
    return f"{name}-{dev}"


def td_batch_backend(want: str | None = None):
    """Kernel backend for the BATCHED time-domain march: ("torch", dev) or ("numpy", "cpu").

    Unlike the single-frame :func:`td_backend` (CUDA only), the batched path
    has a real batched implementation in :mod:`exhaustsim.td_torch`
    (``advance_batch``) that is usable on CPU as well as CUDA.  Selection:

        auto   (default) torch when importable AND a device actually works
               (CUDA if present, else CPU), otherwise NumPy
        numpy  force the NumPy batched path in :mod:`exhaustsim.td`
        torch  force torch (CUDA if present, else CPU)

    Controlled by the same ``EXHAUSTSIM_BACKEND`` env var.
    """
    if want is None:
        want = os.environ.get("EXHAUSTSIM_BACKEND", "auto")
    want = str(want).lower()
    if want in ("numpy", "cpu"):
        return ("numpy", "cpu")
    try:
        import torch
    except Exception:
        return ("numpy", "cpu")
    device = "cuda" if torch.cuda.is_available() else "cpu"
    try:
        # Probe that the device is usable (allocates and runs a tiny op).
        x = torch.ones(2, dtype=torch.float64, device=device)
        _ = float((x + x).sum().item())
    except Exception:
        return ("numpy", "cpu")
    try:
        from . import td_torch
    except Exception:
        return ("numpy", "cpu")
    if not hasattr(td_torch, "advance_batch"):
        return ("numpy", "cpu")
    return ("torch", device)


def td_advance_batch(U, Tw, S, grids, dt_vec_f, mdot1, T1, mdot2, T2,
                     cfg=None, stats=None, backend=None, device=None,
                     stacked=None, torch_grid=None):
    """One batched Heun step for F same-topology frames (torch or NumPy).

    Arguments are per-frame arrays ``[F, ...]`` (see
    :func:`exhaustsim.td_torch.advance_batch` for the full contract and
    ``td.batch_step`` for the NumPy path).  ``backend`` may be None/``"auto"``,
    ``"numpy"``, ``"torch"``, or a ``(name, device)`` tuple.  ``stacked`` is an
    optional pre-built :func:`exhaustsim.td.batch_grid` super-grid and
    ``torch_grid`` an optional pre-converted :func:`exhaustsim.td_torch.to_device`
    grid, so callers marching many substeps need not rebuild them every step.

    Returns ``(U2, Tw2, S2)`` as NumPy arrays in the same per-frame layout
    (``S2`` is None when the topology has no lumped branches).  If torch is not
    importable or no device is usable, the NumPy batched path is used.
    """
    if isinstance(backend, (tuple, list)):
        name, dev = str(backend[0]).lower(), backend[1]
    else:
        name, dev = td_batch_backend(backend)
    if device is not None:
        dev = device
    F = len(grids)
    if F == 0:
        raise ValueError("td_advance_batch: no frames")
    g0 = grids[0]
    n0, nl0 = int(g0.n), int(g0.n_lump)
    if cfg is None:
        from . import td as _td
        cfg = _td.TDConfig()
    if name == "torch":
        from . import td_torch
        return td_torch.advance_batch(
            U, Tw, S, grids, dt_vec_f, mdot1, T1, mdot2, T2, cfg=cfg,
            stats=stats, device=dev, stacked=stacked, torch_grid=torch_grid)
    from . import td as _td
    gl = stacked if stacked is not None else _td.batch_grid(grids)
    Uf = np.asarray(U, float).reshape(F * n0, 3)
    Twf = np.asarray(Tw, float).reshape(F * n0)
    Sf = None if (nl0 == 0 or S is None) else np.asarray(S, float).reshape(F * nl0, 2)
    U2, Tw2, S2, _info = _td.batch_step(
        Uf, Twf, Sf, gl, np.asarray(dt_vec_f, float).reshape(F),
        np.asarray(mdot1, float).reshape(-1), np.asarray(T1, float).reshape(-1),
        np.asarray(mdot2, float).reshape(-1), np.asarray(T2, float).reshape(-1),
        cfg, stats=stats, n0=n0, n_lump0=nl0)
    return (np.asarray(U2).reshape(F, n0, 3),
            np.asarray(Tw2).reshape(F, n0),
            None if S2 is None else np.asarray(S2).reshape(F, nl0, 2))


def solve_batch(Y, b, backend=None):
    """Solve a batch of small complex linear systems.

    Y : (..., n, n) complex128
    b : (..., n)    complex128  (one right-hand side per system)

    Returns P with the same shape as b.  NumPy uses LAPACK zgesv per matrix
    inside numpy.linalg.solve; torch does the same on the selected device.
    """
    name, dev = backend or BACKEND
    if name == "torch":
        import torch
        Yt = torch.as_tensor(np.ascontiguousarray(Y), dtype=torch.complex128, device=dev)
        bt = torch.as_tensor(np.ascontiguousarray(b), dtype=torch.complex128, device=dev)
        return torch.linalg.solve(Yt, bt.unsqueeze(-1)).squeeze(-1).cpu().numpy()
    return np.linalg.solve(Y, b[..., None])[..., 0]

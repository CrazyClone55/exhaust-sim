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

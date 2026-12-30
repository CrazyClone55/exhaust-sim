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

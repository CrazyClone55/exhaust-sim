"""Shared pytest configuration for the exhaust-sim invariant suite."""
from __future__ import annotations

import json
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

# tests/test_js_parity.py is a standalone script that calls sys.exit() at import
# time; it is exercised through a subprocess from tests/test_invariants.py so it
# must never be collected as a test module itself.
collect_ignore = ["test_js_parity.py"]


@pytest.fixture(scope="session")
def preset():
    return json.loads((ROOT / "data" / "e46m3_stock.json").read_text())


@pytest.fixture(scope="session")
def eng(preset):
    from exhaustsim import sweep
    return sweep.engine_from_dict(preset["engine"])

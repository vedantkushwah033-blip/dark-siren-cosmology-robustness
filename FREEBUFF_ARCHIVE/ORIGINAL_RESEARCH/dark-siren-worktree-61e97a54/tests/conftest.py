"""Session fixtures for the per-cell pipeline tests (lazy: built only when a test requests them)."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cell_pipeline_helpers as h  # noqa: E402

# In-process imports of the package work from a plain checkout (an installed copy resolves to the same code in CI).
if str(h.SRC) not in sys.path:
    sys.path.insert(0, str(h.SRC))


@pytest.fixture(scope="session")
def clean_run(tmp_path_factory) -> Path:
    """A complete, audited cell-mode run (20 cells). Tests must copy it before mutating."""
    out = tmp_path_factory.mktemp("clean_run") / "run"
    proc = h.run_runner(out, h.DESIGN_STD)
    assert proc.returncode == 0, proc.stderr[-3000:]
    assert h.audit_json(h.run_audit(out))["status"] == "PASS"
    return out


@pytest.fixture(scope="session")
def mini_run(tmp_path_factory) -> Path:
    """A complete cell-mode run (10 cells) used as the determinism baseline."""
    out = tmp_path_factory.mktemp("mini_run") / "run"
    proc = h.run_runner(out, h.DESIGN_MINI)
    assert proc.returncode == 0, proc.stderr[-3000:]
    return out


@pytest.fixture(scope="session")
def sizes_run(tmp_path_factory) -> Path:
    """A complete run with two validation sizes (20 cells): the isolation baseline."""
    out = tmp_path_factory.mktemp("sizes_run") / "run"
    proc = h.run_runner(out, h.DESIGN_SIZES)
    assert proc.returncode == 0, proc.stderr[-3000:]
    return out


@pytest.fixture(scope="session")
def mixed_run(tmp_path_factory) -> Path:
    """A run whose frozen protocol enables SUPPORT_BOUNDARY_MODE and in which it fires for some cells."""
    out = tmp_path_factory.mktemp("mixed_run") / "run"
    proc = h.run_runner(out, h.DESIGN_MIXED, rules=h.MIXED_RULES)
    assert proc.returncode == 0, proc.stderr[-3000:]
    return out

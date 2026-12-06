#!/usr/bin/env python3
"""Integrity tests for the committed extended grid-convergence artifacts.

These tests checksum the archived files and check the summary schema.  They
skip when the artifact directory is absent (for example in a checkout that does
not include the generated archive).  Checksums are accepted either on raw bytes
or on LF-normalised bytes because ``core.autocrlf`` rewrites text files on
Windows checkouts.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
ART = ROOT / "artifacts" / "paper3_grid_convergence_extended_20261206"

pytestmark = pytest.mark.skipif(
    not ART.exists(), reason="extended grid-convergence artifact not present"
)


def _accepted_hashes(path: Path) -> set[str]:
    raw = path.read_bytes()
    return {
        hashlib.sha256(raw).hexdigest(),
        hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest(),
    }


def test_manifest_checksums_match_files():
    manifest = json.loads((ART / "paper3_grid_convergence_extended_manifest.json").read_text())
    files = manifest["files_sha256"]
    assert files, "manifest lists no files"
    for name, expected in files.items():
        path = ART / name
        assert path.is_file(), f"manifest references missing file {name}"
        assert expected in _accepted_hashes(path), f"checksum mismatch for {name}"


def test_summary_schema_and_recommendation():
    summary = json.loads((ART / "paper3_grid_convergence_extended_summary.json").read_text())
    assert summary["status"] == "completed_grid_diagnostic"
    assert summary["seeds"]
    assert "checks" in summary and isinstance(summary["checks"], dict)
    assert summary["checks"]["support_55_85_truncates_lower_edge"] is True
    assert summary["checks"]["support_55_85_upper_edge_not_truncated"] is True
    rec = summary["recommended_production_grid"]
    assert rec["H0_bounds"] == [10.0, 120.0]
    assert rec["n_h"] == 221
    assert rec["n_alpha"] == 9
    assert rec["n_beta"] == 9
    assert rec["n_z"] == 90
    assert rec["cheaper_numerically_equivalent"]["H0_bounds"] == [20.0, 100.0]
    assert rec["cheaper_numerically_equivalent"]["n_h"] == 161
    # The quantile-accuracy checks at n_h=111 must fail honestly at this threshold.
    assert summary["checks"]["h0_n111_vs_n221_median_below_0.15"] is False
    assert summary["checks"]["h0_n111_vs_n221_tv_below_0.02"] is False


def test_ladder_csvs_are_populated_for_every_seed():
    summary = json.loads((ART / "paper3_grid_convergence_extended_summary.json").read_text())
    seeds = set(summary["seeds"])
    for name, key in [
        ("paper3_grid_support_sensitivity.csv", "h0_min"),
        ("paper3_grid_h0_ladder.csv", "n_h"),
        ("paper3_grid_nz_ladder.csv", "n_z"),
    ]:
        df = pd.read_csv(ART / name)
        assert not df.empty, name
        assert set(df["seed"]) == seeds, name
        assert key in df.columns, name


def test_support_sensitivity_contains_all_bounds():
    df = pd.read_csv(ART / "paper3_grid_support_sensitivity.csv")
    bounds = set(zip(df["h0_min"], df["h0_max"]))
    assert {(55.0, 85.0), (20.0, 100.0), (10.0, 120.0)} <= bounds

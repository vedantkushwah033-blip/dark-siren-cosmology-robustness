#!/usr/bin/env python3
"""Tests for the Paper 3 posterior-grid convergence study helpers.

These tests exercise the reusable numerics in
``scripts/run_paper3_grid_convergence.py`` on tiny synthetic inputs.  They do
not run the full convergence ladder (which takes minutes); the end-to-end run
is archived under ``artifacts/paper3_grid_convergence_extended_20261206``.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest
from scipy.special import logsumexp

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "paper3_grid_convergence", ROOT / "scripts" / "run_paper3_grid_convergence.py"
)
conv = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(conv)


def gaussian_logpost(hgrid, center, sigma):
    return -0.5 * ((hgrid - center) / sigma) ** 2


def test_nested_indices_are_exact_subsets():
    idx = conv.nested_indices(221, 45)
    assert len(idx) == 45
    assert idx[0] == 0 and idx[-1] == 220
    # Spacing must be exactly 5 (220 / 44), so the subset is uniform.
    assert np.all(np.diff(idx) == 5)


def test_nested_indices_reject_non_divisible_grid():
    with pytest.raises(ValueError):
        conv.nested_indices(10, 3)


def test_marginal_recovers_gaussian_center_and_normalizes():
    hgrid = np.linspace(10.0, 120.0, 221)
    agrid = np.linspace(-0.2, 1.8, 3)
    bgrid = np.linspace(-2.8, 0.2, 3)
    logpost = gaussian_logpost(hgrid, 65.0, 3.0)[None, None, :] * np.ones(
        (len(agrid), len(bgrid), 1)
    )
    r = conv.marginal_from_logpost(logpost, hgrid, agrid, bgrid)
    assert abs(r["median"] - 65.0) < 0.3
    assert r["lo68"] < r["median"] < r["hi68"]
    assert r["lo95"] < r["lo68"] < r["hi68"] < r["hi95"]
    assert abs(r["normalization"] - 1.0) < 1e-12
    assert np.isfinite(r["log_evidence"])


def test_bin_masses_sum_to_one_and_match_cdf():
    edges = np.array([0.0, 1.0, 2.0, 3.0])
    hgrid = np.array([0.0, 1.0, 2.0, 3.0])
    ph = np.array([0.1, 0.2, 0.3, 0.4])
    masses = conv.bin_masses(hgrid, ph, edges)
    assert masses.shape == (3,)
    assert abs(masses.sum() - 1.0) < 1e-12
    # First bin must include the atom at the lower boundary.
    assert abs(masses[0] - (ph[0] + ph[1])) < 1e-12
    cdf = np.cumsum(ph)
    assert np.allclose(masses[1:], np.diff(np.interp(edges[1:], hgrid, cdf, left=0, right=1)))


def test_compare_identical_marginals_is_zero():
    hgrid = np.linspace(10.0, 120.0, 111)
    ph = np.exp(gaussian_logpost(hgrid, 60.0, 5.0))
    ph /= ph.sum()
    r = {
        "hgrid": hgrid,
        "h0_marginal": ph,
        "median": 60.0, "lo68": 55.0, "hi68": 65.0,
        "lo95": 50.0, "hi95": 70.0, "log_evidence": -10.0,
    }
    edges = np.linspace(10.0, 120.0, 221)
    c = conv.compare(r, r, edges)
    assert abs(c["delta_median"]) < 1e-12
    assert abs(c["total_variation_distance"]) < 1e-12
    assert abs(c["max_abs_cdf_difference"]) < 1e-12
    assert abs(c["delta_log_evidence"]) < 1e-12


def test_compute_logpost_is_finite_on_tiny_grid():
    data = conv.m.simulate(20261206)
    hgrid = np.linspace(40.0, 80.0, 3)
    agrid = np.array([0.4, 0.8])
    bgrid = np.array([-1.8, -1.0])
    lp = conv.compute_logpost(data, hgrid, agrid, bgrid, n_z=8)
    assert lp.shape == (2, 2, 3)
    assert np.all(np.isfinite(lp))
    # The evidence must not overflow/underflow to a constant.
    assert np.ptp(logsumexp(lp, axis=2)) > 0.0

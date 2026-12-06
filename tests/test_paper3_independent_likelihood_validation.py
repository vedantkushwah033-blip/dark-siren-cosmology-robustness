"""Regression tests for the independent exact-likelihood validation.

These tests compare the production partition-sum likelihood against a direct
enumeration of Poisson cell-count vectors.  They are independent of the
production algorithm: the reference implementation never uses set partitions or
``coefficient_C``.
"""
import importlib.util
from pathlib import Path

ROOT = Path(__file__).parents[1]
SCRIPT = ROOT / "scripts" / "validate_paper3_exact_likelihood_independent.py"
spec = importlib.util.spec_from_file_location("paper3_validate", SCRIPT)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


def _config(**overrides):
    cfg = dict(n_bins=5, n_obs=4, n_events=4, h0=70.0, h0_true=70.0,
               alpha=m.m.ALPHA_TRUE, beta=m.m.BETA_TRUE, lam=3.0,
               n_max=12, mc_draws=20000, seed=104)
    cfg.update(overrides)
    return cfg


def test_partition_sum_matches_bruteforce_for_one_to_four_events():
    for k in (1, 2, 3, 4):
        r = m.run_case(f"k{k}", _config(n_events=k, seed=100 + k))
        assert r["brute_force_truncation_tail_mass"] < 1e-9, r
        assert r["abs_relative_difference"] < 1e-8, r
        assert r["abs_relative_difference"] < 1e-8
        assert abs(r["mc_z_score"]) < 5.0, r


def test_extra_mu_power_variant_is_rejected():
    r = m.run_case("wrong", _config(n_events=4, lam=6.0, n_max=14, seed=105))
    assert r["abs_wrong_relative_difference"] > 1e-2, r
    assert r["abs_relative_difference"] < 1e-8, r


def test_more_bins_still_matches():
    r = m.run_case("bins4", _config(n_bins=4, n_obs=3, n_events=4, n_max=12, seed=110))
    assert r["brute_force_truncation_tail_mass"] < 1e-9, r
    assert r["abs_relative_difference"] < 1e-8, r

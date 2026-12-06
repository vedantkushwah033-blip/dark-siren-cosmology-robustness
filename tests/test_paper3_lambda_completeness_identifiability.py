from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import run_paper3_lambda_completeness_identifiability as experiment


def test_constant_completeness_simulation_is_reproducible():
    a = experiment.simulate_constant(20261209)
    b = experiment.simulate_constant(20261209)
    assert np.array_equal(a["z_parent"], b["z_parent"])
    assert np.array_equal(a["observed"], b["observed"])
    assert np.array_equal(a["d_obs"], b["d_obs"])
    assert len(a["z_obs"]) + len(a["z_miss"]) == a["n_parent"]


def test_joint_lambda_completeness_posterior_normalizes():
    data = experiment.simulate_constant(20261210)
    posterior, fit = experiment.fit_grid(data)
    assert posterior.shape == (len(experiment.LAMBDA_GRID), len(experiment.C_GRID))
    assert np.isfinite(posterior).all()
    assert np.all(posterior >= 0)
    assert np.isclose(posterior.sum(), 1.0, atol=1e-10)
    assert -1.0 <= fit["posterior_correlation_lambda_c"] <= 1.0
    assert 0.0 <= fit["posterior_boundary_mass"] <= 1.0

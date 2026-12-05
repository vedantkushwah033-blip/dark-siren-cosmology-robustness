import importlib.util
from pathlib import Path
import numpy as np

SCRIPT = Path(__file__).parents[1] / "scripts" / "run_paper3_missing_galaxies_pilot.py"
spec = importlib.util.spec_from_file_location("paper3_pilot", SCRIPT)
paper3 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(paper3)

def test_redshift_density_normalizes():
    z = np.linspace(paper3.Z_MIN, paper3.Z_MAX, 20001)
    assert abs(np.trapezoid(paper3.redshift_pdf(z), z) - 1.0) < 2e-4

def test_luminosity_distance_is_positive_and_increasing():
    z = np.linspace(paper3.Z_MIN, paper3.Z_MAX, 100)
    d = paper3.distance_base(z)
    assert np.all(d > 0) and np.all(np.diff(d) > 0)

def test_simulation_is_reproducible():
    a, b = paper3.simulate_dataset(123456), paper3.simulate_dataset(123456)
    assert a["n_parent"] == b["n_parent"]
    assert np.array_equal(a["z_parent"], b["z_parent"])
    assert np.array_equal(a["observed"], b["observed"])
    assert np.array_equal(a["host_idx"], b["host_idx"])
    assert len(a["z_obs"]) + len(a["z_miss"]) == a["n_parent"]

def test_joint_posterior_normalizes_and_is_finite():
    data = paper3.simulate_dataset(20261205)
    summary, posterior = paper3.fit_dataset(data)
    assert abs(summary["posterior_joint_normalization"] - 1.0) < 1e-10
    for arm in ("hierarchical", "observed_only", "oracle_simulation_only"):
        s = summary[arm]
        assert np.isfinite(s["median"])
        assert s["lo95"] < s["median"] < s["hi95"]
        assert abs(s["normalization"] - 1.0) < 1e-10
    assert np.isclose(sum(posterior["hierarchical_h0_posterior"]), 1.0)

def test_missing_population_is_explicit():
    summary, _ = paper3.fit_dataset(paper3.simulate_dataset(98765))
    assert summary["n_missing_true_simulation"] > 0
    assert summary["n_observed"] + summary["n_missing_true_simulation"] == summary["n_parent"]

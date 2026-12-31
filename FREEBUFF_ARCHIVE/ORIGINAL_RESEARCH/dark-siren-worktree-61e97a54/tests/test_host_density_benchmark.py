import numpy as np
import pytest
from dark_siren_robustness.host_density_benchmark import posterior_summary, run_benchmark

def test_posterior_summary_normalizes_and_recovers_symmetric_peak():
    grid = np.linspace(50, 90, 1001)
    result = posterior_summary(grid, -0.5*((grid-70)/2)**2)
    assert result["posterior_integral"] == pytest.approx(1.0, abs=1e-10)
    assert result["posterior_mean"] == pytest.approx(70.0, abs=1e-3)
    assert result["ci68_low"] < 70 < result["ci68_high"]

def test_three_arms_share_each_replicate_and_return_valid_posteriors():
    rows, summary = run_benchmark(n_replicates=1, n_parent=1200, n_detected=8,
                                  seed=55123, h0_points=51, z_points=201)
    assert set(rows.arm) == {"oracle", "catalogue_only", "known_completeness"}
    assert len(rows) == 3
    assert rows.posterior_integral.between(0.999999, 1.000001).all()
    assert rows.posterior_grid_json.map(lambda value: isinstance(value, str)).all()
    assert rows.posterior_density_json.map(lambda value: isinstance(value, str)).all()
    assert rows.posterior_density_sha256.str.fullmatch(r"[0-9a-f]{64}").all()
    assert summary["artifact_schema_version"] == 2
    assert rows.ci68_width.gt(0).all()
    assert len(summary["aggregate_metrics"]) == 3
    assert summary["status"] == "synthetic_exploratory_benchmark_not_real_H0_measurement"

def test_rejects_too_coarse_grid():
    with pytest.raises(ValueError, match="grid"):
        run_benchmark(n_replicates=1, h0_points=10)

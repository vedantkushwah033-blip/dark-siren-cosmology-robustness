from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import run_paper3_lambda_completeness_comparison as experiment


def test_catalogue_only_and_joint_posteriors_are_normalized():
    data = experiment.BASE.simulate_constant(20261210)
    posts, summaries = experiment.fit_comparison(data)
    assert set(posts) == {"catalogue_only", "catalogue_plus_dark_sirens"}
    for arm in posts.values():
        assert arm.shape == (len(experiment.LAMBDA_GRID), len(experiment.C_GRID))
        assert np.isfinite(arm).all()
        assert np.all(arm >= 0)
        assert np.isclose(arm.sum(), 1.0, atol=1e-10)
    assert -1 <= summaries["catalogue_only"]["posterior_correlation_lambda_c"] <= 1
    assert -1 <= summaries["catalogue_plus_dark_sirens"]["posterior_correlation_lambda_c"] <= 1

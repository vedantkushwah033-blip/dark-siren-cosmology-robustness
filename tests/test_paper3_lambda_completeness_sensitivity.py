from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import run_paper3_lambda_completeness_sensitivity as sensitivity


def test_sensitivity_configurations_cover_truth_and_change_grid_or_bins():
    for cfg in sensitivity.CONFIGS.values():
        lo,hi,n=cfg["lambda"]
        clo,chi,cn=cfg["completeness"]
        assert lo < sensitivity.CMP.LAMBDA_TRUE < hi
        assert clo < sensitivity.CMP.C_TRUE < chi
        assert n >= 3 and cn >= 3 and cfg["bins"] >= 2
    assert len({cfg["bins"] for cfg in sensitivity.CONFIGS.values()}) > 1

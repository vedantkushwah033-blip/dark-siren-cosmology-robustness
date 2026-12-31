"""Cross-check audit pseudo-targets against the repository's dsr_theory code."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import trapezoid

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import dark_siren_audit as A  # noqa: E402

WT = HERE.parents[2]
sys.path.insert(0, str(WT / "research" / "project_completion" / "scripts"))
import dsr_theory as T  # noqa: E402

OUT = HERE.parent / "results"
H0 = np.linspace(55.0, 85.0, 61)  # same grid used in the earlier repository check


def main() -> None:
    z = A.zgrid(1001)
    rows = []
    for scenario in ["S0", "S1", "S2", "S3", "S4", "S5"]:
        f_true_raw, f_work_raw, _ = A.host_density_parts(scenario, z)
        f_true = f_true_raw / trapezoid(f_true_raw, z)
        f_work = f_work_raw / trapezoid(f_work_raw, z)
        own, _ = A.pseudo_target(f_true, f_work, z, H0)
        mean, sv = T.expected_log_likelihood(H0, z, f_work, f_true, 70.0, 140.0, 250.0, d_points=300)
        repo, _ = T.argmax_parabolic(H0, mean)
        rows.append(dict(scenario=scenario, own_target_41grid=own, repo_dsr_theory_target=repo,
                         abs_difference=abs(own - repo)))
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "dark_siren_crosscheck.csv", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()

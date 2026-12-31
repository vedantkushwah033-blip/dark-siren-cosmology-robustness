"""Counterexample: matching the first moment of redshift is not sufficient for
the nonlinear dark-siren H0 target.

We construct f_eps(z) = f_true(z) (1 + eps h(z)), where h is the degree-2
polynomial orthogonal to 1 and z under the true host distribution.  Thus
E_eps[z] = E_true[z] exactly, but variance and H0 target can change.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import dark_siren_audit as A  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "results"


def moments(f: np.ndarray, z: np.ndarray) -> dict:
    f = f / trapezoid(f, z)
    m1 = trapezoid(z * f, z)
    m2 = trapezoid((z - m1) ** 2 * f, z)
    return {"mean": float(m1), "variance": float(m2)}


def main() -> None:
    z = A.zgrid(1001)
    f_true_raw, _, _ = A.host_density_parts("S0", z)
    f_true = f_true_raw / trapezoid(f_true_raw, z)
    m = moments(f_true, z)
    m1, m2 = m["mean"], m["variance"]
    ez = trapezoid(z * f_true, z)
    ez2 = trapezoid(z * z * f_true, z)
    ez3 = trapezoid(z ** 3 * f_true, z)
    a = (ez3 - ez * ez2) / (ez2 - ez * ez)
    b = ez2 - a * ez
    h = z * z - a * z - b
    # Numerical normalisation checks for orthogonality.
    orth1 = float(trapezoid(h * f_true, z))
    orthz = float(trapezoid(z * h * f_true, z))
    rows = []
    for eps in [0.0, 0.2, 0.4, 0.8]:
        bump = 1.0 + eps * h
        if np.min(bump) <= 0:
            continue
        f_eps = f_true * bump
        f_eps = f_eps / trapezoid(f_eps, z)
        target, vals = A.pseudo_target(f_true, f_eps, z)
        rows.append({
            "eps": eps,
            "mean_z": moments(f_eps, z)["mean"],
            "variance_z": moments(f_eps, z)["variance"],
            "mean_difference": moments(f_eps, z)["mean"] - m1,
            "variance_difference": moments(f_eps, z)["variance"] - m2,
            "h0_pseudo_target": float(target),
            "h0_distortion": float(target - A.H0_TRUE),
            "l1_density_difference": float(trapezoid(np.abs(f_eps - f_true), z)),
        })
    out = {
        "true_mean_z": m1, "true_variance_z": m2,
        "orthogonality_integral_h": orth1, "orthogonality_integral_z_h": orthz,
        "rows": rows,
    }
    (OUT / "counterexample_mean_vs_distribution.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()

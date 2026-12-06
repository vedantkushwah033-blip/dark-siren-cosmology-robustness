#!/usr/bin/env python3
"""Independent cross-validation of the Paper 3 PPP denominator coefficient.

Compares the Poisson-series expectation with a Gamma-integral representation.
The integral is evaluated after scaling u=(mu+n_obs+r)t to avoid a narrow
near-zero peak when mu is large. This validates C_r only; it does not validate
the full shared-latent likelihood or its posterior.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.special import gammaln
from scipy.stats import poisson


def coefficient_series(mu: float, n_obs: int, k: int, r: int) -> float:
    """E[(n_obs+r+Q)^(-k)] for Q~Poisson(mu), by a truncated series."""
    if mu < 0 or n_obs < 0 or k < 1 or r < 0:
        raise ValueError("Require mu>=0, n_obs>=0, k>=1, r>=0.")
    a = n_obs + r
    if a == 0:
        if mu == 0:
            raise ValueError("Coefficient is singular when a=mu=0.")
        # Q=0 has positive probability and a zero denominator.
        raise ValueError("Coefficient is singular when n_obs+r=0.")
    upper = max(100, int(math.ceil(mu + 14 * math.sqrt(mu + 1) + 100)))
    q = np.arange(upper + 1)
    log_terms = poisson.logpmf(q, mu) - k * np.log(a + q)
    peak = float(np.max(log_terms))
    return float(math.exp(peak) * np.exp(log_terms - peak).sum())


def coefficient_gamma_integral(
    mu: float, n_obs: int, k: int, r: int,
    *, epsrel: float = 2e-12,
) -> tuple[float, float]:
    """Independent Gamma-integral evaluation, with stable variable scaling."""
    if mu < 0 or n_obs < 0 or k < 1 or r < 0:
        raise ValueError("Require mu>=0, n_obs>=0, k>=1, r>=0.")
    a = n_obs + r
    if a == 0:
        raise ValueError("Integral representation requires n_obs+r>0.")
    scale = mu + a
    log_gamma = float(gammaln(k))

    def integrand(u: float) -> float:
        if u == 0.0 and k > 1:
            return 0.0
        exponent = -a * u / scale + mu * math.expm1(-u / scale)
        return math.exp((k - 1) * math.log(u) - log_gamma + exponent) if u > 0 else 1.0

    integral, error = quad(
        integrand, 0.0, np.inf, epsabs=1e-11, epsrel=epsrel, limit=300
    )
    value = integral / (scale ** k)
    abs_error = error / (scale ** k)
    return float(value), float(abs_error)


def run_grid(output_dir: Path) -> dict:
    output_dir.mkdir(parents=True, exist_ok=True)
    mus = [0.01, 0.1, 1, 10, 20, 100, 500, 1200]
    n_obs_values = [1, 5, 50, 500]
    ks = [1, 2, 4, 8]
    rs = [0, 1, 2, 4]
    rows = []
    for mu in mus:
        for n_obs in n_obs_values:
            for k in ks:
                for r in rs:
                    series = coefficient_series(mu, n_obs, k, r)
                    integral, quad_error = coefficient_gamma_integral(mu, n_obs, k, r)
                    rel = abs(series - integral) / abs(series)
                    rows.append({
                        "mu": mu, "n_obs": n_obs, "K": k, "r": r,
                        "poisson_series": series,
                        "scaled_gamma_integral": integral,
                        "relative_difference": rel,
                        "estimated_quad_abs_error": quad_error,
                    })
    frame = pd.DataFrame(rows)
    frame.to_csv(output_dir / "paper3_ppp_coefficient_crossvalidation.csv", index=False)
    max_rel = float(frame["relative_difference"].max())
    report = {
        "status": "PASS" if max_rel < 1e-9 else "FAIL",
        "cases": int(len(frame)),
        "max_relative_difference": max_rel,
        "median_relative_difference": float(frame["relative_difference"].median()),
        "cases_relative_difference_gt_1e-9": int((frame["relative_difference"] > 1e-9).sum()),
        "parameter_grid": {"mu": mus, "n_obs": n_obs_values, "K": ks, "r": rs},
        "method": "Poisson-series expectation versus Gamma-integral representation after u=(mu+n_obs+r)t scaling",
        "scope": "Validates the scalar coefficient C_r only, not the full likelihood or posterior.",
        "numerical_note": "Scaling prevents adaptive quadrature from missing the narrow near-zero peak at large mu.",
    }
    (output_dir / "paper3_ppp_coefficient_crossvalidation.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    if report["status"] != "PASS":
        raise RuntimeError(f"Coefficient cross-validation failed: {report}")
    return report


def self_test() -> None:
    for mu in (0.0, 0.01, 1.0, 20.0, 1200.0):
        for n_obs in (1, 5, 50):
            for k in (1, 2, 4, 8):
                for r in (0, 1, 3):
                    a = coefficient_series(mu, n_obs, k, r)
                    b, _ = coefficient_gamma_integral(mu, n_obs, k, r)
                    assert math.isfinite(a) and a > 0
                    assert abs(a - b) / a < 1e-9
    try:
        coefficient_series(0.0, 0, 1, 0)
    except ValueError:
        pass
    else:
        raise AssertionError("Singular zero-denominator case was not rejected.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=Path("artifacts/paper3_coefficient_crossvalidation_20261206"))
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        print("SELF_TEST=PASS")
    print(json.dumps(run_grid(args.output_dir), indent=2))

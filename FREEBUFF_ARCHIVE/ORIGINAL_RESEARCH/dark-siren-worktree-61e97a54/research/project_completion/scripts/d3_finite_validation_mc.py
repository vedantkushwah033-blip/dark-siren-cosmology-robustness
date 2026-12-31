"""D3: finite-validation behaviour of the logistic inclusion estimator used by arms D and E.

Design facts (read from src/dark_siren_robustness/generative_selection.py, generate_quadratic_logit_inclusion_samples):
  * the validation frame is an iid draw of 500 redshifts from the parent law G, with an independent seed,
    so the validation sample is independent of the catalogue and of the GW events (no finite-population correction,
    no label reuse);
  * validation sizes 100 / 300 / 500 are nested *prefixes* of one random permutation of that iid frame:
    each size is marginally an iid sample; sizes within a replicate are positively correlated;
    different (replicate, gamma) blocks are independent.
What is checked here by Monte Carlo (n_rep independent replicates per gamma):
  (i)   the MAP estimate theta_hat (production prior: N(0, diag(5^2, 2.5^2))) converges to the pseudo-true theta*;
  (ii)  the Laplace posterior covariance A^-1/n used by arm E is the correct sampling covariance only when gamma = 0;
        under misspecification the sandwich A^-1 B A^-1 / n is, and the ratio is reported;
  (iii) Wald coverage of theta* from the Laplace and the sandwich covariances;
  (iv)  nested prefixes: corr(theta_hat_100, theta_hat_500) is compared with sqrt(100/500) (nested) and 0 (independent);
  (v)   the coverage of the true log inclusion odds at the catalogue-relevant points by the Laplace posterior.
Everything is deterministic given --seed.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.special import expit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dsr_theory as T  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "results"
SIZES = (100, 300, 500)


def sample_parent_z(rng, n):
    zz = T.zgrid(20001)
    g = T.parent_density(zz)
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(zz))])
    cdf /= cdf[-1]
    return np.interp(rng.random(n), cdf, zz)


def batched_map(X, y, sd=T.PRIOR_SD, iters=60):
    """Newton MAP for R independent logistic problems at once.  X:(R,n,2) y:(R,n) -> theta:(R,2), hess:(R,2,2)."""
    R = X.shape[0]
    theta = np.zeros((R, 2))
    for _ in range(iters):
        p = expit(np.einsum("rnk,rk->rn", X, theta))
        grad = np.einsum("rnk,rn->rk", X, y - p) - theta / sd ** 2
        hess = np.einsum("rni,rnj,rn->rij", X, X, p * (1 - p)) + np.diag(1 / sd ** 2)
        step = np.linalg.solve(hess, grad[..., None])[..., 0]
        theta = theta + step
        if np.max(np.abs(step)) < 1e-12:
            break
    p = expit(np.einsum("rnk,rk->rn", X, theta))
    hess = np.einsum("rni,rnj,rn->rij", X, X, p * (1 - p)) + np.diag(1 / sd ** 2)
    scores = (y - p)[..., None] * X                                          # per-observation likelihood scores
    return theta, hess, scores, p


def run(gamma, beta, n_rep, seed):
    rng = np.random.default_rng(seed)
    pt = T.pseudo_true_theta(gamma, beta)
    theta_star = pt["theta_star"]
    z = np.stack([sample_parent_z(rng, SIZES[-1]) for _ in range(n_rep)])           # (R, 500) iid frame
    pi, _ = T.true_inclusion(z.ravel(), gamma, beta)
    pi = pi.reshape(z.shape)
    y = (rng.random(z.shape) < pi).astype(float)
    X = np.stack([np.ones_like(z), T.coord(z)], axis=-1)
    out = {"gamma": gamma, "beta": beta, "n_replicates": n_rep, "theta_star": theta_star.tolist(),
           "true_theta_for_correct_spec": [pt["calibration"]["alpha"], beta], "sizes": {}}
    estimates = {}
    for n in SIZES:
        theta, hess, scores, p = batched_map(X[:, :n], y[:, :n])
        estimates[n] = theta
        bread = np.linalg.inv(hess)                                           # Laplace covariance (includes prior)
        meat = np.einsum("rni,rnj->rij", scores, scores)                      # empirical score outer products
        sandwich = bread @ meat @ bread
        err = theta - theta_star
        emp_cov = np.cov(theta.T)
        lap_var = np.einsum("rii->ri", bread)
        sw_var = np.einsum("rii->ri", sandwich)
        z95 = 1.959963984540054
        cover_lap = (np.abs(err) <= z95 * np.sqrt(lap_var)).mean(axis=0)
        cover_sw = (np.abs(err) <= z95 * np.sqrt(sw_var)).mean(axis=0)
        # population-level predictions (no prior): A^-1/n and A^-1 B A^-1/n
        Ainv = np.linalg.inv(pt["A"])
        pred_lap = np.diag(Ainv) / n
        pred_sw = np.diag(Ainv @ pt["B"] @ Ainv) / n
        mc_se_cov = 1.96 * np.sqrt((1 - cover_lap) * cover_lap / n_rep)
        out["sizes"][str(n)] = {
            "mean_error_theta_minus_theta_star": err.mean(axis=0).tolist(),
            "mc_se_of_mean_error": (err.std(axis=0, ddof=1) / np.sqrt(n_rep)).tolist(),
            "empirical_variance": np.diag(emp_cov).tolist(),
            "mean_laplace_variance": lap_var.mean(axis=0).tolist(),
            "mean_sandwich_variance": sw_var.mean(axis=0).tolist(),
            "population_prediction_laplace_variance": pred_lap.tolist(),
            "population_prediction_sandwich_variance": pred_sw.tolist(),
            "empirical_over_laplace_variance": (np.diag(emp_cov) / lap_var.mean(axis=0)).tolist(),
            "empirical_over_sandwich_variance": (np.diag(emp_cov) / sw_var.mean(axis=0)).tolist(),
            "wald95_coverage_of_theta_star_laplace": cover_lap.tolist(),
            "wald95_coverage_of_theta_star_sandwich": cover_sw.tolist(),
            "coverage_binomial_mc_halfwidth": mc_se_cov.tolist(),
            "fraction_with_separation_or_boundary_fit": float(np.mean(np.max(np.abs(theta), axis=1) > 12.0))}
    # nested prefixes: correlation of the estimates across sizes within a replicate
    def corr(a, b, k):
        return float(np.corrcoef(estimates[a][:, k], estimates[b][:, k])[0, 1])
    out["nested_prefix_correlation"] = {
        "corr_100_500_slope": corr(100, 500, 1), "corr_100_300_slope": corr(100, 300, 1),
        "corr_300_500_slope": corr(300, 500, 1),
        "reference_sqrt_n1_over_n2_for_nested_samples": {"100_500": float(np.sqrt(100 / 500)),
                                                          "100_300": float(np.sqrt(100 / 300)),
                                                          "300_500": float(np.sqrt(300 / 500))},
        "reference_for_independent_samples": 0.0}
    # fitted inclusion probability on the support: bias and spread of p_hat(z) against truth and against p*(z)
    zz = np.linspace(0.02, 0.39, 9)
    Xg = T.design(zz)
    truth, _ = T.true_inclusion(zz, gamma, beta)
    pstar = expit(Xg @ theta_star)
    fit = {}
    for n in SIZES:
        phat = expit(estimates[n] @ Xg.T)
        fit[str(n)] = {"z": zz.tolist(), "true_pi": truth.tolist(), "pseudo_true_p_star": pstar.tolist(),
                       "mean_phat": phat.mean(axis=0).tolist(), "sd_phat": phat.std(axis=0, ddof=1).tolist(),
                       "min_phat_over_replicates": phat.min(axis=0).tolist()}
    out["fitted_probability_profile"] = fit
    out["max_abs_pi_minus_pstar_on_support"] = float(np.max(np.abs(
        T.true_inclusion(T.zgrid(1001), gamma, beta)[0] - expit(T.design(T.zgrid(1001)) @ theta_star))))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicates", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=20261126)
    ap.add_argument("--beta", type=float, default=-3.9)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    started = time.time()
    results = {"seed": args.seed, "replicates": args.replicates, "beta": args.beta, "by_gamma": []}
    for gamma in (-1.0, 0.0, 1.0):
        results["by_gamma"].append(run(gamma, args.beta, args.replicates, args.seed + int(10 * gamma)))
        print(f"gamma={gamma:+.1f} done ({time.time() - started:.0f}s)", flush=True)
    (OUT / "d3_finite_validation_mc.json").write_text(json.dumps(results, indent=1, default=float))
    print("wrote", OUT / "d3_finite_validation_mc.json")

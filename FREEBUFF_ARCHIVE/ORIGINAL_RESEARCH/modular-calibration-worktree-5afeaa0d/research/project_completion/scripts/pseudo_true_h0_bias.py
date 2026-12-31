"""D3/misspecification: population-limit ("pseudo-true") H0 bias of every arm, as a function of gamma, beta and #events.

For each arm the host density that enters the per-event selected likelihood has, in the limit of an infinite
catalogue and an infinite validation sample (and *without* KDE smoothing), the closed form below
(lambda = latent galaxy intensity, w = host weight, pi = true inclusion, p* = sigma(theta*' x) with theta* the
pseudo-true logistic coefficients):

    truth / B parent oracle  f ~ lambda w
    C known-probability IPW  f ~ lambda pi w / pi = lambda w
    A catalogue only         f ~ lambda pi w
    D (and E in the limit)   f ~ lambda pi w / p*

The pseudo-true H0 of an arm maximises E_d[log L(H0; d | f_arm)] where d is the observed distance of a detected
event generated with H0 = 70 from the *true* host law lambda w.  Everything is deterministic quadrature; a Monte
Carlo cross-check with independently simulated events is included so that the quadrature itself is validated.

Outputs (research/project_completion/results/): pseudo_true_h0.json.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.special import expit, ndtr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dsr_theory as T  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "results"
H0_TRUE, SIGMA, THRESH = 70.0, 140.0, 250.0
H0_GRID = np.linspace(58.0, 82.0, 97)          # step 0.25; the pseudo-true values lie well inside
Z = T.zgrid(2001)


def arm_densities(gamma, beta):
    lam, w = T.latent_galaxy_intensity(Z), T.base_weight(Z)
    pi, cal = T.true_inclusion(Z, gamma, beta)
    pt = T.pseudo_true_theta(gamma, beta)
    p_star = expit(T.design(Z) @ pt["theta_star"])

    def norm(f):
        return f / T.trapz(f, Z)
    return {"truth": norm(lam * w), "A_catalogue_only": norm(lam * pi * w), "C_known_probability_ipw": norm(lam * pi * w / pi),
            "D_pseudo_true_plugin_ipw": norm(lam * pi * w / p_star)}, pt, cal


def summarise(gamma, beta, n_events=(10, 30, 100)):
    dens, pt, cal = arm_densities(gamma, beta)
    out = {"gamma": gamma, "beta": beta, "theta_star": pt["theta_star"].tolist(),
           "true_intercept_alpha": cal["alpha"], "achieved_parent_retention": cal["achieved_rate"],
           "pseudo_true_score_residual": pt["score_residual"].tolist(),
           "A_info": pt["A"].tolist(), "B_info": pt["B"].tolist(),
           "inclusion_sandwich_over_model_variance_ratio": [
               float((np.linalg.inv(pt["A"]) @ pt["B"] @ np.linalg.inv(pt["A"]))[i, i] / np.linalg.inv(pt["A"])[i, i])
               for i in range(2)], "arms": {}}
    f_true = dens["truth"]
    for name, f in dens.items():
        mean, score_var = T.expected_log_likelihood(H0_GRID, Z, f, f_true, H0_TRUE, SIGMA, THRESH)
        h0_star, curv = T.argmax_parabolic(H0_GRID, mean)
        i = int(np.clip(np.argmin(np.abs(H0_GRID - h0_star)), 0, len(H0_GRID) - 1))
        info = -curv                                    # per-event model information (negative curvature of E log L)
        v = float(score_var[i])                         # per-event variance of the score at (near) the pseudo-true value
        row = {"pseudo_true_h0": h0_star, "bias": h0_star - H0_TRUE, "per_event_information": info,
               "per_event_score_variance": v}
        for n in n_events:
            sd_model = 1.0 / np.sqrt(n * info)
            sd_sand = np.sqrt(v) / (info * np.sqrt(n))
            b = h0_star - H0_TRUE
            half = 1.959963984540054 * sd_model         # a model-based 95% interval reports this half-width
            cover = float(_norm_cdf((half - b) / sd_sand) - _norm_cdf((-half - b) / sd_sand))
            row[f"N{n}"] = {"model_posterior_sd": sd_model, "sandwich_sd": sd_sand, "bias_over_model_sd": b / sd_model,
                            "predicted_95pct_coverage_of_h0_true": cover,
                            "rmse": float(np.sqrt(b * b + sd_sand ** 2))}
        out["arms"][name] = row
    return out


def _norm_cdf(x):
    return float(ndtr(x))


def monte_carlo_check(gamma, beta, n_sim=400_000, seed=7):
    """Independent check of the quadrature: simulate detected events, average log L(H0) of the catalogue-only model."""
    rng = np.random.default_rng(seed)
    dens, _, _ = arm_densities(gamma, beta)
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (dens["truth"][1:] + dens["truth"][:-1]) * np.diff(Z))])
    cdf /= cdf[-1]
    z = np.interp(rng.random(2 * n_sim), cdf, Z)
    d = C_over(z) + SIGMA * rng.standard_normal(z.size)
    d = d[d >= THRESH][:n_sim]
    f = dens["A_catalogue_only"]
    mean_z = T._mean_matrix(H0_GRID, Z)
    eff = T.trapz(f[None, :] * ndtr((mean_z - THRESH) / SIGMA), Z)
    d_nodes = np.linspace(THRESH, d.max() + 1.0, 900)
    logs = np.array([np.log(T.trapz(f[None, :] * np.exp(-0.5 * ((dd - mean_z) / SIGMA) ** 2) / (SIGMA * np.sqrt(2 * np.pi)), Z)) - np.log(eff)
                     for dd in d_nodes])
    sampled = np.array([np.interp(d, d_nodes, logs[:, k]) for k in range(H0_GRID.size)])
    mean = sampled.mean(axis=1)
    se = sampled.std(axis=1, ddof=1) / np.sqrt(d.size)
    h0_mc, _ = T.argmax_parabolic(H0_GRID, mean)
    quad_mean, _ = T.expected_log_likelihood(H0_GRID, Z, f, dens["truth"], H0_TRUE, SIGMA, THRESH)
    h0_quad, _ = T.argmax_parabolic(H0_GRID, quad_mean)
    # curve difference after centring (the constant is irrelevant to the argmax)
    cm, cq = mean - mean.max(), quad_mean - quad_mean.max()
    return {"gamma": gamma, "n_detected_events_simulated": int(d.size), "pseudo_true_h0_quadrature": h0_quad,
            "pseudo_true_h0_monte_carlo": h0_mc, "abs_difference": abs(h0_mc - h0_quad),
            "max_abs_centred_curve_difference": float(np.max(np.abs(cm - cq))),
            "max_monte_carlo_se_of_curve": float(se.max())}


def C_over(z):
    return T.C_KM_S * z / H0_TRUE


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    started = time.time()
    result = {"definition": __doc__.strip().splitlines()[0], "h0_true": H0_TRUE, "sigma_mpc": SIGMA,
              "detection_threshold_mpc": THRESH, "h0_grid": [float(H0_GRID[0]), float(H0_GRID[-1]), len(H0_GRID)],
              "z_grid_points": len(Z), "gamma_scan_beta_-3.9": [], "beta_scan_gamma_pm1": [], "monte_carlo_validation": []}
    for gamma in (-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0):
        result["gamma_scan_beta_-3.9"].append(summarise(gamma, -3.9))
        print(f"gamma={gamma:+.1f} done ({time.time() - started:.0f}s)", flush=True)
    for beta in (-2.0, -6.0):
        for gamma in (-1.0, 0.0, 1.0):
            result["beta_scan_gamma_pm1"].append(summarise(gamma, beta))
    for gamma in (-1.0, 0.0, 1.0):
        result["monte_carlo_validation"].append(monte_carlo_check(gamma, -3.9))
        print("mc", result["monte_carlo_validation"][-1], flush=True)
    (OUT / "pseudo_true_h0.json").write_text(json.dumps(result, indent=1, default=float))
    print("wrote", OUT / "pseudo_true_h0.json", f"{time.time() - started:.0f}s")

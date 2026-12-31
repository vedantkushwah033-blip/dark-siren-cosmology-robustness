"""Independent dark-siren target-distortion audit.

The script uses the truth-side definitions of the repository's synthetic
low-redshift toy model (latent_galaxy_intensity, base host weight, quadratic
logit inclusion, one-sided distance detection) and re-implements the selected
mixture likelihood independently.  It is not a reproduction of a missing
Paper 3 experiment; it is a new audit experiment.

Scenarios:
  S0  quadratic-logit truth gamma=0, linear-logit working model (correct)
  S1  quadratic-logit truth gamma=1, linear-logit working model (misspecified)
  S2  quadratic-logit truth gamma=1, quadratic-logit working model (correct)
  S3  floor-logit truth floor=0.10, linear-logit working model (misspecified)
  S4  floor-logit truth floor=0.02, linear-logit working model (misspecified)
  S5  outcome-dependent selection truth with interaction, working joint model
      without the interaction (misspecified)

Outputs:
  results/dark_siren_pseudo_targets.csv      deterministic population targets
  results/dark_siren_pseudo_targets.json
  results/dark_siren_simulation.csv          raw replicate-level estimates
  results/dark_siren_summary.csv             per-scenario / per-E summaries
  results/dark_siren_numerical_check.json    binned vs full-host likelihood check
  results/dark_siren_metadata.json
"""
from __future__ import annotations

import json
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.optimize import brentq
from scipy.special import expit, logsumexp, ndtr, log_ndtr
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

C_KM_S = 299_792.458
Z_MIN, Z_MAX = 0.01, 0.40
CENTER, SCALE = 0.205, 0.195
H0_TRUE, SIGMA, THRESH = 70.0, 140.0, 250.0
D_MAX = 3000.0
PRIOR_MIN, PRIOR_MAX = 55.0, 85.0

# Pilot values; larger values can be supplied through command-line arguments.
R_CAT = 6
M_EVENT = 25
E_VALUES = [10, 30, 100, 300]
K_BINS = 120
H0_GRID = np.linspace(PRIOR_MIN, PRIOR_MAX, 41)  # step 0.75
SEED = 2026122602


# --------------------------------------------------------------------------- truth definitions
def zgrid(n: int = 4001) -> np.ndarray:
    return np.linspace(Z_MIN, Z_MAX, n)


def latent_galaxy_intensity(z: np.ndarray) -> np.ndarray:
    z = np.asarray(z, dtype=float)
    return (1.0 + 2.2 * np.exp(-0.5 * ((z - 0.105) / 0.025) ** 2)
            + 1.6 * np.exp(-0.5 * ((z - 0.275) / 0.040) ** 2))


def base_weight(z: np.ndarray) -> np.ndarray:
    z = np.asarray(z, dtype=float)
    return 1.0 + 1.5 * (z - Z_MIN) / (Z_MAX - Z_MIN)


def coord(z: np.ndarray) -> np.ndarray:
    return (np.asarray(z, dtype=float) - CENTER) / SCALE


def design_deg(z: np.ndarray, degree: int) -> np.ndarray:
    x = coord(z)
    cols = [np.ones_like(x), x]
    if degree == 2:
        cols.append(x * x)
    return np.column_stack(cols)


# --------------------------------------------------------------------------- inclusion truths
def quadratic_intercept(gamma: float, beta: float = -3.9, grid: np.ndarray | None = None) -> tuple[float, float]:
    if grid is None:
        grid = zgrid(20001)
    lam = latent_galaxy_intensity(grid)
    norm_const = trapezoid(lam, grid)
    x = coord(grid)
    x2_center = float(trapezoid(lam * x * x, grid) / norm_const)
    if gamma == 0.0:
        return 0.0, x2_center

    def diff(alpha: float) -> float:
        p = expit(alpha + beta * x + gamma * (x * x - x2_center))
        return float(trapezoid(lam * p, grid) / norm_const - trapezoid(
            lam * expit(beta * x), grid) / norm_const)

    return float(brentq(diff, -40.0, 40.0, xtol=1e-13, rtol=1e-13)), x2_center


def quadratic_probability(z: np.ndarray, gamma: float) -> np.ndarray:
    alpha, x2c = quadratic_intercept(gamma)
    x = coord(z)
    return expit(alpha - 3.9 * x + gamma * (x * x - x2c))


def floor_probability(z: np.ndarray, floor: float) -> np.ndarray:
    z = np.asarray(z, dtype=float)
    return floor + (1.0 - floor) / (1.0 + np.exp((z - 0.22) / 0.05))


def outcome_probability(z: np.ndarray) -> np.ndarray:
    return expit(1.5 * coord(z))


@dataclass(frozen=True)
class DGMOT:
    alpha: float
    b: float = -1.5
    c: float = 1.5
    d: float = 2.0
    kappa: float = float(np.log(4.0))


def dgmo_alpha(target_rate: float = 0.35) -> float:
    grid = zgrid(20001)
    lam = latent_galaxy_intensity(grid)
    norm_const = trapezoid(lam, grid)
    py = outcome_probability(grid)
    x = coord(grid)
    def avg(alpha: float) -> float:
        p0 = expit(alpha - 1.5 * x)
        p1 = expit(alpha - 1.5 * x + 1.5 + 2.0 * x)
        return float(trapezoid(lam * ((1 - py) * p0 + py * p1), grid) / norm_const)
    return float(brentq(lambda a: avg(a) - target_rate, -30.0, 30.0, xtol=1e-13))


# --------------------------------------------------------------------------- pseudo-true working models
def pseudo_theta_marginal(pi_func: Callable[[np.ndarray], np.ndarray], degree: int,
                          grid: np.ndarray) -> tuple[np.ndarray, float]:
    lam = latent_galaxy_intensity(grid)
    g = lam / trapezoid(lam, grid)
    pi = pi_func(grid)
    X = design_deg(grid, degree)
    theta = np.zeros(X.shape[1])
    for _ in range(100):
        p = expit(X @ theta)
        score = trapezoid((pi - p)[:, None] * X * g[:, None], grid, axis=0)
        H = np.array([[trapezoid(X[:, i] * X[:, j] * p * (1 - p) * g, grid)
                       for j in range(X.shape[1])] for i in range(X.shape[1])])
        step = np.linalg.solve(H, score)
        theta += step
        if np.max(np.abs(step)) < 1e-12:
            break
    p = expit(X @ theta)
    resid = float(np.max(np.abs(trapezoid((pi - p)[:, None] * X * g[:, None], grid, axis=0))))
    return theta, resid


def pseudo_theta_dgmo_joint(alpha: float, grid: np.ndarray) -> tuple[np.ndarray, float]:
    """Pseudo-true coefficients for the working joint logistic [1, x, y]."""
    lam = latent_galaxy_intensity(grid)
    g = lam / trapezoid(lam, grid)
    py = outcome_probability(grid)
    x = coord(grid)
    p0 = expit(alpha - 1.5 * x)
    p1 = expit(alpha - 1.5 * x + 1.5 + 2.0 * x)
    # Stack y=0 and y=1 quadrature nodes.
    X0 = np.column_stack([np.ones_like(x), x, np.zeros_like(x)])
    X1 = np.column_stack([np.ones_like(x), x, np.ones_like(x)])
    X = np.vstack([X0, X1])
    w = np.concatenate([g * (1 - py), g * py])
    ptrue = np.concatenate([p0, p1])
    theta = np.zeros(3)
    for _ in range(100):
        p = expit(X @ theta)
        score = X.T @ (w * (ptrue - p))
        H = (X * (w * p * (1 - p))[:, None]).T @ X
        step = np.linalg.solve(H, score)
        theta += step
        if np.max(np.abs(step)) < 1e-12:
            break
    p = expit(X @ theta)
    resid = float(np.max(np.abs(X.T @ (w * (ptrue - p)))))
    return theta, resid


# --------------------------------------------------------------------------- likelihood / target
def host_density_parts(name: str, grid: np.ndarray) -> tuple[np.ndarray, np.ndarray, Callable]:
    """Return f_true(z), f_work_limit(z), and a predictor for working pi(z,y)."""
    lam = latent_galaxy_intensity(grid)
    h0 = base_weight(grid)
    if name == "S0":
        pi = quadratic_probability(grid, 0.0)
        th, _ = pseudo_theta_marginal(lambda z: quadratic_probability(z, 0.0), 1, grid)
        pw = expit(design_deg(grid, 1) @ th)
        f_true = lam * h0
        f_work = lam * h0 * pi / pw
        return f_true, f_work, lambda z: expit(design_deg(z, 1) @ th)
    if name == "S1":
        pi = quadratic_probability(grid, 1.0)
        th, _ = pseudo_theta_marginal(lambda z: quadratic_probability(z, 1.0), 1, grid)
        pw = expit(design_deg(grid, 1) @ th)
        f_true = lam * h0
        f_work = lam * h0 * pi / pw
        return f_true, f_work, lambda z: expit(design_deg(z, 1) @ th)
    if name == "S2":
        pi = quadratic_probability(grid, 1.0)
        th, _ = pseudo_theta_marginal(lambda z: quadratic_probability(z, 1.0), 2, grid)
        pw = expit(design_deg(grid, 2) @ th)
        f_true = lam * h0
        f_work = lam * h0 * pi / pw
        return f_true, f_work, lambda z: expit(design_deg(z, 2) @ th)
    if name == "S3":
        pi = floor_probability(grid, 0.10)
        th, _ = pseudo_theta_marginal(lambda z: floor_probability(z, 0.10), 1, grid)
        pw = expit(design_deg(grid, 1) @ th)
        f_true = lam * h0
        f_work = lam * h0 * pi / pw
        return f_true, f_work, lambda z: expit(design_deg(z, 1) @ th)
    if name == "S4":
        pi = floor_probability(grid, 0.02)
        th, _ = pseudo_theta_marginal(lambda z: floor_probability(z, 0.02), 1, grid)
        pw = expit(design_deg(grid, 1) @ th)
        f_true = lam * h0
        f_work = lam * h0 * pi / pw
        return f_true, f_work, lambda z: expit(design_deg(z, 1) @ th)
    if name == "S5":
        alpha = dgmo_alpha()
        py = outcome_probability(grid)
        x = coord(grid)
        p0 = expit(alpha - 1.5 * x)
        p1 = expit(alpha - 1.5 * x + 1.5 + 2.0 * x)
        th, _ = pseudo_theta_dgmo_joint(alpha, grid)
        q0 = expit(np.column_stack([np.ones_like(x), x, np.zeros_like(x)]) @ th)
        q1 = expit(np.column_stack([np.ones_like(x), x, np.ones_like(x)]) @ th)
        def pred(z: np.ndarray, y: np.ndarray | None = None) -> np.ndarray:
            xx = coord(z)
            if y is None:
                # Marginal probability over Y.
                pyv = outcome_probability(z)
                a0 = expit(np.column_stack([np.ones_like(xx), xx, np.zeros_like(xx)]) @ th)
                a1 = expit(np.column_stack([np.ones_like(xx), xx, np.ones_like(xx)]) @ th)
                return (1 - pyv) * a0 + pyv * a1
            return expit(np.column_stack([np.ones_like(xx), xx, y]) @ th)
        kappa = float(np.log(4.0))
        e_y = (1 - py) + py * np.exp(kappa)
        f_true = lam * h0 * e_y
        # Selected and base-weighted catalogue density under the working joint
        # model; each Y level has its own estimated probability.
        f_work = lam * h0 * ((1 - py) * p0 / q0 + py * p1 * np.exp(kappa) / q1)
        return f_true, f_work, pred
    raise ValueError(name)


def detected_distance_law(f_true: np.ndarray, grid: np.ndarray, h0: float = H0_TRUE,
                           sigma: float = SIGMA, threshold: float = THRESH,
                           d_grid: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    if d_grid is None:
        d_grid = np.linspace(threshold, D_MAX, 1000)
    mean = C_KM_S * grid / h0
    kernel = norm.pdf(d_grid[:, None] - mean[None, :], scale=sigma)
    num = trapezoid(kernel * f_true[None, :], grid, axis=1)
    eff = float(trapezoid(f_true * ndtr((mean - threshold) / sigma), grid))
    density = num / eff
    density = np.where(d_grid >= threshold, density, 0.0)
    density /= trapezoid(density, d_grid)
    return d_grid, density


def expected_loglik_grid(f_model: np.ndarray, grid: np.ndarray, d_grid: np.ndarray,
                          h0_grid: np.ndarray) -> np.ndarray:
    """E_{D ~ true detected law} log L(H0; D | f_model) on the H0 grid.

    The true detected law is supplied by the caller through d_grid; this helper
    only computes the model log-likelihood curve.  Caller forms the weighted
    average.  Here it returns log L(theta; d) without the true weighting.
    """
    out = np.empty((h0_grid.size, d_grid.size), dtype=float)
    for j, h0 in enumerate(h0_grid):
        mean = C_KM_S * grid / h0
        num = trapezoid(f_model[None, :] * norm.pdf(d_grid[:, None] - mean[None, :], scale=SIGMA),
                        grid, axis=1)
        eff = float(trapezoid(f_model * ndtr((mean - THRESH) / SIGMA), grid))
        out[j] = np.log(np.maximum(num, 1e-300)) - np.log(eff)
    return out


def pseudo_target(f_true: np.ndarray, f_work: np.ndarray, grid: np.ndarray,
                  h0_grid: np.ndarray = H0_GRID) -> tuple[float, np.ndarray]:
    d_grid, p_true = detected_distance_law(f_true, grid)
    ll = expected_loglik_grid(f_work, grid, d_grid, h0_grid)
    values = trapezoid(p_true[None, :] * ll, d_grid, axis=1)
    h0_hat, _ = argmax_parabolic(h0_grid, values)
    return h0_hat, values


def argmax_parabolic(grid: np.ndarray, values: np.ndarray) -> tuple[float, float]:
    i = int(np.argmax(values))
    i = min(max(i, 1), len(values) - 2)
    x, y = grid[i - 1:i + 2], values[i - 1:i + 2]
    c = np.polyfit(x, y, 2)
    if c[0] >= 0:
        return float(grid[i]), 0.0
    return float(-c[1] / (2 * c[0])), float(2 * c[0])


# --------------------------------------------------------------------------- sampling and fitting
def sample_from_grid(rng: np.random.Generator, density: np.ndarray, grid: np.ndarray,
                     size: int) -> np.ndarray:
    increments = 0.5 * (density[1:] + density[:-1]) * np.diff(grid)
    cdf = np.concatenate([[0.0], np.cumsum(increments)])
    cdf /= cdf[-1]
    return np.interp(rng.random(size), cdf, grid)


def fit_logistic(design: np.ndarray, y: np.ndarray) -> tuple[np.ndarray | None, str]:
    """Unpenalized logistic MLE by Newton; explicit failure status."""
    y = np.asarray(y, dtype=float)
    if y.size < 10 or y.min() == y.max():
        return None, "single_class"
    theta = np.zeros(design.shape[1])
    for _ in range(80):
        eta = design @ theta
        p = expit(eta)
        score = design.T @ (p - y)
        H = (design * (p * (1 - p))[:, None]).T @ design
        if not np.all(np.isfinite(H)) or np.linalg.eigvalsh(H).min() <= 1e-12:
            return None, "singular_information"
        try:
            step = np.linalg.solve(H, score)
        except np.linalg.LinAlgError:
            return None, "linear_solve_failure"
        theta -= step
        if np.max(np.abs(step)) < 1e-10:
            break
    if not np.all(np.isfinite(theta)) or np.max(np.abs(theta)) > 25.0:
        return None, "separation_or_overflow"
    return theta, "ok"


def valid_working_predict(scenario: str, theta: np.ndarray, z: np.ndarray,
                          y: np.ndarray | None = None) -> np.ndarray:
    if scenario == "S5":
        if y is None:
            raise ValueError("S5 requires y")
        return expit(np.column_stack([np.ones_like(z), coord(z), y]) @ theta)
    degree = 2 if scenario == "S2" else 1
    return expit(design_deg(z, degree) @ theta)


def fit_scenario_working(scenario: str, z: np.ndarray, y: np.ndarray | None,
                         retained: np.ndarray) -> tuple[np.ndarray | None, str]:
    if scenario == "S5":
        X = np.column_stack([np.ones_like(z), coord(z), y])
    else:
        degree = 2 if scenario == "S2" else 1
        X = design_deg(z, degree)
    return fit_logistic(X, retained)


# --------------------------------------------------------------------------- finite simulations
def binned_catalogue(z: np.ndarray, weights: np.ndarray, n_bins: int = K_BINS) -> tuple[np.ndarray, np.ndarray]:
    edges = np.linspace(Z_MIN, Z_MAX, n_bins + 1)
    idx = np.clip(np.digitize(z, edges) - 1, 0, n_bins - 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    agg = np.bincount(idx, weights=weights, minlength=n_bins)
    positive = agg > 0
    z_b = centers[positive]
    q_b = agg[positive]
    q_b = q_b / q_b.sum()
    return z_b, q_b


def h0_curve_binned(d_events: np.ndarray, z_b: np.ndarray, q_b: np.ndarray,
                    h0_grid: np.ndarray = H0_GRID) -> np.ndarray:
    means = C_KM_S * z_b[None, :] / h0_grid[:, None]  # G x K
    eff = ndtr((means - THRESH) / SIGMA) @ q_b              # G
    logq = np.log(q_b)
    # Keep memory bounded: E x G x K, with E <= 300, G=41, K<=120 in this run.
    lp = norm.logpdf(d_events[:, None, None], loc=means[None, :, :], scale=SIGMA)
    logmix = logsumexp(lp + logq[None, None, :], axis=2)    # E x G
    return logmix - np.log(eff)[None, :]                    # E x G


def h0_curve_full(d_events: np.ndarray, z_host: np.ndarray, q_host: np.ndarray,
                  h0_grid: np.ndarray = H0_GRID) -> np.ndarray:
    means = C_KM_S * z_host[None, :] / h0_grid[:, None]
    eff = ndtr((means - THRESH) / SIGMA) @ q_host
    lp = norm.logpdf(d_events[:, None, None], loc=means[None, :, :], scale=SIGMA)
    logmix = logsumexp(lp + np.log(q_host)[None, None, :], axis=2)
    return logmix - np.log(eff)[None, :]


def simulate_scenario(scenario: str, f_true: np.ndarray, grid: np.ndarray,
                      d_grid: np.ndarray, p_detect: np.ndarray,
                      n_validation: int, n_parent: int, rng: np.random.Generator,
                      r_cat: int, m_event: int, e_values: list[int],
                      true_prob: Callable, is_dgmo: bool = False) -> tuple[list[dict], list[dict]]:
    rows: list[dict] = []
    fit_rows: list[dict] = []
    lam = latent_galaxy_intensity(grid)
    h0 = base_weight(grid)
    d_cdf = np.concatenate([[0.0], np.cumsum(0.5 * (p_detect[1:] + p_detect[:-1]) * np.diff(d_grid))])
    d_cdf /= d_cdf[-1]
    for cat_rep in range(r_cat):
        z_val = sample_from_grid(rng, lam, grid, n_validation)
        y_val = (rng.random(n_validation) < outcome_probability(z_val)).astype(float) if is_dgmo else None
        p_sel_val = true_prob(z_val, y_val) if is_dgmo else true_prob(z_val)
        retained_val = (rng.random(n_validation) < p_sel_val).astype(float)
        theta, status = fit_scenario_working(scenario, z_val, y_val, retained_val)
        if theta is None:
            fit_rows.append(dict(scenario=scenario, cat_rep=cat_rep, status=status,
                                 n_validation=n_validation, n_retained=int(retained_val.sum())))
            continue
        fit_rows.append(dict(scenario=scenario, cat_rep=cat_rep, status=status,
                             n_validation=n_validation, n_retained=int(retained_val.sum()),
                             theta=json.dumps(theta.tolist())))
        z_parent = sample_from_grid(rng, lam, grid, n_parent)
        y_parent = (rng.random(n_parent) < outcome_probability(z_parent)).astype(float) if is_dgmo else None
        p_sel_cat = true_prob(z_parent, y_parent) if is_dgmo else true_prob(z_parent)
        retained_cat = (rng.random(n_parent) < p_sel_cat)
        z_cat = z_parent[retained_cat]
        if z_cat.size < 5:
            fit_rows.append(dict(scenario=scenario, cat_rep=cat_rep, status="too_few_catalogue_hosts"))
            continue
        y_cat = y_parent[retained_cat] if is_dgmo else None
        p_hat = valid_working_predict(scenario, theta, z_cat, y_cat)
        if np.any(p_hat <= 1e-12):
            fit_rows.append(dict(scenario=scenario, cat_rep=cat_rep, status="nonpositive_estimated_pi"))
            continue
        host_base = base_weight(z_cat)
        if is_dgmo:
            host_base = host_base * np.exp(np.log(4.0) * y_cat)
        w = host_base / p_hat
        if not np.all(np.isfinite(w)) or np.sum(w) <= 0:
            fit_rows.append(dict(scenario=scenario, cat_rep=cat_rep, status="invalid_weights"))
            continue
        ess = float((np.sum(w) ** 2) / np.sum(w ** 2))
        w_ratio = float(np.max(w) / np.mean(w))
        z_b, q_b = binned_catalogue(z_cat, w)
        # Numerical check on the first catalogue replicate: full vs binned and finer H0 grid.
        if cat_rep == 0:
            rng_check = np.random.default_rng(SEED + 999)
            ev_check = np.interp(rng_check.random(60), d_cdf, d_grid)
            full60 = h0_curve_full(ev_check, z_cat, w / w.sum(), H0_GRID)
            bin60 = h0_curve_binned(ev_check, z_b, q_b, H0_GRID)
            checks[scenario] = {
                "max_abs_per_event_loglik_full_vs_binned": float(np.max(np.abs(full60 - bin60))),
                "mean_abs_per_event_loglik_full_vs_binned": float(np.mean(np.abs(full60 - bin60))),
                "n_hosts": int(z_cat.size), "n_bins": int(z_b.size),
            }
        for ev_rep in range(m_event):
            d_events_all = np.interp(rng.random(max(e_values)), d_cdf, d_grid)
            per_event = h0_curve_binned(d_events_all, z_b, q_b)
            cum = np.cumsum(per_event, axis=0)
            for E in e_values:
                vals = cum[E - 1]
                h0_hat, _ = argmax_parabolic(H0_GRID, vals)
                rows.append(dict(scenario=scenario, cat_rep=cat_rep, event_rep=ev_rep, E=E,
                                 h0_hat=h0_hat, ess=ess, max_to_mean_weight=w_ratio,
                                 pi_hat_min=float(np.min(p_hat)), pi_hat_max=float(np.max(p_hat)),
                                 n_catalogue_hosts=int(z_cat.size), n_validation=n_validation))
    return rows, fit_rows


checks: dict[str, dict] = {}


def main(seed: int = SEED, r_cat: int = R_CAT, m_event: int = M_EVENT,
         e_values: list[int] | None = None, n_validation: int = 2000, n_parent: int = 4000) -> None:
    if e_values is None:
        e_values = E_VALUES
    started = time.time()
    for fname in ["dark_siren_simulation.csv", "dark_siren_fits.csv"]:
        p = RESULTS / fname
        if p.exists():
            p.unlink()
    grid = zgrid(1001)
    d_grid, _ = detected_distance_law(np.ones_like(grid), grid)  # placeholder to define d_grid
    pseudo_rows = []
    pseudo_json: dict[str, dict] = {}
    scenarios_meta = {}

    for scenario in ["S0", "S1", "S2", "S3", "S4", "S5"]:
        f_true_raw, f_work_raw, pred = host_density_parts(scenario, grid)
        f_true = f_true_raw / trapezoid(f_true_raw, grid)
        f_work = f_work_raw / trapezoid(f_work_raw, grid)
        h0_target, vals = pseudo_target(f_true, f_work, grid)
        # True detected distance law for simulation.
        d_grid_s, p_detect = detected_distance_law(f_true, grid)
        # Independent truth-side predictor for inclusion; fitted working predictor
        # is defined from the same limit used to build f_work.
        if scenario == "S0":
            true_prob = lambda z, y=None: quadratic_probability(z, 0.0)
            is_dgmo = False
        elif scenario in ("S1", "S2"):
            true_prob = lambda z, y=None: quadratic_probability(z, 1.0)
            is_dgmo = False
        elif scenario == "S3":
            true_prob = lambda z, y=None: floor_probability(z, 0.10)
            is_dgmo = False
        elif scenario == "S4":
            true_prob = lambda z, y=None: floor_probability(z, 0.02)
            is_dgmo = False
        else:
            alpha = dgmo_alpha()
            def true_prob(z, y=None):
                return expit(alpha - 1.5 * coord(z) + 1.5 * y + 2.0 * coord(z) * y)
            is_dgmo = True
        # Population quantities for reporting.
        f_true_norm = f_true
        f_work_norm = f_work
        l1 = float(trapezoid(np.abs(f_work_norm - f_true_norm), grid))
        pseudo_rows.append(dict(scenario=scenario, h0_true=H0_TRUE, h0_pseudo_target=h0_target,
                                target_distortion=h0_target - H0_TRUE, l1_density_distortion=l1,
                                h0_grid_step=float(H0_GRID[1] - H0_GRID[0])))
        pseudo_json[scenario] = {
            "h0_pseudo_target": float(h0_target),
            "target_distortion": float(h0_target - H0_TRUE),
            "l1_density_distortion": l1,
            "max_loglik_curve": float(np.max(vals)),
        }
        scenarios_meta[scenario] = {
            "h0_pseudo_target": float(h0_target),
            "f_true_integral": float(trapezoid(f_true_raw, grid)),
            "f_work_integral": float(trapezoid(f_work_raw, grid)),
        }
        rng = np.random.default_rng(seed + sum(ord(c) * 101 ** i for i, c in enumerate(scenario)))
        rows, fit_rows = simulate_scenario(
            scenario, f_true, grid, d_grid_s, p_detect, n_validation, n_parent, rng,
            r_cat=r_cat, m_event=m_event, e_values=e_values, true_prob=true_prob, is_dgmo=is_dgmo,
        )
        if rows:
            df = pd.DataFrame(rows)
            if (RESULTS / "dark_siren_simulation.csv").exists():
                prev = pd.read_csv(RESULTS / "dark_siren_simulation.csv")
                df = pd.concat([prev, df], ignore_index=True)
            df.to_csv(RESULTS / "dark_siren_simulation.csv", index=False)
        if fit_rows:
            fdf = pd.DataFrame(fit_rows)
            fdf["scenario"] = scenario
            if (RESULTS / "dark_siren_fits.csv").exists():
                prev = pd.read_csv(RESULTS / "dark_siren_fits.csv")
                fdf = pd.concat([prev, fdf], ignore_index=True)
            fdf.to_csv(RESULTS / "dark_siren_fits.csv", index=False)
        print(f"{scenario}: pseudo target {h0_target:.4f} (distortion {h0_target - H0_TRUE:+.4f}); "
              f"elapsed {time.time() - started:.1f}s", flush=True)

    pd.DataFrame(pseudo_rows).to_csv(RESULTS / "dark_siren_pseudo_targets.csv", index=False)
    (RESULTS / "dark_siren_pseudo_targets.json").write_text(json.dumps(pseudo_json, indent=2))
    (RESULTS / "dark_siren_numerical_check.json").write_text(json.dumps(checks, indent=2))
    (RESULTS / "dark_siren_metadata.json").write_text(json.dumps({
        "seed": seed, "r_cat": r_cat, "m_event": m_event, "e_values": e_values,
        "n_validation": n_validation, "n_parent": n_parent, "k_bins": K_BINS,
        "h0_grid": H0_GRID.tolist(), "pseudo_targets": scenarios_meta,
        "note": "New independent audit simulation; not a reproduction of missing Paper 3 outputs."
    }, indent=2))
    print("dark_siren_audit complete; elapsed", round(time.time() - started, 1), "s")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--r-cat", type=int, default=R_CAT)
    ap.add_argument("--m-event", type=int, default=M_EVENT)
    ap.add_argument("--n-validation", type=int, default=2000)
    ap.add_argument("--n-parent", type=int, default=4000)
    ap.add_argument("--e-values", type=int, nargs="+", default=E_VALUES)
    args = ap.parse_args()
    main(seed=args.seed, r_cat=args.r_cat, m_event=args.m_event,
         e_values=args.e_values, n_validation=args.n_validation, n_parent=args.n_parent)

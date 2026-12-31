"""Brute-force reference implementations for the numerical audit (tests only).

Nothing here imports the production inference code or the per-cell auditor: every quantity is rebuilt from the
written specification with plain numpy/scipy primitives (explicit loops or dense arrays, adaptive quadrature), so
that agreement with the production pipeline is evidence of correct implementation rather than self-consistency.

Specification being re-implemented (frozen protocol; never altered here):
  * host redshift density: reflected (at both bounds) weighted Gaussian KDE, kernel SD
        h = multiplier * n_eff**(-1/5) * sqrt(weighted variance, bias-corrected),   n_eff = (sum w)^2 / sum w^2,
    multiplied once by the merger-rate weight and normalised to unit trapezoid mass on the grid;
  * per-event selected likelihood  L_j(H0) = int f(z) N(d_j; c z/H0, sigma) dz / int f(z) Phi((c z/H0 - T)/sigma) dz
    (detection iff the *observed* distance is >= T, so P(det | z) = Phi((c z/H0 - T)/sigma));
  * Arm E:  L_E(H0) = int prod_j L_j(H0; theta) p(theta | validation) dtheta  (joint, before H0 normalisation).
"""
from __future__ import annotations

import numpy as np
from scipy import integrate
from scipy.special import expit, logsumexp, ndtr
from scipy.stats import norm

Z_MIN, Z_MAX = 0.01, 0.40
C_KM_S = 299_792.458
COORDINATE_CENTER, COORDINATE_SCALE = 0.205, 0.195


def latent_intensity(z):
    z = np.asarray(z, dtype=float)
    return 1.0 + 2.2 * np.exp(-0.5 * ((z - 0.105) / 0.025) ** 2) + 1.6 * np.exp(-0.5 * ((z - 0.275) / 0.040) ** 2)


def base_weight(z):
    return 1.0 + 1.5 * (np.asarray(z, dtype=float) - Z_MIN) / (Z_MAX - Z_MIN)


def quad_target_density(z_grid):
    """lambda(z) * w(z) normalised with adaptive quadrature (not the grid trapezoid)."""
    def integrand(z):
        return float(latent_intensity(z) * base_weight(z))
    norm_const, _ = integrate.quad(integrand, Z_MIN, Z_MAX, points=[0.105, 0.275], limit=400, epsabs=0, epsrel=1e-12)
    return latent_intensity(z_grid) * base_weight(z_grid) / norm_const


def target_cdf(z):
    def integrand(x):
        return float(latent_intensity(x) * base_weight(x))
    total, _ = integrate.quad(integrand, Z_MIN, Z_MAX, points=[0.105, 0.275], limit=400, epsabs=0, epsrel=1e-12)
    return np.array([integrate.quad(integrand, Z_MIN, float(v), points=[p for p in (0.105, 0.275) if Z_MIN < p < v] or None,
                                    limit=400, epsabs=0, epsrel=1e-12)[0] for v in np.atleast_1d(z)]) / total


def trapz(y, x, axis=-1):
    """Explicit trapezoid rule (kept local so the reference does not share a code path with production)."""
    y = np.moveaxis(np.asarray(y, dtype=float), axis, -1)
    dx = np.diff(x)
    return np.sum(0.5 * (y[..., 1:] + y[..., :-1]) * dx, axis=-1)


def scott_bandwidth(sample, raw_weights, multiplier):
    w = np.asarray(raw_weights, dtype=float)
    w = w / np.max(w)
    p = w / np.sum(w)
    mean = float(np.sum(p * sample))
    variance = float(np.sum(p * (sample - mean) ** 2) / (1.0 - float(np.sum(p * p))))
    n_eff = float(np.sum(w) ** 2 / np.sum(w ** 2))
    return multiplier * n_eff ** (-0.2) * np.sqrt(variance)


def reflected_kde(z_grid, sample, raw_weights, multiplier=1.0, merger_weight=None):
    """Explicit-sum reflected weighted Gaussian KDE, times the merger weight exactly once, unit trapezoid mass."""
    sample = np.asarray(sample, dtype=float)
    w = np.asarray(raw_weights, dtype=float)
    w = w / np.max(w)
    h = scott_bandwidth(sample, w, multiplier)
    points = np.concatenate([sample, 2 * z_grid[0] - sample, 2 * z_grid[-1] - sample])
    mass = np.tile(w / 3.0, 3)
    mass = mass / np.sum(mass)
    kernel = np.exp(-0.5 * ((z_grid[:, None] - points[None, :]) / h) ** 2) / (h * np.sqrt(2.0 * np.pi))
    density = kernel @ mass
    if merger_weight is not None:
        density = density * np.asarray(merger_weight, dtype=float)
    return density / trapz(density, z_grid)


def event_log_terms(h0_grid, z_grid, density, distance, sigma, threshold):
    """(log numerator, log selection efficiency) of one detected event on the H0 grid."""
    mean = C_KM_S * z_grid[None, :] / np.asarray(h0_grid, dtype=float)[:, None]
    numerator = trapz(density[None, :] * norm.pdf(distance, loc=mean, scale=sigma), z_grid)
    efficiency = trapz(density[None, :] * ndtr((mean - threshold) / sigma), z_grid)
    return np.log(numerator), np.log(efficiency)


def selected_log_likelihood(h0_grid, z_grid, density, distances, sigma, threshold):
    total = 0.0
    for d in distances:
        num, eff = event_log_terms(h0_grid, z_grid, density, d, sigma, threshold)
        total = total + num - eff
    return total


def quad_event_log_likelihood(h0, density_function, distance, sigma, threshold):
    """One event at one H0 by adaptive quadrature of the *continuous* density (no grid at all)."""
    mu = lambda z: C_KM_S * z / h0
    numerator, _ = integrate.quad(lambda z: density_function(z) * norm.pdf(distance, mu(z), sigma),
                                  Z_MIN, Z_MAX, limit=400, epsabs=0, epsrel=1e-11)
    efficiency, _ = integrate.quad(lambda z: density_function(z) * ndtr((mu(z) - threshold) / sigma),
                                   Z_MIN, Z_MAX, limit=400, epsabs=0, epsrel=1e-11)
    return float(np.log(numerator) - np.log(efficiency)), float(efficiency)


def posterior_quantiles(h0_grid, log_likelihood, probabilities):
    """Flat prior on the grid support; trapezoid-normalised CDF inverted by linear interpolation."""
    shifted = np.exp(log_likelihood - np.max(log_likelihood))
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (shifted[1:] + shifted[:-1]) * np.diff(h0_grid))])
    cdf = cdf / cdf[-1]
    return np.interp(probabilities, cdf, h0_grid)


# ------------------------------------------------------------------------------------------------ inclusion model
PRIOR_SD = np.array([5.0, 2.5])


def design(z, quadratic: bool = False, quadratic_center: float = 0.0):
    x = (np.asarray(z, dtype=float) - COORDINATE_CENTER) / COORDINATE_SCALE
    columns = [np.ones_like(x), x] + ([x * x - quadratic_center] if quadratic else [])
    return np.column_stack(columns)


def inclusion_log_posterior(theta, X, y, sd=PRIOR_SD):
    """log p(theta | validation) up to a constant: Bernoulli-logit likelihood x independent N(0, sd^2) prior."""
    eta = X @ theta
    return float(np.sum(y * eta - np.logaddexp(0.0, eta)) - 0.5 * np.sum((theta / sd) ** 2))


def inclusion_mode_and_cov(X, y, sd=PRIOR_SD):
    """Newton iterations written from scratch; returns the posterior mode and the Laplace covariance."""
    theta = np.zeros(X.shape[1])
    for _ in range(200):
        p = expit(X @ theta)
        gradient = X.T @ (y - p) - theta / sd ** 2
        hessian = X.T @ (X * (p * (1 - p))[:, None]) + np.diag(1.0 / sd ** 2)
        step = np.linalg.solve(hessian, gradient)
        theta = theta + step
        if np.max(np.abs(step)) < 1e-13:
            break
    p = expit(X @ theta)
    hessian = X.T @ (X * (p * (1 - p))[:, None]) + np.diag(1.0 / sd ** 2)
    return theta, np.linalg.inv(hessian)


def dense_inclusion_grid(X, y, half_width_sd=7.0, points=41):
    """Dense tensor grid over (theta0, theta1) with normalised posterior masses (degree-1 model)."""
    mode, cov = inclusion_mode_and_cov(X, y)
    spread = np.sqrt(np.diag(cov))
    axes = [mode[i] + np.linspace(-half_width_sd, half_width_sd, points) * spread[i] for i in range(2)]
    nodes = np.array([[a, b] for a in axes[0] for b in axes[1]])
    log_post = np.array([inclusion_log_posterior(t, X, y) for t in nodes])
    mass = np.exp(log_post - logsumexp(log_post))
    return nodes, mass, mode


def dense_arm_e_log_likelihood(h0_grid, z_grid, catalogue_z, nodes, mass, distances, sigma, threshold, multiplier,
                               quadratic=False):
    """L_E(H0) = sum_k q_k prod_j L_j(H0; theta_k), accumulated in log space, before any H0 normalisation."""
    X = design(catalogue_z)
    base = base_weight(catalogue_z)
    per_node = []
    for theta in nodes:
        probability = expit(X @ theta)
        density = reflected_kde(z_grid, catalogue_z, base / probability, multiplier)
        per_node.append(selected_log_likelihood(h0_grid, z_grid, density, distances, sigma, threshold))
    per_node = np.asarray(per_node)
    keep = mass > 1e-14
    return logsumexp(per_node[keep] + np.log(mass[keep])[:, None], axis=0), per_node

"""Population-level (n -> infinity) objects of the synthetic dark-siren benchmark.

This module is *analysis code*, not production inference code.  It re-expresses, on dense deterministic grids,

  * the parent redshift law                      G(z)  = lambda(z) / int lambda            (validation frame and parent),
  * the host/merger weight                       w(z)  = 1 + 1.5 (z - zmin)/(zmax - zmin),
  * the true quadratic-logit inclusion function  pi(z) = expit(alpha + beta x + gamma (x^2 - c2)),   x = (z - 0.205)/0.195,
  * the misspecified linear-logit working model  sigma(theta' (1, x)),

and the per-event selected dark-siren likelihood
  L(H0; d | f) = int f(z) N(d; c z / H0, s) dz / int f(z) Phi((c z / H0 - T)/s) dz        (detected iff observed d >= T).

Truth-side definitions (lambda, calibration of alpha) are imported from the production generator so that the analysis
studies exactly the data-generating process of the benchmark; every inference-side quantity is rebuilt here.
"""
from __future__ import annotations

from pathlib import Path
import sys

import numpy as np
from scipy.special import expit, ndtr

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
from dark_siren_robustness.generative_selection import (  # noqa: E402  (production truth-side definitions)
    calibrate_quadratic_logit_intercept, latent_galaxy_intensity)

Z_MIN, Z_MAX = 0.01, 0.40
C_KM_S = 299_792.458
CENTER, SCALE = 0.205, 0.195
PRIOR_SD = np.array([5.0, 2.5])  # production Gaussian prior on (intercept, slope) of the linear-logit working model


def trapz(y, x, axis=-1):
    y = np.moveaxis(np.asarray(y, dtype=float), axis, -1)
    return np.sum(0.5 * (y[..., 1:] + y[..., :-1]) * np.diff(x), axis=-1)


def zgrid(n: int = 8001) -> np.ndarray:
    return np.linspace(Z_MIN, Z_MAX, n)


def base_weight(z):
    return 1.0 + 1.5 * (np.asarray(z, dtype=float) - Z_MIN) / (Z_MAX - Z_MIN)


def coord(z):
    return (np.asarray(z, dtype=float) - CENTER) / SCALE


def design(z):
    x = coord(z)
    return np.column_stack([np.ones_like(x), x])


def parent_density(z):
    """G(z): normalised latent intensity on a fine grid."""
    zz = zgrid(20001)
    norm = trapz(latent_galaxy_intensity(zz), zz)
    return latent_galaxy_intensity(z) / norm


def true_inclusion(z, gamma: float, beta: float = -3.9, alpha_reference: float = 0.0):
    """pi(z) for the benchmark; alpha is recalibrated so the parent-averaged retention equals its gamma=0 value."""
    cal = calibrate_quadratic_logit_intercept(gamma=gamma, beta=beta, alpha_reference=alpha_reference)
    x = coord(z)
    return expit(cal["alpha"] + beta * x + gamma * (x * x - cal["x2_center"])), cal


def pseudo_true_theta(gamma: float, beta: float = -3.9, n_grid: int = 20001):
    """Solve E_G[(pi - sigma(theta' x)) x] = 0 (the n -> infinity limit of the logistic MLE) and return theta*, A, B.

    A = E_G[sigma(1-sigma) x x']                       (per-observation Hessian of the negative log-likelihood)
    B = E_G[(pi(1-pi) + (pi - sigma)^2) x x']          (variance of the per-observation score)
    Under a correctly specified working model (gamma = 0) B = A; otherwise the sandwich A^-1 B A^-1 differs from A^-1.
    """
    zz = zgrid(n_grid)
    g = parent_density(zz)
    pi, cal = true_inclusion(zz, gamma, beta)
    X = design(zz)
    theta = np.array([cal["alpha"], beta])
    for _ in range(200):
        s = expit(X @ theta)
        score = trapz((pi - s)[:, None] * X * g[:, None], zz, axis=0)
        hess = np.array([[trapz(X[:, i] * X[:, j] * s * (1 - s) * g, zz) for j in range(2)] for i in range(2)])
        step = np.linalg.solve(hess, score)
        theta = theta + step
        if np.max(np.abs(step)) < 1e-13:
            break
    s = expit(X @ theta)
    A = np.array([[trapz(X[:, i] * X[:, j] * s * (1 - s) * g, zz) for j in range(2)] for i in range(2)])
    B = np.array([[trapz(X[:, i] * X[:, j] * (pi * (1 - pi) + (pi - s) ** 2) * g, zz) for j in range(2)]
                  for i in range(2)])
    score = np.array([trapz((pi - s) * X[:, i] * g, zz) for i in range(2)])
    return {"theta_star": theta, "A": A, "B": B, "score_residual": score, "calibration": cal}


# ----------------------------------------------------------------------------------------- per-event likelihood
def event_terms(h0, z, f, d, sigma, threshold):
    """(numerator, efficiency) of one event on an H0 grid; f is a density on z (any positive scale)."""
    mean = C_KM_S * z[None, :] / np.asarray(h0, dtype=float)[:, None]
    num = trapz(f[None, :] * np.exp(-0.5 * ((d - mean) / sigma) ** 2) / (sigma * np.sqrt(2 * np.pi)), z)
    eff = trapz(f[None, :] * ndtr((mean - threshold) / sigma), z)
    return num, eff


def _mean_matrix(h0_grid, z):
    return C_KM_S * z[None, :] / np.asarray(h0_grid, dtype=float)[:, None]


def detected_distance_law(h0_true, z, f_true, sigma, threshold, d_grid):
    """Density of the observed distance of a *detected* event under the true host density f_true."""
    mean = C_KM_S * z / h0_true
    kernel = np.exp(-0.5 * ((d_grid[:, None] - mean[None, :]) / sigma) ** 2) / (sigma * np.sqrt(2 * np.pi))
    dens = trapz(kernel * f_true[None, :], z, axis=-1)
    dens = np.where(d_grid >= threshold, dens, 0.0)
    return dens / trapz(dens, d_grid)


def expected_log_likelihood(h0_grid, z, f_model, f_true, h0_true=70.0, sigma=140.0, threshold=250.0,
                            d_points=700):
    """E_{d ~ detected(f_true, H0=h0_true)} [ log L(H0; d | f_model) ] and the per-event score variance.

    The score variance is Var[d/dH0 log L] under the same law (central differences on the H0 grid); with the
    expected curvature it gives both the model-based and the sandwich variance of the per-event MLE.
    """
    d_hi = C_KM_S * Z_MAX / h0_true + 8 * sigma
    d_grid = np.linspace(threshold, d_hi, d_points)
    law = detected_distance_law(h0_true, z, f_true, sigma, threshold, d_grid)
    h0_grid = np.asarray(h0_grid, dtype=float)
    mean_z = _mean_matrix(h0_grid, z)                                       # (H, Z)
    eff = trapz(f_model[None, :] * ndtr((mean_z - threshold) / sigma), z)   # (H,), independent of d
    logs = np.empty((d_points, h0_grid.size))
    for i, d in enumerate(d_grid):
        num = trapz(f_model[None, :] * np.exp(-0.5 * ((d - mean_z) / sigma) ** 2) / (sigma * np.sqrt(2 * np.pi)), z)
        logs[i] = np.log(np.maximum(num, 1e-300)) - np.log(eff)
    mean = trapz(law[:, None] * logs, d_grid, axis=0)
    step = h0_grid[1] - h0_grid[0]
    score = np.gradient(logs, step, axis=1)
    m1 = trapz(law[:, None] * score, d_grid, axis=0)
    m2 = trapz(law[:, None] * score ** 2, d_grid, axis=0)
    return mean, m2 - m1 ** 2


def argmax_parabolic(h0_grid, values):
    """Maximiser of a smooth curve: grid argmax refined by a local parabola through the 3 best neighbouring points."""
    i = int(np.argmax(values))
    i = min(max(i, 1), len(values) - 2)
    x, y = h0_grid[i - 1:i + 2], values[i - 1:i + 2]
    c = np.polyfit(x, y, 2)
    return float(-c[1] / (2 * c[0])), float(2 * c[0])  # (argmax, second derivative)

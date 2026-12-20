"""Replication A' (fresh re-implementation; NOT the original frozen files, which are unavailable). Shared core.
Written 2026-12-20 by Claude from the protocol text and code listings embedded in the owner's handover
(ASA_AIG_COMPLETE_RESEARCH_HANDOVER, 2026-12-02, Appendix C). Uses the repository's generator functions
(src/dark_siren_robustness/generative_selection.py, imported read-only via PYTHONPATH).
Estimator: unpenalised logistic MLE (own Newton). Variance estimators for G@theta-hat: model, HC0, HC1, HC2, HC3, JK1 (one-step delete-1), FPC=(1-n/M)*HC0."""
import numpy as np
from scipy.special import expit
from dark_siren_robustness.generative_selection import latent_galaxy_intensity, calibrate_quadratic_logit_intercept
ZMIN, ZMAX, XC, XS = 0.01, 0.40, 0.205, 0.195
ZK = np.array([0.05, 0.15, 0.25, 0.35])
Z95, Z68 = 1.959963984540054, 0.9944578832097535
EST = ("model", "HC0", "HC1", "HC2", "HC3", "JK1", "FPC")
grid = np.linspace(ZMIN, ZMAX, 40001)
dens = latent_galaxy_intensity(grid); dens = dens / np.trapezoid(dens, grid)
cdf = np.cumsum(dens); cdf = (cdf - cdf[0]) / (cdf[-1] - cdf[0])
CAL = {g: calibrate_quadratic_logit_intercept(gamma=g) for g in (0.0, 1.0)}

def pitrue(z, g):
    c = CAL[g]; x = (z - XC) / XS
    return expit(c["alpha"] + c["beta"] * x + g * (x ** 2 - c["x2_center"]))

def design(z, deg, g):
    x = (z - XC) / XS; cols = [np.ones_like(x), x]
    if deg == 2: cols.append(x ** 2 - CAL[g]["x2_center"])
    return np.c_[tuple(cols)]

def mle(X, y):
    th = np.zeros(X.shape[1]); ok = False
    for _ in range(100):
        p = expit(X @ th); H = (X * (p * (1 - p))[:, None]).T @ X
        try: st = np.linalg.solve(H, X.T @ (y - p))
        except np.linalg.LinAlgError: return th, False
        th = th + st
        if np.abs(st).max() < 1e-12: ok = True; break
    return th, ok and np.abs(th).max() < 30

def pseudo_true(g, deg):
    X = design(grid, deg, g); pi = pitrue(grid, g); th = np.zeros(X.shape[1])
    for _ in range(200):
        p = expit(X @ th); gr = np.trapezoid(X * ((pi - p) * dens)[:, None], grid, axis=0)
        H = np.array([[np.trapezoid(X[:, a] * X[:, b] * p * (1 - p) * dens, grid) for b in range(X.shape[1])] for a in range(X.shape[1])])
        s = np.linalg.solve(H, gr); th += s
        if np.abs(s).max() < 1e-13: break
    return th

def asym_sigma(g, deg, th, G):
    X = design(grid, deg, g); pi = pitrue(grid, g); ps = expit(X @ th); k = X.shape[1]
    A = np.array([[np.trapezoid(X[:, a] * X[:, b] * ps * (1 - ps) * dens, grid) for b in range(k)] for a in range(k)])
    B = np.array([[np.trapezoid(X[:, a] * X[:, b] * (pi * (1 - pi) + (pi - ps) ** 2) * dens, grid) for b in range(k)] for a in range(k)])
    Ai = np.linalg.inv(A); return np.einsum("ij,jk,ik->i", G, Ai @ B @ Ai, G)

def frame(rng, m, g):
    z = np.interp(rng.random(m), cdf, grid); y = (rng.random(m) < pitrue(z, g)).astype(float); return z, y

def estimators(X, y, th, M, G):
    """dict of variance vectors (length len(G)) for G@theta-hat."""
    n, p_ = X.shape; p = expit(X @ th); w = p * (1 - p); H = (X * w[:, None]).T @ X; Ai = np.linalg.inv(H)
    S = X * (y - p)[:, None]; h = w * np.einsum("ij,jk,ik->i", X, Ai, X)
    q = lambda B: np.einsum("ij,jk,ik->i", G, Ai @ B @ Ai, G)
    B0 = S.T @ S; B2 = (S / (1 - h)[:, None]).T @ S; S3 = S / (1 - h)[:, None]; B3 = S3.T @ S3
    D = -(S @ Ai) / (1 - h)[:, None]
    GD = D @ G.T; GD = GD - GD.mean(0)
    v0 = q(B0)
    return {"model": np.einsum("ij,jk,ik->i", G, Ai, G), "HC0": v0, "HC1": n / (n - p_) * v0, "HC2": q(B2), "HC3": q(B3),
            "JK1": (n - 1) / n * (GD ** 2).sum(0), "FPC": (1 - n / M) * v0}

"""Core simulation engine for finite-catalogue uncertainty in dark-siren H0 inference.

Model
-----
* Parent population: N galaxies with binned redshift z_k (grid k=1..K) and
  population probabilities p_k.  A galaxy in bin k has true luminosity distance
  d_k = C_KMS * z_k / H0.
* Catalogue: survey inclusion indicators R_i with design probabilities
  pi_i (possibly unequal, Bernoulli / fixed-size / stratified / cluster).
  The catalogue represents the galaxy redshift distribution by q_k.
* Events: host bin j ~ p, event datum D_e ~ Normal(d_j, (s_rel * d_j)^2).
  The analyst builds the dark-siren likelihood
      L_e(H; q) = sum_k q_k N(D_e; c z_k / H, (s_rel * c z_k / H)^2),
  averages its H-score over events and solves score(H)=0.
* Estimator Hhat -> H*(q) as n_e -> infinity with the catalogue fixed.

Because every mixture component has variance proportional to its mean
distance, L_e(.;H,q) is a proper density for every H and the model is
correctly specified when q = p and H = H0: E[score(H0,p)] = 0.

All formulas are derived in 05_THEOREM_STATEMENTS.md and 06_COMPLETE_PROOFS.md.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import beta
from scipy.optimize import brentq

C_KMS = 299792.458  # speed of light, km/s


def make_grid(K: int = 32, zmax: float = 0.5, a: float = 2.0, b: float = 5.0):
    """Return (edges, p, centers) for Z = zmax * Beta(a, b), quantile bins.

    Equal-probability bins avoid tiny-mass tail cells whose influence is very
    large, and give every cell population probability p_k = 1/K.
    """
    probs = np.linspace(0.0, 1.0, K + 1)
    cdf_edges = beta.ppf(probs, a, b)
    edges = zmax * cdf_edges
    p = np.diff(probs)
    p = p / p.sum()
    mid = 0.5 * (probs[:-1] + probs[1:])
    centers = zmax * beta.ppf(mid, a, b)
    return edges, p, centers


def dist_from_z(z, H):
    return C_KMS * np.asarray(z) / H


# ---------------------------------------------------------------------------
# Score, derivative, influence (Gaussian mixture, relative noise s_rel)
# ---------------------------------------------------------------------------
def score_stats(D, H, q, centers, s_rel):
    """Per-event score of log L_e(H;q) and derivative wrt H."""
    D = np.asarray(D, dtype=float)
    q = np.asarray(q, dtype=float)
    x = C_KMS * centers / H                      # (K,)
    sx2 = (s_rel * x) ** 2                       # (K,)
    diff = D[:, None] - x[None, :]               # (ne,K)
    logk = -0.5 * np.log(2.0 * np.pi * sx2)[None, :] - 0.5 * diff * diff / sx2[None, :]
    with np.errstate(divide="ignore"):
        logq = np.where(q > 0, np.log(q), -np.inf)
    logits = logq[None, :] + logk
    shift = logits.max(axis=1, keepdims=True)
    W = np.exp(logits - shift)                    # q_k * k_k / exp(shift)
    Z = W.sum(axis=1)
    Ksh = np.where(q[None, :] > 0,
                   np.exp(np.clip(logk - shift, -745.0, 700.0)), 0.0)
    g = 1.0 - D[:, None] * diff / sx2[None, :]    # component score * H
    m = (W * g).sum(axis=1) / Z
    score = m / H
    dg = D[:, None] * (x[None, :] - 2.0 * D[:, None]) / (sx2[None, :] * H)
    Edg = (W * dg).sum(axis=1) / Z
    Eg2 = (W * g * g).sum(axis=1) / Z
    Var = Eg2 - m * m
    dm = Edg + Var / H
    dscore = dm / H - m / (H * H)
    return {
        "score": score,
        "dscore": dscore,
        "Ksh": Ksh,
        "Z": Z,
        "g": g,
        "m": m,
        "x": x,
        "H": H,
    }


def estimate_H(D, H_init, q, centers, s_rel, tol=1e-9, maxit=30, lo=15.0, hi=250.0):
    """Newton root finder for mean score = 0 with a brentq fallback."""
    H = float(H_init)
    converged = False
    for _ in range(maxit):
        st = score_stats(D, H, q, centers, s_rel)
        S = st["score"].mean()
        dS = st["dscore"].mean()
        if abs(S) < 1e-12:
            converged = True
            break
        if not np.isfinite(dS) or dS >= 0:
            break
        step = S / dS
        Hn = H - step
        if not np.isfinite(Hn) or Hn <= lo or Hn >= hi:
            Hn = float(np.clip(H - 0.5 * step, lo * 1.001, hi * 0.999))
        if abs(Hn - H) < tol * max(1.0, H):
            H = Hn
            converged = True
            break
        H = Hn
    if not converged:
        def f(h):
            return float(score_stats(D, h, q, centers, s_rel)["score"].mean())
        try:
            fa, fb = f(lo), f(hi)
            if fa * fb < 0:
                H = brentq(f, lo, hi, xtol=1e-7, maxiter=100)
            else:
                H = float("nan")
        except Exception:
            H = float("nan")
    return H


def influence_phi(D, H, q, centers, s_rel):
    """Centred influence phi_k = dH*/dq_k - E_q[dH*/dq] at (H, q)."""
    st = score_stats(D, H, q, centers, s_rel)
    H = st["H"]
    Ksh, Z, g, m = st["Ksh"], st["Z"], st["g"], st["m"]
    fac = (1.0 / H) * (Ksh / Z[:, None]) * (g - m[:, None])   # d score_e / dq_k
    Dk = fac.mean(axis=0)                                      # d mean score / dq_k
    J = st["dscore"].mean()
    phi_raw = -Dk / J
    phi = phi_raw - np.sum(q * phi_raw)
    return phi, J


def event_variance(D, H, q, centers, s_rel):
    """Sandwich variance of Hhat from event sampling with catalogue fixed."""
    st = score_stats(D, H, q, centers, s_rel)
    psi = st["score"]
    J = st["dscore"].mean()
    n = len(D)
    if n < 2:
        return float("nan")
    return float(np.var(psi, ddof=1) / (n * J * J))


def estimate_all(D, H_init, q, centers, s_rel):
    """Estimate H and return (Hhat, V_event, phi, J, ok)."""
    Hhat = estimate_H(D, H_init, q, centers, s_rel)
    if not np.isfinite(Hhat):
        return float("nan"), float("nan"), np.full(len(q), np.nan), float("nan"), False
    st = score_stats(D, Hhat, q, centers, s_rel)
    psi = st["score"]
    J = float(st["dscore"].mean())
    n = len(D)
    if n < 2 or not np.isfinite(J) or J >= 0:
        return Hhat, float("nan"), np.full(len(q), np.nan), J, False
    Vev = float(np.var(psi, ddof=1) / (n * J * J))
    Ksh, Z, g, m = st["Ksh"], st["Z"], st["g"], st["m"]
    fac = (1.0 / Hhat) * (Ksh / Z[:, None]) * (g - m[:, None])
    Dk = fac.mean(axis=0)
    phi_raw = -Dk / J
    phi = phi_raw - np.sum(q * phi_raw)
    return Hhat, Vev, phi, J, True


# ---------------------------------------------------------------------------
# Population score via host-grid + Gauss-Hermite quadrature
# ---------------------------------------------------------------------------
def _gh(nq: int = 16):
    x, w = np.polynomial.hermite.hermgauss(nq)
    return x, w / np.sqrt(np.pi)


def population_event_arrays(p, centers, H0, s_rel, nq=16):
    """Deterministic quadrature representation of (D, weight)."""
    xq, wq = _gh(nq)
    d = dist_from_z(centers, H0)
    sig = s_rel * d
    D = (d[:, None] + np.sqrt(2.0) * sig[:, None] * xq[None, :]).ravel()
    wt = (p[:, None] * np.ones((1, len(xq))) * wq[None, :]).ravel()
    wt = wt / wt.sum()
    return D, wt


def pop_stats(H, q, centers, Dpop, wtpop, s_rel):
    D = Dpop
    x = C_KMS * centers / H
    sx2 = (s_rel * x) ** 2
    diff = D[:, None] - x[None, :]
    logk = -0.5 * np.log(2.0 * np.pi * sx2)[None, :] - 0.5 * diff * diff / sx2[None, :]
    with np.errstate(divide="ignore"):
        logq = np.where(q > 0, np.log(q), -np.inf)
    logits = logq[None, :] + logk
    shift = logits.max(axis=1, keepdims=True)
    W = np.exp(logits - shift)
    Z = W.sum(axis=1)
    Ksh = np.where(q[None, :] > 0,
                   np.exp(np.clip(logk - shift, -745.0, 700.0)), 0.0)
    g = 1.0 - D[:, None] * diff / sx2[None, :]
    m = (W * g).sum(axis=1) / Z
    score = m / H
    dg = D[:, None] * (x[None, :] - 2.0 * D[:, None]) / (sx2[None, :] * H)
    Edg = (W * dg).sum(axis=1) / Z
    Eg2 = (W * g * g).sum(axis=1) / Z
    Var = Eg2 - m * m
    dm = Edg + Var / H
    dscore = dm / H - m / (H * H)
    w = wtpop
    S = float(np.sum(w * score))
    dS = float(np.sum(w * dscore))
    fac = (1.0 / H) * (Ksh / Z[:, None]) * (g - m[:, None])
    Dk = np.sum(fac * w[:, None], axis=0)
    phi_raw = -Dk / dS
    phi = phi_raw - np.sum(q * phi_raw)
    var_ev = float(np.sum(w * score * score) / max(len(w), 1))
    return S, dS, phi, var_ev


def pseudo_true(q, centers, Dpop, wtpop, s_rel, H0, lo=20.0, hi=200.0):
    """Solve population score A(H,q)=0 for the catalogue-dependent limit H*(q)."""
    q = np.asarray(q, dtype=float)

    def S(h):
        return pop_stats(h, q, centers, Dpop, wtpop, s_rel)[0]

    try:
        fa, fb = S(lo), S(hi)
        if fa * fb < 0:
            return brentq(S, lo, hi, xtol=1e-9, maxiter=120)
    except Exception:
        pass
    h = float(H0)
    for _ in range(40):
        s, ds, _, _ = pop_stats(h, q, centers, Dpop, wtpop, s_rel)
        if abs(s) < 1e-13:
            break
        if ds >= 0 or not np.isfinite(ds):
            break
        h = h - s / ds
        if h <= lo or h >= hi:
            h = float(np.clip(h, lo + 1e-3, hi - 1e-3))
    return h

"""Independent Paper 1 core implementation (mission 2026-12-29).

This module is written from the mathematical specification, not imported from
the earlier programme's sim_core.py.  It uses a different quadrature order,
different root-finding strategy and different output structure.
"""
from __future__ import annotations

import math
import numpy as np
from scipy.optimize import brentq
from scipy.stats import beta as beta_dist

C_KMS = 299792.458


def make_grid(K=32, zmax=0.5, a=2.0, b=5.0):
    """Equal-probability quantile bins of Z = zmax * Beta(a,b)."""
    qs = np.linspace(0.0, 1.0, K + 1)
    edges = zmax * beta_dist.ppf(qs, a, b)
    mids = zmax * beta_dist.ppf(0.5 * (qs[:-1] + qs[1:]), a, b)
    p = np.full(K, 1.0 / K)
    return edges, p, mids


def _mixture(D, H, q, centers, s_rel):
    """Return score numerator m, component g, weights w and arrays for derivative."""
    D = np.asarray(D, dtype=float)
    q = np.asarray(q, dtype=float)
    K = len(centers)
    x = C_KMS * np.asarray(centers) / H
    s2 = (s_rel * x) ** 2
    diff = D[:, None] - x[None, :]
    logk = -0.5 * np.log(2.0 * np.pi * s2)[None, :] - 0.5 * diff * diff / s2[None, :]
    with np.errstate(divide="ignore"):
        logq = np.where(q > 0, np.log(q), -np.inf)
    logits = logq[None, :] + logk
    shift = np.max(logits, axis=1, keepdims=True)
    expo = np.exp(np.clip(logits - shift, -745.0, 0.0))
    Z = expo.sum(axis=1)
    # L_k / Z_scaled = exp(logk - shift - log q?) ; w_k/q_k = L_k / sum_l q_l L_l
    K_scaled = np.exp(np.clip(logk - shift, -745.0, 700.0))
    w = expo / Z[:, None]
    g = 1.0 - D[:, None] * diff / s2[None, :]
    m = np.sum(w * g, axis=1)
    dg_dH = D[:, None] * (x[None, :] - 2.0 * D[:, None]) / (s2[None, :] * H)
    return D, H, q, x, s2, K_scaled, Z, w, g, m, dg_dH


def event_scores(D, H, q, centers, s_rel, need_derivative=True):
    """Per-event score psi and derivative d psi / dH; also q-derivative factors."""
    D, H, q, x, s2, K_scaled, Z, w, g, m, dg = _mixture(D, H, q, centers, s_rel)
    psi = m / H
    if not need_derivative:
        return psi
    var_g = np.sum(w * g * g, axis=1) - m * m
    Edg = np.sum(w * dg, axis=1)
    dpsi = (Edg + var_g / H) / H - m / (H * H)
    # factor for d psi_e / dq_k = (K_scaled_k / Z) * (g_k - m_e) / H
    fac = (K_scaled / Z[:, None]) * (g - m[:, None]) / H
    return psi, dpsi, fac


def root_solve(D, q, centers, s_rel, Hlo=15.0, Hhi=250.0, xtol=1e-10,
               score_tol=1e-9, maxit=60, H_init=None, scan_points=64):
    """Solve mean event score = 0 by bracketing + Brent, with Newton warm-start.

    Returns dict: H, ok, method, score_at_root, J, notes.
    A fit is ok only if a finite root is bracketed (or Newton converges with
    negative derivative) and |mean score| < score_tol.
    """
    D = np.asarray(D, dtype=float)
    if len(D) < 2 or not np.all(np.isfinite(D)):
        return {"H": float("nan"), "ok": False, "method": "invalid_data", "score": float("nan"), "J": float("nan")}
    q = np.asarray(q, dtype=float)
    if q.sum() <= 0 or not np.all(np.isfinite(q)):
        return {"H": float("nan"), "ok": False, "method": "invalid_q", "score": float("nan"), "J": float("nan")}
    q = q / q.sum()

    def S(h):
        return float(np.mean(event_scores(D, h, q, centers, s_rel, need_derivative=False)))

    # Try Newton from H_init if given (fast path for resampling), or 70/100.
    h = float(H_init) if H_init is not None else 70.0
    if not (Hlo < h < Hhi):
        h = 70.0 if Hlo < 70.0 < Hhi else 0.5 * (Hlo + Hhi)
    method = "newton"
    converged = False
    for _ in range(maxit):
        psi, dpsi, _ = event_scores(D, h, q, centers, s_rel, need_derivative=True)
        s = float(np.mean(psi)); ds = float(np.mean(dpsi))
        if abs(s) < score_tol:
            converged = True
            break
        if not np.isfinite(ds) or ds >= 0:
            break
        step = s / ds
        hn = h - step
        if not np.isfinite(hn) or hn <= Hlo or hn >= Hhi:
            break
        if abs(hn - h) <= xtol * max(1.0, hn):
            h = hn
            converged = True
            break
        h = hn
    if converged:
        psi, dpsi, _ = event_scores(D, h, q, centers, s_rel)
        s = float(np.mean(psi)); ds = float(np.mean(dpsi))
        if abs(s) < score_tol and np.isfinite(ds) and ds < 0:
            return {"H": h, "ok": True, "method": "newton", "score": s, "J": ds}

    # Robust bracket scan then Brent.
    grid = np.geomspace(Hlo, Hhi, scan_points)
    vals = np.array([S(x) for x in grid])
    brackets = []
    for i in range(len(grid) - 1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] == 0.0:
            return {"H": float(grid[i]), "ok": True, "method": "grid_zero", "score": S(grid[i]),
                    "J": float(np.mean(event_scores(D, grid[i], q, centers, s_rel)[1]))}
        if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] < 0:
            brackets.append((grid[i], grid[i + 1]))
    if not brackets:
        return {"H": float("nan"), "ok": False, "method": "no_bracket", "score": float("nan"), "J": float("nan")}
    roots = []
    for a, b in brackets:
        try:
            r = brentq(S, a, b, xtol=xtol, rtol=4 * np.finfo(float).eps, maxiter=100)
            psi, dpsi, _ = event_scores(D, r, q, centers, s_rel)
            roots.append((r, float(np.mean(psi)), float(np.mean(dpsi))))
        except Exception:
            pass
    if not roots:
        return {"H": float("nan"), "ok": False, "method": "brent_failed", "score": float("nan"), "J": float("nan")}
    valid = [r for r in roots if abs(r[1]) < score_tol and r[2] < 0]
    if not valid:
        return {"H": float("nan"), "ok": False, "method": "root_failed_checks", "score": float("nan"), "J": float("nan")}
    # If multiple roots, report the one with strongest negative curvature; flag.
    r, s, ds = max(valid, key=lambda t: -t[2])
    note = "multiple_brackets" if len(brackets) > 1 else "unique_bracket"
    return {"H": float(r), "ok": True, "method": "brent_scan", "score": s, "J": ds, "note": note}


def estimate_fit(D, q, centers, s_rel, H_init=None, **kw):
    """Fit Hhat and return Hhat, V_event, phi, J, ok, diagnostics."""
    res = root_solve(D, q, centers, s_rel, H_init=H_init, **kw)
    if not res["ok"]:
        res.update({"V_event": float("nan"), "phi": np.full(len(q), np.nan), "J": float("nan"), "J_event": float("nan")})
        return res
    Hhat = res["H"]
    psi, dpsi, fac = event_scores(D, Hhat, q, centers, s_rel)
    J = float(np.mean(dpsi))
    n = len(D)
    if n < 2 or not np.isfinite(J) or J >= 0:
        res.update({"ok": False, "V_event": float("nan"), "phi": np.full(len(q), np.nan), "J": J, "J_event": J})
        return res
    Vev = float(np.var(psi, ddof=1) / (n * J * J))
    Dk = np.mean(fac, axis=0)
    phi_raw = -Dk / J
    qn = np.asarray(q, dtype=float) / np.sum(q)
    phi = phi_raw - np.sum(qn * phi_raw)
    res.update({"V_event": Vev, "phi": phi, "J": J, "J_event": J})
    return res


def gh_nodes(nq):
    x, w = np.polynomial.hermite.hermgauss(nq)
    return x, w / math.sqrt(math.pi)


def population_measure(p_host, centers, H0, s_rel, nq=40):
    """Gauss-Hermite representation of the event law: D nodes and weights."""
    xq, wq = gh_nodes(nq)
    d = C_KMS * np.asarray(centers) / H0
    sig = s_rel * d
    D = (d[:, None] + math.sqrt(2.0) * sig[:, None] * xq[None, :]).ravel()
    wt = (np.asarray(p_host)[:, None] * np.ones((1, nq)) * wq[None, :]).ravel()
    return D, wt / wt.sum()


def population_stats(H, q, centers, s_rel, Dpop, wtpop):
    """Population mean score S, derivative J, centred influence phi and event-score variance."""
    psi, dpsi, fac = event_scores(Dpop, H, q, centers, s_rel)
    S = float(np.sum(wtpop * psi))
    J = float(np.sum(wtpop * dpsi))
    Dk = np.sum(fac * wtpop[:, None], axis=0)
    phi_raw = -Dk / J
    qn = np.asarray(q, dtype=float) / np.sum(q)
    phi = phi_raw - np.sum(qn * phi_raw)
    # Var under population of score (not divided by n_e)
    m = S
    var_score = float(np.sum(wtpop * (psi - m) ** 2))
    return {"S": S, "J": J, "phi": phi, "var_score": var_score, "tau2": var_score / (J * J)}


def pseudo_true(q, centers, s_rel, Dpop, wtpop, H0=70.0, Hlo=20.0, Hhi=200.0, tol=1e-10):
    """Catalogue-dependent pseudo-true H*(q): root of population score."""
    q = np.asarray(q, dtype=float)
    if q.sum() <= 0:
        return float("nan")
    q = q / q.sum()

    def f(h):
        return float(np.sum(wtpop * event_scores(Dpop, h, q, centers, s_rel, need_derivative=False)))

    # Check bracket; expand once if needed.
    lo, hi = Hlo, Hhi
    fa, fb = f(lo), f(hi)
    if not (np.isfinite(fa) and np.isfinite(fb)) or fa * fb > 0:
        grid = np.geomspace(10.0, 400.0, 80)
        vals = np.array([f(x) for x in grid])
        br = [(grid[i], grid[i + 1]) for i in range(len(grid) - 1) if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] < 0]
        if not br:
            return float("nan")
        lo, hi = br[0]
    try:
        return float(brentq(f, lo, hi, xtol=tol, rtol=4 * np.finfo(float).eps, maxiter=120))
    except Exception:
        return float("nan")


def draw_events(n_e, host_p, centers, H0, s_rel, rng):
    """Draw host bins and Gaussian distance data."""
    j = rng.choice(len(host_p), size=n_e, p=host_p)
    d = C_KMS * np.asarray(centers)[j] / H0
    return d + rng.normal(0.0, 1.0, size=n_e) * (s_rel * d)


def raw_hist(bins, K, weights=None):
    if len(bins) == 0:
        return np.full(K, np.nan)
    if weights is None:
        weights = np.ones(len(bins), dtype=float)
    c = np.bincount(np.asarray(bins, dtype=int), weights=np.asarray(weights, dtype=float), minlength=K)
    s = c.sum()
    return c / s if s > 0 else np.full(K, np.nan)


def fixed_parent_bins(N, K):
    counts = np.full(K, N // K, dtype=int)
    counts[: N - counts.sum()] += 1
    return np.repeat(np.arange(K), counts)


def pi_unequal_z(z):
    return 0.10 + 0.60 / (1.0 + np.exp(-(np.asarray(z) - 0.14) / 0.045))

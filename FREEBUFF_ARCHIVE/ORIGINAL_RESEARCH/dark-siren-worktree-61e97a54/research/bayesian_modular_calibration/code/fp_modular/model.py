"""Core implementation (numpy + scipy only).

Model (one stratum; strata are independent, so a K-stratum functional is a sum):
  pi ~ Beta(a, b)                              selection probability
  validation: v units, r ~ Bin(v, pi)          independent validation sample (superpopulation form)
  lambda ~ Gamma(shape s, rate rho)            frame intensity; s = rho = 0 is the scale-invariant limit
  N | lambda ~ Poisson(lambda)                 unknown analysis-frame stratum size
  catalogue: c | N, pi ~ Bin(N, pi);  u = N - c  uncatalogued units  (target: tau = g*(c+u))
Given (c, pi):  u ~ NegBin(size s+c, success prob p = (rho+pi)/(1+rho))   [Proposition 1]
"""
from __future__ import annotations
from dataclasses import dataclass
import math
import numpy as np
from scipy.special import gammaln, betaln, roots_jacobi


@dataclass(frozen=True)
class Prior:
    a: float = 1.0      # Beta prior on pi
    b: float = 1.0
    s: float = 0.0      # Gamma(s, rho) prior on the frame intensity; (0,0) = scale invariant
    rho: float = 0.0

    def __post_init__(self):
        if not (self.a > 0 and self.b > 0 and self.s >= 0 and self.rho >= 0):
            raise ValueError("need a,b>0 and s,rho>=0")
        if (self.s == 0) != (self.rho == 0):
            raise ValueError("s and rho must both be zero (scale-invariant) or both positive")


@dataclass(frozen=True)
class Stratum:
    c: int   # catalogued count
    v: int   # validation sample size
    r: int   # validation units that are catalogued

    def __post_init__(self):
        if not (0 <= self.r <= self.v) or self.c < 0:
            raise ValueError("need 0<=r<=v and c>=0")


def beta_posterior_params(prior: Prior, d: Stratum):
    """Validation-only (cut) posterior of pi: Beta(a+r, b+v-r)."""
    return prior.a + d.r, prior.b + d.v - d.r


def _check_proper(prior: Prior, d: Stratum):
    if prior.s + d.c <= 0:
        raise ValueError("size s+c must be positive (scale-invariant prior needs c>=1; boundary case)")


def _log_nb_pmf(u, size, p):
    u = np.asarray(u, float)
    return gammaln(u + size) - gammaln(size) - gammaln(u + 1) + size * np.log(p) + u * np.log1p(-p)


def _grid(prior: Prior, d: Stratum, umax: int | None):
    if umax is None:
        umax = int(min(2_000_000, max(2000, 400 * (1 + d.c))))
    return np.arange(umax + 1)


def posterior_u_joint(prior: Prior, d: Stratum, umax: int | None = None):
    """Full-joint posterior pmf of u given (c, r): closed form
       P(u|c,r) proportional to Gamma(s+c+u)/u! * (1+rho)^(-u) * B(a+r+c, b+v-r+u).
    Returns (pmf over 0..umax, truncated_mass)."""
    _check_proper(prior, d)
    u = _grid(prior, d, umax)
    logw = (gammaln(prior.s + d.c + u) - gammaln(u + 1.0) - u * math.log1p(prior.rho)
            + betaln(prior.a + d.r + d.c, prior.b + d.v - d.r + u))
    m = logw.max(); w = np.exp(logw - m)
    return _normalise_with_tail(w, logw, m, prior, d)


def _normalise_with_tail(w, logw, m, prior, d):
    Z = w.sum()
    pmf = w / Z
    # tail estimate: the last-term decay rate; geometric (rho>0) or power law (rho=0)
    k = len(w) - 1
    last = w[-1]
    if prior.rho > 0:
        ratio = min(max(w[-1] / w[-2], 0.0), 0.999999) if w[-2] > 0 else 0.0
        tail = last * ratio / (1 - ratio) if ratio < 1 else float("nan")
    else:
        slope = (logw[-1] - logw[-1 - max(1, k // 2)]) / (math.log(k) - math.log(k - max(1, k // 2)))
        gamma = -slope
        tail = last * k / (gamma - 1) if gamma > 1 else float("inf")
    return pmf, float(tail / (Z + tail)) if np.isfinite(tail) else 1.0


def _gj_nodes(alpha, beta, n):
    """Gauss-Jacobi nodes/weights for the Beta(alpha,beta) probability measure on [0,1]."""
    x, w = roots_jacobi(n, beta - 1.0, alpha - 1.0)   # weight (1-x)^(beta-1)(1+x)^(alpha-1)
    pts = (x + 1.0) / 2.0                               # pi = (1+x)/2  -> pi^(alpha-1)(1-pi)^(beta-1)
    return pts, w / w.sum()


def posterior_u_cut(prior: Prior, d: Stratum, umax: int | None = None, n_quad: int = 400):
    """Cut posterior pmf: integrate NB(u; s+c, p(pi)) against Beta(a+r, b+v-r) by Gauss-Jacobi."""
    _check_proper(prior, d)
    al, be = beta_posterior_params(prior, d)
    u = _grid(prior, d, umax)
    pts, wq = _gj_nodes(al, be, n_quad)
    size = prior.s + d.c
    p = (prior.rho + pts) / (1.0 + prior.rho)
    logp = _log_nb_pmf(u[:, None], size, p[None, :])
    pmf = (np.exp(logp) * wq[None, :]).sum(axis=1)
    cum = pmf.sum()
    return pmf, float(max(0.0, 1.0 - cum))


def posterior_u_plugin(prior: Prior, d: Stratum, umax: int | None = None, estimator: str = "posterior_mean"):
    """Plug-in: fix pi at a point estimate (posterior mean or MLE) and use the exact conditional NB."""
    _check_proper(prior, d)
    al, be = beta_posterior_params(prior, d)
    if estimator == "posterior_mean":
        pihat = al / (al + be)
    elif estimator == "mle":
        if d.v == 0 or d.r == 0:
            raise ValueError("MLE of pi is 0 (weights undefined)")
        pihat = d.r / d.v
    else:
        raise ValueError(estimator)
    u = _grid(prior, d, umax)
    p = (prior.rho + pihat) / (1.0 + prior.rho)
    pmf = np.exp(_log_nb_pmf(u, prior.s + d.c, p))
    return pmf, float(max(0.0, 1.0 - pmf.sum()))


def pmf_moments(pmf):
    u = np.arange(len(pmf)); m = float((u * pmf).sum()); return m, float(((u - m) ** 2 * pmf).sum())


def interval_from_pmf(pmf, level=0.95):
    """Equal-tailed interval [lo, hi] of integers: smallest lo with F(lo)>=(1-level)/2 and hi with F(hi)>=1-(1-level)/2."""
    F = np.cumsum(pmf) / np.sum(pmf)
    tail = (1 - level) / 2
    lo = int(np.searchsorted(F, tail, side="left")); hi = int(np.searchsorted(F, 1 - tail, side="left"))
    return lo, hi


# ---- closed forms for the scale-invariant case (s = rho = 0), conditional on c >= 1 ----
def scale_invariant_cut_moments(c, alpha, beta):
    """Mean and variance of u under the cut (= joint) posterior, Beta-negative-binomial(c; alpha, beta).
    mean finite iff alpha>1; variance finite iff alpha>2."""
    mean = c * beta / (alpha - 1) if alpha > 1 else math.inf
    var = (c * beta * (alpha + beta - 1) * (c + alpha - 1) / ((alpha - 1) ** 2 * (alpha - 2))) if alpha > 2 else math.inf
    return mean, var


def plugin_scale_invariant_moments(c, pihat):
    """Horvitz-Thompson form: E[u]=c(1-pi)/pi, Var[u]=c(1-pi)/pi^2."""
    return c * (1 - pihat) / pihat, c * (1 - pihat) / pihat ** 2


# ---- exact calibration calculations --------------------------------------------------------
def prior_predictive_table(prior: Prior, v: int, cmax: int, umax: int):
    """Closed-form joint pmf P(c, r, u) of the prior predictive (proper prior only, s,rho>0):
       C(v,r) * Gamma(s+c+u)/(c! u! Gamma(s)) * rho^s (1+rho)^-(s+c+u) * B(a+r+c, b+v-r+u)/B(a,b)."""
    if prior.s <= 0:
        raise ValueError("needs a proper prior (s,rho>0)")
    c = np.arange(cmax + 1)[:, None, None]; r = np.arange(v + 1)[None, :, None]; u = np.arange(umax + 1)[None, None, :]
    lg = (gammaln(v + 1) - gammaln(r + 1) - gammaln(v - r + 1)
          + gammaln(prior.s + c + u) - gammaln(c + 1) - gammaln(u + 1) - gammaln(prior.s)
          + prior.s * math.log(prior.rho) - (prior.s + c + u) * math.log1p(prior.rho)
          + betaln(prior.a + r + c, prior.b + v - r + u) - betaln(prior.a, prior.b))
    return np.exp(lg)


def _method_pmf(method, prior, d, umax):
    if method == "joint":
        return posterior_u_joint(prior, d, umax)[0]
    if method == "cut":
        return posterior_u_cut(prior, d, umax)[0]
    if method == "plugin":
        return posterior_u_plugin(prior, d, umax)[0]
    raise ValueError(method)


def bayes_coverage(prior: Prior, v: int, method: str, level=0.95, cmax=600, umax=600):
    """Exact prior-predictive (Bayesian) coverage of the equal-tailed interval of `method`, computed with the
    TRUE (joint) posterior.  Equals `level` only approximately for discrete data; compare methods to 'joint'.
    Returns (coverage, mass_in_table)."""
    P = prior_predictive_table(prior, v, cmax, umax)
    cov = 0.0
    for c in range(cmax + 1):
        for r in range(v + 1):
            Pcr = P[c, r, :]
            mass = Pcr.sum()
            if mass < 1e-300:
                continue
            d = Stratum(c, v, r)
            if prior.s + c <= 0:
                continue
            lo, hi = interval_from_pmf(_method_pmf(method, prior, d, umax), level)
            cov += Pcr[lo:hi + 1].sum()
    return float(cov), float(P.sum())


def frequentist_coverage(prior: Prior, N: int, pi: float, v: int, method: str, level=0.95, umax=None):
    """Exact frequentist coverage under a FIXED frame size N and selection prob pi:
    c ~ Bin(N, pi), r ~ Bin(v, pi) independent; interval for u = N - c.  Enumerated exactly."""
    from scipy.stats import binom
    cov = 0.0
    for c in range(N + 1):
        pc = binom.pmf(c, N, pi)
        if pc == 0 or prior.s + c <= 0:
            continue
        for r in range(v + 1):
            pr = binom.pmf(r, v, pi)
            lo, hi = interval_from_pmf(_method_pmf(method, prior, Stratum(c, v, r), umax), level)
            if lo <= N - c <= hi:
                cov += pc * pr
    return float(cov)


# ---- Bayesian finite-population correction for a FRAME proportion (Theorem 4) ----------------
def frame_proportion_variance(a, b, n, M):
    """Var(pi_F | r) for pi_F = S/M, S = hits in a frame of M units, validation SRSWOR of size n (any r).
       = (1-n/M)(1+(a+b)/M) * (alpha*beta)/((alpha+beta)^2 (alpha+beta+1)),  alpha+beta = a+b+n.
       Returns (variance_factor_function_of_r) as a callable of r."""
    def var(r):
        al, be = a + r, b + n - r
        return (1 - n / M) * (1 + (a + b) / M) * al * be / ((al + be) ** 2 * (al + be + 1))
    return var


def frame_proportion_variance_bruteforce(a, b, n, M, r):
    """Direct enumeration: prior S ~ BetaBin(M; a, b); likelihood Hypergeom(r; M, S, n)."""
    from scipy.special import comb
    S = np.arange(M + 1)
    logprior = gammaln(M + 1) - gammaln(S + 1) - gammaln(M - S + 1) + betaln(a + S, b + M - S) - betaln(a, b)
    with np.errstate(divide="ignore"):
        loglik = (np.log(comb(S, r)) + np.log(comb(M - S, n - r)) - math.log(comb(M, n)))
    lp = logprior + loglik
    lp[~np.isfinite(lp)] = -np.inf
    w = np.exp(lp - lp.max()); w /= w.sum()
    m = float((w * S).sum()); return float((w * (S - m) ** 2).sum() / M ** 2)

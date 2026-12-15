"""Independent re-implementation (no import of dark_siren_robustness) of the one-event hidden-host model used in
scripts/run_host_misspecification_sensitivity_surface.py (revision ecb26088).
Generator: host j ~ Categorical(w), d ~ N(c z_j/H0*, sigma) conditioned on d>0 (redraw), sigma = nf*c*0.03/H0*.
Inference: uniform prior on [50,90]; per-host likelihood N(d; c z_j/H0, sigma)/Phi(c z_j/(H0 sigma)).
Arms: base (0.7,0.3), reversed (0.3,0.7), equal (0.5,0.5) on hosts z=(0.02,0.04) with hidden host omitted;
oracle = base weights scaled by (1-f) plus hidden host z_h with weight f."""
import numpy as np
from scipy.special import log_ndtr, logsumexp
C = 299792.458
Z_LISTED = np.array([0.02, 0.04])
PRIOR = (50.0, 90.0)

def sigma_of(truth, nf): return nf * C * 0.03 / truth

def log_comp(d, z, H0, sigma):
    """log of truncated-normal component density, d (nd,), H0 (nH,) -> (nd,nH)."""
    mu = C * z / H0[None, :]
    return (-0.5 * ((d[:, None] - mu) / sigma) ** 2 - np.log(sigma * np.sqrt(2 * np.pi)) - log_ndtr(mu / sigma))

def loglik(d, H0, sigma, arm, f=0.0, zh=None):
    d = np.atleast_1d(np.asarray(d, float))
    if arm == 'base': v = [0.7, 0.3]
    elif arm == 'reversed': v = [0.3, 0.7]
    elif arm == 'equal': v = [0.5, 0.5]
    elif arm == 'oracle': v = [0.7 * (1 - f), 0.3 * (1 - f)]
    else: raise ValueError(arm)
    terms = [np.log(v[0]) + log_comp(d, Z_LISTED[0], H0, sigma), np.log(v[1]) + log_comp(d, Z_LISTED[1], H0, sigma)]
    if arm == 'oracle' and f > 0:
        terms.append(np.log(f) + log_comp(d, zh, H0, sigma))
    return logsumexp(np.stack(terms), axis=0)

def true_density(d, truth, sigma, f, zh):
    d = np.asarray(d, float); out = np.zeros_like(d)
    for z, w in ((0.02, 0.7 * (1 - f)), (0.04, 0.3 * (1 - f)), (zh, f)):
        if w == 0: continue
        mu = C * z / truth
        out += w * np.exp(-0.5 * ((d - mu) / sigma) ** 2) / (sigma * np.sqrt(2 * np.pi)) / np.exp(log_ndtr(mu / sigma))
    return out * (d > 0)

def prior_grid(step=0.025):
    n = int(round((PRIOR[1] - PRIOR[0]) / step)) + 1
    return np.linspace(PRIOR[0], PRIOR[1], n)

def cdf_from_loglik(LL):
    """LL (nd,nH) on prior grid -> posterior CDF (nd,nH) by cumulative trapezoid, normalised (as repo)."""
    LL = LL - LL.max(axis=1, keepdims=True)
    p = np.exp(LL)
    return p

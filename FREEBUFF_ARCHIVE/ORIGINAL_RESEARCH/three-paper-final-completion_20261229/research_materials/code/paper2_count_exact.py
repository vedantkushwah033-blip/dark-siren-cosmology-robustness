"""Paper 2 follow-up: exact count-model calculations and validation-sample-size scan.

New independent implementation of the D-A independent-validation count model
and exact proper-prior prior-predictive coverage. Also records the D-B exact
anchors from Tier 0 for the four-cell table. No Monte Carlo.
"""
from __future__ import annotations
import json, math, os, time
import numpy as np
from scipy.special import betaln, gammaln, roots_jacobi
from scipy.stats import binom, norm

OUT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
LEVEL = 0.95
QLO, QHI = 0.025, 0.975
Z = norm.ppf(QHI)

def interval_from_pmf(pmf):
    F = np.cumsum(pmf)
    F = F / F[-1]
    lo = int(np.searchsorted(F, QLO, side="left"))
    hi = int(np.searchsorted(F, QHI, side="left"))
    return lo, hi

def bnb_logpmf(c, u, alpha, beta):
    return (gammaln(c + u) - gammaln(c) - gammaln(u + 1.0)
            + betaln(alpha + c, beta + u) - betaln(alpha, beta))

def nb_logpmf(c, u, p):
    return (gammaln(c + u) - gammaln(c) - gammaln(u + 1.0)
            + c * np.log(p) + u * np.log1p(-p))

def da_freq_row(N, pi, v, a=2, b=3, umax=1200):
    u = np.arange(umax + 1, dtype=float)
    r = np.arange(v + 1)
    # matrix of BNB pmf for each r
    alpha = a + r
    beta = b + v - r
    logp_cut = bnb_logpmf(None if False else 0, 0, 1, 1)  # shape check only
    # shape (v+1, umax+1)
    logp_cut = (gammaln(np.arange(N + 1)[:, None, None] + u[None, None, :]) if False else None)
    # loop c; vectorise r and u
    cov_cut = cov_plug = 0.0
    W_cut = W_plug = 0.0
    inf_var_prob = 0.0
    for c in range(1, N + 1):
        pc = binom.pmf(c, N, pi)
        if pc < 1e-300:
            continue
        U = N - c
        rp = binom.pmf(r, v, pi)
        alpha = (a + r)[:, None]
        beta = (b + v - r)[:, None]
        logcut = (gammaln(c + u)[None, :] - gammaln(c) - gammaln(u + 1.0)[None, :]
                  + betaln(alpha + c, beta + u[None, :]) - betaln(alpha, beta))
        logcut -= logcut.max(axis=1, keepdims=True)
        pcut = np.exp(logcut)
        pcut /= pcut.sum(axis=1, keepdims=True)
        # interval per r
        F = np.cumsum(pcut, axis=1)
        lo = np.argmax(F >= QLO, axis=1)
        hi = np.argmax(F >= QHI, axis=1)
        cov_cut += pc * float(np.sum(rp * ((lo <= U) & (U <= hi))))
        # posterior variance of cut
        alpha1d = a + r
        beta1d = b + v - r
        finite = alpha1d > 2
        if np.any(finite):
            var = c * beta1d[finite] * (alpha1d[finite] + beta1d[finite] - 1.0) * (alpha1d[finite] + c - 1.0) / (
                (alpha1d[finite] - 1.0) ** 2 * (alpha1d[finite] - 2.0))
            W_cut += pc * float(np.sum(rp[finite] * var))
        inf_var_prob += pc * float(np.sum(rp[~finite]))
        # plug-in
        phat = (a + r) / (a + b + v)
        logplug = nb_logpmf(c, u[None, :], phat[:, None])
        logplug -= logplug.max(axis=1, keepdims=True)
        pplug = np.exp(logplug)
        pplug /= pplug.sum(axis=1, keepdims=True)
        Fp = np.cumsum(pplug, axis=1)
        lop = np.argmax(Fp >= QLO, axis=1)
        hip = np.argmax(Fp >= QHI, axis=1)
        cov_plug += pc * float(np.sum(rp * ((lop <= U) & (U <= hip))))
        varplug = c * (1.0 - phat) / phat ** 2
        W_plug += pc * float(np.sum(rp * varplug))
    # because pc doesn't sum over r? pc*sum_r rp includes all r; fine
    return {"N": N, "pi": pi, "v": v, "umax": umax,
            "coverage_cut": cov_cut, "coverage_plugin": cov_plug,
            "mean_posterior_var_cut": W_cut, "mean_posterior_var_plugin": W_plug,
            "P_cut_var_infinite": inf_var_prob}

def da_bayes_row(a, b, s, rho, v, cmax=300, umax=300, n_quad=200):
    u = np.arange(umax + 1, dtype=float)
    nodes = {}
    for r in range(v + 1):
        alpha, beta = a + r, b + v - r
        x, wq = roots_jacobi(n_quad, beta - 1.0, alpha - 1.0)
        nodes[r] = ((x + 1.0) / 2.0, wq / wq.sum())
    cov = {"joint": 0.0, "cut": 0.0, "plugin": 0.0}
    mass = 0.0
    log_fact_v = gammaln(v + 1.0)
    for c in range(0, cmax + 1):
        for r in range(v + 1):
            logP = (log_fact_v - gammaln(r + 1.0) - gammaln(v - r + 1.0)
                    + gammaln(s + c + u) - gammaln(c + 1.0) - gammaln(u + 1.0)
                    - gammaln(s) + s * math.log(rho) - (s + c + u) * math.log1p(rho)
                    + betaln(a + r + c, b + v - r + u) - betaln(a, b))
            if logP.max() < -740:
                continue
            P = np.exp(logP)
            m = float(P.sum())
            if m < 1e-300:
                continue
            mass += m
            lj = gammaln(s + c + u) - gammaln(u + 1.0) - u * math.log1p(rho) + betaln(a + r + c, b + v - r + u)
            pj = np.exp(lj - lj.max()); pj /= pj.sum()
            lo, hi = interval_from_pmf(pj)
            cov["joint"] += float(P[lo:hi + 1].sum())
            pihat = (a + r) / (a + b + v)
            pp = np.exp(nb_logpmf(s + c, u, (rho + pihat) / (1.0 + rho)))
            pp /= pp.sum()
            lo, hi = interval_from_pmf(pp)
            cov["plugin"] += float(P[lo:hi + 1].sum())
            pts, wq = nodes[r]
            pn = (rho + pts) / (1.0 + rho)
            lmat = (gammaln(s + c + u)[:, None] - gammaln(s + c) - gammaln(u + 1.0)[:, None]
                    + (s + c) * np.log(pn)[None, :] + u[:, None] * np.log1p(-pn)[None, :])
            pc = np.exp(lmat) @ wq
            pc /= pc.sum()
            lo, hi = interval_from_pmf(pc)
            cov["cut"] += float(P[lo:hi + 1].sum())
    return {"a": a, "b": b, "s": s, "rho": rho, "v": v, "cmax": cmax, "umax": umax,
            "table_mass": mass, "coverage": cov}

def gaussian_misspec(nv, ne, mu_v, mu_e, theta0=0.0, h0=0.0, a=1.0):
    """Exact asymptotic/posterior normal model: V|theta~N(theta,1), E|theta,h~N(h+a theta,1).
    True means are mu_v, mu_e. Returns cut and joint pseudo-trues and estimators.
    """
    theta_j = (nv * mu_v + a * ne * mu_e) / (nv + a * a * ne)
    h_j = mu_e - a * theta_j
    theta_c = mu_v
    h_c = mu_e - a * mu_v
    return {"nv": nv, "ne": ne, "mu_v": mu_v, "mu_e": mu_e, "a": a,
            "joint_pseudo_theta": theta_j, "joint_pseudo_h": h_j,
            "cut_pseudo_theta": theta_c, "cut_pseudo_h": h_c,
            "bias_joint_vs_truth": h_j - h0, "bias_cut_vs_truth": h_c - h0,
            "diff_joint_cut": h_j - h_c,
            "post_var_joint_h": 1.0 / ne,
            "post_var_cut_theta": 1.0 / nv, "post_var_cut_h_given_theta": 1.0 / ne}

def main():
    start = time.time()
    res = {"experiment": "Paper2 exact count-model checks",
           "random_numbers_used": False,
           "validation_sample_size_scan": [], "proper_prior_anchors": [],
           "gaussian_misspecification_cells": []}
    for v in [5, 10, 20, 40, 80]:
        row = da_freq_row(200, 0.3, v)
        res["validation_sample_size_scan"].append(row)
        print("v", v, row, flush=True)
    for v in [10, 40]:
        row = da_bayes_row(2, 3, 2.0, 0.05, v)
        res["proper_prior_anchors"].append(row)
        print("bayes v", v, row["coverage"], "mass", row["table_mass"], flush=True)
    for nv, ne in [(30, 30), (100, 100), (300, 100), (300, 300)]:
        # misspecified true means: validation mean 0.4 (not theta0=0), event mean 1.2 (not 0)
        res["gaussian_misspecification_cells"].append(
            gaussian_misspec(nv, ne, mu_v=0.4, mu_e=1.2, theta0=0.0, h0=0.0, a=1.0))
    res["db_anchor_values_from_tier0"] = {
        "N300_n60_theta0.5_flat": {"cut": 0.9533467814659747, "joint": 0.9480909496658877,
                                    "naive": 0.9822974791423160, "plugin": 0.6381364243633626},
        "N300_n60_theta0.1_flat": {"cut": 0.9531267561692006, "joint": 0.9358624626088150,
                                    "naive": 0.9706336198975435, "plugin": 0.6316643429473299},
        "proper_prior_nb_r2_m300": {"cut": 0.9534855187, "joint": 0.9538340845,
                                     "naive": 0.9870561185, "plugin": 0.6347869243},
        "source": "Tier 0 T0-02 exact recomputation; retained as cross-design anchor, not new."}
    res["total_elapsed_s"] = time.time() - start
    with open(os.path.join(OUT, "paper2_count_exact.json"), "w") as fh:
        json.dump(res, fh, indent=2)
    print("DONE", time.time() - start, flush=True)

if __name__ == "__main__":
    main()

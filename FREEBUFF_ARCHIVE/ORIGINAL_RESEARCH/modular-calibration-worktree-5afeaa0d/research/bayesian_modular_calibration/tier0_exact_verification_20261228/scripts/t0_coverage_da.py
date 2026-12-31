"""T0-01: reproduce exact D-A independent-validation coverage (deterministic).

Model D-A (docs/02, fp_modular, verification/exact_calibration_exploratory.py):
  N fixed; c ~ Bin(N, pi); validation r ~ Bin(v, pi) independent of c;
  u = N - c (unseen total).  Priors: pi ~ Beta(a,b);
  N | lambda ~ Poisson(lambda), lambda ~ Gamma(shape s, rate rho).
  s=rho=0 is the scale-invariant case (requires c>=1).
Methods:
  joint  : full posterior of u;  cut: pi posterior from validation only;
  plugin : pi fixed at posterior mean (a+r)/(a+b+v).
Equal-tailed 95% integer intervals from the method pmf; coverage uses the
complete data space (no random numbers, no Monte Carlo).

Two independent computational routes are run for the frequentist rows:
  route A: closed-form log-pmf via gammaln/betaln (scipy.special);
  route B: pmf recurrence from the u=0 value (only factorials/products).
"""
import json
import math
import os
import time

import numpy as np
from scipy.special import betaln, gammaln, roots_jacobi
from scipy.stats import binom, norm

HERE = os.path.dirname(os.path.abspath(__file__))
AUDIT = os.path.normpath(os.path.join(HERE, ".."))
BASE = os.path.normpath(os.path.join(AUDIT, ".."))  # bayesian_modular_calibration
OUT = os.path.join(AUDIT, "results")
os.makedirs(OUT, exist_ok=True)
LEVEL = 0.95
Q_LO = (1 - LEVEL) / 2
Q_HI = 1 - Q_LO
Z = norm.ppf(Q_HI)


def interval_from_cdf(F, q_lo=Q_LO, q_hi=Q_HI):
    """Smallest indices with F>=q, on a normalised cumulative array."""
    lo = int(np.searchsorted(F, q_lo, side="left"))
    hi = int(np.searchsorted(F, q_hi, side="left"))
    return lo, hi


def interval_from_pmf(pmf):
    F = np.cumsum(pmf)
    F = F / F[-1]
    return interval_from_cdf(F)


def nb_pmf_log_routeA(c, u, p):
    return (gammaln(c + u) - gammaln(c) - gammaln(u + 1.0)
            + c * math.log(p) + u * math.log1p(-p))


def nb_pmf_routeB(c, u, p):
    """NB(size=c, prob=p) pmf by recurrence, independent of gammaln."""
    pmf = np.empty_like(u, dtype=float)
    pmf[0] = p ** c
    if len(u) > 1:
        k = u[1:]
        logr = np.log((c + k - 1.0) / k) + np.log1p(-p)
        pmf[1:] = pmf[0] * np.exp(np.cumsum(logr))
    return pmf


def bnb_pmf_routeA(c, u, alpha, beta):
    return np.exp(gammaln(c + u) - gammaln(c) - gammaln(u + 1.0)
                  + betaln(alpha + c, beta + u) - betaln(alpha, beta))


def bnb_pmf_routeB(c, u, alpha, beta):
    """BNB(size=c, alpha, beta) pmf by recurrence, independent of gammaln."""
    pmf = np.empty_like(u, dtype=float)
    pmf[0] = math.exp(betaln(alpha + c, beta) - betaln(alpha, beta))
    if len(u) > 1:
        k = u[1:]
        logr = (np.log((c + k - 1.0) / k)
                + np.log((beta + k - 1.0) / (alpha + beta + c + k - 1.0)))
        pmf[1:] = pmf[0] * np.exp(np.cumsum(logr))
    return pmf


def da_frequentist_row(N, pi, v, a=2, b=3, umax=3000):
    """Exact D-A frequentist coverage for one (N, pi, v) row."""
    u = np.arange(umax + 1, dtype=float)
    covA = {"cut": 0.0, "plugin": 0.0}
    covB = {"cut": 0.0, "plugin": 0.0}
    W = {"cut": 0.0, "plugin": 0.0}
    V = {"cut": 0.0, "plugin": 0.0}
    cut_var_infinite_prob = 0.0
    endpoint_mismatch = 0
    max_rel_pmf_diff = 0.0
    p_c0 = binom.pmf(0, N, pi)
    for c in range(1, N + 1):
        pc = binom.pmf(c, N, pi)
        for r in range(v + 1):
            w = pc * binom.pmf(r, v, pi)
            if w < 1e-300:
                continue
            alpha, beta = a + r, b + v - r
            # cut = BNB(c, alpha, beta) under scale-invariant prior
            pmfA = bnb_pmf_routeA(c, u, alpha, beta)
            pmfB = bnb_pmf_routeB(c, u, alpha, beta)
            max_rel_pmf_diff = max(max_rel_pmf_diff,
                                   float(np.max(np.abs(pmfA - pmfB) / np.maximum(pmfA, 1e-300))))
            loA, hiA = interval_from_pmf(pmfA)
            loB, hiB = interval_from_pmf(pmfB)
            if (loA, hiA) != (loB, hiB):
                endpoint_mismatch += 1
            U = N - c
            covA["cut"] += w * (loA <= U <= hiA)
            covB["cut"] += w * (loB <= U <= hiB)
            # moments of cut; finite variance iff alpha>2
            if alpha > 2:
                mean_cut = c * beta / (alpha - 1.0)
                var_cut = c * beta * (alpha + beta - 1.0) * (alpha + c - 1.0) / (
                    (alpha - 1.0) ** 2 * (alpha - 2.0))
                W["cut"] += w * var_cut
                V["cut"] += w * (mean_cut - U) ** 2
            else:
                cut_var_infinite_prob += w
            # plugin NB(c, pihat)
            phat = (a + r) / (a + b + v)
            pA = np.exp(nb_pmf_log_routeA(c, u, phat))
            pB = nb_pmf_routeB(c, u, phat)
            max_rel_pmf_diff = max(max_rel_pmf_diff,
                                   float(np.max(np.abs(pA - pB) / np.maximum(pA, 1e-300))))
            loA2, hiA2 = interval_from_pmf(pA)
            loB2, hiB2 = interval_from_pmf(pB)
            if (loA2, hiA2) != (loB2, hiB2):
                endpoint_mismatch += 1
            covA["plugin"] += w * (loA2 <= U <= hiA2)
            covB["plugin"] += w * (loB2 <= U <= hiB2)
            mean_plug = c * (1 - phat) / phat
            var_plug = c * (1 - phat) / phat ** 2
            W["plugin"] += w * var_plug
            V["plugin"] += w * (mean_plug - U) ** 2
    pred_plug = 2 * norm.cdf(Z * math.sqrt(W["plugin"] / V["plugin"])) - 1
    res = {
        "dgp": "D-A independent validation",
        "N": N, "pi": pi, "v": v, "prior": f"Beta({a},{b}), scale-invariant N",
        "estimand": "u = N - c (realised unseen total)",
        "conditioning": "c~Bin(N,pi), r~Bin(v,pi) independent; c=0 counted as miss; no data-space truncation except u<=umax",
        "umax": umax,
        "routeA": covA, "routeB": covB,
        "abs_diff_routes": {k: abs(covA[k] - covB[k]) for k in covA},
        "endpoint_mismatches_between_routes": endpoint_mismatch,
        "max_relative_pmf_difference_between_routes": max_rel_pmf_diff,
        "P_c_eq_0_counted_as_miss": float(p_c0),
        "first_order": {
            "plugin_mean_posterior_variance_W": W["plugin"],
            "plugin_mean_squared_error_V": V["plugin"],
            "plugin_ratio_W_over_V": W["plugin"] / V["plugin"],
            "plugin_prediction_2Phi_z_sqrt_W_over_V_minus_1": float(pred_plug),
            "cut_W": W["cut"], "cut_V": V["cut"],
            "cut_W_over_V": W["cut"] / V["cut"] if V["cut"] > 0 else float("nan"),
            "cut_P_alpha_le_2_variance_infinite": float(cut_var_infinite_prob),
            "formula": "2*Phi(1.96*sqrt(W/V))-1 with W=E[Var_post(u|c,r)], V=Var(E_post[u|c,r]-u)",
        },
    }
    return res


def da_bayes_row(a, b, s, rho, v, cmax, umax, n_quad=400):
    """Exact D-A prior-predictive (Bayesian) coverage, docs/02 Prop 6."""
    t0 = time.time()
    u = np.arange(umax + 1, dtype=float)
    log_fact_v = gammaln(v + 1.0)
    theta_nodes = {}
    for r in range(v + 1):
        alpha, beta = a + r, b + v - r
        x, wq = roots_jacobi(n_quad, beta - 1.0, alpha - 1.0)
        pts = (x + 1.0) / 2.0
        theta_nodes[r] = (pts, wq / wq.sum())
    cov = {"joint": 0.0, "cut": 0.0, "plugin": 0.0}
    total_mass = 0.0
    state_count = 0
    for c in range(cmax + 1):
        if s + c <= 0:
            continue
        for r in range(v + 1):
            # P(c, r, u) from Theorem 1 / prior_predictive_table (closed form)
            logP = (log_fact_v - gammaln(r + 1.0) - gammaln(v - r + 1.0)
                    + gammaln(s + c + u) - gammaln(c + 1.0) - gammaln(u + 1.0)
                    - gammaln(s) + s * math.log(rho)
                    - (s + c + u) * math.log1p(rho)
                    + betaln(a + r + c, b + v - r + u) - betaln(a, b))
            if logP.max() < -740.0:
                continue
            Pcr = np.exp(logP)
            mass = float(Pcr.sum())
            if mass < 1e-300:
                continue
            total_mass += mass
            state_count += 1
            alpha, beta = a + r, b + v - r
            # joint posterior closed form
            lj = (gammaln(s + c + u) - gammaln(u + 1.0)
                  - u * math.log1p(rho)
                  + betaln(a + r + c, b + v - r + u))
            pj = np.exp(lj - lj.max())
            lo, hi = interval_from_pmf(pj)
            cov["joint"] += float(Pcr[lo:hi + 1].sum())
            # plugin posterior NB(size=s+c, p=(rho+pihat)/(1+rho))
            pihat = (a + r) / (a + b + v)
            p_plug = (rho + pihat) / (1.0 + rho)
            lp = nb_pmf_log_routeA(s + c, u, p_plug)
            pp = np.exp(lp - lp.max())
            lo, hi = interval_from_pmf(pp)
            cov["plugin"] += float(Pcr[lo:hi + 1].sum())
            # cut posterior: integrate NB over Beta(alpha,beta) via Gauss-Jacobi
            pts, wq = theta_nodes[r]
            p_nodes = (rho + pts) / (1.0 + rho)
            lmat = (gammaln(s + c + u)[:, None] - gammaln(s + c)
                    - gammaln(u + 1.0)[:, None]
                    + (s + c) * np.log(p_nodes)[None, :]
                    + u[:, None] * np.log1p(-p_nodes)[None, :])
            pc = np.exp(lmat) @ wq
            lo, hi = interval_from_pmf(pc)
            cov["cut"] += float(Pcr[lo:hi + 1].sum())
    return {
        "dgp": "D-A independent validation",
        "prior": {"a": a, "b": b, "s": s, "rho": rho},
        "v": v, "cmax": cmax, "umax": umax, "n_quad": n_quad,
        "estimand": "u = N - c (realised unseen total)",
        "conditioning": "proper prior prior-predictive P(c,r,u); table truncated at cmax, umax; coverage = sum P(c,r,u in interval)",
        "coverage": cov,
        "table_mass": total_mass,
        "states_used": state_count,
        "wall_seconds": time.time() - t0,
    }


def main():
    stored_freq = json.load(open(os.path.join(BASE, "verification", "exact_calibration_results.json")))
    stored_bayes = stored_freq["bayes_coverage"]
    stored_freq_rows = stored_freq["frequentist_coverage"]
    res = {
        "experiment_id": "T0-01_D-A_exact_coverage",
        "source_stored_file": "verification/exact_calibration_results.json",
        "random_numbers_used": False,
        "level": LEVEL,
        "frequentist_rows": [],
        "bayes_rows": [],
    }
    freq_configs = [(60, 0.3, 10), (60, 0.3, 40), (60, 0.6, 10), (60, 0.6, 40), (200, 0.3, 40)]
    for (N, pi, v), st in zip(freq_configs, stored_freq_rows):
        row = da_frequentist_row(N, pi, v)
        row["stored"] = {"cut": st["cut"], "plugin": st["plugin"]}
        row["abs_diff_vs_stored"] = {
            "cut": abs(row["routeA"]["cut"] - st["cut"]),
            "plugin": abs(row["routeA"]["plugin"] - st["plugin"]),
        }
        row["P_c_eq_0_stored"] = st["P_c_eq_0"]
        res["frequentist_rows"].append(row)
        print("freq", N, pi, v, row["abs_diff_vs_stored"], flush=True)

    bayes_specs = [(2, 3, 2.0, 0.05, 10, 300), (2, 3, 2.0, 0.05, 40, 300),
                   (2, 3, 0.5, 0.01, 10, 900)]
    for (a, b, s, rho, v, cmax), st in zip(bayes_specs, stored_bayes):
        row = da_bayes_row(a, b, s, rho, v, cmax, cmax)
        st_map = {"joint": st["joint"], "cut": st["cut"], "plugin": st["plugin"]}
        row["stored"] = st_map
        row["abs_diff_vs_stored"] = {k: abs(row["coverage"][k] - st_map[k]) for k in st_map}
        row["stored_table_mass"] = st["table_mass"]
        row["abs_diff_table_mass"] = abs(row["table_mass"] - st["table_mass"])
        res["bayes_rows"].append(row)
        print("bayes", a, b, s, rho, v, cmax, row["abs_diff_vs_stored"],
              "massdiff", row["abs_diff_table_mass"], "sec", round(row["wall_seconds"], 2), flush=True)

    tol = 1e-8
    ok_f = all(max(r["abs_diff_vs_stored"].values()) <= tol for r in res["frequentist_rows"])
    ok_b = all(max(r["abs_diff_vs_stored"].values()) <= tol for r in res["bayes_rows"])
    res["tolerance"] = tol
    res["all_pass"] = bool(ok_f and ok_b)
    path = os.path.join(OUT, "t0_coverage_da.json")
    with open(path, "w") as fh:
        json.dump(res, fh, indent=2)
    print("ALL_PASS", res["all_pass"], "freq", ok_f, "bayes", ok_b)
    if not res["all_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

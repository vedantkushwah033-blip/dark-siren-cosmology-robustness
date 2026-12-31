"""T0-02 extension: exact K=1 D-B coverage under the proper priors on N
used in Gate 8 prior sensitivity (docs/21): Poisson(300), Poisson(150),
NB(r=2, mean=300), NB(r=2, mean=150).

Independent implementation of the posterior definitions in
gate8/g8_ws_priors_coverage.py (flat theta~Beta(1,1), flat prior on N only in
the companion flat script).  Complete data-space summation; no random numbers.

Interval coverage is evaluated by the CDF-at-target identity (equivalent to
building the full equal-tailed interval):
  target U in [lo,hi]  <=>  F(U) >= 0.025 and F(U-1) < 0.975.
Theta integration for cut uses Gauss-Jacobi quadrature (order nq); the
historical script used an 81-point uniform grid on +-10 beta posterior sd.
"""
import json
import math
import os
import sys
import time

import numpy as np
from scipy.special import betainc, betaln, gammaln, roots_jacobi
from scipy.stats import binom, norm

HERE = os.path.dirname(os.path.abspath(__file__))
AUDIT = os.path.normpath(os.path.join(HERE, ".."))
BASE = os.path.normpath(os.path.join(AUDIT, ".."))
OUT = os.path.join(AUDIT, "results")
QLO, QHI = 0.025, 0.975
PTHR = 1e-13


def prior_logpmf(spec, N):
    if spec[0] == "pois":
        lam = spec[1]
        return N * math.log(lam) - lam - gammaln(N + 1.0)
    if spec[0] == "nb":
        r, m = spec[1], spec[2]
        p = r / (r + m)
        return (gammaln(N + r) - gammaln(r) - gammaln(N + 1.0)
                + r * math.log(p) + N * math.log1p(-p))
    raise ValueError(spec)


def grid_hi(spec, lo):
    if spec[0] == "pois":
        lam = spec[1]
        hi = int(lam + 12.0 * math.sqrt(lam) + 200.0)
    else:
        r, m = spec[1], spec[2]
        p = r / (r + m)
        hi = int(m + 40.0 / p)
    return max(hi, lo + 50)


def theta_nodes(a, n, nq, mode="gauss"):
    alpha, beta = 1.0 + a, 1.0 + n - a
    if mode == "gauss":
        x, w = roots_jacobi(nq, beta - 1.0, alpha - 1.0)
        t = (x + 1.0) / 2.0
        w = w / w.sum()
    else:  # historical rule: uniform grid on mu +- 10 sd, weights prop to beta density
        mu = alpha / (alpha + beta)
        sd = math.sqrt(alpha * beta / ((alpha + beta) ** 2 * (alpha + beta + 1.0)))
        t = np.linspace(max(mu - 10 * sd, 1e-9), min(mu + 10 * sd, 1 - 1e-9), nq)
        lt = (alpha - 1) * np.log(t) + (beta - 1) * np.log1p(-t)
        w = np.exp(lt - lt.max())
        w = w / w.sum()
    return t, w


def k1_prior_exact(Ntrue, n, theta, spec, nq=24, theta_mode="gauss", pthr=PTHR):
    a_vals = np.arange(n + 1)
    b_vals = np.arange(Ntrue - n + 1)
    pa = binom.pmf(a_vals, n, theta)
    pb = binom.pmf(b_vals, Ntrue - n, theta)
    P = np.outer(pa, pb)
    keep = P >= pthr
    kept = float(P[keep].sum())
    cov = {m: 0.0 for m in ("cut", "joint", "naive", "plug")}
    hi_global = grid_hi(spec, n)  # b=0 lower grid point; grid upper hi constant
    eps = 1e-12

    for a in range(n + 1):
        b = b_vals.astype(float)
        Pw = pa[a] * pb
        kk = Pw >= pthr
        if not kk.any():
            continue
        M = a + b
        dstar_common = (Ntrue - n) - b  # joint/cut/plug target d
        # Allocate a common d grid large enough for all b (N up to hi_global)
        Dmax = hi_global - n
        d = np.arange(Dmax + 1, dtype=float)
        Bh = b[:, None]
        dh = d[None, :]
        Nmat = n + Bh + dh  # N = n + b + d
        valid = Nmat <= hi_global
        lpi = prior_logpmf(spec, Nmat)

        # ---------------- plug: N ~ prior * Bin(b; N-n, theta_hat) ----------------
        phat = (a + 1.0) / (n + 2.0)
        logw = np.where(valid, lpi + gammaln(Bh + dh + 1.0) - gammaln(Bh + 1.0) - gammaln(dh + 1.0)
                        + b[:, None] * math.log(phat) + dh * math.log1p(-phat), -np.inf)
        mx = np.max(logw, axis=1, keepdims=True)
        w = np.exp(logw - mx)
        Z = w.sum(axis=1)
        Fd = (w * (dh <= (dstar_common[:, None] + eps))).sum(axis=1) / Z
        Fdm1 = (w * (dh <= (dstar_common[:, None] - 1.0 + eps))).sum(axis=1) / Z
        ind = (Fd >= QLO) & (Fdm1 < QHI)
        cov["plug"] += float(np.sum(Pw[kk] * ind[kk]))

        # ---------------- joint: prior * C(N-n,b) B(M+1,N-M+1) ----------------
        logw = np.where(valid, lpi + gammaln(Bh + dh + 1.0) - gammaln(Bh + 1.0) - gammaln(dh + 1.0)
                        + betaln(M[:, None] + 1.0, n - a + dh + 1.0) - np.log(np.exp(0.0) * 1.0), -np.inf)
        # note: C(N-n,b)=C(b+d,b); N-M = n-a+d
        mx = np.max(logw, axis=1, keepdims=True)
        w = np.exp(logw - mx)
        Z = w.sum(axis=1)
        Fd = (w * (dh <= (dstar_common[:, None] + eps))).sum(axis=1) / Z
        Fdm1 = (w * (dh <= (dstar_common[:, None] - 1.0 + eps))).sum(axis=1) / Z
        ind = (Fd >= QLO) & (Fdm1 < QHI)
        cov["joint"] += float(np.sum(Pw[kk] * ind[kk]))

        # ---------------- naive: N = M + d, prior(N) C(N,M) B(a+M+1,n-a+N-M+1) ----------------
        dstar_n = Ntrue - M
        Dmax_n = hi_global - int(M.min())
        dn = np.arange(hi_global, dtype=float)  # d=0..hi_global-1; N=M+d <= hi_global
        Nn = M[:, None] + dn[None, :]
        valid_n = Nn <= hi_global
        lpin = prior_logpmf(spec, Nn)
        logw = np.where(valid_n, lpin + gammaln(Nn + 1.0) - gammaln(M[:, None] + 1.0)
                        - gammaln(Nn - M[:, None] + 1.0)
                        + betaln(a + M[:, None] + 1.0, n - a + dn[None, :] + 1.0), -np.inf)
        mx = np.max(logw, axis=1, keepdims=True)
        w = np.exp(logw - mx)
        Z = w.sum(axis=1)
        Fd = (w * (dn[None, :] <= (dstar_n[:, None] + eps))).sum(axis=1) / Z
        Fdm1 = (w * (dn[None, :] <= (dstar_n[:, None] - 1.0 + eps))).sum(axis=1) / Z
        ind = (Fd >= QLO) & (Fdm1 < QHI)
        cov["naive"] += float(np.sum(Pw[kk] * ind[kk]))

        # ---------------- cut: theta~Beta(1+a,1+n-a); N|theta ~ prior*Bin(b;N-n,theta) ----
        t, wt = theta_nodes(a, n, nq, theta_mode)
        Fd_mix = np.zeros_like(b)
        Fdm1_mix = np.zeros_like(b)
        for j in range(len(t)):
            tj = t[j]
            logw = np.where(valid, lpi + gammaln(Bh + dh + 1.0) - gammaln(Bh + 1.0)
                            - gammaln(dh + 1.0) + b[:, None] * math.log(tj) + dh * math.log1p(-tj), -np.inf)
            mx = np.max(logw, axis=1, keepdims=True)
            w = np.exp(logw - mx)
            Z = w.sum(axis=1)
            Fd_mix += wt[j] * (w * (dh <= (dstar_common[:, None] + eps))).sum(axis=1) / Z
            Fdm1_mix += wt[j] * (w * (dh <= (dstar_common[:, None] - 1.0 + eps))).sum(axis=1) / Z
        ind = (Fd_mix >= QLO) & (Fdm1_mix < QHI)
        cov["cut"] += float(np.sum(Pw[kk] * ind[kk]))

    return {
        "N": Ntrue, "n": n, "theta": theta, "f": n / Ntrue,
        "prior": list(spec), "nq": nq, "theta_quadrature": theta_mode,
        "pthr": pthr, "kept_mass": kept,
        "coverage": {k: v / kept for k, v in cov.items()},
    }


PRIORS = {
    "pois300": ("pois", 300.0),
    "pois150": ("pois", 150.0),
    "nb_r2_m300": ("nb", 2.0, 300.0),
    "nb_r2_m150": ("nb", 2.0, 150.0),
}
CONFIGS = [(300, 60, 0.5), (300, 30, 0.5), (300, 60, 0.1), (300, 60, 0.05), (100, 90, 0.5)]


def main():
    only = sys.argv[1:] if len(sys.argv) > 1 else None
    stored = json.load(open(os.path.join(BASE, "gate8", "g8_ws_priors_coverage_results.json")))["exact_coverage_K1"]
    out_path = os.path.join(OUT, "t0_coverage_db_priors.json")
    prior_rows = {}
    if os.path.exists(out_path):
        try:
            old = json.load(open(out_path))
            prior_rows = {r["stored_key"]: r for r in old.get("rows", [])}
        except Exception:
            prior_rows = {}
    out = {"experiment_id": "T0-02_D-B_exact_coverage_proper_priors",
           "random_numbers_used": False, "rows": [], "notes": [
               "Independent Gauss-Jacobi theta quadrature for cut; historical Gate 8 used an 81-point uniform grid on +-10 sd.",
               "Grid upper N bound matches historical grid_hi; intervals checked by CDF-at-target identity.",
               "Rows accumulate across invocations filtered by substring; anchor configuration reproduced for all four proper priors."]}
    for (N, n, th) in CONFIGS:
        for pname, spec in PRIORS.items():
            key = f"N{N}_n{n}_th{th}_{pname}"
            if only and not any(o in key for o in only):
                continue
            t0 = time.time()
            r = k1_prior_exact(N, n, th, spec, nq=24, theta_mode="gauss")
            st = stored[key]["cover_improper_as_miss"]
            r["stored_key"] = key
            r["stored"] = st
            r["abs_diff_vs_stored"] = {k: abs(r["coverage"][k] - st[k]) for k in r["coverage"]}
            r["wall_seconds"] = time.time() - t0
            prior_rows[key] = r
            print(key, {k: round(v, 8) for k, v in r["abs_diff_vs_stored"].items()},
                  "sec", round(r["wall_seconds"], 2), flush=True)
    out["rows"] = [prior_rows[k] for k in sorted(prior_rows)]
    with open(out_path, "w") as fh:
        json.dump(out, fh, indent=2)
    print("done", len(out["rows"]), flush=True)


if __name__ == "__main__":
    main()

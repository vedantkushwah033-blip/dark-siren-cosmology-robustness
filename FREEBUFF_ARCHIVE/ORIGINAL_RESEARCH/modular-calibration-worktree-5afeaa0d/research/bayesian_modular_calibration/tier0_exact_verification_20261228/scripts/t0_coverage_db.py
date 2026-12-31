"""T0-02 / T0-03: exact D-B same-frame SRSWOR coverage (deterministic).

DGP D-B (Gate 8 K=1; docs/17-21):
  N fixed; SRSWOR S of size n independent of retention R_i ~ Bern(theta);
  a = |S intersect C|, b = |C \\ S|, M = a+b; target U = N-M (realised).
  Flat prior pi(N) = 1 on N >= n+b; theta ~ Beta(1,1).
Procedures:
  cut   : theta ~ Beta(1+a,1+n-a); d=U-(n-a) ~ BNB(b+1; 1+a, 1+n-a)
  joint : p(N|a,b) proportional to C(N-n,b) B(M+1,N-M+1)
  naive : p(N|a,b) proportional to C(N,M) B(a+M+1,n-a+N-M+1)
  plug  : theta_hat=(a+1)/(n+2); d ~ NB(b+1, theta_hat)
Equal-tailed 95% integer intervals.  For flat-prior joint/naive, a=0 is
improper: it is reported both as a miss (primary table) and as a cover (bound).
Exact data-space summation; no random numbers, no Monte Carlo.

This script also contains the independent K=2 exact-coverage implementation
(Gauss-Jacobi theta quadrature) and the matched first-order comparisons for
T0-03.  It does not import gate8 code.
"""
import json
import math
import os
import time

import numpy as np
from scipy.special import betainc, betaln, gammaln, roots_jacobi
from scipy.stats import binom, norm

HERE = os.path.dirname(os.path.abspath(__file__))
AUDIT = os.path.normpath(os.path.join(HERE, ".."))
BASE = os.path.normpath(os.path.join(AUDIT, ".."))
OUT = os.path.join(AUDIT, "results")
os.makedirs(OUT, exist_ok=True)
LEVEL = 0.95
QLO = (1 - LEVEL) / 2
QHI = 1 - QLO
Z = norm.ppf(QHI)
PTHR = 1e-13


def cov_from_cdf(Fd, Fdm1):
    """Coverage indicator for equal-tailed interval and integer target."""
    return (Fd >= QLO) & (Fdm1 < QHI)


def _logZ_gauss(r, alpha, beta0):
    """Closed form of sum_{d>=0} C(r+d,r) B(alpha,beta0+d) (Gauss 2F1).
    Valid for alpha-r-1 > 0.  Vectorised over r,alpha,beta0 arrays."""
    # Z = B(alpha - r - 1, beta0) = Gamma(alpha-r-1) Gamma(beta0) / Gamma(alpha+beta0-r-1)
    return (gammaln(alpha - r - 1.0) + gammaln(beta0)
            - gammaln(alpha + beta0 - r - 1.0))


def k1_flat_exact(Ntrue, n, theta, pthr=PTHR):
    """Exact K=1 flat-prior coverage of all four procedures (complete data space)."""
    a_vals = np.arange(n + 1)
    b_vals = np.arange(Ntrue - n + 1)
    pa = binom.pmf(a_vals, n, theta)
    pb = binom.pmf(b_vals, Ntrue - n, theta)
    P = np.outer(pa, pb)
    keep = P >= pthr
    kept = float(P[keep].sum())
    cov = {m: 0.0 for m in ("cut", "joint", "naive", "plug")}
    covU = {m: 0.0 for m in ("cut", "joint", "naive", "plug")}
    cov_cond = {m: 0.0 for m in ("cut", "joint", "naive", "plug")}
    a_lt3 = float(pa[:3].sum())
    keep_cond = P[(a_vals[:, None] >= 3) & keep].sum()

    # plug-in (exact NB via incomplete beta)
    for a in range(n + 1):
        b = b_vals.astype(float)
        Pw = pa[a] * pb
        kk = Pw >= pthr
        if not kk.any():
            continue
        dstar = (Ntrue - n) - b
        size = b + 1.0
        phat = (a + 1.0) / (n + 2.0)
        Fd = betainc(size, dstar + 1.0, phat)
        Fdm1 = np.zeros_like(Fd)
        m = dstar > 0
        Fdm1[m] = betainc(size[m], dstar[m], phat)
        ind = cov_from_cdf(Fd, Fdm1)
        val = float(np.sum(Pw[kk] * ind[kk]))
        cov["plug"] += val
        covU["plug"] += val
        if a >= 3:
            cov_cond["plug"] += val

    for a in range(n + 1):
        b = b_vals.astype(float)
        Pw = pa[a] * pb
        kk = Pw >= pthr
        # ---------- cut: BNB(b+1; 1+a, 1+n-a), exact normalisation = 1 ----------
        alpha = 1.0 + a
        beta = 1.0 + n - a
        dmax_cut = Ntrue - n
        d = np.arange(dmax_cut + 1, dtype=float)
        Bh = b[:, None]
        dh = d[None, :]
        logp = (gammaln(Bh + dh + 1.0) - gammaln(Bh + 1.0) - gammaln(dh + 1.0)
                + betaln(alpha + Bh + 1.0, beta + dh) - betaln(alpha, beta))
        pmf = np.exp(logp)
        dstar = (Ntrue - n) - b
        Fd = (pmf * (dh <= dstar[:, None])).sum(axis=1)
        Fdm1 = (pmf * (dh <= (dstar[:, None] - 1.0))).sum(axis=1)
        ind = cov_from_cdf(Fd, Fdm1)
        val = float(np.sum(Pw[kk] * ind[kk]))
        cov["cut"] += val
        covU["cut"] += val
        if a >= 3:
            cov_cond["cut"] += val

        # ---------- joint and naive (flat): W-family with exact Gauss Z ----------
        for method in ("joint", "naive"):
            if a == 0:
                # improper under flat prior: miss table adds nothing; cover bound adds mass
                covU[method] += float(np.sum(Pw[kk] * 1.0))
                continue
            if method == "joint":
                r = b.copy()
                alpha_m = a + b + 1.0
                dstar = (Ntrue - n) - b
                dmax = Ntrue - n
            else:
                r = (a + b).astype(float)
                alpha_m = 2.0 * a + b + 1.0
                dstar = Ntrue - a - b
                dmax = Ntrue - a
            beta0 = n - a + 1.0
            d = np.arange(int(dmax) + 1, dtype=float)
            rh = r[:, None]
            dh = d[None, :]
            alpha_h = alpha_m[:, None]
            lZ = _logZ_gauss(r, alpha_m, beta0)
            logw = (gammaln(rh + dh + 1.0) - gammaln(rh + 1.0) - gammaln(dh + 1.0)
                    + betaln(alpha_h, beta0 + dh) - lZ[:, None])
            w = np.exp(logw)
            Fd = (w * (dh <= dstar[:, None])).sum(axis=1)
            Fdm1 = (w * (dh <= (dstar[:, None] - 1.0))).sum(axis=1)
            ind = cov_from_cdf(Fd, Fdm1)
            val = float(np.sum(Pw[kk] * ind[kk]))
            cov[method] += val
            covU[method] += val
            if a >= 3:
                cov_cond[method] += val

    out = {
        "N": Ntrue, "n": n, "theta": theta, "f": n / Ntrue,
        "prior": "flat on N; theta~Beta(1,1)",
        "pthr": pthr, "kept_mass": kept, "a_lt3_mass": a_lt3,
        "kept_mass_a_ge_3": float(keep_cond),
        "coverage_improper_as_miss": {k: v / kept for k, v in cov.items()},
        "coverage_improper_as_cover": {k: v / kept for k, v in covU.items()},
        "conditional_a_ge_3": {k: v / float(keep_cond) for k, v in cov_cond.items()},
    }
    return out


# ---------------------------------------------------------------------------
# Independent K=2 exact-coverage implementation (Gauss-Jacobi theta quadrature)
# ---------------------------------------------------------------------------
def _theta_gauss_jacobi(a, n, nq):
    """Beta(1+a, 1+n-a) quadrature nodes/weights (Gauss-Jacobi)."""
    alpha, beta = 1.0 + a, 1.0 + n - a
    x, w = roots_jacobi(nq, beta - 1.0, alpha - 1.0)
    pts = (x + 1.0) / 2.0
    return pts, w / w.sum()


def k2_exact_coverage(Nt, N1, n, th, nq=24, pmin=1e-12, return_details=False):
    """K=2, Nt known, N1 unknown (flat prior on N1=0..Nt), theta_k uniform.

    Target: stratum-2 realised unseen total U2 = N2 - M2.  Procedures:
    coherent, cutB (D in module 2), cutC (D omitted), cutA (catalogue unused).
    Theta integrals use Gauss-Jacobi quadrature of order nq per stratum.
    """
    t0 = time.time()
    N2 = Nt - N1
    cov = {k: 0.0 for k in ("coherent", "cutB", "cutC", "cutA")}
    mass = 0.0
    nstates = 0
    cand = np.arange(0, Nt + 1)
    n1c = cand
    n2c = Nt - cand
    logC = lambda nn, kk: (gammaln(nn + 1.0) - gammaln(kk + 1.0) - gammaln(nn - kk + 1.0))
    lC = lambda nn, kk: (gammaln(nn + 1.0) - gammaln(kk + 1.0) - gammaln(nn - kk + 1.0))
    lch = math.log(math.comb(Nt, n))
    for n1 in range(max(0, n - N2), min(n, N1) + 1):
        n2 = n - n1
        pd = math.exp(lC(N1, n1) + lC(N2, n2) - lch)
        for a1 in range(n1 + 1):
            for a2 in range(n2 + 1):
                pv = math.exp(lC(n1, a1) + a1 * math.log(th[0]) + (n1 - a1) * math.log1p(-th[0])
                              + lC(n2, a2) + a2 * math.log(th[1]) + (n2 - a2) * math.log1p(-th[1]))
                for b1 in range(N1 - n1 + 1):
                    pb1 = math.exp(lC(N1 - n1, b1) + b1 * math.log(th[0])
                                   + (N1 - n1 - b1) * math.log1p(-th[0]))
                    for b2 in range(N2 - n2 + 1):
                        P = pd * pv * pb1 * math.exp(lC(N2 - n2, b2) + b2 * math.log(th[1])
                                                      + (N2 - n2 - b2) * math.log1p(-th[1]))
                        if P < pmin:
                            continue
                        nstates += 1
                        p_state = P
                        mass += p_state
                        M1, M2 = a1 + b1, a2 + b2
                        U2_true = N2 - M2
                        feas = ((n1c >= n1) & (n2c >= n2)
                                & (n1c - n1 >= b1) & (n2c - n2 >= b2))
                        ldes = lC(n1c, n1) + lC(n2c, n2)
                        with np.errstate(all="ignore"):
                            lc = (ldes + lC(n1c - n1, b1) + betaln(M1 + 1.0, n1c - M1 + 1.0)
                                  + lC(n2c - n2, b2) + betaln(M2 + 1.0, n2c - M2 + 1.0))
                            lc = np.where(feas, lc, -np.inf)
                        wc = np.exp(lc - lc.max())
                        wc = wc / wc.sum()
                        # cutB/C: average per-theta normalised posteriors
                        t1, w1 = _theta_gauss_jacobi(a1, n1, nq)
                        t2, w2 = _theta_gauss_jacobi(a2, n2, nq)
                        T1, T2 = np.meshgrid(t1, t2, indexing="ij")
                        W = np.outer(w1, w2).ravel()
                        T1 = T1.ravel()
                        T2 = T2.ravel()
                        # shape (nq^2, n_candidates)
                        lb = (b1 * np.log(T1)[:, None] + (n1c - n1 - b1)[None, :] * np.log1p(-T1)[:, None]
                              + lC(n1c - n1, b1)[None, :]
                              + b2 * np.log(T2)[:, None] + (n2c - n2 - b2)[None, :] * np.log1p(-T2)[:, None]
                              + lC(n2c - n2, b2)[None, :])
                        lbB = lb + ldes[None, :]
                        for name, L in (("cutB", lbB), ("cutC", lb)):
                            L = np.where(feas[None, :], L, -np.inf)
                            L = L - L.max(axis=1, keepdims=True)
                            pw = np.exp(L)
                            pw /= pw.sum(axis=1, keepdims=True)
                            post = (W[:, None] * pw).sum(axis=0)
                            U = n2c - M2  # candidate U2
                            order = np.argsort(U, kind="stable")
                            c = np.cumsum(post[order])
                            Us = U[order]
                            lo = Us[np.searchsorted(c, 0.025 - 1e-12)]
                            hi = Us[min(np.searchsorted(c, 0.975 - 1e-12), len(Us) - 1)]
                            cov[name] += p_state * (lo <= U2_true <= hi)
                        # cutA: catalogue unused
                        la = np.where((n1c >= n1) & (n2c >= n2), ldes, -np.inf)
                        wa = np.exp(la - la.max())
                        wa /= wa.sum()
                        U = n2c - M2
                        order = np.argsort(U, kind="stable")
                        c = np.cumsum(wa[order])
                        Us = U[order]
                        lo = Us[np.searchsorted(c, 0.025 - 1e-12)]
                        hi = Us[min(np.searchsorted(c, 0.975 - 1e-12), len(Us) - 1)]
                        cov["cutA"] += p_state * (lo <= U2_true <= hi)
                        # coherent
                        post = wc
                        U = n2c - M2
                        order = np.argsort(U, kind="stable")
                        c = np.cumsum(post[order])
                        Us = U[order]
                        lo = Us[np.searchsorted(c, 0.025 - 1e-12)]
                        hi = Us[min(np.searchsorted(c, 0.975 - 1e-12), len(Us) - 1)]
                        cov["coherent"] += p_state * (lo <= U2_true <= hi)
    res = {"Nt": Nt, "N1": N1, "n": n, "theta": list(th), "nq": nq,
           "kept_mass": mass, "states": nstates,
           "coverage": {k: v / mass for k, v in cov.items()},
           "wall_seconds": time.time() - t0}
    return res


def main():
    res = {
        "experiment_id": "T0-02_D-B_exact_coverage",
        "source_stored_files": ["gate8/g8_ws_priors_coverage_results.json",
                                "gate8/g8_boundary_and_identifiability_results.json",
                                "gate8/g8_ws_generalK_exact_results.json"],
        "random_numbers_used": False,
        "level": LEVEL,
        "k1_flat_rows": [],
        "k2_rows": [],
    }
    stored_k1 = json.load(open(os.path.join(BASE, "gate8", "g8_ws_priors_coverage_results.json")))["exact_coverage_K1"]
    configs = [(300, 60, 0.5), (300, 30, 0.5), (300, 60, 0.1), (300, 60, 0.05), (100, 90, 0.5)]
    for (N, n, th) in configs:
        r = k1_flat_exact(N, n, th)
        key = f"N{N}_n{n}_th{th}_flat"
        st = stored_k1[key]
        r["stored_key"] = key
        r["stored_improper_as_miss"] = st["cover_improper_as_miss"]
        r["stored_improper_as_cover"] = st["cover_improper_as_cover"]
        r["stored_kept_mass"] = st["kept_mass"]
        r["abs_diff_vs_stored_miss"] = {
            k: abs(r["coverage_improper_as_miss"][k] - st["cover_improper_as_miss"][k])
            for k in r["coverage_improper_as_miss"]}
        r["abs_diff_vs_stored_cover"] = {
            k: abs(r["coverage_improper_as_cover"][k] - st["cover_improper_as_cover"][k])
            for k in r["coverage_improper_as_cover"]}
        r["first_order_plugin_formula"] = float(2 * norm.cdf(1.96 * math.sqrt(n / N)) - 1)
        r["first_order_plugin_diff"] = (r["coverage_improper_as_miss"]["plug"]
                                        - r["first_order_plugin_formula"])
        res["k1_flat_rows"].append(r)
        print("K1 flat", N, n, th, r["abs_diff_vs_stored_miss"],
              "max", max(r["abs_diff_vs_stored_miss"].values()), flush=True)

    # Boundary-table configurations from docs/18 / g8_boundary_and_identifiability.py
    # (stored values rounded to 4 decimals; theta=.1 row is conditional on a>=3).
    boundary_stored = json.load(open(os.path.join(BASE, "gate8", "g8_boundary_and_identifiability_results.json")))["boundary_exact_coverage"]
    res["boundary_rows"] = []
    for item in boundary_stored:
        N, n, th = item["N"], item["n"], item["theta"]
        r = k1_flat_exact(N, n, th)
        st = {m: item[m]["coverage"] for m in ("cut", "joint", "naive", "plugin")}
        r["stored_rounded"] = st
        r["stored_excluded_mass"] = {m: item[m]["excluded_mass"] for m in ("cut", "joint", "naive", "plugin")}
        if item["cut"]["excluded_mass"] > 0:
            # docs/18 boundary table excludes a<3 for cut/joint/naive; plug-in is marginal
            got = {m: (r["conditional_a_ge_3"]["cut" if m == "cut" else m] if m != "plugin"
                       else r["coverage_improper_as_miss"]["plug"]) for m in st}
            r["comparison_mode"] = "conditional_a_ge_3_for_cut_joint_naive_plugin_marginal"
        else:
            got = {m: r["coverage_improper_as_miss"][m if m != "plugin" else "plug"] for m in st}
            r["comparison_mode"] = "marginal_complete_data_space"
        r["compared_values"] = got
        r["abs_diff_vs_stored_rounded"] = {m: abs(got[m] - st[m]) for m in st}
        res["boundary_rows"].append(r)
        print("boundary", N, n, th, r["abs_diff_vs_stored_rounded"], flush=True)

    # K2 rows: stored values from g8_ws_generalK_exact_results.json
    stored_k2 = json.load(open(os.path.join(BASE, "gate8", "g8_ws_generalK_exact_results.json")))["cover_K2"]
    k2_specs = [((18, 10, 8, (0.6, 0.3)), "Nt18_N110_n8_th(0.6, 0.3)"),
                ((18, 10, 12, (0.6, 0.3)), "Nt18_N110_n12_th(0.6, 0.3)"),
                ((18, 10, 8, (0.5, 0.5)), "Nt18_N110_n8_th(0.5, 0.5)")]
    for (args, key) in k2_specs:
        r = k2_exact_coverage(*args, nq=20)
        r["stored_key"] = key
        r["stored"] = stored_k2[key]
        r["abs_diff_vs_stored"] = {m: abs(r["coverage"][m] - stored_k2[key]["coverage"][m])
                                   for m in r["coverage"]}
        res["k2_rows"].append(r)
        print("K2", key, r["abs_diff_vs_stored"], "sec", round(r["wall_seconds"], 2), flush=True)

    # Pass/fail: K1 flat tolerance 2e-6 (stored truncation/rounding); boundary rounded 1e-4;
    # K2 stored uses 81-point theta quadrature; tolerance 2e-3 initially, refined in accuracy report.
    max_k1 = max(max(r["abs_diff_vs_stored_miss"].values()) for r in res["k1_flat_rows"])
    max_b = max(max(r["abs_diff_vs_stored_rounded"].values()) for r in res["boundary_rows"])
    max_k2 = max(max(r["abs_diff_vs_stored"].values()) for r in res["k2_rows"])
    res["max_abs_diff"] = {"k1_flat_vs_stored": max_k1,
                           "boundary_rounded_vs_stored": max_b,
                           "k2_vs_stored": max_k2}
    res["tolerances"] = {"k1_flat_vs_stored": 2e-6,
                         "boundary_rounded_vs_stored": 1e-4,
                         "k2_vs_stored": 2e-3}
    res["all_pass"] = bool(max_k1 <= 2e-6 and max_b <= 1e-4 and max_k2 <= 2e-3)
    path = os.path.join(OUT, "t0_coverage_db.json")
    with open(path, "w") as fh:
        json.dump(res, fh, indent=2)
    print("MAXDIFF", res["max_abs_diff"], "ALL_PASS", res["all_pass"], flush=True)
    if not res["all_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

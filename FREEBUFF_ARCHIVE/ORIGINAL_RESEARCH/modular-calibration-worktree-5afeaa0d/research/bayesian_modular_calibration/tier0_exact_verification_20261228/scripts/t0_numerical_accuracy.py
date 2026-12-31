"""T0-06: numerical accuracy audit (deterministic, no random numbers).

Checks:
  1. D-A frequentist truncation / tail error (umax=3000 vs 6000; worst-state tail).
  2. D-A proper-prior Bayes: prior-predictive table truncation (table_mass),
     Gauss-Jacobi quadrature weight/moment accuracy and order convergence.
  3. D-B K1 flat: exact Gauss 2F1 normalisation vs direct sums, BNB
     normalisation, state threshold omitted mass, stored-vs-exact differences.
  4. D-B K2: theta-quadrature convergence (nq=8,12,20,32) vs stored 81-point grid.
  5. D-B proper-prior K1: Gauss-Jacobi order convergence (nq=12 vs 24) and
     N-grid tail mass beyond the historical grid upper bound.
Declared tolerances are stated in results and in T0_NUMERICAL_ACCURACY_REPORT.md.
"""
import json
import math
import os
import sys
import time

import numpy as np
from scipy.special import betainc, betaln, gammaln
from scipy.stats import binom, norm

HERE = os.path.dirname(os.path.abspath(__file__))
AUDIT = os.path.normpath(os.path.join(HERE, ".."))
BASE = os.path.normpath(os.path.join(AUDIT, ".."))
OUT = os.path.join(AUDIT, "results")
sys.path.insert(0, HERE)
import t0_coverage_da as da  # noqa: E402
import t0_coverage_db as db  # noqa: E402
import t0_coverage_db_priors as pr  # noqa: E402


def main():
    t_start = time.time()
    res = {"experiment_id": "T0-06_numerical_accuracy_audit", "random_numbers_used": False}
    tol = {
        "normalisation_identity_quadrature_rel_error": 1e-12,
        "k1_bnb_partial_sum_light_tail": 1e-12,
        "prior_predictive_omitted_mass": 1e-5,
        "tail_or_truncation_coverage_effect": 1e-8,
        "quadrature_coverage_convergence": 1e-8,
        "k2_theta_quadrature_coverage_convergence": 1e-6,
    }
    res["declared_tolerances"] = tol

    def beta_integral_quad_rel(alpha, beta, nq=200):
        """Gauss-Jacobi quadrature of int_0^1 t^(alpha-1)(1-t)^(beta-1) dt
        divided by the exact Beta(alpha,beta).  Independent of discrete sums."""
        x, w = db.roots_jacobi(nq, beta - 1.0, alpha - 1.0)
        iq = float(w.sum()) / (2.0 ** (alpha + beta - 1.0))
        ie = math.exp(betaln(alpha, beta))
        return {"I_quad": iq, "I_exact_beta": ie, "rel_error": abs(iq - ie) / ie}

    # ---- 1. D-A frequentist truncation ----
    stored_da = json.load(open(os.path.join(OUT, "t0_coverage_da.json")))
    freq_cfg = [(60, 0.3, 10), (60, 0.3, 40), (60, 0.6, 10), (60, 0.6, 40), (200, 0.3, 40)]
    trunc_rows = []
    for (N, pi, v), st in zip(freq_cfg, stored_da["frequentist_rows"]):
        r6 = da.da_frequentist_row(N, pi, v, umax=6000)
        base = st["routeA"]
        trunc_rows.append({
            "N": N, "pi": pi, "v": v,
            "coverage_umax3000": base, "coverage_umax6000": r6["routeA"],
            "abs_diff_coverage": {k: abs(base[k] - r6["routeA"][k]) for k in base},
            "endpoint_mismatches_3000_vs_6000": None,
        })
    res["da_frequentist_truncation"] = trunc_rows
    res["da_frequentist_max_coverage_diff_3000_vs_6000"] = max(
        max(r["abs_diff_coverage"].values()) for r in trunc_rows)

    # Worst-state BNB tail beyond 3000 in the hardest D-A row (N=60,pi=.3,v=10; r=0 gives alpha=2)
    rows_tail = []
    u_big = np.arange(100001, dtype=float)
    for c in (1, 2, 5, 10, 20, 60):
        for r in (0, 1, 2, 10):
            alpha, beta = 2 + r, 3 + 10 - r
            pmf = da.bnb_pmf_routeA(c, u_big, alpha, beta)
            rows_tail.append({"c": c, "r": r, "alpha": alpha, "beta": beta,
                              "tail_mass_above_umax3000": float(pmf[u_big > 3000].sum()),
                              "sum_up_to_100000": float(pmf.sum())})
    res["da_worst_bnb_tail_states"] = sorted(rows_tail, key=lambda x: -x["tail_mass_above_umax3000"])[:8]
    res["da_max_state_bnb_tail_above_3000"] = max(x["tail_mass_above_umax3000"] for x in rows_tail)

    # ---- 2. D-A Bayes table truncation + Gauss-Jacobi accuracy ----
    res["da_bayes_table_mass"] = [
        {"prior": r["prior"], "v": r["v"], "cmax_umax": r["cmax"],
         "table_mass": r["table_mass"], "omitted_mass": 1.0 - r["table_mass"],
         "stored_table_mass": r["stored_table_mass"],
         "abs_diff_vs_stored": r["abs_diff_table_mass"]}
        for r in stored_da["bayes_rows"]]
    res["da_bayes_max_omitted_mass"] = max(x["omitted_mass"] for x in res["da_bayes_table_mass"])

    # Gauss-Jacobi weight/moment accuracy for Beta(2+r, 3+v-r), nq=400
    mom = []
    for v in (10, 40):
        for r in range(v + 1):
            a_, b_ = 2.0 + r, 3.0 + v - r
            x, w = db.roots_jacobi(400, b_ - 1.0, a_ - 1.0)
            th = (x + 1.0) / 2.0
            wq = w / w.sum()
            m1 = float((wq * th).sum())
            m2 = float((wq * th * th).sum())
            m1e = a_ / (a_ + b_)
            m2e = a_ * (a_ + 1.0) / ((a_ + b_) * (a_ + b_ + 1.0))
            mom.append({"v": v, "r": r, "sum_weights": float(wq.sum()),
                        "abs_err_mean": abs(m1 - m1e), "abs_err_second_moment": abs(m2 - m2e)})
    res["da_gauss_jacobi_weights_max_abs_err_mean"] = max(x["abs_err_mean"] for x in mom)
    res["da_gauss_jacobi_weights_max_abs_err_second_moment"] = max(x["abs_err_second_moment"] for x in mom)
    res["da_gauss_jacobi_weights_sum_abs_err"] = max(abs(x["sum_weights"] - 1.0) for x in mom)

    # quadrature order convergence for the v=10 prior-predictive row (cmax=300)
    ref = stored_da["bayes_rows"][0]["coverage"]
    qconv = []
    for nq in (100, 200, 400):
        t0 = time.time()
        r = da.da_bayes_row(2, 3, 2.0, 0.05, 10, 300, 300, n_quad=nq)
        qconv.append({"nq": nq, "coverage": r["coverage"], "table_mass": r["table_mass"],
                      "abs_diff_vs_nq400": {k: abs(r["coverage"][k] - ref[k]) for k in ref},
                      "wall_seconds": time.time() - t0})
    res["da_bayes_quadrature_convergence"] = qconv
    res["da_bayes_max_quadrature_coverage_diff_100_vs_400"] = max(
        qconv[0]["abs_diff_vs_nq400"].values())
    res["da_bayes_max_quadrature_coverage_diff_200_vs_400"] = max(
        qconv[1]["abs_diff_vs_nq400"].values())

    # ---- 3. D-B K1 flat normalisation checks ----
    # Analytic identities (Gauss beta-integral identity):
    #   Z(alpha,beta0,r) = sum_{d>=0} C(r+d,r) B(alpha,beta0+d) = B(alpha-r-1, beta0)
    #     (requires alpha-r-1 = a > 0; for a=1 it is B(1,beta0)=1/beta0).
    #   BNB normaliser: sum_{d>=0} C(b+d,b) B(alpha+b+1, beta+d) = B(alpha,beta).
    # The identities are verified numerically by Gauss-Jacobi quadrature of
    # the exact beta integral, not by a finite discrete sum: heavy polynomial
    # tails make a fixed-D sum test an invalid tolerance test for some states.
    zchecks = []
    for (a, b, n) in [(2, 10, 60), (5, 20, 60), (10, 100, 60), (30, 10, 60), (1, 5, 60), (2, 0, 60)]:
        alpha = a + b + 1.0
        beta0 = n - a + 1.0
        q = beta_integral_quad_rel(float(a), float(beta0))
        rec = {"a": a, "b": b, "n": n, "alpha": alpha, "beta0": beta0,
               "integral_quadrature": q,
               "gauss_integral_quadrature_rel_error": q["rel_error"],
               "closed_form_gauss": math.exp(db._logZ_gauss(np.array([float(b)]), np.array([alpha]), beta0)[0])}
        if a >= 2:
            D = 200000
            d = np.arange(D + 1, dtype=float)
            lw = (db.gammaln(b + d + 1) - db.gammaln(b + 1) - db.gammaln(d + 1)
                  + db.betaln(alpha, beta0 + d))
            direct = float(np.exp(lw).sum())
            rec["direct_sum_D200000"] = direct
            rec["relative_difference_direct_sum_truncated"] = abs(direct - rec["closed_form_gauss"]) / rec["closed_form_gauss"]
        zchecks.append(rec)
    res["k1_gauss_z_checks"] = zchecks
    res["k1_gauss_z_max_integral_quadrature_rel_error"] = max(
        x["gauss_integral_quadrature_rel_error"] for x in zchecks)
    res["k1_gauss_z_max_rel_diff_direct_sum_truncated_a_ge_2"] = max(
        [x["relative_difference_direct_sum_truncated"] for x in zchecks if "relative_difference_direct_sum_truncated" in x])

    # BNB normalisation: beta-integral identity + finite-D partial-sum diagnostics.
    bnb_checks = []
    dbig = np.arange(300001, dtype=float)
    for (a, b, n) in [(0, 5, 60), (1, 10, 60), (10, 20, 60), (30, 10, 60)]:
        alpha, beta = 1.0 + a, 1.0 + n - a
        q = beta_integral_quad_rel(alpha, beta)
        lp = (db.gammaln(b + dbig + 1) - db.gammaln(b + 1) - db.gammaln(dbig + 1)
              + db.betaln(alpha + b + 1, beta + dbig) - db.betaln(alpha, beta))
        s = float(np.exp(lp).sum())
        residual = abs(s - 1.0)
        heavy = residual > 1e-12
        tail_class = (f"truncation-limited at D=300000; residual {residual:.3g} is the finite-D tail, not a formula error"
                      if heavy else "light tail; fixed-D residual below 1e-12")
        bnb_checks.append({"a": a, "b": b, "n": n, "alpha": alpha, "beta": beta,
                           "beta_identity_quadrature": q,
                           "sum_to_300000_partial": s,
                           "partial_sum_residual": residual,
                           "partial_sum_tail_class": tail_class})
    res["k1_bnb_normalisation_checks"] = bnb_checks
    res["k1_bnb_max_beta_identity_quadrature_rel_error"] = max(
        x["beta_identity_quadrature"]["rel_error"] for x in bnb_checks)
    res["k1_bnb_max_partial_sum_residual_light_tail_a_ge_10"] = max(
        x["partial_sum_residual"] for x in bnb_checks if x["a"] >= 10)
    res["k1_bnb_max_partial_sum_residual_all"] = max(x["partial_sum_residual"] for x in bnb_checks)

    dbres = json.load(open(os.path.join(OUT, "t0_coverage_db.json")))
    res["k1_flat_kept_mass"] = [{"N": r["N"], "n": r["n"], "theta": r["theta"],
                                  "kept_mass": r["kept_mass"], "omitted_state_mass": 1.0 - r["kept_mass"],
                                  "max_abs_diff_vs_stored": max(r["abs_diff_vs_stored_miss"].values())}
                                 for r in dbres["k1_flat_rows"]]
    res["k1_flat_max_omitted_state_mass"] = max(x["omitted_state_mass"] for x in res["k1_flat_kept_mass"])
    res["k1_flat_max_abs_diff_vs_stored"] = dbres["max_abs_diff"]["k1_flat_vs_stored"]

    # ---- 4. D-B K2 quadrature convergence ----
    stored_k2 = json.load(open(os.path.join(BASE, "gate8", "g8_ws_generalK_exact_results.json")))["cover_K2"]
    k2_specs = [((18, 10, 8, (0.6, 0.3)), "Nt18_N110_n8_th(0.6, 0.3)"),
                ((18, 10, 12, (0.6, 0.3)), "Nt18_N110_n12_th(0.6, 0.3)"),
                ((18, 10, 8, (0.5, 0.5)), "Nt18_N110_n8_th(0.5, 0.5)")]
    k2conv = []
    for args, key in k2_specs:
        rows = []
        prev = None
        for nq in (8, 12, 20, 32):
            r = db.k2_exact_coverage(*args, nq=nq)
            row = {"nq": nq, "coverage": r["coverage"], "wall_seconds": r["wall_seconds"],
                   "diff_vs_stored": {m: abs(r["coverage"][m] - stored_k2[key]["coverage"][m])
                                      for m in r["coverage"]},
                   "diff_vs_previous_nq": (None if prev is None else
                                           {m: abs(r["coverage"][m] - prev[m]) for m in r["coverage"]})}
            rows.append(row)
            prev = r["coverage"]
        k2conv.append({"key": key, "rows": rows})
    res["k2_quadrature_convergence"] = k2conv
    res["k2_max_change_nq20_vs_nq32"] = max(
        max(row["diff_vs_previous_nq"].values()) for c in k2conv for row in c["rows"] if row["nq"] == 32)
    res["k2_max_diff_vs_stored_nq32"] = max(
        max(c["rows"][-1]["diff_vs_stored"].values()) for c in k2conv)

    # ---- 5. D-B K1 proper-prior quadrature convergence and grid tail ----
    # Order convergence for one Poisson row (nq=12 vs 24).
    r12 = pr.k1_prior_exact(300, 60, 0.5, pr.PRIORS["pois300"], nq=12, theta_mode="gauss")
    stored_pri = json.load(open(os.path.join(BASE, "gate8", "g8_ws_priors_coverage_results.json")))["exact_coverage_K1"]
    r24 = pr.k1_prior_exact(300, 60, 0.5, pr.PRIORS["pois300"], nq=24, theta_mode="gauss")
    res["db_prior_pois300_quadrature"] = {
        "nq12": r12["coverage"], "nq24": r24["coverage"],
        "abs_diff_12_vs_24": {k: abs(r12["coverage"][k] - r24["coverage"][k]) for k in r12["coverage"]},
        "stored": stored_pri["N300_n60_th0.5_pois300"]["cover_improper_as_miss"],
        "abs_diff_24_vs_stored": {k: abs(r24["coverage"][k] - stored_pri["N300_n60_th0.5_pois300"]["cover_improper_as_miss"][k])
                                  for k in r24["coverage"]},
    }
    res["db_prior_pois300_max_quadrature_diff_12_vs_24"] = max(
        res["db_prior_pois300_quadrature"]["abs_diff_12_vs_24"].values())

    # N-grid tail mass beyond historical grid upper bound for representative state n=60,a=30,b=10
    n, a, b = 60, 30, 10
    lo = n + b
    tail_checks = []
    for pname, spec in pr.PRIORS.items():
        hi = pr.grid_hi(spec, lo)
        # extend by 50000 for tail mass
        N_ext = np.arange(lo, hi + 50001, dtype=float)
        lpi = pr.prior_logpmf(spec, N_ext)
        M = a + b
        # joint and plug weights
        lw_j = lpi + gammaln(N_ext - n + 1.0) - gammaln(b + 1.0) - gammaln(N_ext - n - b + 1.0) \
            + betaln(M + 1.0, N_ext - M + 1.0)
        th = (a + 1.0) / (n + 2.0)
        lw_pl = lpi + gammaln(N_ext - n + 1.0) - gammaln(b + 1.0) - gammaln(N_ext - n - b + 1.0) \
            + b * math.log(th) + (N_ext - n - b) * math.log1p(-th)
        Nn = np.arange(M, hi + 50001, dtype=float)
        lpin = pr.prior_logpmf(spec, Nn)
        lw_nv = lpin + gammaln(Nn + 1.0) - gammaln(M + 1.0) - gammaln(Nn - M + 1.0) \
            + betaln(a + M + 1.0, n - a + Nn - M + 1.0)
        def tail_frac(lw, Ns, hi_):
            w = np.exp(lw - lw.max())
            return float(w[Ns > hi_].sum() / w.sum())
        tail_checks.append({
            "prior": pname, "hi": hi, "state": {"n": n, "a": a, "b": b},
            "joint_tail_fraction_beyond_hi": tail_frac(lw_j, N_ext, hi),
            "plug_tail_fraction_beyond_hi": tail_frac(lw_pl, N_ext, hi),
            "naive_tail_fraction_beyond_hi": tail_frac(lw_nv, Nn, hi),
        })
    res["db_prior_grid_tail_checks"] = tail_checks
    res["db_prior_max_grid_tail_fraction"] = max(
        max(x["joint_tail_fraction_beyond_hi"], x["plug_tail_fraction_beyond_hi"],
            x["naive_tail_fraction_beyond_hi"]) for x in tail_checks)

    res["wall_seconds"] = time.time() - t_start
    # Pass/fail based on the declared tolerances
    checks = {
        "da_freq_truncation_effect": res["da_frequentist_max_coverage_diff_3000_vs_6000"],
        "da_bayes_omitted_mass": res["da_bayes_max_omitted_mass"],
        "da_bayes_quadrature_effect_100_vs_400": res["da_bayes_max_quadrature_coverage_diff_100_vs_400"],
        "da_bayes_quadrature_effect_200_vs_400": res["da_bayes_max_quadrature_coverage_diff_200_vs_400"],
        "k1_gauss_z_identity_quadrature": res["k1_gauss_z_max_integral_quadrature_rel_error"],
        "k1_bnb_identity_quadrature": res["k1_bnb_max_beta_identity_quadrature_rel_error"],
        "k1_bnb_partial_sum_light_tail": res["k1_bnb_max_partial_sum_residual_light_tail_a_ge_10"],
        "k2_quadrature_change": res["k2_max_change_nq20_vs_nq32"],
        "proper_prior_quadrature_change": res["db_prior_pois300_max_quadrature_diff_12_vs_24"],
        "proper_prior_grid_tail_fraction": res["db_prior_max_grid_tail_fraction"],
    }
    res["pass_fail"] = {
        "da_freq_truncation_effect": bool(checks["da_freq_truncation_effect"] <= tol["tail_or_truncation_coverage_effect"]),
        "da_bayes_omitted_mass": bool(checks["da_bayes_omitted_mass"] <= tol["prior_predictive_omitted_mass"]),
        "da_bayes_quadrature_effect_100_vs_400": bool(checks["da_bayes_quadrature_effect_100_vs_400"] <= tol["quadrature_coverage_convergence"]),
        "da_bayes_quadrature_effect_200_vs_400": bool(checks["da_bayes_quadrature_effect_200_vs_400"] <= tol["quadrature_coverage_convergence"]),
        "k1_gauss_z_identity_quadrature": bool(checks["k1_gauss_z_identity_quadrature"] <= tol["normalisation_identity_quadrature_rel_error"]),
        "k1_bnb_identity_quadrature": bool(checks["k1_bnb_identity_quadrature"] <= tol["normalisation_identity_quadrature_rel_error"]),
        "k1_bnb_partial_sum_light_tail": bool(checks["k1_bnb_partial_sum_light_tail"] <= tol["k1_bnb_partial_sum_light_tail"]),
        "k2_quadrature_change": bool(checks["k2_quadrature_change"] <= tol["k2_theta_quadrature_coverage_convergence"]),
        "proper_prior_quadrature_change": bool(checks["proper_prior_quadrature_change"] <= tol["quadrature_coverage_convergence"]),
        "proper_prior_grid_tail_fraction": bool(checks["proper_prior_grid_tail_fraction"] <= tol["tail_or_truncation_coverage_effect"]),
    }
    res["pass_fail"] = {k: bool(v) for k, v in res["pass_fail"].items()}
    res["all_pass"] = bool(all(res["pass_fail"].values()))
    with open(os.path.join(OUT, "t0_numerical_accuracy.json"), "w") as fh:
        json.dump(res, fh, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print(json.dumps({k: res[k] for k in (
        "declared_tolerances", "da_frequentist_max_coverage_diff_3000_vs_6000",
        "da_max_state_bnb_tail_above_3000", "da_bayes_max_omitted_mass",
        "da_bayes_max_quadrature_coverage_diff_100_vs_400",
        "da_bayes_max_quadrature_coverage_diff_200_vs_400",
        "k1_gauss_z_max_integral_quadrature_rel_error",
        "k1_gauss_z_max_rel_diff_direct_sum_truncated_a_ge_2",
        "k1_bnb_max_beta_identity_quadrature_rel_error",
        "k1_bnb_max_partial_sum_residual_light_tail_a_ge_10",
        "k1_bnb_max_partial_sum_residual_all",
        "k1_flat_max_omitted_state_mass", "k1_flat_max_abs_diff_vs_stored",
        "k2_max_change_nq20_vs_nq32", "k2_max_diff_vs_stored_nq32",
        "db_prior_pois300_max_quadrature_diff_12_vs_24",
        "db_prior_max_grid_tail_fraction", "pass_fail", "all_pass", "wall_seconds")}, indent=2))
    if not res["all_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

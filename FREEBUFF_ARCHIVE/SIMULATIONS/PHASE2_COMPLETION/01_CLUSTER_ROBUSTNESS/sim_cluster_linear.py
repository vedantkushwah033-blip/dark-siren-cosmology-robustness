"""Fast linear cluster-sampling simulation: diagonal vs cluster-robust variance.

Population: M clusters of equal size m. Unit influence y_cj = mu + a_c + e_cj,
with a_c ~ N(0, rho), e_cj ~ N(0, 1-rho). Intracluster correlation = rho.
Design 1 (MCAR): simple random sample of m_c clusters, equal pi = f.
Design 2 (informative unequal probabilities): cluster selection probability
pi_c proportional to exp(gamma * ybar_c), normalised and clipped; the analyst
knows pi_c under design-based inference; a naive equal-pi analysis is also
shown. Missingness is thus cluster-dependent (informative).
Estimators:
  - diagonal unit HT variance (assumes independent units, uses f)
  - cluster HT linearisation (cluster totals, FPC)
  - cluster jackknife
  - cluster bootstrap with FPC
  - finite-sample t critical value with df = m_c - 1
"""
from __future__ import annotations
import itertools, json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
M = 128
NSIM = 1000
SEED = 20270102
Z = 1.959963984540054
out_rows = []

rng = np.random.default_rng(SEED)


def t_crit(df):
    from scipy.stats import t
    return float(t.ppf(0.975, df))


for m, rho, f, design in itertools.product(
        [2, 4, 8, 16], [0.0, 0.1, 0.3, 0.6, 1.0], [0.1, 0.25, 0.5, 0.8],
        ["mcar", "informative"]):
    m_c = max(int(round(f * M)), 4)
    # Build population once per parameter cell
    a = rng.normal(0.0, np.sqrt(rho), size=M)
    e = rng.normal(0.0, np.sqrt(1.0 - rho), size=(M, m))
    y = a[:, None] + e
    ybar = y.mean(axis=1)
    pop_mean = y.mean()
    S2_cluster = np.var(ybar, ddof=1)  # cluster-mean population variance
    true_var_mcar = (1 - f) * S2_cluster / m_c

    if design == "mcar":
        pi_c = np.full(M, m_c / M)
        pi_unit = m_c / M
    else:
        # informative: cluster selection probability depends on cluster mean
        gamma = 1.0
        w = np.exp(gamma * (ybar - ybar.mean()) / (ybar.std() + 1e-12))
        # calibrate to average sample size m_c using top probabilities + Bernoulli
        w = w / w.sum()
        pi_c = np.clip(w * m_c * 3.0, 0.02, 0.98)

    est, V_diag, V_cl, V_jk, V_boot = [], [], [], [], []
    for s in range(NSIM):
        if design == "mcar":
            sel = rng.choice(M, size=m_c, replace=False)
            sel_mask = np.zeros(M, dtype=bool); sel_mask[sel] = True
        else:
            sel_mask = rng.random(M) < pi_c
            if sel_mask.sum() < 4:
                sel_mask[rng.choice(M, size=4, replace=False)] = True
            sel = np.where(sel_mask)[0]
        nsel = len(sel)
        # target is population mean. HT estimator for unequal pi / SRS mean.
        if design == "mcar":
            theta = ybar[sel].mean()
            pi_sel = np.full(nsel, m_c / M)
        else:
            theta = np.sum(ybar[sel] / pi_c[sel]) / M
            pi_sel = pi_c[sel]
        est.append(theta)
        # diagonal unit HT (centred y at pop mean known or sample; use sample centring)
        yy = y[sel] - np.mean(y[sel])  # centring does not change mean estimator for SRS; for HT use pop mean? use y - pop_mean
        yy = y[sel] - pop_mean
        # unit inclusion probability approx pi_cluster; for SRS equal
        if design == "mcar":
            p_u = m_c / M
            Vd = np.sum((1 - p_u) * (yy.ravel() / p_u) ** 2) / (M * m) ** 2
        else:
            p_u = np.repeat(pi_sel, m)
            Vd = np.sum((1 - p_u) * (yy.ravel() / p_u) ** 2) / (M * m) ** 2
        V_diag.append(Vd)
        # cluster HT linearisation
        if design == "mcar":
            Vc = (1 - pi_sel[0]) * np.var(ybar[sel], ddof=1) / nsel
        else:
            Vc = np.sum((1 - pi_sel) * (ybar[sel] / pi_sel) ** 2) / M ** 2
        V_cl.append(Vc)
        # cluster jackknife: delete one selected cluster
        if design == "mcar":
            th_j = np.array([np.sum(ybar[sel][np.arange(nsel) != j]) / (nsel - 1) for j in range(nsel)])
            Vj = (1 - pi_sel[0]) * (nsel - 1) / nsel * np.sum((th_j - th_j.mean()) ** 2)
        else:
            # delete-one HT estimator; rescale to original M and pi
            th_j = np.array([np.sum(ybar[sel][np.arange(nsel) != j] / pi_sel[np.arange(nsel) != j]) / M
                             for j in range(nsel)])
            Vj = (nsel - 1) / nsel * np.sum((th_j - th_j.mean()) ** 2)
        V_jk.append(Vj)
        # cluster bootstrap with FPC (for mcar); for informative use naive resample
        idx = rng.integers(0, nsel, size=nsel)
        if design == "mcar":
            # bootstrap variance of the sample mean = resampled variance / nsel
            Vb = (1 - pi_sel[0]) * np.var(ybar[sel][idx], ddof=1) / nsel
        else:
            bs = []
            for _ in range(20):
                ib = rng.integers(0, nsel, size=nsel)
                bs.append(np.sum(ybar[sel][ib] / pi_sel[ib]) / M)
            Vb = np.var(bs, ddof=1)
        V_boot.append(float(Vb))
    est = np.array(est); emp = np.var(est, ddof=1)
    tcrit = t_crit(max(nsel - 1, 1))
    res = {
        "m": m, "rho": rho, "f": f, "design": design, "M": M, "m_c": m_c,
        "R": NSIM, "bias": float(est.mean() - pop_mean), "emp_var": float(emp),
        "true_var_mcar_formula": float(true_var_mcar),
        "mean_V_diag": float(np.mean(V_diag)), "mean_V_cluster": float(np.mean(V_cl)),
        "mean_V_jk": float(np.mean(V_jk)), "mean_V_boot": float(np.mean(V_boot)),
    }
    for name, v in [("diag", V_diag), ("cluster", V_cl), ("jk", V_jk), ("boot", V_boot)]:
        v = np.array(v)
        res[f"ratio_{name}"] = float(np.mean(v) / emp) if emp > 0 else float("nan")
        res[f"cov_z_{name}"] = float(np.mean(np.abs(est - pop_mean) <= Z * np.sqrt(v)))
        res[f"cov_t_{name}"] = float(np.mean(np.abs(est - pop_mean) <= tcrit * np.sqrt(v)))
        res[f"mean_width_{name}"] = float(np.mean(2 * Z * np.sqrt(v)))
    out_rows.append(res)
    if len(out_rows) % 10 == 0:
        print(f"cell {len(out_rows)}/240 m={m} rho={rho} f={f} {design} "
              f"ratio diag={res['ratio_diag']:.3f} cl={res['ratio_cluster']:.3f} "
              f"jk={res['ratio_jk']:.3f} cov_cl={res['cov_z_cluster']:.3f}", flush=True)

# save
import csv
keys = list(out_rows[0].keys())
with open(os.path.join(HERE, "sim_cluster_linear_results.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(out_rows)
with open(os.path.join(HERE, "sim_cluster_linear_meta.json"), "w") as fh:
    json.dump({"M": M, "NSIM": NSIM, "seed": SEED,
               "n_cells": len(out_rows),
               "models": "y_cj = a_c + e_cj; Var(a)=rho, Var(e)=1-rho",
               "designs": ["mcar", "informative logistic"]}, fh, indent=2)
print("done", len(out_rows), "cells")

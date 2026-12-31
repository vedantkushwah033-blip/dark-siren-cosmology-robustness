"""Phase 3: informative unequal-probability cluster selection.

Tests whether any interval procedure repairs the Phase 2 undercoverage under
the same informative Bernoulli cluster-selection design. Candidates:
cluster HT (z, t), delete-one jackknife (z, t), naive cluster bootstrap
(normal and percentile), and studentized bootstrap. Also records Hajek bias.

Linear population: M=128 clusters, y_cj = a_c + e_cj, Var(a)=rho, Var(e)=1-rho.
Informative design: pi_c = clip(normalised exp((ybar-mean)/sd) * m_c * 3, 0.02, 0.98),
independent Bernoulli selection with known pi_c; HT point estimator and HT
variance use pi_c. This is exactly the Phase 2 informative design.
"""
from __future__ import annotations
import csv, json, os
import numpy as np
from scipy.stats import t as tdist

HERE = os.path.dirname(os.path.abspath(__file__))
M = 128
R = 500
B = 100
SEED = 20270301
Z = 1.959963984540054
rows = []


def run_cell(m, rho, f, seed):
    rng = np.random.default_rng(seed)
    m_c = max(int(round(f * M)), 4)
    a = rng.normal(0.0, np.sqrt(rho), size=M)
    e = rng.normal(0.0, np.sqrt(1.0 - rho), size=(M, m))
    y = a[:, None] + e
    ybar = y.mean(axis=1)
    pop_mean = y.mean()
    w = np.exp((ybar - ybar.mean()) / (ybar.std() + 1e-12))
    w = w / w.sum()
    pi = np.clip(w * m_c * 3.0, 0.02, 0.98)
    est = np.empty(R)
    vht = np.empty(R)
    nsel_arr = np.empty(R, dtype=int)
    cov = {k: np.zeros(R, dtype=bool) for k in
           ["ht_z", "ht_t", "jk_z", "jk_t", "boot_z", "boot_pct", "stud_t"]}
    hajek = np.empty(R)
    for s in range(R):
        sel_mask = rng.random(M) < pi
        if sel_mask.sum() < 4:
            sel_mask[rng.choice(M, size=4, replace=False)] = True
        sel = np.where(sel_mask)[0]
        n = len(sel)
        nsel_arr[s] = n
        ys = ybar[sel]
        ps = pi[sel]
        theta = np.sum(ys / ps) / M
        v = np.sum((1 - ps) * (ys / ps) ** 2) / M ** 2
        est[s] = theta
        vht[s] = v
        tc = tdist.ppf(0.975, max(n - 1, 1))
        cov["ht_z"][s] = abs(theta - pop_mean) <= Z * np.sqrt(v)
        cov["ht_t"][s] = abs(theta - pop_mean) <= tc * np.sqrt(v)
        # delete-one jackknife
        th_j = np.array([np.sum(ys[np.arange(n) != j] / ps[np.arange(n) != j]) / M
                         for j in range(n)])
        vj = (n - 1) / n * np.sum((th_j - th_j.mean()) ** 2)
        cov["jk_z"][s] = abs(theta - pop_mean) <= Z * np.sqrt(vj)
        cov["jk_t"][s] = abs(theta - pop_mean) <= tc * np.sqrt(vj)
        # naive cluster bootstrap and studentized bootstrap
        ib = rng.integers(0, n, size=(B, n))
        yb = ys[ib]
        pb = ps[ib]
        th_b = np.sum(yb / pb, axis=1) / M
        v_b = np.sum((1 - pb) * (yb / pb) ** 2, axis=1) / M ** 2
        cov["boot_z"][s] = abs(theta - pop_mean) <= Z * np.sqrt(np.var(th_b, ddof=1))
        lo, hi = np.quantile(th_b, [0.025, 0.975])
        cov["boot_pct"][s] = (lo <= pop_mean <= hi)
        ok = v_b > 0
        if ok.sum() >= 10:
            tb = (th_b[ok] - theta) / np.sqrt(v_b[ok])
            qlo, qhi = np.quantile(tb, [0.025, 0.975])
            cov["stud_t"][s] = (theta - qhi * np.sqrt(v) <= pop_mean <= theta - qlo * np.sqrt(v))
        else:
            cov["stud_t"][s] = False
        # Hajek ratio estimator (auxiliary known N: sum 1/pi estimates N)
        hajek[s] = np.sum(ys / ps) / np.sum(1.0 / ps)
    out = {"m": m, "rho": rho, "f": f, "R": R, "B": B,
           "mean_n_selected": float(nsel_arr.mean()),
           "bias_HT": float(est.mean() - pop_mean),
           "bias_Hajek": float(hajek.mean() - pop_mean),
           "var_emp": float(np.var(est, ddof=1)),
           "mean_V_HT": float(vht.mean()),
           "ratio_V_HT": float(vht.mean() / np.var(est, ddof=1)),
           "mean_width_HT": float(2 * Z * np.sqrt(vht).mean())}
    for k in cov:
        out["cov_" + k] = float(cov[k].mean())
    return out


def main():
    seed = SEED
    for m in [2, 4, 8]:
        for rho in [0.0, 0.3, 0.6, 1.0]:
            for f in [0.25, 0.5]:
                seed += 1
                row = run_cell(m, rho, f, seed)
                rows.append(row)
                print(f"m={m} rho={rho} f={f} n={row['mean_n_selected']:.1f} "
                      f"HT_z={row['cov_ht_z']:.3f} HT_t={row['cov_ht_t']:.3f} "
                      f"jk_t={row['cov_jk_t']:.3f} boot_z={row['cov_boot_z']:.3f} "
                      f"boot_pct={row['cov_boot_pct']:.3f} stud={row['cov_stud_t']:.3f}", flush=True)
    with open(os.path.join(HERE, "cluster_informative_phase3_results.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    with open(os.path.join(HERE, "cluster_informative_phase3_meta.json"), "w") as fh:
        json.dump({"M": M, "R": R, "B": B, "seed": SEED,
                   "design": "independent Bernoulli clusters, pi_c known, informative",
                   "n_cells": len(rows)}, fh, indent=2)
    print("done", len(rows))


if __name__ == "__main__":
    main()

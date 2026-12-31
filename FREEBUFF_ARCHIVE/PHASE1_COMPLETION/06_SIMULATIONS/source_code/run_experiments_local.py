"""Run the simulation programme and save result tables.

Usage:
    python run_experiments.py [all|A|B|B2|C|D|E|G|H]
"""
from __future__ import annotations

import sys, time, os
import numpy as np
import pandas as pd
from scipy.special import expit, logit
from sim_core import (
    make_grid, dist_from_z, estimate_all, estimate_H, pseudo_true,
    population_event_arrays, pop_stats, score_stats,
)

OUT = os.path.join(os.path.dirname(__file__), "..", "results")
os.makedirs(OUT, exist_ok=True)
Z975 = 1.959963984540054
H0 = 70.0
K = 32
EDGES, P, CENTERS = make_grid(K)
S_REL = 0.15
DPOP, WTPOP = population_event_arrays(P, CENTERS, H0, S_REL, nq=32)
_, _, PHI_P, _ = pop_stats(H0, P, CENTERS, DPOP, WTPOP, S_REL)


def fixed_parent_counts(N):
    counts = np.full(K, N // K, dtype=int)
    counts[: N - counts.sum()] += 1
    return counts


def expand_parent(counts):
    return np.repeat(np.arange(K), counts)


def pi_unequal(z):
    return 0.10 + 0.60 * expit((z - 0.14) / 0.045)


def sample_bernoulli(parent_bin, pi_vec, rng):
    R = rng.random(len(parent_bin)) < pi_vec
    return parent_bin[R], pi_vec[R], R


def q_raw(sel_bin, weights=None):
    if weights is None:
        weights = np.ones(len(sel_bin))
    if len(sel_bin) == 0:
        return np.full(K, np.nan)
    c = np.bincount(sel_bin, weights=weights, minlength=K)
    return c / c.sum()


def q_hajek(sel_bin, pi_sel, weights=None):
    if weights is None:
        weights = np.ones(len(sel_bin))
    if len(sel_bin) == 0:
        return np.full(K, np.nan)
    a = weights / pi_sel
    c = np.bincount(sel_bin, weights=a, minlength=K)
    return c / c.sum()


def draw_events(n_e, p, centers, H0, s_rel, rng):
    host = rng.choice(K, size=n_e, p=p)
    d = dist_from_z(centers, H0)[host]
    return d + rng.normal(0.0, 1.0, size=n_e) * (s_rel * d)


def design_var_plugin(sel_bin, phi_bin, pi_sel, Nhat, weights=None,
                      fpc=True, floor_pi=1e-6):
    if weights is None:
        weights = np.ones(len(sel_bin))
    pi = np.clip(pi_sel, floor_pi, 1.0)
    ph = phi_bin[sel_bin]
    if fpc:
        val = np.sum((1.0 - pi) * (weights * ph) ** 2 / (pi ** 2))
    else:
        val = np.sum((weights * ph) ** 2 / (pi ** 2))
    return float(val / (Nhat ** 2))


def coverage_row(est, se, Htrue=H0):
    return float((est - Z975 * se <= Htrue) & (Htrue <= est + Z975 * se))


def mcse_prop(p, n):
    return float(np.sqrt(max(p * (1 - p), 0.0) / n))


# ---------------------------------------------------------------------------
def exp_A(R=600, N=1600, pi=0.4, n_e_list=(100, 300, 1000, 3000)):
    rng = np.random.default_rng(1001)
    counts = fixed_parent_counts(N)
    parent = expand_parent(counts)
    rows, Hstar_list = [], []
    for r in range(R):
        sel_bin, pi_sel, Rmask = sample_bernoulli(parent, np.full(len(parent), pi), rng)
        if len(sel_bin) == 0:
            continue
        q = q_raw(sel_bin)
        Hstar = pseudo_true(q, CENTERS, DPOP, WTPOP, S_REL, H0)
        Hstar_list.append(Hstar)
        Dmax = draw_events(max(n_e_list), P, CENTERS, H0, S_REL, rng)
        for ne in n_e_list:
            D = Dmax[:ne]
            Hhat, Vev, phi_hat, J, ok = estimate_all(D, 70.0, q, CENTERS, S_REL)
            if not ok:
                continue
            Nhat = len(sel_bin) / pi
            Vcat = design_var_plugin(sel_bin, phi_hat, pi_sel, Nhat)
            rows.append({
                "n_e": ne, "Hstar": Hstar, "Hhat": Hhat,
                "V_event": Vev, "V_cat_plugin": Vcat,
                "se_event": np.sqrt(max(Vev, 0)),
                "se_design": np.sqrt(max(Vev + Vcat, 0)),
                "cover_event": coverage_row(Hhat, np.sqrt(max(Vev, 0))),
                "cover_design": coverage_row(Hhat, np.sqrt(max(Vev + Vcat, 0))),
                "phi_max": np.max(np.abs(phi_hat)),
            })
    df = pd.DataFrame(rows)
    out = []
    var_star = float(np.var(Hstar_list, ddof=1))
    for ne in n_e_list:
        d = df[df.n_e == ne]
        n = len(d)
        out.append({
            "experiment": "A_fixed_catalogue", "N": N, "pi": pi, "n_e": ne, "reps": n,
            "mean_Hhat": d.Hhat.mean(), "emp_Var_Hhat": d.Hhat.var(ddof=1),
            "Var_Hstar": var_star, "mean_V_event": d.V_event.mean(),
            "mean_V_cat_plugin": d.V_cat_plugin.mean(),
            "mean_se_event": d.se_event.mean(), "mean_se_design": d.se_design.mean(),
            "coverage_event": d.cover_event.mean(),
            "coverage_design": d.cover_design.mean(),
            "mcse_coverage_event": mcse_prop(d.cover_event.mean(), n),
            "mcse_coverage_design": mcse_prop(d.cover_design.mean(), n),
            "mcse_Var_Hhat": d.Hhat.var(ddof=1) * np.sqrt(2.0 / max(n - 1, 1)),
        })
    res = pd.DataFrame(out)
    res.to_csv(os.path.join(OUT, "A_fixed_catalogue.csv"), index=False)
    pd.DataFrame({"Hstar": Hstar_list}).to_csv(
        os.path.join(OUT, "A_Hstar_distribution.csv"), index=False)
    return res


def exp_B(R=400, N_list=(1000, 2000, 4000), n_e_list=(500, 2000), pi=0.4):
    rng = np.random.default_rng(2002)
    rows = []
    for N in N_list:
        counts = fixed_parent_counts(N)
        parent = expand_parent(counts)
        for ne in n_e_list:
            est, vev, vc, cov_e, cov_d = [], [], [], [], []
            for r in range(R):
                sel_bin, pi_sel, Rm = sample_bernoulli(parent, np.full(len(parent), pi), rng)
                q = q_raw(sel_bin)
                D = draw_events(ne, P, CENTERS, H0, S_REL, rng)
                Hhat, Vev, phi_hat, J, ok = estimate_all(D, 70.0, q, CENTERS, S_REL)
                if not ok:
                    continue
                Nhat = len(sel_bin) / pi
                Vcat = design_var_plugin(sel_bin, phi_hat, pi_sel, Nhat)
                est.append(Hhat); vev.append(Vev); vc.append(Vcat)
                cov_e.append(coverage_row(Hhat, np.sqrt(max(Vev, 0))))
                cov_d.append(coverage_row(Hhat, np.sqrt(max(Vev + Vcat, 0))))
            est = np.array(est); vev = np.array(vev); vc = np.array(vc); n = len(est)
            vare = float(np.var(est, ddof=1))
            rows.append({
                "experiment": "B_growing_populations", "N": N, "n_e": ne, "pi": pi,
                "reps": n, "mean_Hhat": est.mean(), "emp_Var_Hhat": vare,
                "N_times_Var": N * vare, "mean_V_event": vev.mean(),
                "mean_V_cat": vc.mean(),
                "ratio_Vcat_Vevent": vc.mean() / max(vev.mean(), 1e-12),
                "coverage_event": np.mean(cov_e), "coverage_design": np.mean(cov_d),
                "mcse_coverage_event": mcse_prop(np.mean(cov_e), n),
                "mcse_coverage_design": mcse_prop(np.mean(cov_d), n),
            })
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, "B_growing_populations.csv"), index=False)
    return out


def exp_B2(R=4000, N=1600, ne=800, pi=0.4):
    rng = np.random.default_rng(2202)
    est, v_fpc, v_nofpc, vev = [], [], [], []
    for r in range(R):
        parent = rng.choice(K, size=N, p=P)
        sel_bin, pi_sel, Rm = sample_bernoulli(parent, np.full(N, pi), rng)
        q = q_raw(sel_bin)
        D = draw_events(ne, P, CENTERS, H0, S_REL, rng)
        Hhat, Vev, phi_hat, J, ok = estimate_all(D, 70.0, q, CENTERS, S_REL)
        if not ok:
            continue
        Nhat = len(sel_bin) / pi
        vf = design_var_plugin(sel_bin, phi_hat, pi_sel, Nhat, fpc=True)
        vn = design_var_plugin(sel_bin, phi_hat, pi_sel, Nhat, fpc=False)
        est.append(Hhat); vev.append(Vev); v_fpc.append(vf); v_nofpc.append(vn)
    est = np.array(est); vev = np.array(vev); vf = np.array(v_fpc); vn = np.array(v_nofpc)
    c_f = float(np.mean([coverage_row(e, np.sqrt(max(a + b, 0)))
                         for e, a, b in zip(est, vev, vf)]))
    c_n = float(np.mean([coverage_row(e, np.sqrt(max(a + b, 0)))
                         for e, a, b in zip(est, vev, vn)]))
    row = {
        "experiment": "B2_superpopulation_parent", "N": N, "n_e": ne, "pi": pi,
        "reps": len(est), "emp_Var_Hhat": float(np.var(est, ddof=1)),
        "mean_V_event": vev.mean(), "mean_Vcat_FPC": vf.mean(),
        "mean_Vcat_noFPC": vn.mean(), "coverage_FPC": c_f,
        "coverage_noFPC": c_n,
        "mcse_coverage_FPC": mcse_prop(c_f, len(est)),
        "mcse_coverage_noFPC": mcse_prop(c_n, len(est)),
    }
    pd.DataFrame([row]).to_csv(os.path.join(OUT, "B2_superpopulation.csv"), index=False)
    return pd.DataFrame([row])


def exp_C(R=800, N=1600, ne=800, pi_list=(0.1, 0.2, 0.4, 0.7, 1.0)):
    rng = np.random.default_rng(3003)
    counts = fixed_parent_counts(N)
    parent = expand_parent(counts)
    rows = []
    for pi in pi_list:
        est, vev, vc, cov_e, cov_d, vst = [], [], [], [], [], []
        for r in range(R):
            sel_bin, pi_sel, Rm = sample_bernoulli(parent, np.full(N, pi), rng)
            q = q_raw(sel_bin)
            D = draw_events(ne, P, CENTERS, H0, S_REL, rng)
            Hhat, Vev, phi_hat, J, ok = estimate_all(D, 70.0, q, CENTERS, S_REL)
            if not ok:
                continue
            Nhat = len(sel_bin) / max(pi, 1e-12)
            Vcat = 0.0 if pi == 1.0 else design_var_plugin(
                sel_bin, phi_hat, pi_sel, Nhat, floor_pi=max(min(pi, 0.999), 1e-6))
            est.append(Hhat); vev.append(Vev); vc.append(Vcat)
            cov_e.append(coverage_row(Hhat, np.sqrt(max(Vev, 0))))
            cov_d.append(coverage_row(Hhat, np.sqrt(max(Vev + Vcat, 0))))
            vst.append(pseudo_true(q, CENTERS, DPOP, WTPOP, S_REL, H0))
        est = np.array(est); n = len(est)
        rows.append({
            "experiment": "C_completeness", "N": N, "n_e": ne, "pi": pi,
            "reps": n, "emp_Var_Hhat": float(np.var(est, ddof=1)),
            "Var_Hstar": float(np.var(vst, ddof=1)), "mean_V_event": np.mean(vev),
            "mean_V_cat": np.mean(vc), "coverage_event": np.mean(cov_e),
            "coverage_design": np.mean(cov_d),
            "mcse_coverage_event": mcse_prop(np.mean(cov_e), n),
            "mcse_coverage_design": mcse_prop(np.mean(cov_d), n),
        })
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, "C_completeness.csv"), index=False)
    return out


def fit_logistic(z, R, maxit=25, ridge=1e-6):
    X = np.column_stack([np.ones_like(z), z])
    beta = np.array([logit(np.clip(R.mean(), 1e-3, 1 - 1e-3)), 0.0])
    for _ in range(maxit):
        p = expit(X @ beta)
        W = np.clip(p * (1 - p), 1e-8, None)
        grad = X.T @ (R - p) - ridge * beta
        H = (X * W[:, None]).T @ X + ridge * np.eye(2)
        step = np.linalg.solve(H, grad)
        beta = beta + step
        if np.max(np.abs(step)) < 1e-9:
            break
    return beta


def exp_D(R=500, N=1600, ne=800):
    rng = np.random.default_rng(4004)
    counts = fixed_parent_counts(N)
    parent = expand_parent(counts)
    z_parent = CENTERS[parent]
    pi_true = pi_unequal(z_parent)
    pi_bar = pi_true.mean()
    n_val = 6000
    zv = rng.choice(CENTERS, size=n_val, p=P)
    Rv = rng.random(n_val) < pi_unequal(zv)
    beta_hat = fit_logistic(zv, Rv.astype(float))
    variants = ["raw_event_only", "raw_design_knownpi", "hajek_design_knownpi",
                "hajek_design_constpi", "hajek_design_estpi"]
    store = {v: {"est": [], "vev": [], "vc": [], "cov": [], "cov_e": []} for v in variants}
    for r in range(R):
        sel_bin, pi_sel, Rm = sample_bernoulli(parent, pi_true, rng)
        D = draw_events(ne, P, CENTERS, H0, S_REL, rng)
        q = q_raw(sel_bin)
        Hhat, Vev, phi_hat, J, ok = estimate_all(D, 70.0, q, CENTERS, S_REL)
        if not ok:
            continue
        Nhat_const = len(sel_bin) / pi_bar
        V_raw = design_var_plugin(sel_bin, phi_hat,
                                  np.full(len(sel_bin), pi_bar), Nhat_const)
        q_h = q_hajek(sel_bin, pi_sel)
        Hhat_h, Vev_h, phi_h, J_h, ok2 = estimate_all(D, 70.0, q_h, CENTERS, S_REL)
        if not ok2:
            continue
        Nhat_h = np.sum(1.0 / pi_sel)
        V_h = design_var_plugin(sel_bin, phi_h, pi_sel, Nhat_h)
        pi_est_sel = expit(beta_hat[0] + beta_hat[1] * CENTERS[sel_bin])
        q_e = q_hajek(sel_bin, pi_est_sel)
        Hhat_e, Vev_e, phi_e, J_e, ok3 = estimate_all(D, 70.0, q_e, CENTERS, S_REL)
        if not ok3:
            continue
        Nhat_e = np.sum(1.0 / pi_est_sel)
        V_e = design_var_plugin(sel_bin, phi_e, pi_est_sel, Nhat_e)

        def rec(k, H, Vev_, Vcat_):
            store[k]["est"].append(H); store[k]["vev"].append(Vev_)
            store[k]["vc"].append(Vcat_)
            store[k]["cov"].append(coverage_row(H, np.sqrt(max(Vev_ + Vcat_, 0))))
            store[k]["cov_e"].append(coverage_row(H, np.sqrt(max(Vev_, 0))))
        rec("raw_event_only", Hhat, Vev, 0.0)
        rec("raw_design_knownpi", Hhat, Vev, V_raw)
        rec("hajek_design_knownpi", Hhat_h, Vev_h, V_h)
        rec("hajek_design_constpi", Hhat_h, Vev_h, V_raw)
        rec("hajek_design_estpi", Hhat_e, Vev_e, V_e)
    rows = []
    for v in variants:
        s = store[v]
        est = np.array(s["est"]); n = len(est)
        rows.append({
            "experiment": "D_unequal_pi", "variant": v, "N": N, "n_e": ne,
            "reps": n, "mean_Hhat": est.mean(), "bias": est.mean() - H0,
            "emp_Var_Hhat": float(np.var(est, ddof=1)),
            "mean_V_event": np.mean(s["vev"]), "mean_V_cat": np.mean(s["vc"]),
            "coverage_event": np.mean(s["cov_e"]),
            "coverage_total": np.mean(s["cov"]),
            "mcse_coverage_total": mcse_prop(np.mean(s["cov"]), n),
        })
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, "D_unequal_pi.csv"), index=False)
    return out


def exp_E(R=500, N=1600, ne=800):
    rng = np.random.default_rng(5005)
    rows = []
    counts = fixed_parent_counts(N)
    parent = expand_parent(counts)
    strata_of_bin = np.arange(K) // (K // 4)
    pi = 0.4
    N_h = N // 4
    n_h = int(round(pi * N_h))
    strata_units = [np.where(strata_of_bin[parent] == h)[0] for h in range(4)]
    for r in range(R):
        chosen = [rng.choice(strata_units[h], size=n_h, replace=False) for h in range(4)]
        sel_idx = np.concatenate(chosen)
        sel_bin = parent[sel_idx]
        q = q_raw(sel_bin)
        D = draw_events(ne, P, CENTERS, H0, S_REL, rng)
        Hhat, Vev, phi_hat, J, ok = estimate_all(D, 70.0, q, CENTERS, S_REL)
        if not ok:
            continue
        V_diag = design_var_plugin(sel_bin, phi_hat, np.full(len(sel_bin), pi), N)
        V_strat = 0.0
        for h in range(4):
            idx_h = sel_idx[strata_of_bin[parent[sel_idx]] == h]
            ph = phi_hat[parent[idx_h]]
            sh2 = np.var(ph, ddof=1)
            f_h = n_h / N_h
            V_strat += (N_h ** 2) * (1 - f_h) * sh2 / n_h
        V_strat = V_strat / (N * N)
        rows.append({
            "design": "stratified_fixed_size", "Hhat": Hhat, "V_event": Vev,
            "V_diag": V_diag, "V_correct": V_strat,
            "cover_event": coverage_row(Hhat, np.sqrt(max(Vev, 0))),
            "cover_diag": coverage_row(Hhat, np.sqrt(max(Vev + V_diag, 0))),
            "cover_correct": coverage_row(Hhat, np.sqrt(max(Vev + V_strat, 0))),
        })
    df_strat = pd.DataFrame(rows)

    # One-stage cluster SRS: M_c clusters of equal size, constant bin per
    # cluster.  Cluster labels are balanced across the K bins so that the
    # selected catalogue keeps all K bins populated with high probability
    # (otherwise q lies on the simplex boundary and H*(q) is non-smooth).
    M_c = 400
    cluster_size = N // M_c
    rng2 = np.random.default_rng(5105)
    base = np.repeat(np.arange(K), M_c // K)
    extra = np.arange(M_c - len(base))
    cluster_bin = np.concatenate([base, extra])
    parent_hist = np.bincount(cluster_bin, minlength=K).astype(float)
    parent_hist = parent_hist / parent_hist.sum()
    parent_cluster = np.repeat(np.arange(M_c), cluster_size)
    parent_bin_cl = np.repeat(cluster_bin, cluster_size)
    pi_cl = 0.5
    m_c = int(round(pi_cl * M_c))
    rows2 = []
    for r in range(R):
        chosen_c = rng2.choice(M_c, size=m_c, replace=False)
        mask = np.isin(parent_cluster, chosen_c)
        sel_bin = parent_bin_cl[mask]
        q = q_raw(sel_bin)
        D = draw_events(ne, parent_hist, CENTERS, H0, S_REL, rng2)
        Hhat, Vev, phi_hat, J, ok = estimate_all(D, 70.0, q, CENTERS, S_REL)
        if not ok:
            continue
        V_diag = design_var_plugin(sel_bin, phi_hat, np.full(len(sel_bin), pi_cl), N)
        Cl = np.array([cluster_size * phi_hat[cluster_bin[cc]] for cc in chosen_c])
        s2C = np.var(Cl, ddof=1)
        V_cl = (M_c ** 2) * (1 - m_c / M_c) * s2C / m_c / (N * N)
        rows2.append({
            "design": "cluster_srs", "Hhat": Hhat, "V_event": Vev,
            "V_diag": V_diag, "V_correct": V_cl,
            "cover_event": coverage_row(Hhat, np.sqrt(max(Vev, 0))),
            "cover_diag": coverage_row(Hhat, np.sqrt(max(Vev + V_diag, 0))),
            "cover_correct": coverage_row(Hhat, np.sqrt(max(Vev + V_cl, 0))),
        })
    df_cl = pd.DataFrame(rows2)
    df_all = pd.concat([df_strat, df_cl], ignore_index=True)
    df_all.to_csv(os.path.join(OUT, "E_dependent_designs_raw.csv"), index=False)
    summ = []
    for design, d in df_all.groupby("design"):
        n = len(d)
        summ.append({
            "experiment": "E_dependent_designs", "design": design, "N": N,
            "n_e": ne, "reps": n, "mean_Hhat": d.Hhat.mean(),
            "emp_Var_Hhat": d.Hhat.var(ddof=1), "mean_V_event": d.V_event.mean(),
            "mean_V_diag": d.V_diag.mean(), "mean_V_correct": d.V_correct.mean(),
            "ratio_diag_correct": d.V_diag.mean() / d.V_correct.mean(),
            "coverage_event": d.cover_event.mean(),
            "coverage_diag": d.cover_diag.mean(),
            "coverage_correct": d.cover_correct.mean(),
            "mcse_coverage_diag": mcse_prop(d.cover_diag.mean(), n),
            "mcse_coverage_correct": mcse_prop(d.cover_correct.mean(), n),
        })
    out = pd.DataFrame(summ)
    out.to_csv(os.path.join(OUT, "E_dependent_designs.csv"), index=False)
    return out


def exp_G(R=600):
    rng = np.random.default_rng(7007)
    rows = []
    configs = [(1600, 0.10), (1600, 0.15), (1600, 0.30), (3200, 0.30)]
    for N, s_rel in configs:
        Dpop, wtpop = population_event_arrays(P, CENTERS, H0, s_rel, nq=32)
        _, _, phi_p, _ = pop_stats(H0, P, CENTERS, Dpop, wtpop, s_rel)
        counts = fixed_parent_counts(N)
        parent = expand_parent(counts)
        pi = 0.4
        Hnl, Hlin, Vor = [], [], []
        for r in range(R):
            sel_bin, pi_sel, Rm = sample_bernoulli(parent, np.full(N, pi), rng)
            q = q_raw(sel_bin)
            Hnl.append(pseudo_true(q, CENTERS, Dpop, wtpop, s_rel, H0))
            Hlin.append(H0 + np.sum(phi_p * (q - P)))
            Nhat = len(sel_bin) / pi
            Vor.append(np.sum((1 - pi) * phi_p[sel_bin] ** 2 / pi ** 2) / (Nhat ** 2))
        Hnl = np.array(Hnl); Hlin = np.array(Hlin); Vor = np.array(Vor)
        vnl = float(np.var(Hnl, ddof=1)); vlin = float(np.var(Hlin, ddof=1))
        rows.append({
            "experiment": "G_nonlinearity", "N": N, "s_rel": s_rel, "reps": R,
            "Var_nonlinear": vnl, "Var_linearized": vlin,
            "ratio_nonlin_lin": vnl / vlin,
            "mean_oracle_plugin": float(Vor.mean()),
            "ratio_oracle_lin": float(Vor.mean()) / vlin,
            "mcse_ratio": (vnl / vlin) * np.sqrt(2.0 / (R - 1)),
        })
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, "G_nonlinearity.csv"), index=False)
    return out


def exp_G_event_remainder(R=300):
    rng = np.random.default_rng(7707)
    N = 1600
    counts = fixed_parent_counts(N)
    parent = expand_parent(counts)
    sel_bin, pi_sel, Rm = sample_bernoulli(parent, np.full(N, 0.4), rng)
    q = q_raw(sel_bin)
    Hstar = pseudo_true(q, CENTERS, DPOP, WTPOP, S_REL, H0)
    rows = []
    for ne in (100, 300, 1000, 3000):
        rems, lin_errs = [], []
        for r in range(R):
            D = draw_events(ne, P, CENTERS, H0, S_REL, rng)
            st = score_stats(D, Hstar, q, CENTERS, S_REL)
            psi = st["score"]; J = st["dscore"].mean()
            Hlin = Hstar - psi.mean() / J
            Hhat = estimate_H(D, Hstar, q, CENTERS, S_REL)
            rems.append(abs(Hhat - Hlin))
            lin_errs.append(abs(Hhat - Hstar))
        rmsr = float(np.sqrt(np.mean(np.square(rems))))
        rmsl = float(np.sqrt(np.mean(np.square(lin_errs))))
        rows.append({
            "experiment": "G_event_remainder", "n_e": ne, "reps": R,
            "rms_remainder": rmsr, "rms_linear_error": rmsl,
            "ratio_remainder_to_linear": rmsr / max(rmsl, 1e-12),
        })
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, "G_event_remainder.csv"), index=False)
    return out


def build_realistic_parent(N=4000, seed=8008):
    rng = np.random.default_rng(seed)
    counts = fixed_parent_counts(N)
    bins = expand_parent(counts)
    z = CENTERS[bins]
    d = dist_from_z(z, H0)
    M_abs = rng.normal(-18.0, 1.2, size=N)
    mass = np.exp(2.3 * (M_abs + 18.0) + rng.normal(0, 0.35, size=N))
    mass = mass / mass.sum()
    mu = 5.0 * np.log10(d) + 25.0
    m_app = M_abs + mu
    n_cl = 200
    ccx = rng.uniform(0, 10, n_cl); ccy = rng.uniform(0, 10, n_cl)
    cl = rng.integers(0, n_cl, size=N)
    x = ccx[cl] + rng.normal(0, 0.35, size=N)
    y = ccy[cl] + rng.normal(0, 0.35, size=N)
    sky = (0.62 + 0.20 * np.sin(2 * np.pi * x / 10.0 + 0.5) +
           0.18 * np.cos(2 * np.pi * y / 10.0 - 0.3))
    sky = np.clip(sky, 0.15, 1.0)
    m_lim = 22.4
    p_mag = expit((m_lim - m_app) / 0.55)
    pi = np.clip(p_mag * sky, 0.02, 0.95)
    host_prob = mass / mass.sum()
    return dict(N=N, bins=bins, z=z, d=d, mass=mass, m_app=m_app,
                x=x, y=y, pi=pi, host_prob=host_prob, M_abs=M_abs)


def exp_H(R=400, ne=600, s_rel=0.2):
    rng = np.random.default_rng(8808)
    pop = build_realistic_parent(N=4000, seed=8008)
    N = pop["N"]; bins = pop["bins"]; pi_all = pop["pi"]; mass = pop["mass"]
    h_k = np.bincount(bins, weights=mass, minlength=K)
    h_k = h_k / h_k.sum()
    rows = []
    variants = ["naive_raw", "design_hajek", "bright_cut_naive"]
    store = {v: {"est": [], "vev": [], "vc": []} for v in variants}
    for r in range(R):
        Rmask = rng.random(N) < pi_all
        if Rmask.sum() < 20:
            continue
        D = draw_events(ne, h_k, CENTERS, H0, s_rel, rng)
        q_raw_m = q_raw(bins[Rmask], weights=mass[Rmask])
        H1, V1, phi1, J1, ok1 = estimate_all(D, 70.0, q_raw_m, CENTERS, s_rel)
        w = mass[Rmask] / pi_all[Rmask]
        q_ht = q_raw(bins[Rmask], weights=w)
        H2, V2, phi2, J2, ok2 = estimate_all(D, 70.0, q_ht, CENTERS, s_rel)
        Vcat2 = np.nan
        if ok2:
            Mhat = np.sum(w)
            Vcat2 = np.sum((1 - pi_all[Rmask]) *
                           (mass[Rmask] / pi_all[Rmask]) ** 2 *
                           phi2[bins[Rmask]] ** 2) / (Mhat ** 2)
        cut = (pop["m_app"] < 20.5) & Rmask
        q_b = q_raw(bins[cut], weights=mass[cut]) if cut.sum() > 0 else q_raw_m
        H3, V3, phi3, J3, ok3 = estimate_all(D, 70.0, q_b, CENTERS, s_rel)
        if ok1:
            store["naive_raw"]["est"].append(H1); store["naive_raw"]["vev"].append(V1); store["naive_raw"]["vc"].append(0.0)
        if ok2:
            store["design_hajek"]["est"].append(H2); store["design_hajek"]["vev"].append(V2); store["design_hajek"]["vc"].append(Vcat2)
        if ok3:
            store["bright_cut_naive"]["est"].append(H3); store["bright_cut_naive"]["vev"].append(V3); store["bright_cut_naive"]["vc"].append(0.0)
    for v in variants:
        s = store[v]
        est = np.array(s["est"]); n = len(est)
        if n == 0:
            continue
        vev = np.array(s["vev"]); vc = np.array(s["vc"])
        se_ev = np.sqrt(np.maximum(vev, 0))
        se_tot = np.sqrt(np.maximum(vev + vc, 0))
        cov_tot = float(np.mean([coverage_row(e, t) for e, t in zip(est, se_tot)]))
        rows.append({
            "experiment": "H_realistic_mock", "variant": v, "N": N, "n_e": ne,
            "s_rel": s_rel, "reps": n, "mean_Hhat": est.mean(),
            "bias": est.mean() - H0,
            "rmse": float(np.sqrt(np.mean((est - H0) ** 2))),
            "emp_Var": float(np.var(est, ddof=1)),
            "mean_se_event": se_ev.mean(), "mean_se_total": se_tot.mean(),
            "coverage_event": float(np.mean([coverage_row(e, t) for e, t in zip(est, se_ev)])),
            "coverage_total": cov_tot,
            "mcse_coverage_total": mcse_prop(cov_tot, n),
        })
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, "H_realistic_mock.csv"), index=False)
    return out


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    t0 = time.time()
    if what in ("all", "A"):
        print("A...", flush=True); print(exp_A())
    if what in ("all", "B"):
        print("B...", flush=True); print(exp_B())
    if what in ("all", "B2"):
        print("B2...", flush=True); print(exp_B2())
    if what in ("all", "C"):
        print("C...", flush=True); print(exp_C())
    if what in ("all", "D"):
        print("D...", flush=True); print(exp_D())
    if what in ("all", "E"):
        print("E...", flush=True); print(exp_E())
    if what in ("all", "G"):
        print("G...", flush=True); print(exp_G()); print(exp_G_event_remainder())
    if what in ("all", "H"):
        print("H...", flush=True); print(exp_H())
    print("total time %.1f s" % (time.time() - t0))

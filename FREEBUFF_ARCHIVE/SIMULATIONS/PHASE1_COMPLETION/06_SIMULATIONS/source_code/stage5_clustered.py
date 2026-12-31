"""Stage V: clustered-design variance estimator comparison (actual nonlinear pipeline).

Design: M=128 clusters, 4 clusters per equal-probability redshift bin (8 per bin?:
with M=128 and K=32 there are 4 clusters per bin); simple random sample of m_c=64
clusters (pi=0.5); every sampled cluster contributes m galaxies in one bin.
N = M*m.  Events are drawn from the uniform bin host distribution.
Methods: diagonal Bernoulli HT; whole-block (FPC); jackknife over clusters;
cluster bootstrap (FPC-scaled, plus raw diagnostic).
Failed fits are failures for the method and unconditional coverage counts them as misses.
"""
from __future__ import annotations
import csv, json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core as c

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "results"))
H0, S_REL, K = 70.0, 0.15, 32
M_CLUSTERS = 128
M_SELECT = 64
PI = M_SELECT / M_CLUSTERS
FPC = 1.0 - PI
NE = 500
ZCRIT = 1.959963984540054
SEED_MAIN = 2026122905
SEED_SENS = 2026122915
R_MAIN, B_MAIN = 200, 60
R_SENS, B_SENS = 80, 30
M_VALUES = [2, 4, 8, 16, 32]


def cluster_bins():
    # 4 clusters in each of 32 bins, balanced
    return np.repeat(np.arange(K), M_CLUSTERS // K)


def run_cluster(m, R, B, seed, ne=NE):
    rng = np.random.default_rng(seed)
    edges, p, centers = c.make_grid(K)
    Dpop, wtpop = c.population_measure(p, centers, H0, S_REL, nq=64)
    phi_true = c.population_stats(H0, p, centers, S_REL, Dpop, wtpop)["phi"]
    bins = cluster_bins()  # cluster-level bin label
    N = M_CLUSTERS * m
    n_ok = 0
    prim_fail = 0
    # store per-rep outcomes per method
    recs = {k: [] for k in ("Hhat", "ok", "V_event", "V_diag", "V_block", "V_block_true",
                            "V_jk", "V_boot", "V_boot_raw", "fail_diag", "fail_block",
                            "fail_jk", "fail_boot", "subfit_fail_jk", "subfit_fail_boot")}
    t_diag = t_block = t_jk = t_boot = 0.0
    n_jk_fail_reps = n_boot_fail_reps = 0
    for r in range(R):
        sel_clusters = rng.choice(M_CLUSTERS, size=M_SELECT, replace=False)
        # each selected cluster has m units all in bins[cluster]
        sel_units = np.repeat(bins[sel_clusters], m)
        q = c.raw_hist(sel_units, K)
        D = c.draw_events(ne, p, centers, H0, S_REL, rng)
        fit = c.estimate_fit(D, q, centers, S_REL)
        if not fit["ok"]:
            prim_fail += 1
            recs["Hhat"].append(np.nan); recs["ok"].append(False); recs["V_event"].append(np.nan)
            for k in ("V_diag", "V_block", "V_block_true", "V_jk", "V_boot", "V_boot_raw"):
                recs[k].append(np.nan)
            for k in ("fail_diag", "fail_block", "fail_jk", "fail_boot"):
                recs[k].append(True)
            recs["subfit_fail_jk"].append(True); recs["subfit_fail_boot"].append(True)
            continue
        n_ok += 1
        Hhat = fit["H"]; phi = fit["phi"]; Vev = fit["V_event"]
        recs["Hhat"].append(Hhat); recs["ok"].append(True); recs["V_event"].append(Vev)
        # diagonal Bernoulli: sum over selected units of (1-pi) phi^2/(pi^2 N^2)
        t0 = time.time()
        phic = phi[bins[sel_clusters]]
        phi_unit = np.repeat(phic, m)  # m identical unit influences per selected cluster
        V_diag = float(np.sum((1.0 - PI) * phi_unit ** 2 / (PI ** 2 * N ** 2)))
        t_diag += time.time() - t0
        # whole-block FPC, estimated phi at qhat
        t0 = time.time()
        phic = phi[bins[sel_clusters]]
        V_block = float(FPC * np.var(phic, ddof=1) / M_SELECT)
        phic_true = phi_true[bins[sel_clusters]]
        V_block_true = float(FPC * np.var(phic_true, ddof=1) / M_SELECT)
        t_block += time.time() - t0
        recs["V_diag"].append(V_diag); recs["V_block"].append(V_block)
        recs["V_block_true"].append(V_block_true)
        recs["fail_diag"].append(False); recs["fail_block"].append(False)
        # jackknife delete-one-cluster
        t0 = time.time()
        Hj = []; jk_bad = 0
        for j in range(M_SELECT):
            keep = np.ones(M_SELECT, dtype=bool); keep[j] = False
            qj = c.raw_hist(np.repeat(bins[sel_clusters[keep]], m), K)
            fj = c.estimate_fit(D, qj, centers, S_REL, H_init=Hhat)
            if not fj["ok"]:
                jk_bad += 1
            else:
                Hj.append(fj["H"])
        t_jk += time.time() - t0
        recs["subfit_fail_jk"].append(jk_bad > 0)
        if jk_bad == 0 and len(Hj) == M_SELECT:
            Hj = np.array(Hj); meanj = Hj.mean()
            V_jk = float(FPC * (M_SELECT - 1.0) / M_SELECT * np.sum((Hj - meanj) ** 2))
            recs["V_jk"].append(V_jk); recs["fail_jk"].append(False)
        else:
            recs["V_jk"].append(np.nan); recs["fail_jk"].append(True)
            n_jk_fail_reps += 1
        # cluster bootstrap
        t0 = time.time()
        Hb = []; boot_bad = 0
        for b in range(B):
            idx = rng.integers(0, M_SELECT, size=M_SELECT)
            qb = c.raw_hist(np.repeat(bins[sel_clusters[idx]], m), K)
            fb = c.estimate_fit(D, qb, centers, S_REL, H_init=Hhat)
            if not fb["ok"]:
                boot_bad += 1
            else:
                Hb.append(fb["H"])
        t_boot += time.time() - t0
        recs["subfit_fail_boot"].append(boot_bad > 0)
        if boot_bad == 0 and len(Hb) == B:
            Hb = np.array(Hb)
            V_boot_raw = float(np.var(Hb, ddof=1))
            V_boot = float(FPC * V_boot_raw)
            recs["V_boot"].append(V_boot); recs["V_boot_raw"].append(V_boot_raw)
            recs["fail_boot"].append(False)
        else:
            recs["V_boot"].append(np.nan); recs["V_boot_raw"].append(np.nan)
            recs["fail_boot"].append(True)
            n_boot_fail_reps += 1
        if (r + 1) % 20 == 0:
            print(f"  m={m} rep {r+1}/{R} n_ok={n_ok}", flush=True)

    Harr = np.array(recs["Hhat"], float)
    okarr = np.array(recs["ok"], bool)
    emp_var = float(np.var(Harr[okarr], ddof=1)) if np.sum(okarr) > 1 else float("nan")
    emp_sd = float(np.sqrt(emp_var)) if np.isfinite(emp_var) else float("nan")
    methods = {
        "diagonal": ("V_diag", "fail_diag", t_diag / max(1, R)),
        "whole_block": ("V_block", "fail_block", t_block / max(1, R)),
        "whole_block_true_phi": ("V_block_true", "fail_block", t_block / max(1, R)),
        "cluster_jackknife": ("V_jk", "fail_jk", t_jk / max(1, R)),
        "cluster_bootstrap_fpc": ("V_boot", "fail_boot", t_boot / max(1, R)),
        "cluster_bootstrap_raw": ("V_boot_raw", "fail_boot", t_boot / max(1, R)),
    }
    rows = []
    for name, (vk, fk, time_rep) in methods.items():
        Vest = np.array(recs[vk], float)
        fail = np.array(recs[fk], bool) | (~okarr)
        if name.endswith("_true_phi"):
            fail = ~okarr  # benchmark only, uses same fit success
        good_est = okarr & np.isfinite(Vest) & np.isfinite(recs["V_event"] if False else np.nan) if False else okarr & np.isfinite(Vest) & np.isfinite(np.array(recs["V_event"], float))
        meanV = float(np.nanmean(Vest[good_est])) if np.any(good_est) else float("nan")
        total_est = Vest + np.array(recs["V_event"], float)
        total_good = okarr & np.isfinite(total_est)
        # unconditional coverage: failures are misses
        cov_uncond = np.zeros(R, dtype=bool)
        z = ZCRIT * np.sqrt(np.maximum(total_est[total_good], 0.0))
        cov_uncond[np.where(total_good)[0]] = np.abs(Harr[total_good] - H0) <= z
        cov_u = float(np.mean(cov_uncond))
        cond_idx = np.where(total_good)[0]
        cov_c = float(np.mean(np.abs(Harr[cond_idx] - H0) <= ZCRIT * np.sqrt(total_est[cond_idx]))) if len(cond_idx) else float("nan")
        rows.append({
            "m": m, "M_clusters": M_CLUSTERS, "m_selected": M_SELECT, "N_p": N,
            "pi": PI, "n_e": ne, "R": R, "B": B, "method": name,
            "n_primary_ok": int(np.sum(okarr)), "primary_fail_rate": float(prim_fail / R),
            "n_method_fail": int(np.sum(fail)), "method_fail_rate": float(np.mean(fail)),
            "bias_Hhat": float(np.nanmean(Harr) - H0) if n_ok else float("nan"),
            "emp_var_Hhat": emp_var, "emp_sd_Hhat": emp_sd,
            "mean_V_est": meanV, "variance_estimator_bias": meanV - emp_var if np.isfinite(meanV) else float("nan"),
            "sd_ratio": float(np.sqrt(meanV / emp_var)) if np.isfinite(meanV) and emp_var > 0 else float("nan"),
            "var_ratio": float(meanV / emp_var) if np.isfinite(meanV) and emp_var > 0 else float("nan"),
            "coverage_unconditional": cov_u, "coverage_conditional": cov_c,
            "mcse_coverage_uncond": float(np.sqrt(max(cov_u * (1 - cov_u), 1e-12) / R)),
            "mean_total_var_est": float(np.nanmean(total_est[total_good])) if np.any(total_good) else float("nan"),
            "time_per_rep_s_method": float(time_rep),
            "note": "V_event added for total intervals; whole_block_true_phi is an oracle benchmark not implementable in practice."})
    cost = {"m": m, "R": R, "B": B, "ne": ne, "total_seconds_est": None,
            "jackknife_subfit_fail_reps": n_jk_fail_reps, "bootstrap_subfit_fail_reps": n_boot_fail_reps}
    return rows, cost


def write_csv(path, rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys: keys.append(k)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader()
        for r in rows: w.writerow(r)


def main():
    start = time.time()
    os.makedirs(OUT, exist_ok=True)
    # main m=4
    t0 = time.time()
    rows_main, _ = run_cluster(4, R_MAIN, B_MAIN, SEED_MAIN)
    elapsed_main = time.time() - t0
    rows_sens = []
    for i, m in enumerate(M_VALUES):
        if m == 4:
            # main already has larger R; run independent sensitivity for m=4 too? reuse main rows flagged
            for r in rows_main:
                rr = dict(r); rr["sensitivity_coarse"] = False
                rows_sens.append(rr)
            continue
        t0 = time.time()
        rows, _ = run_cluster(m, R_SENS, B_SENS, SEED_SENS + i)
        for r in rows: r["sensitivity_coarse"] = True
        rows_sens += rows
        print("done sensitivity m", m, "elapsed", time.time() - t0, flush=True)
    write_csv(os.path.join(OUT, "stage5_main.csv"), rows_main)
    write_csv(os.path.join(OUT, "stage5_cluster_size_sensitivity.csv"), rows_sens)
    summary = {"experiment": "Stage V clustered-design estimator comparison",
               "seed_main": SEED_MAIN, "seed_sensitivity": SEED_SENS,
               "H0": H0, "s_rel": S_REL, "K": K, "M_clusters": M_CLUSTERS,
               "m_selected": M_SELECT, "pi": PI, "ne": NE,
               "R_main": R_MAIN, "B_main": B_MAIN, "R_sens": R_SENS, "B_sens": B_SENS,
               "m_values": M_VALUES, "RNG": "numpy default_rng(PCG64)",
               "root_tolerances": {"xtol": 1e-10, "score_tol": 1e-9},
               "failure_rule": "primary fit failure fails every method; any failed jackknife delete-one or bootstrap resample fails that method's variance and is an unconditional coverage miss. Failures are never discarded.",
               "elapsed_main_s": elapsed_main, "total_elapsed_s": time.time() - start,
               "notes": ["Whole-block and cluster methods depend on cluster-level q only; invariant to m at fixed cluster selection. Diagonal Bernoulli variance scales as 1/m relative to the block variance (clustering ignored).", "coverage_unconditional counts failed fits as misses; coverage_conditional is also shown and must not be substituted for unconditional coverage."]}
    with open(os.path.join(OUT, "stage5_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print("STAGE5 DONE elapsed", time.time() - start, "main", elapsed_main, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())

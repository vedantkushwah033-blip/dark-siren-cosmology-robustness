"""Stage IV: expanded N_p x n_e experiment for catalogue vs event uncertainty.

Uses only the independent core.py implementation.  Catalogue draws are fixed
within each N cell; nested event prefixes (ne increasing) reuse the same event
draw for a catalogue draw.  Failures are retained and counted as misses.
Run: python -B stage4_scaling.py > ../results/stage4_stdout.txt 2>&1
"""
from __future__ import annotations
import csv, json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core as c

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "results"))
H0, S_REL, K = 70.0, 0.15, 32
SEED_MAIN = 2026122904
SEED_PI = 2026122914
SEED_DIST = 2026122924
NQ_ORACLE = 64
ZCRIT = 1.959963984540054
NS_LIST = [400, 800, 1600, 3200, 6400]
NE_LIST = [100, 300, 1000, 3000, 10000]
PI_MAIN = 0.4
R_MAIN = 300
R_SUB = 200
N_SENS = 1600
PI_LEVELS = [0.1, 0.2, 0.4, 0.7, 1.0]
DIST_SPECS = [("baseline_beta2_5", 2.0, 5.0), ("lowz_beta1_3", 1.0, 3.0),
              ("uniform_beta1_1", 1.0, 1.0), ("highz_beta5_2", 5.0, 2.0)]


def run_cell(N, pi, R, seed, edges_p, p, centers, nq=NQ_ORACLE, ne_list=NE_LIST,
             max_events=10000):
    rng = np.random.default_rng(seed)
    Dpop, wtpop = c.population_measure(p, centers, H0, S_REL, nq=nq)
    parent = c.fixed_parent_bins(N, K)
    Hstar = np.empty(R); Hhat = np.full((R, len(ne_list)), np.nan)
    ok = np.zeros((R, len(ne_list)), dtype=bool)
    Vev = np.full((R, len(ne_list)), np.nan)
    Vcd = np.full((R, len(ne_list)), np.nan)
    fail_method = {}
    t0 = time.time()
    for r in range(R):
        sel = parent[rng.random(N) < pi]
        if len(sel) < 2:
            Hstar[r] = np.nan
            fail_method["empty_catalogue"] = fail_method.get("empty_catalogue", 0) + 1
            continue
        q = c.raw_hist(sel, K)
        hs = c.pseudo_true(q, centers, S_REL, Dpop, wtpop, H0=H0)
        Hstar[r] = hs
        if len(ne_list) > 0:
            D = c.draw_events(max_events, p, centers, H0, S_REL, rng)
            for j, ne in enumerate(ne_list):
                fit = c.estimate_fit(D[:ne], q, centers, S_REL)
                if fit["ok"]:
                    ok[r, j] = True
                    Hhat[r, j] = fit["H"]; Vev[r, j] = fit["V_event"]
                    phi = fit["phi"]
                    Vcd[r, j] = float(np.sum(q * phi * phi) * (1.0 - pi) / (pi * N))
                else:
                    m = fit.get("method", "unknown")
                    fail_method[m] = fail_method.get(m, 0) + 1
    rows = []
    for j, ne in enumerate(ne_list):
        good = ok[:, j]
        nfail = int(R - np.sum(good))
        emp_var = float(np.nanvar(Hhat[:, j], ddof=1)) if np.sum(good) > 1 else float("nan")
        mean_vtot_est = float(np.nanmean(Vcd[:, j] + Vev[:, j])) if np.any(good) else float("nan")
        cov_event = float(np.mean(np.abs(Hhat[good, j] - H0) <= ZCRIT * np.sqrt(Vev[good, j]))) if np.any(good) else float("nan")
        # unconditional coverage: failure counted as miss
        cov_event_uncond = float(np.sum(good & (np.abs(np.nan_to_num(Hhat[:, j], nan=1e9) - H0) <= ZCRIT * np.sqrt(np.nan_to_num(Vev[:, j], nan=1e9)))) / R)
        cov_design_uncond = float(np.sum(good & (np.abs(np.nan_to_num(Hhat[:, j], nan=1e9) - H0) <= ZCRIT * np.sqrt(np.nan_to_num(Vcd[:, j] + Vev[:, j], nan=1e9)))) / R)
        rows.append({"N_p": N, "pi": pi, "n_e": ne, "R": R, "n_ok": int(np.sum(good)), "n_fail": nfail,
                     "fail_rate": nfail / R, "H0": H0,
                     "mean_Hhat": float(np.nanmean(Hhat[:, j])) if np.any(good) else float("nan"),
                     "bias": float(np.nanmean(Hhat[:, j]) - H0) if np.any(good) else float("nan"),
                     "emp_var_total": emp_var,
                     "mean_V_event": float(np.nanmean(Vev[:, j])) if np.any(good) else float("nan"),
                     "mean_V_cat_diag": float(np.nanmean(Vcd[:, j])) if np.any(good) else float("nan"),
                     "mean_V_total_est": mean_vtot_est,
                     "var_ratio_total": mean_vtot_est / emp_var if emp_var and np.isfinite(emp_var) and emp_var > 0 else float("nan"),
                     "coverage_event_uncond": cov_event_uncond,
                     "coverage_design_uncond": cov_design_uncond,
                     "coverage_event_cond": cov_event,
                     "mcse_var_rel": float(np.sqrt(2.0 / max(1, np.sum(good) - 1))) if np.sum(good) > 1 else float("nan"),
                     "mcse_cov_uncond": float(np.sqrt(max(cov_design_uncond * (1 - cov_design_uncond), 1e-12) / R))})
    # catalogue-only summary
    cat = {"N_p": N, "pi": pi, "R": R, "n_ok": int(np.sum(np.isfinite(Hstar))),
           "Hstar_mean": float(np.nanmean(Hstar)), "Hstar_bias": float(np.nanmean(Hstar) - H0),
           "Hstar_emp_var": float(np.nanvar(Hstar, ddof=1)),
           "Hstar_emp_sd": float(np.nanstd(Hstar, ddof=1)),
           "Hstar_mcse_var_rel": float(np.sqrt(2.0 / max(1, np.sum(np.isfinite(Hstar)) - 1))),
           "oracle_var_Theory_linearized": float(np.sum(p * (1 - pi) / pi * c.population_stats(H0, p, centers, S_REL, Dpop, wtpop)["phi"] ** 2) / N),
           "fail_methods": fail_method, "elapsed_s": time.time() - t0}
    return rows, cat, {"Hstar": Hstar, "Hhat": Hhat, "ok": ok, "Vev": Vev, "Vcd": Vcd}


def crossing_bootstrap(arr, ne_list, R, nboot=2000, seed=1):
    """Bootstrap over catalogues (same indices across nested ne) for crossing ne*.

    Uses empirical Var(H*) as Vcat and (Var(Hhat)-Var(H*)) * ne as event tau^2.
    """
    rng = np.random.default_rng(seed)
    Hstar, Hhat, ok = arr["Hstar"], arr["Hhat"], arr["ok"]
    out = {}
    R = len(Hstar)
    valid_star = np.isfinite(Hstar)
    if np.sum(valid_star) < 5:
        return out
    index_ok = np.arange(R)
    # only use rep rows where catalogue valid and at least some fits; mask non-ok fits to NaN per ne
    Hs = Hstar.copy()
    vals = {ne: [] for ne in ne_list}
    taus = []
    for b in range(nboot):
        idx = rng.integers(0, R, size=R)
        hb = Hs[idx]
        vcat = np.nanvar(hb, ddof=1)
        if not np.isfinite(vcat) or vcat <= 0:
            continue
        # event variance at each ne from total empirical var minus vcat
        evvars = []
        for j, ne in enumerate(ne_list):
            hh = Hhat[idx, j]
            hh = hh[np.isfinite(hh)]
            if len(hh) < 5:
                evvars.append(np.nan); continue
            vtot = np.var(hh, ddof=1)
            evvars.append(vtot - vcat)
        evvars = np.array(evvars)
        if not np.all(np.isfinite(evvars)):
            continue
        # tau2 from median over ne of evvar*ne (positive part)
        tau2 = float(np.median(np.maximum(evvars, 0.0) * np.array(ne_list)))
        if not np.isfinite(tau2) or tau2 <= 0:
            continue
        taus.append(tau2)
        vals_cross = tau2 / vcat
        for ne in ne_list:
            vals[ne].append(evvars[ne_list.index(ne)] * ne)
    out["crossing_ne_boot"] = vals_cross  # unused; filled below
    return taus, vals, np.array(taus)


def main():
    start = time.time()
    os.makedirs(OUT, exist_ok=True)
    # ---------------- main grid ----------------
    edges, p, centers = c.make_grid(K)
    Dpop, wtpop = c.population_measure(p, centers, H0, S_REL, nq=NQ_ORACLE)
    all_rows = []; cat_rows = []; crossings = []
    for i, N in enumerate(NS_LIST):
        seed = SEED_MAIN + i
        rows, cat, arr = run_cell(N, PI_MAIN, R_MAIN, seed, edges, p, centers, ne_list=NE_LIST)
        all_rows += rows; cat_rows.append(cat)
        # bootstrap crossing interval for this N using replicate arrays
        rngb = np.random.default_rng(SEED_MAIN + 100 + i)
        vcat_emp = np.nanvar(arr["Hstar"], ddof=1)
        tau2_hat = None
        evs = []
        for j, ne in enumerate(NE_LIST):
            hh = arr["Hhat"][:, j]
            hh = hh[np.isfinite(hh)]
            ev = (np.var(hh, ddof=1) - vcat_emp) if len(hh) > 2 else np.nan
            evs.append(ev)
        evs = np.array(evs)
        tau2_hat = float(np.median(np.maximum(evs, 0.0) * np.array(NE_LIST)))
        ne_star = tau2_hat / vcat_emp if vcat_emp > 0 else float("nan")
        boot = []
        for b in range(2000):
            idx = rngb.integers(0, R_MAIN, size=R_MAIN)
            hb = arr["Hstar"][idx]
            vc = np.nanvar(hb, ddof=1)
            if not np.isfinite(vc) or vc <= 0:
                continue
            evb = []
            val = True
            for j, ne in enumerate(NE_LIST):
                hh = arr["Hhat"][idx, j]
                hh = hh[np.isfinite(hh)]
                if len(hh) < 5:
                    val = False; break
                evb.append((np.var(hh, ddof=1) - vc) * ne)
            if not val: continue
            tau = float(np.median(np.maximum(evb, 0.0)))
            if tau > 0:
                boot.append(tau / vc)
        boot = np.array(boot)
        catv = cat["Hstar_emp_var"]
        crossings.append({"N_p": N, "pi": PI_MAIN, "R": R_MAIN,
                          "Vcat_emp_Hstar": vcat_emp, "Vcat_oracle": cat["oracle_var_Theory_linearized"],
                          "tau2_event_plug": tau2_hat, "ne_star_est": ne_star,
                          "ne_star_boot_median": float(np.median(boot)) if len(boot) else float("nan"),
                          "ne_star_boot_lo95": float(np.percentile(boot, 2.5)) if len(boot) else float("nan"),
                          "ne_star_boot_hi95": float(np.percentile(boot, 97.5)) if len(boot) else float("nan"),
                          "ne_star_boot_sd": float(np.std(boot, ddof=1)) if len(boot) > 1 else float("nan"),
                          "n_boot_valid": int(len(boot))})
        print("done N", N, "cat", cat, "cross", crossings[-1], flush=True)
    # scaling fits: log empirical Hstar var vs log N, log SD vs log N
    Ns = np.array([r["N_p"] for r in cat_rows], float)
    vs = np.array([r["Hstar_emp_var"] for r in cat_rows], float)
    sds = np.sqrt(vs)
    slope_var = float(np.polyfit(np.log(Ns), np.log(vs), 1)[0])
    slope_sd = float(np.polyfit(np.log(Ns), np.log(sds), 1)[0])
    # OLS SE
    x = np.log(Ns); y = np.log(vs); n = len(x)
    resid = y - np.polyval(np.polyfit(x, y, 1), x)
    se_slope = float(np.sqrt(np.sum(resid ** 2) / (n - 2) / np.sum((x - x.mean()) ** 2)))
    scaling = {"N_values": NS_LIST, "slope_logVar_vs_logN": slope_var, "slope_se": se_slope,
               "slope_logSD_vs_logN": slope_sd, "expected_var_slope": -1.0, "expected_sd_slope": -0.5,
               "N_times_Vcat_emp": [float(N * v) for N, v in zip(Ns, vs)],
               "N_times_Vcat_oracle": [float(r["N_p"] * r["oracle_var_Theory_linearized"]) for r in cat_rows],
               "note": "OLS of log empirical Hstar variance on log N; variance and SD slopes reported separately."}
    # ---------------- completeness sensitivity ----------------
    pi_rows = []; pi_cross = []
    for j, pi in enumerate(PI_LEVELS):
        rows, cat, arr = run_cell(N_SENS, pi, R_SUB, SEED_PI + j, edges, p, centers, ne_list=NE_LIST,
                                  max_events=10000)
        pi_rows += rows
        vc = cat["Hstar_emp_var"]
        evs = []
        for jj, ne in enumerate(NE_LIST):
            hh = arr["Hhat"][:, jj]; hh = hh[np.isfinite(hh)]
            evs.append((np.var(hh, ddof=1) - vc) if len(hh) > 2 else np.nan)
        evs = np.array(evs, float)
        tau2 = float(np.median(np.maximum(evs, 0.0) * np.array(NE_LIST)))
        pi_cross.append({"N_p": N_SENS, "pi": pi, "R": R_SUB, "Vcat_emp": vc,
                         "Vcat_oracle": cat["oracle_var_Theory_linearized"],
                         "tau2_event_plug": tau2,
                         "ne_star_est": tau2 / vc if pi < 1 else float("inf"),
                         "note": "pi=1 has zero catalogue variance; crossing undefined/infinite."})
        print("done pi", pi, pi_cross[-1], flush=True)
    # ---------------- galaxy distribution sensitivity ----------------
    dist_rows = []; dist_cross = []; dist_cat = []
    for j, (name, a, b) in enumerate(DIST_SPECS):
        ed, pp, cc = c.make_grid(K, zmax=0.5, a=a, b=b)
        rows, cat, arr = run_cell(N_SENS, PI_MAIN, R_SUB, SEED_DIST + j, ed, pp, cc, ne_list=NE_LIST,
                                  max_events=10000)
        for r in rows: r["distribution"] = name
        cat["distribution"] = name
        dist_rows += rows; dist_cat.append(cat)
        vc = cat["Hstar_emp_var"]
        evs = []
        for jj, ne in enumerate(NE_LIST):
            hh = arr["Hhat"][:, jj]; hh = hh[np.isfinite(hh)]
            evs.append((np.var(hh, ddof=1) - vc) if len(hh) > 2 else np.nan)
        evs = np.array(evs, float)
        tau2 = float(np.median(np.maximum(evs, 0.0) * np.array(NE_LIST)))
        dist_cross.append({"distribution": name, "a": a, "b": b, "N_p": N_SENS, "pi": PI_MAIN,
                           "R": R_SUB, "Vcat_emp": vc, "Vcat_oracle": cat["oracle_var_Theory_linearized"],
                           "Vcat_oracle_ND": float(N_SENS * cat["oracle_var_Theory_linearized"]),
                           "tau2_event_plug": tau2, "ne_star_est": tau2 / vc if vc > 0 else float("nan")})
        print("done dist", name, dist_cross[-1], flush=True)

    def write_csv(path, rows):
        if not rows: return
        keys = []
        for r in rows:
            for k in r:
                if k not in keys: keys.append(k)
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            for r in rows: w.writerow(r)

    write_csv(os.path.join(OUT, "stage4_grid.csv"), all_rows)
    write_csv(os.path.join(OUT, "stage4_completeness.csv"), pi_rows)
    write_csv(os.path.join(OUT, "stage4_distribution.csv"), dist_rows)
    summary = {"experiment": "Stage IV expanded Np x ne scaling",
               "seed_main": SEED_MAIN, "seed_pi": SEED_PI, "seed_dist": SEED_DIST,
               "nq_oracle": NQ_ORACLE, "H0": H0, "s_rel": S_REL, "K": K,
               "root_tolerances": {"xtol": 1e-10, "score_tol": 1e-9, "H_bracket": [15.0, 250.0]},
               "R_main": R_MAIN, "R_sensitivity": R_SUB, "N_list": NS_LIST, "ne_list": NE_LIST,
               "pi_main": PI_MAIN, "replication_justification":
                   "R=300 main: MCSE of variance about sqrt(2/299)=8.2% of the variance and MCSE of coverage about 0.029 at p=0.5; R=200 sensitivity: 10.1% and 0.035. Crossing CIs use 2000 bootstrap resamples over whole catalogue replicates.",
               "catalogue_rows": cat_rows, "crossings": crossings, "scaling": scaling,
               "completeness_cross": pi_cross, "distribution_cross": dist_cross,
               "distribution_catalogue": dist_cat,
               "total_elapsed_s": time.time() - start}
    with open(os.path.join(OUT, "stage4_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print("ALL DONE elapsed", time.time() - start, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())

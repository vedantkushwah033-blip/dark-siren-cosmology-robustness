"""Nonlinear dark-siren cluster simulation: variance estimators vs Var(H*(qhat)).

Design: M=256 clusters, K=16 equal-probability bins, 16 clusters per bin.
Clusters are pure (all units in one bin) or mixed (units split between the
cluster bin and its neighbour). SRS of m_c clusters (f=0.25 or 0.5); each
selected cluster contributes m galaxies. n_e=300 events, H0=70, s_rel=0.15.
Records empirical Var(H*(qhat)), empirical Var(Hhat), mean V_event, and
catalogue variance estimators: diagonal HT, cluster HT linearisation,
cluster jackknife, cluster bootstrap (FPC). Also coverage of total intervals
with z and t critical values.
"""
from __future__ import annotations
import csv, json, os, sys, time
import numpy as np
from statistics import NormalDist

HERE = os.path.dirname(os.path.abspath(__file__))
P1 = os.path.join(os.path.dirname(os.path.dirname(HERE)), "FREEBUFF_DARK_SIREN_COMPLETION")
sys.path.insert(0, os.path.join(P1, "06_SIMULATIONS", "source_code"))
import core as c

H0, S_REL, K, M, NE = 70.0, 0.15, 16, 256, 300
Z = 1.959963984540054
R, B = 60, 15
SEED = 20270103


def tcrit(df):
    from scipy.stats import t
    return float(t.ppf(0.975, df))


def run(m, f=0.25, mixed=False, seed=SEED, R=R, B=B):
    rng = np.random.default_rng(seed)
    edges, p, centers = c.make_grid(K)
    Dpop, wtpop = c.population_measure(p, centers, H0, S_REL, nq=48)
    cluster_bin = np.repeat(np.arange(K), M // K)  # 16 clusters per bin
    m_c = int(round(f * M))
    N = M * m
    recs = []
    for r in range(R):
        sel = rng.choice(M, size=m_c, replace=False)
        if not mixed:
            unit_bins = np.repeat(cluster_bin[sel], m)
        else:
            # each cluster: 50% base bin, 50% neighbour bin (cyclic)
            unit_bins = []
            for cc in sel:
                b = cluster_bin[cc]
                u = rng.random(m) < 0.5
                unit_bins.extend(np.where(u, b, (b + 1) % K))
            unit_bins = np.array(unit_bins)
        qhat = c.raw_hist(unit_bins, K)
        Hstar = c.pseudo_true(qhat, centers, S_REL, Dpop, wtpop, H0=H0)
        D = c.draw_events(NE, p, centers, H0, S_REL, rng)
        fit = c.estimate_fit(D, qhat, centers, S_REL, H_init=H0)
        if not fit["ok"] or not np.isfinite(Hstar):
            continue
        Hhat, Vev, phi = fit["H"], fit["V_event"], fit["phi"]
        # diagonal unit HT (N denominator; unit inclusion prob = f)
        phi_unit = phi[unit_bins]
        V_diag = float(np.sum((1 - f) * phi_unit ** 2 / (f ** 2 * N ** 2)))
        # cluster HT: influence of cluster-level qhat
        # qhat = average over selected clusters of cluster bin histogram
        phi_cl = phi[cluster_bin[sel]] if not mixed else phi[unit_bins].reshape(m_c, m).mean(axis=1)
        V_cl = float((1 - f) * np.var(phi_cl, ddof=1) / m_c)
        # jackknife delete-one-cluster
        Hj = []
        ok_jk = True
        for j in range(m_c):
            keep = np.ones(m_c, dtype=bool); keep[j] = False
            sel_k = sel[keep]
            if not mixed:
                ub = np.repeat(cluster_bin[sel_k], m)
            else:
                # reconstruct kept unit bins by slicing (rebuild from fixed rep unit list)
                ub = unit_bins.reshape(m_c, m)[keep].ravel()
            qj = c.raw_hist(ub, K)
            fj = c.estimate_fit(D, qj, centers, S_REL, H_init=Hhat)
            if not fj["ok"]:
                ok_jk = False; break
            Hj.append(fj["H"])
        if ok_jk:
            Hj = np.array(Hj)
            V_jk = float((1 - f) * (m_c - 1) / m_c * np.sum((Hj - Hj.mean()) ** 2))
        else:
            V_jk = np.nan
        # cluster bootstrap
        Hb = []
        for _ in range(B):
            idx = rng.integers(0, m_c, size=m_c)
            if not mixed:
                ub = np.repeat(cluster_bin[sel[idx]], m)
            else:
                ub = unit_bins.reshape(m_c, m)[idx].ravel()
            qb = c.raw_hist(ub, K)
            fb = c.estimate_fit(D, qb, centers, S_REL, H_init=Hhat)
            if fb["ok"]:
                Hb.append(fb["H"])
        V_boot = float((1 - f) * np.var(Hb, ddof=1)) if len(Hb) >= 2 else np.nan
        recs.append({"Hhat": Hhat, "Hstar": Hstar, "V_event": Vev,
                     "V_diag": V_diag, "V_cluster": V_cl, "V_jk": V_jk, "V_boot": V_boot,
                     "ok_jk": ok_jk, "n_boot": len(Hb)})
        if (r + 1) % 20 == 0:
            print(f" m={m} f={f} mixed={mixed} rep {r+1}/{R}", flush=True)
    df = {k: np.array([x[k] for x in recs], float) for k in
          ("Hhat", "Hstar", "V_event", "V_diag", "V_cluster", "V_jk", "V_boot")}
    emp_tot = float(np.var(df["Hhat"], ddof=1))
    emp_cat = float(np.var(df["Hstar"], ddof=1))
    mean_v_event = float(np.mean(df["V_event"]))
    tc = tcrit(m_c - 1)
    out = {"m": m, "M": M, "K": K, "m_c": m_c, "f": f, "mixed": mixed,
           "R": len(recs), "B": B, "N": N, "n_e": NE,
           "bias_Hhat": float(np.mean(df["Hhat"]) - H0),
           "bias_Hstar": float(np.mean(df["Hstar"]) - H0),
           "emp_var_total": emp_tot, "emp_var_catalogue": emp_cat,
           "mean_V_event": mean_v_event,
           "emp_cat_plus_event": emp_cat + mean_v_event,
           "ratio_total_to_sum": emp_tot / (emp_cat + mean_v_event),
           "mean_V_cat_est": {k: float(np.nanmean(df[k])) for k in ("V_diag", "V_cluster", "V_jk", "V_boot")},
           "ratio_to_catalogue_var": {k: float(np.nanmean(df[k]) / emp_cat) for k in ("V_diag", "V_cluster", "V_jk", "V_boot")},
           "jk_fail_rate": float(np.mean(~np.isfinite(df["V_jk"]))),
           }
    for name, vk in [("diag", "V_diag"), ("cluster", "V_cluster"), ("jk", "V_jk"), ("boot", "V_boot")]:
        V = df[vk] + df["V_event"]
        ok = np.isfinite(V)
        out[f"cov_z_total_{name}"] = float(np.mean(np.abs(df["Hhat"][ok] - H0) <= Z * np.sqrt(V[ok]))) if ok.any() else float("nan")
        out[f"cov_t_total_{name}"] = float(np.mean(np.abs(df["Hhat"][ok] - H0) <= tc * np.sqrt(V[ok]))) if ok.any() else float("nan")
    return out


def main():
    scenarios = [
        {"m": 2, "f": 0.25, "mixed": False, "seed": SEED + 1},
        {"m": 4, "f": 0.25, "mixed": False, "seed": SEED + 2},
        {"m": 8, "f": 0.25, "mixed": False, "seed": SEED + 3},
        {"m": 16, "f": 0.25, "mixed": False, "seed": SEED + 4},
        {"m": 8, "f": 0.5, "mixed": False, "seed": SEED + 5},
        {"m": 8, "f": 0.25, "mixed": True, "seed": SEED + 6},
    ]
    rows = []
    t0 = time.time()
    for sc in scenarios:
        print("scenario", sc, flush=True)
        row = run(sc["m"], sc["f"], sc["mixed"], seed=sc["seed"])
        rows.append(row)
    keys = list(rows[0].keys())
    with open(os.path.join(HERE, "sim_cluster_dark_siren_results.json"), "w") as fh:
        json.dump({"scenarios": rows, "elapsed_s": time.time() - t0,
                   "H0": H0, "s_rel": S_REL, "n_e": NE}, fh, indent=2)
    print("done elapsed", time.time() - t0)


if __name__ == "__main__":
    main()

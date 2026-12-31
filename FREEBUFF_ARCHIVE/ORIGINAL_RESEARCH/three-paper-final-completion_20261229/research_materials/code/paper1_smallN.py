"""Paper 1 follow-up: small-catalogue nonlinear bias scan.

Uses the independently verified Paper 1 mission core. It quantifies the
catalogue-only pseudo-true bias H*(q_hat)-H0 as a function of N_p, records
empty-bin frequency and compares empirical variance with the first-order
linearised design variance. No event fits are needed.
"""
from __future__ import annotations
import csv, json, os, sys, time
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "finite-catalogue-research", "mission_20261229", "code"))
import core as c

OUT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
H0, S_REL, K, PI = 70.0, 0.15, 32, 0.4
N_LIST = [160, 240, 320, 400, 480, 600, 800, 1600]
R = 1000
SEED = 2026122931
NQ = 40

def main():
    start = time.time()
    os.makedirs(OUT, exist_ok=True)
    edges, p, centers = c.make_grid(K)
    Dpop, wtpop = c.population_measure(p, centers, H0, S_REL, nq=NQ)
    phi = c.population_stats(H0, p, centers, S_REL, Dpop, wtpop)["phi"]
    vlin_unit = float(np.sum(p * (1 - PI) / PI * phi ** 2))
    rows = []
    for i, N in enumerate(N_LIST):
        rng = np.random.default_rng(SEED + i)
        parent = c.fixed_parent_bins(N, K)
        hs, occ, fail = [], [], 0
        for r in range(R):
            sel = parent[rng.random(N) < PI]
            if len(sel) < 2:
                fail += 1
                continue
            q = c.raw_hist(sel, K)
            h = c.pseudo_true(q, centers, S_REL, Dpop, wtpop, H0=H0, Hlo=20.0, Hhi=200.0)
            if not np.isfinite(h):
                fail += 1
                continue
            hs.append(h)
            occ.append(int(np.sum(q > 0)))
        a = np.asarray(hs, float)
        bias = float(a.mean() - H0)
        mcse = float(a.std(ddof=1) / np.sqrt(len(a)))
        rows.append({
            "N_p": N, "pi": PI, "R": R, "n_ok": int(len(a)), "n_fail": int(fail),
            "Hstar_mean": float(a.mean()), "bias_Hstar": bias, "mcse_bias": mcse,
            "z_bias": bias / mcse if mcse > 0 else float("nan"),
            "Hstar_var": float(a.var(ddof=1)), "Hstar_sd": float(a.std(ddof=1)),
            "mean_occupied_bins": float(np.mean(occ)), "prob_empty_bin": float(1.0 - np.mean(occ) / K),
            "oracle_Vcat_linearized": vlin_unit / N,
            "N_times_emp_var": N * float(a.var(ddof=1)),
            "N_times_oracle_var": vlin_unit,
            "elapsed_s": time.time() - start,
        })
        print(rows[-1], flush=True)
    with open(os.path.join(OUT, "paper1_smallN_summary.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    # Fit bias ~ a/N + b/N^2 on the small-N range
    Ns = np.array([r["N_p"] for r in rows], float)
    b = np.array([r["bias_Hstar"] for r in rows], float)
    small = Ns <= 800
    X = np.column_stack([np.ones(small.sum()), 1.0 / Ns[small], 1.0 / Ns[small] ** 2])
    coef, *_ = np.linalg.lstsq(X, b[small], rcond=None)
    meta = {"experiment": "Paper1 small-N nonlinear bias scan", "seed": SEED,
            "R": R, "N_list": N_LIST, "NQ": NQ, "K": K, "pi": PI, "H0": H0,
            "s_rel": S_REL, "bias_fit_smallN_a_over_N_plus_b_over_N2": [float(x) for x in coef],
            "total_elapsed_s": time.time() - start}
    with open(os.path.join(OUT, "paper1_smallN_meta.json"), "w") as fh:
        json.dump(meta, fh, indent=2)
    print("DONE", meta, flush=True)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())

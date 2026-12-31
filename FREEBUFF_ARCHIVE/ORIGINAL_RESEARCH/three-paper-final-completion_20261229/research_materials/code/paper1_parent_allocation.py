"""Paper 1 follow-up: test whether small-N bias depends on parent-bin allocation.

Compares the mission's deterministic fixed-quota parent bins (extra counts in
the first bins) with multinomial random parent bins at the same N and R.
"""
from __future__ import annotations
import csv, json, os, sys, time
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "finite-catalogue-research", "mission_20261229", "code"))
import core as c

OUT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
H0, S_REL, K, PI = 70.0, 0.15, 32, 0.4
N_LIST = [160, 240, 320, 400, 480, 600]
R = 400
SEED = 2026122935

def main():
    t0 = time.time()
    edges, p, centers = c.make_grid(K)
    Dpop, wtpop = c.population_measure(p, centers, H0, S_REL, nq=32)
    rows = []
    for iN, N in enumerate(N_LIST):
        for alloc in ["fixed_quota", "multinomial"]:
            rng = np.random.default_rng(SEED + 100 * iN + (0 if alloc == "fixed_quota" else 1))
            parent = c.fixed_parent_bins(N, K)
            hs = []
            for r in range(R):
                if alloc == "multinomial":
                    par = rng.choice(K, size=N, p=p)
                else:
                    par = parent
                sel = par[rng.random(N) < PI]
                if len(sel) < 2:
                    continue
                q = c.raw_hist(sel, K)
                h = c.pseudo_true(q, centers, S_REL, Dpop, wtpop, H0=H0, Hlo=20.0, Hhi=200.0)
                if np.isfinite(h):
                    hs.append(h)
            a = np.asarray(hs)
            bias = float(a.mean() - H0); mcse = float(a.std(ddof=1) / np.sqrt(len(a)))
            rows.append({"N_p": N, "allocation": alloc, "R": R, "n_ok": int(len(a)),
                         "Hstar_mean": float(a.mean()), "bias_Hstar": bias,
                         "mcse_bias": mcse, "z_bias": bias / mcse,
                         "Hstar_sd": float(a.std(ddof=1)), "N_mod_K": N % K})
            print(rows[-1], flush=True)
    with open(os.path.join(OUT, "paper1_parent_allocation.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    with open(os.path.join(OUT, "paper1_parent_allocation_meta.json"), "w") as fh:
        json.dump({"experiment": "Parent-bin allocation sensitivity", "seed": SEED,
                   "R": R, "N_list": N_LIST, "elapsed_s": time.time() - t0}, fh, indent=2)
    print("DONE", time.time() - t0, flush=True)

if __name__ == "__main__":
    main()

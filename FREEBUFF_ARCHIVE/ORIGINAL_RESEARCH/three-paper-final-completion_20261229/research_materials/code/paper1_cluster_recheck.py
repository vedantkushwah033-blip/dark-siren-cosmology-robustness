"""Paper 1 follow-up: higher-replicate clustered variance comparison.

Reuses the fixed Stage V implementation but with fresh seeds and more
replicates for m=4. It is a precision replication, not a new independent
implementation (Stage III verified the core independently).
"""
from __future__ import annotations
import csv, json, os, sys, time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "finite-catalogue-research", "mission_20261229", "code"))
import stage5_clustered as s5

OUT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))

def main():
    t0 = time.time()
    all_rows = []
    configs = [(4, 600, 50, 2026122932), (2, 300, 30, 2026122942), (8, 300, 30, 2026122952)]
    for m, R, B, seed in configs:
        rows, cost = s5.run_cluster(m, R, B, seed)
        for r in rows:
            r["recheck_seed"] = seed
        all_rows += rows
        print("done", m, R, B, "elapsed", time.time() - t0, flush=True)
    with open(os.path.join(OUT, "paper1_cluster_recheck.csv"), "w", newline="") as fh:
        keys = []
        for r in all_rows:
            for k in r:
                if k not in keys: keys.append(k)
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(all_rows)
    meta = {"experiment": "Paper1 higher-replicate cluster variance comparison",
            "configs": [{"m": m, "R": R, "B": B, "seed": seed} for m, R, B, seed in configs],
            "note": "Reuses Stage V implementation; precision replication only.",
            "total_elapsed_s": time.time() - t0}
    with open(os.path.join(OUT, "paper1_cluster_recheck_meta.json"), "w") as fh:
        json.dump(meta, fh, indent=2)
    print("DONE", meta, flush=True)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())

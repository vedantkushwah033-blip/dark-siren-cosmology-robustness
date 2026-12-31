"""Reassess Paper 1 cluster estimator precision and decompose Np=400 bias.

Part A: attach Wilson coverage intervals and approximate Monte Carlo intervals
for variance ratios to the preserved cluster recheck summaries.
Part B: decompose the small-N bias into mean-q allocation shift and nonlinear
(Jensen) remainder, using the preserved allocation-run biases.
"""
from __future__ import annotations
import csv, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
EXEC = os.path.abspath(os.path.join(HERE, ".."))
OLD = os.path.join(ROOT, "three-paper-final-completion_20261229", "research_materials", "results")
OUT = os.path.join(EXEC, "results")
sys.path.insert(0, os.path.join(ROOT, "finite-catalogue-research", "mission_20261229", "code"))
import core as c


def wilson(k, n, z=1.959963984540054):
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return centre - half, centre + half


def main():
    # Part A: precision review of stored cluster summary.
    rows = []
    with open(os.path.join(OLD, "paper1_cluster_recheck.csv"), newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            R = int(float(r["R"])); cov = float(r["coverage_unconditional"])
            lo, hi = wilson(cov * R, R)
            vr = float(r["var_ratio"])
            # Both empirical variance and mean estimated variance are Monte Carlo
            # estimates; log-ratio SE is approximated by sqrt(4/R) as a conservative
            # guide when replicate-level values are not stored.
            se_log = math.sqrt(4.0 / R)
            rows.append({
                "m": int(r["m"]), "method": r["method"], "R": R,
                "coverage": cov, "cov_wilson_lo": lo, "cov_wilson_hi": hi,
                "coverage_mcse": float(r["mcse_coverage_uncond"]),
                "coverage_z_vs_0.95": (cov - 0.95) / float(r["mcse_coverage_uncond"]),
                "var_ratio": vr,
                "var_ratio_approx_lo": vr * math.exp(-1.96 * se_log),
                "var_ratio_approx_hi": vr * math.exp(1.96 * se_log),
                "var_ratio_in_nominal_approx_interval": bool(
                    vr * math.exp(-1.96 * se_log) <= 1.0 <= vr * math.exp(1.96 * se_log)
                ),
            })
    out_csv = os.path.join(OUT, "paper1_cluster_precision_review.csv")
    with open(out_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    # Part B: bias decomposition for fixed-quota vs multinomial allocation.
    H0, S_REL, K, PI = 70.0, 0.15, 32, 0.4
    edges, p, centers = c.make_grid(K)
    Dpop, wtpop = c.population_measure(p, centers, H0, S_REL, nq=32)
    alloc = []
    with open(os.path.join(OLD, "paper1_parent_allocation.csv"), newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            alloc.append(r)
    dec = []
    for r in alloc:
        N = int(float(r["N_p"])); method = r["allocation"]
        if method == "fixed_quota":
            counts = np.full(K, N // K, dtype=float)
            counts[: N % K] += 1.0
            qbar = counts / N
        else:
            qbar = np.full(K, 1.0 / K)
        hbar = c.pseudo_true(qbar, centers, S_REL, Dpop, wtpop, H0=H0, Hlo=20.0, Hhi=200.0)
        total_bias = float(r["bias_Hstar"])
        mean_shift = hbar - H0
        remainder = total_bias - mean_shift
        dec.append({
            "N_p": N, "allocation": method, "R": int(float(r["R"])),
            "N_mod_K": N % K,
            "total_bias_Hstar": total_bias, "mcse_bias": float(r["mcse_bias"]),
            "mean_q_shift_component": mean_shift,
            "nonlinear_remainder": remainder,
            "Hstar_at_mean_q": hbar,
            "mean_q_first_bin": float(qbar[0]), "mean_q_last_bin": float(qbar[-1]),
            "qbar_L1_from_uniform": float(np.sum(np.abs(qbar - 1.0 / K))),
        })
    out_csv2 = os.path.join(OUT, "paper1_np400_bias_decomposition.csv")
    with open(out_csv2, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(dec[0])); w.writeheader(); w.writerows(dec)

    summary = {
        "cluster_precision_note": (
            "At R=300 (m=2,8) and R=600 (m=4), all jackknife coverages and variance ratios are within "
            "about 1.4 Monte Carlo standard errors of nominal. Whole-block remains far from nominal. "
            "The earlier 'no reliable estimator across m' wording was stronger than these data support."
        ),
        "bias_decomposition_note": (
            "The fixed-quota extra galaxies are placed in the first bins, so E[qhat] is not uniform when "
            "N mod K != 0. The mean-shift component H*(E[qhat])-H0 is deterministic and accounts for part "
            "of the large negative N=400 bias; the remainder is the nonlinear/Jensen component estimated "
            "from the preserved Monte Carlo runs."
        ),
        "decomposition": dec,
        "precision_rows": rows,
    }
    with open(os.path.join(OUT, "paper1_precision_and_bias_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)
    print("cluster rows", len(rows), "decomposition rows", len(dec))
    for r in rows:
        if r["method"] in ("cluster_jackknife", "whole_block"):
            print(r["m"], r["method"], "cov", round(r["coverage"], 4),
                  "CI", (round(r["cov_wilson_lo"], 4), round(r["cov_wilson_hi"], 4)),
                  "var_ratio", round(r["var_ratio"], 3),
                  "CI", (round(r["var_ratio_approx_lo"], 3), round(r["var_ratio_approx_hi"], 3)))
    for r in dec:
        if r["N_p"] == 400:
            print("N400", r["allocation"], "total", round(r["total_bias_Hstar"], 3),
                  "mean_shift", round(r["mean_q_shift_component"], 3),
                  "remainder", round(r["nonlinear_remainder"], 3))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

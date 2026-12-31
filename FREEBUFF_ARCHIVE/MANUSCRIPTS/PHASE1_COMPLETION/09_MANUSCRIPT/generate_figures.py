"""Generate the three manuscript figures from verified package outputs."""
from __future__ import annotations
import csv, json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
FIG = os.path.join(HERE, "figures")
os.makedirs(FIG, exist_ok=True)


def main():
    # Figure 1: Shapley attribution and 8 corners
    with open(os.path.join(ROOT, "03_H0_DISCREPANCY", "shapley_decomposition.json")) as fh:
        s = json.load(fh)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
    names = ["Host z (Z)", "Distribution (D)", "Flat weight (W)"]
    vals = [s["shapley"]["Z"], s["shapley"]["D"], s["shapley"]["W"]]
    ax1.barh(names, vals, color=["#4c72b0", "#dd8452", "#55a868"])
    ax1.axvline(0, color="k", lw=0.8)
    ax1.set_xlabel("Shapley contribution to H0 shift (km/s/Mpc)")
    ax1.set_title("Order-averaged attribution")
    for i, v in enumerate(vals):
        ax1.text(v + (2 if v >= 0 else -2), i, f"{v:.1f}", va="center",
                 ha="left" if v >= 0 else "right", fontsize=9)
    corners = s["corners"]
    order = ["Z0D0W0", "Z0D0W1", "Z0D1W0", "Z0D1W1", "Z1D0W0", "Z1D0W1", "Z1D1W0", "Z1D1W1"]
    labels = ["PE,pt,raw", "PE,pt,flat", "PE,dist,raw", "PE,dist,flat",
              "host,pt,raw", "host,pt,flat", "host,dist,raw", "host,dist,flat"]
    ax2.bar(range(8), [corners[k] for k in order], color="#8172b3")
    ax2.set_xticks(range(8)); ax2.set_xticklabels(labels, rotation=45, ha="right", fontsize=7)
    ax2.set_ylabel("H0 median (km/s/Mpc)")
    ax2.set_title("All 2x2x2 specification corners")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig1_h0_attribution.png"), dpi=150)
    plt.close(fig)

    # Figure 2: contamination bounds
    with open(os.path.join(ROOT, "05_MATHEMATICAL_RESULTS", "partial_identification_bounds.csv")) as fh:
        rows = list(csv.DictReader(fh))
    d = np.array([float(r["delta_max"]) for r in rows])
    lo = np.array([float(r["H0_low_at_median_dL"]) for r in rows])
    hi = np.array([float(r["H0_high_at_median_dL"]) for r in rows])
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.fill_between(d, lo, hi, color="#4c72b0", alpha=0.25, label="sharp bound interval")
    ax.plot(d, lo, "o-", color="#4c72b0", label="lower bound")
    ax.plot(d, hi, "o-", color="#4c72b0", label="upper bound")
    ax.axhline(170.91, color="#c44e52", ls="--", lw=1, label="flat-pair H0 = 170.91")
    ax.set_xlabel("Assumed maximum missing-host fraction delta_max")
    ax.set_ylabel("Implied H0 at median dL (km/s/Mpc)")
    ax.set_title("Sharp completeness sensitivity bounds (GW230529 + SDSS DR18)")
    ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig2_completeness_bounds.png"), dpi=150)
    plt.close(fig)

    # Figure 3: cluster estimator variance ratios (preserved stage5 main, m=4)
    src = os.path.join(os.path.dirname(ROOT), "paper1-final-publication_20261229",
                       "results", "stage5_main.csv")
    with open(src) as fh:
        rows = list(csv.DictReader(fh))
    rows = [r for r in rows if r["method"] in
            ("diagonal", "whole_block", "cluster_jackknife", "cluster_bootstrap_fpc", "cluster_bootstrap_raw")]
    methods = [r["method"].replace("_", " ") for r in rows]
    ratio = [float(r["var_ratio"]) for r in rows]
    cov = [float(r["coverage_unconditional"]) for r in rows]
    x = np.arange(len(rows))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4))
    a1.bar(x, ratio, color="#dd8452"); a1.axhline(1.0, color="k", ls="--", lw=1)
    a1.set_xticks(x); a1.set_xticklabels(methods, rotation=30, ha="right", fontsize=7)
    a1.set_ylabel("Estimated / empirical variance"); a1.set_title("Variance ratio (m = 4)")
    a2.bar(x, cov, color="#55a868"); a2.axhline(0.95, color="k", ls="--", lw=1)
    a2.set_ylim(0.6, 1.02); a2.set_xticks(x)
    a2.set_xticklabels(methods, rotation=30, ha="right", fontsize=7)
    a2.set_ylabel("Coverage"); a2.set_title("Unconditional 95% coverage (m = 4)")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig3_cluster_variance.png"), dpi=150)
    plt.close(fig)
    print("wrote 3 figures to", FIG)


if __name__ == "__main__":
    main()

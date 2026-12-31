"""Create final verification plots from preserved result tables.

Reads only the copied CSV/JSON outputs in ../results and writes PNGs to
../../figures. No simulation is run and no existing result is modified.
"""
from __future__ import annotations

import csv
import json
import os
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.abspath(os.path.dirname(__file__))
RES = os.path.abspath(os.path.join(HERE, "..", "results"))
FIG = os.path.abspath(os.path.join(HERE, "..", "..", "figures"))
os.makedirs(FIG, exist_ok=True)


def read_csv(name):
    with open(os.path.join(RES, name), newline="") as fh:
        return list(csv.DictReader(fh))


def plot_cluster():
    rows = read_csv("paper1_cluster_recheck.csv")
    methods = ["diagonal", "whole_block", "cluster_jackknife",
               "cluster_bootstrap_fpc", "cluster_bootstrap_raw"]
    labels = {"diagonal": "diagonal", "whole_block": "whole-block",
              "cluster_jackknife": "jackknife", "cluster_bootstrap_fpc": "bootstrap FPC",
              "cluster_bootstrap_raw": "bootstrap raw"}
    by = defaultdict(dict)
    for r in rows:
        by[r["method"]][int(r["m"])] = r
    ms = sorted({int(r["m"]) for r in rows})
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for method in methods:
        ys = [float(by[method][m]["var_ratio"]) for m in ms]
        cs = [float(by[method][m]["coverage_unconditional"]) for m in ms]
        axes[0].plot(ms, ys, marker="o", label=labels[method])
        axes[1].plot(ms, cs, marker="o", label=labels[method])
    axes[0].axhline(1.0, color="black", ls="--", lw=1, label="exact variance")
    axes[1].axhline(0.95, color="black", ls="--", lw=1, label="nominal coverage")
    axes[0].set_xlabel("galaxies per cluster (m)")
    axes[0].set_ylabel("estimated / empirical variance")
    axes[0].set_title("Paper 1: clustered variance ratio")
    axes[1].set_xlabel("galaxies per cluster (m)")
    axes[1].set_ylabel("unconditional coverage")
    axes[1].set_title("Paper 1: clustered interval coverage")
    for ax in axes:
        ax.grid(alpha=0.25)
    axes[1].legend(fontsize=7, loc="best")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "p1_cluster_calibration.png"), dpi=160)
    plt.close(fig)


def plot_count():
    with open(os.path.join(RES, "paper2_count_exact.json")) as fh:
        data = json.load(fh)
    rows = data["validation_sample_size_scan"]
    v = [r["v"] for r in rows]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    axes[0].plot(v, [r["coverage_cut"] for r in rows], marker="o", label="cut")
    axes[0].plot(v, [r["coverage_plugin"] for r in rows], marker="s", label="plug-in")
    axes[0].axhline(0.95, color="black", ls="--", lw=1, label="nominal")
    axes[0].set_xlabel("validation sample size v")
    axes[0].set_ylabel("coverage")
    axes[0].set_title("Paper 2: exact count-model coverage")
    axes[0].grid(alpha=0.25)
    axes[0].legend(fontsize=8)
    axes[1].plot(v, [r["P_cut_var_infinite"] for r in rows], marker="o")
    axes[1].set_yscale("log")
    axes[1].set_xlabel("validation sample size v")
    axes[1].set_ylabel("P(cut posterior variance = infinity)")
    axes[1].set_title("Paper 2: heavy-tail probability")
    axes[1].grid(alpha=0.25, which="both")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "p2_exact_count_coverage.png"), dpi=160)
    plt.close(fig)


def plot_logistic():
    with open(os.path.join(RES, "paper2_logistic_quadrature.json")) as fh:
        data = json.load(fh)
    cells = data["cells"]
    names = [c["cell"].replace("_", "/") for c in cells]
    gh = [c["max_abs_mean_diff_gh_vs_grid"] for c in cells]
    mcmc = [c["max_abs_mean_diff_mcmc_vs_grid"] for c in cells]
    smc = [c["max_abs_mean_diff_smc_vs_grid"] for c in cells]
    bridge = [abs(c["logZ_diff_bridge_vs_grid"]) for c in cells]
    x = range(len(cells))
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    w = 0.25
    axes[0].bar([i - w for i in x], gh, width=w, label="Gauss-Hermite")
    axes[0].bar(list(x), mcmc, width=w, label="MCMC")
    axes[0].bar([i + w for i in x], smc, width=w, label="SMC")
    axes[0].set_yscale("log")
    axes[0].set_xticks(list(x), names)
    axes[0].set_ylabel("max |mean difference vs dense grid|")
    axes[0].set_title("Paper 2: logistic posterior means")
    axes[0].grid(alpha=0.25, axis="y", which="both")
    axes[0].legend(fontsize=8)
    axes[1].bar(list(x), bridge, color="tab:red", alpha=0.8)
    axes[1].set_yscale("log")
    axes[1].set_xticks(list(x), names)
    axes[1].set_ylabel("|bridge logZ - grid logZ|")
    axes[1].set_title("Paper 2: normalising constant")
    axes[1].grid(alpha=0.25, axis="y", which="both")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "p2_logistic_convergence.png"), dpi=160)
    plt.close(fig)


def plot_weak_overlap():
    rows = read_csv("paper3_weak_overlap_continuous.csv")
    alpha = [float(r["alpha"]) for r in rows]
    fail = [float(r["p_fail_est"]) for r in rows]
    ess = [float(r["mean_ESS"]) for r in rows]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    axes[0].plot(alpha, fail, marker="o", color="tab:red")
    axes[0].set_xlabel("power-law exponent alpha in pi(x)=x^alpha")
    axes[0].set_ylabel("plug-in failure probability")
    axes[0].set_title("Paper 3: weak-overlap failure rate")
    axes[0].grid(alpha=0.25)
    axes[1].plot(alpha, ess, marker="o", color="tab:blue")
    axes[1].set_yscale("log")
    axes[1].set_xlabel("power-law exponent alpha")
    axes[1].set_ylabel("mean effective sample size")
    axes[1].set_title("Paper 3: effective sample size")
    axes[1].grid(alpha=0.25, which="both")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "p3_weak_overlap_continuous.png"), dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    plot_cluster()
    plot_count()
    plot_logistic()
    plot_weak_overlap()
    print("Wrote four figures to", FIG)

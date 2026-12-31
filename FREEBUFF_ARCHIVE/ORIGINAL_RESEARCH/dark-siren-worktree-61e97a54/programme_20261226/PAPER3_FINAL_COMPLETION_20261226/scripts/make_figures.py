"""Create figures from the audit CSV outputs."""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)


def weak_overlap_figures() -> None:
    ev = pd.read_csv(RES / "weak_overlap_events.csv")
    grid = pd.read_csv(RES / "weak_overlap_grid.csv")
    trim = pd.read_csv(RES / "weak_overlap_trimming_analytic.csv")

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))
    ax = axes[0]
    ax.plot(ev["pi_min"], ev["p_saturated_plugin_undefined"], "o-", label="saturated plug-in undefined")
    ax.plot(ev["pi_min"], ev["p_catalogue_empty_any"], "s--", label="catalogue empty stratum")
    ax.plot(ev["pi_min"], ev["p_validation_zero_selected_any"], "^:", label="validation zero selected")
    ax.set_xscale("log")
    ax.set_xlabel("minimum inclusion probability")
    ax.set_ylabel("probability over replications")
    ax.set_title("Weak overlap: failure and empty strata")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1]
    for method, style in [
        ("HJ_known", "k-"),
        ("HJ_plugin_saturated", "C1--"),
        ("HJ_jeffreys_fallback", "C2-."),
        ("HJ_floor_0.005_fallback", "C3:"),
        ("poststrat_known_q", "C4-"),
    ]:
        sub = grid[grid["method"] == method].sort_values("pi_min")
        ax.plot(sub["pi_min"], sub["rmse"], style, marker="o", ms=3, label=method)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("minimum inclusion probability")
    ax.set_ylabel("RMSE (conditional for successful fits)" if False else "RMSE")
    ax.set_title("Weak overlap: RMSE (failed fits omitted only where labelled)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "weak_overlap_failure_and_rmse.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    caps = trim["cap"].replace(np.inf, 1e4).to_numpy()
    ax.plot(caps, trim["bias"], "o-")
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlabel("weight cap c (infinity shown at 10^4)")
    ax.set_ylabel("population bias")
    ax.set_title("Trimming the high-outcome rare stratum")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIG / "weak_overlap_trimming_bias.png", dpi=160)
    plt.close(fig)


def dark_siren_figure() -> None:
    sim = pd.read_csv(RES / "dark_siren_simulation.csv")
    summary = pd.read_csv(RES / "dark_siren_summary.csv")
    targets = pd.read_csv(RES / "dark_siren_pseudo_targets.csv").set_index("scenario")
    scenarios = ["S0", "S1", "S2", "S3", "S4", "S5"]
    titles = {
        "S0": "S0 correct linear",
        "S1": "S1 misspecified linear",
        "S2": "S2 correct quadratic",
        "S3": "S3 floor 0.10, linear",
        "S4": "S4 floor 0.02, linear",
        "S5": "S5 outcome-dependent, misspecified",
    }
    fig, axes = plt.subplots(2, 3, figsize=(12.2, 7.0), sharex=True)
    for ax, sc in zip(axes.ravel(), scenarios):
        sub = summary[summary["scenario"] == sc].sort_values("E")
        ax.errorbar(sub["E"], sub["mean_h0_hat"], yerr=1.96 * sub["mcse_mean_cluster_cat"],
                    fmt="o-", capsize=3, label="mean estimate (95% MC interval)")
        ax.axhline(float(targets.loc[sc, "h0_pseudo_target"]), color="C3", ls="--",
                   label="pseudo-true target")
        ax.axhline(70.0, color="k", lw=0.8, ls=":", label="true H0 = 70")
        ax.set_xscale("log")
        ax.set_title(titles[sc], fontsize=10)
        ax.set_xlabel("number of events E")
        ax.set_ylabel("H0 estimate")
        ax.grid(alpha=0.3)
        if sc == "S0":
            ax.legend(fontsize=7, loc="best")
    fig.tight_layout()
    fig.savefig(FIG / "dark_siren_convergence.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    weak_overlap_figures()
    dark_siren_figure()
    print("figures written")

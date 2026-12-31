"""Summarise the dark-siren audit simulation.

Reads results/dark_siren_simulation.csv and results/dark_siren_pseudo_targets.csv.
Writes results/dark_siren_summary.csv and prints a compact table.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"


def main() -> None:
    sim = pd.read_csv(RES / "dark_siren_simulation.csv")
    targets = pd.read_csv(RES / "dark_siren_pseudo_targets.csv").set_index("scenario")
    rows = []
    for (scenario, E), g in sim.groupby(["scenario", "E"], sort=True):
        target = float(targets.loc[scenario, "h0_pseudo_target"])
        vals = g["h0_hat"].to_numpy()
        # Cluster by catalogue replicate; equal m_event within each cat_rep.
        cat_means = g.groupby("cat_rep")["h0_hat"].mean().to_numpy()
        n_cat = cat_means.size
        # Within-catalogue event-set variance averaged over catalogues.
        within = g.groupby("cat_rep")["h0_hat"].var(ddof=1).mean()
        overall_var = float(np.var(vals, ddof=1))
        cluster_se_mean = float(np.std(cat_means, ddof=1) / np.sqrt(n_cat)) if n_cat > 1 else float("nan")
        naive_se = float(np.std(vals, ddof=1) / np.sqrt(vals.size))
        rows.append({
            "scenario": scenario, "E": int(E), "n_event_sets": int(vals.size),
            "n_catalogues": int(n_cat),
            "h0_pseudo_target": target,
            "mean_h0_hat": float(np.mean(vals)),
            "bias_vs_target": float(np.mean(vals) - target),
            "bias_vs_70": float(np.mean(vals) - 70.0),
            "sd": float(np.std(vals, ddof=1)),
            "mcse_mean_naive": naive_se,
            "mcse_mean_cluster_cat": cluster_se_mean,
            "mean_within_catalogue_var": float(within),
            "overall_var": overall_var,
            "mean_ess": float(g["ess"].mean()),
            "median_ess": float(g["ess"].median()),
            "p05_ess": float(g["ess"].quantile(0.05)),
            "mean_max_to_mean_weight": float(g["max_to_mean_weight"].mean()),
            "mean_pi_hat_min": float(g["pi_hat_min"].mean()),
            "mean_n_catalogue_hosts": float(g["n_catalogue_hosts"].mean()),
            "n_fit_failures": 0,
        })
    out = pd.DataFrame(rows)
    fits = pd.read_csv(RES / "dark_siren_fits.csv") if (RES / "dark_siren_fits.csv").exists() else pd.DataFrame()
    if not fits.empty and "status" in fits:
        bad = fits[fits["status"] != "ok"].groupby("scenario").size().to_dict()
        out["n_fit_failures"] = out["scenario"].map(bad).fillna(0).astype(int)
    out.to_csv(RES / "dark_siren_summary.csv", index=False)
    pd.set_option("display.width", 260)
    pd.set_option("display.max_columns", 30)
    print(out[["scenario", "E", "n_event_sets", "h0_pseudo_target", "mean_h0_hat",
               "bias_vs_target", "sd", "mcse_mean_cluster_cat", "mean_ess",
               "mean_pi_hat_min", "mean_n_catalogue_hosts"]].to_string(index=False))
    print("\nFit statuses:")
    print(fits["status"].value_counts().to_string() if not fits.empty else "none")


if __name__ == "__main__":
    main()

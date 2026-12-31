"""Create Phase 2 figure: linear cluster simulation ratios and coverage."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(os.path.dirname(HERE), "01_CLUSTER_ROBUSTNESS", "sim_cluster_linear_results.csv")
d = pd.read_csv(CSV)
mcar = d[d.design == "mcar"]
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
colors = {2: "#1f77b4", 4: "#ff7f0e", 8: "#2ca02c", 16: "#d62728"}
for m, g in mcar.groupby("m"):
    g = g.groupby("rho", as_index=False)[["ratio_diag", "ratio_cluster", "cov_z_cluster"]].mean()
    axes[0].plot(g["rho"], g["ratio_diag"], "o-", color=colors[m], label=f"diagonal, m={m}")
    axes[0].plot(g["rho"], g["ratio_cluster"], "s--", color=colors[m], alpha=0.45)
    axes[1].plot(g["rho"], g["cov_z_cluster"], "o-", color=colors[m], label=f"cluster HT, m={m}")
rho = np.linspace(0, 1, 100)
for m in [2, 4, 8, 16]:
    axes[0].plot(rho, 1 / (1 + (m - 1) * rho), ":", color=colors[m], lw=1)
axes[0].axhline(1.0, color="k", lw=0.8)
axes[0].set_xlabel(r"intracluster correlation $\rho$")
axes[0].set_ylabel("mean variance ratio")
axes[0].set_title("Diagonal (solid) vs cluster HT (dashed)")
axes[0].legend(fontsize=8)
axes[1].axhline(0.95, color="k", lw=0.8, ls=":")
axes[1].set_xlabel(r"intracluster correlation $\rho$")
axes[1].set_ylabel("coverage (95% nominal)")
axes[1].set_title("Cluster-robust HT coverage, MCAR")
axes[1].set_ylim(0.85, 1.0)
axes[1].legend(fontsize=8)
fig.tight_layout()
out = os.path.join(HERE, "figures", "fig4_cluster_phase2.png")
fig.savefig(out, dpi=180)
print("wrote", out)

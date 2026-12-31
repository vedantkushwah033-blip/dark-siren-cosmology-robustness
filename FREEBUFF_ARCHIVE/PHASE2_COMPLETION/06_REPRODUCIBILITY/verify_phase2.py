"""Phase 2 reproducibility checks.

Checks the Phase 2 audit outputs, the two cluster simulations, the SDSS
completeness analysis, and the compiled manuscript PDFs. It does not rerun
the heavy simulations; it verifies their recorded outputs against the
quantities reported in the Phase 2 documents.
"""
from __future__ import annotations
import json, os, sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
checks = []


def check(name, cond, detail=""):
    checks.append((name, bool(cond), detail))
    print(("PASS" if cond else "FAIL"), name, detail)


# 1. Audit outputs
with open(os.path.join(ROOT, "00_AUDIT", "audit_phase1.json")) as fh:
    audit = json.load(fh)
check("audit: Shapley recomputation matches Phase 1", audit.get("shapley_max_abs_diff", 1) < 1e-9,
      str(audit.get("shapley_max_abs_diff")))
check("audit: Proposition 6 brute-force violations zero", audit.get("prop6", {}).get("violations", 1) == 0)

# 2. Linear cluster simulation
lin = pd.read_csv(os.path.join(ROOT, "01_CLUSTER_ROBUSTNESS", "sim_cluster_linear_results.csv"))
check("linear: 160 cells", len(lin) == 160, str(len(lin)))
mcar = lin[lin.design == "mcar"]
check("linear: MCAR design-effect diagonal ratio ~0.55", abs(mcar.ratio_diag.mean() - 0.549) < 0.02,
      f"{mcar.ratio_diag.mean():.3f}")
check("linear: MCAR cluster ratio ~1.01", abs(mcar.ratio_cluster.mean() - 1.011) < 0.02,
      f"{mcar.ratio_cluster.mean():.3f}")
check("linear: MCAR cluster coverage ~0.94", abs(mcar.cov_z_cluster.mean() - 0.941) < 0.01,
      f"{mcar.cov_z_cluster.mean():.3f}")
inf = lin[lin.design == "informative"]
check("linear: informative cluster coverage < 0.85", inf.cov_z_cluster.mean() < 0.85,
      f"{inf.cov_z_cluster.mean():.3f}")

# 3. Nonlinear dark-siren cluster simulation
with open(os.path.join(ROOT, "01_CLUSTER_ROBUSTNESS", "sim_cluster_dark_siren_results.json")) as fh:
    nl = json.load(fh)
sc = { (s["m"], s["f"], s["mixed"]): s for s in nl["scenarios"] }
check("nonlinear: 6 scenarios", len(nl["scenarios"]) == 6, str(len(nl["scenarios"])))
s4 = sc[(4, 0.25, False)]
check("nonlinear: m=4 diagonal catalogue ratio ~0.19", abs(s4["ratio_to_catalogue_var"]["V_diag"] - 0.195) < 0.01,
      f"{s4['ratio_to_catalogue_var']['V_diag']:.3f}")
check("nonlinear: m=4 cluster coverage ~0.87", abs(s4["cov_z_total_cluster"] - 0.867) < 0.01,
      f"{s4['cov_z_total_cluster']:.3f}")
check("nonlinear: no jackknife failures", all(s["jk_fail_rate"] == 0.0 for s in nl["scenarios"]))

# 4. SDSS completeness analysis
with open(os.path.join(ROOT, "02_REAL_DATA_COMPLETENESS", "sdss_completeness_analysis.json")) as fh:
    comp = json.load(fh)
check("SDSS: 24 magnitude bins", len(comp["completeness_table"]) == 24, str(len(comp["completeness_table"])))
row17 = [r for r in comp["completeness_table"] if abs(r["rbin"] - 17.0) < 1e-6][0]
check("SDSS: spec/photo ratio at r=17 is ~0.763", abs(row17["spec_to_photo"] - 0.763) < 0.01,
      f"{row17['spec_to_photo']:.3f}")
wb = comp["weight_bounds"]
check("SDSS: uniform delta=0.2 H0 bounds", abs(wb["uniform"][3]["H0_low"] - 103.78) < 0.1 and
      abs(wb["uniform"][3]["H0_high"] - 128.29) < 0.1)
check("SDSS: flux2 weighting shifts zero-contamination H0 to ~91.4",
      abs(wb["sky_times_flux2"][0]["H0_low"] - 91.4) < 0.2)

# 5. Manuscript and supplement PDFs
pdf_dir = os.path.join(ROOT, "05_MANUSCRIPT", "build")
for f in ["main_manuscript.pdf", "supplement.pdf"]:
    p = os.path.join(pdf_dir, f)
    check(f"PDF exists: {f}", os.path.exists(p) and os.path.getsize(p) > 50000,
          str(os.path.getsize(p)) if os.path.exists(p) else "missing")

n_fail = sum(1 for _, ok, _ in checks if not ok)
print(f"\n{len(checks) - n_fail}/{len(checks)} checks passed")
raise SystemExit(1 if n_fail else 0)

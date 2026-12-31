"""Phase 3 final scientific audit against recorded outputs (no experiment reruns)."""
from __future__ import annotations
import csv, json, os
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
WS = os.path.dirname(HERE)
P1 = os.path.join(WS, "FREEBUFF_DARK_SIREN_COMPLETION")
P2 = os.path.join(WS, "FREEBUFF_DARK_SIREN_PHASE2")
checks = []


def check(name, cond, detail=""):
    checks.append((name, bool(cond), detail))
    print(("PASS" if cond else "FAIL"), name, detail)


rep = json.load(open(os.path.join(P1, "02_INDEPENDENT_REPRODUCTION", "independent_reproduction.json")))
check("historical PE self median", abs(rep["A_pe_self_pairing"]["median"] - 65.6797) < 1e-3, f"{rep['A_pe_self_pairing']['median']}")
check("historical raw pair median", abs(rep["B_raw_pair_weighting_host_z"]["median"] - 113.1869) < 1e-3, f"{rep['B_raw_pair_weighting_host_z']['median']}")
check("historical flat pair median", abs(rep["C_flat_prior_pair_weighting"]["median"] - 170.9076) < 1e-3, f"{rep['C_flat_prior_pair_weighting']['median']}")
check("historical event likelihood median", abs(rep["D_event_level_likelihood_hist_q"]["0.5"] - 171.6239) < 1e-3)

sh = json.load(open(os.path.join(P1, "03_H0_DISCREPANCY", "shapley_decomposition.json")))
check("Shapley sum exact", abs(sh["shapley_sum"] - 105.2278) < 1e-3, str(sh["shapley_sum"]))
check("Shapley Z/D/W", abs(sh["shapley"]["Z"] - 48.6725) < 1e-3 and abs(sh["shapley"]["D"] - 25.8016) < 1e-3 and abs(sh["shapley"]["W"] - 30.7538) < 1e-3)

aud = json.load(open(os.path.join(P2, "00_AUDIT", "audit_phase1.json")))
check("Proposition 6 violations zero", aud["prop6"]["violations"] == 0)
check("Phase 1 audit Shapley diff zero", aud["shapley_max_abs_diff"] < 1e-9)
pi = json.load(open(os.path.join(P1, "05_MATHEMATICAL_RESULTS", "partial_identification.json")))
check("Proposition 6 simulation coverage 1", abs(pi["simulation"]["coverage"] - 1.0) < 1e-9)

lin = pd.read_csv(os.path.join(P2, "01_CLUSTER_ROBUSTNESS", "sim_cluster_linear_results.csv"))
mcar = lin[lin.design == "mcar"]
check("linear MCAR diagonal ratio", abs(mcar.ratio_diag.mean() - 0.549) < 0.01, f"{mcar.ratio_diag.mean():.3f}")
check("linear MCAR cluster ratio", abs(mcar.ratio_cluster.mean() - 1.011) < 0.01, f"{mcar.ratio_cluster.mean():.3f}")
check("linear MCAR cluster coverage", abs(mcar.cov_z_cluster.mean() - 0.941) < 0.01, f"{mcar.cov_z_cluster.mean():.3f}")
nl = json.load(open(os.path.join(P2, "01_CLUSTER_ROBUSTNESS", "sim_cluster_dark_siren_results.json")))
s4 = [s for s in nl["scenarios"] if s["m"] == 4 and s["f"] == 0.25 and not s["mixed"]][0]
check("nonlinear m=4 diagonal catalogue ratio", abs(s4["ratio_to_catalogue_var"]["V_diag"] - 0.195) < 0.01, f"{s4['ratio_to_catalogue_var']['V_diag']:.3f}")
check("nonlinear m=4 coverage 0.767", abs(s4["cov_z_total_diag"] - 0.767) < 0.01, f"{s4['cov_z_total_diag']:.3f}")

comp = json.load(open(os.path.join(P2, "02_REAL_DATA_COMPLETENESS", "sdss_completeness_analysis.json")))
check("uniform bounds delta=.2", abs(comp["weight_bounds"]["uniform"][3]["H0_low"] - 103.78) < 0.1 and abs(comp["weight_bounds"]["uniform"][3]["H0_high"] - 128.29) < 0.1)
check("flux2 point H0 shift", abs(comp["weight_bounds"]["sky_times_flux2"][0]["H0_low"] - 91.4) < 0.2)

rows = list(csv.DictReader(open(os.path.join(P1, "01_DATA_PROVENANCE", "sdss_gw230529_spec.csv"))))
r = [float(x["modelMag_r"]) for x in rows]
faint = sum(v > 17.77 for v in r)
check("SDSS spec rows 3154", len(rows) == 3154, str(len(rows)))
check("47.9% r>17.77", abs(faint / len(rows) - 0.47939) < 1e-4, f"{faint}/{len(rows)}")
check("34 photoType-6 rows", sum(x["photoType"] == "6" for x in rows) == 34)
prov = json.load(open(os.path.join(HERE, "provenance", "sdss_spec_program_breakdown.json")))
check("program breakdown totals 3154", sum(int(x["n"]) for x in prov["rows"]) == 3154)
progs = {}
for x in prov["rows"]:
    progs[x["programname"]] = progs.get(x["programname"], 0) + int(x["n"])
check("legacy 1403, southern 1002, lowz_lrg 605", progs.get("legacy") == 1403 and progs.get("southern") == 1002 and progs.get("lowz_lrg") == 605, str(progs))

inf = pd.read_csv(os.path.join(HERE, "cluster_informative_phase3_results.csv"))
check("informative HT mean coverage ~0.82", abs(inf.cov_ht_z.mean() - 0.819) < 0.01, f"{inf.cov_ht_z.mean():.3f}")
check("informative studentized bootstrap not uniformly nominal", inf.cov_stud_t.min() < 0.95, f"min={inf.cov_stud_t.min():.3f}, max={inf.cov_stud_t.max():.3f}")

bib = open(os.path.join(HERE, "manuscript", "bibliography.bib"), encoding="utf-8").read()
for key in ["borghi2026", "datrier2026", "crossparkin2026", "horowitzmanski1995", "manski2003"]:
    check("bib entry " + key, key in bib)
for f in ["build/main_manuscript.pdf", "build/main_manuscript_blinded.pdf", "build/supplement.pdf", "build_mnras/main_manuscript_mnras.pdf"]:
    p = os.path.join(HERE, "manuscript", f)
    check("PDF " + f, os.path.exists(p) and os.path.getsize(p) > 50000, str(os.path.getsize(p)) if os.path.exists(p) else "missing")

n_fail = sum(1 for _, ok, _ in checks if not ok)
print(f"\n{len(checks) - n_fail}/{len(checks)} checks passed")
raise SystemExit(1 if n_fail else 0)

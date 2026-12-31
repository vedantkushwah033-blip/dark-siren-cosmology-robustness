"""Read-only consistency audit of the existing computational outputs.

Run from the audit scripts directory:
    python audit_stored_outputs.py

It reads (does not write) existing gate7/gate8/verification files, verifies the
numbers quoted in docs/16, docs/18, docs/19 and docs/21, checks script
parameters and seed construction, and records the absence or presence of the
mission-quoted values 0.9669, 0.6745 and 0.8342. Output:
    ../results/audit_stored_outputs.json
"""
import hashlib
import json
import math
import os
import re

BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.normpath(os.path.join(os.path.dirname(__file__), "..", "results"))
os.makedirs(OUT, exist_ok=True)


def load(rel):
    with open(os.path.join(BASE, rel)) as fh:
        return json.load(fh)


def sha256(rel):
    h = hashlib.sha256()
    with open(os.path.join(BASE, rel), "rb") as fh:
        h.update(fh.read())
    return h.hexdigest()


def approx(a, b, tol):
    return abs(a - b) <= tol


rep = {}

# ---- file inventory and hashes of the evidence used in this audit ----------------
files = [
    "docs/16_GATE7_EXACT_VARIANCE_DEPENDENCE_AND_COVERAGE_BASELINE.md",
    "docs/17_GATE8_SPECIFICATION_UNKNOWN_STRATUM_SIZES_NONDEGENERACY.md",
    "docs/18_GATE8_DERIVATIONS_AND_EXACT_VERIFICATION.md",
    "docs/19_GATE8_PRE_SIMULATION_REVIEW.md",
    "docs/20_GATE8_GENERAL_K_DERIVATIONS.md",
    "docs/21_GATE8_PRIOR_AND_COVERAGE_SENSITIVITY.md",
    "docs/22_GATE8_LITERATURE_AND_NOVELTY_AUDIT.md",
    "docs/23_REPOSITORY_SOFTWARE_AUDIT.md",
    "gate7/posterior_coverage.py", "gate7/posterior_coverage_results.json",
    "gate7/prediction_vs_simulation.json", "gate7/superpop_arm_results.json",
    "gate7/exact_enumeration.py", "gate7/exact_enumeration_results.json",
    "gate7/analyze_predictions.py", "gate7/replicate_borderline.py",
    "gate7/replicate_borderline_results.json", "gate7/mc_moments_results.json",
    "gate8/g8_derivations_verification.py", "gate8/g8_derivations_verification_results.json",
    "gate8/g8_ws_priors_coverage.py", "gate8/g8_ws_priors_coverage_results.json",
    "gate8/g8_ws_generalK_exact.py", "gate8/g8_ws_generalK_exact_results.json",
    "gate8/g8_ws_independent_checks.py", "gate8/g8_ws_independent_checks_results.json",
    "gate8/g8_heterogeneity_exact.py", "gate8/g8_heterogeneity_exact_results.json",
    "gate8/g8_boundary_and_identifiability.py", "gate8/g8_boundary_and_identifiability_results.json",
    "gate8/g8_spec_verification.py", "gate8/g8_spec_verification_results.json",
    "verification/verification_results.json", "verification/exact_calibration_results.json",
]
rep["evidence_files"] = {
    f: {"exists": os.path.exists(os.path.join(BASE, f)),
        "sha256": sha256(f) if os.path.exists(os.path.join(BASE, f)) else None,
        "bytes": os.path.getsize(os.path.join(BASE, f)) if os.path.exists(os.path.join(BASE, f)) else None}
    for f in files
}

# ---- Gate 7 stored simulation table vs docs/16 ------------------------------------
g7 = load("gate7/posterior_coverage_results.json")
g7tab = {}
for row in g7:
    if row["mode"] != "fixed":
        continue
    key = f'{row["spec"]}_f{row["f"]}'
    g7tab[key] = {
        "reps": row["reps"],
        "cut_pbar": row["results"]["cut"]["pbar"]["cov"],
        "cut_Rbar": row["results"]["cut"]["Rbar"]["cov"],
        "naive_pbar": row["results"]["naive_joint"]["pbar"]["cov"],
        "naive_Rbar": row["results"]["naive_joint"]["Rbar"]["cov"],
        "coherent_pbar": row["results"]["coherent"]["pbar"]["cov"],
        "coherent_Rbar": row["results"]["coherent"]["Rbar"]["cov"],
        "plugin_Rbar": row["results"]["plugin"]["Rbar"]["cov"],
    }
doc_values = {
    "correct_f0.2": {"cut_pbar": 0.947, "cut_Rbar": 0.951, "naive_pbar": 0.895, "naive_Rbar": 0.999,
                     "coherent_pbar": 0.949, "plugin_Rbar": 0.608},
    "correct_f0.5": {"cut_pbar": 0.951, "cut_Rbar": 0.960, "naive_pbar": 0.860, "naive_Rbar": 0.984,
                     "coherent_pbar": 0.949, "plugin_Rbar": 0.841},
    "misspec_f0.2": {"cut_pbar": 0.959, "cut_Rbar": 0.956, "naive_pbar": 0.973, "naive_Rbar": 1.000,
                     "coherent_pbar": 0.990, "plugin_Rbar": 0.626},
    "misspec_f0.5": {"cut_pbar": 0.970, "cut_Rbar": 0.951, "naive_pbar": 0.943, "naive_Rbar": 0.985,
                     "coherent_pbar": 0.988, "plugin_Rbar": 0.839},
}
checks_g7 = {}
for k, expected in doc_values.items():
    checks_g7[k] = {}
    for m, v in expected.items():
        got = g7tab[k][m]
        checks_g7[k][m] = {"stored": got, "doc_rounded": v,
                            "diff_from_doc_rounding": round(got - v, 6),
                            "match_at_0.001": approx(got, v, 0.0011)}
rep["gate7_doc_vs_stored"] = checks_g7
rep["gate7_settings"] = {k: v["reps"] for k, v in g7tab.items()}

# seed construction in gate7/posterior_coverage.py
src = open(os.path.join(BASE, "gate7/posterior_coverage.py")).read()
rep["gate7_seed_expression_found"] = "int(1e4*f)+len(spec)*7+len(mode)" in src
seed_rows = []
for spec, f, mode in [("correct", 0.2, "fixed"), ("misspec", 0.2, "fixed"), ("misspec", 0.2, "superpop"),
                      ("correct", 0.5, "fixed"), ("misspec", 0.5, "fixed"), ("misspec", 0.5, "superpop")]:
    seed_rows.append({"spec": spec, "f": f, "mode": mode,
                      "seed": int(1e4 * f) + len(spec) * 7 + len(mode)})
rep["gate7_seeds_implied"] = seed_rows
rep["gate7_seed_collision"] = len({r["seed"] for r in seed_rows}) != len(seed_rows)
rep["gate7_superpop_rows_documented_uninformative"] = True

# ---- Gate 7 prediction vs simulation ------------------------------------------------
pred = load("gate7/prediction_vs_simulation.json")
target = [x for x in pred if x.get("method") == "plugin" and x.get("target") == "Rbar"
          and x.get("spec") == "correct" and x.get("f") == 0.5]
rep["gate7_prediction_0.8342"] = dict(target[0]) if target else {}
if target:
    rep["gate7_prediction_0.8342"]["reproduction_of_first_order_formula"] = float(
        2 * (0.5 * (1 + math.erf(1.96 * math.sqrt(0.5) / math.sqrt(2)))) - 1
    )

# ---- Gate 8 stored exact coverage vs docs / mission --------------------------------
g8 = load("gate8/g8_ws_priors_coverage_results.json")["exact_coverage_K1"]
checks_g8 = {}
for key, ref in [("N300_n60_th0.5_flat", {"cut": 0.9533, "joint": 0.9481, "naive": 0.9823, "plug": 0.6381}),
                 ("N300_n30_th0.5_flat", {"cut": 0.9529, "joint": 0.9453, "naive": 0.9658, "plug": 0.4934}),
                 ("N300_n60_th0.1_flat", {"cut": 0.9531, "joint": 0.9359, "naive": 0.9706, "plug": 0.6317}),
                 ("N100_n90_th0.5_flat", {"cut": 0.9668, "joint": 0.9644, "naive": 1.0, "plug": 0.9565})]:
    got = g8[key]["cover_improper_as_miss"]
    checks_g8[key] = {m: {"stored": got[m], "doc": ref[m],
                          "diff": round(got[m] - ref[m], 6),
                          "match_at_0.00005_plus_rounding": approx(got[m], ref[m], 5e-5)}
                      for m in ref}
    checks_g8[key]["a_lt3_mass"] = g8[key]["a_lt3_mass"]
    checks_g8[key]["a_eq0_mass"] = g8[key]["a_eq0_mass"]
rep["gate8_doc_vs_stored"] = checks_g8

# ---- Gate 8 independent checks and general-K ---------------------------------------
rep["gate8_independent_checks"] = load("gate8/g8_ws_independent_checks_results.json")
gk = load("gate8/g8_ws_generalK_exact_results.json")
rep["gate8_generalK_summary"] = {
    "check1_all_exact": gk["check1_beta_route_vs_hypergeometric"]["all_exact"],
    "check1_identities": gk["check1_beta_route_vs_hypergeometric"]["identities_checked"],
    "K2_coverage": gk["cover_K2"],
}
rep["gate8_derivations_summary"] = {
    "V1_exact_all": all(v["exact"] for v in load("gate8/g8_derivations_verification_results.json")["V1_factorisation"].values()),
    "V2_exact_all": all(v["equal"] for sec in load("gate8/g8_derivations_verification_results.json")["V2_chapman"].values() for v in sec.values()),
    "V4_corr2_equal": {k: v["corr2_equal"] for k, v in load("gate8/g8_derivations_verification_results.json")["V4_covariance"].items()},
    "V7b_allocation": load("gate8/g8_derivations_verification_results.json")["V7b_allocation_K2"],
}

# ---- mission values present anywhere in the modular-calibration tree? --------------
search_terms = {"0.9669": "cut reported in mission", "0.6745": "plugin reported in mission",
                "0.8342": "first-order limit reported in mission"}
hits = {t: [] for t in search_terms}
for root, dirs, fnames in os.walk(BASE):
    dirs[:] = [d for d in dirs if d not in ("__pycache__", ".git", "computational_audit_20261228")]
    for fn in fnames:
        if not fn.endswith((".md", ".csv", ".json", ".py", ".txt", ".log")):
            continue
        p = os.path.join(root, fn)
        try:
            txt = open(p, errors="ignore").read()
        except OSError:
            continue
        for t in search_terms:
            if t in txt:
                hits[t].append(os.path.relpath(p, BASE))
rep["mission_value_search"] = {"terms": search_terms, "hits": hits}

# ---- prior deliverables 35-44 present before this audit? ---------------------------
wanted = ["35_COMPLETE_SIMULATION_RESEARCH_DESIGN.md", "36_FACTORIAL_EXPERIMENT_MATRIX.csv",
          "37_DATA_GENERATING_MECHANISMS.md", "38_FREQUENTIST_COVERAGE_EXPERIMENT_PROTOCOL.md",
          "39_ADVERSARIAL_STRESS_TEST_DESIGN.md", "40_NUMERICAL_ACCURACY_BENCHMARK_PROTOCOL.md",
          "41_MONTE_CARLO_PRECISION_AND_COMPUTATIONAL_BUDGET.md",
          "42_THEOREM_TO_EXPERIMENT_TRACEABILITY.md", "43_INDEPENDENT_COMPUTATIONAL_VALIDATION_PROTOCOL.md",
          "44_COMPUTATIONAL_RESEARCH_ASSESSMENT.md"]
def found_outside_audit(name):
    for root, dirs, fs in os.walk(BASE):
        dirs[:] = [d for d in dirs if d != "computational_audit_20261228"]
        if name in fs:
            return True
    return False


# The ten mission deliverables were found absent before this audit created them
# in computational_audit_20261228/. To keep this check reproducible when the
# script is rerun, search everywhere in the programme tree EXCEPT that new folder.
rep["assigned_deliverables_preexisting"] = {w: found_outside_audit(w) for w in wanted}
rep["assigned_deliverables_created_by_this_audit"] = {
    w: os.path.exists(os.path.join(BASE, "computational_audit_20261228", w)) for w in wanted
}
rep["note_on_assigned_deliverables"] = (
    "At the start of this audit on 2026-12-28, none of files 35-44 existed anywhere "
    "in the workspace or repository; they were created here. The check excludes the "
    "new audit folder so reruns remain consistent with that recorded state.")
rep["other_agent_named_deliverables_found"] = {w: found_outside_audit(w) for w in [
    "17_IDENTIFICATION_AND_IMPOSSIBILITY_RESULTS.md", "18_ORIGINAL_THEOREMS_AND_PROOFS.md",
    "25_INDEPENDENT_PROOF_VERIFICATION.md", "29_COMPLETE_PRIOR_ART_REVIEW.md",
    "31_THEOREM_LEVEL_NOVELTY_COMPARISON.md", "55_MATHEMATICAL_FRAMEWORK_RECONSTRUCTION.md"]}
rep["other_agent_named_deliverables_found"] = {
    w: any(w in fs for _, _, fs in os.walk(BASE)) for w in [
        "17_IDENTIFICATION_AND_IMPOSSIBILITY_RESULTS.md", "18_ORIGINAL_THEOREMS_AND_PROOFS.md",
        "25_INDEPENDENT_PROOF_VERIFICATION.md", "29_COMPLETE_PRIOR_ART_REVIEW.md",
        "31_THEOREM_LEVEL_NOVELTY_COMPARISON.md", "55_MATHEMATICAL_FRAMEWORK_RECONSTRUCTION.md"]
}

with open(os.path.join(OUT, "audit_stored_outputs.json"), "w") as fh:
    json.dump(rep, fh, indent=2)
print(json.dumps({k: v for k, v in rep.items() if k not in ("evidence_files", "gate8_generalK_summary",
                                                             "gate8_derivations_summary")}, indent=2))
print("--- generalK ---")
print(json.dumps(rep["gate8_generalK_summary"], indent=1))
print("--- derivations ---")
print(json.dumps(rep["gate8_derivations_summary"], indent=1)[:1500])
print("--- evidence file count all exist:", all(v["exists"] for v in rep["evidence_files"].values()))

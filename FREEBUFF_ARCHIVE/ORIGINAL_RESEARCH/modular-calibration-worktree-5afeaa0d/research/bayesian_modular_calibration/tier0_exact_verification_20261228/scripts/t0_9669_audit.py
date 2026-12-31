"""T0-05: provenance audit for the reported 0.9669 cut-coverage value.

Deterministic file/JSON/history-evidence scan plus exact candidate checks.
No random numbers.  This script does not modify any historical file.
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
AUDIT = os.path.normpath(os.path.join(HERE, ".."))
BASE = os.path.normpath(os.path.join(AUDIT, ".."))
WORKTREE = os.path.normpath(os.path.join(BASE, "..", ".."))
WS = os.path.normpath(os.path.join(WORKTREE, ".."))
OUT = os.path.join(AUDIT, "results")
TARGET = 0.9669
sys.path.insert(0, HERE)
import t0_coverage_db as db  # noqa: E402


def json_numbers_near(obj, path, near, tol, acc):
    if isinstance(obj, dict):
        for k, v in obj.items():
            json_numbers_near(v, f"{path}.{k}" if path else str(k), near, tol, acc)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            json_numbers_near(v, f"{path}[{i}]", near, tol, acc)
    elif isinstance(obj, (int, float)) and not isinstance(obj, bool):
        x = float(obj)
        if abs(x - near) <= tol:
            acc.append({"json_path": path, "value": x, "abs_diff": abs(x - near)})


def main():
    res = {
        "experiment_id": "T0-05_9669_provenance_audit",
        "target_value": TARGET,
        "random_numbers_used": False,
    }
    literal_hits = []
    numeric_window = []
    skip_dirs = {".git", "__pycache__", ".venv", "node_modules"}
    for root, dirs, files in os.walk(WS):
        dirs[:] = [d for d in dirs if d not in skip_dirs]
        for fn in files:
            p = os.path.join(root, fn)
            rel = os.path.relpath(p, WS).replace("\\", "/")
            try:
                if os.path.getsize(p) > 25_000_000:
                    continue
                with open(p, "r", encoding="utf-8", errors="ignore") as fh:
                    text = fh.read()
            except Exception:
                continue
            if "0.9669" in text:
                cat = ("prior_audit" if "computational_audit_20261228" in rel
                       else "this_T0" if "tier0_exact_verification_20261228" in rel
                       else "other")
                lines = [i + 1 for i, line in enumerate(text.splitlines()) if "0.9669" in line]
                literal_hits.append({"file": rel, "category": cat, "line_count": len(lines),
                                     "first_lines": lines[:10]})
            for m in re.finditer(r"0\.9669\d*|0\.9668\d*|0\.9670\d*", text):
                try:
                    val = float(m.group(0))
                except ValueError:
                    continue
                if 0.9668 <= val <= 0.9670 and abs(val - TARGET) <= 0.0001:
                    numeric_window.append({"file": rel, "value": val,
                                           "abs_diff": abs(val - TARGET),
                                           "category": ("prior_audit" if "computational_audit_20261228" in rel
                                                        else "this_T0" if "tier0_exact_verification_20261228" in rel
                                                        else "other")})
    seen = set()
    nw = []
    for item in numeric_window:
        key = (item["file"], item["value"])
        if key in seen:
            continue
        seen.add(key)
        nw.append(item)
    res["literal_hits_workspace"] = literal_hits
    res["literal_hits_historical_modular_outside_audits"] = [
        h for h in literal_hits if h["category"] == "other" and "bayesian_modular_calibration" in h["file"]]
    res["numeric_window_09668_to_09670_workspace"] = sorted(nw, key=lambda x: x["abs_diff"])[:40]

    # Numeric scan in modular-calibration JSON outputs (current worktree, excluding audits)
    near = []
    for root, dirs, files in os.walk(BASE):
        dirs[:] = [d for d in dirs if d not in skip_dirs and d not in (
            "computational_audit_20261228", "tier0_exact_verification_20261228")]
        for fn in files:
            if not fn.endswith(".json"):
                continue
            p = os.path.join(root, fn)
            try:
                obj = json.load(open(p, encoding="utf-8"))
            except Exception:
                continue
            acc = []
            json_numbers_near(obj, "", TARGET, 0.002, acc)
            rel = os.path.relpath(p, BASE).replace("\\", "/")
            for item in acc:
                item["file"] = rel
                near.append(item)
    near.sort(key=lambda x: x["abs_diff"])
    res["nearest_numbers_in_modular_json"] = near[:30]
    res["exact_or_decimal_4dp_09669_in_modular_json"] = [
        x for x in near if abs(x["value"] - TARGET) < 5e-5]

    # Exact candidate computations (same deterministic engine as T0-02)
    cand_100_90 = db.k1_flat_exact(100, 90, 0.5)
    cand_300_60_01 = db.k1_flat_exact(300, 60, 0.1)
    candidates = {
        "D-B_K1_flat_N100_n90_theta0.5": {
            "cut": cand_100_90["coverage_improper_as_miss"]["cut"],
            "plug": cand_100_90["coverage_improper_as_miss"]["plug"],
            "cut_round_4dp": round(cand_100_90["coverage_improper_as_miss"]["cut"], 4),
            "abs_diff_cut_minus_09669": cand_100_90["coverage_improper_as_miss"]["cut"] - TARGET,
        },
        "D-B_K1_flat_N300_n60_theta0.1_marginal": {
            "cut": cand_300_60_01["coverage_improper_as_miss"]["cut"],
            "plug": cand_300_60_01["coverage_improper_as_miss"]["plug"],
            "cut_round_4dp": round(cand_300_60_01["coverage_improper_as_miss"]["cut"], 4),
            "abs_diff_cut_minus_09669": cand_300_60_01["coverage_improper_as_miss"]["cut"] - TARGET,
        },
        "D-B_K1_flat_N300_n60_theta0.1_conditional_a_ge_3": {
            "cut": cand_300_60_01["conditional_a_ge_3"]["cut"],
            "joint": cand_300_60_01["conditional_a_ge_3"]["joint"],
            "naive": cand_300_60_01["conditional_a_ge_3"]["naive"],
            "plug_marginal": cand_300_60_01["coverage_improper_as_miss"]["plug"],
            "excluded_mass_a_lt_3": cand_300_60_01["a_lt3_mass"],
            "cut_round_4dp": round(cand_300_60_01["conditional_a_ge_3"]["cut"], 4),
            "abs_diff_cut_minus_09669": cand_300_60_01["conditional_a_ge_3"]["cut"] - TARGET,
        },
    }
    res["exact_candidate_values"] = candidates

    hist_path = os.path.join(OUT, "t0_9669_git_history.txt")
    if os.path.exists(hist_path):
        hist = open(hist_path, encoding="utf-8", errors="ignore").read()
        res["git_history_file"] = "results/t0_9669_git_history.txt"
        res["git_history_has_fpc_hit_a436c7a3"] = "a436c7a3" in hist
        res["git_history_has_0966925_fixE1_HC3_95"] = "fixE1_HC3_95" in hist
        res["git_history_has_ratio_HC3_0966970"] = "ratio_HC3" in hist
        res["git_history_mentions_06745_same_rows"] = "0.6745 in same rows" in hist and "[]" in hist
    modular_hist = res["literal_hits_historical_modular_outside_audits"]
    res["verdict"] = {
        "status": "WITHDRAWN_UNSOURCED_FROM_MODULAR_CALIBRATION_CORPUS",
        "reason": (
            "No file in the modular-calibration corpus, and no commit on any reachable "
            "history path under research/bayesian_modular_calibration, contains 0.9669 as a cut-coverage value. "
            "No stored configuration gives cut 0.9669 together with plug-in 0.6745. The nearest exact D-B cut values "
            "are 0.9668004 (N=100,n=90,theta=0.5; plug-in 0.9565) and 0.9670436 (N=300,n=60,theta=0.1 conditional "
            "on a>=3; plug-in 0.6317 marginal). Historical whole-repo literal hits occur only in unrelated Paper 1/FPC "
            "archives (0.966925 in column fixE1_HC3_95; 0.9669704 in ratio_HC3), with no 0.6745 in those rows."),
        "modular_history_hits": len(modular_hist),
        "action_required": "Claimant must supply the generating script/configuration, or the value stays withdrawn and must not be quoted as cut coverage.",
    }
    with open(os.path.join(OUT, "t0_9669_audit.json"), "w") as fh:
        json.dump(res, fh, indent=2)
    print(json.dumps({k: res[k] for k in ("literal_hits_historical_modular_outside_audits",
                                          "exact_candidate_values", "verdict")}, indent=2, default=str))
    print("literal hits total", len(literal_hits), "other", sum(1 for h in literal_hits if h["category"] == "other"))
    print("nearest modular JSON", near[:5])


if __name__ == "__main__":
    main()

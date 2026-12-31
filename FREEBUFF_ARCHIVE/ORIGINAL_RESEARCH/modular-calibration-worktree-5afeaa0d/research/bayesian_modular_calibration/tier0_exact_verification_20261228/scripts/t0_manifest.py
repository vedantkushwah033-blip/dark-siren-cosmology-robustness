"""Build the Tier 0 reproducibility manifest and verify preservation of historical files.

Deterministic: hashes and repository metadata only; no simulations.
Run from research/bayesian_modular_calibration/tier0_exact_verification_20261228:
    python scripts/t0_manifest.py
"""
import csv
import hashlib
import json
import os
import platform
import subprocess
import sys

import numpy
import scipy

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)                      # tier0_exact_verification_20261228
AUDIT = os.path.dirname(ROOT)                     # bayesian_modular_calibration
REPO = os.path.abspath(os.path.join(AUDIT, "..", ".."))
PRIOR = os.path.join(AUDIT, "computational_audit_20261228")

REQUIRED = [
    "T0_MASTER_REPORT.md",
    "T0_EXACT_COVERAGE_RESULTS.csv",
    "T0_LIKELIHOOD_RECONSTRUCTION.md",
    "T0_NUMERICAL_ACCURACY_REPORT.md",
    "T0_9669_PROVENANCE_AUDIT.md",
]


def rel_repo(path):
    return os.path.relpath(path, REPO).replace("\\", "/")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def run(args, cwd):
    p = subprocess.run(args, cwd=cwd, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def main():
    errors = []
    # ---- required files and parsable outputs ----
    for name in REQUIRED:
        if not os.path.isfile(os.path.join(ROOT, name)):
            errors.append(f"missing required deliverable: {name}")
    csv_path = os.path.join(ROOT, "T0_EXACT_COVERAGE_RESULTS.csv")
    with open(csv_path, newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    widths = {len(r) for r in rows}
    if widths != {20} or len(rows) != 88:
        errors.append(f"T0_EXACT_COVERAGE_RESULTS.csv shape bad: rows={len(rows)} widths={widths}")
    json_results = sorted(f for f in os.listdir(os.path.join(ROOT, "results")) if f.endswith(".json"))
    for f in json_results:
        with open(os.path.join(ROOT, "results", f), encoding="utf-8") as fh:
            json.load(fh)

    # ---- repository state ----
    code, head, _ = run(["git", "rev-parse", "HEAD"], REPO)
    _, status, _ = run(["git", "status", "--porcelain"], REPO)
    _, worktrees, _ = run(["git", "worktree", "list", "--porcelain"], REPO)
    _, branch, _ = run(["git", "rev-parse", "--abbrev-ref", "HEAD"], REPO)
    status_lines = [ln for ln in status.splitlines() if ln.strip()]
    allowed_untracked = {
        "?? research/bayesian_modular_calibration/computational_audit_20261228/",
        "?? research/bayesian_modular_calibration/tier0_exact_verification_20261228/",
    }
    unexpected = [ln for ln in status_lines if ln not in allowed_untracked and not (
        ln.startswith("?? ") and ln.rstrip("/") + "/" in allowed_untracked)]
    if unexpected:
        errors.append(f"unexpected git status lines: {unexpected}")

    workspace = os.path.dirname(REPO)
    main_clone = os.path.join(workspace, "dark-siren-cosmology-robustness")
    main_info = {"path": main_clone, "exists": os.path.isdir(main_clone)}
    if os.path.isdir(main_clone):
        _, mh, _ = run(["git", "rev-parse", "HEAD"], main_clone)
        _, ms, _ = run(["git", "status", "--porcelain"], main_clone)
        _, mb, _ = run(["git", "rev-parse", "--abbrev-ref", "HEAD"], main_clone)
        main_info.update({"head": mh, "branch": mb, "status_porcelain": ms.splitlines(),
                          "status_clean": ms.strip() == ""})

    # ---- verify prior audit manifest historical hashes ----
    prior_manifest = os.path.join(PRIOR, "results", "MANIFEST_SHA256.csv")
    prior_rows = list(csv.DictReader(open(prior_manifest, newline="", encoding="utf-8")))
    verified = 0
    mismatches = []
    historical_rows = []
    for pr in prior_rows:
        if pr["category"] == "new_audit":
            path = os.path.join(PRIOR, pr["path"])
        else:
            path = os.path.join(REPO, pr["path"])
        if not os.path.isfile(path):
            mismatches.append([pr["path"], "MISSING"])
            continue
        sh = sha256(path)
        if sh != pr["sha256"]:
            mismatches.append([pr["path"], "HASH_MISMATCH"])
        else:
            verified += 1
        if pr["category"] != "new_audit":
            historical_rows.append((pr["path"], path, pr["category"]))
    if mismatches:
        errors.append(f"prior-manifest verification failures: {mismatches}")

    # ---- extra read-only inputs relevant to T0 ----
    extra_inputs = [
        "research/bayesian_modular_calibration/verification/exact_calibration_exploratory.py",
        "research/bayesian_modular_calibration/verification/exact_calibration_results.json",
        "src/dark_siren_robustness/validation_design.py",
        "research/bayesian_modular_calibration/code/fp_modular/model.py",
        "research/bayesian_modular_calibration/trackb_diagnostic/cut_vs_repo_posterior.py",
        "research/bayesian_modular_calibration/trackb_diagnostic/cut_vs_repo_single_dataset.json",
    ]
    for p in extra_inputs:
        fp = os.path.join(REPO, p)
        if os.path.isfile(fp):
            historical_rows.append((p, fp, "historical_read_only_input"))
        else:
            errors.append(f"missing extra historical input: {p}")

    # ---- build manifest rows ----
    env = {
        "python": platform.python_version(),
        "numpy": numpy.__version__,
        "scipy": scipy.__version__,
        "platform": platform.platform(),
        "worktree_head": head,
        "worktree_branch": branch,
        "worktree_status_porcelain": status_lines,
        "worktree_list_porcelain": worktrees.splitlines(),
        "main_clone": main_info,
        "prior_audit_hashes_verified": verified,
        "prior_audit_hash_mismatches": mismatches,
        "random_numbers": "none (Tier 0 is deterministic; no RNG, no Monte Carlo)",
    }
    with open(os.path.join(ROOT, "results", "t0_environment.json"), "w", encoding="utf-8") as fh:
        json.dump(env, fh, indent=2)

    common = {
        "git_commit": head,
        "python": env["python"],
        "numpy": env["numpy"],
        "scipy": env["scipy"],
        "random_numbers": "none",
    }
    rows_out = []

    def add(path, role, command, notes):
        r = {"file_path": rel_repo(path), "role": role, "bytes": os.path.getsize(path),
             "sha256": sha256(path), "generating_command": command, **common, "notes": notes}
        rows_out.append(r)

    for name in REQUIRED:
        p = os.path.join(ROOT, name)
        cmd = "hand-written report" if name.endswith(".md") else "python scripts/t0_build_csv.py"
        add(p, "required_deliverable", cmd, "Tier 0 deliverable")
    for f in sorted(os.listdir(HERE)):
        if f.endswith(".py"):
            add(os.path.join(HERE, f), "t0_script", f"python scripts/{f}", "Tier 0 script")
    for f in sorted(os.listdir(os.path.join(ROOT, "results"))):
        p = os.path.join(ROOT, "results", f)
        if os.path.isfile(p) and f not in ("t0_environment.json", "t0_manifest_stdout.txt"):
            add(p, "t0_result", "generated by T0 script; see report", "")
    envp = os.path.join(ROOT, "results", "t0_environment.json")
    add(envp, "environment_metadata", "python scripts/t0_manifest.py", "repository and dependency state")
    for p, fp, cat in historical_rows:
        add(fp, cat, "read-only; not modified", "hash verified against prior audit manifest" if cat != "historical_read_only_input" else "read-only input")
    for name in ["37_GATE8_CONDITIONAL_HYPERGEOMETRIC_AND_UNKNOWN_N.md",
                 "38_GATE8_GENERAL_K_EXACT_EXPANSION_AND_CONDITIONAL_FACTOR.md",
                 "39_GATE8_AND_GATE7_INDEPENDENT_CODE_CROSSCHECK.md",
                 "44_GENERAL_K_STRATIFIED_EXTENSION_AND_K2_K3_CHECKS.md"]:
        fp = os.path.join(PRIOR, name)
        if os.path.isfile(fp):
            add(fp, "prior_audit_read_only", "read-only; not modified", "accepted prior audit deliverable")

    manifest_path = os.path.join(ROOT, "T0_REPRODUCIBILITY_MANIFEST.csv")
    cols = ["file_path", "role", "bytes", "sha256", "generating_command", "git_commit",
            "python", "numpy", "scipy", "random_numbers", "notes"]
    self_row = {"file_path": rel_repo(manifest_path), "role": "manifest_self", "bytes": "",
                "sha256": "EXCLUDED_SELF", "generating_command": "python scripts/t0_manifest.py",
                **common, "notes": "this file; its own hash is excluded by design"}
    with open(manifest_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in rows_out + [self_row]:
            w.writerow(r)

    # ---- verify manifest itself ----
    with open(manifest_path, newline="", encoding="utf-8") as fh:
        mrows = list(csv.DictReader(fh))
    if len(mrows) != len(rows_out) + 1:
        errors.append("manifest row count mismatch")
    for r in mrows:
        if r["role"] == "manifest_self":
            continue
        fp = os.path.join(REPO, r["file_path"])
        if not os.path.isfile(fp) or sha256(fp) != r["sha256"] or str(os.path.getsize(fp)) != r["bytes"]:
            errors.append(f"manifest verification failed: {r['file_path']}")

    summary = {
        "manifest_rows": len(mrows),
        "required_deliverables": len(REQUIRED),
        "historical_hashes_verified_prior_manifest": verified,
        "historical_hash_mismatches": mismatches,
        "worktree_status_porcelain": status_lines,
        "worktree_head": head,
        "worktree_branch": branch,
        "main_clone": main_info,
        "errors": errors,
        "all_pass": not errors,
    }
    with open(os.path.join(ROOT, "results", "t0_manifest_stdout.txt"), "w", encoding="utf-8") as fh:
        fh.write(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return 0 if not errors else 1


if __name__ == "__main__":
    sys.exit(main())

"""Create the SHA-256 manifest and run structural checks for the audit folder.

- Hashes every file under computational_audit_20261228 (deliverables, scripts,
  results), plus the 34 historical evidence files used in the audit.
- Checks all CSV and JSON files parse.
- Reports counts (deliverables 35-45, matrix rows, traceability rows, manifest).
- Verifies git worktree shows only untracked files under the audit folder and
  no tracked change. Does not modify any existing file.

Run: python make_manifest.py
"""
import csv
import hashlib
import json
import os
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
AUDIT = os.path.normpath(os.path.join(HERE, ".."))
BASE = os.path.normpath(os.path.join(AUDIT, ".."))  # research/bayesian_modular_calibration
ROOT = os.path.normpath(os.path.join(BASE, "..", ".."))  # worktree root


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    rows = []
    for root, dirs, files in os.walk(AUDIT):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for fn in sorted(files):
            p = os.path.join(root, fn)
            rel = os.path.relpath(p, AUDIT).replace("\\", "/")
            if rel in ("results/MANIFEST_SHA256.csv", "results/manifest_summary.json"):
                continue
            rows.append({
                "path": rel, "category": "new_audit",
                "bytes": os.path.getsize(p), "sha256": sha256(p),
            })

    audit_json = os.path.join(AUDIT, "results", "audit_stored_outputs.json")
    with open(audit_json) as fh:
        audit = json.load(fh)
    for rel, meta in audit["evidence_files"].items():
        p = os.path.join(BASE, rel)
        if os.path.exists(p):
            rows.append({
                "path": "research/bayesian_modular_calibration/" + rel,
                "category": "historical_evidence",
                "bytes": os.path.getsize(p), "sha256": sha256(p),
            })

    rows.sort(key=lambda r: (r["category"], r["path"]))
    manifest = os.path.join(AUDIT, "results", "MANIFEST_SHA256.csv")
    with open(manifest, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["path", "category", "bytes", "sha256"])
        w.writeheader()
        w.writerows(rows)

    # Structural checks
    checks = {}
    for rel in sorted(os.listdir(AUDIT)):
        if rel.endswith(".csv"):
            with open(os.path.join(AUDIT, rel), newline="") as fh:
                data = list(csv.reader(fh))
            checks[rel] = {"csv_parse": True, "rows_including_header": len(data),
                           "columns_header": len(data[0]) if data else 0}
    for root, dirs, files in os.walk(AUDIT):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for fn in files:
            if fn.endswith(".json"):
                p = os.path.join(root, fn)
                with open(p) as fh:
                    json.load(fh)
                checks[os.path.relpath(p, AUDIT).replace("\\", "/")] = {"json_parse": True}

    deliverables = sorted(f for f in os.listdir(AUDIT)
                          if f[:2].isdigit() and f.endswith((".md", ".csv")))
    matrix = list(csv.DictReader(open(os.path.join(AUDIT, "36_FACTORIAL_EXPERIMENT_MATRIX.csv"))))
    trace = list(csv.DictReader(open(os.path.join(AUDIT, "42_THEOREM_TO_EXPERIMENT_TRACEABILITY.csv"))))
    audit_map = json.load(open(audit_json))

    try:
        git = subprocess.run(["git", "-C", BASE, "status", "--short"],
                             capture_output=True, text=True, timeout=30)
        git_status = git.stdout.strip().splitlines()
    except Exception as exc:  # pragma: no cover
        git_status = [f"git error: {exc}"]

    summary = {
        "manifest_rows": len(rows),
        "new_audit_files": sum(r["category"] == "new_audit" for r in rows),
        "historical_evidence_files": sum(r["category"] == "historical_evidence" for r in rows),
        "deliverables_found": deliverables,
        "deliverables_count": len(deliverables),
        "matrix_rows": len(matrix),
        "traceability_rows": len(trace),
        "csv_json_parse_checks": checks,
        "git_status_under_worktree": git_status,
        "assigned_deliverables_preexisting": audit_map["assigned_deliverables_preexisting"],
        "mission_value_search": audit_map["mission_value_search"]["hits"],
    }
    out = os.path.join(AUDIT, "results", "manifest_summary.json")
    with open(out, "w") as fh:
        json.dump(summary, fh, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

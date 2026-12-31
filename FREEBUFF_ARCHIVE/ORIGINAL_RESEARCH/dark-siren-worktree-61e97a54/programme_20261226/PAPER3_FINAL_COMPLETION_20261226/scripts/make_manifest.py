"""Build results/inventory_hashes.csv and verify deliverables parse."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "inventory_hashes.csv"

EXPECTED_DELIVERABLES = [
    "00_FINAL_EXECUTIVE_REPORT.md",
    "01_COMPLETE_PAPER3_FILE_INVENTORY.md",
    "02_PROVENANCE_AND_REPRODUCIBILITY_AUDIT.md",
    "03_ESTIMAND_AND_TARGET_FRAMEWORK.md",
    "04_HT_HAJEK_AND_MISSPECIFICATION_DERIVATIONS.md",
    "05_NONLINEAR_DARK_SIREN_LIMITING_THEORY.md",
    "06_WEAK_OVERLAP_THEORETICAL_ANALYSIS.md",
    "07_UNCONDITIONAL_FAILURE_AND_EMPTY_STRATUM_RESULTS.md",
    "08_COMPETING_ESTIMATOR_COMPARISON.md",
    "09_PRIOR_ART_AND_ORIGINALITY_MATRIX.md",
    "10_CLAIM_TO_EVIDENCE_LEDGER.csv",
    "11_INDEPENDENT_SIMULATION_REPRODUCIBILITY_REPORT.md",
    "12_COUNTEREXAMPLES_AND_FAILURES.md",
    "13_UNRESOLVED_MATHEMATICAL_QUESTIONS.md",
    "14_FINAL_PUBLICATION_DECISION.md",
    "15_FINAL_MANUSCRIPT_STATUS.md",
]

FOLDERS = ["scripts", "results", "figures", "raw"]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    missing = [name for name in EXPECTED_DELIVERABLES if not (ROOT / name).exists()]
    if missing:
        raise SystemExit(f"missing deliverables: {missing}")

    # Parse checks.
    rows = []
    for name in EXPECTED_DELIVERABLES:
        p = ROOT / name
        rows.append(dict(path=name, kind="deliverable", bytes=p.stat().st_size, sha256=sha256(p)))
    for folder in FOLDERS:
        for p in sorted((ROOT / folder).iterdir()):
            if p.is_file() and p.name != OUT.name and not p.name.startswith("."):
                rows.append(dict(path=p.relative_to(ROOT).as_posix(), kind=folder,
                                 bytes=p.stat().st_size, sha256=sha256(p)))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["path", "kind", "bytes", "sha256"])
        w.writeheader()
        w.writerows(rows)

    # Confirm every CSV and JSON parses.
    for p in sorted((ROOT / "results").glob("*.csv")):
        with p.open(newline="", encoding="utf-8") as f:
            list(csv.reader(f))
    for p in sorted((ROOT / "results").glob("*.json")):
        json.loads(p.read_text(encoding="utf-8"))
    with (ROOT / "10_CLAIM_TO_EVIDENCE_LEDGER.csv").open(newline="", encoding="utf-8") as f:
        ledger = list(csv.DictReader(f))
    print("deliverables:", len(EXPECTED_DELIVERABLES), "ledger rows:", len(ledger))
    print("manifest rows:", len(rows), "->", OUT.relative_to(ROOT).as_posix())


if __name__ == "__main__":
    main()

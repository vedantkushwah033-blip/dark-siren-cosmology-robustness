#!/usr/bin/env python3
"""Independent arithmetic audit of the archived Paper 2 FPC aggregate TSV.

This script does not reproduce the original simulation. It checks the internal
oracle identity and recomputes design-matched empirical/oracle group summaries.
"""
from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        type=Path,
        default=Path("data/fpc_uploaded_output_2026-11-30.tsv"),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("research/paper2/archived_table_group_audit_2026-12-05.csv"),
    )
    args = parser.parse_args()

    with args.input.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 496:
        raise SystemExit(f"Expected 496 archived data rows; found {len(rows)}")

    max_identity_error = 0.0
    groups: dict[tuple[str, str, str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        M, n = int(row["M"]), int(row["n"])
        oracle_fpc = float(row["or_fpc"])
        oracle_no_fpc = float(row["or_nofpc"])
        identity_error = abs(oracle_no_fpc / oracle_fpc - M / (M - n))
        max_identity_error = max(max_identity_error, identity_error)
        groups[(row["test"], row["M"], row["n"], row["zc"], row["kind"])].append(row)

    if max_identity_error > 1e-12:
        raise SystemExit(f"Oracle identity failed: max error={max_identity_error:.6g}")
    if len(groups) != 32:
        raise SystemExit(f"Expected 32 setting groups; found {len(groups)}")

    fields = [
        "design", "M", "n", "zc", "model", "n_rows",
        "empirical_to_design_matched_oracle_mean", "ratio_min", "ratio_max",
        "n_ok_min", "n_ok_max",
    ]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for key, group in sorted(groups.items()):
            design, M, n, zc, model = key
            denominator = "or_fpc" if design == "T1" else "or_nofpc"
            ratios = [float(row["emp"]) / float(row[denominator]) for row in group]
            writer.writerow({
                "design": design,
                "M": M,
                "n": n,
                "zc": zc,
                "model": model,
                "n_rows": len(group),
                "empirical_to_design_matched_oracle_mean": f"{sum(ratios)/len(ratios):.12g}",
                "ratio_min": f"{min(ratios):.12g}",
                "ratio_max": f"{max(ratios):.12g}",
                "n_ok_min": min(int(row["n_ok"]) for row in group),
                "n_ok_max": max(int(row["n_ok"]) for row in group),
            })

    print(f"rows={len(rows)}")
    print(f"groups={len(groups)}")
    print(f"max_oracle_identity_abs_error={max_identity_error:.12g}")
    print(f"output={args.output}")


if __name__ == "__main__":
    main()

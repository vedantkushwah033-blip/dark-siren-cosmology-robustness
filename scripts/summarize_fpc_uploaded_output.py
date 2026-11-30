#!/usr/bin/env python3
"""Summarize the archived FPC output table with design-matched oracle variances.

Usage:
  python scripts/summarize_fpc_uploaded_output.py data/fpc_uploaded_output_2026-11-30.tsv

T1 compares empirical variance with or_fpc.
T2 compares empirical variance with or_nofpc.
This script reports descriptive group summaries only; it cannot recover
replicate-level Monte Carlo uncertainty from the aggregated source table.
"""
import csv
import math
import sys
from collections import defaultdict

REQUIRED = {
    "test", "M", "n", "zc", "kind", "unit", "n_ok", "emp",
    "or_fpc", "or_nofpc", "mean_sand", "mean_sand_fpc",
    "cov95_sand", "cov95_sand_fpc",
}


def main(path):
    groups = defaultdict(list)
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or not REQUIRED.issubset(reader.fieldnames):
            raise SystemExit("Input does not contain the expected columns.")
        for row in reader:
            for key in ("M", "n", "unit", "n_ok"):
                row[key] = int(row[key])
            for key in ("zc", "emp", "or_fpc", "or_nofpc",
                        "mean_sand", "mean_sand_fpc",
                        "cov95_sand", "cov95_sand_fpc"):
                row[key] = float(row[key])
            groups[(row["test"], row["M"], row["n"],
                    row["zc"], row["kind"])].append(row)

    fields = [
        "test", "M", "n", "zc", "model", "units", "n_ok_min",
        "n_ok_max", "empirical_variance", "oracle_design_variance",
        "oracle_fpc", "oracle_no_fpc", "empirical_over_design_oracle",
        "relative_excess_pct", "between_frame_ratio_sd",
        "coverage_fpc", "coverage_no_fpc",
    ]
    writer = csv.DictWriter(sys.stdout, fieldnames=fields)
    writer.writeheader()

    for key in sorted(groups):
        rows = groups[key]
        test, M, n, zc, model = key
        avg = lambda name: sum(r[name] for r in rows) / len(rows)
        oracle_name = "or_fpc" if test == "T1" else "or_nofpc"
        empirical = avg("emp")
        oracle = avg(oracle_name)
        ratio = empirical / oracle
        frame_ratios = [r["emp"] / r[oracle_name] for r in rows]
        if len(frame_ratios) > 1:
            sd = math.sqrt(sum((x - ratio) ** 2 for x in frame_ratios)
                           / (len(frame_ratios) - 1))
        else:
            sd = ""
        writer.writerow({
            "test": test, "M": M, "n": n, "zc": zc, "model": model,
            "units": len(rows),
            "n_ok_min": min(r["n_ok"] for r in rows),
            "n_ok_max": max(r["n_ok"] for r in rows),
            "empirical_variance": empirical,
            "oracle_design_variance": oracle,
            "oracle_fpc": avg("or_fpc"),
            "oracle_no_fpc": avg("or_nofpc"),
            "empirical_over_design_oracle": ratio,
            "relative_excess_pct": 100 * (ratio - 1),
            "between_frame_ratio_sd": sd,
            "coverage_fpc": avg("cov95_sand_fpc"),
            "coverage_no_fpc": avg("cov95_sand"),
        })


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(sys.argv[1])

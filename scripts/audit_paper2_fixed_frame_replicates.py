#!/usr/bin/env python3
"""Independent reconstruction audit for the Paper 2 raw SRSWOR replicate ledger."""
from __future__ import annotations
import argparse, csv, hashlib, json
from pathlib import Path
import numpy as np


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--directory", type=Path,
                   default=Path("research/paper2/experiments/fixed_frame_srswor_2026-12-05_rep10000"))
    args = p.parse_args()
    d = args.directory
    raw, summary, manifest = d / "replicate_estimates.csv", d / "design_summary.csv", d / "manifest.json"
    rows, summaries = read_csv(raw), read_csv(summary)
    meta = json.loads(manifest.read_text(encoding="utf-8"))
    if digest(raw) != meta["raw_csv_sha256"] or digest(summary) != meta["summary_csv_sha256"]:
        raise SystemExit("SHA-256 mismatch against manifest.")
    if len(rows) != meta["attempted_fits_total"] or len(rows) != 30000:
        raise SystemExit(f"Unexpected raw row count: {len(rows)}")
    expected_sizes = [int(x) for x in meta["sample_sizes"]]
    audit = {"raw_rows": len(rows), "groups": [], "checks_passed": True}
    for n in expected_sizes:
        group = [r for r in rows if int(r["n"]) == n]
        if len(group) != meta["replicates_per_size"]:
            raise SystemExit(f"n={n}: wrong attempted count {len(group)}")
        successful = [r for r in group if r["status"] == "success"]
        if len(successful) < 2:
            raise SystemExit(f"n={n}: fewer than two successful fits")
        if len(successful) != len(group):
            # Failures are permitted in principle, but must remain counted and
            # summary statistics must use successful fits only.
            pass
        arr = np.asarray([[float(r["beta0_hat"]), float(r["beta1_hat"])] for r in successful])
        cov = np.cov(arr, rowvar=False, ddof=1)
        mean = arr.mean(axis=0)
        s = next(x for x in summaries if int(x["n"]) == n)
        checks = {
            "successful_count": len(successful) == int(s["successful"]),
            "failed_count": len(group) - len(successful) == int(s["failed"]),
            "cov00": np.isclose(cov[0, 0], float(s["emp_cov_00"]), rtol=1e-10, atol=1e-12),
            "cov01": np.isclose(cov[0, 1], float(s["emp_cov_01"]), rtol=1e-10, atol=1e-12),
            "cov11": np.isclose(cov[1, 1], float(s["emp_cov_11"]), rtol=1e-10, atol=1e-12),
            "mean_error0": np.isclose(mean[0] - float(s["beta0_frame_target"]), float(s["beta0_mean_error"]), rtol=1e-10, atol=1e-12),
            "mean_error1": np.isclose(mean[1] - float(s["beta1_frame_target"]), float(s["beta1_mean_error"]), rtol=1e-10, atol=1e-12),
        }
        checks = {key: bool(value) for key, value in checks.items()}
        if not all(checks.values()):
            raise SystemExit(f"n={n}: independent reconstruction failed: {checks}")
        audit["groups"].append({"n": n, "attempted": len(group), "successful": len(successful),
                                "failed": len(group)-len(successful),
                                "reconstructed_covariance": cov.tolist(),
                                "reconstructed_mean_error": (mean - np.array([
                                    float(s["beta0_frame_target"]), float(s["beta1_frame_target"])
                                ])).tolist(), "checks": checks})
    out = d / "independent_audit.json"
    audit["raw_sha256"] = digest(raw)
    audit["summary_sha256"] = digest(summary)
    out.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(audit, indent=2, sort_keys=True))
    print(f"independent_audit={out}")


if __name__ == "__main__":
    main()

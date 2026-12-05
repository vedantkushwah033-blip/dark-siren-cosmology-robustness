#!/usr/bin/env python3
"""Independent reconstruction and integrity audit for rare-event Paper 2 runs."""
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


def load(path: Path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def audit_scenario(d: Path) -> dict:
    raw, summary, manifest = d / "replicate_estimates.csv", d / "design_summary.csv", d / "manifest.json"
    rows, summaries = load(raw), load(summary)
    meta = json.loads(manifest.read_text(encoding="utf-8"))
    if digest(raw) != meta["raw_csv_sha256"] or digest(summary) != meta["summary_csv_sha256"]:
        raise SystemExit(f"{d}: manifest checksum mismatch")
    if len(rows) != meta["attempted_fits_total"]:
        raise SystemExit(f"{d}: raw attempt count mismatch")
    out = {"scenario": meta["scenario"], "raw_rows": len(rows), "checks_passed": True, "groups": []}
    for n in meta["sample_sizes"]:
        n = int(n)
        group = [r for r in rows if int(r["n"]) == n]
        summ = next((x for x in summaries if int(x["n"]) == n), None)
        if summ is None or len(group) != int(meta["replicates_per_size"]):
            raise SystemExit(f"{d}: group n={n} missing or wrong length")
        counts: dict[str, int] = {}
        for row in group:
            counts[row["status"]] = counts.get(row["status"], 0) + 1
        recorded = json.loads(summ["failure_status_counts"])
        if counts != recorded:
            raise SystemExit(f"{d}: status counts mismatch at n={n}: {counts} vs {recorded}")
        success = [r for r in group if r["status"] == "success"]
        if len(success) != int(summ["successful"]) or len(group)-len(success) != int(summ["failed"]):
            raise SystemExit(f"{d}: fit count mismatch at n={n}")
        checks = {"attempt_count": len(group) == int(meta["replicates_per_size"]),
                  "status_count_reconstruction": counts == recorded,
                  "success_failure_totals": len(success) + (len(group)-len(success)) == len(group)}
        one_arr = np.asarray([[float(r["beta0_one_step"]), float(r["beta1_one_step"])] for r in group])
        one_cov = np.cov(one_arr, rowvar=False, ddof=1)
        one_mean = one_arr.mean(axis=0)
        if len(success) >= 2:
            arr = np.asarray([[float(r["beta0_hat"]), float(r["beta1_hat"])] for r in success])
            cov = np.cov(arr, rowvar=False, ddof=1)
            mean = arr.mean(axis=0)
            checks.update({
                "cov00": bool(np.isclose(cov[0,0], float(summ["emp_cov_00_success_only"]), rtol=1e-10, atol=1e-12)),
                "cov01": bool(np.isclose(cov[0,1], float(summ["emp_cov_01_success_only"]), rtol=1e-10, atol=1e-12)),
                "cov11": bool(np.isclose(cov[1,1], float(summ["emp_cov_11_success_only"]), rtol=1e-10, atol=1e-12)),
                "mean0": bool(np.isclose(mean[0] - float(summ["beta0_frame_target"]), float(summ["beta0_mean_error_success_only"]), rtol=1e-10, atol=1e-12)),
                "mean1": bool(np.isclose(mean[1] - float(summ["beta1_frame_target"]), float(summ["beta1_mean_error_success_only"]), rtol=1e-10, atol=1e-12)),
            })
            checks.update({
                "one_step_cov00": bool(np.isclose(one_cov[0,0], float(summ["one_step_emp_cov_00_all_draws"]), rtol=1e-10, atol=1e-12)),
                "one_step_cov01": bool(np.isclose(one_cov[0,1], float(summ["one_step_emp_cov_01_all_draws"]), rtol=1e-10, atol=1e-12)),
                "one_step_cov11": bool(np.isclose(one_cov[1,1], float(summ["one_step_emp_cov_11_all_draws"]), rtol=1e-10, atol=1e-12)),
                "one_step_mean0": bool(np.isclose(one_mean[0] - float(summ["beta0_frame_target"]), float(summ["one_step_mean_error0_all_draws"]), rtol=1e-10, atol=1e-12)),
                "one_step_mean1": bool(np.isclose(one_mean[1] - float(summ["beta1_frame_target"]), float(summ["one_step_mean_error1_all_draws"]), rtol=1e-10, atol=1e-12)),
            })
        if not all(checks.values()):
            raise SystemExit(f"{d}: failed reconstruction at n={n}: {checks}")
        out["groups"].append({"n": n, "attempted": len(group), "successful": len(success),
                              "failed": len(group)-len(success), "status_counts": counts,
                              "one_step_covariance": one_cov.tolist(),
                              "one_step_mean_error": (one_mean - np.array([float(summ["beta0_frame_target"]), float(summ["beta1_frame_target"])] )).tolist(),
                              "checks": checks})
    out["raw_sha256"] = digest(raw)
    out["summary_sha256"] = digest(summary)
    (d / "independent_audit.json").write_text(json.dumps(out, indent=2, sort_keys=True)+"\n", encoding="utf-8")
    return out


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root", type=Path, default=Path("research/paper2/experiments/rare_event_srswor_2026-12-05_multiframe5seed_n1000"))
    args=p.parse_args()
    scenarios=[audit_scenario(d) for d in sorted(x for x in args.root.iterdir() if x.is_dir())]
    index={"checks_passed": all(x["checks_passed"] for x in scenarios),
           "scenario_audits": scenarios, "total_raw_rows": sum(x["raw_rows"] for x in scenarios)}
    (args.root/"independent_audit_index.json").write_text(json.dumps(index,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(index,indent=2,sort_keys=True))


if __name__=="__main__":
    main()

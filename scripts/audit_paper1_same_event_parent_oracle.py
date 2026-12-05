#!/usr/bin/env python3
"""Independent same-event finite-parent oracle audit for Paper 1.

Input: the ZIP artifact from workflow run 44411667480.
Outputs: replicate-level full-parent oracle posteriors, summary, paired contrasts,
and a SHA-256 manifest. This is a discrete finite-parent mixture oracle (no KDE),
using only truth-only parent redshifts and observable GW distances.
"""
from __future__ import annotations
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.special import logsumexp, ndtr
from scipy.stats import norm, t

C_KM_S = 299792.458

def read_csv(zf: zipfile.ZipFile, name: str) -> pd.DataFrame:
    return pd.read_csv(zf.open(name))

def quantiles_from_density(grid: np.ndarray, loglike: np.ndarray) -> dict[str, float]:
    density = np.exp(loglike - np.max(loglike))
    density /= trapezoid(density, grid)
    cdf = np.r_[0.0, np.cumsum(0.5 * (density[1:] + density[:-1]) * np.diff(grid))]
    cdf /= cdf[-1]
    probs = np.array([.025, .05, .16, .50, .84, .95, .975])
    values = np.interp(probs, cdf, grid)
    return dict(zip(("q025","q05","q16","median","q84","q95","q975"), map(float, values)))

def oracle_for_cell(zf: zipfile.ZipFile, cell: str, grid: np.ndarray) -> dict:
    cfg = json.loads(zf.read(f"replicates/{cell}/config.json"))
    parent = read_csv(zf, f"replicates/{cell}/truth/analysis_parent_truth.csv")
    events = read_csv(zf, f"replicates/{cell}/observable/gw_events_observed.csv")
    gen = cfg["analysis_generator_config"]
    z = parent.redshift.to_numpy(float)
    zmin, zmax = map(float, gen["redshift_domain"])
    sigma = float(gen["sigma_mpc"])
    threshold = float(gen["detection_threshold_mpc"])
    h0_true = float(gen["h0_true_km_s_mpc"])
    base = 1.0 + 1.5 * (z - zmin) / (zmax - zmin)
    means = C_KM_S * z[:, None] / grid[None, :]
    logw = np.log(base) - logsumexp(np.log(base))
    log_detection = logsumexp(
        np.log(ndtr((means - threshold) / sigma)) + logw[:, None], axis=0
    )
    log_num = np.zeros(grid.size)
    for d in events.distance_mpc.to_numpy(float):
        logpdf = norm.logpdf(d, loc=means, scale=sigma)
        log_num += logsumexp(logpdf + logw[:, None], axis=0)
    q = quantiles_from_density(grid, log_num - len(events) * log_detection)
    return {"median_bias": q["median"] - h0_true,
            "covered68": q["q16"] <= h0_true <= q["q84"],
            "covered90": q["q05"] <= h0_true <= q["q95"],
            "covered95": q["q025"] <= h0_true <= q["q975"], **q}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("artifact_zip", type=Path)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--grid-points", type=int, default=561)
    args = ap.parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    grid = np.linspace(20.0, 300.0, args.grid_points)
    with zipfile.ZipFile(args.artifact_zip) as zf:
        manifest = json.loads(zf.read("manifest.json"))
        bad = [n for n, h in manifest.items()
               if hashlib.sha256(zf.read(n)).hexdigest() != h]
        if bad:
            raise AssertionError(f"aggregate artifact manifest mismatch: {bad[:10]}")
        ledger = read_csv(zf, "replicate_ledger.csv")
        rows = []
        for rep in sorted(ledger.replicate.unique()):
            cell = f"gm1_n100_r{int(rep):03d}"
            result = oracle_for_cell(zf, cell, grid)
            rows.append({"replicate": int(rep), **result})
        oracle = pd.DataFrame(rows)
        # Validate that parent redshifts and observed events are invariant across
        # curvature and validation-size arms for every paired replicate.
        for rep in sorted(ledger.replicate.unique()):
            ref = f"gm1_n100_r{int(rep):03d}"
            p0 = read_csv(zf, f"replicates/{ref}/truth/analysis_parent_truth.csv").redshift.to_numpy()
            e0 = read_csv(zf, f"replicates/{ref}/observable/gw_events_observed.csv").distance_mpc.to_numpy()
            for gamma in ("gp0", "gp1"):
                for nval in (100, 500):
                    cell = f"{gamma}_n{nval}_r{int(rep):03d}"
                    p = read_csv(zf, f"replicates/{cell}/truth/analysis_parent_truth.csv").redshift.to_numpy()
                    e = read_csv(zf, f"replicates/{cell}/observable/gw_events_observed.csv").distance_mpc.to_numpy()
                    if not np.array_equal(p0, p) or not np.array_equal(e0, e):
                        raise AssertionError(f"paired parent/event mismatch: {cell}")
        oracle.to_csv(out / "same_event_full_parent_oracle_561grid.csv", index=False)
        success = ledger[ledger.status == "SUCCESS"]
        merged = success.merge(oracle[["replicate","median_bias","covered68","covered90","covered95"]],
                               on="replicate", suffixes=("_estimated","_oracle"))
        paired = []
        for (gamma, nval), g in merged.groupby(["gamma","n_validation"]):
            delta = g.median_bias_estimated.to_numpy(float) - g.median_bias_oracle.to_numpy(float)
            mean = float(delta.mean())
            se = float(delta.std(ddof=1) / np.sqrt(len(delta)))
            crit = float(t.ppf(.975, len(delta)-1))
            paired.append({"gamma": gamma, "n_validation": int(nval), "n": len(delta),
                "estimated_bias": float(g.median_bias_estimated.mean()),
                "oracle_bias": float(g.median_bias_oracle.mean()),
                "estimated_minus_oracle_bias": mean, "mcse": se,
                "ci95_low": mean-crit*se, "ci95_high": mean+crit*se,
                "estimated_coverage68": float(g.covered68_estimated.mean()),
                "oracle_coverage68": float(g.covered68_oracle.mean())})
        pd.DataFrame(paired).to_csv(out / "paired_estimated_vs_parent_oracle.csv", index=False)
        summary = {"status":"RECONSTRUCTED",
            "method":"exact discrete finite-parent host mixture; shared event set; selection-normalized likelihood",
            "grid_points":args.grid_points, "h0_grid":[20.0,300.0],
            "replicates":len(oracle),
            "mean_median_bias":float(oracle.median_bias.mean()),
            "rmse":float(np.sqrt(np.mean(oracle.median_bias.to_numpy()**2))),
            "coverage68":float(oracle.covered68.mean()),
            "coverage90":float(oracle.covered90.mean()),
            "coverage95":float(oracle.covered95.mean()),
            "max_281_vs_selected_grid_median_difference":"recompute with --grid-points 281 for explicit comparison"}
        (out / "oracle_summary.json").write_text(json.dumps(summary, indent=2))
        hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                  for p in sorted(out.iterdir()) if p.is_file() and p.name != "manifest.json"}
        (out / "manifest.json").write_text(json.dumps(hashes, indent=2, sort_keys=True))
        print(json.dumps(summary, indent=2))
        print(pd.DataFrame(paired).to_string(index=False))

if __name__ == "__main__":
    main()

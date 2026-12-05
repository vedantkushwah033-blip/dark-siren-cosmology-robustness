#!/usr/bin/env python3
"""New, explicitly exploratory fixed-frame SRSWOR logistic-MLE experiment.
# 2026-12-05 extension: 10000-draw run, batch MC errors, durable output path.

This is NOT a reproduction of the missing original generator. It studies one
pre-registered synthetic finite frame and compares the empirical design
covariance of the nonlinear validation-sample MLE with its first-order
finite-frame linearization. All attempted replicates, including failures, are
written to a raw CSV.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
from pathlib import Path

import numpy as np


def expit(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    pos = x >= 0
    out[pos] = 1.0 / (1.0 + np.exp(-x[pos]))
    ex = np.exp(x[~pos])
    out[~pos] = ex / (1.0 + ex)
    return out


def loglik(beta: np.ndarray, X: np.ndarray, y: np.ndarray) -> float:
    eta = X @ beta
    return float(np.sum(y * eta - np.logaddexp(0.0, eta)))


def fit_logistic_mle(X: np.ndarray, y: np.ndarray, *,
                     max_iter: int = 100, tol: float = 1e-9
                     ) -> tuple[np.ndarray | None, str, int, float]:
    """Unpenalized Newton fit with step halving; no silent regularization."""
    beta = np.zeros(X.shape[1], dtype=float)
    for iteration in range(1, max_iter + 1):
        p = expit(X @ beta)
        score = X.T @ (y - p)
        information = X.T @ (X * (p * (1.0 - p))[:, None])
        if not np.all(np.isfinite(information)):
            return None, "nonfinite_information", iteration, float(np.linalg.norm(score))
        try:
            step = np.linalg.solve(information, score)
        except np.linalg.LinAlgError:
            return None, "singular_information", iteration, float(np.linalg.norm(score))
        old_ll = loglik(beta, X, y)
        scale = 1.0
        accepted = False
        while scale >= 2.0 ** -25:
            candidate = beta + scale * step
            if np.max(np.abs(candidate)) > 30:
                scale *= 0.5
                continue
            if loglik(candidate, X, y) >= old_ll - 1e-12:
                beta = candidate
                accepted = True
                break
            scale *= 0.5
        if not accepted:
            return None, "line_search_failed", iteration, float(np.linalg.norm(score))
        p_new = expit(X @ beta)
        score_new = X.T @ (y - p_new)
        if np.linalg.norm(score_new, ord=np.inf) <= tol * (1.0 + len(y)):
            return beta, "success", iteration, float(np.linalg.norm(score_new))
        if np.linalg.norm(scale * step, ord=np.inf) <= tol * (1.0 + np.linalg.norm(beta, ord=np.inf)):
            if np.linalg.norm(score_new, ord=np.inf) <= 1e-6 * (1.0 + len(y)):
                return beta, "success", iteration, float(np.linalg.norm(score_new))
    return None, "max_iter", max_iter, float(np.linalg.norm(X.T @ (y - expit(X @ beta))))


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--replicates", type=int, default=10000)
    parser.add_argument("--seed", type=int, default=20261205)
    parser.add_argument("--M", type=int, default=1500)
    parser.add_argument("--output-dir", type=Path,
                        default=Path("research/paper2/experiments/fixed_frame_srswor_2026-12-05_rep10000"))
    args = parser.parse_args()
    if args.M < 100 or args.replicates < 100:
        raise SystemExit("Require M >= 100 and at least 100 replicates.")
    if args.replicates > 100000:
        raise SystemExit("Replicate count exceeds the safety cap (100000).")

    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    # One realized finite frame; conditional design inference is the estimand.
    z = rng.normal(size=args.M)
    X = np.column_stack((np.ones(args.M), z))
    beta_generator = np.array([-0.60, 0.90])
    y = rng.binomial(1, expit(X @ beta_generator)).astype(float)
    if y.sum() in (0, args.M):
        raise SystemExit("Degenerate all-zero/all-one realized frame; no fit attempted.")

    beta_F, status_F, it_F, score_F = fit_logistic_mle(X, y)
    if beta_F is None:
        raise SystemExit(f"Full-frame target MLE failed: {status_F}")
    p_F = expit(X @ beta_F)
    u = X * (y - p_F)[:, None]
    u_centered = u - u.mean(axis=0)
    S_u = (u_centered.T @ u_centered) / (args.M - 1)
    A = X.T @ (X * (p_F * (1.0 - p_F))[:, None]) / args.M
    A_inv = np.linalg.inv(A)

    raw_path = out / "replicate_estimates.csv"
    summary_path = out / "design_summary.csv"
    sizes = sorted(set([max(40, int(round(args.M * q))) for q in (1/15, 1/5, 2/5)]))
    summaries = []
    attempted_total = 0

    with raw_path.open("w", newline="", encoding="utf-8") as f:
        fields = ["seed", "M", "n", "replicate", "status", "iterations",
                  "score_norm", "beta0_hat", "beta1_hat"]
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for n in sizes:
            estimates = []
            status_counts: dict[str, int] = {}
            for r in range(args.replicates):
                attempted_total += 1
                idx = rng.choice(args.M, size=n, replace=False)
                bhat, status, iterations, score_norm = fit_logistic_mle(X[idx], y[idx])
                status_counts[status] = status_counts.get(status, 0) + 1
                if bhat is not None:
                    estimates.append(bhat)
                    b0, b1 = float(bhat[0]), float(bhat[1])
                else:
                    b0, b1 = "", ""
                writer.writerow({
                    "seed": args.seed, "M": args.M, "n": n, "replicate": r,
                    "status": status, "iterations": iterations,
                    "score_norm": f"{score_norm:.12g}",
                    "beta0_hat": b0, "beta1_hat": b1,
                })
            f.flush()
            cov_lin = ((1.0 - n / args.M) / n) * (A_inv @ S_u @ A_inv)
            if len(estimates) >= 2:
                arr = np.asarray(estimates)
                cov_emp = np.cov(arr, rowvar=False, ddof=1)
                # Batch-based Monte Carlo standard errors for covariance entries
                # and the trace ratio; batches partition successful replicate fits.
                n_batches = min(20, max(2, len(arr) // 50))
                batch_covs = np.asarray([
                    np.cov(chunk, rowvar=False, ddof=1)
                    for chunk in np.array_split(arr, n_batches) if len(chunk) >= 2
                ])
                batch_trace_ratios = np.trace(batch_covs, axis1=1, axis2=2) / np.trace(cov_lin)
                batch_se = lambda values: float(np.std(values, ddof=1) / math.sqrt(len(values)))
                mean_error = arr.mean(axis=0) - beta_F
                trace_ratio = float(np.trace(cov_emp) / np.trace(cov_lin))
                cov_ratio = cov_emp / cov_lin
                summaries.append({
                    "M": args.M, "n": n, "validation_fraction": n / args.M,
                    "attempted": args.replicates, "successful": len(estimates),
                    "failed": args.replicates - len(estimates),
                    "failure_rate": 1.0 - len(estimates) / args.replicates,
                    "failure_status_counts": json.dumps(status_counts, sort_keys=True),
                    "beta0_frame_target": beta_F[0], "beta1_frame_target": beta_F[1],
                    "beta0_mean_error": mean_error[0], "beta1_mean_error": mean_error[1],
                    "emp_cov_00": cov_emp[0, 0], "emp_cov_01": cov_emp[0, 1],
                    "emp_cov_11": cov_emp[1, 1],
                    "lin_cov_00": cov_lin[0, 0], "lin_cov_01": cov_lin[0, 1],
                    "lin_cov_11": cov_lin[1, 1],
                    "empirical_to_linearized_trace_ratio": trace_ratio,
                    "mc_batch_count": int(len(batch_covs)),
                    "trace_ratio_batch_mean": float(np.mean(batch_trace_ratios)),
                    "trace_ratio_batch_mc_se": batch_se(batch_trace_ratios),
                    "emp_cov_00_mc_se": batch_se(batch_covs[:, 0, 0]),
                    "emp_cov_01_mc_se": batch_se(batch_covs[:, 0, 1]),
                    "emp_cov_11_mc_se": batch_se(batch_covs[:, 1, 1]),
                    "emp_to_lin_cov_00_ratio": cov_ratio[0, 0],
                    "emp_to_lin_cov_11_ratio": cov_ratio[1, 1],
                    "linearized_cov_determinant": float(np.linalg.det(cov_lin)),
                })
            else:
                raise SystemExit(f"Fewer than two successful fits at n={n}; inspect raw ledger.")

    with summary_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)

    manifest = {
        "experiment": "fixed_frame_logistic_mle_srswor_linearization",
        "status": "new_exploratory_design_not_original_project_reproduction",
        "estimand": "conditional on one realized finite frame; SRSWOR validation design",
        "M": args.M, "sample_sizes": sizes, "replicates_per_size": args.replicates,
        "attempted_fits_total": attempted_total, "seed": args.seed,
        "generator_coefficients": beta_generator.tolist(),
        "frame_target_mle": beta_F.tolist(), "frame_target_fit_status": status_F,
        "frame_target_iterations": it_F, "frame_target_score_norm": score_F,
        "frame_event_count": int(y.sum()), "frame_event_fraction": float(y.mean()),
        "covariance_definition": "(1-n/M)/n * A_F^{-1} S_u A_F^{-1}; first-order only for nonlinear sample MLE",
        "python": platform.python_version(), "numpy": np.__version__,
        "raw_csv": raw_path.name, "raw_csv_sha256": sha256(raw_path),
        "summary_csv": summary_path.name, "summary_csv_sha256": sha256(summary_path),
        "interpretation_warning": "Empirical covariance is conditional on this one frame and uses successful fits; failure rates are reported separately. It is not unconditional regenerated-frame inference.",
    }
    manifest_path = out / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n",
                             encoding="utf-8")
    print(json.dumps(manifest, indent=2, sort_keys=True))
    for row in summaries:
        print("SUMMARY " + json.dumps(row, sort_keys=True))


if __name__ == "__main__":
    main()

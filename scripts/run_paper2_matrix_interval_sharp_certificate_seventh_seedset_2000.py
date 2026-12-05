#!/usr/bin/env python3
"""Paper 2 sample-Hessian-whitened finite-frame MLE certificate experiment.

New exploratory study; explicitly not a reproduction of the unavailable older
simulation. The finite-frame target is the unpenalized logistic MLE for each
realized frame. Samples are repeated SRSWOR draws from that fixed frame.
Every attempted fit, including non-existent MLEs, is retained in raw output.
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


SCENARIOS = {
    "rare_1_5pct_seed31": {"seed": 20261242, "beta": [-4.5, 0.9]},
    "rare_1_5pct_seed32": {"seed": 20261243, "beta": [-4.5, 0.9]},
    "rare_1_5pct_seed33": {"seed": 20261244, "beta": [-4.5, 0.9]},
    "rare_1_5pct_seed34": {"seed": 20261245, "beta": [-4.5, 0.9]},
    "rare_1_5pct_seed35": {"seed": 20261246, "beta": [-4.5, 0.9]},
    "reference_seed7": {"seed": 20261247, "beta": [-3.0, 0.9]},
}
SAMPLE_FRACTIONS = (1 / 15, 1 / 5, 2 / 5, 2 / 3, 4 / 5, 9 / 10)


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


def detect_one_covariate_separation(z: np.ndarray, y: np.ndarray) -> str | None:
    """Detect non-existence of finite logistic MLE for intercept + one z.

    With continuous z, complete separation occurs exactly when the observed
    z-ranges of the two outcome classes are disjoint. All-one/all-zero outcomes
    are handled separately. This diagnostic is specialized to this 1-D design.
    """
    if np.all(y == 0):
        return "all_zero"
    if np.all(y == 1):
        return "all_one"
    z1, z0 = z[y == 1], z[y == 0]
    if float(np.max(z0)) < float(np.min(z1)) or float(np.max(z1)) < float(np.min(z0)):
        return "complete_separation"
    return None


def fit_logistic_mle(X: np.ndarray, y: np.ndarray, *,
                     max_iter: int = 150, tol: float = 1e-9
                     ) -> tuple[np.ndarray | None, str, int, float]:
    """Unpenalized Newton fit with line search; never substitutes penalization."""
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


def one_scenario(name: str, config: dict, M: int, replicates: int, root: Path) -> dict:
    seed = int(config["seed"])
    beta_gen = np.asarray(config["beta"], dtype=float)
    rng = np.random.default_rng(seed)
    z = rng.normal(size=M)
    X = np.column_stack((np.ones(M), z))
    y = rng.binomial(1, expit(X @ beta_gen)).astype(float)

    frame_sep = detect_one_covariate_separation(z, y)
    if frame_sep:
        raise SystemExit(f"{name}: finite-frame target has no finite MLE ({frame_sep}); preserve seed and investigate.")
    beta_F, status_F, it_F, score_F = fit_logistic_mle(X, y)
    if beta_F is None:
        raise SystemExit(f"{name}: full-frame MLE numerical failure: {status_F}")

    p_F = expit(X @ beta_F)
    u = X * (y - p_F)[:, None]
    u_centered = u - u.mean(axis=0)
    S_u = (u_centered.T @ u_centered) / (M - 1)
    A = X.T @ (X * (p_F * (1.0 - p_F))[:, None]) / M
    A_inv = np.linalg.inv(A)
    eigenvalues, eigenvectors = np.linalg.eigh(A)
    if float(eigenvalues[0]) <= 0:
        raise SystemExit(f"{name}: finite-frame information matrix is not positive definite")

    out = root / name
    out.mkdir(parents=True, exist_ok=True)
    raw_path, summary_path = out / "replicate_estimates.csv", out / "design_summary.csv"
    sizes = sorted(set(int(round(M * q)) for q in SAMPLE_FRACTIONS))
    summaries: list[dict] = []
    attempted_total = 0

    with raw_path.open("w", newline="", encoding="utf-8") as f:
        fields = ["scenario", "seed", "M", "n", "replicate", "sample_event_count",
                  "status", "iterations", "score_norm", "beta0_hat", "beta1_hat",
                  "beta0_one_step", "beta1_one_step", "sample_membership_sha256",
                  "sample_hessian_00", "sample_hessian_01", "sample_hessian_11",
                  "score_mean_0", "score_mean_1",
                  "sample_whitened_score_0", "sample_whitened_score_1",
                  "sample_hessian_min_eigenvalue",
                  "sample_hessian_condition_number", "sample_whitened_score_norm",
                  "sample_whitened_lipschitz_L_old", "sample_whitened_lipschitz_L",
                  "interval_local_radius", "interval_local_lipschitz_L",
                  "interval_local_c_mean", "interval_local_weighted_c_mean",
                  "interval_local_w3_mean", "interval_local_critical_hit_count",
                  "interval_local_certificate_lhs", "interval_local_certificate_pass",
                  "matrix_interval_lipschitz_00", "matrix_interval_lipschitz_01",
                  "matrix_interval_lipschitz_11", "matrix_interval_lipschitz_L",
                  "matrix_interval_certificate_lhs", "matrix_interval_certificate_pass",
                  "matrix_interval_remainder_bound",
                  "sample_whitened_remainder_norm", "interval_local_remainder_bound"]
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for n in sizes:
            estimates: list[np.ndarray] = []
            one_step_estimates: list[np.ndarray] = []
            status_counts: dict[str, int] = {}
            event_counts: list[int] = []
            certificate_pass_count = 0
            certified_math_nonexistence = 0
            certified_numeric_failures = 0
            certified_remainder_ratios: list[float] = []
            matrix_certificate_pass_count = 0
            matrix_certified_math_nonexistence = 0
            matrix_certified_numeric_failures = 0
            matrix_certified_remainder_ratios: list[float] = []
            for rep in range(replicates):
                attempted_total += 1
                idx = rng.choice(M, size=n, replace=False)
                zs, ys = z[idx], y[idx]
                event_count = int(ys.sum())
                event_counts.append(event_count)
                # Whiten by the validation-sample Hessian evaluated at beta_F.
                u_bar = np.mean(u[idx], axis=0)
                sample_membership_sha256 = hashlib.sha256(
                    np.sort(idx).astype("<i8").tobytes()
                ).hexdigest()
                H_sample_frame = X[idx].T @ (
                    X[idx] * (p_F[idx] * (1.0 - p_F[idx]))[:, None]
                ) / n
                h_eval, h_evec = np.linalg.eigh(H_sample_frame)
                h_min = float(h_eval[0])
                h_max = float(h_eval[-1])
                if h_min <= 0.0 or not np.all(np.isfinite(h_eval)):
                    sample_hessian_condition = float("inf")
                    sample_whitened_score0 = float("nan")
                    sample_whitened_score1 = float("nan")
                    sample_whitened_score_norm = float("nan")
                    sample_whitened_lipschitz_L_old = float("nan")
                    sample_whitened_lipschitz_L = float("nan")
                    interval_local_radius = float("nan")
                    interval_local_lipschitz_L = float("nan")
                    interval_local_c_mean = float("nan")
                    interval_local_weighted_c_mean = float("nan")
                    interval_local_w3_mean = float("nan")
                    interval_local_critical_hit_count = 0
                    interval_local_certificate_lhs = float("inf")
                    interval_local_certificate_pass = False
                    interval_local_remainder_bound = float("nan")
                    matrix_interval_lipschitz_00 = float("nan")
                    matrix_interval_lipschitz_01 = float("nan")
                    matrix_interval_lipschitz_11 = float("nan")
                    matrix_interval_lipschitz_L = float("inf")
                    matrix_interval_certificate_lhs = float("inf")
                    matrix_interval_certificate_pass = False
                    matrix_interval_remainder_bound = float("nan")
                    H_sample_sqrt = None
                    v_sample = None
                else:
                    sample_hessian_condition = h_max / h_min
                    H_sample_inv_sqrt = (h_evec * (1.0 / np.sqrt(h_eval))) @ h_evec.T
                    H_sample_sqrt = (h_evec * np.sqrt(h_eval)) @ h_evec.T
                    Z_sample = X[idx] @ H_sample_inv_sqrt
                    v_sample = H_sample_inv_sqrt @ u_bar
                    sample_whitened_score0 = float(v_sample[0])
                    sample_whitened_score1 = float(v_sample[1])
                    sample_whitened_score_norm = float(np.linalg.norm(v_sample))
                    sample_whitened_lipschitz_L_old = float(
                        np.mean(np.linalg.norm(Z_sample, axis=1) ** 3) / 4.0
                    )
                    sample_whitened_lipschitz_L = float(
                        np.mean(np.linalg.norm(Z_sample, axis=1) ** 3) * (math.sqrt(3.0) / 18.0)
                    )
                    # Exact interval supremum of |q'(eta)| on the
                    # logits reachable from beta_F inside radius r=4.1*a.
                    interval_local_radius = 4.1 * sample_whitened_score_norm
                    eta_sample = X[idx] @ beta_F
                    w_norm = np.linalg.norm(Z_sample, axis=1)
                    half_width = interval_local_radius * w_norm
                    eta_lo, eta_hi = eta_sample - half_width, eta_sample + half_width
                    p_lo, p_hi = expit(eta_lo), expit(eta_hi)
                    c_lo = np.abs(p_lo * (1.0-p_lo) * (1.0-2.0*p_lo))
                    c_hi = np.abs(p_hi * (1.0-p_hi) * (1.0-2.0*p_hi))
                    c_interval = np.maximum(c_lo, c_hi)
                    c_star = math.sqrt(3.0) / 18.0
                    t_star = math.log((3.0 + math.sqrt(3.0)) / (3.0 - math.sqrt(3.0)))
                    hits_peak = ((eta_lo <= t_star) & (eta_hi >= t_star)) | (
                        (eta_lo <= -t_star) & (eta_hi >= -t_star)
                    )
                    c_interval[hits_peak] = np.maximum(c_interval[hits_peak], c_star)
                    interval_local_critical_hit_count = int(np.count_nonzero(hits_peak))
                    interval_local_c_mean = float(np.mean(c_interval))
                    interval_local_w3_mean = float(np.mean(w_norm ** 3))
                    interval_local_lipschitz_L = float(np.mean(c_interval * (w_norm ** 3)))
                    interval_local_weighted_c_mean = (
                        interval_local_lipschitz_L / interval_local_w3_mean
                        if interval_local_w3_mean > 0 else 0.0
                    )
                    interval_local_certificate_lhs = (
                        interval_local_radius * interval_local_lipschitz_L
                    )
                    interval_local_certificate_pass = bool(
                        interval_local_certificate_lhs <= 0.5
                    )
                    interval_local_remainder_bound = (
                        4.0 * interval_local_lipschitz_L * sample_whitened_score_norm ** 2
                    )
                    # Preserve positive-semidefinite rank-one directions before
                    # taking the spectral norm. This is no larger than the
                    # scalar sum used in Section 20.
                    matrix_lipschitz = (
                        np.einsum("i,ij,ik->jk", c_interval * w_norm, Z_sample, Z_sample) / n
                    )
                    matrix_eigenvalues = np.linalg.eigvalsh(matrix_lipschitz)
                    matrix_interval_lipschitz_00 = float(matrix_lipschitz[0, 0])
                    matrix_interval_lipschitz_01 = float(matrix_lipschitz[0, 1])
                    matrix_interval_lipschitz_11 = float(matrix_lipschitz[1, 1])
                    matrix_interval_lipschitz_L = float(matrix_eigenvalues[-1])
                    if matrix_interval_lipschitz_L > interval_local_lipschitz_L + 1e-10 * (1.0 + interval_local_lipschitz_L):
                        raise SystemExit("Matrix interval Lipschitz bound exceeded scalar interval bound.")
                    matrix_interval_certificate_lhs = (
                        interval_local_radius * matrix_interval_lipschitz_L
                    )
                    matrix_interval_certificate_pass = bool(
                        matrix_interval_certificate_lhs <= 0.5
                    )
                    matrix_interval_remainder_bound = (
                        4.0 * matrix_interval_lipschitz_L * sample_whitened_score_norm ** 2
                    )
                # The frame-information one-step estimator is recorded separately.
                beta_one_step = beta_F + A_inv @ u_bar
                one_step_estimates.append(beta_one_step)
                separation_status = detect_one_covariate_separation(zs, ys)
                if separation_status:
                    bhat, status, iterations, score_norm = None, separation_status, 0, float("nan")
                else:
                    bhat, status, iterations, score_norm = fit_logistic_mle(
                        np.column_stack((np.ones(n), zs)), ys
                    )
                status_counts[status] = status_counts.get(status, 0) + 1
                if interval_local_certificate_pass:
                    certificate_pass_count += 1
                    if status in {"all_zero", "all_one", "complete_separation"}:
                        certified_math_nonexistence += 1
                    elif status != "success":
                        certified_numeric_failures += 1
                if matrix_interval_certificate_pass:
                    matrix_certificate_pass_count += 1
                    if status in {"all_zero", "all_one", "complete_separation"}:
                        matrix_certified_math_nonexistence += 1
                    elif status != "success":
                        matrix_certified_numeric_failures += 1
                if bhat is None:
                    b0, b1, remainder_norm = "", "", ""
                else:
                    estimates.append(bhat)
                    b0, b1 = float(bhat[0]), float(bhat[1])
                    if H_sample_sqrt is not None and v_sample is not None:
                        theta_hat = H_sample_sqrt @ (bhat - beta_F)
                        remainder_norm = float(np.linalg.norm(theta_hat - v_sample))
                    else:
                        remainder_norm = ""
                    if interval_local_certificate_pass and remainder_norm != "":
                        certified_remainder_ratios.append(
                            float(remainder_norm) / max(interval_local_remainder_bound, 1e-300)
                        )
                    if matrix_interval_certificate_pass and remainder_norm != "":
                        matrix_certified_remainder_ratios.append(
                            float(remainder_norm) / max(matrix_interval_remainder_bound, 1e-300)
                        )
                writer.writerow({
                    "scenario": name, "seed": seed, "M": M, "n": n, "replicate": rep,
                    "sample_event_count": event_count, "status": status,
                    "iterations": iterations,
                    "score_norm": "" if not math.isfinite(score_norm) else f"{score_norm:.12g}",
                    "beta0_hat": b0, "beta1_hat": b1,
                    "beta0_one_step": float(beta_one_step[0]),
                    "beta1_one_step": float(beta_one_step[1]),
                    "sample_membership_sha256": sample_membership_sha256,
                    "sample_hessian_00": float(H_sample_frame[0, 0]),
                    "sample_hessian_01": float(H_sample_frame[0, 1]),
                    "sample_hessian_11": float(H_sample_frame[1, 1]),
                    "score_mean_0": float(u_bar[0]),
                    "score_mean_1": float(u_bar[1]),
                    "sample_whitened_score_0": sample_whitened_score0,
                    "sample_whitened_score_1": sample_whitened_score1,
                    "sample_hessian_min_eigenvalue": h_min,
                    "sample_hessian_condition_number": sample_hessian_condition,
                    "sample_whitened_score_norm": sample_whitened_score_norm,
                    "sample_whitened_lipschitz_L_old": sample_whitened_lipschitz_L_old,
                    "sample_whitened_lipschitz_L": sample_whitened_lipschitz_L,
                    "interval_local_radius": interval_local_radius,
                    "interval_local_lipschitz_L": interval_local_lipschitz_L,
                    "interval_local_c_mean": interval_local_c_mean,
                    "interval_local_weighted_c_mean": interval_local_weighted_c_mean,
                    "interval_local_w3_mean": interval_local_w3_mean,
                    "interval_local_critical_hit_count": interval_local_critical_hit_count,
                    "interval_local_certificate_lhs": interval_local_certificate_lhs,
                    "interval_local_certificate_pass": int(interval_local_certificate_pass),
                    "matrix_interval_lipschitz_00": matrix_interval_lipschitz_00,
                    "matrix_interval_lipschitz_01": matrix_interval_lipschitz_01,
                    "matrix_interval_lipschitz_11": matrix_interval_lipschitz_11,
                    "matrix_interval_lipschitz_L": matrix_interval_lipschitz_L,
                    "matrix_interval_certificate_lhs": matrix_interval_certificate_lhs,
                    "matrix_interval_certificate_pass": int(matrix_interval_certificate_pass),
                    "matrix_interval_remainder_bound": matrix_interval_remainder_bound,
                    "sample_whitened_remainder_norm": remainder_norm,
                    "interval_local_remainder_bound": interval_local_remainder_bound,
                })
            f.flush()

            cov_lin = ((1.0 - n / M) / n) * (A_inv @ S_u @ A_inv)
            if len(estimates) >= 2:
                arr = np.asarray(estimates)
                cov_emp = np.cov(arr, rowvar=False, ddof=1)
                one_arr = np.asarray(one_step_estimates)
                cov_one = np.cov(one_arr, rowvar=False, ddof=1)
                one_batches = min(20, max(2, len(one_arr) // 50))
                one_batch_covs = np.asarray([
                    np.cov(chunk, rowvar=False, ddof=1)
                    for chunk in np.array_split(one_arr, one_batches)
                ])
                one_batch_ratios = np.trace(one_batch_covs, axis1=1, axis2=2) / np.trace(cov_lin)
                one_batch_se = float(np.std(one_batch_ratios, ddof=1) / math.sqrt(len(one_batch_ratios)))
                one_trace_ratio = float(np.trace(cov_one) / np.trace(cov_lin))
                one_mean_error = one_arr.mean(axis=0) - beta_F
                n_batches = min(20, max(2, len(arr) // 50))
                chunks = [chunk for chunk in np.array_split(arr, n_batches) if len(chunk) >= 2]
                batch_covs = np.asarray([np.cov(chunk, rowvar=False, ddof=1) for chunk in chunks])
                batch_ratios = np.trace(batch_covs, axis1=1, axis2=2) / np.trace(cov_lin)
                batch_se = lambda values: float(np.std(values, ddof=1) / math.sqrt(len(values)))
                trace_ratio = float(np.trace(cov_emp) / np.trace(cov_lin))
                mean_error = arr.mean(axis=0) - beta_F
                cov_ratios = cov_emp / cov_lin
                summaries.append({
                    "scenario": name, "M": M, "n": n, "validation_fraction": n / M,
                    "attempted": replicates, "successful": len(estimates),
                    "failed": replicates - len(estimates),
                    "failure_rate": 1.0 - len(estimates) / replicates,
                    "failure_status_counts": json.dumps(status_counts, sort_keys=True),
                    "sample_event_count_mean": float(np.mean(event_counts)),
                    "sample_event_count_min": int(np.min(event_counts)),
                    "sample_event_count_max": int(np.max(event_counts)),
                    "beta0_frame_target": float(beta_F[0]), "beta1_frame_target": float(beta_F[1]),
                    "beta0_mean_error_success_only": float(mean_error[0]),
                    "beta1_mean_error_success_only": float(mean_error[1]),
                    "emp_cov_00_success_only": float(cov_emp[0, 0]),
                    "emp_cov_01_success_only": float(cov_emp[0, 1]),
                    "emp_cov_11_success_only": float(cov_emp[1, 1]),
                    "lin_cov_00": float(cov_lin[0, 0]), "lin_cov_01": float(cov_lin[0, 1]),
                    "lin_cov_11": float(cov_lin[1, 1]),
                    "empirical_to_linearized_trace_ratio_success_only": trace_ratio,
                    "trace_ratio_batch_mc_se_success_only": batch_se(batch_ratios),
                    "one_step_mean_error0_all_draws": float(one_mean_error[0]),
                    "one_step_mean_error1_all_draws": float(one_mean_error[1]),
                    "one_step_emp_cov_00_all_draws": float(cov_one[0, 0]),
                    "one_step_emp_cov_01_all_draws": float(cov_one[0, 1]),
                    "one_step_emp_cov_11_all_draws": float(cov_one[1, 1]),
                    "one_step_empirical_to_exact_linearized_trace_ratio": one_trace_ratio,
                    "one_step_trace_ratio_batch_mc_se": one_batch_se,
                    "mc_batch_count": len(batch_covs),
                    "interval_local_certificate_pass_count": certificate_pass_count,
                    "interval_local_certificate_pass_rate": certificate_pass_count / replicates,
                    "interval_local_certificate_sensitivity_among_successes": (
                        len(certified_remainder_ratios) / len(estimates)
                    ),
                    "interval_local_certified_mathematical_nonexistence_count": certified_math_nonexistence,
                    "interval_local_certified_numerical_failure_count": certified_numeric_failures,
                    "max_interval_local_certified_remainder_to_bound_ratio": (
                        max(certified_remainder_ratios) if certified_remainder_ratios else ""
                    ),
                    "matrix_interval_certificate_pass_count": matrix_certificate_pass_count,
                    "matrix_interval_certificate_pass_rate": matrix_certificate_pass_count / replicates,
                    "matrix_interval_certificate_sensitivity_among_successes": (
                        len(matrix_certified_remainder_ratios) / len(estimates)
                    ),
                    "matrix_interval_certified_mathematical_nonexistence_count": matrix_certified_math_nonexistence,
                    "matrix_interval_certified_numerical_failure_count": matrix_certified_numeric_failures,
                    "max_matrix_interval_certified_remainder_to_bound_ratio": (
                        max(matrix_certified_remainder_ratios) if matrix_certified_remainder_ratios else ""
                    ),
                    "emp_to_lin_cov_00_ratio_success_only": float(cov_ratios[0, 0]),
                    "emp_to_lin_cov_11_ratio_success_only": float(cov_ratios[1, 1]),
                })
            else:
                raise SystemExit(f"{name}, n={n}: fewer than two successful fits; inspect ledger.")

    with summary_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)

    manifest = {
        "experiment": "paper2_sharp_logistic_hessian_existence_certificate_seventh_seedset_matrix_interval_sharp",
        "status": "new_exploratory_design_not_original_project_reproduction",
        "scenario": name, "seed": seed, "M": M, "sample_sizes": sizes,
        "replicates_per_size": replicates, "attempted_fits_total": attempted_total,
        "generator_coefficients": beta_gen.tolist(),
        "frame_event_count": int(y.sum()), "frame_event_fraction": float(y.mean()),
        "frame_target_mle": beta_F.tolist(), "frame_target_fit_status": status_F,
        "frame_target_iterations": it_F, "frame_target_score_norm": score_F,
        "frame_information_A": A.tolist(),
        "estimand": "conditional on this realized frame; repeated SRSWOR validation draws",
        "success_only_warning": "Nonlinear MLE covariance and mean errors use successful fits only; failures are counted by status. This conditioning can induce selection bias and must be interpreted jointly with fit failure rates.",
        "one_step_warning": "The one-step estimator beta_F + A_F^{-1} times the validation-sample mean score is defined for every draw. Its exact design covariance is the stated finite-frame linearized covariance; empirical comparison is a Monte Carlo check of that identity.",
        "matrix_certificate": "L_matrix(r)=||n^{-1} sum_i c_i(r)||W_i|| W_i W_i'||_op <= L_scalar(r)=n^{-1} sum_i c_i(r)||W_i||^3. Uses same interval radius r=4.1||v_S|| and same pass threshold 1/2. Its information-norm remainder bound is 4 L_matrix(r)||v_S||^2.",
        "separation_diagnostic": "For an intercept plus one continuous covariate, checks disjoint outcome-class covariate ranges for complete separation; all-zero and all-one samples are separately classified.",
        "covariance_definition": "(1-n/M)/n * A_F^{-1} S_u A_F^{-1}; exact for one-step estimator, first-order for nonlinear sample MLE",
        "hessian_lipschitz_derivative_constant": math.sqrt(3.0) / 18.0,
        "previous_loose_derivative_bound": 0.25,
        "sharp_to_previous_lipschitz_ratio": (math.sqrt(3.0) / 18.0) / 0.25,
        "existence_certificate": "Two predeclared sufficient conditions are evaluated: (i) scalar interval-sharp L_scalar=mean[c_i(r)||W_i||^3], (ii) matrix interval-sharp L_matrix=||mean[c_i(r)||W_i|| W_i W_i'||_op. Both certify when r*L<=1/2; the matrix bound is no larger than the scalar bound. Both require H_SF positive definite. Failure is inconclusive.",
        "interval_supremum_definition": "Maximum of |q'(eta_lo)|, |q'(eta_hi)|, and sqrt(3)/18 if interval contains either critical logit.",
        "remainder_norm_scale": "||H_SF^(1/2)(beta_hat_S-beta_F)-v_S||_2",
        "remainder_bound": "On interval-sharp certificate pass, sample-information norm remainder <= 4 L_S(r) ||v_S||^2.",
        "python": platform.python_version(), "numpy": np.__version__,
        "raw_csv": raw_path.name, "raw_csv_sha256": sha256(raw_path),
        "summary_csv": summary_path.name, "summary_csv_sha256": sha256(summary_path),
    }
    manifest_path = out / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("MANIFEST " + json.dumps(manifest, sort_keys=True))
    for row in summaries:
        print("SUMMARY " + json.dumps(row, sort_keys=True))
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--replicates", type=int, default=2000)
    parser.add_argument("--M", type=int, default=1500)
    parser.add_argument("--output-root", type=Path,
                        default=Path("research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_seventh_seedset_matrix_interval_sharp_2000"))
    args = parser.parse_args()
    if args.M < 100 or args.replicates < 100 or args.replicates > 100000:
        raise SystemExit("Require M >= 100 and 100 <= replicates <= 100000.")
    manifests = []
    for name, config in SCENARIOS.items():
        manifests.append(one_scenario(name, config, args.M, args.replicates, args.output_root))
    index = {
        "experiment": "paper2_matrix_interval_sharp_hessian_certificate_seventh_seedset",
        "status": "new_exploratory_design_not_original_project_reproduction",
        "scenarios": manifests,
        "total_attempted_fits": sum(x["attempted_fits_total"] for x in manifests),
    }
    args.output_root.mkdir(parents=True, exist_ok=True)
    (args.output_root / "experiment_index.json").write_text(
        json.dumps(index, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print("INDEX " + json.dumps(index, sort_keys=True))


if __name__ == "__main__":
    main()

"""Independent weak-overlap audit for Paper 3.

This script is a new, self-contained reconstruction.  It does not reproduce any
missing script.  It evaluates a four-stratum two-sample design with a very small
inclusion probability in the high-outcome stratum.  All failed replications are
reported; no result is conditioned on success without also reporting the failure
probability.

Outputs:
  results/weak_overlap_grid.csv               per-pi_min summary for all methods
  results/weak_overlap_events.csv             failure / empty-stratum probabilities
  results/weak_overlap_trimming_sim.csv       trimming caps in the Monte Carlo
  results/weak_overlap_trimming_analytic.csv  population trimming bias
  results/weak_overlap_ess.csv                effective sample size summary
  results/weak_overlap_summary.json           metadata and selected diagnostics
  raw/weak_overlap_replicates.npz             replicate-level estimates (compact)
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
RAW = ROOT / "raw"
RESULTS.mkdir(parents=True, exist_ok=True)
RAW.mkdir(parents=True, exist_ok=True)

K = 4
Q = np.full(K, 0.25)
M = np.array([1.0, 2.5, 6.0, 12.0])
MU_TRUE = float(Q @ M)
N_VAL = 1600
N_CAT = 1600
R = 4000
PI_BASE = np.array([0.85, 0.60, 0.25, 0.01])
PIS_MIN = [0.05, 0.02, 0.01, 0.005, 0.002, 0.001]
SEED0 = 2026122601
FALLBACK_FLOOR = 0.005
FALLBACK_FLOOR_SENS = 0.001


def mc_stats(x: np.ndarray, truth: float = MU_TRUE) -> dict:
    """Monte Carlo summaries with approximate MCSEs (no success conditioning)."""
    x = np.asarray(x, dtype=float)
    n = x.size
    if n == 0:
        return dict(n=0, mean=np.nan, bias=np.nan, variance=np.nan,
                    rmse=np.nan, mse=np.nan, se_bias=np.nan, se_variance=np.nan,
                    se_rmse=np.nan)
    mean = float(np.mean(x))
    var = float(np.var(x, ddof=1)) if n > 1 else float("nan")
    bias = mean - truth
    mse = float(np.mean((x - truth) ** 2))
    rmse = float(np.sqrt(mse))
    if n > 1:
        se_bias = float(np.sqrt(var / n))
        mu4 = float(np.mean((x - mean) ** 4))
        var_var = max(mu4 - ((n - 3) / (n - 1)) * var ** 2, 0.0) / n
        se_var = float(np.sqrt(var_var))
        se_mse = float(np.std((x - truth) ** 2, ddof=1) / np.sqrt(n))
        se_rmse = float(se_mse / (2.0 * rmse)) if rmse > 0 else 0.0
    else:
        se_bias = se_var = se_rmse = float("nan")
    return dict(n=n, mean=mean, bias=bias, variance=var, rmse=rmse, mse=mse,
                se_bias=se_bias, se_variance=se_var, se_rmse=se_rmse)


def ratio(num: np.ndarray, den: np.ndarray, defined: np.ndarray) -> np.ndarray:
    out = np.full(num.shape, np.nan, dtype=float)
    out[defined] = num[defined] / den[defined]
    return out


def main() -> None:
    rng = np.random.default_rng(SEED0)
    rows: list[dict] = []
    event_rows: list[dict] = []
    trim_rows: list[dict] = []
    ess_rows: list[dict] = []
    replicate_store: dict[str, np.ndarray] = {}

    for pi_min in PIS_MIN:
        pi = np.array([0.85, 0.60, 0.25, pi_min], dtype=float)
        w_true = 1.0 / pi

        # Validation sample: SRS from parent, with stratum-dependent retention.
        nvk = rng.multinomial(N_VAL, Q, size=R)
        sk = rng.binomial(nvk, pi[None, :])
        p_hat = np.zeros_like(sk, dtype=float)
        np.divide(sk, nvk, out=p_hat, where=nvk > 0)
        p_overall = sk.sum(axis=1) / N_VAL

        # Independent catalogue parent sample and Bernoulli retention.
        nck = rng.multinomial(N_CAT, Q, size=R)
        ck = rng.binomial(nck, pi[None, :])

        n_sel = ck.sum(axis=1)
        sel_any = n_sel > 0
        cat_empty_any = (ck == 0).any(axis=1)
        cat_empty_low = ck[:, 3] == 0
        val_empty_any = (nvk == 0).any(axis=1)
        val_zero_low = sk[:, 3] == 0
        val_zero_any = (sk == 0).any(axis=1)
        plug_bad = np.any((ck > 0) & (p_hat == 0), axis=1)
        plug_success = sel_any & (~plug_bad)

        # Oracle (known inclusion probabilities).
        num_true = (ck * M[None, :] * w_true[None, :]).sum(axis=1)
        den_true = (ck * w_true[None, :]).sum(axis=1)
        ht_known = np.full(R, np.nan)
        ht_known[sel_any] = num_true[sel_any] / N_CAT
        hj_known = ratio(num_true, den_true, sel_any)

        # Saturated plug-in estimator (one inclusion probability per stratum).
        num_hat = np.zeros(R)
        den_hat = np.zeros(R)
        valid = plug_success
        if np.any(valid):
            w_hat = np.zeros_like(p_hat)
            np.divide(1.0, p_hat, out=w_hat, where=p_hat > 0)
            num_hat = (ck * M[None, :] * w_hat).sum(axis=1)
            den_hat = (ck * w_hat).sum(axis=1)
        ht_plug = np.full(R, np.nan)
        ht_plug[valid] = num_hat[valid] / N_CAT
        hj_plug = ratio(num_hat, den_hat, valid)

        # Pre-specified fallback rules, evaluated on every replication.
        def fallback_estimates(p_rule: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            w_rule = np.zeros_like(p_rule)
            np.divide(1.0, p_rule, out=w_rule, where=p_rule > 0)
            num = (ck * M[None, :] * w_rule).sum(axis=1)
            den = (ck * w_rule).sum(axis=1)
            ok = den > 0
            ht = np.full(R, np.nan); ht[ok] = num[ok] / N_CAT
            hj = ratio(num, den, ok)
            return ht, hj

        p_jeff = (sk + 0.5) / (nvk + 1.0)
        p_laplace = (sk + 1.0) / (nvk + 2.0)
        p_floor = np.maximum(p_hat, FALLBACK_FLOOR)
        p_floor_sens = np.maximum(p_hat, FALLBACK_FLOOR_SENS)
        p_pool = np.where(p_hat > 0, p_hat, p_overall[:, None])
        hj_jeff, _ = fallback_estimates(p_jeff)  # first return is HT; recompute below
        _, hj_jeff = fallback_estimates(p_jeff)
        _, hj_laplace = fallback_estimates(p_laplace)
        _, hj_floor = fallback_estimates(p_floor)
        _, hj_floor_sens = fallback_estimates(p_floor_sens)
        _, hj_pool = fallback_estimates(p_pool)

        # Calibration / post-stratification alternatives.
        all_cat_nonempty = (ck > 0).all(axis=1)
        poststrat_known = np.full(R, np.nan)
        poststrat_known[all_cat_nonempty] = MU_TRUE  # m_k is stratum-constant here
        q_hat_val = nvk / N_VAL
        poststrat_val = np.full(R, np.nan)
        poststrat_val[all_cat_nonempty] = (q_hat_val @ M)[all_cat_nonempty]

        # Trimming of known weights (simulation at each pi_min).
        for cap in [np.inf, 500.0, 200.0, 100.0, 50.0, 25.0, 10.0]:
            w_cap = np.minimum(w_true[None, :], cap)
            num_cap = (ck * M[None, :] * w_cap).sum(axis=1)
            den_cap = (ck * w_cap).sum(axis=1)
            ht_cap = np.full(R, np.nan); ht_cap[sel_any] = num_cap[sel_any] / N_CAT
            hj_cap = ratio(num_cap, den_cap, sel_any)
            trim_rows.append(dict(pi_min=pi_min, cap=cap, estimator="HT_known",
                                  **mc_stats(ht_cap[sel_any])))
            trim_rows.append(dict(pi_min=pi_min, cap=cap, estimator="HJ_known",
                                  **mc_stats(hj_cap[sel_any])))

        # Effective sample size (Kish) for selected catalogue units.
        ess_known = np.full(R, np.nan)
        ess_known[sel_any] = (den_true[sel_any] ** 2) / (
            (ck[sel_any] * (w_true[None, :] ** 2)).sum(axis=1)
        )
        if np.any(valid):
            w_hat = np.zeros_like(p_hat); np.divide(1.0, p_hat, out=w_hat, where=p_hat > 0)
            ess_plug = np.full(R, np.nan)
            ess_plug[valid] = (den_hat[valid] ** 2) / (
                (ck[valid] * (w_hat[valid] ** 2)).sum(axis=1)
            )
        else:
            ess_plug = np.full(R, np.nan)
        for label, arr in [("oracle_known_weights", ess_known),
                           ("plug_in_saturated_success", ess_plug),
                           ("plug_in_jeffreys_fallback", np.full(R, np.nan))]:
            if label == "plug_in_jeffreys_fallback":
                w_j = 1.0 / p_jeff
                den_j = (ck * w_j).sum(axis=1)
                arr = np.where(den_j > 0, (den_j ** 2) / ((ck * w_j ** 2).sum(axis=1)), np.nan)
            ok = np.isfinite(arr)
            if np.any(ok):
                ess_rows.append(dict(
                    pi_min=pi_min, weights=label, n_replicates=int(ok.sum()),
                    mean=float(np.mean(arr[ok])), sd=float(np.std(arr[ok], ddof=1)),
                    p05=float(np.percentile(arr[ok], 5)),
                    median=float(np.median(arr[ok])),
                    p95=float(np.percentile(arr[ok], 95)),
                    minimum=float(np.min(arr[ok])),
                ))

        # Event probabilities and exact closed-form checks for the design.
        from itertools import combinations
        def any_event_exact(n_draws: int, probs: np.ndarray) -> float:
            # Probability that at least one category has zero selected units.
            total = 0.0
            for j in range(1, len(probs) + 1):
                sign = 1.0 if j % 2 == 1 else -1.0
                for subset in combinations(range(len(probs)), j):
                    total += sign * (1.0 - float(np.sum(probs[list(subset)]))) ** n_draws
            return float(total)
        cell_prob = Q * pi
        exact_any_cat_empty = any_event_exact(N_CAT, cell_prob)
        exact_any_val_zero = any_event_exact(N_VAL, cell_prob)
        exact_total_none_cat = float((1.0 - cell_prob.sum()) ** N_CAT)
        exact_low_val_zero = float((1.0 - cell_prob[3]) ** N_VAL)
        exact_low_cat_empty = float((1.0 - cell_prob[3]) ** N_CAT)
        exact_plugin_undefined = exact_low_val_zero * (1.0 - exact_low_cat_empty)
        p_undefined_plug = float(np.mean(~plug_success))
        event_rows.append(dict(
            pi_min=pi_min, R=R,
            p_total_no_selected=float(np.mean(~sel_any)),
            p_total_no_selected_exact=exact_total_none_cat,
            p_catalogue_empty_any=float(np.mean(cat_empty_any)),
            p_catalogue_empty_any_exact=exact_any_cat_empty,
            p_catalogue_empty_low=float(np.mean(cat_empty_low)),
            p_catalogue_empty_low_exact=exact_low_cat_empty,
            p_validation_zero_selected_any=float(np.mean(val_zero_any)),
            p_validation_zero_selected_any_exact=exact_any_val_zero,
            p_validation_zero_selected_low=float(np.mean(val_zero_low)),
            p_validation_zero_selected_low_exact=exact_low_val_zero,
            p_validation_empty_stratum_any=float(np.mean(val_empty_any)),
            p_saturated_plugin_undefined=p_undefined_plug,
            p_saturated_plugin_undefined_exact_low=exact_plugin_undefined,
            se_p_saturated_plugin_undefined=float(np.sqrt(p_undefined_plug * (1 - p_undefined_plug) / R)),
            p_plugin_success=float(np.mean(plug_success)),
            p_poststrat_known_success=float(np.mean(all_cat_nonempty)),
            p_poststrat_known_success_exact=float(1.0 - exact_any_cat_empty),
            p_poststrat_validation_success=float(np.mean(all_cat_nonempty)),
        ))

        # Method summaries.  Conditional rows use successful replications only.
        methods = [
            ("HT_known", ht_known, sel_any, "conditional_success"),
            ("HJ_known", hj_known, sel_any, "conditional_success"),
            ("HT_plugin_saturated", ht_plug, valid, "conditional_success"),
            ("HJ_plugin_saturated", hj_plug, valid, "conditional_success"),
            ("HJ_jeffreys_fallback", hj_jeff, np.isfinite(hj_jeff), "unconditional_fallback"),
            ("HJ_laplace_fallback", hj_laplace, np.isfinite(hj_laplace), "unconditional_fallback"),
            ("HJ_floor_0.005_fallback", hj_floor, np.isfinite(hj_floor), "unconditional_fallback"),
            ("HJ_floor_0.001_fallback", hj_floor_sens, np.isfinite(hj_floor_sens), "unconditional_fallback"),
            ("HJ_pool_fallback", hj_pool, np.isfinite(hj_pool), "unconditional_fallback"),
            ("poststrat_known_q", poststrat_known, all_cat_nonempty, "conditional_success"),
            ("poststrat_validation_q", poststrat_val, all_cat_nonempty, "conditional_success"),
        ]
        for name, arr, ok, kind in methods:
            st = mc_stats(arr[ok])
            rows.append(dict(pi_min=pi_min, R=R, method=name, kind=kind,
                             n_success=int(ok.sum()),
                             p_success=float(np.mean(ok)),
                             **st))

        # Save compact replicate-level arrays for the baseline and the weakest point.
        if pi_min in (0.01, 0.001):
            key = f"pi_min_{pi_min:g}"
            replicate_store[f"{key}_selected_counts"] = ck.astype(np.int32)
            replicate_store[f"{key}_validation_retained"] = sk.astype(np.int32)
            replicate_store[f"{key}_hj_known"] = hj_known
            replicate_store[f"{key}_hj_plugin"] = hj_plug
            replicate_store[f"{key}_hj_jeffreys"] = hj_jeff

    grid = pd.DataFrame(rows)
    events = pd.DataFrame(event_rows)
    trimming = pd.DataFrame(trim_rows)
    ess = pd.DataFrame(ess_rows)
    grid.to_csv(RESULTS / "weak_overlap_grid.csv", index=False)
    events.to_csv(RESULTS / "weak_overlap_events.csv", index=False)
    trimming.to_csv(RESULTS / "weak_overlap_trimming_sim.csv", index=False)
    ess.to_csv(RESULTS / "weak_overlap_ess.csv", index=False)

    # Analytic population trimming bias for the baseline design.
    analytic = []
    for cap in [np.inf, 500.0, 200.0, 100.0, 50.0, 25.0, 10.0, 5.0, 2.0, 1.0]:
        w_cap = np.minimum(1.0 / PI_BASE, cap)
        num = float(np.sum(Q * PI_BASE * w_cap * M))
        den = float(np.sum(Q * PI_BASE * w_cap))
        analytic.append(dict(pi_min=0.01, cap=cap, target=num / den,
                             bias=num / den - MU_TRUE,
                             mass_low_weight=float(Q[3] * PI_BASE[3] * w_cap[3] / den)))
    pd.DataFrame(analytic).to_csv(RESULTS / "weak_overlap_trimming_analytic.csv", index=False)

    np.savez_compressed(RAW / "weak_overlap_replicates.npz", **replicate_store)
    metadata = dict(
        seed=SEED0, R=R, K=K, stratum_probabilities=Q.tolist(), stratum_values=M.tolist(),
        true_parent_mean=MU_TRUE, n_validation=N_VAL, n_catalogue_parent=N_CAT,
        pi_min_grid=PIS_MIN, fixed_pi=[0.85, 0.60, 0.25],
        fallback_floor=str(FALLBACK_FLOOR), fallback_floor_sensitivity=str(FALLBACK_FLOOR_SENS),
        note=("New independent reconstruction. The original Paper 3 script and data are absent; "
              "these numbers are not a reproduction of the reported 75/4000 result."),
    )
    (RESULTS / "weak_overlap_summary.json").write_text(json.dumps(metadata, indent=2))
    print("weak_overlap_audit complete:", len(grid), "grid rows,", len(events), "event rows")


if __name__ == "__main__":
    main()

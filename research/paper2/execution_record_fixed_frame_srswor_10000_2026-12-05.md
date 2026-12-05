# Paper 2 execution record — fixed-frame SRSWOR logistic-MLE experiment

**Execution date:** 2026-12-05  
**Workflow:** Paper 2 fixed-frame SRSWOR experiment  
**Successful durable run:** [GitHub Actions run 47485322941](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47485322941)  
**Branch:** `research/paper2-finite-validation-uncertainty-20261205`  
**Status:** Completed; exploratory evidence only.

## 1. Execution and provenance

The run used GitHub-hosted Ubuntu, CPython 3.12.16, and NumPy 2.5.5. Command:

```bash
python scripts/run_paper2_fixed_frame_srswor.py --replicates 10000 --seed 20261205
```

- One realized finite frame: (M=1500).
- Validation sample sizes: (n=100,300,600).
- Repeated SRSWOR draws: 10,000 per sample size; 30,000 attempted sample fits total.
- Frame event count: 586 (event fraction 0.3906667).
- Full-frame target MLE: ((-0.5544899263, 0.994349994)).
- Full-frame score norm: (3.63\times10^{-14}).
- All 30,000 validation-sample MLE fits succeeded; no fit failures in this moderate-prevalence baseline.
- Twenty batches were used to estimate Monte Carlo standard errors for covariance entries and the trace ratio.

## 2. Main results

The reported trace ratio is
[
R_n=\frac{\operatorname{tr}(\widehat{\operatorname{Cov}}_{emp}(\hat\beta_S))}
{\operatorname{tr}(V_{lin}(n))}.
]

| n | n/M | empirical/linearized trace ratio | batch MC SE | intercept variance ratio | slope variance ratio | fit failures |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 0.0667 | 1.1153 | 0.0134 | 1.0837 | 1.1388 | 0/10000 |
| 300 | 0.2000 | 1.0392 | 0.0122 | 1.0266 | 1.0486 | 0/10000 |
| 600 | 0.4000 | 1.0256 | 0.0142 | 1.0039 | 1.0417 | 0/10000 |

The empirical trace covariance exceeds the first-order linearized trace covariance in all three designs. The discrepancy is largest at the smallest validation fraction and smaller at the larger validation fractions. The 20-batch MC SE is an approximate Monte Carlo diagnostic, not a confidence interval accounting for uncertainty in the frame or design assumptions.

Coefficient mean errors relative to the finite-frame target:
- n=100: intercept -0.01690; slope +0.03990.
- n=300: intercept -0.00313; slope +0.01004.
- n=600: intercept -0.00158; slope +0.00364.

## 3. Interpretation

This experiment provides a controlled numerical check of the first-order design covariance approximation for the nonlinear sample logistic MLE under one finite-frame SRSWOR design. In this particular baseline, the linearized covariance is somewhat below the empirical nonlinear-MLE covariance, with the relative discrepancy diminishing as n increases.

It does **not** establish:
- an exact finite-sample variance identity for the nonlinear MLE;
- a universal residual-inflation factor;
- behavior under rare events, separation, model misspecification, alternative covariate geometry, or regenerated-frame inference;
- a new theorem or a novelty claim;
- reproduction of the missing original simulation.

The successful-fit covariance is conditional on this single realized frame. The generator, configuration, seed and raw replicate ledger for the earlier project are still unavailable, so this is a newly specified exploratory experiment and not a reproduction.

## 4. Durable files and integrity

All outputs were committed to the Paper 2 research branch by the successful workflow:

`research/paper2/experiments/fixed_frame_srswor_2026-12-05_rep10000/`

- `replicate_estimates.csv`: all 30,000 attempted fits, including status and coefficients.
- `design_summary.csv`: design-level covariance comparisons and batch MC errors.
- `manifest.json`: frozen settings, software versions, and checksums.
- `independent_audit.json`: independent raw-ledger reconstruction; all covariance, mean-error, attempt-count, and checksum checks passed.

SHA-256:
- raw replicate CSV: `f1e8cc35bcde45c80f3dca279be7f9e18a119828aec86e6cadd810df5e692ff6`
- summary CSV: `57f29447cc50a1c57b644aedced25ed52f08310979a7d0e3c739cc55059c9250`

The run completed with the independent reconstruction and persistence steps successful. The separate audit script re-read all 30,000 raw rows, verified SHA-256 against the manifest, independently recomputed the covariance entries and coefficient mean errors for all three sample sizes, and passed every check. Its result is stored as `independent_audit.json`.

## 5. Next Paper 2-only research steps

1. Independently reconstruct the raw replicate covariance summaries from the committed CSV and verify the manifest checksums.
2. Add a second, separately labeled stress design (e.g., lower event prevalence) only after preserving the baseline and specifying failure accounting in advance.
3. Derive a rigorous finite-frame Taylor-remainder result under SRSWOR and conditions that guarantee estimator existence/localization.
4. Compare the resulting claims with the existing prior-art screen before framing novelty.

Paper boundary: no galaxy-host reconstruction or cosmological inference is developed here (Paper 1 alert); no Bayesian missing-population model is developed here (Paper 3 alert).

# Paper 2 exploratory experiment: fixed-frame logistic MLE under SRSWOR

Date: 2026-12-05  
Branch: `research/paper2-finite-validation-uncertainty-20261205`

## Purpose

This is a **new, explicitly specified exploratory experiment**, not a reproduction of the missing original Paper 2 simulation. It isolates one conditional finite-frame estimand: the design covariance of an unpenalized logistic MLE estimated from repeated simple random samples without replacement from one realized finite frame.

## Frozen design

- One frame of size (M=1500), generated once using NumPy `default_rng(20261205)`.
- Covariates: intercept and one standard-normal covariate.
- Binary outcome generated with logistic coefficients ((-0.60,0.90)).
- The full-frame unpenalized logistic MLE defines the finite-frame target.
- Validation samples are SRSWOR from this same realized frame.
- Sample sizes are (n=100,300,600), corresponding to validation fractions (1/15,1/5,2/5).
- 1,000 independent validation draws per sample size.
- No penalty, imputation, or replacement of failed fits. Every attempted fit is written to the raw replicate ledger.

## Quantity compared

Let (\hat\beta_F) be the full-frame MLE, (u_i=x_i\{y_i-p_i(\hat\beta_F)\}), (S_{u,M}) the centered finite-frame score covariance with denominator (M-1), and (A_M=M^{-1}\sum_i p_i(1-p_i)x_ix_i^\top).

The first-order linearized covariance is

[
V_{lin}(n)=\frac{1-n/M}{n}A_M^{-1}S_{u,M}A_M^{-1}.
]

The experiment compares this matrix with the empirical covariance of the successful nonlinear sample-MLE estimates across repeated SRSWOR draws. It also reports coefficient mean errors and fit-failure rates. This does not make the covariance formula exact for the nonlinear MLE.

## Files written by the run

- `replicate_estimates.csv`: one row per attempted fit, including failed attempts.
- `design_summary.csv`: empirical and linearized covariance entries, trace ratio, bias diagnostics, and failure rates by sample size.
- `manifest.json`: seed, generator, target estimate, event fraction, software version, attempt counts, and SHA-256 checksums.

The workflow commits all three outputs to this branch. The outputs are therefore retained in Git history, not only as expiring workflow artifacts.

## Interpretation limits

1. The inference is conditional on one realized frame; it is not an unconditional regenerated-frame experiment.
2. The data-generating model is deliberately simple and correctly specified. This is a baseline diagnostic, not evidence of broad robustness.
3. Empirical covariance among successful fits is conditional on fit success; failures are separately counted and must not be ignored.
4. The experiment cannot establish a general theorem or novelty. It is a diagnostic of the first-order approximation in one frozen design.
5. The original simulation remains unreproduced because its generator, configuration, seeds, and replicate ledger were not available in the inspected branch.

## Paper-boundary check

This experiment is Paper 2 only: finite-population validation sampling and coefficient uncertainty. It does not develop galaxy-host reconstruction (Paper 1) or Bayesian hidden-population modelling (Paper 3).


## Expanded 10,000-replicate run

A follow-up run with 10,000 validation draws per sample size (30,000 attempted fits total) is recorded in [`../execution_record_fixed_frame_srswor_10000_2026-12-05.md`](../execution_record_fixed_frame_srswor_10000_2026-12-05.md). The expanded run adds 20-batch Monte Carlo standard-error diagnostics and stores outputs in `fixed_frame_srswor_2026-12-05_rep10000/`. The original 1,000-replicate output directory remains preserved separately.

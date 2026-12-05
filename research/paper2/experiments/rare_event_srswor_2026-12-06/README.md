# Paper 2 — rare-event stress experiment protocol

**Date:** 2026-12-06 (protocol prepared during the 2026-12-05 research session; execution run date is recorded in the workflow manifest)  
**Branch:** `research/paper2-finite-validation-uncertainty-20261205`  
**Status:** Pre-specified exploratory stress design.

## Research question

How does lower event prevalence affect (i) existence of the finite validation-sample logistic MLE, (ii) first-order finite-frame linearized covariance accuracy conditional on successful fits, and (iii) the rate and types of fit failure under SRSWOR validation sampling?

## Frozen scenarios

For each scenario, draw one fixed finite frame of (M=1500), with (z_i\sim N(0,1)) and (R_i\sim\operatorname{Bernoulli}(\operatorname{expit}(\beta_0+0.9z_i))).

| Scenario | Generator coefficients | RNG seed | Approximate target prevalence |
|---|---|---:|---:|
| rare_6pct | (-3.0, 0.9) | 20261206 | 6% |
| rare_1_5pct | (-4.5, 0.9) | 20261207 | 1.5% |

The actual realized event counts and prevalence are generated and recorded in each manifest; the approximate percentages are not substituted for those realized counts.

For each realized frame, define the finite-frame logistic MLE target and draw validation samples by SRSWOR at (n=100,300,600). Default execution uses 10,000 independent draws per sample size and scenario, for 60,000 attempted fits total.

## Fit existence and failure accounting

Because the design has an intercept and a single continuous covariate, sample separation can be checked from the two outcome-specific covariate ranges. All-zero/all-one samples are classified separately. Such samples have no finite unpenalized logistic MLE; they must not be regularized and quietly counted as successful fits.

All attempted draws are retained in `replicate_estimates.csv`, with sample event count and explicit status. The scripts classify:
- `all_zero`, `all_one`;
- `complete_separation`;
- numerical statuses (singular information, line-search failure, max iterations);
- `success`.

No failed attempt is silently dropped from the attempt denominator.

## Estimands and summaries

For each realized frame, the finite-frame target is the unpenalized logistic MLE. The linearized covariance is
[
V_{lin}(n)=\frac{1-n/M}{n}A_M^{-1}S_{u,M}A_M^{-1}.
]

The empirical covariance and coefficient mean errors are reported among successful fits only. This is a conditional-on-fit-existence/numerical-success summary, and therefore can be selected relative to the full design distribution when failures occur. Its interpretation must always be combined with the failure rate and status breakdown. It does not estimate an unconditional covariance that includes non-existent MLEs.

The 20-batch Monte Carlo SE is approximate and only describes simulation variability in the reported successful-fit summary. It does not account for frame-generation variability or justify asymptotic claims.

## Reproducibility and integrity

The workflow writes:
- raw per-attempt ledgers;
- group summaries;
- per-scenario manifests with seeds and SHA-256 checksums;
- independently reconstructed covariance/mean/status audits;
- an audit index.

All outputs are committed to this research branch. This is a new exploratory design, not a reproduction of the missing original project simulation.

## Paper boundary

This is strictly Paper 2: finite-population validation sampling, logistic inclusion-probability coefficient uncertainty, and MLE existence/failure under SRSWOR. Galaxy-host reconstruction/cosmological robustness belongs to Paper 1; Bayesian missing-population modelling belongs to Paper 3 and is not developed here.

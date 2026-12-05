# Paper 2 — research charter and continuation log

**Working title:** Uncertainty Quantification for Estimated Inclusion Probabilities under Finite-Population Validation Sampling  
**Working branch:** `research/paper2-finite-validation-uncertainty-20261205`  
**Created:** 2026-12-05  
**Status:** Research continuation; not submission-ready.

## 1. Exclusive scope

This branch is dedicated only to Paper 2's statistical-methodology contribution: uncertainty quantification for estimated catalogue-inclusion probabilities when validation observations are sampled without replacement from a finite validation frame.

Core objects:
- finite validation frame of size M;
- SRSWOR validation sample of size n;
- logistic inclusion model and its finite-frame target;
- estimated inclusion-probability coefficients and predicted probabilities;
- design-based covariance conditional on the realized frame;
- distinction between conditional finite-frame and unconditional regenerated-frame targets;
- uncertainty propagation only where needed to define/validate Paper 2's estimand.

**Out of scope / alert rules**
- Paper 1: comparative galaxy-host reconstruction, cosmological robustness, or a broad astrophysical application programme. Flag; do not develop.
- Paper 3: Bayesian hierarchical missing-galaxy population models or Bayesian cosmological inference. Flag; do not develop.
- Do not turn this paper into a dark-siren H0 performance paper. Any downstream use is only a narrowly justified illustration of uncertainty propagation, not a separate cosmology contribution.

## 2. Main research question

For a finite validation frame and a specified inclusion-probability model, how accurately do first-order uncertainty estimators quantify the sampling uncertainty of estimated inclusion probabilities and their regression coefficients under SRSWOR validation sampling, and how does accuracy depend on validation fraction, covariate geometry, event prevalence, model specification, and estimator existence/failure?

The target and conditioning set must always be explicit:
1. **Conditional finite-frame target:** inference conditional on the realized frame, with the finite-frame logistic coefficient as target.
2. **Unconditional regenerated-frame target:** inference averaged over a stated frame-generating mechanism, with a distribution-defined target.

These are distinct estimands. Do not compare their variance formulas as though they estimate the same quantity.

## 3. Statistical core to verify

For a realized frame F_M={(x_i,R_i)} and p_i(beta)=expit(x_i' beta), define
s_i(beta)=x_i{R_i-p_i(beta)} and let beta_F solve sum_i s_i(beta_F)=0, when a finite unique solution exists.

For an SRSWOR sample S of size n, define u_i=s_i(beta_F), with finite-frame mean zero, and
S_{u,M}=(M-1)^(-1) sum_i (u_i-u_bar_M)(u_i-u_bar_M)'.

The exact design covariance of the linearized score mean is
Var_d(u_bar_S | F_M) = (1-n/M) S_{u,M}/n.

The corresponding linearized coefficient covariance is
(1-n/M)/n A_M^(-1) S_{u,M} A_M^(-1),
where A_M=M^(-1) sum_i p_i(beta_F){1-p_i(beta_F)}x_i x_i'.

**Critical qualification:** this is exact for the covariance of the stated linearized score transformation. It is only a first-order approximation for the nonlinear sample logistic MLE. A valid theorem needs estimator existence, localization, Hessian invertibility/concentration under SRSWOR, and a controlled Taylor remainder. No exact finite-sample MLE-variance claim is permitted without proof.

For an IID regenerated frame followed by an independent fixed-size SRSWOR subsample, the selected observations are marginally IID from the frame-generating distribution. The unconditional target and variance therefore differ from conditional finite-frame design inference. Berger (2025) is direct prior art for broad unconditional estimating-equation inference, including logistic regression; the paper must not claim that general distinction as novel.

## 4. Prior evidence found in repository (not newly generated simulation)

The source branch `research/fpc-research-checkpoint-20261130` contains:
- archived `data/fpc_uploaded_output_2026-11-30.tsv` (496 rows, 32 setting groups);
- prior mathematical derivation and audit notes dated 2026-12-03;
- corrected arithmetic summaries and literature reassessment.

The source branch does **not** contain the original manuscript source/PDF, original generator/configuration/seeds/logs, T2 replicate-level output, failure-reason logs, or the claimed independent 64-setting implementation. A repository audit recorded these absences. Do not reconstruct a missing manuscript and call it the original.

## 5. Independent arithmetic check performed 2026-12-05

I fetched the archived TSV directly from the source branch and independently recomputed:
- 496 data rows;
- 32 groups keyed by design, M, n, zc, and model;
- oracle identity max absolute discrepancy:
  max |or_nofpc/or_fpc - M/(M-n)| = 8.66e-15 (floating-point scale);
- design-matched empirical/oracle ratio per row: emp/or_fpc for T1; emp/or_nofpc for T2;
- per-group means, minima, maxima, row counts, and n_ok ranges saved in `research/paper2/archived_table_group_audit_2026-12-05.csv`.

This is an independent arithmetic audit of the archived aggregate table, **not** a rerun or reproduction of the generating simulation. It does not establish the oracle estimands are correctly defined, validate the simulation generator, or recover Monte Carlo uncertainty absent replicate-level data.

## 6. Important inherited caveats

- The broad no-FPC principle for unconditional distribution-defined targets is prior art (Berger, 2025). Do not claim it as new.
- Archived summaries imply five unsuccessful T1 fits and two unsuccessful T2 fits in one sparse-event linear-model setting; original attempt and failure logs are missing.
- T2 is stored only as aggregate rows, so replicate-level Monte Carlo uncertainty cannot be reconstructed.
- The existing logistic linearization is first-order for the nonlinear MLE, not an exact finite-sample identity.
- The SRSWOR Hessian concentration argument and remainder proof remain unverified against original source.
- Existing notes identify a possible narrow contribution: finite-sample accuracy/failure behaviour of this particular fixed-frame logistic-MLE linearization under specified validation designs. This is a candidate contribution, not an established novelty claim.

## 7. Immediate research protocol

1. Recover the original Paper 2 manuscript, bibliography, generator, frozen configuration, seeds, logs, replicate-level outputs, and independent implementation.
2. Reconcile the exact estimands, definitions of every archived column, and T1/T2 sampling order.
3. Audit MLE existence and failure policy; report attempts, successes, failures, and whether results condition on success.
4. Re-derive the conditional score linearization from the actual estimator and design.
5. Use a concentration inequality valid for SRSWOR; do not silently substitute IID Hoeffding.
6. Bound the nonlinear Taylor remainder and state asymptotic regime and regularity assumptions.
7. Re-run only after source/configuration recovery, with frozen seeds and a complete attempt ledger.
8. Preserve raw replicate-level outputs, configuration, code revision, environment, logs, and checksums in this branch.
9. Report Monte Carlo uncertainty at the replicate level; never manufacture intervals from aggregate coverage columns.
10. Conduct a targeted and then systematic literature audit before making novelty claims.

## 8. Execution status for this session

- Repository and source branch inspected.
- Dedicated Paper 2 branch created from the FPC checkpoint; main/default branch untouched.
- Archived TSV arithmetic audit executed independently in-session.
- Group-level audit CSV saved in this Paper 2 branch.
- No simulation program was run: the generator, frozen configuration, and seed/log provenance needed for a scientifically valid rerun are absent from the inspected branch. Launching a substitute simulation would risk producing data for a different estimand or protocol and would not repair the existing evidence gap.
- No source code, manuscript, raw data, or prior branch was overwritten or deleted.

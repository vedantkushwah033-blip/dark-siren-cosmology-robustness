# Paper 2 execution record — rare-event SRSWOR and one-step covariance check

**Actual execution date:** 2026-12-05  
**Successful GitHub Actions run:** [47485807197](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47485807197)  
**Research branch:** research/paper2-finite-validation-uncertainty-20261205  
**Output directory:** research/paper2/experiments/rare_event_srswor_2026-12-05_onestep/  
**Status:** Completed; exploratory finite-frame simulations with independent data reconstruction.

## 1. Experiment design

For each of two separately generated finite frames, M=1500, with one standard-normal covariate and a logistic binary-outcome generator, we drew 10,000 independent SRSWOR validation samples at each n in {100, 300, 600}.

| Scenario | Generator coefficients | Seed | Realized frame events | Realized prevalence |
|---|---|---:|---:|---:|
| rare_6pct | (-3.0, 0.9) | 20261206 | 93 | 6.20% |
| rare_1_5pct | (-4.5, 0.9) | 20261207 | 24 | 1.60% |

Each scenario has 30,000 attempted sample fits; total = **60,000 attempted nonlinear sample-MLE fits**. All draws also have a one-step estimate, whether or not the nonlinear MLE exists. The target is conditional on each realized frame; it is not an unconditional regenerated-frame target.

## 2. Why the one-step comparison matters

Let beta_F denote the finite-frame logistic MLE, u_i=x_i{R_i-p_i(beta_F)}, ubar_S=n^(-1) sum_{i in S} u_i, and A_M the finite-frame information matrix.

Define the one-step estimator

    beta_tilde_S = beta_F + A_M^(-1) ubar_S.

For SRSWOR, the finite-population covariance identity gives

    Var_d(ubar_S | F_M) = (1-n/M) S_u,M / n.

Therefore

    Var_d(beta_tilde_S | F_M)
      = (1-n/M)/n A_M^(-1) S_u,M A_M^(-1).

This identity is exact for the one-step estimator. It is **not** an exact finite-sample variance formula for the nonlinear sample logistic MLE. That distinction is central to Paper 2.

## 3. MLE existence and failure results

All percentages below use 10,000 attempted draws per design.

| Scenario | n | Failed MLE fits | Failure rate | Main failure types |
|---|---:|---:|---:|---|
| rare_6pct | 100 | 24 | 0.24% | 7 all-zero; 17 complete separation |
| rare_6pct | 300 | 0 | 0.00% | none |
| rare_6pct | 600 | 0 | 0.00% | none |
| rare_1_5pct | 100 | 2,148 | **21.48%** | 1,889 all-zero; 254 complete separation; 5 line-search failures |
| rare_1_5pct | 300 | 42 | 0.42% | 34 all-zero; 8 complete separation |
| rare_1_5pct | 600 | 0 | 0.00% | none |

The one-covariate separation check is exact for this continuous one-dimensional covariate design: when both outcome classes are present, the outcome-class covariate ranges are checked for disjointness. This is a design-specific diagnostic, not a general multivariable separation detector.

## 4. Nonlinear MLE covariance versus first-order approximation

The following trace ratio compares the empirical covariance of successful nonlinear sample-MLE estimates with the first-order finite-frame covariance. **It is calculated only among successful fits**, so it is a selected distribution whenever failures occur.

| Scenario | n | MLE success-only trace ratio | Batch MC SE |
|---|---:|---:|---:|
| rare_6pct | 100 | 2.6626 | 0.2799 |
| rare_6pct | 300 | 1.1923 | 0.0212 |
| rare_6pct | 600 | 1.0843 | 0.0142 |
| rare_1_5pct | 100 | 3.0653 | 0.1897 |
| rare_1_5pct | 300 | 2.4589 | 0.1548 |
| rare_1_5pct | 600 | 1.3469 | 0.0281 |

The covariance inflation and the coefficient mean errors are conditional-on-success summaries. They cannot be described as the unconditional design variance of an MLE that does not exist for some draws. The large values at low event prevalence and smaller n are descriptive evidence of severe finite-sample instability and selection; they are not universal multiplicative corrections.

## 5. Exact one-step estimator Monte Carlo check

The one-step estimator is defined for **all 60,000 draws**. Its empirical covariance is compared with its exact design covariance formula.

| Scenario | n | Empirical one-step / exact linearized trace ratio | Batch MC SE |
|---|---:|---:|---:|
| rare_6pct | 100 | 1.0031 | 0.0125 |
| rare_6pct | 300 | 0.9976 | 0.0120 |
| rare_6pct | 600 | 0.9957 | 0.0124 |
| rare_1_5pct | 100 | 1.0017 | 0.0143 |
| rare_1_5pct | 300 | 0.9831 | 0.0132 |
| rare_1_5pct | 600 | 0.9748 | 0.0109 |

These finite Monte Carlo estimates are close to one overall. The 0.9748 result is about 2.3 of its reported batch standard errors below one; do not present it as exact numerical agreement. The algebraic design covariance identity is exact, while the table is a finite-replicate numerical check and motivates either a larger Monte Carlo run or another seed before a strong precision claim.

## 6. Independent audit and data integrity

The independent audit script:
- checked the raw attempt counts and status counts for every scenario/sample-size group;
- independently recomputed the nonlinear MLE covariance matrices and success-only mean errors;
- independently recomputed the one-step covariance matrices and all-draw mean errors;
- verified raw and summary SHA-256 checksums against each scenario manifest.

All audit checks passed. The index reports 60,000 raw rows across the two scenarios.

SHA-256:
- rare_6pct raw CSV: 2d1b317af2ebbca957a2001e7867534658e933a83663bd2df99c200cad729150
- rare_6pct summary CSV: 84cccb2d8e2fad63dc37e96507e7fca17c56c6e6ede77a2db0eb3c5eb19a5a3e
- rare_1_5pct raw CSV: 6bb8787a44ab30a6508bb5e2abe6b18c829e378732421507c6d56e078af6bfb3
- rare_1_5pct summary CSV: bed5f97769ea596b17c37f506928631f04efd76341ef5854a51989a09ba366ff

All raw ledgers, summaries, manifests and audit outputs were committed by the successful workflow to this branch. The previous rare-event batch (folder suffix 2026-12-06) is also retained; the authoritative rerun with the additional one-step data columns is the date-accurate 2026-12-05_onestep directory.

## 7. Interpretation and next actions

The results support three careful conclusions for the specified synthetic designs:
1. The one-step covariance identity is borne out numerically across these fixed-frame designs, including the rare-event frames.
2. The nonlinear sample MLE behaves very differently when event prevalence is low and the validation sample is small: its existence rate falls, and successful-fit covariance/mean summaries are highly affected by conditioning on success.
3. A nonlinear-MLE theorem must state its regularity/existence event and bound the inverse-Hessian replacement remainder; it cannot transfer the exact one-step covariance identity directly to the nonlinear MLE.

Next Paper 2 tasks: formalize the local remainder result, add a second-seed sensitivity run for the rarest scenario, and quantify how success-only selection affects the finite-frame MLE summaries. No Paper 1 galaxy-host reconstruction or Paper 3 Bayesian hidden-population modelling is developed here.

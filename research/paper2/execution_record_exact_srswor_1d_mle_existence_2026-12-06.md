# Paper 2 execution record — exact conditional SRSWOR probability of 1-D logistic-MLE non-existence

**Date:** 2026-12-06  
**Branch:** `research/paper2-finite-validation-uncertainty-20261205`  
**GitHub Actions run:** [47647066494 — successful](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47647066494)  
**Output directory:** `research/paper2/experiments/exact_srswor_1d_separation_2026-12-06/`

## 1. Objective

Compute the exact conditional SRSWOR probability that the unpenalized logistic MLE does not exist as a finite vector when the design matrix has an intercept and one continuous covariate. The finite frame is fixed; the validation sample is an SRSWOR subset of size (n). The event is mathematical MLE non-existence, not optimizer failure and not the validation design inclusion probability (n/M).

The computation is exact for the six generated finite frames with distinct covariates and the one-dimensional geometry described in the associated README. The script stores exact integer subset counts alongside decimal probabilities.

## 2. Computation and verification

- Six fixed finite frames, each (M=1500): one approximately 6% prevalence frame and five independently seeded approximately 1.5–2.1% prevalence frames.
- Six sample sizes per frame: (n=100,300,600,1000,1200,1350), giving 36 exact conditional probabilities.
- The program regenerated the frames using Python 3.12.16 and NumPy 2.5.5; seeds, (M), and realized event counts matched the previously committed experiment manifests.
- All 36 existing Monte Carlo status groups (10,000 draws each; 360,000 attempted draws total) were independently reconciled against their source summary CSVs across 24 source files.
- For every group, all-zero, all-one, complete-separation, numerical-only failure, and successful-fit totals reconciled to 10,000 attempts.
- The exact probability fell inside the corresponding **pointwise** 95% Wilson interval for the Monte Carlo mathematical-non-existence rate in all 36 groups. This is a diagnostic comparison, not a simultaneous 95% statement.
- The counting formula was compared with brute-force subset enumeration in 660 small-frame cases (frames of size 5–10). All matched. The program also verified that tied covariates are rejected.

Runtime for the GitHub Actions execution was approximately 5.91 seconds. Integrity hashes for generated CSV files are recorded in `verification.json` and `run_manifest.json`.

## 3. Exact results

The table reports (\Pr_d(\text{no finite unique MLE}\mid F_M)), not a Monte Carlo estimate.

| Finite frame | Events | n=100 | n=300 | n=600 | n=1,000 | n=1,200 | n=1,350 |
|---|---:|---:|---:|---:|---:|---:|---:|
| rare_6pct | 93 | 2.5873e-3 | 1.1980e-9 | 1.0446e-21 | 3.5858e-47 | 9.5265e-71 | 5.3597e-108 |
| rare_1_5pct | 24 | 2.1638e-1 | 5.3118e-3 | 4.6093e-6 | 2.4668e-12 | 7.8612e-18 | 1.7216e-25 |
| rare_1_5pct_seed2 | 28 | 1.6265e-1 | 2.5542e-3 | 9.3970e-7 | 6.1500e-14 | 2.4788e-20 | 2.4794e-29 |
| rare_1_5pct_seed3 | 26 | 1.8423e-1 | 3.0779e-3 | 1.4976e-6 | 2.5258e-13 | 2.7353e-19 | 1.2453e-27 |
| rare_1_5pct_seed4 | 29 | 1.5525e-1 | 1.8237e-3 | 4.3715e-7 | 1.4050e-14 | 3.1619e-21 | 1.3905e-30 |
| rare_1_5pct_seed5 | 31 | 1.2777e-1 | 9.6149e-4 | 1.0818e-7 | 8.5597e-16 | 5.8922e-23 | 4.8686e-33 |

## 4. Main findings

1. **Low validation fractions can create substantial non-existence risk in rare frames.** In the frame with 24 events out of 1,500, the exact failure probability at (n=100) is 0.21638. Of this, 0.18841 is the all-zero-sample probability and approximately 0.02796 is complete separation. In the same frame the probability is 0.005312 at (n=300), and (4.6093\times10^{-6}) at (n=600).

2. **Realized finite-frame geometry matters beyond nominal prevalence.** The five rare frames have 24–31 events (1.60%–2.07%), but their exact (n=100) failure probabilities range from 0.12777 to 0.21638. Their (n=300) values range from 0.0009615 to 0.005312. This is a conditional finite-frame result: both event count and the placement of positive/negative outcomes in covariate order determine the probability.

3. **The failure probability falls sharply over the tested validation fractions.** In the five rare frames, all exact probabilities at (n=600) are below (4.61\times10^{-6}); by (n=1,000), the largest is (2.47\times10^{-12}). This trend is established only at the six evaluated sample sizes, not as a theorem of monotonicity for every integer (n).

4. **Numerical non-convergence must not be called separation.** The Monte Carlo input explicitly keeps line-search failures separate from all-zero/all-one samples and complete separation. The exact expression counts only mathematical non-existence; numerical-only failures are excluded from the event being compared.

## 5. Interpretation and limits

This supplies a closed-form combinatorial calculation for the conditional finite-frame existence probability in the one-dimensional logistic case. It is not a multivariate result, not an exact finite-sample covariance result for the nonlinear MLE, and not an unconditional regenerated-frame probability. Tied (z_i) values are outside the stated formula and are rejected by the implementation.

The Monte Carlo comparisons use the existing committed simulation ledger; the exact probabilities do not depend on Monte Carlo. Agreement with a Monte Carlo confidence interval is a useful implementation check but does not, on its own, prove the research novelty or establish a statistical theorem beyond this one-dimensional setting.

## 6. Research implications and next mathematical step

The decomposition isolates the contributions of (i) all-one-class samples and (ii) complete separation. Under rare outcomes, the all-zero component can dominate at small (n); however, separation remains material and differs across realized frames. This suggests that any practical sample-size rule should use frame-level outcome/covariate geometry rather than prevalence alone.

The next extension would be a multivariate finite-frame separation-probability bound or an efficient geometric probability calculation for general covariates. That requires new theory; the present one-dimensional identity must not be generalized by assertion.

## 7. Durable outputs

All outputs are committed to the Paper 2 branch:
- exact integer counts and probabilities: `exact_mle_failure_probabilities.csv`;
- 9,000 frame records: `finite_frames.csv`;
- frame metadata and hashes: `frame_summary.csv`;
- source Monte Carlo comparison: `monte_carlo_crosscheck.csv`;
- source status-count input: `observed_status_counts.csv`;
- program output verification: `verification.json`;
- full run record: `run_manifest.json`;
- combinatorial derivation and reproduction details: `README.md`.

No main/default branch changes, merges, or pull requests were made.


## 8. Independent all-sample-size dynamic-programming extension

A second implementation was added after the first exact run. Rather than summing over unique extreme positive/negative pairs, it uses dynamic programming over the sorted binary outcome sequence to count all subsets whose labels are ordered as positive-then-negative or negative-then-positive. Adding the all-positive and all-negative subsets gives the exact failure count for every sample size.

This independent DP produced **8,994 exact rows**: all (n=2,\ldots,1500) for each of the six finite frames. It exactly matched all six integer count components and denominators at the 36 previously evaluated sample-size groups. It also passed **780 additional brute-force subset comparisons** for small frames and checked monotonicity over 120 small-frame sequences. GitHub Actions run [47647969467](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47647969467) completed successfully after the audit-counter fix; the full DP step took approximately 2.56 seconds.

### Monotonicity result

For a fixed scalar frame with distinct covariates, finite-MLE existence is hereditary under sample inclusion: if the positive and negative covariate ranges overlap strictly in one sample, adding units can only expand both intervals, so the overlap remains. Coupling SRSWOR samples as prefixes of a uniformly random permutation therefore proves (q_{n+1}(F_M)\le q_n(F_M)) for every (n) in this one-dimensional setting. The six computed all-(n) curves all satisfy this property.

### First validation size below selected conditional risk thresholds

| Frame | (q_n\le0.1) | (q_n\le0.01) | (q_n\le0.001) | (q_n\le10^{-6}) | (q_n\le10^{-9}) | (q_n\le10^{-12}) |
|---|---:|---:|---:|---:|---:|---:|
| 6.2% frame (93 events) | 43 | 80 | 115 | 213 | 303 | 386 |
| 1.60% frame (24 events) | 145 | 269 | 380 | 655 | 862 | 1,018 |
| 1.87% frame (28 events) | 126 | 238 | 341 | 598 | 796 | 949 |
| 1.73% frame (26 events) | 132 | 246 | 350 | 614 | 818 | 974 |
| 1.93% frame (29 events) | 122 | 228 | 325 | 575 | 770 | 923 |
| 2.07% frame (31 events) | 111 | 209 | 299 | 535 | 724 | 876 |

These are exact conditional results for the six synthetic frames, not universal sample-size recommendations. They demonstrate strong dependence on realized finite-frame geometry, not prevalence alone.

### Additional committed outputs

- `exact_all_n_probability_curve.csv`: 8,994 rows, every (n) from 2 through 1,500, with exact integer failure and total subset counts.
- `threshold_summary.csv`: wide machine-readable threshold-crossing table.
- `dp_audit.json`: independent DP agreement, 780 brute-force checks, monotonicity audit, runtime, and SHA-256 values.
- `scripts/audit_paper2_exact_srswor_dp.py`: independent DP implementation.

The mathematical statement and its proof are recorded in `research/paper2/mathematical_note_exact_srswor_existence_dp_2026-12-06.md`. The scope remains one continuous covariate with distinct values; this is not a multivariate separation result.

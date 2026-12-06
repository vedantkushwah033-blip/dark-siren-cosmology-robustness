# Exact SRSWOR probability of logistic-MLE non-existence in a finite frame

**Paper:** 2 — finite-population validation sampling  
**Date:** 2026-12-06  
**Branch:** `research/paper2-finite-validation-uncertainty-20261205`  
**Status:** Exact combinatorial result for the one-covariate design; computationally cross-checked against an existing Monte Carlo experiment.

## Question and scope

For a realized finite frame (F_M={(z_i,R_i)}_{i=1}^M) with an intercept and one continuous covariate, what is the exact conditional probability—under simple random sampling without replacement (SRSWOR) of (n) validation units—that the unpenalized logistic maximum-likelihood estimator does not exist as a finite vector?

The frame is held fixed. The probability is over all (inom{M}{n}) equally likely validation subsets. This result does not concern the (n/M) design inclusion probability itself; it concerns whether the fitted logistic coefficient exists for the outcome/covariate values selected into the validation subset.

Assume all (z_i) are distinct. Tied-covariate frames are rejected by the program rather than assigned an unsupported formula. This is not a multivariate separation result.

## Exact counting identity

Sort the finite frame by increasing (z). Let (P) and (N) denote the numbers of positive and negative outcomes. In addition to all-zero and all-one subsets, a sample has complete separation in exactly one of two directions.

For the direction in which all selected positives lie to the left of all selected negatives, every separated subset has a unique selected maximum-positive index (i) and minimum-negative index (j), with (z_i<z_j). Once these two extreme units are selected, the remaining (n-2) units must be chosen from positives to the left of (i) and negatives to the right of (j). Thus the number of subsets associated with that extreme pair is
[
\binom{P_{<i}+N_{>j}}{n-2}.
]
Summing over positive (i), negative (j>i) gives the count for that orientation. Reversing the labels gives the other orientation. The two oriented separation classes, all-zero subsets, and all-one subsets are mutually disjoint.

Therefore
[
\Pr_d(\text{no finite logistic MLE}\mid F_M)
=
\frac{
\binom{N}{n}+\binom{P}{n}
+ C_{+\,<\,-}+C_{-\,<\,+}
}{
\binom{M}{n}
},
]
where each oriented count is the sum of the extreme-pair binomial counts above (with labels reversed for the second orientation). Binomial coefficients outside their valid range are treated as zero.

## Frozen finite frames and Monte Carlo check

The program regenerates six deterministic (M=1500) frames using the seeds and generator coefficients listed in `frame_summary.csv` and checks their event totals against the committed scenario manifests. Six sample sizes (100, 300, 600, 1000, 1200, 1350) produce 36 frame/design groups.

For each group, the exact combinatorial probability is compared with status counts from 10,000 repeated SRSWOR draws already present in the repository (360,000 attempts total). Mathematical non-existence is counted as all-zero, all-one, or complete separation. Numerical fitting failures remain a distinct category and are not misclassified as mathematical non-existence. The exact probability is checked against the pointwise 95% Wilson interval for the Monte Carlo mathematical-failure proportion.

The code also checks the counting identity against direct enumeration for 660 small-frame cases (frame sizes 5–10, multiple binary labelings and all interior sample sizes). A separate tied-covariate rejection check is included.

## Files

- `observed_status_counts.csv`: source-attempt status tallies and links to the 36 already-committed summary groups.
- `finite_frames.csv`: regenerated frame records ((z_i,R_i)) and seed labels.
- `frame_summary.csv`: generator settings, realized event counts, prevalence, and frame hashes.
- `exact_mle_failure_probabilities.csv`: exact integer subset counts and exact probabilities.
- `monte_carlo_crosscheck.csv`: observed failures, Wilson intervals, exact probability, and expected count.
- `verification.json`: small-frame brute-force checks, source-data reconciliation, frame manifest checks, and hashes.
- `run_manifest.json`: reproducibility record and scope limitations.

## Interpretation and limitations

This gives an exact, frame-conditional probability for one-dimensional logistic separation under SRSWOR. It is a concrete result for existence/failure accounting, not a result about the exact finite-sample variance of the nonlinear MLE. The separate one-step estimator has its own exact finite-frame design covariance; none of that makes the nonlinear MLE covariance exact.

The six frames are synthetic. The result does not establish unconditional frame-generation performance, a general multivariate existence formula, a feasible variance estimator, or a new asymptotic theorem. Numerical solver failure is kept separate. Exact conditional probabilities vary across realized frames even at the same nominal generator settings, so reporting only prevalence or one average rate would conceal relevant finite-frame heterogeneity.

## Reproduction

Run both programs from repository root on the Paper 2 branch with Python 3.12 and NumPy 2.5.5:

```bash
python scripts/exact_paper2_srswor_separation_probabilities.py
python scripts/audit_paper2_exact_srswor_dp.py
```

The dedicated GitHub Actions workflow executes both programs and commits all generated data and integrity records to this same branch. No main/default-branch changes, merges, or pull requests are part of this work.

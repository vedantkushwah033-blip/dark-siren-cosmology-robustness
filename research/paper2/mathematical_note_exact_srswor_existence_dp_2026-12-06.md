# Exact finite-frame existence probabilities for one-dimensional logistic regression under SRSWOR

**Paper 2 mathematical note**  
**Date:** 2026-12-06  
**Status:** Exact finite-frame result and independently audited computation  
**Implementation:** `scripts/exact_paper2_srswor_separation_probabilities.py` and `scripts/audit_paper2_exact_srswor_dp.py`

## 1. Setup and estimand

Let the realized finite frame be
[
F_M=\{(z_i,R_i):i=1,\ldots,M\},
]
where (z_i\in\mathbb R) are pairwise distinct, (R_i\in\{0,1\}), and the logistic model has an intercept and one scalar covariate:
[
\Pr(R_i=1\mid z_i)=\operatorname{logit}^{-1}(\beta_0+\beta_1z_i).
]

For a fixed-size simple random sample without replacement (S_n\subseteq\{1,\ldots,M\}), with (|S_n|=n), define
[
q_n(F_M)=\Pr_d\{\text{the unpenalized logistic MLE on }S_n
\text{ does not exist as a finite vector}\mid F_M\}.
]
The subscript (d) denotes the SRSWOR design probability. This is not the design inclusion probability (n/M). The finite frame is conditioned upon; the probability is over its ({M\choose n}) equally likely subsets.

The result below is restricted to one continuous predictor and distinct covariates. It does not cover general multivariate separation or tied predictor values.

## 2. One-dimensional existence criterion

For a sample containing both outcome classes, define
[
I_+(S)=
[\min_{i\in S:R_i=1}z_i,\max_{i\in S:R_i=1}z_i],
\qquad
I_-(S)=
[\min_{i\in S:R_i=0}z_i,\max_{i\in S:R_i=0}z_i].
]

Because all frame covariates are distinct, the unpenalized logistic MLE is finite and unique if and only if both classes are represented and these intervals overlap with strict inequalities:
[
\max_{i\in S:R_i=1}z_i
>
\min_{i\in S:R_i=0}z_i,
\qquad
\max_{i\in S:R_i=0}z_i
>
\min_{i\in S:R_i=1}z_i.
]
If one class is absent, or the positive and negative ranges are disjoint, the sample is separated or has a one-class outcome and no finite MLE exists. Distinct covariates also ensure full column rank for the intercept-plus-slope design matrix whenever (n\ge2).

In one dimension, disjoint positive and negative ranges are exactly the two possible complete-separation orientations. This reduces the non-existence event to four disjoint cases: all-zero outcomes, all-one outcomes, positive values entirely below negative values, or negative values entirely below positive values.

## 3. Exact extreme-pair counting identity

Sort the frame so that (z_1<\cdots<z_M). Let (P) and (N=M-P) be the total positive and negative counts.

For positive-left-of-negative separation, each separated subset has a unique selected maximum-positive index (i) and minimum-negative index (j>i). After selecting these two extremes, the remaining (n-2) units must be selected from the positive units before (i) and negative units after (j). If (P_{<i}) is the number of positives before (i) and (N_{>j}) the number of negatives after (j), the number of subsets associated with this pair is
[
{P_{<i}+N_{>j}\choose n-2}.
]
Summing over positive (i) and negative (j>i) gives (C_{+prec-}(n)). Reversing the labels gives (C_{-prec+}(n)).

The exact number of non-existence subsets is therefore
[
D_n(F_M)=
{N\choose n}+{P\choose n}
+C_{+prec-}(n)+C_{-prec+}(n),
]
where invalid binomial coefficients are zero. Consequently,
[
\boxed{q_n(F_M)=
\frac{D_n(F_M)}{{M\choose n}}.}
]

The categories are disjoint: a one-class sample cannot be mixed, and a mixed sample cannot be separated in both opposite directions when all (z_i) are distinct.

The implementation stores the numerator and denominator as exact arbitrary-precision integers; the decimal probability is provided for interpretation and plots.

## 4. Heredity and monotonicity of non-existence risk

**Proposition.** For a fixed finite frame with distinct scalar covariates, if a sample (S) has a finite unique logistic MLE, then every superset (T\supseteq S) also has a finite unique logistic MLE. Consequently,
[
q_{n+1}(F_M)\le q_n(F_M),\qquad 2\le n<M.
]

**Proof.** A finite unique MLE for (S) means that both outcome classes occur and their scalar covariate intervals overlap strictly. On enlarging (S) to (T), the positive-class minimum can only decrease and its maximum can only increase; the same is true of the negative-class interval. Thus any strict overlap inequalities already holding for (S) continue to hold for (T). Both classes remain represented, and the design matrix remains full rank because the covariates are distinct. Hence the larger sample also has a finite unique MLE.

Now couple the SRSWOR samples by taking a uniformly random permutation of the (M) frame units and defining (S_n) as its first (n) elements. Each (S_n) is marginally an SRSWOR sample of size (n), and (S_n\subset S_{n+1}). By the first part, the indicator of MLE non-existence cannot increase along this nested sequence. Taking expectations gives (q_{n+1}(F_M)\le q_n(F_M)). (square)

This is a deterministic one-dimensional finite-frame property; it is not an asymptotic approximation. The distinct-covariate condition and scalar geometry are part of the statement.

## 5. Independent dynamic-programming representation

The full (n=2,\ldots,M) curve was independently computed by dynamic programming on the sorted binary sequence (R_{(1)},\ldots,R_{(M)}).

For one orientation, let (A_k(t)) count nonempty (k)-subsets among the first (t) sorted units consisting only of the first outcome label (for example, positives). Let (B_k(t)) count (k)-subsets containing at least one first-label unit followed by at least one opposite-label unit, with no first-label unit selected after the first opposite-label unit.

Initialize (A_k(0)=B_k(0)=0) for (k\ge1). When the next frame label is the first label, update in descending (k):
[
A_1(t)=A_1(t-1)+1,
\qquad
A_k(t)=A_k(t-1)+A_{k-1}(t-1)\quad(k\ge2),
]
while (B_k(t)=B_k(t-1)). When the next label is the opposite label, (A_k(t)=A_k(t-1)), and
[
B_k(t)=B_k(t-1)+B_{k-1}(t-1)+A_{k-1}(t-1),
\quad k\ge2,
]
with (B_1(t)=0).

At (t=M), (B_n(M)) is the exact number of mixed separated subsets in that orientation. Running the same recurrence with labels reversed gives the opposite orientation. Adding ({N\choose n}+{P\choose n}) gives (D_n(F_M)) for every sample size. This recurrence is algorithmically distinct from the extreme-pair sum and provides an independent audit.

## 6. Computational audit

The GitHub Actions run uses Python 3.12.16 and NumPy 2.5.5. It regenerates six deterministic (M=1500) frames (one 6.2% event frame and five rare frames with 1.60%–2.07% realized event prevalence).

The first implementation evaluated six sample sizes for each frame, producing 36 exact probabilities. Each of these 36 exact probabilities fell within the pointwise 95% Wilson interval from 10,000 existing SRSWOR Monte Carlo draws per group (360,000 attempts total). Source status totals were reconciled against 24 committed CSV files, with numerical-only fitting failures kept separate from mathematical non-existence.

The independent dynamic program then computed all 1,499 sample sizes (n=2,\ldots,1500) for each of the six frames, producing 8,994 exact probability rows. It matched every one of the 36 extreme-pair integer counts and denominators. A further 780 small-frame brute-force comparisons (frame sizes 5–10, multiple binary label sequences, and all sample sizes (2\le n\le M)) passed. The monotonicity property was checked in those 120 small-frame sequences and in all six full-size curves.

For these frames, the exact failure probability is 1 at (n=2) (every two-point sample is either one-class or perfectly separated), and 0 at (n=1500) (the full frames have overlapping outcome-class covariate ranges). The six exact curves are monotone nonincreasing, as guaranteed by the proposition.

## 7. Minimum (n) crossing selected risk thresholds

Because of the monotonicity proposition, the following is the smallest integer validation size at which the exact conditional non-existence probability is at or below the stated threshold:

| Frame | (q_n\le0.1) | (q_n\le0.01) | (q_n\le0.001) | (q_n\le10^{-6}) | (q_n\le10^{-9}) | (q_n\le10^{-12}) |
|---|---:|---:|---:|---:|---:|---:|
| 6.2% frame (93 events) | 43 | 80 | 115 | 213 | 303 | 386 |
| 1.60% frame (24 events) | 145 | 269 | 380 | 655 | 862 | 1,018 |
| 1.87% frame (28 events) | 126 | 238 | 341 | 598 | 796 | 949 |
| 1.73% frame (26 events) | 132 | 246 | 350 | 614 | 818 | 974 |
| 1.93% frame (29 events) | 122 | 228 | 325 | 575 | 770 | 923 |
| 2.07% frame (31 events) | 111 | 209 | 299 | 535 | 724 | 876 |

These are design-risk thresholds for the six specific synthetic finite frames, not recommended sample sizes for a real survey. The exact numbers depend on the realized outcome/covariate arrangement, not only the event prevalence.

## 8. Scope and limitations

This result addresses finite-MLE existence in a one-dimensional logistic model conditional on a fixed synthetic finite frame. It does not provide an exact covariance or confidence interval for the nonlinear MLE, a feasible inference procedure for an unknown frame, a multivariate separation probability, or unconditional performance over a frame-generation mechanism. It does not use observed GW/catalogue data or make a cosmological (H_0) estimate.

The monotonicity proposition is useful for organizing sample-size sensitivity, but by itself is not claimed as a new general theorem for multivariate logistic regression. Research novelty will require a practical estimation/uncertainty procedure and a broader theoretical contribution beyond this exact one-dimensional counting problem.

## 9. Reproduction and files

From the repository root on the Paper 2 branch:
```bash
python scripts/exact_paper2_srswor_separation_probabilities.py
python scripts/audit_paper2_exact_srswor_dp.py
```

All data and code are stored under:
`research/paper2/experiments/exact_srswor_1d_separation_2026-12-06/`
and the two program files are stored under `scripts/`. The dedicated Actions workflow runs both programs and commits generated tables, hashes, and verification records to this branch only.

# FPC manuscript correction addendum
**Date:** 30 November 2026  
**Status:** Mathematical insertions drafted from the project description and the earlier checkpoint. This is not a verified edit of the manuscript: the actual `paper.tex`, bibliography, and current source implementation were not present in the accessible repository branch.

## A. Corrected Hessian-entry bound

For a logistic model with covariate vector (x_i), fitted probability (p_i(\beta)=\operatorname{expit}(x_i^\top\beta)), and empirical Hessian
[
H_m(\beta)=\frac1m\sum_{i=1}^m p_i(\beta)(1-p_i(\beta))x_ix_i^\top,
]
the ((j,k))-entry is an average of
[
h_{i,jk}(\beta)=p_i(\beta)(1-p_i(\beta))x_{ij}x_{ik}.
]
If (|x_{ij}|\le B_j) and (|x_{ik}|\le B_k), then (0\le p_i(1-p_i)\le1/4) implies
[
h_{i,jk}(\beta)\in[-B_jB_k/4,B_jB_k/4].
]
The interval width is (B_jB_k/2). Thus, for independent observations, Hoeffding's inequality gives
[
\Pr\{|H_{m,jk}(\beta)-E H_{m,jk}(\beta)|\ge t\}
\le 2\exp\left(-\frac{8mt^2}{B_j^2B_k^2}\right).
]
This corrects the range-width error. It is an independent-observation bound. If the Hessian is computed from an SRSWOR validation sample from a fixed frame, use a concentration inequality appropriate to sampling without replacement, with its finite-population factor and exact assumptions stated. Do not reuse the independent bound without justification.

For a uniform matrix bound, a union bound over (p^2) entries gives
[
\Pr\{\|H_m-EH_m\|_{\max}\ge t\}
\le 2p^2\exp\left(-\frac{8mt^2}{B_{\max}^4}\right)
]
when every coordinate is bounded in absolute value by (B_{\max}). This is an entrywise max-norm statement, not automatically a spectral-norm statement. A spectral-norm conclusion needs a dimension-dependent conversion or a matrix concentration argument.

## B. Estimator-existence and regularity assumption

Add an explicit assumption before any use of the finite-frame MLE or inverse Hessian:

**Finite-frame existence assumption.** For the realized finite frame, the logistic likelihood has a finite and unique maximizer (\hat\beta_F), and the observed information matrix at that maximizer is nonsingular. In particular, the frame design matrix has full column rank and the outcomes/design do not exhibit complete or quasi-complete separation.

Full column rank alone does not guarantee a finite logistic MLE. If separation occurs, the frame must be recorded as a failed/nonexistent-fit case or handled by a separately justified estimator; it must not be silently discarded.

For asymptotic/remainder arguments, state the additional uniform conditions actually used: bounded covariates (or suitable moment/tail conditions), a parameter neighbourhood containing the estimator with high probability, a positive lower bound on the minimum eigenvalue of the population/frame information matrix, and a Lipschitz bound on the Hessian over that neighbourhood. Do not assert these conditions are empirically satisfied until diagnostics are reported.

## C. First-order design expansion: safe statement

Let the fixed frame have size (M), and let (\hat\beta_F) solve the full-frame score equation. Define
[
u_i=x_i\{R_i-p_i(\hat\beta_F)\},\qquad
\frac1M\sum_{i=1}^M u_i=0.
]
Let (S\) be an SRSWOR sample of size (n), and let
[
U_S(\beta)=\frac1n\sum_{i\in S}x_i\{R_i-p_i(\beta)\}.
]
The sample estimator solves (U_S(\hat\beta_S)=0). A Taylor expansion around (\hat\beta_F) gives
[
0=U_S(\hat\beta_F)-H_S(\tilde\beta)(\hat\beta_S-\hat\beta_F),
]
for a point (\tilde\beta) on the segment joining the two estimates, where
[
U_S(\hat\beta_F)=\bar u_S=\frac1n\sum_{i\in S}u_i.
]
If the sample Hessian is nonsingular along that segment,
[
\hat\beta_S-\hat\beta_F=H_S(\tilde\beta)^{-1}\bar u_S.
]
Replacing the random Hessian by the finite-frame information matrix (A_M) yields the first-order linearization
[
\hat\beta_S-\hat\beta_F
\approx A_M^{-1}\bar u_S.
]
For the linearized term, the exact SRSWOR covariance is
[
\operatorname{Var}_d(\bar u_S\mid\mathcal F_M)
=\frac{1-n/M}{n}S_{u,M},
quad
S_{u,M}=\frac1{M-1}\sum_{i=1}^M(u_i-\bar u_F)(u_i-\bar u_F)^\top.
]
Since the full-frame score is zero at the exact MLE, (\bar u_F=0) analytically; numerical code should nevertheless center explicitly and report the score residual. Therefore the first-order covariance approximation is
[
\operatorname{Var}_d(\hat\beta_S\mid\mathcal F_M)
\approx\frac{1-n/M}{n}A_M^{-1}S_{u,M}A_M^{-1}.
]

**Critical:** this is a first-order linearization, not an exact finite-sample variance identity for the nonlinear logistic estimator. The manuscript's remainder bound must quantify the effect of replacing (H_S(\tilde\beta)^{-1}) by (A_M^{-1}). The exact bound depends on the paper's existing assumptions and cannot safely be reconstructed from the summary alone. Retain the existing proven remainder only after checking its derivation line by line.

## D. Exact nested two-phase SRSWOR proposition

**Proposition.** Let a finite population have (N) units. Draw (S_1) by SRSWOR with size (M), then draw (S_2) by SRSWOR with size (n\le M) from (S_1). Marginally over both phases, (S_2) is SRSWOR of size (n) from the original (N)-unit population.

**Proof.** For any fixed (n)-subset (A) of the original population,
[
\Pr(S_2=A)=\Pr(A\subset S_1)\Pr(S_2=A\mid A\subset S_1).
]
There are (\binom{N-n}{M-n}) first-phase samples containing (A), out of (\binom NM) possible first-phase samples. Conditional on (A\subset S_1), every (n)-subset of (S_1) is equally likely. Hence
[
\Pr(S_2=A)=
\frac{\binom{N-n}{M-n}}{\binom NM}
\frac1{\binom Mn}
=\frac1{\binom Nn}.
]
This probability is constant over all (n)-subsets, proving the result. \(\square\)

For a finite-population mean, this yields the marginal variance
[
\operatorname{Var}(\bar y_{S_2})
=\frac{1-n/N}{n}S_N^2,
quad S_N^2=\frac1{N-1}\sum_{i=1}^N(y_i-\bar y_N)^2.
]
Conditionally on the realised first-phase sample,
[
\operatorname{Var}(\bar y_{S_2}\mid S_1)
=\frac{1-n/M}{n}S_M^2.
]
The two formulas answer different questions. For a logistic estimator, the proposition establishes the sampling-design distribution of the nested sample, but the variance formula for the nonlinear estimator still requires a separate estimating-equation linearization.

## E. Oracle-check reporting protocol

For each setting, report:
- (M,n,n/M), event prevalence or rare-event indicator, model form, and frame identifier/replicate;
- first-order FPC multiplier (1-n/M);
- oracle variance and first-order variance on the same estimand/scale;
- ratio (R=V_{oracle}/V_{first-order});
- relative excess (100(R-1)\%);
- Monte Carlo uncertainty for both variance estimates and their ratio;
- attempted fits, successful fits, and failures.

The reported 1–13% excess for (n\ge300), and up to 56% at (n=100) in rare-event cases, are project-owner-reported findings pending inspection of the actual new oracle output. They must not be presented as a universal correction or pooled across incompatible estimands. The first-order FPC multiplier and residual finite-sample inflation are separate phenomena.

## F. Replacement conclusion (provisional)

> The finite-population correction is determined by the sampling design and the population relative to which inference is conducted. Under fixed-frame validation sampling, the correction reflects the validation sample's fraction of that frame. Under nested sampling, the relevant correction depends on whether inference is conditional on the first-phase sample or marginal over both sampling phases. In the examined synthetic settings, oracle comparisons support the first-order correction factor while also indicating residual finite-sample variance inflation, particularly for smaller validation samples and rare-event conditions. These discrepancies motivate explicit attention to higher-order effects when applying first-order variance approximations. The findings are limited to the specified synthetic designs and do not establish a universal correction for nonlinear estimators.

## G. Required checks before merging into the manuscript

1. Compare every symbol and normalization against the current `paper.tex` (especially (M,n), (A_M), and the denominator (M-1)).
2. Check whether (A_M) is the observed information evaluated at the finite-frame MLE or its expectation under the generator.
3. Confirm the paper's Hessian bound is conditional or unconditional and use the matching concentration inequality.
4. Verify the remainder bound under the corrected concentration argument.
5. Confirm the finite-frame MLE existence assumption matches the actual simulated estimator and failure policy.
6. Ensure the nested-sampling estimand and conditioning set are explicitly named.
7. Recompute the oracle table from the raw new output and add uncertainty.
8. Compile the corrected manuscript and rerun all mathematical/numerical tests.

# FPC theory derivation: conditional logistic linearization and regenerated-frame target

**Date:** 3 December 2026  
**Branch:** `research/fpc-research-checkpoint-20261130`  
**Status:** Derivation note for later comparison with the missing manuscript proof. It is not a claim that the project's implementation has been verified.

## 1. Objects and targets

Let the realized finite frame be
\[
\mathcal F_M=\{(x_i,R_i):i=1,\ldots,M\},
\]
where \(x_i\in\mathbb R^p\) and \(R_i\in\{0,1\}\). Define
\[
p_i(\beta)=\operatorname{expit}(x_i^\top\beta),\qquad
s_i(\beta)=x_i\{R_i-p_i(\beta)\}.
\]

The finite-frame logistic target \(\beta_F\) is a finite, unique solution of
\[
\sum_{i=1}^M s_i(\beta_F)=0.
\]
This is a realized-frame target. It is random if the frame itself was generated randomly, but it is fixed under the conditional design distribution given \(\mathcal F_M\).

Draw a validation sample \(S\) of size \(n\) by SRSWOR from the fixed frame. Let \(\widehat\beta_S\) solve
\[
\sum_{i\in S}s_i(\widehat\beta_S)=0.
\]
This requires the sample estimator to exist and be finite. A sample with complete or quasi-complete separation may have no finite unpenalized logistic MLE; full column rank alone does not rule this out.

## 2. First-order conditional design expansion

Define the sample mean score
\[
\bar s_S(\beta)=\frac1n\sum_{i\in S}s_i(\beta)
\]
and the full-frame score mean \(\bar s_M(\beta)=M^{-1}\sum_{i=1}^M s_i(\beta)\). At \(\beta_F\), the defining equation gives \(\bar s_M(\beta_F)=0\).

The negative derivative of the score mean is
\[
A_S(\beta)=\frac1n\sum_{i\in S}
p_i(\beta)\{1-p_i(\beta)\}x_ix_i^\top.
\]
The corresponding full-frame matrix is
\[
A_M(\beta)=\frac1M\sum_{i=1}^M
p_i(\beta)\{1-p_i(\beta)\}x_ix_i^\top.
\]

A mean-value expansion along the segment from \(\beta_F\) to \(\widehat\beta_S\) gives
\[
0=\bar s_S(\widehat\beta_S)
=\bar s_S(\beta_F)
-\widetilde A_S(\widehat\beta_S-\beta_F),
\]
where
\[
\widetilde A_S=\int_0^1 A_S\{\beta_F+t(\widehat\beta_S-\beta_F)\}\,dt.
\]
Consequently, whenever \(\widetilde A_S\) is invertible,
\[
\widehat\beta_S-\beta_F
=\widetilde A_S^{-1}\bar s_S(\beta_F).
\]

The first-order approximation replaces \(\widetilde A_S\) by \(A_M(\beta_F)\):
\[
\widehat\beta_S-\beta_F
\approx A_M(\beta_F)^{-1}\bar s_S(\beta_F).
\]
This replacement is not an identity. It needs a design-appropriate concentration argument for \(A_S-A_M\), control of the Taylor remainder, consistency/localization of \(\widehat\beta_S\), and a lower eigenvalue bound for the relevant Hessian matrices.

## 3. Exact design variance of the linearized score

Set \(u_i=s_i(\beta_F)\). Since the full-frame score equation holds,
\[
\bar u_M=\frac1M\sum_{i=1}^M u_i=0.
\]
Define the finite-frame covariance matrix with the conventional denominator
\[
S_{u,M}=\frac1{M-1}\sum_{i=1}^M
(u_i-\bar u_M)(u_i-\bar u_M)^\top.
\]

Under SRSWOR of size \(n\), the exact design covariance of the sample mean is
\[
\operatorname{Var}_d\{\bar u_S\mid\mathcal F_M\}
=\frac{1-n/M}{n}S_{u,M}.
\]
Therefore the covariance of the *linearized estimator* is exactly
\[
\operatorname{Var}_d\{A_M(\beta_F)^{-1}\bar u_S\mid\mathcal F_M\}
=\frac{1-n/M}{n}
A_M(\beta_F)^{-1}S_{u,M}A_M(\beta_F)^{-1},
\]
where the inverse is symmetric because \(A_M\) is symmetric.

For the actual nonlinear logistic estimator, this is only a first-order approximation:
\[
\operatorname{Var}_d(\widehat\beta_S\mid\mathcal F_M)
\approx\frac{1-n/M}{n}
A_M^{-1}S_{u,M}A_M^{-1}.
\]
The exactness applies to the finite-population covariance of the linearized score mean, not to the nonlinear MLE.

### Important centering point

The score contributions must be centered at their finite-frame mean. In exact arithmetic, the mean is zero at the finite-frame MLE. Numerically, record the score residual
\[
r_F=\left\|M^{-1}\sum_i s_i(\widehat\beta_F)\right\|_2
\]
and do not assume it is exactly zero merely because an optimizer returned success. If a nonzero residual is material, use explicit centering in \(S_{u,M}\) and report the residual.

## 4. Regenerated-frame target and total variance

Now suppose the frame values are generated IID from a distribution \(\mathcal F\), and an SRSWOR sample of fixed size \(n\) is selected independently of their values. Conditional on the generated frame, the sample has a design distribution. Marginally over frame generation and selection, the selected ordered observations have the same joint distribution as \(n\) IID draws from \(\mathcal F\).

Thus, for an estimator based only on the selected observations, its unconditional sampling distribution is the ordinary IID-sample distribution under this setup. No additional finite-frame FPC is inserted into the variance for a distribution-defined target \(\beta_0\). This follows from the target and marginal sampling law, not from an approximation that \(n/M\) is small.

For a finite-frame target \(\beta_F\), however, conditional design variance still uses the FPC. When studying error relative to \(\beta_0\), the law of total variance separates
\[
\operatorname{Var}(\widehat\beta_S-\beta_0)
=\mathbb E_{\mathcal F}\left[
  \operatorname{Var}_d(\widehat\beta_S\mid\mathcal F_M)
\right]
+\operatorname{Var}_{\mathcal F}\left[
  \mathbb E_d(\widehat\beta_S\mid\mathcal F_M)
\right]
\]
when the relevant conditional mean is centred at \(\beta_0\). More generally, write the law of total variance for \(\widehat\beta_S\) itself and account explicitly for any conditional bias relative to \(\beta_0\). For a nonlinear MLE, \(\mathbb E_d(\widehat\beta_S\mid\mathcal F_M)\) need not equal \(\beta_F\) exactly; this is another finite-sample term that must not be suppressed.

The paper should not claim that the simple two-phase SRSWOR identity alone proves a logistic-MLE variance result. It proves a sampling-design fact. A logistic result requires the estimating-equation expansion and a justified remainder.

## 5. Nested two-phase SRSWOR: exact combinatorial result

Let a fixed population contain \(N\) units. Draw \(S_1\) of size \(M\) by SRSWOR, then draw \(S_2\) of size \(n\le M\) by SRSWOR from \(S_1\). For any fixed \(n\)-subset \(A\) of the original population,
\[
\Pr(S_2=A)
=\frac{\binom{N-n}{M-n}}{\binom NM}
  \frac1{\binom Mn}
=\frac1{\binom Nn}.
\]
Hence \(S_2\) is marginally SRSWOR from the original fixed population.

For a finite-population mean, conditional on \(S_1\) the variance uses \(1-n/M\), while marginal over both sampling phases it uses \(1-n/N\). This is an exact result for the sample mean. For nonlinear estimators, including logistic MLEs, one must still identify the relevant finite-population target and derive the estimator's variance using linearization or another valid method.

## 6. What the simulation should empirically separate

The current paper's design should report separate quantities, not one generic “variance”:

1. **T1 conditional design variance:** within each realized frame, variation across repeated SRSWOR validation samples, relative to that frame's \(\beta_F\).
2. **T1 first-order predicted variance:** the finite-frame score-sandwich expression, including \(1-n/M\).
3. **T1 approximation error:** empirical conditional variance divided by first-order predicted variance, with frame-level dispersion and Monte Carlo uncertainty.
4. **T2 unconditional variance:** variation across independently regenerated frames and selected samples, relative to the distribution-defined target \(\beta_0\).
5. **T2 predicted variance:** the appropriate unconditional sandwich variance, not a conditional design variance with an FPC.
6. **Finite-frame target variability:** distribution of \(\beta_F\) across regenerated frames, kept separate from conditional within-frame estimator variability.
7. **Estimator failure:** attempted fits, successful fits, failure causes, and the estimand/summary used when some fits fail.

If T2 is only stored as one aggregate row per setting, its replicate-level variance ratio, Monte Carlo standard error, and coverage uncertainty cannot be reconstructed. Recover the raw replicate-level output.

## 7. Proof obligations before manuscript insertion

The missing proof must be checked against the exact implementation and must establish, or explicitly assume:

- existence and uniqueness of the finite-frame MLE and the validation-sample MLE on the events where they are used;
- no complete or quasi-complete separation on successful-fit events;
- a uniform positive lower bound for the minimum eigenvalue of the finite-frame Hessian in a neighbourhood of \(\beta_F\);
- concentration of the SRSWOR validation Hessian about the finite-frame Hessian, using a finite-population sampling inequality rather than silently applying an IID Hoeffding inequality;
- a bound on the score at \(\beta_F\) under the SRSWOR design;
- control of the Taylor remainder and the probability of leaving the neighbourhood;
- an explicit treatment of failed fits, including whether the theorem is conditional on existence/success;
- the precise asymptotic regime (e.g. \(M,n\to\infty\), sampling fraction bounded away from zero or tending to zero, fixed parameter dimension, bounded covariates).

Do not state a rate or a theorem conclusion until the missing proof and all its assumptions have been checked. In particular, the independent-observation Hoeffding inequality in the earlier addendum is not automatically valid for the fixed-frame SRSWOR validation sample.

## 8. Prior-art positioning

Berger (2025), *Unconditional Variance Estimation Under Complex Surveys*, explicitly treats logistic regression as an estimating-equation example and distinguishes the unconditional distribution-defined target from the finite-population target. The paper's general no-FPC result for unconditional inference is therefore prior art. The project's defensible question, if supported by its data and proof, is the finite-sample accuracy and failure behaviour of the particular fixed-frame logistic-MLE linearization and the empirical comparison of conditional and regenerated-frame targets—not the general existence of the distinction.

## 9. Current evidence limitation

This derivation has been written from the definitions and archived checkpoint. The actual `fpc_paper/paper.tex`, proof source, simulation generator, run logs, T2 replicate-level output, and independent 64-setting implementation were not found in the inspected FPC branch. This note must be reconciled with those materials before being copied into the manuscript.

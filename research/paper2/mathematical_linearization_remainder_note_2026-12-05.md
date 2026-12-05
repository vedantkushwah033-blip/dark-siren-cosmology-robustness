# Paper 2 mathematical note — exact linearized covariance and nonlinear-MLE remainder

**Date:** 2026-12-05  
**Scope:** Conditional design inference for a realized finite frame under SRSWOR.  
**Status:** Proof outline with explicit conditions still to be completed; not a theorem claim.

## 1. Finite-frame setup

Fix a realized frame
F_M = {(x_i,R_i): i=1,...,M}, with p_i(beta)=expit(x_i' beta).
Let beta_F be the finite-frame unpenalized logistic MLE, assumed finite and unique, so

    sum_i x_i {R_i-p_i(beta_F)} = 0.

Define

    u_i = x_i {R_i-p_i(beta_F)},    mean_F(u_i)=0,
    S_u,M = (M-1)^(-1) sum_i u_i u_i',
    A_M = M^(-1) sum_i p_i(beta_F){1-p_i(beta_F)} x_i x_i'.

Assume A_M is positive definite.

Let S be an SRSWOR sample of fixed size n, and write ubar_S=n^(-1) sum_{i in S} u_i.

## 2. Exact result for the one-step estimator

Define

    beta_tilde_S = beta_F + A_M^(-1) ubar_S.

For any fixed finite population of vectors, the SRSWOR sample-mean covariance is

    Var_d(ubar_S | F_M) = (1-n/M) S_u,M / n.

Because A_M and beta_F are fixed conditional on F_M, linear covariance transformation gives

    Var_d(beta_tilde_S | F_M)
      = (1-n/M)/n A_M^(-1) S_u,M A_M^(-1).

This is an exact finite-population covariance identity for beta_tilde_S. No Taylor approximation is involved in this statement.

## 3. Nonlinear sample-MLE relation

Let

    U_S(beta) = n^(-1) sum_{i in S} x_i {R_i-p_i(beta)}
    H_S(beta) = n^(-1) sum_{i in S} p_i(beta){1-p_i(beta)} x_i x_i'.

If a finite sample MLE beta_hat_S exists and the sample Hessian is nonsingular along the segment joining beta_F and beta_hat_S, the integral form of Taylor's theorem yields

    0 = U_S(beta_hat_S)
      = ubar_S - Hbar_S (beta_hat_S-beta_F),

where Hbar_S is the integrated sample Hessian along the segment. Then

    beta_hat_S-beta_F = Hbar_S^(-1) ubar_S.

Consequently,

    beta_hat_S-beta_F = A_M^(-1) ubar_S + r_S,
    r_S = (Hbar_S^(-1)-A_M^(-1)) ubar_S.

The nonlinear-MLE covariance agrees with the exact one-step covariance only if the remainder is negligible in the appropriate second-moment sense. It is not automatically equal at finite n.

## 4. A deterministic inverse-perturbation bound

Suppose lambda_min(A_M) >= lambda_0 > 0 and

    ||Hbar_S-A_M||_op <= lambda_0/2.

Then ||Hbar_S^(-1)||_op <= 2/lambda_0, and the inverse identity gives

    ||Hbar_S^(-1)-A_M^(-1)||_op
      <= 2/lambda_0^2 ||Hbar_S-A_M||_op.

Therefore, on this event,

    ||r_S|| <= 2/lambda_0^2
               ||Hbar_S-A_M||_op ||ubar_S||.

A possible decomposition is

    ||Hbar_S-A_M||_op
      <= ||H_S(beta_F)-A_M||_op
         + L ||beta_hat_S-beta_F||,

where L is a uniform operator-norm Lipschitz constant for H_S(beta) over the segment in question. If the same event implies

    ||beta_hat_S-beta_F|| <= (2/lambda_0)||ubar_S||,

then

    ||r_S|| <= 2/lambda_0^2
      [ ||H_S(beta_F)-A_M||_op
        + (2L/lambda_0)||ubar_S|| ] ||ubar_S||.

The exact assumptions needed to establish the displayed localization inequality must be proved rather than presumed.

## 5. Concentration under SRSWOR

For a realized finite frame, each coordinate of score u_i and each entry of

    G_i(beta_F) = p_i(beta_F){1-p_i(beta_F)} x_i x_i'

is a fixed finite-population variable. If covariates are bounded over that frame, scalar Hoeffding–Serfling or Bernstein–Serfling inequalities can be applied entrywise to sample means of score and Hessian entries. A union bound over coordinates, followed by

    ||B||_op <= d ||B||_max

for a symmetric d x d matrix, supplies one route to an operator-norm event. Bardenet and Maillard (2015) give finite-population Hoeffding–Serfling and Bernstein–Serfling bounds.

This route needs careful dimension, range, and finite-population constants. The existing independent-observation Hoeffding bound must not be reused as though the validation sample were IID. Also, a uniform-in-beta Hessian bound requires a covering/net or a Lipschitz-plus-localization argument; a pointwise bound at beta_F is not enough by itself.

## 6. Estimator-existence caveat is empirically material

The rare-event simulations on this branch record, for M=1500 and 10,000 SRSWOR draws per n:
- at realized prevalence 1.60%, n=100 yielded a non-finite-MLE/failure rate of 21.48%;
- at realized prevalence 6.20%, n=100 yielded a failure rate of 0.24%;
- both frames had zero recorded failures at n=600.

The empirical covariance of the nonlinear MLE is therefore calculated among successful fits only in designs with failures. That is a selected distribution and must not be described as the unconditional design covariance of the MLE. The one-step estimator is defined for all draws and provides a clean numerical check of the exact linearized covariance identity.

## 7. What is still required before claiming a theorem

1. Specify a triangular-array or finite-frame asymptotic regime, including how M,n, dimension, and covariate bounds scale.
2. State a separation/MLE-existence condition or bound the probability of the failure event.
3. Prove localization of beta_hat_S near beta_F under SRSWOR.
4. Prove uniform sample-Hessian concentration over the required local neighborhood.
5. Derive an explicit bound for E_d ||r_S||^2, or another norm strong enough to control covariance approximation.
6. State whether the final result is conditional on MLE existence, and account for that conditioning in simulations and applications.

No novel theorem is claimed in this note. It is a proof-development map.


## 8. Covariance perturbation once a second-moment remainder bound is available

Write the linear term as (L_S=A_M^{-1}\bar u_S) and the nonlinear estimator difference as
[
\hat\beta_S-\hat\beta_F=L_S+r_S.
]
On a probability space where both variables are defined for every design draw,
[
\operatorname{Cov}_d(L_S+r_S)-\operatorname{Cov}_d(L_S)
=\operatorname{Cov}_d(r_S)
+\operatorname{Cov}_d(L_S,r_S)
+\operatorname{Cov}_d(r_S,L_S).
]
Using the operator norm and Cauchy–Schwarz,
[
\left\|\operatorname{Cov}_d(L_S+r_S)-\operatorname{Cov}_d(L_S)\right\|_{op}
\le E_d\|r_S-E_dr_S\|^2
+2\sqrt{\operatorname{tr}\{\operatorname{Var}_d(L_S)\}
          E_d\|r_S-E_dr_S\|^2}.
]
A sufficient, slightly looser bound replaces the centered remainder second moment by (E_d\|r_S\|^2). Thus, a proved (L^2) remainder rate directly controls the covariance approximation in operator norm.

This argument requires both the nonlinear estimator and (r_S) to be defined over the design distribution. If some validation samples have no finite logistic MLE, an unconditional covariance of the ordinary sample MLE does not exist without an explicit extension/alternative estimator.

## 9. Why success-only covariance is not a direct test of the unconditional linearization

Let (E_S) be the event that the sample MLE exists and the numerical estimator is accepted as converged. If results are conditioned on (E_S), then the sampling distribution of the score mean is also conditioned on (E_S). In general,
[
\operatorname{Var}_d(\bar u_S\mid F_M,E_S)
\ne \frac{1-n/M}{n}S_{u,M}.
]
Therefore, dividing the empirical covariance of successful nonlinear MLE fits by the unconditional (V_{lin}) mixes two effects:
1. the nonlinear-MLE versus one-step remainder on the successful draws;
2. selection of the design distribution induced by conditioning on MLE existence/numerical success.

A cleaner diagnostic from the same raw ledger is to calculate both:
- all-draw one-step covariance against the unconditional exact SRSWOR covariance; and
- success-only nonlinear-MLE covariance against success-only one-step covariance on exactly the same validation draws.

The latter paired comparison isolates the nonlinear-versus-linearized discrepancy within the accepted-fit subset more directly. It still does not estimate unconditional MLE variance, and numerical convergence failures should be kept distinct from mathematical non-existence through separation.

## 10. Required next analysis from archived ledgers

For each frame and (n), derive from the saved raw rows:
- (\widehat{\operatorname{Cov}}(\tilde\beta_S\mid F_M)) across all draws;
- (\widehat{\operatorname{Cov}}(\tilde\beta_S\mid F_M,E_S)) on successful-fit draws;
- (\widehat{\operatorname{Cov}}(\hat\beta_S\mid F_M,E_S));
- the paired trace and matrix contrast between the two success-only covariance matrices;
- separate rates for all-zero samples, complete separation, and numerical convergence failures.

No new nonlinear estimator or imputation rule should be introduced for failed fits without a separately specified estimand and methodology.


## 11. A deterministic local-existence and remainder proposition (new proof candidate)

The earlier note gave an inverse-perturbation bound conditional on an integrated-Hessian event. The following argument makes that event verifiable from two sample-level quantities. It is a deterministic finite-sample statement for a fixed frame; it does not rely on IID sampling or on an asymptotic approximation.

Let (B=\max_{1\le i\le M}\|x_i\|_2<\infty), let (lambda_0=\lambda_{\min}(A_M)>0), and for a realized SRSWOR validation sample (S), define
\[
b_S=\|\bar u_S\|_2,\qquad
\Delta_S=\|H_S(\hat\beta_F)-A_M\|_{op}.
\]
For logistic regression, the sample Hessian satisfies the global Lipschitz bound
\[
\|H_S(\beta)-H_S(\beta')\|_{op}
\le L\|\beta-\beta'\|_2,
\qquad L=B^3/4.
\]
Indeed, (q(t)=\operatorname{expit}(t)\{1-\operatorname{expit}(t)\}) has 
\(|q'(t)|=|p(1-p)(1-2p)|\le1/4\), and each Hessian summand is (q(x_i^\top\beta)x_ix_i^\top\).

**Proposition (local existence and deterministic remainder control).** If (b_S=0), then (hat\beta_F) is already a root of the sample score and the sample and frame MLEs coincide (provided the finite-frame score definition above is used). If (b_S>0) and
\[
\boxed{
\Delta_S+\frac{5B^3}{4\lambda_0}b_S
\le\frac{\lambda_0}{2},
}
\tag{11.1}
\]
then the unpenalized sample logistic likelihood has a finite unique maximizer (hat\beta_S),
\[
\|\hat\beta_S-\hat\beta_F\|_2\le\frac{2b_S}{\lambda_0},
\]
and the linearization remainder satisfies
\[
\boxed{
\|r_S\|_2
\le \frac{2\Delta_S b_S}{\lambda_0^2}
+\frac{B^3b_S^2}{\lambda_0^3}.
}
\tag{11.2}
\]

**Proof.** Put (f_S(\beta)=-n^{-1}\ell_S(\beta)), so (\nabla f_S(\hat\beta_F)=-\bar u_S) and (\nabla^2f_S(\beta)=H_S(\beta)). Set (r=5b_S/\lambda_0). For any (\beta) in the closed radius-(r) ball around (\hat\beta_F), the Lipschitz property and (11.1) give
\[
\|H_S(\beta)-A_M\|_{op}
\le\Delta_S+Lr\le\lambda_0/2,
\]
so (H_S(\beta)\succeq(\lambda_0/2)I) throughout that ball. Taylor's integral formula therefore gives, for any (|h|_2=r),
\[
f_S(\hat\beta_F+h)-f_S(\hat\beta_F)
\ge -b_Sr+\frac{\lambda_0}{4}r^2
=\frac{5}{4}\frac{b_S^2}{\lambda_0}>0.
\]
The continuous convex function (f_S) attains its minimum on the closed ball, and the strict boundary inequality forces that minimum into the interior. It is a finite score root. Strict positive definiteness of the Hessian within the ball makes this minimizer unique there; convexity rules out a second global minimizer outside the ball (the segment between two minimizers would contradict strict convexity near the first). Hence it is the unique finite sample MLE.

Let (\bar H_S) be the integrated sample Hessian along the segment from (\hat\beta_F) to (\hat\beta_S). The score identity gives (\hat\beta_S-\hat\beta_F=\bar H_S^{-1}\bar u_S). Since the segment lies in the radius-(r) ball, (\bar H_S\succeq(\lambda_0/2)I), whence
\[
\|\hat\beta_S-\hat\beta_F\|_2\le2b_S/\lambda_0.
\]
A sharper bound on the integrated-Hessian perturbation follows by applying Lipschitz continuity only along the realized segment:
\[
\|\bar H_S-A_M\|_{op}
\le\Delta_S+L\|\hat\beta_S-\hat\beta_F\|_2
\le\Delta_S+\frac{B^3b_S}{2\lambda_0}.
\]
Finally, the inverse identity and the eigenvalue bounds imply
\[
\|\bar H_S^{-1}-A_M^{-1}\|_{op}
\le\frac{2}{\lambda_0^2}\|\bar H_S-A_M\|_{op}.
\]
Multiplying by (b_S) gives (11.2). \(\square\)

### 11.1 Scope and caveats

- The proposition is conditional on the finite frame and on the displayed, sample-checkable event (11.1). It supplies a sufficient condition, not a necessary characterization of MLE existence.
- A failure of (11.1) is inconclusive: the sample MLE may still exist and be well behaved.
- (B), (\lambda_0), (b_S), and (\Delta_S) are observable from the realized finite frame and validation sample (using the finite-frame target). The event can therefore be tabulated in simulation without inferring a new estimand.
- This is not yet a probabilistic guarantee. To turn it into one, derive SRSWOR tail bounds for (b_S) and (\Delta_S), then bound the probability that (11.1) fails across specified frame regimes.
- The bound is conservative because it uses a global covariate-norm Lipschitz constant. A tighter local or empirical Hessian-Lipschitz constant could improve the condition, but would require a separate proof.
- The exact one-step covariance identity remains separate from this nonlinear-MLE existence/remainder proposition.

### 11.2 Simulation protocol implied by the proposition

For every validation replicate, compute and preserve (b_S), (\Delta_S), the indicator of (11.1), the observed nonlinear-MLE status, and—when the MLE exists—the vector remainder (r_S). Report the certificate's sensitivity and specificity against the actual status, not only its success rate. A certified sample must be a subset of samples with a finite MLE if the proof is implemented correctly; any counterexample indicates a coding or proof error and blocks the claim.


## 12. Sharper sample-specific Hessian-Lipschitz certificate

The global (B^3/4) constant in Section 11 is valid but can be unnecessarily conservative. For a realized validation sample define
[
L_S=\frac{1}{4n}\sum_{i\in S}\|x_i\|_2^3.
]
The same derivative calculation gives the sample-specific global bound
[
\|H_S(\beta)-H_S(\beta')\|_{op}
\le L_S\|\beta-\beta'\|_2
\quad\text{for all }\beta,\beta'.
]
This uses the actual sampled covariate norms and is no larger than (B^3/4).

Let (b_S=\|\bar u_S\|_2), (Delta_S=\|H_S(\hat\beta_F)-A_M\|_{op}), and (lambda_0=\lambda_{\min}(A_M)>0). A less conservative sufficient condition is
[
\boxed{
\Delta_S+\frac{4.1L_Sb_S}{\lambda_0}
\le\frac{\lambda_0}{2}.
}
\tag{12.1}
]
The proof is the Section 11 argument with ball radius (r=4.1b_S/\lambda_0): on its boundary,
[
-b_Sr+\frac{\lambda_0}{4}r^2
=0.1025\,\frac{b_S^2}{\lambda_0}>0.
]
Hence a finite unique MLE exists inside the ball. The integrated Hessian then has minimum eigenvalue at least (lambda_0/2), giving (|\hat\beta_S-\hat\beta_F|le2b_S/\lambda_0). The remainder obeys
[
\boxed{
\|r_S\|_2
\le\frac{2\Delta_Sb_S}{\lambda_0^2}
+\frac{4L_Sb_S^2}{\lambda_0^3}.
}
\tag{12.2}
]
The certificate remains sufficient, not necessary. Its empirical sensitivity (fraction of actual finite-MLE samples certified) is a diagnostic; its false-positive count must be zero for the implementation and proof to be consistent.

This sample-specific version is preferable for the next simulation audit. Preserve (b_S), (Delta_S), (L_S), certificate status, actual MLE status, and observed remainder for every replicate.


## 13. Empirical certificate stress-test: valid but vacuous in the tested designs

The sample-specific sufficient condition (12.1) was evaluated on 48,000 SRSWOR draws across six realized frames and four validation sizes (100, 300, 600, 1000). It passed **zero** draws. The smallest observed normalized left-hand side divided by its allowed threshold was 1.5513; the median of the 24 group medians was 434.69. No certified draw means the remainder inequality was not empirically exercised on any sample, although the independent audit reconstructed all flags, raw counts, and checksum records successfully.

The normalized sample-curvature term dominated the normalized Hessian-deviation term. Across groups, the median of group medians was approximately 432.82 for the curvature contribution versus 0.649 for the Hessian-deviation contribution. The scalar (lambda_{min}(A_M)) treatment is therefore too conservative for these rare-event and covariate geometries.

**Research decision:** retain the deterministic derivation as a conditional sufficient proposition, but do not propose it as a practical existence diagnostic or a main empirical contribution. A more useful theorem would need an information-geometric/matrix argument that preserves score direction and curvature structure. This alternative must be derived before another simulation is used to evaluate it; do not choose a criterion by tuning against the observed outputs.

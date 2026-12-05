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

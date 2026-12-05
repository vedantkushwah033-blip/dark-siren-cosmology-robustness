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


## 14. Information-whitened sufficient existence and remainder certificate

The scalar certificate in Sections 11–13 collapsed the information geometry into (\lambda_{\min}(A_M)) and passed zero of 48,000 draws. A reparameterization gives a sufficient condition that preserves the score direction and standardizes frame information. This is algebraically equivalent to changing coordinates, not a new sampling theorem; its empirical usefulness must be evaluated independently.

Let (A_M\succ0), set
[
Z_i=A_M^{-1/2}x_i,\qquad
\theta=A_M^{1/2}(\beta-\hat\beta_F),
]
and define the transformed sample score and Hessian
[
g_S(\theta)=A_M^{-1/2}U_S(\hat\beta_F+A_M^{-1/2}\theta),
]
[
J_S(\theta)=A_M^{-1/2}H_S(\hat\beta_F+A_M^{-1/2}\theta)A_M^{-1/2}.
]
At the origin,
[
v_S=g_S(0)=\frac1n\sum_{i\in S}Z_i\{R_i-p_i(\hat\beta_F)\},
]
and the full-frame information is the identity:
[
\frac1M\sum_{i=1}^M p_i(\hat\beta_F)
\{1-p_i(\hat\beta_F)\}Z_iZ_i^\top=I.
]
Define
[
a_S=\|v_S\|_2,quad
D_S=\|J_S(0)-I\|_{op},quad
L_S=\frac1{4n}\sum_{i\in S}\|Z_i\|_2^3.
]
The same logistic derivative bound (|q'(t)|\le1/4) implies the global sample-Hessian Lipschitz inequality
[
\|J_S(\theta)-J_S(\theta')\|_{op}
\le L_S\|\theta-\theta'\|_2.
]

**Proposition (information-whitened sufficient condition).** If (a_S>0) and
[
\boxed{D_S+4.1L_Sa_S\le\frac12,}
\tag{14.1}
]
then the ordinary, unpenalized validation-sample logistic likelihood has a finite unique maximizer. In whitened coordinates it obeys
[
\|\hat\theta_S\|_2\le2a_S
]
and its first-order remainder, relative to the one-step term (v_S), satisfies
[
\boxed{
\|\hat\theta_S-v_S\|_2
\le2D_Sa_S+4L_Sa_S^2.
}
\tag{14.2}
]
If (a_S=0), the sample score at (hat\beta_F) is already zero; if (D_S\le1/2), then (J_S(0)\succeq I/2), giving a finite unique sample MLE at (hat\beta_F) and zero remainder.

**Proof sketch.** On the ball (|\theta|le r=4.1a_S), (14.1) and the Lipschitz bound give (J_S(\theta)\succeq I/2). For any boundary vector with norm (r), the negative log-likelihood difference from the origin is at least
[
-a_Sr+\frac14r^2
=0.1025a_S^2>0.
]
Thus a finite minimizer lies in the interior of the compact ball and solves the score equation. The positive-definite Hessian in the ball and convexity of logistic negative log-likelihood imply uniqueness. The integrated Hessian along the segment to the minimizer is at least (I/2), so the score identity gives (\|\hat\theta_S\|\le2a_S). Its deviation from (I) is at most (D_S+2L_Sa_S). Using the inverse perturbation identity and multiplying by (v_S) yields (14.2). (square)

### 14.1 Interpretation

- The condition is sufficient, not necessary. Failure to pass does not establish that the MLE does not exist.
- It is expressed in the information metric induced by the realized finite frame and therefore avoids the worst-case (\lambda_{\min}(A_M)^{-1}) rescaling of the earlier certificate.
- The exact one-step covariance result is unchanged. The proposition concerns only the finite-sample nonlinear MLE and its remainder.
- It is not a probability guarantee; its pass rate and remainder coverage need to be tested on frozen finite-frame designs.
- Any certified sample must have a finite MLE and satisfy the bound. A false certificate or remainder violation blocks the proposition's implementation.
- The empirical experiment must be interpreted as a test of a pre-derived sufficient condition, not as a threshold tuned to the simulation outputs.


## 15. Empirical assessment of the information-whitened certificate

The information-whitened condition in Section 14 was evaluated on 72,000 validation draws across six realized finite frames and six validation sizes (100, 300, 600, 1000, 1200, 1350). It passed **11 draws** (0.0153% of attempts; 0.0157% of successful MLE fits). All 11 certified draws were finite successful MLEs, and the independent audit found no certified failure and no remainder-bound violation. The largest observed information-norm remainder/bound ratio among these 11 draws was 0.1438.

The 11 passes occurred only in four frame/design cells: the 6.2% reference frame at n=1000 (2), n=1200 (3), n=1350 (3), and one 1.933% rare frame at n=1350 (3). No other rare-frame cells passed.

**Assessment:** this is non-vacuous compared with the scalar certificate (0/48,000), but its empirical sensitivity remains extremely low. The pass subset is too small to establish a strong empirical validation of the remainder bound, although no counterexample was observed. The condition must not be presented as a useful classifier or a practically validated diagnostic. It remains a conservative sufficient statement, and the proof should be improved before treating it as the paper's central theoretical contribution.

The experiment and audit are recorded in `research/paper2/execution_record_whitened_certificate_2026-12-05.md`; the raw ledgers and independent audit artifacts are in `research/paper2/experiments/finite_frame_whitened_certificate_2026-12-05/`.


## 15. Sample-Hessian-whitened sufficient existence and remainder condition

Section 14 standardized the local curvature using the full-frame information matrix (A_M). That condition still requires a sample Hessian deviation term (D_S), which accounted for part of its conservatism. A second coordinate choice uses the validation-sample Hessian at the frame target itself. This gives a new sufficient condition with no separate Hessian-deviation term. It is a deterministic reparameterization argument and must not be confused with a new exact covariance identity.

Let
[
H_{S,F}=H_S(\hat\beta_F)
=\frac1n\sum_{i\in S}p_i(\hat\beta_F)
\{1-p_i(\hat\beta_F)\}x_ix_i^\top.
]
Assume (H_{S,F}\succ0), and define
[
W_{S,i}=H_{S,F}^{-1/2}x_i,quad
v_S=H_{S,F}^{-1/2}\bar u_S,quad
a_S=\|v_S\|_2,quad
L_S=\frac1{4n}\sum_{i\in S}\|W_{S,i}\|_2^3.
]
In these sample-Hessian-whitened coordinates, the validation-sample Hessian at the frame target is exactly the identity. The logistic derivative bound (|q'(t)|\le1/4) implies
[
\|J_S(\theta)-J_S(\theta')\|_{op}
\le L_S\|\theta-\theta'\|_2.
]

**Proposition (sample-Hessian-whitened sufficient condition).** If (H_{S,F}\succ0), (a_S>0), and
[
\boxed{4.1L_Sa_S\le\frac12,}
\tag{15.1}
]
then the ordinary, unpenalized validation-sample logistic likelihood has a finite unique maximizer (hat\beta_S). In transformed coordinates,
[
\|H_{S,F}^{1/2}(\hat\beta_S-\hat\beta_F)\|_2\le2a_S,
]
and the Newton-step remainder obeys
[
\boxed{
\|H_{S,F}^{1/2}(\hat\beta_S-\hat\beta_F)-v_S\|_2
\le4L_Sa_S^2.
}
\tag{15.2}
]
If (a_S=0), the sample score at (hat\beta_F) is already zero, and (H_{S,F}\succ0) gives a finite unique sample MLE equal to (hat\beta_F).

**Proof.** Use (	heta=H_{S,F}^{1/2}(\beta-\hat\beta_F)). The transformed sample negative log-likelihood has score (-v_S) at zero, Hessian (I) at zero, and a globally (L_S)-Lipschitz Hessian. On the closed ball (|\theta|le4.1a_S), (15.1) makes the Hessian at least (I/2). On the boundary, the objective difference from the origin is bounded below by
[
-a_S(4.1a_S)+\frac14(4.1a_S)^2
=0.1025a_S^2>0.
]
A finite minimizer therefore lies in the interior and is a score root. Strict convexity on the ball and convexity of logistic negative log-likelihood give a unique global minimizer. The integrated Hessian along the segment to the minimizer has eigenvalues at least (1/2), so the score identity gives transformed displacement norm at most (2a_S). Along that segment the integrated Hessian differs from the identity by at most (2L_Sa_S). The inverse perturbation identity then bounds its inverse's difference from identity by (4L_Sa_S); multiplication by (a_S) gives (15.2). (square)

### 15.1 Important interpretation

- This certificate uses a sample-dependent metric (H_{S,F}); it is a deterministic sufficient condition for each realized validation sample, not a design-unconditional variance formula.
- It is only evaluated when (H_{S,F}) is positive definite. A singular sample information matrix is separately recorded as uncertifiable; no regularization is substituted.
- The condition is sufficient but not necessary. Failure to pass it does not imply the sample MLE fails to exist.
- The remainder is measured relative to the validation-sample Newton step (H_{S,F}^{-1}\bar u_S), not relative to the full-frame one-step estimator (A_M^{-1}\bar u_S). These must not be conflated.
- The condition may still be conservative because (L_S) is a global Lipschitz bound. The simulation should report pass rate, actual MLE status, false certification count, and observed remainder/bound ratios.
- It must be derived and frozen before running the corresponding experiment; do not tune the 4.1 constant after inspecting outcomes.


## 16. Empirical assessment of the sample-Hessian-whitened condition

The Section 15 sufficient condition was tested on 72,000 SRSWOR validation draws across six realized frames and six validation sizes. It passed **12 draws** (0.0167% of attempts; 0.0171% of successful sample-MLE fits). The independent audit found:
- zero certified mathematical non-existence cases;
- zero certified numerical failures;
- zero observed remainder-bound violations;
- maximum certified observed-remainder/bound ratio 0.005251.

The 12 passes occurred in five frame/design cells: one draw in the first rare frame at n=100; three in the fourth rare frame at n=1350; and two, three, and three in the 6.2% reference frame at n=1000, 1200, and 1350 respectively.

This sample-Hessian coordinate choice is non-vacuous but still extremely conservative. Its empirical sensitivity is only about 0.017% among successful fits; the very small certified set is insufficient to claim broad empirical validation of the bound. The condition should be retained as a proof-derived sufficient condition, not represented as a practically useful MLE-existence diagnostic. The detailed results are recorded in `research/paper2/execution_record_sample_hessian_certificate_2026-12-05.md`.


## 17. Independent second-frame evaluation of the sample-Hessian certificate

A second, independently generated six-frame set was evaluated with the same frozen condition and constant. It produced 21 passes among 72,000 attempts (0.0292% of draws; 0.0301% of successful fits), versus 12/72,000 in the first frame set. Across both independent sets, the condition certified 33/144,000 attempts (0.0229% overall; 0.0235% of the 140,115 successful fits).

Across the combined 144,000 attempted fits:
- no certificate pass coincided with all-zero/all-one outcomes or complete separation;
- no certificate pass coincided with a numerical line-search failure;
- no observed certified remainder exceeded its bound;
- the largest observed remainder/bound ratio across both sets was 0.006015.

The second data set records sample membership fingerprints and Hessian/score components so that the auditor reconstructs the sample-Hessian eigenvalues, inverse-square-root score, certificate decision, and actual information-norm remainder, rather than relying only on stored scalar flags.

The result is reproducible but still low sensitivity: 33 passes in 144,000 draws is far too sparse to present this condition as a practical classifier or to claim general empirical verification of the proposition. The frame-to-frame variability in pass rates also means one six-frame set alone should not drive theoretical choices. Both experiment records are stored in the Paper 2 branch:
- `research/paper2/execution_record_sample_hessian_certificate_2026-12-05.md`;
- `research/paper2/execution_record_sample_hessian_certificate_second_seedset_2026-12-05.md`.


## 18. Exact sharp global derivative constant for the logistic Hessian

The earlier sample-Hessian certificate used (|q'(t)|\le1/4), where (q(t)=\operatorname{expit}(t)\{1-\operatorname{expit}(t)\}). This is valid but not sharp. We can derive the exact global maximum without any distributional or simulation assumptions.

Write (p=\operatorname{expit}(t)\in(0,1)). Then
[
q'(t)=p(1-p)(1-2p).
]
By symmetry it suffices to maximize (g(p)=p(1-p)(1-2p)) on (0\le p\le1/2). Differentiation gives
[
g'(p)=1-6p+6p^2,
]
whose root in this interval is (p_*=(3-\sqrt3)/6). At this point,
[
p_*(1-p_*)=\frac16,qquad 1-2p_* = \frac{\sqrt3}{3}.
]
Therefore
[
oxed{
\sup_{t\in\mathbb R}|q'(t)|=\frac{\sqrt3}{18}
\approx0.0962250449.
}
	ag{18.1}
]
This is the exact global Lipschitz constant for (q), substantially below (1/4). The improvement is analytic, not selected or tuned from simulation output.

### 18.1 Sharpened sample-Hessian certificate

Retain the sample-Hessian-whitened coordinates of Section 15:
[
W_i=H_{S,F}^{-1/2}x_i,quad
v_S=H_{S,F}^{-1/2}\bar u_S,quad
a_S=\|v_S\|_2.
]
Replace the old Lipschitz bound by
[
L_S^\sharp=\frac{\sqrt3}{18n}
\sum_{i\in S}\|W_i\|_2^3.
	ag{18.2}
]
The Hessian then satisfies
[
\|J_S(\theta)-J_S(\theta')\|_{op}
\le L_S^\sharp\|\theta-\theta'\|_2.
]
The sufficient condition and remainder result in Section 15 therefore remain valid with (L_S) replaced everywhere by (L_S^\sharp):
[
\boxed{4.1L_S^\sharp a_S\le\frac12}
\quad\Longrightarrow\quad
\text{finite unique sample MLE},
]
and
[
\boxed{
\|\hat\theta_S-v_S\|_2
\le4L_S^\sharp a_S^2.
}
	ag{18.3}
]
The proof is identical to Section 15 because (18.1) directly gives the sharper Hessian-Lipschitz inequality. No other step or numerical constant in the proposition changes.

Relative to the previous stored code definition (L_S^{old}=(4n)^{-1}\sum\|W_i\|^3),
[
L_S^\sharp=\frac{2\sqrt3}{9}L_S^{old}
\approx0.3849001795L_S^{old}.
]
Thus the certificate's left-hand side and remainder bound shrink by this exact factor, while the underlying score, sample Hessian, MLE, and observed remainder are unchanged.

### 18.2 Validation protocol and anti-tuning safeguard

The constant (\sqrt3/18) is fixed by analytic maximization and is not a free tuning parameter. The archived raw ledgers already retain (a_S), (L_S^{old}), the observed nonlinear remainder, fit status, and sample-Hessian information. This allows a transparent deterministic reclassification of prior draws:
1. calculate (L_S^\sharp=(2\sqrt3/9)L_S^{old});
2. recompute the certificate decision using the unchanged threshold (1/2);
3. recompute the corresponding sharp remainder bound;
4. verify every newly certified draw has a finite successful MLE and observed remainder below the bound.

This reclassification is a mathematical tightening of a previously derived global inequality, not an empirical choice of threshold. It should be reported as a secondary post-hoc analysis of archived draws. A fresh, separately seeded experiment using the frozen sharp constant is required for independent validation.


## 19. Post-hoc sharp-constant reclassification of the 360k archived draws

The exact derivative supremum from Section 18 was applied to the already committed 360,000-row second-frame-set precision ledger. The sharp Lipschitz constant is (2\sqrt3/9\approx0.38490018) times the earlier loose bound. The number of certified draws increased from 133 to **863/360,000** (0.2397% of attempts; 0.2471% of successful MLE fits).

By validation size the new certificate passed 5, 11, 39, 132, 219, and 457 draws respectively at (n=100,300,600,1000,1200,1350). There were zero certified mathematical non-existence cases, zero certified numerical failures, and zero observed remainder-bound violations; the maximum certified remainder/bound ratio was 0.01634.

This materially improves the earlier condition's pass rate but does not make it a high-sensitivity classifier: fewer than 0.25% of successful MLE fits were certified overall. This is a deterministic post-hoc reclassification, not a new independent sample. The raw files, exact rescaling, Wilson Monte Carlo intervals, and checks are recorded in `research/paper2/execution_record_sharp_logistic_derivative_reclassification_2026-12-05.md`. A separately seeded fourth-frame-set experiment is registered using the frozen sharp constant for independent validation.


## 20. Sample-specific interval-sharp Hessian Lipschitz certificate

The exact global constant (\sqrt3/18) in Section 18 is still a worst-case bound over all logits. A further rigorous tightening is available by taking the exact maximum of (|q'|) only over the logits reachable inside the proposed localization ball.

Work in the sample-Hessian-whitened coordinates of Section 15. For each sampled unit let
[
\eta_i=x_i^\top\hat\beta_F,qquad
W_i=H_{S,F}^{-1/2}x_i.
]
For a candidate radius (r>0), the linear predictor of unit (i) can move by at most (r\|W_i\|_2) anywhere in the closed ball (|\theta|_2\le r). Define the exact interval supremum
[
c_i(r)=
\sup_{|t-\eta_i|\le r\|W_i\|_2}
\left|q'(t)\right|,
\qquad q(t)=\operatorname{expit}(t)\{1-\operatorname{expit}(t)\},
]
and
[
L_S(r)=\frac1n\sum_{i\in S}c_i(r)\|W_i\|_2^3.
	ag{20.1}
]
The scalar (c_i(r)) is computable exactly up to floating-point evaluation: the only interior critical points of (|q'(t)|) are
[
t=\pm t_*,\qquad
t_*=\log\left(\frac{3+\sqrt3}{3-\sqrt3}\right),
]
where the global maximum is (\sqrt3/18). Thus (c_i(r)) is the maximum of the absolute derivative at the two interval endpoints and (\sqrt3/18) whenever the interval contains either critical point.

**Proposition (interval-sharp sufficient condition).** Suppose (H_{S,F}\succ0), (a_S=\|v_S\|_2>0), and set (r=4.1a_S). If
[
\boxed{rL_S(r)\le\frac12,}
	ag{20.2}
]
then the ordinary unpenalized sample logistic likelihood has a finite unique maximizer, its whitened displacement satisfies (\|\hat\theta_S\|_2\le2a_S), and the sample-information-norm Newton remainder obeys
[
\boxed{
\|\hat\theta_S-v_S\|_2\le4L_S(r)a_S^2.
}
	ag{20.3}
]
For (a_S=0), the finite sample score is already zero at (\hat\beta_F); if (H_{S,F}\succ0), the unique MLE is (\hat\beta_F) and the remainder is zero.

**Proof.** By construction of (c_i(r)), for all (\|\theta\|,\|\theta'\|\le r), the mean-value representation of each logistic Hessian term gives
[
\|J_S(\theta)-J_S(\theta')\|_{op}
\le L_S(r)\|\theta-\theta'\|_2.
]
Since (J_S(0)=I), condition (20.2) implies (J_S(\theta)\succeq I/2) on the radius-(r) ball. On its boundary, the negative log likelihood increment is bounded below by
[
-a_Sr+\frac14r^2
=0.1025a_S^2>0.
]
Therefore the convex logistic negative log likelihood attains a finite minimum in the interior; strict convexity on the ball and global convexity imply uniqueness. Along the segment to the minimizer, the integrated Hessian has minimum eigenvalue at least (1/2), giving displacement at most (2a_S). Its difference from the identity has operator norm at most (2L_S(r)a_S); the inverse perturbation identity then yields (20.3). (square)

### 20.1 Relation to previous certificates

Because (c_i(r)\le\sqrt3/18\le1/4), the interval-sharp (L_S(r)) is no larger than either previous global Lipschitz bound. This is a pointwise analytic tightening, not a fitted or tuned constant. The price is that the bound is sample- and radius-dependent, and its computation requires retaining the sample's (\eta_i) and (\|W_i\|) values.

The condition must be evaluated with the radius fixed at (r=4.1a_S); one must not optimize the radius or a multiplicative threshold after inspecting simulation success/failure. A fresh pre-specified simulation should store the interval endpoints, (c_i(r)) values (or auditable sufficient summaries), (L_S(r)), certificate decision, observed fit status, and nonlinear remainder.


## 21. First independent interval-sharp simulation assessment

The Section 20 condition was evaluated on six newly generated finite frames (five rare-event frames and one reference), with (M=1500), (n\in\{100,300,600,1000,1200,1350\}), and 2,000 SRSWOR draws per frame/design cell. The experiment produced 72,000 raw attempts and its standard independent audit passed all 36 groups.

The condition passed **3,569/72,000** draws (4.9569% of attempts; 5.1470% of successful MLE fits). Its pass counts by validation size were 9, 75, 146, 466, 974, and 1,899 at (n=100,300,600,1000,1200,1350), respectively.

Among the 3,569 certified draws:
- no all-zero/all-one or complete-separation sample was certified;
- no numerical line-search failure was certified;
- no observed information-norm remainder exceeded its interval-sharp bound;
- the maximum observed remainder/bound ratio was 0.06886.

This is substantially more informative than the prior global sample-Hessian bound, while retaining the deterministic sufficient-condition structure. However, it is still a first six-frame simulation in one low-dimensional logistic design. The condition is not necessary, and the pass rates cannot be interpreted as universal probabilities. The experiment record is `research/paper2/execution_record_interval_sharp_certificate_2026-12-05.md`.

A deeper audit is separately running to regenerate every frame and SRSWOR sample from the manifest seeds, verify every membership SHA-256, recompute each interval supremum and local Lipschitz constant, and refit all validation-sample MLEs. The stronger audit has not yet been counted as complete.


## 22. Fresh fourth-frame-set validation of the exact global derivative constant

A separately seeded experiment applied the Section 18 exact constant (\sqrt3/18) directly in the sample-Hessian certificate, with no post-hoc reclassification. Six new frames (five rare and one reference), 36 design groups, and 360,000 SRSWOR draws were simulated. The independent audit passed.

The exact sharp certificate passed **1,130/360,000** attempts (0.3139% of draws; 0.3248% of successful sample MLEs). By (n=100,300,600,1000,1200,1350), it certified 4, 23, 38, 125, 276, and 664 draws respectively. The reference frame accounted for 1,010 passes; the five rare frames accounted for 120.

Across the 1,130 certified draws:
- zero mathematical non-existence or numerical line-search failures were certified;
- zero remainder-bound violations occurred;
- the maximum observed remainder/bound ratio was 0.01832.

This is independent validation of the exact-global-constant implementation on new realized frames, not a proof of certificate necessity or a general existence probability. The condition still has low sensitivity among successful MLE fits and is not a practical fit-existence classifier. Results are in `research/paper2/execution_record_sharp_global_certificate_fourth_seedset_2026-12-05.md`.


## 23. Full RNG replay and independent MLE-refit verification of the interval-sharp experiment

The Section 20 simulation audit has now been extended from arithmetic reconstruction to full design regeneration. The independent replay [GitHub Actions 47491244829](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47491244829) regenerated each of the six parent frames from its manifest seed and generator coefficients, replayed all 72,000 SRSWOR sample draws, verified every selected-unit membership SHA-256, reconstructed the sample Hessian and whitened score, recomputed every interval-specific derivative supremum and Lipschitz constant, and independently refit the unpenalized logistic MLE for every validation sample.

The replay matched all **72,000/72,000 raw attempts** across 36 design groups. It reproduced:
- 69,342 successful MLE fits and 2,658 failures;
- 3,569 interval-sharp certificate passes;
- zero certified all-zero/all-one, separation, or numerical-failure samples;
- zero violations of the interval-sharp remainder bound;
- maximum certified remainder/bound ratio 0.06886.

The run's saved JSON is `research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_fifth_seedset_interval_sharp_2000/full_rng_replay_and_refit_audit.json`. This provides a stronger reproducibility check than re-reading stored per-sample summaries: the random finite frames, sample memberships, interval bounds, and MLE estimates were independently regenerated and matched.


## 24. A finite-frame SRSWOR probability bound for the interval-sharp certificate

Sections 20–23 give a deterministic sample-wise sufficient condition. This section derives a non-asymptotic lower bound on the probability that the condition certifies, conditional on a fixed realized finite frame. The bound is deliberately stated in terms of the realized frame's information-whitened maximum covariate norm; in rare-event frames this quantity can be large and the lower bound can be weak.

### 24.1 Setup

Fix a finite frame (F_M), dimension (d), and finite unique frame logistic MLE (hat\beta_F). Assume (A_M\succ0), and define the full-frame information-whitened covariates
[
z_i=A_M^{-1/2}x_i,qquad
K_F=\max_{1\le i\le M}\|z_i\|_2<\infty.
]
Write (q_i=p_i(\hat\beta_F)\{1-p_i(\hat\beta_F)\}), and define finite-frame vectors/matrices
[
s_i=z_i\{R_i-p_i(\hat\beta_F)\},qquad
G_i=q_i z_i z_i^\top.
]
By the finite-frame score equation and information definition,
[
\frac1M\sum_{i=1}^M s_i=0,
\qquad
\frac1M\sum_{i=1}^M G_i=I_d.
]
For a size-(n) SRSWOR validation sample (S), set
[
\bar s_S=\frac1n\sum_{i\in S}s_i,
\qquad
G_S=\frac1n\sum_{i\in S}G_i,
\qquad
\Delta_S=\|G_S-I_d\|_{op}.
]
If (Delta_S\le\delta<1), then (G_S\succ0) and
[
\lambda_{\min}(G_S)\ge1-\delta.
]
Since (H_{S,F}=A_M^{1/2}G_SA_M^{1/2}), the sample-Hessian-whitened quantities of Section 20 obey
[
\|v_S\|_2^2=\bar s_S^\top G_S^{-1}\bar s_S
\le\frac{\|\bar s_S\|_2^2}{1-\delta},
]
and, for each sampled unit,
[
\|W_i\|_2^2=z_i^\top G_S^{-1}z_i
\le\frac{K_F^2}{1-\delta}.
]

### 24.2 Explicit sufficient event

Let (c_* = \sqrt3/18) be the exact global supremum of (|q'(\eta)|). The interval-local coefficient always satisfies (c_i(r)\le c_*). Hence
[
L_S(r)\le c_*\frac1n\sum_{i\in S}\|W_i\|_2^3
\le\frac{c_*K_F^3}{(1-\delta)^{3/2}}.
]
Set
[
t_\delta=\frac{(1-\delta)^2}{8.2c_*K_F^3}.
	ag{24.1}
]
On the joint event
[
\boxed{
\Delta_S\le\delta
\quad\text{and}\quad
\|\bar s_S\|_2\le t_\delta,
}
\tag{24.2}
]
we have
[
4.1\|v_S\|_2 L_S(r)
\le
\frac{4.1c_*K_F^3t_\delta}{(1-\delta)^2}
=\frac12.
]
Thus (24.2) guarantees that the interval-sharp certificate in Section 20 passes. By that proposition, the ordinary unpenalized sample logistic MLE exists uniquely and its sample-information-norm remainder is bounded by the interval-sharp expression.

### 24.3 SRSWOR concentration bound

Let
[
\rho_{M,n}=1-\frac{n-1}{M},\qquad 1\le n<M.
]
The Hoeffding–Serfling bound for a scalar finite population (X_1,\dots,X_M) with range length (B) gives
[
\Pr_d\left(
\left|\bar X_S-\bar X_M\right|\ge u\mid F_M
\right)
\le 2\exp\left(-\frac{2nu^2}{B^2\rho_{M,n}}\right).
\tag{24.3}
]
This follows from the moment-generating-function form of Serfling's inequality; see Bardenet and Maillard (2015), Proposition 2.2 and the discussion immediately following it.

For each score coordinate (s_{ij}), (|s_{ij}|\le K_F), so its finite-frame range length is at most (2K_F). A coordinate union bound therefore yields
[
\Pr_d\left(\|\bar s_S\|_2>t_\delta\mid F_M\right)
\le
2d\exp\left(
-\frac{n t_\delta^2}{2dK_F^2\rho_{M,n}}
\right).
\tag{24.4}
]
For each Hessian entry (G_{i,jk}=q_i z_{ij}z_{ik}), its absolute value is at most (K_F^2/4), so its finite-frame range length is at most (K_F^2/2). Since
(|B|_{op}\le d\max_{jk}|B_{jk}|) for a symmetric (d\times d) matrix, an entrywise union bound gives
[
\Pr_d(\Delta_S>\delta\mid F_M)
\le
2d^2\exp\left(
-\frac{8n\delta^2}{d^2K_F^4\rho_{M,n}}
\right).
\tag{24.5}
]

Combining (24.2), (24.4), and (24.5) by a union bound gives the following result.

### 24.4 Proposition: conditional lower bound on certificate pass probability

For a fixed frame satisfying the setup in Section 24.1, any (0<\delta<1), and any (1\le n<M), the interval-sharp certificate pass probability under SRSWOR satisfies
[
\boxed{
\begin{aligned}
\Pr_d(\text{interval-sharp certificate passes}\mid F_M)
\ge 1
&-2d^2\exp\left(
-\frac{8n\delta^2}{d^2K_F^4\rho_{M,n}}
\right)\\
&-2d\exp\left(
-\frac{n(1-\delta)^4}
{2dK_F^2(8.2c_*K_F^3)^2\rho_{M,n}}
\right).
\end{aligned}
}
\tag{24.6}
]
The right-hand side may be negative, in which case the bound is replaced by the trivial lower bound zero. When (n=M), the validation sample is the full frame, (ar s_S=0), (G_S=I_d), and the interval-sharp certificate passes deterministically.

**Proof.** The two failure events in (24.2) are bounded by (24.4) and (24.5), respectively. On their complement, Section 24.2 proves the deterministic certificate condition. The union bound proves (24.6). (square)

### 24.5 Scope and limitations

1. The result is conditional on the realized frame. It is a design probability statement for the fixed-size SRSWOR validation draw, not an unconditional regenerated-frame statement.
2. It uses a bounded information-whitened covariate assumption, quantified by (K_F). For a fixed finite frame this maximum is finite whenever (A_M\succ0), but it may be very large in sparse/rare-event frames.
3. The bound is explicit and valid but can be numerically vacuous when (K_F) is large. It should be reported as a conservative guarantee, not confused with the observed Monte Carlo pass fraction.
4. The interval-specific certificate can be materially sharper than the global (c_*K_F^3) bound. The latter is used only to produce a closed-form lower probability bound.
5. The concentration step uses a scalar SRSWOR Hoeffding–Serfling inequality and entrywise union bounds. No IID validation approximation is used.
6. No novelty claim is made for Hoeffding–Serfling concentration. The possible Paper 2 contribution is the way a fixed-frame logistic-score/Hessian concentration event is linked to the interval-sharp nonlinear-MLE existence/remainder certificate.

**Reference.** Rémi Bardenet and Odalric-Ambrym Maillard (2015), “Concentration inequalities for sampling without replacement,” *Bernoulli* 21(3), 1361–1385, DOI 10.3150/14-BEJ605. In particular, Proposition 2.2 gives the Hoeffding–Serfling moment-generating-function inequality used above.


## 25. Empirical evaluation of the Hoeffding–Serfling lower bound

The coordinatewise Hoeffding–Serfling probability bound from Section 24 was evaluated on the six interval-sharp frames, using a predeclared 999-point grid (delta=0.001,0.002,ldots,0.999) for every frame/validation-size cell. The analysis regenerated the finite frames from their manifest seeds and stored the complete (35{,}964)-row ((	ext{frame},n,delta)) grid, the 36 best-by-cell rows, and the six frame envelopes.

The result was numerically vacuous:
- all 36 clipped lower probability bounds were zero;
- the maximum (unclipped) best lower bound across cells was (-9.4579);
- the information-whitened maximum covariate norm (K_F) ranged from 18.8031 to 41.0951;
- at the extreme grid value (delta=0.999), the score-vector union tail bound was 4, while the Hessian-entry union tail bounds were approximately 6.45–8.0.

This does **not** mean the interval-sharp certificate has zero probability. The observed Monte Carlo pass rate on these frames was 4.9569%. It means the coordinatewise range-only concentration envelope in Section 24 is far too weak to certify a positive lower bound for the current finite frames. The theorem remains a valid but practically uninformative guarantee under this norm/range control.

The output files are:
- `serfling_certificate_bound_delta_grid.csv`;
- `serfling_certificate_bound_best_by_frame_n.csv`;
- `serfling_certificate_frame_envelopes.csv`;
- `serfling_certificate_probability_bound.json`.

The formula audit independently reconstructed all 35,964 grid entries and checksums. The next theoretical alternative is a variance-sensitive Bernstein–Serfling inequality, which can exploit the realized finite-frame variances of score and Hessian entries rather than only their ranges. Bardenet and Maillard (2015), Theorem 3.5, derive such a bound for sampling without replacement (DOI 10.3150/14-BEJ605). This theorem must be carefully adapted entrywise with a valid union allocation; it should not be treated as automatically yielding a useful result.


## 26. Variance-sensitive Bernstein–Serfling probability-bound assessment

The Section 24 coordinatewise Hoeffding–Serfling bound was replaced by the variance-sensitive Bernstein–Serfling bound in Bardenet and Maillard (2015), Theorem 3.5. The calculation used the finite-frame coordinate variances and ranges of the whitened score and Hessian entries, with a predeclared ten-point alpha grid and a Bonferroni allocation across two score coordinates and four Hessian entries.

The full independent analysis ran over six fixed frames and six validation sizes:
- 360 frame/design/alpha combinations;
- 2,160 coordinate radii;
- every finite frame regenerated from its seed and its score/Hessian populations independently recomputed;
- all formulae and output rows independently audited.

The result remained numerically vacuous: **zero of 36 frame/design cells** received a positive guaranteed lower probability, even at the most permissive alpha of 0.99. At that alpha, 13 cells had a Hessian Frobenius radius at least one; in the remaining cells the score-radius bound exceeded the sufficient score threshold by factors of roughly 417 to 138,426.

The observed interval-sharp pass rate was 4.9569% in these same frames. There is no contradiction: the theorem's zero lower bound means the coordinatewise Bernstein–Serfling envelope is too weak to guarantee a positive rate, not that actual certificate passage has zero probability.

**Research decision:** retain this as a second valid but numerically uninformative concentration route. The variance-sensitive scalar inequality does not improve the practical lower guarantee when applied entrywise with a union bound. Further work should preserve joint matrix/score structure through an established finite-population matrix or vector concentration result; do not claim a positive probability guarantee until such a derivation has been checked.

The complete execution record is `research/paper2/execution_record_bernstein_serfling_probability_bound_2026-12-05.md`, with the 360 grid rows, 2,160 coordinate radii, six frame envelopes, and 36 best-by-cell rows preserved in the experiment output directory.


## 27. Matrix-valued interval-sharp Hessian Lipschitz bound

Section 20 bounded the Hessian difference by summing the spectral norms of its individual rank-one contributions. This can be sharpened without changing the proof's localization radius or certificate threshold.

In sample-Hessian-whitened coordinates, the validation Hessian is
[
J_S(\theta)=\frac1n\sum_{i\in S}q(\eta_i+W_i^\top\theta)W_iW_i^\top,
qquad J_S(0)=I_d.
]
Fix (r=4.1\|v_S\|_2), and retain the exact interval derivative supremum (c_i(r)) from Section 20. For any (	heta,	heta') in the radius-(r) ball,
[
|q(\eta_i+W_i^\top\theta)-q(\eta_i+W_i^\top\theta')|
\le c_i(r)|W_i^\top(\theta-\theta')|
\le c_i(r)\|W_i\|_2\|\theta-\theta'\|_2.
]
Therefore
[
\begin{aligned}
\|J_S(\theta)-J_S(\theta')\|_{op}
&\le \frac1n\sum_{i\in S}
c_i(r)\|W_i\|_2
\|W_iW_i^\top\|_{op}
\|\theta-\theta'\|_2\\
&=L_S^{scalar}(r)\|\theta-\theta'\|_2,
\end{aligned}
]
where Section 20 used
(L_S^{scalar}(r)=n^{-1}\sum_i c_i(r)\|W_i\|^3).

But the rank-one matrices are positive semidefinite, so the sum can be formed before taking the operator norm. Define
[
\boxed{
L_S^{matrix}(r)=
\left\|
\frac1n\sum_{i\in S}
c_i(r)\|W_i\|_2 W_iW_i^\top
\right\|_{op}.
}
\tag{27.1}
]
Then
[
\boxed{
\|J_S(\theta)-J_S(\theta')\|_{op}
\le L_S^{matrix}(r)\|\theta-\theta'\|_2,
}
\tag{27.2}
]
and, by the triangle inequality,
[
0\le L_S^{matrix}(r)\le L_S^{scalar}(r).
]

**Proposition (matrix interval-sharp certificate).** Under the same assumptions as Section 20, if
[
\boxed{
rL_S^{matrix}(r)\le\frac12,
\qquad r=4.1\|v_S\|_2,
}
\tag{27.3}
]
then the unpenalized validation-sample logistic likelihood has a finite unique MLE, its information-whitened displacement satisfies
[
\|\hat\theta_S\|_2\le2\|v_S\|_2,
]
and its Newton-step remainder obeys
[
\boxed{
\|\hat\theta_S-v_S\|_2
\le4L_S^{matrix}(r)\|v_S\|_2^2.
}
\tag{27.4}
]

**Proof.** Equation (27.2) and (J_S(0)=I_d) imply that, throughout the radius-(r) ball,
[
\lambda_{min}\{J_S(\theta)\}
\ge1-L_S^{matrix}(r)r\ge\frac12.
]
The negative log likelihood increment on the boundary is at least
[
-\|v_S\|r+\frac14r^2=0.1025\|v_S\|^2>0.
]
The compact-ball minimizer is therefore interior and finite. Positive curvature in the ball and convexity of logistic negative log likelihood give uniqueness. The integrated Hessian along the segment to the minimizer is bounded below by (I_d/2), giving displacement at most (2\|v_S\|). Its deviation from identity is at most (2L_S^{matrix}(r)\|v_S\|); the inverse perturbation identity yields the remainder bound (27.4). (square)

### 27.1 Expected benefit and limitations

The matrix bound preserves the directions of the whitened validation covariates before taking the spectral norm. It can be strictly smaller than the scalar sum when the (W_i) directions are not aligned. It is not guaranteed to be dramatically smaller, especially in nearly collinear rare-event frames.

No new global constant is introduced: the (c_i(r)) are the same analytically exact interval suprema from Section 20. This is a deterministic tightening of the sample-specific Lipschitz bound, not a data-tuned threshold.

A fresh, pre-specified experiment should store:
- (L_S^{scalar}(r)) and (L_S^{matrix}(r));
- the matrix (rac1n\sum_i c_i(r)\|W_i\|W_iW_i^\top) or enough per-sample data to reconstruct it;
- both scalar and matrix certificate flags;
- observed nonlinear-MLE status and remainder;
- eigenvalues/eigenvectors of the Lipschitz matrix.

The standard certificate auditor must verify (L_S^{matrix}(r)\le L_S^{scalar}(r)), no matrix-certified MLE failures, and no matrix-certified remainder-bound violations. Independent RNG replay should reproduce both bounds.

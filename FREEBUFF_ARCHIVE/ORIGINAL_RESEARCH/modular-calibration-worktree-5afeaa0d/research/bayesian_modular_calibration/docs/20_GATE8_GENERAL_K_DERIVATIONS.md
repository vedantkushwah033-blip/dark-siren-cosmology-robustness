# 20. Gate 8: arbitrary-K likelihood, posterior structure and modular allocation

Date 2026-12-14. Status labels: PROVED (derivation below, finite model, no asymptotics); VERIFIED-EXACT (rational arithmetic / complete enumeration); EXACT-NUMERIC (complete data-space summation in floating point; the cut uses a theta-quadrature); OBSERVED (a numerical pattern in specific examples, NOT a theorem); UNRESOLVED.
Code: gate8/g8_ws_generalK_exact.py -> g8_ws_generalK_exact_results.json (no random numbers). It is an independent re-implementation (Beta-integral route, fresh enumeration); it does not import the earlier gate8 scripts.

## 1. Model (arbitrary K)
Strata k=1..K, sizes N_k (N=sum N_k), retention probabilities theta_k (constant within stratum: the working model; heterogeneity inside a stratum is treated in docs/18 s6 for K=1). One SRSWOR S of size n from the whole frame; stratum counts n_k = |S ∩ stratum k| (random, multivariate hypergeometric); R_i ~ Bernoulli(theta_k) independent of S; catalogue C = retained units. Observed: n_k, a_k=|S∩C∩k|, b_k=|C∩k \ S|, M_k=a_k+b_k. Unseen total U=N-M, stratum unseen U_k=N_k-M_k.

## 2. Exact likelihood and its three factors (PROVED)
P(n_1..n_K, a, b | N, theta) = D(N) · G1(theta; a) · G2(N, theta; b), with
 D(N) = prod_k C(N_k,n_k) / C(N,n)   (design factor),
 G1 = prod_k Bin(a_k; n_k, theta_k)   (validation factor),
 G2 = prod_k Bin(b_k; N_k - n_k, theta_k)   (catalogue-only factor).
Derivation: the probability of a particular S is 1/C(N,n); given S, retention indicators are independent, so the validated units contribute prod Bin(a_k;n_k,theta_k) and the remaining N_k-n_k units of each stratum contribute Bin(b_k;N_k-n_k,theta_k); the number of S with stratum counts n_k is prod C(N_k,n_k).
Equivalent factorisation (PROVED; VERIFIED-EXACT for 3,393 (N,n,a,b) identities with N≤13 and uniform theta, in Fractions): with theta~Uniform, P(M_k|N_k)=1/(N_k+1) and, given (N_k,M_k,n_k), a_k is Hypergeometric(N_k,M_k,n_k) whatever the retention probabilities (the retained set is arbitrary, S is an independent SRS). Hence the data likelihood = D(N)·prod_k [P(M_k|N_k,theta_k) Hyp(a_k;N_k,M_k,n_k)] up to the usual ordering constants.
Which parameters enter which factor: theta only in G1 and G2; N only in D and G2. D carries stratum-proportion information about N and is free of theta. G2 carries the catalogue information; it depends on both.

## 3. Posterior structure with independent priors pi(theta)pi(N) (PROVED)
Coherent joint: pi(theta,N | data) ∝ pi(theta) pi(N) D(N) G1(theta) G2(N,theta).
Conditional on theta: pi(N | theta, data) ∝ pi(N) D(N) G2(N,theta).
Marginal of theta: pi(theta|data) ∝ pi(theta) G1(theta) m2(theta), m2(theta)=sum_N pi(N)D(N)G2(N,theta). The factor m2 is the feedback of the catalogue (and of the stratum-proportion information) into theta.

## 4. The three modular allocations of D (general K) (PROVED statements, then observations)
Modules: Module 1 = validation data (n_k,a_k), Module 2 = catalogue counts b_k. The shared parameter is theta; N is specific to module 2 except where D is placed in module 1.
 B (D in module 2): cut = pi(theta|a) · pi(N | theta, data) with pi(theta|a)∝pi(theta)G1 and pi(N|theta,data)∝pi(N)D G2.
 C (D in neither): cut = pi(theta|a) · pi_C(N|theta), pi_C ∝ pi(N) G2.
 A (D in module 1): module 1 has parameters (theta,N): pi_1(theta,N|n,a) ∝ pi(theta)pi(N)G1 D(N); because D is free of theta and G1 free of N this factorises, pi_1 = pi(theta|a) × pi_A(N), pi_A ∝ pi(N)D(N). Module 2 adds no parameter, so the cut posterior is pi_1: the catalogue counts b_k are not used at all.
 A+B / "coherent with D squared": joint ∝ pi D^2 G1 G2.
Results:
 R-A1 (theta-marginal, exact, any K): the cut theta-marginal is pi(theta|a) under A, B and C. The allocation changes only the N-side.
 R-A2 (exact identity, any K): the cut under B equals the coherent joint with its theta-marginal replaced by pi(theta|a): cut_B(theta,N) = pi_coh(N|theta,data) · pi(theta|a). Hence cut_B = coherent joint iff m2(theta) is constant in theta (equivalently the catalogue/proportion information carries no information on theta). Cut_C replaces the correct conditional pi(N)D G2 by pi(N)G2; it equals cut_B iff D is constant in N on the support (K=1, or all N_k known). Cut_A equals cut_B iff G2 is constant in N (never when some b_k is informative about N_k).
 R-A3 (non-ancillarity of the stratum counts): P(n_1..n_K | N) = D(N) depends on N, so (n_k) are NOT ancillary for N when K>=2 and stratum sizes are unknown. Treating them as design constants (allocation C) discards likelihood information; including D in both modules counts it twice (squared factor). This is a statement about the likelihood, valid for every K≥2.
 R-A4 (conditioning): in allocation B the sampling distribution of everything is unconditional over S; if one instead conditions on n_k (as a stratified-design would), D is a constant and A/B/C coincide for N_k given N_k — the decision is therefore equivalent to deciding whether n_k is treated as random (simple random sample from the whole frame, as here) or fixed (stratified sampling). With a stratified design (n_k fixed by design) D is absent and all three allocations coincide; the modular-allocation question is specific to simple random sampling from the whole frame with unknown stratum sizes.
What does NOT generalise from the K=2 example of docs/18: the numerical ranking of posterior sds (coherent < B < C < A) is an OBSERVATION from specific data sets (docs/18 s7 and s6 below); no general inequality between posterior spreads of the allocations is proved here.

## 5. Exact K=2 enumeration (independent code; Nt known, N1 unknown, uniform prior on N1∈{0..Nt}, theta_k~Beta(1,1), theta fixed truth, repeated-sampling coverage of the stratum-2 unseen total U2 summed over the complete data space (n1,a1,a2,b1,b2); equal-tailed 95%; data-space mass kept ≥1-2e-13)
EXACT-NUMERIC (cut: 81-point theta quadrature, ±10 sd; the 21-point version differed in coverage by ≤0.0008 on the first row)
| Nt | N1 | n | theta | coherent | cut B | cut C | cut A | mean posterior sd (coh / B / C / A) |
|---|---|---|---|---|---|---|---|---|
| 18 | 10 | 8 | (.6,.3) | 0.9767 | 0.9797 | 0.9822 | 0.9464 | 1.41 / 1.44 / 1.58 / 2.07 |
| 18 | 10 | 12 | (.6,.3) | 0.9881 | 0.9897 | 0.9930 | 0.9570 | 0.95 / 0.96 / 1.04 / 1.39 |
| 18 | 10 | 8 | (.5,.5) | 0.9797 | 0.9810 | 0.9824 | 0.9464 | 1.34 / 1.37 / 1.48 / 2.07 |
Reading (OBSERVED, small populations, discrete intervals, equal-tailed intervals on integers over-cover; no asymptotic content): (i) coherent, B and C are conservative; A is closest to 0.95 but only because its intervals are widest (mean sd 2.07, equal to the sd of the prior-by-design factor alone): coverage is not a good criterion for allocation, information use is. (ii) The ordering of mean posterior sd, coherent < B < C < A, holds in all three rows. (iii) These are tiny N (18); nothing here says how the ranking behaves for large N, K>2, or other priors.

## 6. Bias, variance, covariance for general K (conditional on n_k)
Given (n_1..n_K) and N_k, strata are independent: M_k ~ Bin(N_k,theta_k) (or Poisson-binomial), a_k|M_k Hypergeometric. Hence:
 PROVED (K=1 result, applied stratum-wise): E[Nhat_k^Chapman | n_k, N_k, theta_k] = N_k - (N_k-n_k)(1-theta_k)^(n_k+1), with Nhat_k=(n_k+1)(M_k+1)/(a_k+1)-1. VERIFIED-EXACT for K=2, N=(4,3), n=(2,1), theta=(2/5,3/4): 446/125 and 23/8 by full (S,R) enumeration, equal to the formula.
 Total unseen estimator Uhat=sum_k(Nhat_k-M_k): conditional bias is the sum of stratum biases; conditional variance is the sum of stratum variances because strata are independent given n_k, so Cov(Nhat_j-M_j, Nhat_k-M_k | n,N)=0 (j≠k). First-order stratum variance (delta method, inherited from docs/18 V1): Var≈N_k²(N_k-M_k)(N_k-n_k)/(n_k M_k (N_k-1)) given M_k.
 UNRESOLVED: the unconditional (over random n_k) variance, which adds a Var(E[·|n]) term and involves the multivariate-hypergeometric covariance of the n_k; not derived. Also not derived: covariance between stratum estimates and the realised M under the random-n_k design, and the stratum-specific unseen-total posterior variance in closed form for K≥2.
 The cross-stratum dependence that remains is through D (R-A3) and through the shared total N when N is known (U_1+U_2=N-M known): U_2 = (N-M) - U_1, so in Case I the stratum split is a pure allocation problem (docs/17).

## 7. Identifiability for general K (what each data source identifies)
 Catalogue counts M_k alone (no validation): P(M_k|N_k) = 1/(N_k+1) under uniform theta_k, flat in M_k; with flat prior on N_k the pair (N_k,theta_k) is not identified from M_k (only N_kθ_k).  PROVED for K=1 (docs/17), same per stratum.
 Validation (n_k,a_k): identifies theta_k (a_k~Bin(n_k,theta_k)) if n_k≥1, independent of N_k; n_k alone gives the proportions N_k/N through D (with replacement-free sampling).
 Combination: identifies N_k only through a_k/n_k ≈ M_k/N_k (the Hyp factor) — stratum-wise capture-recapture. Needs n_k≥1 and a_k≥1 per stratum for a proper estimate (docs/21 for the prior-dependent boundary).
 If some stratum has n_k=0: theta_k and N_k are unidentified for that stratum; the posterior is prior-driven. (Observed with probability P(n_k=0)=C(N-N_k,n)/C(N,n).)
 Case I (N known): U total known; U_k individually identified through the same stratum-wise argument plus D.

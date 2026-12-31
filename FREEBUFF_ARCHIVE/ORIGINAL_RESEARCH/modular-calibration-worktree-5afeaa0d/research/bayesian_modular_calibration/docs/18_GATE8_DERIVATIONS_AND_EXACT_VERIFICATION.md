# 18. Gate 8: derivations, module allocation, identifiability, exact verification and literature audit (unknown stratum sizes)

Date: 2026-12-14. Branch research/bayesian-modular-calibration-phaseI-pagelevel-20261214. Follows docs/17 (specification) and preserves docs/16 and gate7/ unchanged.
NO simulation of any kind was run for this document. Every number below comes from exact rational arithmetic, exact finite summation, or exact data-space summation (all sampling outcomes enumerated with their probabilities). There are no random numbers in gate8/ scripts.
Labels: PROVED (proof given); VERIFIED-EXACT (checked in exact arithmetic or complete enumeration); EXACT-NUMERIC (complete data-space summation in floating point, no sampling); FIRST-ORDER (delta-method derivation, checked numerically); CLASSICAL-UNVERIFIED (relied on from memory, not verified in this session); CONJECTURE; UNRESOLVED. No theorem on asymptotic cut-posterior calibration and no novelty claim is made.
Code (all in gate8/): g8_derivations_verification.py, g8_boundary_and_identifiability.py, g8_heterogeneity_exact.py, and the three result JSON files with the same stems. Earlier: g8_spec_verification.py (docs/17).

## 0. Three kinds of "variance" and "coverage" (kept separate throughout)
 Sampling variance: variance of an estimator over repeated draws of (S, R) with (N, theta) or the probability vector p held fixed.
 Posterior variance: variance of the posterior distribution of the target given the realised data (depends on prior and model).
 Repeated-sampling coverage: P_{S,R | N,p}( target in interval(data) ) for a fixed (N, p). Here it is computed EXACTLY by summing over every possible data value (M, a) with its exact probability, not by simulation. It is conditional on the fixed vector p (and on N, n); it is not conditional on the realised retention indicators.
 Target: the REALISED unseen total u = N - M (as in docs/17) unless stated. Expected-target statements are marked.

## 1. Model and notation (K = 1 unless stated)
N units; R_i independent Bernoulli(theta_i); catalogue C, M = |C|; S SRSWOR of size n independent of R; a = |S ∩ C|, b = M - a, c = n - a, d = N - n - b (unobserved). u = N - M = c + d. Priors in the analytic results: theta ~ Beta(alpha, beta), pi(N) flat on N >= n + b (improper) unless stated. Constant theta is the working model; section 6 relaxes it.

## 2. Exact structure (PROVED, VERIFIED-EXACT)
R1 (likelihood). P(n,a,b | N,theta) = [prod_k C(N_k,n_k) / C(N,n)] prod_k Bin(a_k; n_k, theta_k) Bin(b_k; N_k - n_k, theta_k). VERIFIED-EXACT in docs/17 by enumeration.
R2 (factorisation, any retention probabilities). Conditional on N and on the retained set C (any set with M members, however it arose), a is Hypergeometric(N, M, n) because S is an independent SRS: P(a | N, M, n) = C(M,a) C(N-M,n-a)/C(N,n). Hence, for K strata with stratum counts n_k,
 P(n, a, b | N, p) = P(n | N) x prod_k P(M_k | N_k, p) x prod_k Hyp(a_k; N_k, M_k, n_k).
 The only place the retention probabilities enter the validation data is the law of M_k. VERIFIED-EXACT: for N = (5,4), (6,3,4), (7) with specific theta, all 364, 7,950 and 20 data keys: total probability 1 and the factorisation holds with difference exactly 0 (g8_derivations_verification.py V1).
R3 (overlap dependence). Given S, a = sum_{i in S} R_i has Var(a | n,theta) = n theta (1-theta) and Cov(a, M) = Var(a), so Corr(a, M)^2 = n/N for constant theta. VERIFIED-EXACT by complete (S,R) enumeration for (N,n,theta) = (6,3,2/5) and (7,3,1/2): Cov = 18/25 and 3/4, Corr^2 = 1/2 and 3/7 exactly. The dependence between the validation module and the catalogue is of order sqrt(f) and does not vanish at f in (0,1).

## 3. Estimators and exact bias/variance (plug-in family)
Estimators: Lincoln-Petersen N_LP = nM/a (undefined at a = 0), Chapman N_C = (n+1)(M+1)/(a+1) - 1, unseen-total estimate u_C = N_C - M.
E1 (conditional bias; PROVED). Using C(M,a)/(a+1) = C(M+1,a+1)/(M+1) and the Vandermonde identity,
 E[(n+1)(M+1)/(a+1) | N, M] = (N+1) - (n+1) C(N-M, n+1)/C(N,n), hence E[N_C | N, M] = N - (n+1) C(N-M,n+1)/C(N,n). The bias is exactly zero iff n + M >= N. This holds for ANY retention probabilities (R2). VERIFIED-EXACT for 7 (N,n,M) triples including n+M >= N, M = 0, M = N, and boundary cases.
E2 (unconditional bias, homogeneous theta; PROVED). M ~ Bin(N,theta); the factorial moment E C(N-M, r) = C(N,r)(1-theta)^r gives E[N_C | N,theta] = N - (N-n)(1-theta)^(n+1). VERIFIED-EXACT for four (N,n,theta) and by full (S,R) enumeration for (6,3,2/5), (7,2,1/3).
E3 (unconditional bias, heterogeneous p; PROVED). E C(N-M, n+1) = e_{n+1}(1-p_1,...,1-p_N) (elementary symmetric polynomial), so E[N_C] = N - (n+1) e_{n+1}(1-p)/C(N,n). VERIFIED-EXACT by enumeration for two heterogeneous vectors (N = 6, n = 3; N = 7, n = 2). Consequence: the Chapman unseen-total estimator has a negligible, known bias whatever the retention heterogeneity, because the validation sample is an SRS. This is a design-based robustness property of the SRS validation sample; whether it is classical is CLASSICAL-UNVERIFIED (sections 7).
V1 (conditional variance, first order). With a ~ Hyp(N,M,n): Var(a) = n (M/N)(1-M/N)(N-n)/(N-1); delta method on N = nM/a gives Var(N_C | N,M) ≈ N^2 (N-M)(N-n)/(n M (N-1)). Because u = N - M is fixed given M, this is also Var(u_C - u | N,M). Unconditionally, for M ≈ N theta: Var(u_C - u) ≈ N(1-theta)(1-f)/(f theta) with f = n/N. FIRST-ORDER.
 Exact comparison (EXACT-NUMERIC, full data-space sum; exact variance of N_C - N vs the first-order formula): (N,n,theta) = (300,60,.5): 1238.5 vs 1200; (300,150,.5): 303.1 vs 300; (600,120,.3): 5809.7 vs 5600; (300,30,.5): 2898.6 vs 2700; (500,25,.5): 10395 vs 9500 (other points of section 5 not recorded for this comparison); and a failure case (300,60,.1) where E a ≈ 6: 15189 vs 10800 (first-order formula under-states by 29 percent when a is small).
V2 (Seber variance estimator). The classical estimator (n+1)(M+1)(n-a)(M-a)/((a+1)^2 (a+2)) is exactly unbiased for Var(N_C | N,M) when n+M >= N: checked exactly in one case, (N,n,M) = (20,14,7). When n+M < N it was nearly equal but not exactly unbiased in the cases tried (numbers not reproduced here). This is a check, not a proof.
V3 (expected target). For the expected unseen total E u = N(1-theta): Var(u_C - E u) = Var(N_C - N) + N theta(1-theta). EXACT-NUMERIC check: gap 0 in three configurations (e.g. 1313.499 vs 1313.499). Realised and expected targets differ by the Bernoulli variance of M; the finite-population correction (1-f) multiplies only the realised-target term N(1-theta)/(f theta) - Gate 7's lesson re-derived, not transferred.

## 4. Posterior distributions of the three Bayesian procedures (flat prior on N, Beta(alpha, beta) prior on theta)
Notation: BNB = beta-negative-binomial; d | theta ~ NB(b+1, theta) means P(d | theta) = C(b+d, d) theta^(b+1) (1-theta)^d.
 cut: theta ~ Beta(alpha + a, beta + n - a) (validation only); u = (n - a) + d, d | theta ~ NB(b+1, theta).
 coherent joint (exact likelihood): theta ~ Beta(alpha + a - 1, beta + n - a); u = (n - a) + d, d | theta ~ NB(b+1, theta).
 naive joint (module marginals Bin(a;n,theta) and Bin(M;N,theta) multiplied): theta ~ Beta(alpha + a - 1, beta + n - a); u | theta ~ NB(M+1, theta) (no shift).
 plug-in: theta fixed at (a+1)/(n+2); u = (n - a) + d, d ~ NB(b+1, theta-hat).
Derivation of the feedback term: the sum over d of C(b+d, d)(1-theta)^d = theta^-(b+1) (flat prior on N). Hence the joint theta-marginal is pi(theta) theta^(a-1)(1-theta)^(n-a), versus the cut pi(theta) theta^a (1-theta)^(n-a): the feedback from the catalogue is the factor theta^-1, i.e. one fewer pseudo-success. PROVED.
 (Correction of an earlier slip: while drafting I first wrote the joint shape as Beta(alpha+a-1, beta+n-a+1); brute-force marginalisation over N rejected it; the correct shape is above.)
Brute-force confirmation (EXACT-NUMERIC; sum over N up to 4e6 of C(N-n,b) B(M+alpha, N-M+beta), tail ~ N^-(a+1)): n=30, a=12, M=40: joint mean/var 68.0909/546.446 (closed forms agree to 4 decimals), cut 63.9167/442.122 (also by quadrature), naive 70.818/1004.33. n=60, a=25, M=70: 104.0/525.0, 101.24/478.14, 106.5/1099.73. With Beta(1/2,1/2): 69.095/586.76, 64.652/469.42, 72.238/1081.58.
Moments (closed forms): with theta ~ Beta(x,y): E theta^-1 = (x+y-1)/(x-1), E theta^-2 = (x+y-1)(x+y-2)/((x-1)(x-2)); E[u] = (n-a) + (b+1)(E theta^-1 - 1); Var[u] = (b+1)(E theta^-2 - E theta^-1) + (b+1)^2 (E theta^-2 - (E theta^-1)^2). The first term is the predictive (negative-binomial) variance of the unseen units given theta; the second is the variance induced by theta uncertainty.
Uncertainty decomposition for the cut (n=30, a=12, M=40, Beta(1,1)): predictive part 129.4, theta part 312.7, theta share 0.707. First-order theory: shares f and 1-f with f = n/N-hat = 0.3, i.e. theta share about 0.7 (agreement). FIRST-ORDER.
Propriety and moment finiteness under the flat prior on N: the posterior weight of N decays like N^-(a+1) (EXACT-NUMERIC log-log slopes -1.0000, -2.0000, -3.0000, -4.0000, -5.0000 for a = 0..4). So the joint (and naive) posterior is proper iff a >= 1, has a finite mean iff a >= 2 and a finite variance iff a >= 3; the cut posterior of u is proper for all a (its tail follows the Beta(alpha + a, .) law). The comparisons below therefore condition on a >= 3 and report the excluded probability.
Relationship: cut vs coherent joint differ by one pseudo-success, so for large a their posterior means differ by O(u/a) and their spreads by the same relative order; the joint is wider and shifted upward (68.1 vs 63.9, variance 546 vs 442 in the first example). For the same data the Chapman point estimate is N_C = 31*41/13 - 1 = 96.77, i.e. u_C = 56.77, below the posterior means (63.9, 68.1, 70.8). Posterior means of u are right-skewed and not comparable one-to-one with the point estimate; this is not a bias comparison.

## 5. Exact repeated-sampling coverage (EXACT-NUMERIC; no simulation; conditional on fixed N, n, theta; target realised u; equal-tailed 95% intervals; priors flat on N and Beta(1,1) on theta; data with a < 3 excluded for cut/joint/naive excluded probability recorded only for the theta=.1 row; other rows not recorded)
| N | n | theta | f | cut | coherent joint | naive joint | plug-in | excl. prob (cut/joint/naive) |
|---|---|---|---|---|---|---|---|---|
| 300 | 30 | .5 | .10 | 0.9529 | 0.9453 | 0.9658 | 0.4934 | not recorded |
| 300 | 60 | .5 | .20 | 0.9533 | 0.9481 | 0.9823 | 0.6381 | not recorded |
| 300 | 150 | .5 | .50 | 0.9536 | 0.9502 | 0.9993 | 0.8498 | not recorded |
| 300 | 270 | .5 | .90 | 0.9595 | 0.9581 | 1.0000 | 0.9477 | not recorded |
| 600 | 120 | .3 | .20 | 0.9516 | 0.9486 | 0.9820 | 0.6282 | not recorded |
| 300 | 60 | .9 | .20 | 0.9565 | 0.9537 | 0.9852 | 0.6511 | not recorded |
| 300 | 60 | .1 | .20 | 0.967 | 0.972 | 0.9945 | 0.6317 | 0.053 |
| 100 | 90 | .5 | .90 | 0.9668 | 0.9644 | 1.0000 | 0.9565 | not recorded |
| 500 | 25 | .5 | .05 | 0.9529 | 0.9436 | 0.9548 | 0.3628 | not recorded |
Mean posterior variance versus exact sampling variance of N_C - N (first row set (300,60,.5)): cut 1541 vs sampling 1238 (about 24 percent larger; joint and naive were not recorded). The posterior of u is right-skewed; yet equal-tailed interval coverage is within 0.4 percentage points of 0.95 for the cut.
Readings (these describe the 9 parameter points above, not a general theorem): the cut posterior exact coverage lies between 0.9516 and 0.9670 across the nine points (0.9670 and 0.9668 at theta=.1 and at f=.9 with N=100), slightly conservative; the coherent joint is 0.9436-0.9581, slightly below 0.95 at the smaller sampling fractions; the naive joint is conservative (0.955-1.000); the plug-in undercovers strongly at small f and approaches nominal as f -> 1 (0.948-0.957 at f = 0.9), consistent with the first-order result that the posterior-to-sampling variance ratio of the plug-in is about f, i.e. coverage about 2 Phi(1.96 sqrt f) - 1 (0.619 at f = 0.2 against exact 0.638; 0.834 at f = 0.5 against exact 0.850). When theta is small (0.1, a about 6) the cut and joint are conservative and the first-order formulas lose accuracy; a < 3 mass of 5.3 percent is excluded there, so that row is conditional on a >= 3, not marginal coverage.
Interpretation (not proved; Gate 7 not re-run to compare): the naive joint is conservative here plausibly because u does not use the validated-unretained count c = n - a (no shift) and uses M instead of b in the negative-binomial factor, so it carries more noise. I did not establish when double counting sharpens versus widens.

## 6. Misspecification of the constant-theta model (exact)
By R2 and E3, the validation-sample hypergeometric factor does not depend on p, so conditional on M the posterior and its coverage are unaffected by retention heterogeneity; heterogeneity only changes the law of M (Poisson-binomial instead of binomial). EXACT-NUMERIC coverage at (N, n) = (300, 60), mean retention 0.5:
| retention probabilities | Var of p across units | cut | coherent joint | naive joint | plug-in |
|---|---|---|---|---|---|
| homogeneous 0.5 | 0 | 0.9533 | 0.9481 | 0.9823 | 0.6381 |
| two-point 0.2 / 0.8 | 0.09 | 0.9535 | 0.9480 | 0.9822 | 0.6385 |
| uniform spread 0.1 to 0.9 | (not recorded) | 0.9534 | 0.9480 | 0.9823 | 0.6383 |
| two-point 0.05 / 0.95 (extreme) | 0.2025 | 0.9535 | 0.9479 | 0.9820 | 0.6403 |
So even extreme within-stratum heterogeneity (the largest possible variance of p at mean 0.5) changes exact coverage by under 0.0025. This is a PROVED consequence of R2 for the realised target with a flat prior on N (where P_model(M | N) is uninformative) and an EXACT-NUMERIC confirmation. It does not extend to informative priors on N, which weight P_model(M | N) (the misspecified factor), or to targets that depend on theta (such as the expected unseen total), or to heterogeneity that is correlated with S (not a feature of an SRS). The Gate 7 contrast: there heterogeneity changed variance expressions because the estimand was linear in p; here the SRS makes the realised unseen total's inference design-based through the hypergeometric factor.

## 7. Module allocation of stratum-proportion information (K >= 2; proof and exact computation)
Setting: strata k = 1..K, N known to simplify (Case I) so N_1 is the only unknown stratum size when K = 2. The factor D(N_1) = prod_k C(N_k,n_k)/C(N,n) is the stratum-proportion information (the n_k carry information on N_k/N); it does not involve theta (R1). Three allocations:
 A: D in module 1 (validation). Module 1 then has parameters (theta, N), and (theta, N | module 1) factorises as pi(theta | a) x pi(N | n) because D does not involve theta and the binomial a-factor does not involve N. Module 2 (b-factor) introduces no new parameter, so a cut posterior gives the catalogue NO role in updating N: information loss (the b factor, which is informative about N_k given theta, is unused).
 B: D in module 2. The cut posterior is pi(theta | a) x pi(N | theta, b, n) with pi(N | theta, b, n) proportional to pi(N) D(N) Bin(b; N-n, theta)... Every factor of the exact likelihood (R1) enters exactly once.
 C: D in neither module (n_k treated as ancillary design constants). The theta-marginal of the cut is unchanged, but the N-conditional loses D: information loss whenever n_k carry information about N_k (they do: R1).
 A + B (factor placed in both modules): the coherent joint contains D squared: double counting.
Proposition (PROVED). The cut theta-marginal is pi(theta | a) under A, B and C (D is free of theta), so the allocation decision does NOT change what the cut protects (theta is learned only from validation). The coherent joint with D once (any of A or B) equals the exact posterior from R1; omitting D (C) conditions on the ancillary-looking n_k although P(n | N) depends on N, so n_k is not ancillary for N and information is lost; including D twice sharpens the posterior spuriously.
EXACT-NUMERIC check (K = 2, N = 62 known, M = (24, 10), n_k = (12, 8), a_k = (8, 3); uniform theta_k, flat prior on N_1; posterior of the unseen count u_2 in stratum 2; the total unseen N - M = 28 is known):
| procedure | posterior mean of u_2 | posterior sd |
|---|---|---|
| coherent exact likelihood (D once) | 15.22 | 3.47 |
| joint, D omitted (C) | 15.28 | 4.08 |
| joint, D twice | 15.14 | 3.04 |
| cut, D in module 2 (B) | 15.24 | 3.68 |
| cut, D omitted (C) | 15.25 | 4.15 |
| cut, D in module 1 (A) (catalogue unused) | 14.84 | 4.60 |
| catalogue factor b only, no validation, no D | 13.69 | 5.94 |
Reading: omitting D widens the posterior by about 17 percent (information loss); using it twice narrows it by 12 percent (double counting); A discards the catalogue (sd 4.60); B retains everything except theta feedback (sd 3.68 versus 3.47 for the coherent joint). Allocation B is therefore the only allocation under which the cut uses each factor of the exact likelihood once and withholds only the catalogue-to-theta feedback. This is a mathematical justification for B on information grounds; it is a proposal for approval, not an assumption that B is the right modelling choice for every application (see decisions in section 10). For K = 1, D is absent and all three coincide.

## 8. Identifiability and non-degeneracy by configuration
"Identified" here means: the posterior of the target depends on the data beyond a truncation constraint, and is not determined by the prior alone (Bayesian, finite-model sense). Frequentist consistency is only the first-order statement in V1.
| N | strata sizes N_k | theta | strata | target | catalogue count alone | validation adds information? | status |
|---|---|---|---|---|---|---|---|
| known | = N (K=1) | any | 1 | u = N - M | known exactly | no (degenerate) | PROVED (trivial) |
| known | known | any | K | u_k = N_k - M_k | known exactly | no (Gate 7 baseline) | PROVED |
| known | unknown | unknown | K | u = N - M | known exactly | no for the total | PROVED |
| known | unknown | unknown | K | u_k, or weighted sum with non-constant weights | not identified: wide: catalogue-only posterior sd 5.94 (section 7 table) | yes: sd 3.47 (n_k, a_k, D) | VERIFIED-EXACT, one example; general K UNRESOLVED |
| unknown | unknown | unknown | 1 | u | NOT identified: P(M | N) = 1/(N+1) under uniform theta, flat or Poisson N (docs/17 P1) | yes: posterior mean strictly decreasing in a; expected posterior variance reduced (80.0 to 47.9; 15.3 to 2.5; 74.8 to 18.9) | PROVED + VERIFIED-EXACT |
| unknown | unknown | known | 1 | u | depends on the prior on N: flat prior, M identifies N (N_hat = M/theta); Poisson(lambda) prior, u | M ~ Poisson(lambda(1-theta)) independent of M, so M carries NO information about u: exactly lambda(1-theta) = 56, 40, 24 for theta = .3, .5, .7 | yes in both cases: expected posterior variance falls by 16, 23, 35 percent (Poisson prior, n=30, M=40, lambda=80) | PROVED (Poisson splitting) + VERIFIED-EXACT |
| unknown | unknown | unknown | K | u_k | per stratum as the K=1 row, coupled across strata through D (R2) | yes, through Hyp(a_k; N_k, M_k, n_k), requiring n_k >= 1, a_k >= 1 for a proper estimate | PROVED (factorisation) |
Takeaways: (i) the catalogue count alone never identifies the unseen total unless theta (or N) is pinned by outside information; (ii) when N is unknown the validation information enters exactly through the hypergeometric overlap factor (R2), and this factor is correct under any retention heterogeneity; (iii) known theta does not make validation redundant.

## 9. Literature and novelty audit (capture-recapture)
Verified in this session by fetching bibliographic records or abstracts (summary level; no theorem statements read):
 - Huggins, R. M. (1989), "On the statistical analysis of capture experiments", Biometrika 76(1), 133-140, DOI 10.2307/2336377 (scilit record): models capture probabilities with covariates, estimates the model, uses the estimated probabilities to estimate population size, with asymptotic and bootstrap intervals.
 - Chapman, D. G. (1951), "Some properties of the hypergeometric distribution with applications to zoological sample censuses", University of California Press, Berkeley (WorldCat record; series, volume and pages not displayed). I did not open the text; the bias identity in E1 is therefore PROVED here independently, not quoted.
 - Fienberg, S. E., Johnson, M. S., Junker, B. W. (1999), "Classical multilevel and Bayesian approaches to population size estimation using multiple lists", J. R. Statist. Soc. A 162(3), 383-405: multiple-list population size with individual heterogeneity (Rasch-type model), classical multilevel versus fully Bayesian hierarchical; results shown on three examples only.
 - Chatterjee, K., Bhuyan, P., arXiv:1703.03022 (v5, 2019): post-stratified two-sample capture-recapture with dependence between capture and recapture (abstract only; not the SRS design here).
 - Liu, Y., Liu, Y., Li, P., Qin, J., Zhu, L., arXiv:2507.14486: maximum empirical likelihood abundance estimation with covariates missing at random, built on the Huggins-Alho logistic capture model (abstract and structure read; this paper also attests that the Huggins (1989) and Alho (1990) logistic model is standard).
 - Alho, J. M. (1990), title "Logistic regression in capture-recapture models" appears in search listings; journal, volume and pages (Biometrics 46) are from memory and NOT verified. Lincoln-Petersen: attested as the common two-sample estimator by the Chatterjee-Bhuyan abstract; the original sources were not checked.
 - Not verified (search did not return the records): Darroch (1961), Sekar and Deming (1949), Castledine (1981), George and Robert (1992), Seber's textbook. These names are leads only.
 - Search for cut/modular posterior methods applied to capture-recapture or population-size estimation returned general cut-posterior papers (for example Frazier-Nott arXiv:2202.09968) and no hit that applies them to capture-recapture. Absence in one non-exhaustive search is not evidence of absence.
Established (this session, by proof or exact check, and by the above literature at summary level): two-sample capture-recapture with a Hypergeometric overlap likelihood; Chapman and Lincoln-Petersen estimators and their conditional bias/variance; logistic covariate capture models with Horvitz-Thompson-type population estimates (Huggins/Alho); Bayesian multiple-list approaches (Fienberg et al.).
What is NOT new: the K = 1 problem is two-sample capture-recapture; the estimator, its exact conditional bias, and its first-order variance are classical-type results that I re-derived. The Huggins/Alho route already combines estimated covariate-dependent capture probabilities with a population total.
What remains a candidate contribution, NOT claimed and NOT yet checked against the full literature: (a) the cut/modular treatment that separates the validation module from the catalogue module and the exact finite-model comparison of cut, joint and naive joint (one-pseudo-success feedback under a flat prior on N; section 4); (b) exact repeated-sampling coverage of these procedures with a design-based SRS validation sample, including the heterogeneity-invariance property of section 6 (likely classical in spirit; CLASSICAL-UNVERIFIED); (c) the module-allocation result for stratum-proportion information (section 7) in a modular-Bayes setting; (d) finite-population targets (realised versus expected unseen total) with the target-specific variance accounting of V3. A defensible contribution would need to be in (a), (c) or in extensions not yet attempted (stratified or sieve selection models with calibrated cut posteriors, asymptotics under growing dimension). Nothing in this document claims that any of these is novel.

## 10. Failed derivations, corrections, counterexamples
 - Corrected: the joint theta-shape slip (section 4).
 - Counterexample to the first-order variance: theta = 0.1, a small: exact variance 15189 vs first-order 10800.
 - Counterexample to a natural expectation: the naive joint is conservative, not anti-conservative, for the realised unseen total (section 5).
 - Limitation found: the flat prior on N makes the joint posterior improper for a = 0 and without finite mean for a = 1; all coverage statements for cut, joint and naive in sections 5-6 are conditional on a >= 3 and report the excluded mass; Poisson or other proper priors were not examined for coverage.
 - Not derived: exact coverage for the expected target N(1 - theta) (needs the joint posterior of (N, theta)); K >= 2 exact coverage; Poisson-prior feedback calculations; any asymptotic statement for a growing sieve.
 - The Seber unbiasedness check covers one n + M >= N configuration only.

## 11. Decisions required before any simulation
 D1 Prior on N: flat (improper), Poisson, negative binomial; it controls whether the catalogue-to-theta feedback is informative and whether the joint is proper.
 D2 Primary target: realised unseen total u (analysed here), expected N(1 - theta) (requires new derivations), or stratum-weighted totals.
 D3 Module allocation: B is justified on information grounds (section 7); requires approval.
 D4 Case II (N unknown) as primary, with Case I (N known, allocation target) as secondary.
 D5 Treatment of a < 3 (reject, use a proper prior, or condition) and of tiny theta.
 D6 Whether stratum-specific theta_k and K >= 2 are in scope for Gate 8 confirmation, and the heterogeneity design (section 6 shows heterogeneity of p alone has almost no effect on this target, so the stress test should involve informative priors on N or targets that depend on theta).
 D7 Which literature checks (section 9) must be completed before any contribution statement.

## 12. Summary table (what is proven, derived, checked, unresolved)
 PROVED: R2, R3, E1, E2, E3, feedback identity theta^-1, Poisson-splitting statement (section 8), allocation proposition (section 7), propriety conditions of the flat-N posterior (asymptotic exponent derived and checked).
 FIRST-ORDER: V1 variance, theta-share of posterior variance, plug-in coverage 2 Phi(1.96 sqrt f) - 1.
 EXACT-NUMERIC: all coverage tables, the allocation table, tail exponents, identifiability variance reductions.
 VERIFIED-EXACT (rational arithmetic / enumeration): likelihood and factorisation, E1-E3, Seber unbiasedness (one case), covariance and correlation, heterogeneous bias formula.
 CONJECTURE: none stated beyond the open questions.
 UNRESOLVED: section 10 and section 11.

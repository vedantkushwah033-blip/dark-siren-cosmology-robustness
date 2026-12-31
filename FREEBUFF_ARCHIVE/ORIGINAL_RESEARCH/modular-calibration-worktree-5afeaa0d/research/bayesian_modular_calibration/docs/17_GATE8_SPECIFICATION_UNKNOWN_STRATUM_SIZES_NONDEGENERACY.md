# 17. Gate 8 specification: unknown stratum sizes, the unseen-total estimand, and a proof that the problem is non-degenerate

Date: 2026-12-14 (after the project owner's 09:08 IST instruction "Change 1: unknown stratum sizes"). Branch research/bayesian-modular-calibration-phaseI-pagelevel-20261214.
Scope: SPECIFICATION AND FINITE-MODEL PROOFS ONLY. No Gate 8 confirmatory simulation has been run. Gate 7 (docs/16, gate7/) is preserved unchanged as the known-stratum-size BASELINE.
Label vocabulary: PROVED (finite-model proof given here), VERIFIED-EXACT (checked by exact enumeration or exact rational/float summation, no Monte Carlo), CLASSICAL (a textbook fact I rely on without proof; to be re-verified), CHOICE (unresolved modelling decision), CONJECTURE, UNRESOLVED. No theorem on asymptotic cut-posterior calibration, no calibration guarantee and no novelty claim is made.
Verification code: gate8/g8_spec_verification.py; output gate8/g8_spec_verification_results.json.

## 1. Observation structure (what is known, unknown, observed, estimated)

Population: strata k = 1..K (cells of a fixed-dimension selection model). Units retained independently, R_i ~ Bernoulli(theta_k) for i in stratum k (the constant-within-stratum model; heterogeneity is studied later as misspecification). Validation sample S: SRSWOR of size n from the whole population, independent of R. Retention status is revealed on S. The catalogue is the set C of retained units; its covariates (hence stratum) are observed. The overlap S intersect C is identifiable (assumption O).

| Quantity | Case I (N known, N_k unknown) | Case II (N unknown, N_k unknown) |
|---|---|---|
| total population size N | KNOWN | UNKNOWN |
| stratum sizes N_k, sum = N | UNKNOWN | UNKNOWN |
| validation size n | known | known |
| sampling fraction f = n/N | known | UNKNOWN |
| retention probabilities theta_k | unknown | unknown |
| validation stratum counts n_k | observed | observed |
| validated retained a_k, validated unretained c_k = n_k - a_k | observed | observed |
| catalogue count per stratum M_k = a_k + b_k | observed | observed |
| retained, non-validated b_k = M_k - a_k | observed (via overlap) | observed (via overlap) |
| unretained, non-validated d_k = N_k - n_k - b_k | UNOBSERVED | UNOBSERVED |
Gate 7's baseline is the case N_k known (hence N, hence M/N observed).

## 2. Estimands (kept distinct)

 u_k = N_k - M_k (unseen in stratum k); u_N = sum_k u_k = N - M (realised unseen total). u_N = (n - a) + D, with n - a known and D = sum_k d_k the unobserved part.
 Related but different: Rbar_N = M/N (realised retained fraction), pbar_N = N^-1 sum p_i (expected retained fraction), expected unseen total N(1 - pbar_N), and stratum-weighted unseen total tau_a = sum_k a_k u_k for known weights a_k (for example the unseen total of a stratum-level quantity such as redshift).
 u_N = N(1 - Rbar_N): it equals N times the complement of the realised fraction, NOT the expected one; E u_N = N(1 - pbar_N). Which of these is the target changes variance expressions and coverage (Gate 6/7 lesson).
 Degeneracy map: Case I: u_N = N - M is KNOWN (degenerate), tau_a with non-constant a_k is NOT. Case II: u_N is unknown (primary Gate 8 target); the stratum-allocation target tau_a is also unknown.

## 3. Exact likelihood (PROVED; VERIFIED-EXACT by enumeration)

Conditional on N_k, theta_k: the stratum counts n_k are multivariate hypergeometric; given n_k, a_k ~ Bin(n_k, theta_k) and b_k ~ Bin(N_k - n_k, theta_k), independent of each other and across strata (R independent of S, independent across units). Hence
 P(n, a, b | N, theta) = [ prod_k C(N_k, n_k) / C(N, n) ] x prod_k Bin(a_k; n_k, theta_k) Bin(b_k; N_k - n_k, theta_k).    (L)
Verification: gate8 enumerates every SRSWOR sample and every retention vector for N = (3,2), n = 2 (54 distinct data keys) and N = (2,2,1), n = 3 (116 keys) with exact rational arithmetic; (L) equals the enumerated probability exactly (difference 0, total probability 1).
Overlap and dependence: a_k and M_k = a_k + b_k are dependent because a_k is a component of M_k: Cov(a_k, M_k | n_k, N_k, theta_k) = Var(a_k) = n_k theta_k (1 - theta_k) and Corr = sqrt(n_k/N_k) (constant theta): the same sqrt(f) overlap found in docs/16, now at the stratum level. Treating (a_k) and (M_k) as independent module data double counts a_k (the naive joint of Gate 7).

## 4. Non-degeneracy of the revised problem

All propositions are for the finite model of section 1 with the stated prior; the priors are part of the statement.

P1 (uniform-theta identity; PROVED, VERIFIED-EXACT). If theta ~ Uniform(0,1) independent of N then P(M | N) = integral C(N,M) t^M (1-t)^(N-M) dt = 1/(N+1) for every M in {0..N}.
 Consequence: with the catalogue count alone (K = 1), the likelihood of N is the constant 1/(N+1) on N >= M; the posterior of N is pi(N)/(N+1) restricted to N >= M. The catalogue count enters ONLY through the lower truncation point; the posterior of the unseen total u = N - M is otherwise determined by the prior. (VERIFIED-EXACT for N = 5, 12, 30 and all M.)
P2 (hypergeometric factorisation; PROVED). For K = 1, with P(N) arbitrary and theta ~ any prior, conditional on (N, M) the retained set C is a uniformly random M-subset of the population, independent of S. So a = |S intersect C| has the hypergeometric law P(a | N, M, n) = C(M,a) C(N-M, n-a) / C(N, n) and does NOT depend on theta. Hence the full-data likelihood factorises as P(M | N) x Hyp(a; N, M, n). (Checked algebraically against the joint P(N,a,b) = C(n,a) C(N-n,b) M! (N-M)!/(N+1)! implied by (L) and P1: they agree termwise.)
 Consequence: for K = 1 the information the validation sample adds about the unseen total is exactly the capture-recapture (hypergeometric) information about N; given N and M it says nothing further about theta. This is the classical two-sample (Lincoln-Petersen/Chapman) structure [CLASSICAL; from my memory, citations NOT verified in this session: Lincoln-Petersen, Chapman (1951), Darroch (1961), Huggins (1989), Alho (1990)]. It means the K = 1 Gate 8 problem is a known problem; any novelty claim must concern modular/cut calibration, stratified/sieve selection and finite-population targets, and must be checked against that literature in the Direction C search.
P3 (validation is not ancillary; PROVED). K = 1, any prior pi(N) with at least two points in the feasible range. For N > N' (both feasible), the likelihood ratio L(N; a, M)/L(N'; a, M) = [pi(N)/pi(N')] x [C(N-n, b)/C(N'-n, b)] x [(N-M)!/(N'-M)!] x [(N'+1)!/(N+1)!] with b = M - a. Its successive ratio in b is (N - n - b)/(N' - n - b) > 1, so the ratio is strictly increasing in b, i.e. strictly decreasing in a (b = M - a), (infinite where N' becomes infeasible). By the monotone-likelihood-ratio property the posterior of N given (M, a) is strictly stochastically decreasing in a, hence E[u | M, a] is strictly decreasing in a. By the law of total variance, Var(u | M) = E[Var(u | M, a)] + Var(E[u | M, a] | M) with the last term > 0: validation strictly reduces expected posterior variance of the unseen total relative to the catalogue count alone.
 VERIFIED-EXACT numbers (exact summation, no simulation; prior N ~ Poisson(lambda), theta uniform, M = 40; gate8 results):
 n = 30, lambda = 80: Var(u | M) = 80.0; E[Var(u | M, a)] = 47.9; Var(E[u | M, a]) = 32.1; the identity gap is 0.
 n = 30, lambda = 40: Var(u | M) = 15.3; E[Var] = 2.5; Var(E) = 12.8.
 n = 60, lambda = 80: Var(u | M) = 74.8; E[Var] = 18.9; Var(E) = 55.9.
 The check that sum_a P(a, M) equals the M-only marginal passed to relative error 0. The posterior mean of u given (M, a) falls from about 54 at a = 7 to about 34 at a = 18 (n = 30, lambda = 80), i.e. it depends strongly on the validation outcome.
 Caveat: with a very informative prior on N the catalogue-only posterior is already tight; the reduction depends on the prior; reported for these three prior/sample combinations only.
P4 (Case I allocation target; VERIFIED-EXACT, partly PROVED). K = 2, N known, N_1 unknown (N_2 = N - N_1), theta_k uniform and independent, flat prior on N_1. Catalogue counts only: P(M | N_1) = 1/((N_1 + 1)(N - N_1 + 1)) on N_1 in [M_1, N - M_2], so M enters only by truncation (from P1). Target u_2 = N_2 - M_2, while the total u_N = N - M = 28 is known (example N = 62, M = (24, 10)). Exact posterior of u_2: catalogue only mean 12.7, sd 8.6, support N_1 in [24, 52]; with validation (n = 20, n_k = (12, 8), a_k = (8, 3)): mean 15.2, sd 3.5; with validation outcome a_k = (5, 5): mean 8.8, sd 3.0. The posterior mean moves in the direction implied by the validation outcome and the sd falls by a factor of about 2.5-2.9. Non-degeneracy of tau_a (a_k non-constant) is therefore established for this example; a general-K proof is UNRESOLVED.
P5 (Poisson-frame intuition; CLASSICAL, not used for inference). If N_k ~ Poisson(lambda_k) and validation is Bernoulli(phi) inclusion, the counts (validated retained, non-validated retained, validated unretained, non-validated unretained) are independent Poisson with means lambda(phi theta), lambda((1-phi) theta), lambda(phi (1-theta)), lambda((1-phi)(1-theta)) (Poisson splitting). Seen and unseen are independent given the parameters, the seen intensity nu = lambda theta and the unseen intensity omega = lambda (1 - theta) are variation-independent, the catalogue informs nu, and the validation unretained count informs omega. Unseen total estimator with phi known: C/phi; with phi unknown the MLE is C M/A (Lincoln-Petersen form). This is a different validation design (Bernoulli, not SRSWOR) and is intuition only.

Summary: In Case II (N unknown) the catalogue count alone does not identify the unseen total (P1) and the validation sample strictly adds information (P3) and exactly through the hypergeometric overlap factor (P2). In Case I the total is known and the allocation target is non-degenerate (P4). The Gate 7 degeneracy is removed.

## 5. Procedures to compare (definitions only; derivations and implementation are Gate 8 proper)
Modules: Module 1 = validation (n_k, a_k) with likelihood L1(theta) = prod Bin(a_k; n_k, theta_k); Module 2 = catalogue given the overlap: L2(N_k, theta_k) = prod Bin(b_k; N_k - n_k, theta_k) [CHOICE G8-1: whether the design factor P(n | N) of (L), which informs stratum proportions, belongs to module 1, to module 2, or to neither].
 plug-in: theta_k fixed at a_k/n_k (or an (a+1)/(n+2)-type value); the unseen total predicted from the module 2 conditional law with no theta uncertainty. For K = 1 the point estimate is the Lincoln-Petersen/Chapman form N-hat - M (CLASSICAL).
 cut: pi_cut(theta, N) = pi(theta | module 1) x pi(N | theta, module 2); no feedback of b into theta.
 coherent joint: the posterior from the exact likelihood (L), equal to L1 x L2 x P(n | N) because a_k and b_k are independent given n_k.
 naive joint: multiply the module marginal likelihoods Bin(a; n, theta) and Bin(M; N, theta) as if independent (double counts a).
 They coincide only if the feedback term sum_N pi(N) L2(N, theta) is constant in theta (docs/10 and 11). With an improper flat prior on N the feedback is proportional to 1/theta (computation in the K = 1 case: sum_{d>=0} C(b+d, d)(1-theta)^d = theta^-(b+1)), so cut and joint differ by theta^-1 in the theta-marginal.

## 6. Dependence, bias and variance still to be derived before confirmatory runs
 To be derived for Gate 8 (none are claimed yet): the exact or first-order bias and variance of the Chapman/L-P unseen-total estimator under SRSWOR + Bernoulli retention conditional on the fixed probability vector; the stratified version; the design-based covariance between the validation and catalogue modules; the cut-posterior spread decomposition (parameter versus predictive); coverage of the realised target u_N versus the expected target N(1 - pbar_N). The Gate 7 formulas (docs/16 sections 2-3) do NOT transfer unchanged: N is now random-unknown and u_N = N(1 - Rbar_N) is a ratio-type target.

## 7. Unresolved choices and questions
 G8-1 placement of the design factor P(n | N) in the modules; G8-2 prior on N_k (Poisson, negative binomial, flat on a range) and its effect on cut-versus-joint feedback; G8-3 Case I versus Case II as primary; G8-4 whether overlap identifiability (assumption O) holds in the application; G8-5 constant-theta cell model versus within-cell heterogeneity (stronger heterogeneity will be used as the misspecification arm); G8-6 general-K non-degeneracy proof; G8-7 literature: capture-recapture with covariates (Huggins/Alho-type) must be examined before any novelty statement; G8-8 whether a finite-population correction attaches to the unseen-total target (u_N is a ratio-type quantity; Gate 7 showed the answer depends on the target).

## 8. Claims control
This document proves finite-model statements P1-P4 and verifies them exactly. It does NOT establish any asymptotic theorem, any calibration guarantee, any advantage of the cut posterior, or novelty. P2 shows the K = 1 problem is classical capture-recapture; that alone lowers, not raises, the prior of novelty.

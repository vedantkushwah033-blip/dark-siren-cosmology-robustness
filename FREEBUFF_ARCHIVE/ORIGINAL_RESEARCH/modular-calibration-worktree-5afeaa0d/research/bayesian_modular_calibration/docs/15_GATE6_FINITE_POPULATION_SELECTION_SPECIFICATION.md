# 15 (Gate 6). Working specification: finite-population selection problem with an independent validation sample

Date: 2026-12-14. Companion to docs/15_PHASE_I_PAGE_LEVEL_LITERATURE_AUDIT.md (a separate file; nothing existing was overwritten).
Status: WORKING SPECIFICATION. It defines objects. It contains NO new theorem, makes NO novelty claim, and does NOT assume that any credible interval is calibrated. Items marked [CLASSICAL-DERIVED] are textbook-style calculations I did by hand and have not checked numerically. Items marked [CHOICE] are unresolved decisions (collected in section 10).

## 1. Fixed population and selection

1.1 Population. U_N = {1,...,N}. Unit i has a fixed covariate x_i in X (subset of R^p) and, where needed, a fixed outcome y_i. The population is a fixed finite set (design-based view). A superpopulation view (x_i i.i.d. from a law G) is a separate regime, section 7.

1.2 Retention. R_1,...,R_N are independent, R_i ~ Bernoulli(p_i), p_i = p(x_i), with p: X -> [c, 1-c] for a constant c in (0, 1/2) (S1, non-degenerate retention). The catalogue is C = {i : R_i = 1}; its size |C| is random with mean N p-bar_N, p-bar_N = N^-1 sum p_i.
The true p is unknown and need not lie in the working model of section 3 (potential misspecification).

1.3 Observed vs unobserved covariates [CHOICE C1]. Default: x_i is observed for i in C and for i in the validation sample S (section 2); x_i is NOT observed for retained-out units outside S. The alternative (all x_i known) changes the target to a purely known-frame problem and removes most of the difficulty.

## 2. Independent validation sample

2.1 Design. S subset of U_N, |S| = n, drawn by simple random sampling without replacement (SRSWOR), independent of R given U_N (S2). Sampling fraction f_N = n/N.
2.2 Observed validation data: D_val = {(x_i, R_i) : i in S}. Retention status is revealed.
2.3 Two readings of "independent" [CHOICE C2].
 - V-a (same frame): S is drawn from the same population whose catalogue is C. Then R_i for i in S are the very indicators that define C: the validation data and the catalogue data share indicators on S, and Pompe's independence R_I* = 0 (Sec 2.4, p. 6) is NOT exactly satisfied for finite f_N. Dependence is of order f_N.
 - V-b (separate replicate): the validation sample comes from an independent frame/retention process with the same p(.) (the repository's coded Bayesian pipeline, docs/11). Then independence of module data holds, but the target population differs from the validation frame, and the FPC does not attach to the target population.
 Every statement below is stated for V-a unless marked.

## 3. Flexible Bayesian selection model (module 1)

3.1 Model class: logit pi_f(x) = f(x), f in F_n, either a sieve f = sum_{k<=K_n} beta_k phi_k(x) with K_n possibly growing, or a nonparametric prior on f (Gaussian process, BART). Prior Pi_1 on F_n [CHOICE C3].
3.2 Working likelihood from D_val (a product of independent Bernoullis given S, because given U_N the R_i are independent and S is independent of R):
 L_1(f) = prod_{i in S} pi_f(x_i)^{R_i} (1 - pi_f(x_i))^{1-R_i}.
 Posterior: Pi_1(f | D_val) proportional to L_1(f) Pi_1(f). This is a correct likelihood only if p = pi_f for some f in F_n; otherwise it is a working (misspecified) likelihood.
3.3 Pseudo-true function (finite-population KL): f*_N = argmin_f N^-1 sum_{i in U_N} KL(Bernoulli(p_i) || Bernoulli(pi_f(x_i))). It depends on N and on U_N [CHOICE C4: define through the limit, or keep the N-dependence].

## 4. Second module and the candidate cut posterior

4.1 Module 2 data D_cat = {(x_i, y_i) : i in C} (catalogue). In the dark-siren application D_cat also includes event data; here that is abstracted as a general loss.
4.2 Module 2 generalized likelihood, with a parameter psi and loss L_2:
 L_2(psi; f) = - sum_{i in C} l_psi(y_i, x_i) / pi_f(x_i)   (selection-weighted; weights supplied by module 1) [CHOICE C5: weighting vs model-based ignorable form].
 Note: if selection depends on x only and y | x is correctly modelled, selection is ignorable for likelihood inference on psi. Selection weights then matter only under misspecification, or when the target involves the unretained part (section 5). Where pi_f enters is a modelling decision, not forced.
4.3 Candidate cut posterior (definition only):
 Pi_cut(f, psi) proportional to Pi_1(f | D_val) x Pi_2(psi | f, D_cat), with Pi_2(psi | f, D_cat) proportional to exp{ L_2(psi; f) } pi_0(psi), normalised separately for each f (no feedback of D_cat into f).
 Comparators: (i) plug-in: f fixed at a point estimate; (ii) joint: Pi_1(f) L_1(f) times the module-2 term unnormalised (feedback through the f-dependent normaliser). docs/11 documents that the repository's Track B code computes the joint-type marginal, not the cut.

## 5. Inferential targets (finite-population functionals)

All targets are functionals of the fixed population and/or the realised retention:
 T1 (realised unretained total): tau_1 = sum_{i in U_N \ C} a(x_i); a = 1 gives the unseen count u_N. Random through R, fixed given R.
 T2 (population mean): tau_2 = N^-1 sum_{i in U_N} a(x_i). Fixed given U_N; does not depend on R.
 T3 (expected retained fraction): p-bar_N = N^-1 sum p_i. Fixed given U_N; a functional of the unknown selection function.
 T4 (module-2 parameter): psi*_N, the finite-population pseudo-true value of the module-2 loss, if the paper's question is parameter inference rather than a finite-population quantity.
The target must be named before any coverage statement; the answers differ (section 6.3). Do not silently substitute T2 for the project's earlier cosmological target H0 (a T4-type parameter in Track B).

## 6. Sources of uncertainty and coverage notions

6.1 Probability spaces.
 - Design-based over (S, R) given U_N: randomness from SRSWOR and Bernoulli retention; U_N fixed.
 - Superpopulation: additionally x_i i.i.d. G.
 - Model-based / Bayesian: posterior over f, psi given observed data.
6.2 Coverage notions for a credible set B(D) of level 1-alpha.
 (K1) Fixed-population, over (S,R): P(tau in B(D) | U_N) -> 1 - alpha?
 (K2) Unconditional: P(tau in B(D)), averaging over U_N too.
 (K3) Conditional on the realised catalogue/data: P(tau in B(D) | R) (or | C), the Bayesian-posterior-style conditioning.
 (K4) Pseudo-true-parameter coverage (Pompe's notion): P(theta* in B(D)).
 Whether each is meaningful depends on the target: for a realised target (T1) the object being covered is random, so K1 is a prediction-type coverage; for T2-T4 it is coverage of a fixed number. Which notion Pompe's Theorem 1 addresses: K4 for i.i.d. pairs, as stated on p. 6.
6.3 [CLASSICAL-DERIVED] why the target fixes the finite-population correction. Take the simplest estimator R-bar_S = n^-1 sum_{i in S} R_i of the retained fraction, with R_i independent Bernoulli(p_i), S independent SRSWOR. Write sigma_p^2 = N^-1 sum (p_i - p-bar_N)^2 (pop. variance of p), m_N = N^-1 sum p_i(1 - p_i), S_p^2 = N sigma_p^2/(N-1). Then:
 - Var(R-bar_S | U_N) = m_N/n + (1 - f_N) S_p^2/n  (exact; the Bernoulli part carries no FPC).
 - Error against T3 = p-bar_N has that variance (bias zero).
 - Error against the realised fraction R-bar_N = |C|/N: conditional on R, R-bar_S - R-bar_N is a design-based SRSWOR error with variance (1 - f_N) S_R^2/n, and E S_R^2 = m_N + sigma_p^2 + O(1/N). Hence variance approx (1 - f_N)(m_N + sigma_p^2)/n.
 These two differ: for the realised target the whole variance carries the FPC; for the expected fraction only the between-unit part of p does. This is the same "FPC follows the target" point as in the project owner's earlier FPC manuscript; here it is only a variance identity, not a calibration result.

## 7. Asymptotic regimes (to be fixed, none assumed)

Sequence of populations U_N (Isaki-Fuller style, as in Wang-Kim-Yang supplement S2, p. 2). Regimes for the sampling fraction: (R1) f_N -> 0; (R2) f_N -> f in (0,1); (R3) f_N -> 1 (degenerate). Retention: S1 keeps |C| of order N. Selection model: K_n fixed (parametric, Pompe-type) vs K_n -> infinity (sieve) vs nonparametric prior with a posterior contraction rate (Tan-Nott-Frazier style, summary level only). Module-2 sample ratio |C|/n = O(N/n) -> infinity when f_N -> 0: this is the "different relative sizes" regime of Pompe Sec 2.4 and Discussion p. 14, with alpha = n1/n2 -> 0 as the validation sample is much smaller than the catalogue. Whether eq. (14) remains valid as alpha -> 0 is NOT asserted.
Superpopulation alternative: x_i i.i.d. G, giving a joint (U, S, R) i.i.d.-pair structure closest to Pompe Sec 2.1.

## 8. Which existing statements are the nearest comparators (no equivalence asserted)

 - Pompe Thm 1 / Sec 2.4: i.i.d. data, parametric modules, K4 coverage, independent datasets, f2 independent of x1. Differences here: V-a dependence, finite-population targets, flexible f.
 - Chen-Li-Wu Thm 1 (p. 7): frequentist, design-based reference sample with known weights, logistic propensity. Here retention status is observed on S, unlike their setup.
 - Williams-Savitsky Thms 1-3: known inclusion probabilities.
 - Tan-Nott-Frazier, Frazier-Nott: summary level only (docs/15 s6).

## 9. Elementary identities that hold for the definitions above
 (E1) Given U_N, the pairs (x_i, R_i), i in S, have independent Bernoulli R_i with means p_i (from S1, S2).
 (E2) Under V-a, D_val and the catalogue indicators are dependent exactly on S; their overlap has expected size n p-bar_N in C and is of relative order f_N.
 (E3) The cut and joint posteriors differ exactly by the module-2 normaliser term (docs/10 and 11); equality of the two requires that term to be constant in f.
 These are bookkeeping facts, not results.

## 10. Unresolved mathematical choices
 C1 which covariates are observed outside C and S.
 C2 same-frame (V-a) versus independent replicate (V-b) validation; consequences for independence of modules and for which population the FPC refers to.
 C3 selection model class (sieve with growing K_n versus nonparametric prior) and prior.
 C4 pseudo-true f*_N: N-dependent or limit-defined.
 C5 where pi_f enters module 2 (weights, pseudo-likelihood, or the event-likelihood normaliser) and what module-2 loss is.
 C6 which target (T1-T4) and which coverage notion (K1-K4) the paper would address.
 C7 asymptotic regime for f_N, K_n and |C|/n.
 C8 whether the target is defined on the validation population or on a different one (V-b).
 C9 whether Gaussian-limit or concentration-only results are the goal; Tan et al. report concentration, Pompe BvM.
Nothing in this file constitutes a theorem, a gap claim or a calibration claim. Next gate (7) cannot start until C2, C6 and C7 are fixed by the project owner.

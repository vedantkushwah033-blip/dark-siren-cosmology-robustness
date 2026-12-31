# 16. Gate 7: exact variances, same-frame dependence and coverage comparison (fixed-dimension baseline)

Date: 2026-12-14. Branch research/bayesian-modular-calibration-phaseI-pagelevel-20261214. Code and outputs: `research/bayesian_modular_calibration/gate7/`.
Decisions fixed by the project owner (08:50 IST): same finite population for validation and catalogue; primary target pbar_N; secondary target Rbar_N analysed separately; repeated-sampling coverage conditional on the fixed vector (p_1..p_N) and NOT on R; n/N -> f in (0,1); fixed sieve dimension.
Status vocabulary: DERIVED = my own algebra, proved below and checked against exact enumeration; VERIFIED-MC = agrees with Monte Carlo within stated error; APPROX = Gaussian approximation used for a prediction, not a theorem. NO theorem, calibration result or novelty claim is made.

## 0. Summary of what was found
1. (DERIVED, exact) Closed forms for the mean, variance and covariance of the validation fraction and the realised catalogue fraction under the same-frame design (section 2). Confirmed by exact rational enumeration on three tiny populations and by Monte Carlo at N = 2000.
2. (DERIVED, exact) The two modules are NOT independent under the same-frame design, and the dependence does not vanish when f > 0: Corr(Abar_S, Rbar_N) = sqrt(m_N / (N Var Abar_S)); with constant p this equals sqrt(f). Pompe's R_I* = 0 (Sec 2.4, p. 6) therefore cannot be used unchanged (section 3).
3. (DERIVED) If N is known and the catalogue size M = |C| is observed, then Rbar_N = M/N is OBSERVED, and among unbiased linear combinations of (validation fraction, M/N) the estimator M/N alone has the smallest variance; the validation sample adds no linear information about pbar_N. The specified problem is therefore degenerate unless N, or the catalogue count, is not available to the analyst (section 4). This needs a decision from the project owner.
4. (VERIFIED-MC, K=3 cell model, fixed dimension) Coverage comparison of cut, naive joint, coherent joint and plug-in (section 6), with a derived Gaussian prediction that matched the simulation in 24 comparisons (two borderline cases replicated within noise).

## 1. Setting (restates docs/15 Gate 6 with the fixed decisions)
Fixed vector p = (p_1..p_N) in [c, 1-c]^N. R_i independent Bernoulli(p_i). S: SRSWOR of size n = fN independent of R. Notation: pbar = N^-1 sum p_i, m = N^-1 sum p_i(1-p_i), S_p^2 = (N-1)^-1 sum (p_i - pbar)^2, sigma_p^2 = N^-1 sum (p_i - pbar)^2, f = n/N.
Statistics: A = Abar_S = n^-1 sum_{i in S} R_i (validation retained fraction); B = Rbar_N = N^-1 sum_i R_i = M/N (realised retained fraction, the catalogue count over N).
Probability spaces (kept distinct): (i) design-based = randomness of (S, R) given the fixed p, used for all coverage statements here; (ii) superpopulation = additionally p_i (or x_i) random, only in section 7; (iii) model-based = Bayesian posterior given the observed data under a working model.

## 2. Exact moments (DERIVED; every identity checked by exact enumeration, gate7/exact_enumeration.py)
L1. E A = pbar; Var A = m/n + (1-f) S_p^2 / n.
 Proof. Given S, A is an average of independent Bernoulli(p_i), i in S, so Var(A | S) = n^-2 sum_{i in S} p_i(1-p_i) and E(A | S) = n^-1 sum_{i in S} p_i. Over S: E Var(A | S) = m/n; Var E(A | S) is the SRSWOR variance of the sample mean of p: (1-f) S_p^2 / n. Add. The Bernoulli part carries NO finite-population correction; only the between-unit part does.
L2. E B = pbar; Var B = m/N (independent Bernoulli sum).
L3. Cov(A, B) = m/N.
 Proof. Cov(A, B | S) = n^-1 N^-1 sum_{i in S} p_i(1-p_i); its expectation over S is m/N. E(B | S) = pbar is constant so the second term of the total covariance is 0.
L4. Var(A - B) = m/n + (1-f)S_p^2/n + m/N - 2m/N = (1-f)(m + S_p^2)/n, and Cov(A - B, B) = 0.
 Remark: this agrees with the SRSWOR error variance of A about the finite population B, (1-f) S_R^2 / n, since E S_R^2 = m + S_p^2 exactly.
L5 (post-stratified estimator, strata k with known sizes N_k, weights w_k = N_k/N, stratum SRSWOR sizes n_k conditioned on). Estimator sum_k w_k A_k is unbiased for pbar and has Var = sum_k w_k^2 [ m_k/n_k + (1 - n_k/N_k) S_{p,k}^2 / n_k ]. (Checked by enumeration for N = 6, n_k = (1,2).)
Verification: exact_enumeration.py (Fractions; N = 6, 6, 5; n = 3, 2, 4): all of EA, EB, VarA, VarB, CovAB, Var(A-B) equal the closed forms exactly. mc_moments.py (N = 2000, f in {0.2, 0.5, 0.8}, 20 seeds x 4000 reps): relative differences within about 1%; two z-scores near 2.7 at f = 0.2 were investigated with fresh seeds (40 seeds, then 100 seeds) and did not replicate (z = -0.8, 0.7; closed form exact by enumeration), a 4e5-replicate check of Var B gave relative difference -0.0024 with s.e. 0.0022. Chance, not a formula error. Outputs: mc_moments_results.json, mc_moments_replication_f0.2.json, mc_moments_replication2_f0.2.json.

## 3. Dependence created by using the same population (DERIVED)
Module 1 data: validation indicators on S. Module 2 data (catalogue counts): M = sum_i R_i, which contains the same R_i for i in S. From L1-L3:
 Corr(A, B) = sqrt( m / (N Var A) ) = sqrt( f m / (m + (1-f) S_p^2) ).
With constant p (S_p^2 = 0): Corr = sqrt(f). Values at the simulated vector (N = 2000, f = 0.2, 0.5, 0.8): 0.404, 0.662, 0.871. So the dependence does not disappear at f in (0,1) and is of order sqrt(f), not f. Pompe's Section 2.4 sets R_I* = 0 "by independence"; that premise is false here. Whether Theorem 1 (or eq. 14) has an analogue with a correction term when the datasets overlap is UNRESOLVED; this audit does not provide it. Nothing below uses eq. (14).
Consequence for the naive joint (product of both module likelihoods as though independent): the overlapping n units are counted twice (section 5).

## 4. The degeneracy (DERIVED)
Because Cov(A - B, B) = 0 (L4), any unbiased linear estimator a A + (1-a) B of pbar equals B + a D with D = A - B. Since Cov(D, B) = 0, Var = m/N + a^2 Var D = m/N + a^2 (1-f)(m + S_p^2)/n, which is minimised at a = 0, i.e. at the estimator B = M/N. Hence:
 - If N and M are known, B = Rbar_N is observed exactly: the secondary target has no uncertainty for an analyst who sees the catalogue size, and for the primary target the best linear unbiased combination of these two statistics is M/N with exact variance m_N/N, ignoring A.
 - This is a statement about linear combinations of these two statistics only; it does not exclude gains from the covariate information in the validation sample when stratum sizes N_k are unknown.
The problem is non-degenerate only if (a) N (or the stratum sizes N_k) is unknown to the analyst, so M/N is not computable, or (b) the target involves unretained units' covariates, or (c) module 2 is not the catalogue count. In the simulations below N_k and M_k are treated as known, which is exactly the degenerate case: it is used because it makes the cut/joint comparison exactly computable, not because it is the realistic case. DECISION NEEDED (section 9).

## 5. The four constructions in the K-cell conjugate model (fixed dimension K = 3, Beta(1,1) priors)
Cells k = 1..K with known N_k; model: retention probability theta_k constant within cell; truth either constant within cell (CORRECT) or varying within cell with unchanged cell means (MISSPEC; two-point p = theta_k +/- d_k, d_k = min(theta_k, 1-theta_k) - 0.02).
Observed: (n_k, r_k) validation counts; M_k catalogue counts (M_k includes r_k).
 cut: theta_k ~ Beta(1 + r_k, 1 + n_k - r_k). Catalogue counts do not feed back.
 naive joint: Beta(1 + r_k + M_k, 1 + (n_k - r_k) + (N_k - M_k)): both likelihoods multiplied as if independent; double counts the n_k validated units.
 coherent joint: Beta(1 + M_k, 1 + N_k - M_k): the posterior given all N retention indicators (M_k and r_k together are equivalent to M_k alone for theta).
 plug-in: theta_k = r_k / n_k fixed.
Target draws: pbar = sum_k w_k theta_k; Rbar = (sum_k r_k + sum_k Binomial(N_k - n_k, theta_k)) / N (module-1 predictive for the unsampled units). Coherent Rbar = M/N exactly (degenerate; reported as coverage 1, width 0).
Uncertainty decomposition for the cut posterior (DERIVED, cell level, constant p): Var_post(pbar) = sum w_k^2 Var(theta_k | data) ~ sum w_k^2 theta_k(1-theta_k)/n_k: all parameter uncertainty; there is no predictive component. Var_post(Rbar) = predictive Bernoulli part (1-f) m/N plus parameter part (1-f)^2 m/(f N); their sum is (1-f) m/(f N), so the parameter share is 1 - f and the predictive share f.

## 6. Derived Gaussian predictions and simulation (APPROX prediction; simulation VERIFIED-MC)
Recipe (analyze_predictions.py; written and run without reading the simulation output until the comparison): each method's point summary is a linear combination of A_k and B_k; the error variance uses L1-L3; the posterior variance uses the Beta/binomial formulas with theta(1-theta) = m + sigma^2 (this is where within-cell heterogeneity enters); coverage ~ 2 Phi(1.96 sqrt(Vpost/Verr)) - 1. Selected analytic consequences (constant p):
 - cut, pbar: Vpost/Verr = 1 (calibrated to first order). With within-cell heterogeneity, Vpost ~ m + sigma^2 vs Verr ~ m + (1-f) S^2: ratio > 1, conservative, by exactly f_k sigma_k^2 per unit n_k.
 - cut, Rbar: Vpost = Verr = (1-f)(m + S^2)/n even under heterogeneity: first-order calibrated.
 - naive joint, pbar: ratio (1+f)/(1+3f) < 1, coverage 2 Phi(1.96 sqrt((1+f)/(1+3f))) - 1 = 0.910 (f = 0.2), 0.871 (f = 0.5). Under-coverage caused by double counting, derived not fitted.
 - plug-in, Rbar: ratio ~ f, coverage 0.619 (f = 0.2), 0.834 (f = 0.5). Plug-in for pbar is a point: coverage 0.
 - coherent, pbar: calibrated for correct spec; conservative under heterogeneity (posterior uses m + sigma^2 vs actual m).
Simulation (posterior_coverage.py; N = 1500, N_k = (800, 500, 200), theta_k = (0.3, 0.6, 0.85), 3000 replicates per cell, 1000 posterior draws; fixed vector p; seeds in the script): full table in gate7/table_pred_vs_sim.md (24 comparisons, reproduced here):
| spec | f | method | target | predicted | simulated | MC s.e. | z |
|---|---|---|---|---|---|---|---|
| correct | 0.2 | cut | pbar | 0.950 | 0.947 | 0.004 | -0.65 |
| correct | 0.2 | cut | Rbar | 0.950 | 0.951 | 0.004 | +0.34 |
| correct | 0.2 | naive_joint | pbar | 0.910 | 0.895 | 0.006 | -2.80 |
| correct | 0.2 | naive_joint | Rbar | 0.999 | 0.999 | 0.000 | +0.04 |
| correct | 0.2 | coherent | pbar | 0.950 | 0.949 | 0.004 | -0.25 |
| correct | 0.2 | plugin | Rbar | 0.619 | 0.608 | 0.009 | -1.30 |
| correct | 0.5 | cut | pbar | 0.950 | 0.951 | 0.004 | +0.25 |
| correct | 0.5 | cut | Rbar | 0.950 | 0.960 | 0.004 | +2.69 |
| correct | 0.5 | naive_joint | pbar | 0.871 | 0.860 | 0.006 | -1.69 |
| correct | 0.5 | naive_joint | Rbar | 0.984 | 0.984 | 0.002 | +0.31 |
| correct | 0.5 | coherent | pbar | 0.950 | 0.949 | 0.004 | -0.33 |
| correct | 0.5 | plugin | Rbar | 0.834 | 0.841 | 0.007 | +0.96 |
| misspec | 0.2 | cut | pbar | 0.960 | 0.959 | 0.004 | -0.14 |
| misspec | 0.2 | cut | Rbar | 0.950 | 0.956 | 0.004 | +1.62 |
| misspec | 0.2 | naive_joint | pbar | 0.971 | 0.973 | 0.003 | +0.50 |
| misspec | 0.2 | naive_joint | Rbar | 0.999 | 1.000 | 0.000 | +1.07 |
| misspec | 0.2 | coherent | pbar | 0.991 | 0.990 | 0.002 | -0.69 |
| misspec | 0.2 | plugin | Rbar | 0.619 | 0.626 | 0.009 | +0.82 |
| misspec | 0.5 | cut | pbar | 0.974 | 0.970 | 0.003 | -1.14 |
| misspec | 0.5 | cut | Rbar | 0.950 | 0.951 | 0.004 | +0.27 |
| misspec | 0.5 | naive_joint | pbar | 0.949 | 0.943 | 0.004 | -1.44 |
| misspec | 0.5 | naive_joint | Rbar | 0.984 | 0.985 | 0.002 | +0.64 |
| misspec | 0.5 | coherent | pbar | 0.991 | 0.988 | 0.002 | -1.64 |
| misspec | 0.5 | plugin | Rbar | 0.834 | 0.839 | 0.007 | +0.79 |

Two comparisons had |z| > 2.5: (correct, f = 0.2, naive joint, pbar: z = -2.80) and (correct, f = 0.5, cut, Rbar: z = +2.69). They were NOT adjusted. Replicated beforehand-specified (replicate_borderline.py) with 12000 replicates and new seeds: z = -1.61 (0.906 vs predicted 0.910) and z = +1.68 (0.953 vs 0.950). Residual deviations are at most about 0.5 percentage points, consistent with Gaussian approximation error plus Monte Carlo noise. Not claimed to be exactly zero.
Mean interval widths (gate7/table_widths.md):

| spec | f | mode | cut width (pbar) | coherent width (pbar) | naive-joint width (pbar) | cut width (Rbar) | plug-in width (Rbar) |
|---|---|---|---|---|---|---|---|
| correct | 0.2 | fixed | 0.1019 | 0.0460 | 0.0420 | 0.0915 | 0.0410 |
| correct | 0.5 | fixed | 0.0649 | 0.0459 | 0.0375 | 0.0459 | 0.0325 |
| misspec | 0.2 | fixed | 0.1019 | 0.0459 | 0.0420 | 0.0915 | 0.0410 |
| misspec | 0.2 | superpop | 0.1019 | 0.0460 | 0.0420 | 0.0915 | 0.0410 |
| misspec | 0.5 | fixed | 0.0649 | 0.0460 | 0.0376 | 0.0459 | 0.0325 |
| misspec | 0.5 | superpop | 0.0648 | 0.0460 | 0.0375 | 0.0460 | 0.0325 |

Reading (all numbers from the table above, K = 3, fixed dimension, N_k and M_k known):
 - cut: coverage close to 0.95 for both targets under correct specification (0.947/0.951 at f = 0.2; 0.951/0.960 at f = 0.5 for pbar/Rbar). Under within-cell heterogeneity it is conservative for pbar (0.959, 0.970) and still near nominal for Rbar (0.956, 0.951). Widths are the widest of the Bayesian methods (0.102 at f = 0.2): it discards the catalogue count.
 - coherent joint: near nominal for pbar under correct specification (0.949), conservative under heterogeneity (0.990, 0.988), with width 0.046, about 2.2 times narrower than the cut at f = 0.2 and 1.4 times at f = 0.5. Rbar is observed.
 - naive joint: under-covers pbar under correct specification (0.895 at f = 0.2, 0.860 at f = 0.5) because of double counting; under heterogeneity the same under-coverage is masked by the heterogeneity conservatism (0.973, 0.943), so near-nominal numbers there are not evidence of calibration.
 - plug-in: pbar interval is a point (coverage 0); Rbar coverage 0.61 / 0.84 (correct), similar under misspecification.

## 7. Superpopulation versus design-based uncertainty (VERIFIED-MC)
The 'superpop' rows of posterior_coverage.py only re-shuffle which units are high or low; pbar_N is identical every replicate, so they carry no information (kept for transparency; do not use). A genuine arm is superpop_arm.py: p_i = theta_k +/- d_k with independent fair signs, so pbar_N varies between populations. 3000 replicates per f. Coverage of the cut and coherent posteriors for (i) that replicate's pbar_N and (ii) the superpopulation mean mu = sum w_k theta_k:
 f = 0.2: cut 0.959 (pbar_N), 0.949 (mu); coherent 0.992 (pbar_N), 0.947 (mu).
 f = 0.5: cut 0.970 (pbar_N), 0.946 (mu); coherent 0.990 (pbar_N), 0.941 (mu).
Both are close to nominal for the superpopulation mean and conservative for the finite-population value, consistent with the working model treating units as exchangeable Bernoulli draws (model-based = superpopulation uncertainty). Target and coverage notion therefore change the answer, as in docs/15 Gate 6.

## 8. Limitations
 1. The baseline is a K = 3 conjugate cell model with fixed dimension, known stratum sizes N_k and catalogue counts M_k. It is the degenerate regime of section 4. It is NOT a logistic sieve, a nonparametric model, or the dark-siren event likelihood.
 2. All coverage statements are simulation plus derived Gaussian approximation for this one design (N = 1500, a single p-vector per spec). No asymptotic theorem for the cut posterior under the same-frame design is proved or claimed.
 3. Posterior variance of a Beta is approximated by theta(1-theta)/n_eff; n_k random (hypergeometric) was approximated by f N_k in predictions.
 4. The prior is Beta(1,1); sensitivity not studied. Interval = equal-tailed 95%. Only one level.
 5. Misspecification is within-cell heterogeneity only; it preserves cell means, so it cannot create bias in pbar. Misspecification that biases the target (non-linear targets, selection weights 1/pi_f) is not studied.
 6. 'superpop' rows in posterior_coverage_results.json are uninformative (see section 7).
 7. The first smoke-test misspecification was too mild to show an effect; it was strengthened BEFORE the production run (smoke output kept in posterior_coverage_SMOKE_mild_misspec_400reps.json).

## 9. Unresolved mathematical questions
 Q1 (decision) Is the intended analyst allowed to know N and the catalogue count? If yes, section 4 shows the primary and secondary targets are determined by M/N; the validation sample matters only if the target depends on unretained covariates or N_k is unknown.
 Q2 What is the correct asymptotic variance of a cut posterior when module datasets overlap by a fraction f of the population (Corr = sqrt(f) here)? Pompe eq. (14) assumes independence.
 Q3 Does the cut posterior calibrate for pbar_N, for a logistic (not cell) sieve, under design-based coverage with misspecification that biases the target?
 Q4 What changes when N_k (or covariates outside C and S) are unknown: then module 2 informs on N_k and a genuine feedback term appears. The posterior of the unseen total u_N is the Track A estimand.
 Q5 Is any exact finite-sample calibration statement available for the cut posterior (beyond first-order)? Not investigated.
 Q6 Growing sieve dimension: deliberately deferred by the project owner's decision 6.

## 10. Reproducibility
 python3 gate7/exact_enumeration.py (seconds); python3 gate7/mc_moments.py (minutes); python3 gate7/posterior_coverage.py 3000 (about 4 min); python3 gate7/superpop_arm.py; python3 gate7/analyze_predictions.py; python3 gate7/replicate_borderline.py (about 7 min). numpy 2.5.3 and scipy 1.18.1 were present; no package was installed. Seeds are in the scripts. Exact-enumeration and Monte Carlo codes are independent implementations (pure-Python rationals vs numpy simulation) of the same closed forms.
Nothing in main, nothing existing was modified; the earlier smoke JSON is preserved.

# 21. Gate 8: prior sensitivity, posterior propriety, boundary behaviour and exact data-space coverage (K=1, plus K=2 pointer)

Date 2026-12-14. No Monte Carlo and no random numbers anywhere. Code: gate8/g8_ws_priors_coverage.py -> g8_ws_priors_coverage_results.json; gate8/g8_ws_independent_checks.py -> g8_ws_independent_checks_results.json; K=2 in docs/20. Labels as in docs/20.
Target throughout: the REALISED unseen total U = N - M (primary). The expected target N(1-theta) and stratum totals are not analysed here (see s8).
Model (K=1): theta~Beta(1,1); data (n,a,b), M=a+b. Procedures: coherent joint, naive joint, cut (theta from validation only), plug-in (theta-hat=(a+1)/(n+2)); definitions in the header of the script. Coverage = repeated-sampling probability, at a FIXED (N,theta) and FIXED prior, that the equal-tailed 95% posterior interval for U covers the true U, summed over the COMPLETE data space (all (a,b) with probability >1e-13; kept mass is reported in the JSON, ≥1-1e-12 in every row).

## 1. Posterior propriety and moments (PROVED from the tail behaviour; tail exponents EXACT-NUMERIC)
Flat prior on N (alpha=beta=1). Weight of N in the posterior:
 joint: ∝ C(N-n,b) B(M+1,N-M+1) ~ N^-(a+1);   naive: ∝ C(N,M) B(a+M+1,n-a+N-M+1) ~ N^-(a+1);   cut: pmf of d=N-n-b is Beta-negative-binomial, ~ d^-(a+2).
Numerical log-log slopes between N=1e5 and 1e6 (n=30, b=10), a=0..4: joint -0.9988,-1.9989,-2.9989,-3.9990,-4.9990; naive -0.9987..-4.9980; cut -1.9988,-2.9989,-3.9989,-4.9989,-5.9990 (predicted -(a+1) and -(a+2)).
Consequences (PROVED from the exponents; this is a Riemann-sum criterion):
| procedure | proper iff | finite mean iff | finite variance iff |
|---|---|---|---|
| joint, naive | a≥1 | a≥2 | a≥3 |
| cut | all a≥0 | a≥1 | a≥2 |
| plug-in | all a (NB tail with fixed theta-hat∈(0,1)) | all a | all a |
Proper priors (Poisson, negative binomial): the likelihood is bounded by 1 and the prior is a probability distribution, so every posterior (joint, naive, plug-in) is proper for every data value, and all moments are finite because the Poisson tail is super-geometric and the NB tail geometric (PROVED: proper prior × bounded likelihood). The cut is proper for the same reason (its theta-part is a Beta posterior; for each theta the N-part is normalisable because the prior is proper and the Binomial factor is positive at N=n+b).
Therefore with a proper prior the a<3 problem of the flat prior does not exist as a propriety/moment problem. It reappears as prior-dominance: for small a the likelihood barely constrains N from above and the posterior approximates the prior (s3).

## 2. Sensitivity of the unseen-total posterior (EXACT-NUMERIC; example n=30, a=12, M=40, so Chapman Uhat=56.8)
Posterior mean / variance of U (95% equal-tailed interval in brackets):
| prior on N | cut | coherent joint | naive joint | plug-in |
|---|---|---|---|---|
| flat | 63.9 / 442 [35,115] | 68.1 / 546 [36,126] | 70.8 / 1004 [27,149] | 60.4 / 104 [42,82] |
| Poisson(80) | 49.8 / 69 [35,67] | 45.7 / 50 [33,60] | 42.9 / 63 [28,59] | 49.7 / 38 [38,62] |
| Poisson(150) | 86.0 / 218 [58,116] | 102.8 / 139 [80,126] | 104.8 / 141 [82,129] | 85.9 / 82 [69,104] |
| Poisson(300) | 170.9 / 796 [116,226] | 248.8 / 297 [216,283] | 250.6 / 296 [217,285] | 170.8 / 174 [145,197] |
| NB(r=2, mean 80) | 62.0 / 380 [34,109] | 61.3 / 343 [34,106] | 59.2 / 551 [24,115] | 58.9 / 98 [41,80] |
| NB(r=2, mean 150) | 63.4 / 416 [35,113] | 65.8 / 449 [36,117] | 66.6 / 764 [27,133] | 60.0 / 102 [42,82] |
| NB(r=10, mean 80) | 59.6 / 281 [34,99] | 56.2 / 205 [34,89] | 52.4 / 298 [24,92] | 57.4 / 77 [41,77] |
Observations (not theorems): (i) Poisson priors are very informative: sd = sqrt(mean) (≈17 at mean 300), so a mis-centred Poisson prior dominates (Poisson(300): joint posterior mean 249 for these data, where the data alone point to N≈97). (ii) The NB(r=2) prior is weakly informative and results stay close to the flat-prior analysis (the joint moves from 68.1 to 65.8/61.3). (iii) The cut is less prior-sensitive than the joint in the mis-centred Poisson cases only in the sense that its mean moves less (171 vs 249 at Poisson(300)); it still moves strongly: the cut uses pi(N) through N|theta. (iv) The plug-in is always narrowest.
Scientific meaning of the priors (stated, not a recommendation): flat = no information about population size, improper, sensitive to the weak-data region; Poisson(λ) = confident prior knowledge that N≈λ±sqrt(λ), appropriate only if such external knowledge exists (e.g., a physically known object count); NB(r,m) = same mean with overdispersion m²/r: weaker, a defensible weakly informative choice; r→∞ recovers Poisson. Choice must be made from external information, not from which gives nicer coverage (see s3: the coverage differences are prior-driven).

## 3. Exact data-space coverage, K=1 (EXACT-NUMERIC; fixed (N,theta); coverage of U; "miss/cover" treats flat-prior improper joint/naive states as non-covering/covering to bound the result)
a<3 and a=0 probabilities (exact binomial): 
| N,n,theta | P(a<3) | P(a=0) |
|---|---|---|
| 300,60,.5 | 1.6e-15 | 8.7e-19 |
| 300,30,.5 | 4.3e-7 | 9.3e-10 |
| 300,60,.1 | 0.053 | 0.0018 |
| 300,60,.05 | 0.417 | 0.046 |
| 100,90,.5 | 3e-24 | 8e-28 |
Coverage of U (cut / joint / naive / plug-in):
| config | flat (improper states = miss) | flat (improper = cover) | Poisson(300) | NB(2,300) | NB(2,150) |
|---|---|---|---|---|---|
| 300,60,.5 | .9533/.9481/.9823/.6381 | same | .9681/1.000/1.000/.7812 | .9535/.9538/.9871/.6348 | .9533/.9549/.9835/.6373 |
| 300,30,.5 | .9529/.9453/.9658/.4934 | joint .9453, naive .9658 | .9625/1.000/1.000/.6367 | .9530/.9607/.9780/.4936 | .9528/.9572/.9711/.4931 |
| 300,60,.1 | .9531/.9359/.9706/.6317 | joint .9377, naive .9724 | .9979/1.000/1.000/.9821 | .9501/.9741/.9939/.6395 | .9411/.9376/.9624/.6260 |
| 300,60,.05 | .9552/.9186/.9435/.6466 | joint .9646, naive .9895 | .9998/1.000/1.000/.9969 | .9497/.9764/.9956/.6559 | .9339/.9199/.9510/.6326 |
| 100,90,.5 | .9668/.9644/1.000/.9565 | same | .0027/0/0/.0003 | .9668/.9647/1.000/.9559 | .9668/.9638/1.000/.9565 |
Poisson(150) with true N=300: coverage ≈0 for all procedures at every θ except N=100 (0.749/0.605/0/0.680 for cut/joint/naive/plug-in at 100,90,.5 where 150 is nearer 100): a confident, wrong prior destroys frequentist coverage, as it should.
Readings (OBSERVED at these configurations; no theorem):
 (a) The cut remains close to 0.95 under the flat and NB priors across all θ, including θ=.05 (0.955, 0.950, 0.934): it is proper for every a so no data are discarded.
 (b) The coherent joint's coverage is prior- and boundary-sensitive: it falls below 0.95 as a↓0 under the flat prior (0.9359 at θ=.1, 0.9186 or 0.9646 at θ=.05 depending on how the improper a=0 states are counted - mass 0.046).
 (c) The naive joint is conservative in the bulk and close to nominal or below in the weak-data corner.
 (d) The plug-in under-covers at small f.
 (e) Poisson(300) gives coverage 1.000 for joint/naive: not a virtue; it reflects that the prior is concentrated at the truth (conditional on N=300 exactly the prior mean).
IMPORTANT CORRECTION TO docs/18 s5. docs/18 reported (300,60,.1) coverage 0.967/0.972/0.9945/0.632 for cut/joint/naive/plug "conditional on a≥3". An independent run of the new code reproduces those figures exactly when restricted to a≥3 (cut .967, joint .972, naive .9945), so the numbers were right, but they are not marginal coverage. Over the complete data space the cut coverage is 0.9531 and the joint (a=0 improper states counted as misses) 0.9359. Conditional on a<3 the cut covers 0.705. docs/18 flagged the exclusion; this document supersedes its use for any statement about overall coverage.

## 4. Behaviour at the lower boundary N≥M (EXACT-NUMERIC)
Posterior mass of the joint at U = n-a (i.e. N=n+b, no unobserved unretained units), n=30, b=20: flat 7e-17 (a=0), 9e-15, 2e-13, 2e-12, 1e-10 (a=5); Poisson(300) ≤1e-78; NB(2,300) 2e-15..8e-11. So for these data the boundary is negligible under every prior; the boundary only matters when a is close to n and b is small (a≈n, all validated units retained) — NOT computed here (UNRESOLVED).
Truncation diagnostic for the flat prior: the mass of the last 1% of the (finite) N grid for a=0 is 1.8e-3, a=1 2e-5, a=2 5e-8 (a≥3 ≤5e-11): the a=0 row is not a legitimate proper posterior anyway; a=1, 2 intervals are determined to the tail accuracy shown.

## 5. Independent verification of the machinery (WS7)
(i) Quadrature for the proper-prior cut (θ grid ±10 sd, 81 nodes, per-θ normalisation) versus the closed-form Beta-negative-binomial cut (flat prior): mean 63.916666666667 vs 63.916666666667 and variance 442.12184343 vs 442.12184343 (agreement to 1e-12). [An earlier version of this check returned NaN because its θ grid was not clipped to (0,1); the proper-prior code path clips, the check was corrected and rerun.]
(ii) Second computational route for the joint posterior (θ-grid sum with 4000 midpoint nodes, no Beta functions) versus the Beta closed form: max relative difference 5.2e-6 (Poisson(12) prior, n=6, all (a,b)).
(iii) Bayes-average coverage identity: with proper prior Poisson(12), n=6, θ~U(0,1), the prior-predictive coverage of the joint's 95% equal-tailed interval equals the prior-predictive expectation of posterior interval mass and must be ≥0.95: 0.9806 (≥0.95 ✓.). Total prior-predictive mass 0.97966 = P(Poisson(12)≥6) ✓ (an integer-overflow bug in the first version of this check, 12**N with a NumPy integer, gave 0.925; it was fixed and the corrected value agrees with the exact Poisson probability).
(iv) Cross-implementation: coverage conditional on a≥3 at (300,60,.1) from the new code equals docs/18's numbers to 4 decimals.
Independently checked: closed-form joint/naive/cut pmfs (grid route, exact Fractions in docs/20); coverage sums were produced by one implementation each (the K=1 coverage by two implementations only at the a≥3 point above).

## 6. Consequences for the three modular approaches (what the exact results support)
 - A flat prior on N gives an improper joint/naive posterior for a=0 and no finite mean for a≤1: any simulation design must either use a proper prior or specify the rule for such data in advance; silent exclusion changes the reported coverage materially (s3).
 - The cut posterior for U is proper for all data under a flat prior and its coverage at the nine+ configurations here stays near 0.95; this is an observation, not a theorem.
 - Under informative Poisson priors the three modular approaches are dominated by the prior unless the prior is accurate; coverage then measures prior accuracy.
## 7. What the exact results do not establish
No large-N or asymptotic statement; no claim about prior choice; K=1 only here (K=2 in docs/20 uses a uniform prior on N1); heterogeneity (docs/18 s6: invariance of the realised-target coverage under a flat prior) was not re-run for proper priors (with an informative prior on N the factor P(M|N) is used and the invariance need not hold: UNRESOLVED).
## 8. Not done
Posterior/coverage for the expected target N(1-theta) (requires the joint posterior of (N,theta) and a continuous-target interval rule); stratum-specific totals under proper priors; boundary a≈n; NB priors with other r.

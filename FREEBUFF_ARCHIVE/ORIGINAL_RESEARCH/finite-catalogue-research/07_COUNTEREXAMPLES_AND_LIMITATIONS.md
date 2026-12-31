# 07 — Counterexamples, Boundary Cases and Limitations

**Date:** 2026-12-26.  
**Evidence:** statements in `05`; proofs in `06`; simulation tables in `10`; files under `results/`.

This document lists the ways the mission's stated claims can fail. It separates (i) genuine counterexamples to a claim, (ii) boundary cases where a condition is violated, and (iii) limitations of what this programme could verify.

---

## 1. Summary table

| # | Claim / condition | Counterexample or boundary case | Consequence | Evidence |
|---|---|---|---|---|
| 1 | Diagonal correction is design-unbiased | One-stage cluster SRS with clusters of size \(m=4\), constant influence within cluster, sampling fraction \(\pi=0.5\) | Diagonal formula estimates one quarter of the true linearised variance; coverage drops to \(0.848\) instead of \(0.95\) | Proof §6.3; Experiment E: ratio \(0.249\), coverage \(0.848\) vs \(0.952\) |
| 2 | Diagonal correction is exact for fixed-size sampling | Stratified fixed-size SRS, 4 strata, \(\pi=0.4\) | Diagonal formula uses the pooled SRS formula and overestimates by a factor \(3.53\); coverage \(0.976\) (conservative, not wrong direction) | Experiment E; stratum-specific estimator gives \(0.950\) |
| 3 | Diagonal formula is unbiased for fixed-size SRS | Simple random sample without replacement | Ratio is \((N-1)/N\), not 1; unbiased only asymptotically | Proof §6.3 |
| 4 | Raw catalogue is adequate | Unequal selection probability \(\pi(z)\in[0.1,0.7]\) | Raw catalogue is design-biased: mean \(\hat H=79.66\) against \(H_0=70\); zero coverage | Experiment D |
| 5 | Constant-\(\pi\) variance formula is adequate under unequal \(\pi\) | Same unequal-\(\pi\) design, Hájek point estimator with constant-\(\pi\) variance | Variance estimate \(0.611\) vs correct \(0.731\); modest effect here, not exact | Experiment D |
| 6 | Estimated inclusion probabilities can be treated as known | Validation sample fitted with a working logistic selection model that differs from the true curve | Bias \(0.65\) in \(\hat H\) from selection-model misspecification; coverage still \(0.950\) but interval is centred wrong | Experiment D |
| 7 | Design-based formula with FPC applies to superpopulation target | i.i.d. parent, Bernoulli catalogue, i.i.d. events | FPC version estimates \(0.637\) instead of \(1.061\) catalogue variance; coverage \(0.934\) vs \(0.950\) without FPC; empirical variance \(2.428\) matches \(1.395+1.061=2.456\) | Experiment B2 (R=4000) |
| 8 | Variance correction removes all error | Bright magnitude cut \(m_{\rm app}<20.5\) in the mass-weighted mock | Bias \(-46.7\); coverage 0; variance correction cannot remove bias | Experiment H |
| 9 | Linearised correction works in realistic finite samples | Mass-weighted mock with effective weight sample size \(\approx47\) | Hájek design reduces bias from \(-24.7\) to \(-2.8\) but coverage is only \(0.698\); true empirical variance \(107.2\) vs mean estimated \(41.1\) | Experiment H; diagnostic `code/diag_H.py` |
| 10 | Identification and smoothness | Flat or weakly curved score, \(J=0\); or a zero-mass bin \(q_k=0\) | Root may be non-unique or cube-root rate; \(C^2\) expansion fails; empty bins break the interior-simplex assumption | §4–5 below |
| 11 | Event CLT under heavy tails / low effective sample | Few events or extreme weight variation | Wald coverage can be far below nominal even with a correct first-order formula | Experiment H; §6 below |
| 12 | Fixed-catalogue limit with \(n_e\to\infty\) truly tests persistence | If \(N\) also grows, \(H^*(\hat P_N)\to H_0\) | The random limit disappears; persistence is a fixed-\(N\) statement (Theorem 2) | Experiments A and B |

---

## 2. Counterexample 1 — Clustered sampling

**Set-up.** \(M=400\) clusters of size \(m=4\), \(N=1600\). Each cluster has a single bin label (constant influence within cluster), with labels balanced over the \(K=32\) bins. Draw an SRS of \(m_c=200\) clusters (\(\pi=0.5\)). Estimate \(H\) with a raw bin histogram, then compare the diagonal formula (5.15) with the design-correct cluster formula.

**Analytic result (Proposition 5.1).** For constant influence within cluster and cluster-mean influence centred,
\[
\frac{\mathbb E[\widehat V_{\rm diag}]}{V_{\rm cat}}
\approx \frac{1}{m}.
\]
The diagonal formula treats the \(m\) selected units in a cluster as independent Bernoulli draws; but they are selected together, so the true variance is about \(m\) times larger.

**Numerical result (Experiment E).** Mean diagonal estimate \(0.428\), mean correct estimate \(1.721\), ratio \(0.249\approx1/4\). Empirical \(\operatorname{Var}(\hat H)=3.455\) versus \(\mathbb E[\widehat V_{\rm event}]+\mathbb E[V_{\rm corr}]=1.454+1.721=3.175\) (difference \(0.28\), about 1.3 Monte Carlo SE of the variance). Coverage: diagonal \(0.848\) (MCSE \(0.016\)), correct \(0.952\) (MCSE \(0.010\)).

**Why this is a genuine counterexample.** The diagonal formula is not merely slightly biased. It is off by a factor that grows with cluster size. Any dark-siren catalogue built from sky blocks, survey tiles or correlated selection fields falls outside the formula's validity conditions.

**Correct alternative.** Joint inclusion probabilities with (5.17), cluster-total linearisation, or a design-consistent bootstrap (Rao–Wu 1988; Sitter 1997). Optionally, account for within-cluster correlation using design effect.

---

## 3. Counterexample 2 — Stratified fixed-size sampling

**Set-up.** Four strata by redshift bin quartile, \(N_h=400\) per stratum, \(n_h=160\) fixed per stratum (\(\pi=0.4\)); independent across strata. Diagonal formula uses the pooled constant-\(\pi\) expression.

**Result (Experiment E).** Mean diagonal estimate \(0.621\), mean stratum-correct estimate \(0.176\), ratio \(3.53\). Empirical variance \(1.444\) versus \(1.342+0.176=1.518\). Coverage: diagonal \(0.976\) (MCSE \(0.007\)), correct \(0.950\) (MCSE \(0.010\)).

**Interpretation.** Here the diagonal formula is conservative rather than anti-conservative, because stratified sampling has lower variance than SRS and the formula ignores the stratum gains. Conservative intervals are not a distributional failure, but they are wrong and lose efficiency; the mission's claim of design-unbiasedness is still false. The correct estimator is stratum-specific:
\[
\widehat V_{\rm strat}=\frac{1}{N^2}\sum_{h=1}^H N_h^2(1-f_h)\frac{s_h^2}{n_h}.
\]

---

## 4. Counterexample 3 — Fixed-size SRS has no exact unbiased diagonal formula

For SRS without replacement, \(\Delta_{ij}=-\pi(1-\pi)/(N-1)\), so the diagonal formula (5.15) omits a nonzero negative covariance term. With zero-mean influence the exact ratio is
\[
\frac{\mathbb E[\widehat V_{\rm diag}]}{V_{\rm cat}}=\frac{N-1}{N}.
\]
This is a small \(O(1/N)\) under-estimate, negligible at large \(N\), but it shows that exact design-unbiasedness holds under Bernoulli sampling, not under fixed-size sampling. The statement "the correction is design-unbiased" is therefore incomplete without the design assumption.

---

## 5. Counterexample 4 — Unequal \(\pi\), raw catalogue and estimated \(\pi\)

**Raw catalogue bias.** In Experiment D, \(\pi(z)=0.10+0.60\,\mathrm{expit}((z-0.14)/0.045)\) is known and Bernoulli sampling is used. The raw histogram is the selected-population law, not \(P_N\). Mean \(\hat H=79.66\) (bias \(+9.66\)); empirical variance \(2.65\); coverage 0 for both event-only and raw-plus-diagonal intervals. No variance correction can fix this bias. The Hájek estimator removes the first-order bias (mean \(70.175\), bias \(0.175\)).

**Constant-\(\pi\) variance.** Using the constant-\(\pi\) variance formula with Hájek weights gives mean \(0.611\) vs the correct known-\(\pi\) formula \(0.731\). Coverage is \(0.954\) by accident of an overestimated event variance in this configuration; the variance component itself is wrong by about 16%.

**Estimated inclusion probabilities.** A validation sample of \(n_v=6000\) from the parent is used to fit a working logistic model \(\pi(z;\beta)\). The true curve is not logistic, so the fitted weights are slightly wrong. Mean \(\hat H=70.653\) (bias \(0.653\)); coverage \(0.950\) (MCSE \(0.010\)). This is a misspecification bias, not a variance error: the interval is slightly off-centre. Valid inference with estimated \(\pi\) needs (i) a correct or flexible selection model, and (ii) a validation-variance component that this experiment does not separately add (with \(n_v=6000\) its effect is small).

---

## 6. Counterexample 5 — Wrong finite-population correction under superpopulation target

Experiment B2 (R=4000, N=1600, \(n_e=800\), \(\pi=0.4\)) draws \(W_i\stackrel{\rm iid}{\sim}P_0\) and then Bernoulli catalogue inclusion. The target is the superpopulation \(H_0\), so parent variability \((1/\pi)\operatorname{Var}_{P_0}(\phi)/N\) must be counted. The FPC version assumes a fixed parent and drops that term.

| Quantity | Value |
|---|---|
| Empirical \(\operatorname{Var}(\hat H)\) | 2.428 |
| Mean event variance | 1.395 |
| Mean catalogue variance with FPC | 0.637 |
| Mean catalogue variance without FPC | 1.061 |
| Sum, FPC / empirical | 2.032 / 2.428 = 0.837 |
| Sum, no FPC / empirical | 2.456 / 2.428 = 1.012 |
| Coverage with FPC | 0.9343 (MCSE 0.0039) |
| Coverage without FPC | 0.9505 (MCSE 0.0034) |

The design-based formula with the FPC understates variance by about 16% and loses 1.6 percentage points of coverage. This is a genuine target mismatch: one must know whether inference is about a fixed finite population or a superpopulation. The mission's correction is not universally valid.

---

## 7. Counterexample 6 — Misspecification and heavy weights in the realistic mock

The synthetic realistic mock (Experiment H) has magnitude and sky selection, clustering of sky positions, mass-weighted host probabilities, and distance noise \(s_{\rm rel}=0.2\) (\(N=4000\), \(n_e=600\), R=400).

- **Naive raw mass-weighted catalogue:** bias \(-24.70\), RMSE \(25.12\), coverage \(0.0025\) (effectively zero). Magnitude selection makes faint/low-mass hosts under-represented.
- **Bright cut \(m_{\rm app}<20.5\):** bias \(-46.68\), coverage 0. Cut-induced host-distribution bias dominates.
- **Hájek design-based correction:** bias \(-2.76\), RMSE \(10.70\), empirical variance \(107.15\), mean estimated variance \(41.1\), coverage \(0.6975\) (MCSE \(0.0230\)).

Diagnostic (`code/diag_H.py`): the effective sample size of the mass weights is only \(47.3\); the true mass histogram gives \(H^*(h)=70.002\); the oracle linearised catalogue variance for mass-weighted Hájek is \(17.81\) (SE \(4.22\)); the mean plug-in \(V_{\rm cat}\) is \(34.96\). Heavy weight variation and a small effective sample make the first-order linearisation and normal approximation unreliable. The design correction is therefore a large improvement in bias, but it does not restore nominal coverage in this finite, heavy-tailed mock. This is a limitation of finite-sample asymptotics, not a refutation of Theorem 4 (which assumes a design CLT), and it is an important negative result for the mission's claim that a design-based correction solves the problem in realistic conditions.

---

## 8. Counterexample 7 — Non-identification and weak identification

Theorems 1–5 need a unique root and nonzero \(J\). Two failures:

1. **Flat score.** Suppose the analyst's likelihood does not use \(H\) (for example, a model in which the event score is a function of redshift alone and not of distance). Then \(\psi\equiv0\), \(J=0\), every \(H\) is a root, and \(\hat H\) is arbitrary. The variance formulas divide by \(J\) and are undefined.
2. **Weak identification.** Let \(\psi(D;H,P)=(H-\mu(P))^3\). The unique root is \(H^*(P)=\mu(P)\), but \(J=0\) at the root. The estimator has cube-root asymptotics: \(\hat H-H^*=O_p(n_e^{-1/3})\), not \(n_e^{-1/2}\); the Wald variance \(I^{-2}\operatorname{Var}(\psi)/n_e\) is infinite or misleading. The mission's dark-siren likelihood with \(s_{\rm rel}>0\) and non-degenerate bins does not hit \(J=0\) on the interior, but with a near-flat mixture likelihood (very small \(s_{\rm rel}\) relative to bin spacing, or few events in far bins) the finite-sample curvature can be small; then the linearisation and Wald interval are poor. Experiment G shows the linearisation is close at moderate \(N\); no claim is made for near-flat likelihoods.

**Boundary of the simplex.** If a bin has zero true mass \(q_k=0\), then \(q\mapsto H^*(q)\) is not \(C^2\) at that point (the log in the mixture is singular), and Theorem 5's quadratic remainder does not apply. We encountered this in a preliminary cluster design with 50 clusters of size 32 and 20 sampled clusters: many of the 32 bins were empty in most replicates, the selected histogram lay on the boundary, and the covariance between empirical and linearised variance failed. The final Experiment E balances cluster labels over bins and uses \(M=400\), which restores interiority with probability close to one. This diagnostic is a practical warning for real catalogues: **empty or nearly empty redshift bins break the smooth plug-in theory**. Practitioners should aggregate bins so that every bin has enough selected galaxies, or use a smoothed/continuous catalogue model.

---

## 9. Further boundary cases

- **\(\pi=1\):** catalogue variance is exactly zero; the persistence claim is empty (Experiment C: coverage event = design = 0.945 at \(\pi=1\)).
- **\(\pi\to0\):** variance grows as \(1/(\pi N)\); the design CLT requires \(\pi N\to\infty\). With small \(\pi N\), coverage degrades (Experiment C at \(\pi=0.1\): event coverage 0.731, design 0.949).
- **Fixed \(N\) and \(n_e\to\infty\):** event coverage tends to zero because catalogue uncertainty does not shrink (Experiment A: event coverage \(0.935\to0.807\) as \(n_e\) goes from 100 to 3000; design coverage stays \(0.95\)).
- **Both \(N,n_e\to\infty\):** persistence disappears; the relative rate decides dominance (Experiment B).
- **Cluster size \(m=1\):** clustering vanishes and the formula reduces to Bernoulli/SRS; the counterexample needs \(m>1\).
- **Known total \(N\):** using known \(N\) vs \(\hat N\) changes exact unbiasedness by \(O(1/N)\); both are consistent.

---

## 10. Limitations of this programme

1. **No real data.** No real galaxy catalogue, no real GW event likelihood, no real posterior pipeline was used. All validation is synthetic. No observed \(H_0\) measurement is claimed.
2. **Validation-sample uncertainty** was not simulated with a joint two-phase CLT; the validation experiment uses a large \(n_v\) and a working logistic model. The linearised decomposition in `02` §6 is a definition, not a proved theorem here.
3. **Spatial dependence** beyond one-stage clustering was not simulated. The realistic mock uses independent Bernoulli inclusion conditional on sky position and magnitude, not a spatial dependence field.
4. **No non-smooth estimation theory.** Empty bins, near-flat likelihood and boundary parameters are flagged but not given a full rate theory.
5. **Misspecification** is illustrated, not bounded. There is no general theorem on the size of the bias from a wrong host prior or wrong noise model.
6. **Monte Carlo precision.** Some variance ratios in Experiment G have MCSE around 0.06, so small nonlinear effects are not resolved; the experiments are consistent with the stated \(O(N^{-1}+n_e^{-1})\) rates but do not pin down constants.
7. **Novelty.** None of the counterexamples or theorems is new statistics; see `03` and `04`.

---

## 11. Consequences for the mission claims

| Mission claim | Assessment after counterexamples |
|---|---|
| "Thinning noise does not average out" with fixed catalogue | **True**, but only with fixed \(N\) and nondegenerate influence; see Corollary 1.1 |
| "Design-based correction is design-unbiased" | **Only under independent Bernoulli sampling with known \(\pi\) and known influence.** False for fixed-size, stratified (biased though conservative), clustered, and estimated-\(\pi\) designs; wrong target under superpopulation |
| "Improved/calibrated estimator needed" | **True for dependent designs and estimated \(\pi\)**, but the improvement is standard survey methodology, not a new method |
| "Phenomenon matters under realistic astronomical conditions" | **Illustrated only in a synthetic mock**; the mock also shows the asymptotic correction can fail at realistic finite \(N\) with heavy weights (coverage \(0.70\)) |
| "The correction is novel" | **Not supported** |

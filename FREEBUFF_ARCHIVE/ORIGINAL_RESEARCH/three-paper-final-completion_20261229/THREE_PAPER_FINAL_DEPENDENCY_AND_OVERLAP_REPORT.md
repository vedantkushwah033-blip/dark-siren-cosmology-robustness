# Three-Paper Final Dependency and Overlap Report

Date: 2026-12-29. Purpose: reconcile the shared mathematics, simulations, dependency structure and originality claims across Paper 1, Paper 2 and Paper 3. This report uses the preserved evidence in `three-paper-final-completion_20261229/research_materials/` and the earlier mission directories. No new simulation is reported here.

## 1. Summary judgment

The three papers share a conceptual architecture, not a single simulation engine or a single theorem. The original `P1 -> P3 -> P2` dependency order remains useful as a description of the modelling sequence:

1. **P1** asks how a realised incomplete catalogue changes uncertainty at known constant inclusion probability.
2. **P3** asks what the nonlinear selected likelihood estimates when inclusion probabilities are estimated or misspecified and overlap is weak.
3. **P2** asks how finite-validation uncertainty propagates through joint and cut Bayesian posteriors.

This order is **not** a chain in which P3 and P2 inherit a validated P1 method. P1 does not provide a validated cluster correction. P3 finds a standard pseudo-true distortion and weak-overlap failure. P2 finds standard modular-Bayes behaviour. The dependency is therefore conceptual and comparative, not cumulative theorem-building.

## 2. Shared mathematics

| result | primary owner | also used by | status | rule for reporting |
|---|---|---|---|---|
| Weighted score-root estimator for dark-siren `H0` | P1 | P3 | standard estimating-equation application; first-order catalogue/event variance | report once as P1's synthetic benchmark; P3 cites it as model background, not as an independent discovery |
| Variance decomposition into event, catalogue and validation terms | P1 | P2, P3 | standard survey-sampling/two-step expansion | P1 owns catalogue thinning; P2 owns validation propagation; P3 owns nonlinear pseudo-target distortion |
| Crossover `n_e^*(N_p)` between event and catalogue variance | P1 | none | first-order approximation; no rigorous remainder theorem | do not present as a theorem or as validated under clustering |
| HT/Hájek weighted-mean formulas and positivity | P3 | P1 background | classical survey sampling | not P1 novelty; not a Paper 3 theorem |
| Degree-zero weight homogeneity of HT/Hájek | P3 | none | elementary algebra | no new contribution claim |
| Nonlinear selected-likelihood score with detection normalisation | P3 | P1/P2 model background | explicit application of standard M-estimation | P3 owns the score; the limit theorem is conditional |
| Pseudo-true parameter `H0*(f_w)` under misspecification | P3 | P2 (conceptually) | standard pseudo-true theory applied to dark sirens | P1's `H*(q)` is a related toy object, not a duplicate derivation |
| Joint/cut posterior ratio `p(E|theta)/p(E|V)` | P2 | P3 conceptually | exact modular-Bayes algebra under conditional independence | P2 owns the identity; do not claim a new cut posterior |
| Exact count-model finite-sample coverage tables | P2 | none | exact deterministic computation | P2-specific verification, not a general theorem |
| Laplace approximation and regularity conditions | P2 | P1/P3 asymptotics | standard conditional Laplace result | no new Laplace theorem |
| Weak-overlap moment threshold and failure probabilities | P3 | P1 background | standard positivity/IPW calculation and exact empty-cell formula | P3-owned numerical/theoretical illustration |

**Boundary rule.** A result is assigned to the paper that states the estimand and carries the primary evidence. The other papers may cite it only as shared model structure or background. The same result is never counted as an independent discovery in two papers.

## 3. Shared simulations and data ownership

There is **no single shared simulation engine** across the three papers. The related Gaussian-distance dark-siren idea appears in P1 and P3, but the data-generating mechanisms, estimands and implementations differ.

| simulation or dataset | owner | question answered | used by other papers? | independent validation status |
|---|---|---|---|---|
| P1 Stage IV/V/VI and new small-`N`, allocation and cluster runs | P1 | finite-catalogue scaling, crossing, clustered variance and synthetic stress tests | P3 uses the general weighted-host model only; no shared rows | new cluster and small-`N` runs reuse the verified P1 core; Stage III was the independent implementation check |
| P2 Tier 0 D-A/D-B exact count tables | P2 | exact finite-sample joint/cut/plug-in coverage | none | Tier 0 anchors reproduced to about `1e-15` by new code |
| P2 four-cell logistic quadrature/MCMC/SMC/bridge run | P2 | numerical convergence and misspecification cells | none | independent methods compared on identical data |
| P3 S0–S5 pseudo-target grid | P3 | nonlinear target under selection misspecification | none | independent high-resolution recomputation agrees to about `0.0015` |
| P3 four-stratum weak-overlap design and new continuous power-law run | P3 | empty-stratum failure, infinite moments, trimming and ESS | none | exact empty-cell formula matches Monte Carlo; continuous study is a new design |
| SDSS DR18 test rows | P1 feasibility only | confirms catalogue query access | none | not observational validation; GWOSC/sky-map/host pipeline is absent |

No one simulation is counted as two independent validations. The P2 multi-method comparison validates numerical integration, not a second independent dataset. The P3 independent pseudo-target recomputation validates quadrature implementation, not the missing original Paper 3 output.

## 4. Dependency and duplication assessment

### 4.1 P1 to P3

P3 uses the same broad idea of inverse-inclusion weighting for a host catalogue and a Gaussian-distance selected likelihood. It does not import P1's Stage IV/V/VI simulation rows or P1's crossing result. P1's known-constant-`pi` thinning-noise question is different from P3's estimated/misspecified `pi(z)` and detection-normalised pseudo-target question.

**Duplicate risk:** stating in both papers that catalogue incompleteness creates uncertainty and bias. **Resolution:** P1 owns finite-catalogue variance and design performance; P3 owns the nonlinear target limit and weak overlap. Neither claims that "incompleteness matters" as a new discovery.

### 4.2 P3 to P2

P2 uses a validation module to estimate an inclusion parameter that feeds an event module. P3 studies the same structural issue in a frequentist estimating-equation setting, with a nonlinear selected likelihood and a pseudo-true target. P2 studies the joint-versus-cut posterior in exact count models and low-dimensional logistic validation models.

**Duplicate risk:** presenting estimated-weight uncertainty propagation as a new contribution in both. **Resolution:** it is standard two-step/design-based uncertainty propagation. P2 owns the exact joint/cut Bayes identity and coverage tables; P3 owns the limiting-score and pseudo-target analysis. The newly located Heng, Shen and Guo (2026) preprint directly targets propensity-score propagation and reduces the novelty space for both.

### 4.3 P1 to P2

P1 treats catalogue thinning with known or oracle weights and no Bayesian validation posterior. P2 treats a finite validation sample with a joint or cut Bayesian posterior. The shared event/catalogue/validation variance language is conceptual; the estimands and posterior objects differ.

**Duplicate risk:** counting P1's synthetic event/catalogue decomposition as evidence for P2's posterior calibration. **Resolution:** P2's evidence is exact count computation and logistic posterior comparison; P1 is not used as a Bayesian calibration proof.

### 4.4 Does the original dependency structure remain valid?

**Partly.** The modelling order P1 -> P3 -> P2 remains a clear narrative order. The stronger claim that P1 produces a validated estimator on which P3 and P2 build does **not** stand: P1 has no reliable clustered variance estimator, P3 has no new theorem, and P2 has no original-theory result. The programme cannot be presented as three linked novel papers. At most it is a set of related verification and negative/qualifying studies.

## 5. Final originality matrix

Classification keys: **E** = established by prior literature; **A** = standard application of existing theory; **N-A** = new application-specific formulation or diagnostic; **N-U** = new numerical finding; **N-M** = new methodological contribution; **N-T** = new theorem; **U** = unsupported or disproved as stated.

| paper | proposed or investigated contribution | classification | exact evidence and reference | consequence |
|---|---|---|---|---|
| P1 | First-order catalogue variance scales as `1/N_p`; catalogue/event crossing | A | standard survey linearisation and estimating-equation theory; Stage IV slopes and new scan | useful applied approximation, not new theorem |
| P1 | `N_p=400` intrinsic negative bias | U | new fixed-quota `-0.80` vs multinomial `+0.23`; oscillation with `N mod K` | withdraw as a robust general claim |
| P1 | Cluster variance correction for nonlinear pipeline | U | Stage V and higher-replicate recheck: no method stable across `m`; whole-block understates by about half; jackknife varies `0.892–1.092` | negative result, no validated method |
| P1 | Realistic synthetic stress tests | N-U | Stage VI spatial, magnitude, photo-z and combined cells; all synthetic | documents failure regimes; not observational validation |
| P1 | Direct prior art already studies catalogue realisations and completeness | E | Kalomenopoulos et al. (2026), Borghi et al. (2026), VanWyngarden et al. (2026), Dalang and Baker (2024), full texts or published abstracts inspected as recorded | limits broad novelty claim |
| P2 | Exact joint/cut ratio under conditional independence | A | direct Bayes factorisation; Plummer (2015), Pompe et al. (2026) | no new cut construction |
| P2 | Cut and joint differ under misspecification | A | Gaussian counterexample; standard pseudo-true theory (White 1982; Kleijn and van der Vaart 2012) | illustrative, not new phenomenon |
| P2 | Conditional Laplace approximation and regularity conditions | A | standard Laplace/BvM theory; Frazier and Nott (2023) and Pompe et al. (2026) | no new theorem |
| P2 | Exact D-A/D-B count coverage and four-cell logistic convergence | N-U | new exact and multi-method computations; proper-prior anchors reproduced to `1e-15` | verification/reproducibility value |
| P2 | General validation-uncertainty propagation as novel method | U | standard two-step theory; Heng, Shen and Guo (2026) abstract indicates direct related framework | withdraw novelty claim |
| P3 | Nonlinear selected score with detection normalisation | N-A | explicit score derived from actual selected likelihood in audit model | useful applied formulation |
| P3 | Limiting target `H0*(f_w)` under high-level assumptions | A | standard extremum theorem (Newey and McFadden 1994; van der Vaart 1998) | conditional application, not new theorem |
| P3 | Mean-preserving distribution perturbation changes pseudo-target | N-U | audit counterexample `+0.086` at `eps=0.8` | useful diagnostic, not general theorem |
| P3 | Power-law infinite HT variance for `alpha >= 1` | E | elementary integral; standard positivity/IPW result | not new |
| P3 | Empty-stratum failure and trimming target change | E/A + N-U | exact empty-cell formula and new continuous study; Crump et al. (2009), Ma and Wang (2020) | standard phenomenon with new numerical illustration |
| P3 | New doubly robust theorem for dark-siren likelihood | U | no new theorem found; standard AIPW requires one correct model and positivity | withdraw; do not transfer scalar ATE results without proof |
| P3 | Original `75/4000` weak-overlap result | U (unverifiable) | original files missing; new design gives `81/4000` with exact `0.01789` | do not cite as reproduced |
| all | Retained within-paper convergence and regression findings | E/A | Clopper–Pearson observations, Laplace, two-step, positivity | integrity checks, not standalone novelty |

## 6. Final programme-level overlap decision

The programme has **one acceptable framing for retained material**: a transparent, applied verification and negative/qualifying study of selection and uncertainty in dark-siren catalogue inference. It does **not** have three independent original-theory papers. The final publication strategy therefore does not force three submissions; it identifies the narrow routes that remain only after external review and, for any empirical paper, real-data validation.

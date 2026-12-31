# Paper 2 Final Completion and Contribution Assessment

Date: 2026-12-29. Scope: finite-validation uncertainty and Bayesian propagation for the existing two-module dark-siren model. This report completes the requested mathematical, computational, literature and verification work. It does not replace the old Paper 2 files or claim a new theorem by renaming standard results. Paths beginning `code/` or `results/` refer to `research_materials/` in this final package.

## 0. Mission map

**Original research question.** When inclusion probabilities are estimated from a finite validation sample, how should validation uncertainty propagate into dark-siren inference, and how do joint and cut posteriors behave under correct specification and misspecification?

**Work already completed before the finalisation pass.** The two-module count-model setup, D-A independent-validation and D-B same-frame designs, Tier 0 exact deterministic verification, finite-population overlap calculations, and pre-simulation prior and coverage checks. These are preserved in the modular-calibration worktree and were not repeated.

**New work completed in this mission.** Exact derivation of the joint/cut ratio; a Gaussian misspecification counterexample; a conditional Laplace argument with regularity and failure cases; an independent exact count-model scan and proper-prior anchors; a four-cell logistic comparison using Gauss-Hermite quadrature, dense grid, MCMC, tempered SMC, bridge sampling and importance sampling; and a validation-size scan. No original theorem resulted.

**Reading guide.** Sections 2–4 give the mathematics and misspecification result. Sections 5–7 give the definitions, exact count checks and numerical convergence. Sections 8A–8B give the detailed literature comparison and contribution classification.

## 1. Final decision

**NO-GO for an original-theory Paper 2.** The joint/cut relationship is an exact modular-Bayes identity, the misspecification example is a standard pseudo-true counterexample, the Laplace result is standard, and the exact verification supports calibration of the existing model rather than a new method. A narrower applied/verification note may be possible, but that is not the existing Paper 2 contribution.

## 2. Exact relationship between joint and cut posteriors

Let `V` be validation data, `E` event data, `theta` the selection/inclusion parameter and `h` the target parameter (for example `H0`). The joint posterior is

```
p_J(theta,h | V,E) ∝ p(theta) p(h) p(V | theta) p(E | theta,h).
```

The cut posterior replaces the feedback term by the validation-only marginal:

```
p_C(theta,h | V,E) = p(theta | V) p(h | E,theta),
p(theta | V) ∝ p(theta) p(V | theta).
```

When `E` is conditionally independent of `V` given `theta`, and `p(E|theta,h)` is a proper conditional density,

```
p(theta | V,E) = p(theta | V) p(E | theta) / p(E | V),
p(E | V) = integral p(E | theta) p(theta | V) dtheta.
```

Therefore

```
p_J(theta,h | V,E) / p_C(theta,h | V,E) = p(E | theta) / p(E | V).
```

The ratio depends on `theta` only, not on `h`. Hence:

1. `h | theta, V,E` is the same in the joint and cut models.
2. The only difference is the marginal tilt of `theta` by the event evidence `p(E|theta)`.
3. Cut is exact for `theta` if `p(E|theta)` is constant in `theta`, or if the event module contains no information about `theta` at the relevant order. In the D-A count model with scale-invariant `N` prior and no detection normalisation, the event likelihood in `theta` is constant (`L_c(theta) ∝ 1/c`), so joint and cut coincide exactly. This explains the numerical equality in that special case; it is not a general identity.
4. With a proper prior or a feedback-dependent detection term, `p(E|theta)` generally varies and joint differs from cut.

Tier 0 already verified the exact D-A and D-B count-model posteriors. New exact count checks (`results/paper2_count_exact.json`) reproduce the proper-prior anchors to about `1e-15` and reproduce the D-A cut/plugin validation-size trend.

## 3. Misspecification relationship and counterexample

Under misspecification, let `P_0` be the true law. The cut pseudo-true `theta_C` solves

```
E_0[ ∂_theta log p(V | theta) ] = 0,
```

whereas the joint pseudo-true `(theta_J,h_J)` solves the stacked system

```
E_0[ ∂_theta log p(V | theta) + ∂_theta log p(E | theta,h) ] = 0,
E_0[ ∂_h log p(E | theta,h) ] = 0.
```

The two targets coincide only if the event-module expected score in `theta` vanishes at `theta_C` (or the validation module is correctly specified and dominates). In general they differ.

**Counterexample used in the new calculation.** Take

```
V_i | theta ~ N(theta, 1),          i = 1,...,n_v,
E_j | theta,h ~ N(h + a theta, 1),  j = 1,...,n_e,
```

with true means `mu_V = 0.4` and `mu_E = 1.2`, `theta_0 = 0`, `h_0 = 0`, `a = 1`. This is a misspecified two-module model because the true `mu_E` is not `h_0 + a theta_0`. The targets are

```
theta_C = mu_V = 0.4,          h_C = mu_E - a mu_V = 0.8,
theta_J = (n_v mu_V + a n_e mu_E)/(n_v + a^2 n_e),
h_J     = mu_E - a theta_J.
```

For `(n_v,n_e) = (30,30)`, `theta_J = 0.8`, `h_J = 0.4`: joint and cut differ by `0.4` in `h`, and both are biased relative to `h_0 = 0`. For `(300,100)`, `theta_J = 0.6`, `h_J = 0.6`, while cut gives `h_C = 0.8`. Thus misspecification changes the target and the joint/cut difference does not vanish as either sample grows. This is a clean counterexample to any claim that cut is generally "the same target" under misspecification.

## 4. Rigorous Laplace approximation and regularity conditions

Consider a regular posterior with log density

```
L(theta) = log pi(theta) + sum_{i=1}^n log f_i(y_i | theta).
```

Assume:

- (R1) `theta*` is an interior maximiser of `L` and the prior is positive and smooth near `theta*`.
- (R2) `L` is at least three times continuously differentiable near `theta*`.
- (R3) the Hessian `H = -∇² L(theta*)` is positive definite with eigenvalues bounded away from zero.
- (R4) derivatives of `L` are dominated by integrable functions in a neighbourhood of `theta*`; the model is identifiable; no boundary, separation or weak-overlap degeneracy.
- (R5) the posterior mass outside an `epsilon`-neighbourhood is exponentially small.

Then for smooth bounded `g`,

```
E[g(theta) | y] = g(theta*) + (1/2) tr( H^{-1} ∇² g(theta*) )
                  + (1/2) ∇g(theta*)^T H^{-1} (∇³ L contraction) H^{-1} ...
                  + O(n^{-2}),
```

and the leading Gaussian approximation is

```
theta | y  ≈  N( theta*, H^{-1} ),
log p(y)   = L(theta*) + (d/2) log(2π) - (1/2) log det H + O(n^{-1}).
```

For a two-module posterior, apply this conditionally: validation gives `theta | V ≈ N(theta_v, H_v^{-1})`; the joint evidence multiplies by `p(E|theta)`; if `theta_J` is the joint mode and `H_J = H_v + H_E`, then `theta | V,E ≈ N(theta_J, H_J^{-1})`. Cut keeps `N(theta_v,H_v^{-1})`. The Laplace relative error is `O(n^{-1})` for regular integrals; it is not exact.

**Regularity and failure cases.** The approximation fails or needs modification for: logistic separation or near-separation; weak overlap/positivity with validation counts near zero; boundary or constrained parameters; multimodal or nearly flat posteriors; heavy-tailed likelihoods; singular or non-identifiable information; parameter dimension growing with sample size; non-smooth kernels or detection thresholds; dependent events; and misspecification where the pseudo-true lies on the boundary or where the expected Hessian is not positive definite. The new four-cell check shows good numerical agreement where the logistic posterior is regular, and the count-model exact checks show infinite-variance regimes (`alpha <= 2`) where normal Laplace inference is invalid.

## 5. E1 and E2 definitions

The old Paper 2 files inspected in this mission did not define `E1` or `E2`. We use transparent reconstructed definitions:

- **E1:** exact finite-sample calibration for count models, including D-A independent validation, D-B same-frame SRSWOR overlap, and proper versus scale-invariant priors.
- **E2:** logistic posterior numerical convergence across four principal cells: truth degree `1` or `2` crossed with working degree `1` or `2` (correct and misspecified cells).

These labels are mission definitions, not recovered old labels.

## 6. E1 exact computational results

New independent D-A exact scan, `N=200`, `pi=0.3`, `Beta(2,3)` prior, scale-invariant `N`:

| validation `v` | cut coverage | plug-in coverage | mean cut posterior variance | P(cut variance infinite) |
|---:|---:|---:|---:|---:|
| 5 | 0.9857 | 0.4084 | 25402 | 0.168 |
| 10 | 0.9778 | 0.4637 | 31091 | 0.0282 |
| 20 | 0.9648 | 0.5195 | 15295 | 0.00080 |
| 40 | 0.9577 | 0.6228 | 4649 | 6.4e-7 |
| 80 | 0.9540 | 0.7282 | 2060 | 4.1e-13 |

Findings:

- Cut coverage approaches nominal as validation size increases; plug-in coverage is far below nominal at small `v` (0.41 at `v=5`, 0.73 at `v=80`) and improves slowly.
- Mean posterior variance is non-monotone at tiny `v` because the cut posterior has a heavy tail when the Beta posterior shape is near `2`; the infinite-variance probability explains this.
- Proper-prior prior-predictive anchors reproduce Tier 0: `v=10` gives joint/cut/plug = `0.959461/0.958225/0.756220`; `v=40` gives `0.959471/0.959008/0.877058`, all to about `1e-15`.
- D-B exact anchors retained from Tier 0: K=1 flat `(N=300,n=60,theta=0.5)` gives cut/joint/naive/plugin = `0.95335/0.94809/0.98230/0.63814`; `theta=0.1` gives `0.95313/0.93586/0.97063/0.63166`; proper NB prior gives `0.95349/0.95383/0.98706/0.63479`.

## 7. E2 four-cell logistic numerical comparison

Data: `n=300`, `x~N(0,1)`, prior `N(0,2.5^2)`. Truth degree 1: `(-0.4,0.9)`; truth degree 2: `(-0.4,0.9,0.6)`. Each cell uses the same generated `x` and the appropriate truth labels. Methods: Laplace, Laplace-centred Gauss-Hermite (`40` nodes in 1D, `400` in 2D), dense grid, random-walk MCMC, tempered SMC, and bridge/importance sampling.

| cell | GH vs grid max mean diff | MCMC vs grid | SMC vs grid | bridge vs grid logZ | grid logZ |
|---|---|---:|---:|---:|---:|
| truth1 / work1 | 2.0e-9 | 0.00246 | 0.00036 | 0.00025 | -201.4009 |
| truth1 / work2 | 1.2e-7 | 0.00326 | 0.00275 | 0.02231 | -163.7908 |
| truth2 / work1 | 6.4e-10 | 0.00199 | 1.7e-5 | -0.00005 | -208.0548 |
| truth2 / work2 | 1.4e-8 | 0.00225 | 0.00091 | 0.00481 | -198.6927 |

Conclusions:

- Laplace-centred Gauss-Hermite is effectively exact for these smooth low-dimensional logistic posteriors: mean differences from dense grid are at most `1.2e-7`, and log normalising constants agree to `1.3e-7`.
- MCMC and SMC agree with the grid to about `0.003` in posterior means at `n=300`; SMC covariance is within about `4–10%` of the grid in these runs.
- Bridge sampling log normalising constants agree with the grid to at most `0.023` log units; importance sampling with the Laplace proposal is more accurate here. The bridge error is a Monte Carlo/sampler diagnostic, not evidence of a mathematical discrepancy.
- The correct/misspecified cells have different posteriors; the working degree-1 model on quadratic truth shifts the intercept (MAP `0.173` vs `-0.460`) and widens the effect of ignored curvature. This is an expected specification effect, not a failure of the posterior computation.

Validation-size scan (`truth1/work1`, independent draws): posterior SD of `theta1` falls from about `0.49` at `n=20` to `0.17` at `n=200`, `0.12` at `n=500`, and `0.079` at `n=1000`, consistent with `n^{-1/2}`. Exact D-A and D-B calibration likewise improves with validation size, but the target can remain wrong under misspecification regardless of validation size.

## 8. Literature comparison

- **Two-step estimation and estimated weights:** standard two-step/M-estimation theory (Newey & McFadden 1994; Saegusa & Wellner 2013; Ma & Wang 2020) covers validation-estimated inclusion parameters and their first-order variance contribution. A newly located 2026 preprint by Heng, Shen and Guo, *Propensity Score Propagation: A General Framework for Design-Based Inference with Unknown Propensity Scores* (arXiv:2601.13150), directly targets propagation of estimated-propensity uncertainty into design-based inference. Its abstract claims nominal coverage where existing approaches under-cover. Only the arXiv abstract and metadata were inspected here; the full text was not read. It strengthens the novelty obstacle because uncertainty propagation from estimated selection probabilities is an active, explicitly targeted research area.
- **Modular Bayesian inference and cut posterior:** the joint/cut identity above is the standard modular-Bayes factorisation. The cut posterior is not a new construction; its exact relation to joint depends on the conditional-independence/feedback structure.
- **Misspecified Bayesian asymptotics:** the pseudo-true target phenomenon and the Gaussian counterexample are standard KL/pseudo-true results (Berk; Bunke & Milhaud; Kleijn & van der Vaart 2012; Müller 2013).
- **Uncertainty propagation:** survey two-phase sampling and weighted-likelihood theory provide the variance decomposition; the dark-siren application adds the detection-normalisation term, which is model-specific but not a new general theory.
- **Novelty:** no genuinely original theorem or method was found. The exact verification and four-cell numerical comparison are useful reproducibility evidence, not a new statistical contribution.

## 8A. Detailed comparison with the closest modular and cut-posterior sources

| source | verified reading level | statement relevant here | relation to this paper |
|---|---|---|---|
| Plummer (2015), *Stat. Comput.* 25:37–43 | page-level audit of the published paper in the prior project | defines the cut distribution `p*(theta,phi)=p(theta|Y,phi)p(phi|Z)` and contrasts it with the full posterior | our cut posterior is the same construction. Plummer also notes that cut MCMC does not generally converge to a well-defined limiting distribution and discusses tempered transitions |
| Pompe, Kasprzak and Jacob, *Bernstein–von Mises for cut posteriors*, arXiv:2110.11149 v4 | prior project page-level audit of statements, Assumptions A.1–A.7, Section 2.4 and Discussion; proofs not fully checked | Theorem 1 gives a cut-posterior Bernstein–von Mises result; Section 2.4 gives the independent-samples variance; the variance differs from the full sandwich under misspecification; Theorem 2 gives a Laplace TV error; Theorem 3 gives posterior-bootstrap calibration | the independent-validation regime is covered by this line of work for i.i.d. parametric modules. Our exact ratio is a direct algebraic identity. No new cut or semi-modular posterior is claimed |
| Jacob, Murray, Holmes and Robert (2017), arXiv:1708.08719 | prior project page-level and keyword audit; no numbered theorem found | discusses criteria for choosing modular versus full-model analysis under misspecification | qualitative cut-versus-joint trade-off is already discussed. Our Gaussian example is a simple demonstration, not a new phenomenon |
| Frazier and Nott (2023), arXiv:2202.09968 | prior project summary-level audit only | generalized Bayesian cutting feedback and conditional Laplace approximation | the conditional Laplace idea is established. We do not claim it as new |
| Liu, Bayarri and Berger (2009); Lunn et al. (2009) | metadata/established background in the prior audit | modularization and cut feedback in Bayesian inference | standard background; not re-read in full here |
| Carmona and Nicholls (2020); Yu, Nott and Smith (2023) | metadata/established background only | modular Bayesian inference and cut-model computation | no unique theorem overlap established; full texts were not verified here |
| Heng, Shen and Guo (2026), arXiv:2601.13150 | arXiv abstract and metadata only; full text not read | propensity-score propagation for design-based inference with unknown propensity scores | potential direct pre-emption of a general validation-uncertainty claim; reinforces that propagation of estimated selection uncertainty is not an open novelty gap |

**What remains unaddressed by those sources.** The exact D-A/D-B finite-sample count coverage tables, the explicit detection-normalised dark-siren application and the four-cell numerical convergence record are specific to this programme. They are useful verification material, but they do not establish a new general theorem.

## 8B. Contribution assessment and proof boundary

**Established by prior literature.** The cut posterior, the joint/cut factorisation, the Laplace approximation, pseudo-true concentration under misspecification and two-step uncertainty propagation are established. The exact ratio `p_J/p_C = p(E|theta)/p(E|V)` follows directly from conditional independence and Bayes' rule.

**New application-specific or numerical content.** Independent exact count checks, proper-prior anchors to about `1e-15`, a four-cell logistic convergence comparison, and explicit regularity/failure conditions for the dark-siren model. This is calibration and reproducibility evidence, not a new method.

**Unproved or conditional.** No general finite-sample coverage theorem for cut under misspecified logistic selection is proved. No primitive condition set for every dark-siren validation model is established. No real-data validation was done.

**Final decision: NO-GO for an original-theory Paper 2.** A narrower verification or applied note may be possible after reframing and external review; it would not support the original theory-paper claim.

## 9. New deliverables

- `code/paper2_count_exact.py`
- `results/paper2_count_exact.json`, `results/paper2_count_exact_stdout.txt`
- `code/paper2_logistic_quadrature.py`
- `results/paper2_logistic_quadrature.json`, `results/paper2_logistic_quadrature_stdout.txt`

## 10. Unresolved blockers

- No independent human statistical/mathematical review was obtained. The computations and proofs here were checked by the AI agent and, where possible, against Tier 0 exact values; that is not human review.
- The old E1/E2 labels remain unrecovered; the definitions above are explicit mission reconstructions.
- No real-data validation of the Bayesian validation/selection model was performed.
- The newly located Heng, Shen and Guo (2026) preprint was inspected only at abstract level; its full text and proofs still require checking before any future novelty statement.
- The conditional Laplace result is not a new theorem, and its regularity conditions are not verified for a realistic galaxy-selection model.

# Paper 3 Final Completion and Contribution Assessment

Date: 2026-12-29. Scope: selection adjustment and common-target comparability for the existing dark-siren programme. This report extends the earlier Paper 3 audit. The original Paper 3 manuscript, original script and original weak-overlap output remain missing; no claim here is a reproduction of those missing files. Paths beginning `code/` or `results/` refer to `research_materials/` in this final package.

## 0. Mission map

**Original research question.** Under estimated or misspecified catalogue inclusion probabilities, what does the actual nonlinear dark-siren likelihood estimate asymptotically, and when do selection-adjusted procedures target the same cosmological estimand?

**Work already completed before the finalisation pass.** The independent Paper 3 audit: exact HT/Hájek derivations, the nonlinear selected-likelihood score and pseudo-true target, the four-stratum weak-overlap design with exact empty-cell formulas, fallback and trimming comparisons, and the prior-art matrix. These are preserved in the Paper 3 worktree; they were not repeated.

**New work completed in this mission.** Independent high-resolution recomputation of the S0–S5 pseudo-targets; a continuous power-law weak-overlap study beyond the four-stratum toy; explicit conditional extremum-limit review; estimated-inclusion sensitivity; the doubly robust novelty check; and resolution of several previously unidentified references. No original theorem or reproducible original `75/4000` result emerged.

**Reading guide.** Sections 2–5 give the limiting score, pseudo-true target and weak-overlap theory. Section 6 gives independent numerical verification. Sections 7A–7C give common-target, scale-invariance and doubly robust analysis. Section 8 gives literature and contribution assessment.

## 1. Final decision

**NO-GO for an original-theory Paper 3.** The limiting-score result is a standard extremum/M-estimation target theorem with high-level conditions; the weak-overlap results are standard positivity/IPW phenomena; and no genuinely new doubly robust theorem was found. The original claimed 75/4000 weak-overlap failure count cannot be verified. A new design produced 81/4000 saturated plug-in failures at `pi_min=0.01`, which is a numerical coincidence, not a reproduction.

## 2. Limiting score for the actual dark-siren likelihood

Let `z` be host redshift, `lambda(z)` the parent galaxy intensity, `h(z,y)` a known host/merger weight, and `pi(z,y)=P(R=1|z,y)` the catalogue inclusion probability. The weighted catalogue host density has limit

```
f_w(z) ∝ lambda(z) E_{Y|z}[ h(z,Y) pi(z,Y) / pi_w(z,Y) ],
```

or the marginal version without `Y`. The selected event likelihood for candidate `theta` (for example `H0`) is

```
L(theta; d | f) =
  [ integral f(z) phi_sigma(d - c z/theta) dz ]
  / [ integral f(z) Phi((c z/theta - T)/sigma) dz ],    d >= T.
```

The denominator is the detection-efficiency normalisation. It depends on `theta` and on the weighted catalogue, so it is part of the actual score.

For an event distance law `P_0` generated at `(theta_0,f_true)` and truncated at `d >= T`, define

```
M_{E,n}(theta) = E^{-1} sum_{e=1}^E log L(theta; D_e | f_hat_n),
M(theta; f) = E_{D~P_0}[ log L(theta; D | f) ].
```

The population score is `s(theta; beta) = E_{P_0}[ psi(theta; D, beta) ]`, where

```
psi(theta; d, beta) =
  [ integral f_beta(z) partial_theta phi_sigma(d - c z/theta) dz ]
    / [ integral f_beta(z) phi_sigma(d - c z/theta) dz ]
  - [ integral f_beta(z) partial_theta Phi((c z/theta - T)/sigma) dz ]
    / [ integral f_beta(z) Phi((c z/theta - T)/sigma) dz ].
```

This is not the score of a weighted mean. It combines the host mixture, the distance kernel and the detection normalisation. A weighted-mean balance condition is therefore not sufficient for the nonlinear target.

Under compactness, uniform convergence and unique separation, the argmax theorem gives `theta_hat ->p theta*(f_w)`, the maximiser of `M(theta;f_w)`. This is the standard extremum-estimator theorem (Newey & McFadden 1994; van der Vaart 1998); the dark-siren-specific content is the explicit score and detection term, not a new convergence theorem.

## 3. Correct specification and misspecification limits

**Correct specification.** If the validation working model is correctly specified or consistent, `pi_w = pi`, and `f_w = f_true`, then `M(theta;f_true)` is the expected log-likelihood of the correctly specified selected event model. By the Kullback–Leibler inequality, `theta_0` maximises it. Under uniqueness, `theta*(f_true)=theta_0`. In the toy grid calculation, the residual offset is about `-0.0017` (`H0` units), a numerical grid effect.

**Misspecification.** If `pi_w != pi` or `f_w != f_true`, the limit is the pseudo-true maximiser `theta*(f_w)`. It solves `s(theta;beta_w)=0` and generally differs from `theta_0` by an `O_p(1)` target distortion. The distortion does not vanish as the number of events `E` grows; more events reduce variance and reveal the distortion. The audited scenarios demonstrate this: S1 linear fit to quadratic truth gives target `73.228` versus `70`; S3 floor 0.10 gives `72.614`; S4 floor 0.02 gives `71.136`; S5 outcome-dependent misspecification gives `71.334`.

**Condition for targeting the parent quantity.** A weighted estimator can target the intended parent population quantity only if the weighted catalogue host law converges to the true event-host law (correct inclusion model or a consistent nonparametric/calibrated alternative), positivity/integrability holds, and the selected likelihood is identified at `theta_0`. Matching only the mean redshift is not sufficient: a mean-preserving perturbation changes the variance and shifts the nonlinear pseudo-target (about `+0.086` at `eps=0.8` in the audit counterexample).

## 4. Weak-overlap theory, theorem and counterexample

For `X ~ Uniform(0,1)` and `pi(x)=x^alpha` with bounded `m`,

```
E[1/pi(X)] = integral_0^1 x^{-alpha} dx = 1/(1-alpha),  alpha < 1,
            infinity,                                 alpha >= 1.
```

Thus the HT variance is finite iff `alpha < 1` (with the usual moment condition on `m`; more generally the threshold is `alpha + 2 beta < 1` for `m(x)~x^{-beta}`). At `alpha -> 1^-`, variance diverges like `(1-alpha)^{-1}`. This is the standard positivity/overlap requirement, not a new theorem.

**Counterexample to finite variance / stable inference.** Set `pi(x)=x^2`, `m(x)=1+10x`. Then `alpha=2`, so `E[m^2/pi]=infinity`; the HT variance is infinite. Empirical finite-sample RMSE at `n=1600` looks moderate because the sample truncates the extreme tail, but the theoretical variance is infinite and the finite-sample RMSE grows with sample size and with the number of bins. The continuous study below shows the failure rates and finite-bin weight sums increasing steeply with `alpha`.

**Empty-stratum failure.** If a validation stratum has no selected units, the saturated plug-in `pi_hat=0` and `1/pi_hat` is undefined; if a catalogue-occupied stratum is absent from validation, the estimator fails. These are structural failures, not variance inflation. Exact probabilities for the four-stratum design match simulation; at `pi_min=0.01`, the saturated plug-in failure probability is `0.01789` exact and `81/4000=0.02025` in the new audit run; at `pi_min=0.001`, the catalogue low stratum is empty in `0.670` of replications exactly.

## 5. Independent pseudo-target numerical reproduction

A new independent implementation (`code/paper3_independent_pseudo.py`) uses a different quadrature/grid (`4001` redshift points, `1200` distance points, direct bounded maximisation) and does not import the audit code. Results:

| scenario | audit target | independent target | difference |
|---|---:|---:|---:|
| S0 | 69.998266 | 69.999995 | +0.001728 |
| S1 | 73.228430 | 73.229299 | +0.000870 |
| S2 | 69.998266 | 69.999995 | +0.001728 |
| S3 | 72.614075 | 72.613988 | -0.000087 |
| S4 | 71.135644 | 71.135990 | +0.000346 |
| S5 | 71.334491 | 71.335484 | +0.000993 |

All agree within about `0.0015` `H0` units. The pseudo-score residuals of the working models are at most `2e-13`. This is a genuine independent numerical check of the audit targets, not of the missing original Paper 3 outputs.

## 6. Continuous weak-overlap study beyond the four-stratum toy

New study (`results/paper3_weak_overlap_continuous.csv`): `X~Uniform(0,1)`, `pi(x)=x^alpha`, `m(x)=1+10x`, parent mean `6`, `K=20` saturation bins, validation and catalogue sizes `1600`, `R=1000`, known and estimated weights.

| alpha | P(plug-in fails) | HT known RMSE | Hájek known RMSE | HT est. RMSE* | Hájek est. RMSE* | mean ESS | finite-K mean(1/pi) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | 0.000 | 0.093 | 0.087 | 0.109 | 0.104 | 1201 | 1.32 |
| 0.50 | 0.000 | 0.113 | 0.122 | 0.151 | 0.157 | 815 | 1.89 |
| 0.75 | 0.008 | 0.131 | 0.180 | 0.209 | 0.282 | 523 | 2.92 |
| 0.90 | 0.032 | 0.148 | 0.218 | 0.242 | 0.317 | 413 | 3.97 |
| 1.00 | 0.134 | 0.162 | 0.250 | 0.285 | 0.344 | 353 | 4.96 |
| 1.10 | 0.207 | 0.177 | 0.292 | 0.292 | 0.337 | 307 | 6.27 |
| 1.25 | 0.280 | 0.209 | 0.364 | 0.327 | 0.364 | 246 | 9.11 |
| 1.50 | 0.352 | 0.273 | 0.469 | 0.343 | 0.383 | 185 | 17.85 |
| 2.00 | 0.479 | 0.335 | 0.597 | 0.467 | 0.538 | 117 | 77.32 |

`*` Estimated-weight RMSE is conditional on successful estimation; failures are not counted in that mean. The failure column is the unconditional plug-in failure probability. The known-weight HT RMSE rises with `alpha`; its theoretical variance is infinite for `alpha >= 1`, while the finite `K=20` saturation bins regularise the finite-sample calculation. As `K` increases, `mean(1/pi)` grows without bound for `alpha >= 1`. At `alpha=2`, the catalogue low bin is empty in `94.5%` of replications and the validation low bin is empty in `94.5%`.

**Estimated versus known weights.** In the old four-stratum design at `pi_min=0.01`, oracle Hájek variance is `0.695` while conditional plug-in Hájek variance is `1.617`; thus validation estimation roughly doubles variance and adds bias. Conditional summaries hide failures: at `pi_min=0.001`, conditional plug-in Hájek bias is `-1.892` with variance `0.705`, whereas an unconditional fallback has variance `2.677`. Fallback rules (Jeffreys, Laplace, floors, pooling) remove undefined events but none removes the target bias; at `pi_min=0.001` all tested fallbacks have absolute bias above `1.0`. Trimming changes the target: capping weights at `50` moves the population target from `5.375` to `4.429`; at `10` to `3.452`.

## 7A. Common-target analysis

The competing procedures must be compared on five distinct objects. Equality of one does not imply equality of another.

| object | definition | when procedures agree |
|---|---|---|
| numerical point target | a single finite-sample estimate | generally no; different weights, normalisations and estimators give different numbers |
| limiting score | the population estimating equation | if the same weighted host-density limit and same selected likelihood are used, the score is the same; trimmed, floored or calibrated weights generally change it |
| posterior concentration centre | the pseudo-true maximiser `H0*(f_w)` | same score plus uniqueness implies the same centre |
| asymptotic variance | sandwich/design variance around that centre | only under additional conditions: same influence function, same validation/catalogue sampling, same dependence and same variance estimator; estimated weights add a validation term with independent validation |
| finite-sample estimator | the actual algorithm and random samples | no; HT/Hájek may coincide only in the special scale-invariant case below, and saturation/trimming/fallbacks change the finite-sample map |

**Formal conditions for a common target.** Let `f_w` be the probability limit of the weighted catalogue host law and let `M(H;f_w)` be the expected selected event log-likelihood. Under compactness, continuity, uniform convergence and unique separation, each procedure with the same limit `f_w` converges to `H0*(f_w)`. Therefore the procedures share a target only if (i) their weighted host-law limits are identical, (ii) they use the same selected likelihood including the detection normalisation, and (iii) the criterion has a unique maximiser. Correct specification is sufficient for `f_w=f_true`; it is not necessary for every weighted-mean balance condition, but a single mean-redshift match is not sufficient for the nonlinear likelihood.

**Same target is not equivalent inference.** Joint and cut posteriors can share the same conditional event model but differ in the `theta` marginal unless the feedback term is constant. HT and Hájek can share a probability limit under scale invariance but have different finite-sample variances. Estimators with the same pseudo-true `H0*` can still differ in asymptotic variance, coverage and failure probability. The programme therefore does not claim that common-target procedures are interchangeable.

## 7B. HT/Hájek scale invariance: proof and scope

Let `w_i>0` be weights and let `a>0` be a common scale factor. For any observable `m_i`, the self-normalised Hájek form satisfies

```
sum_i (a w_i) m_i / sum_i (a w_i)
  = a sum_i w_i m_i / (a sum_i w_i)
  = sum_i w_i m_i / sum_i w_i.
```

Thus any common rescaling of all weights leaves the Hájek estimate unchanged. If `pi_w = c pi` with `c>0`, the ratio `pi/pi_w = 1/c` is constant; the self-normalised weighted average cancels the scale error and remains the parent mean under the usual support and integrability conditions. The HT total with a known parent normalisation does **not** cancel `c`; it is multiplied by `1/c`.

**Scope.** This is degree-zero homogeneity of the Hájek ratio. It applies to the scalar self-normalised weighted mean and to any normalised estimator built solely as a ratio of weighted sums that is homogeneous of degree zero in the weights. It does **not** imply that HT and Hájek target the same population under variable relative weight error, does not remove weak-overlap failure, and does not automatically extend to a nonlinear selected likelihood with a detection normalisation. The proof is elementary and standard; it is not presented as a new contribution.

## 7C. Doubly robust novelty check

Standard AIPW/doubly robust estimation combines an outcome regression and a propensity model and is consistent when at least one is correctly specified under positivity. For the scale-invariant dark-siren likelihood, one can write a corresponding augmented estimating equation, but:

1. It is an application of existing AIPW/IPW theory, not a new doubly robust theorem.
2. It does not solve weak overlap: if both the outcome and inclusion models are wrong in the weak-overlap region, both IPW and augmented terms are unstable or biased.
3. The nonlinear selected likelihood has a detection-normalisation term that depends on the weighted host distribution; a standard weighted-mean DR guarantee does not automatically transfer to its pseudo-true maximiser.
4. No theorem was found that establishes a new DR property for this dark-siren target.

Therefore the Paper 3 programme does not have an original doubly robust result.

## 8. Literature comparison and contribution assessment

- **Weighted M-estimation:** standard extremum/pseudo-true theory (White 1982; Newey & McFadden 1994; van der Vaart 1998) covers the conditional limit. The nonlinear selected score is the dark-siren application of this template.
- **IPW and HT/Hájek:** the mean-target formulas are classical; the scale-invariant likelihood does not justify reviving an HT-versus-Hájek distinction without new mathematics.
- **Weak-overlap asymptotics:** positivity, trimming, non-Gaussian IPW limits and adaptive trimming are established (Crump et al. 2009; Ma & Wang 2020; Khan & Tamer 2010; Haziza & Beaumont 2017). The power-law moment threshold is a direct integration calculation.
- **Doubly robust estimation:** standard AIPW/DR background (Robins, Rotnitzky and Zhao 1994; Chen, Li and Wu 2018; Kang and Schafer 2007); no new result here. We did not establish a new doubly robust theorem for the selected dark-siren likelihood.
- **Newly located references.** Heng, Shen and Guo (2026), arXiv:2601.13150, address uncertainty propagation from estimated propensity scores in design-based inference; only the arXiv abstract and metadata were inspected here. Hartman, Hazlett and Sadeghpour (2025), arXiv:2507.19607, address valid weighted-regression intervals and variance propagation under weighting; again, abstract/metadata only. Both reinforce that weighting and estimated-weight uncertainty are mature areas.
- **Resolved previously ambiguous references.** "Heng, Shen and Guo" is the 2026 propensity-score-propagation preprint above. "Hartman, Hazlett and Sadeghpour" is the 2025 inference-with-weights preprint above. "Trott & Huterer" is Trott and Huterer (2021, arXiv:2112.00241; published 2023, *Phys. Dark Univ.* 40, 101208). The variance-completion line is Dalang and Baker (2024, JCAP 02, 024), Dalang, Fiorini and Baker (2026, JCAP 01, 034) and Leyde, Baker and Enzi (2024, arXiv:2409.20531). These are not Paper 3 methodological prior art, but they resolve the dark-siren context.

**Contribution classification.** The limiting score and target limit are standard conditional M-estimation; weak-overlap failure, infinite moments and target change under trimming are standard positivity/IPW phenomena; the exact empty-cell probability is elementary; doubly robust construction gives no new theorem. The dark-siren-specific content is the explicit detection-normalised score, the pseudo-target diagnostic, the independent numerical table and the continuous power-law illustration. These are applied/verification contributions, not a new general theory.

**Unproved or conditional.** Primitive uniform-convergence rates for a real catalogue-selection model, general uniqueness of the pseudo-target for multimodal host densities, and finite-sample coverage of a nonparametric inclusion estimator remain open.

**Final decision: NO-GO for an original-theory Paper 3.** The original Paper 3 files remain missing, and the available results do not meet the originality bar of the proposed paper.

## 9. New deliverables

- `code/paper3_independent_pseudo.py`
- `results/paper3_independent_pseudo.json`, `results/paper3_independent_pseudo.csv`, `results/paper3_independent_pseudo_stdout.txt`
- `code/paper3_weak_overlap_continuous.py`
- `results/paper3_weak_overlap_continuous.csv`, `results/paper3_weak_overlap_continuous.json`, `results/paper3_weak_overlap_continuous_stdout.txt`

## 10. Unresolved blockers

- Original Paper 3 manuscript, script and outputs are missing; the original 75/4000 result and original theorem cannot be checked.
- No independent human statistical/mathematical review was obtained.
- No real detector likelihood, real sky maps or real catalogue selection validation was performed.
- Primitive uniform-convergence conditions, general uniqueness of the nonlinear pseudo-target, and a real-data observational validation remain open.
- Heng, Shen and Guo (2026) and Hartman, Hazlett and Sadeghpour (2025) were inspected only at arXiv abstract/metadata level; full-text reading is still required before any final novelty claim.

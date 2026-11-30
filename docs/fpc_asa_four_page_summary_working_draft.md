# Blinded summary — working framework, not submission-ready
**Proposed blinded title:** Conditional and Marginal Uncertainty under Two-Phase Validation Designs: A Synthetic Logistic-Regression Study

> **Status warning:** This is a structure and partial text only. It is not a completed competition summary. The source manuscript, full results tables, bibliography, and new oracle-check data have not been made available in the accessible repository. Bracketed items must be filled from the final manuscript and verified data; do not submit this file as a finished paper.

## Abstract (replace with final verified version)

Finite-population corrections arise when a sample is drawn without replacement from a specified finite population. In two-phase validation settings, however, the relevant correction depends on the inferential target and on whether inference is conditional on the first-phase sample or marginal over both sampling phases. This study examines these distinctions in a synthetic logistic-regression setting motivated by galaxy-catalogue inclusion modelling in dark-siren cosmology. The analysis contrasts repeated validation sampling from a fixed finite frame with designs in which the frame itself is regenerated across replications. It uses design-based calculations, estimating-equation linearization, and numerical experiments to examine the performance of first-order variance approximations. [Insert exact design sizes, simulation settings, number of attempted and successful fits, and verified primary results.] The reported oracle comparisons suggest that the first-order finite-population multiplier is appropriate for the fixed-frame linearization in the examined settings, while residual finite-sample variance inflation may remain, particularly for smaller validation samples and rare-event conditions. The study is restricted to synthetic designs and does not validate real gravitational-wave observations or production cosmology pipelines.

## 1. Problem and motivation

Galaxy catalogues used in dark-siren analyses can be incomplete, and validation samples may be used to study catalogue inclusion. When validation observations are sampled without replacement from a fixed finite frame, the dependence induced by the sampling design changes the variance of sample-based estimators. The finite-population correction is not simply a property of the phrase “sampling without replacement”: its role depends on the population defining the estimand and on the conditioning set.

This study isolates that statistical issue in a synthetic logistic inclusion model. It distinguishes a fixed finite frame, where repeated validation samples are drawn from the same realized population, from regenerated-frame experiments, where the finite frame itself changes across replications.

## 2. Statistical design

### 2.1 Synthetic inclusion mechanism

The supplied project description specifies
[
q(z)=\operatorname{expit}\left[2.5-4(z/z_c)^2\right],
\qquad z=0.1U^{1/3},\quad U\sim\operatorname{Uniform}(0,1).
]
The quadratic logistic model uses an intercept and a quadratic redshift feature. A linear logistic model is also considered as a misspecified working model. For that model, inference targets its pseudo-true parameter rather than the coefficient of the quadratic generating mechanism.

[Insert exact values of (M), (n), (z_c), model variants, number of frames, replications, and any additional design cells from the final protocol.]

### 2.2 Fixed-frame design

A finite population of size (M) is generated once. A full-frame logistic fit defines the finite-frame reference coefficient. Validation samples of size (n) are then drawn by simple random sampling without replacement. The conditional design variance of the linearized score mean contains the factor (1-n/M).

### 2.3 Regenerated-frame design

In the second design, the frame is regenerated from the superpopulation for each replication before the validation sample is drawn. Marginally, under IID frame generation and uniform SRSWOR, the selected observations are IID from the superpopulation. The corresponding unconditional sandwich variance does not acquire an additional finite-frame correction merely because the within-frame draw is without replacement.

## 3. Variance theory

Let (u_i=x_i(R_i-p_i)) denote the score contribution evaluated at the finite-frame reference coefficient, with the full-frame score centered at zero. Under SRSWOR from a fixed frame,
[
\operatorname{Var}_d(\bar u_S\mid\mathcal F_M)
=\frac{1-n/M}{n}S_{u,M}.
]
A first-order estimating-equation expansion gives
[
\hat\beta_S-\hat\beta_F\approx A_M^{-1}\bar u_S,
]
and hence
[
\operatorname{Var}_d(\hat\beta_S\mid\mathcal F_M)
\approx \frac{1-n/M}{n}A_M^{-1}S_{u,M}A_M^{-1}.
]
This is a first-order approximation for the nonlinear logistic estimator, not an exact finite-sample identity. The manuscript must state the conditions controlling the Hessian replacement and its remainder.

For nested two-phase SRSWOR, a sample of size (n) drawn by SRSWOR from a first-phase sample of size (M), itself drawn by SRSWOR from a population of size (N), is marginally SRSWOR of size (n) from the original population. Conditional and marginal variance statements therefore involve different finite populations and different correction factors.

## 4. Numerical study and results

[This section cannot be completed without the final, source-backed results table. Insert only verified values.]

Required reporting:
- Per-setting (M,n,n/M,z_c), model type, event prevalence, and replicate counts.
- Attempted, successful, and failed fits, with failure causes.
- Empirical variance, first-order variance, oracle variance, variance ratios, and Monte Carlo uncertainty.
- Coverage with binomial confidence intervals, bias, RMSE/MSE, interval width, and effective sample/fit counts where applicable.
- Separate T1 within-frame and between-frame variability from T2 unconditional variability.
- State the aggregation rule for any summary across frames.

The user has reported that the first-order multiplier (1-n/M) agrees with the oracle comparison in the fixed-frame design, while residual variance inflation was approximately 1–13% for (n\ge300) and up to 56% for (n=100) in rare-event settings. These values remain **unverified in this working file** because the new oracle-check raw output and script have not been inspected. They must not be presented as final results until recalculated with uncertainty.

## 5. Discussion and limitations

The distinction between conditional fixed-frame inference and marginal inference over regenerated frames is central. The finite-population correction applies to the design-based variance of the linearized score under the specified fixed-frame target. It should not be mechanically transferred to a regenerated-frame superpopulation target.

Residual discrepancies between an oracle variance and a first-order approximation should be described as finite-sample effects in the examined settings. They do not justify a universal empirical adjustment factor without additional theory and validation.

The study is synthetic. It does not establish validity for real LVK/GWTC observations, a real Hubble-constant measurement, a production dark-siren pipeline, or a real galaxy survey. Its conclusions are limited to the stated generator, validation designs, estimator, and parameter settings.

## 6. References

[Insert the final verified bibliography. Ensure every citation is present, correctly formatted, and not self-identifying in the blinded version. Do not guess or fabricate missing references.]

## 7. Finalization checklist

- [ ] Replace this working title only after checking the actual publication/preprint title and blinding rules.
- [ ] Verify all design parameters against the final protocol.
- [ ] Insert all numerical results from the final reproducible analysis.
- [ ] Include the corrected Hessian argument and finite-MLE existence assumption.
- [ ] Include the exact nested-sampling proposition and its limited scope.
- [ ] State and verify the logistic linearization remainder.
- [ ] Audit all citations and remove identifying links/self-identification.
- [ ] Check competition format: no more than four pages of text, 11-point font, single-spaced, 1-inch margins; up to four additional pages for figures, tables, and references.
- [ ] Generate PDF from the final verified source and inspect page count and rendering.

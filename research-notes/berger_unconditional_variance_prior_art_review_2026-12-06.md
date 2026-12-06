# Prior-art review: Berger's unconditional survey-inference framework

**Review date:** 6 December 2026  
**Scope:** FPC variance claims for logistic estimating equations and estimated inclusion/response weights. This is a targeted prior-art assessment, not a systematic review.

## 1. Primary source: Berger (2025 online; 2026 issue)

Yves G. Berger, “Unconditional Variance Estimation Under Complex Surveys,” *International Statistical Review*, volume 94, issue 3, pp. 516–542. First published online 4 September 2025. DOI: https://doi.org/10.1111/insr.70001.

The article explicitly develops unconditional variance estimation for parameters defined by estimating equations, including means, ratios, quantiles, and generalized linear models. Its summary states that the variance estimator does not involve finite-population corrections or joint-inclusion probabilities, including under without-replacement sampling with large sampling fractions. Section 7 treats stratified multistage sampling and gives an explicit logistic-regression estimating equation, g(y,theta)=x{Y-expit(x' theta)}. The paper also derives a sandwich variance for the resulting estimator.

**Implication:** The broad proposition that unconditional, distribution-defined inference for estimating-equation/GLM parameters can omit the design FPC is established prior art. A manuscript must not present that general distinction, the mere presence of logistic regression, or the mere fact of non-negligible sampling fractions as its novel contribution.

## 2. Earlier source: Berger (2023)

Yves G. Berger, “Unconditional empirical likelihood approach for analytic use of public survey data,” *Scandinavian Journal of Statistics*, 50(1), 383–410. First published online 18 April 2022. DOI: https://doi.org/10.1111/sjos.12590.

This earlier paper develops unconditional empirical-likelihood inference for public survey data and explicitly distinguishes distribution-defined parameters from finite-population targets. It allows large sampling fractions and without-replacement designs. Its real-data example uses fitted logistic response probabilities to adjust weights for unit-level nonresponse, then uses the adjusted weights in the downstream analysis.

**Implication:** The combination “fit logistic response probabilities, use them to adjust weights, then conduct unconditional survey inference” also has a substantial precedent. The article's approach and target are not automatically identical to the present project's independent validation-sample inclusion model, but the manuscript must compare them directly rather than claiming novelty from the use of fitted logistic weights alone.

## 3. Related, older estimating-equation literature

Benhin, E., Rao, J. N. K., and Scott, A. J. (2005), “Mean estimating equation approach to analysing cluster-correlated data with nonignorable cluster sizes,” *Biometrika*, 92(2), 435–450, DOI: https://doi.org/10.1093/biomet/92.2.435.

This paper studies inverse-cluster-size-weighted estimating equations and repeated subsampling for cluster-correlated data with nonignorable cluster sizes. It is relevant background for weighted estimating equations and logistic-regression-related survey methodology, but it is not a direct substitute for Berger's unconditional variance framework and does not, from the inspected abstract, establish the exact independent-validation/FPC result considered here.

## 4. What may remain distinct in the present project

A narrower contribution may remain in a carefully specified comparison of:

1. A fixed finite frame and an independent SRSWOR validation sample used to fit an inclusion-probability model.
2. A distribution-defined/superpopulation target versus a fixed-frame target, with the conditioning distinction made explicit.
3. The finite-sample variance of a nonlinear logistic MLE or other fitted inclusion model, rather than only its first-order estimating-equation approximation.
4. Propagation of fitted inclusion-probability uncertainty into HT/Hájek-type host reconstruction, including numerator-denominator covariance.
5. Finite-sample interaction between estimated weights, validation fraction, misspecification, weight instability, and the frame/prefix sampling mechanism.

These are **candidate differentiators**, not yet established novelty. The precise estimator, target, conditioning, and sampling stages must be compared equation-by-equation with Berger (2025), Berger (2023), and the project's own source manuscript.

## 5. Required manuscript changes

- Cite Berger (2025) wherever the no-FPC unconditional estimating-equation result is introduced.
- Cite Berger (2023) when discussing unconditional survey inference and fitted logistic response-weight adjustment.
- State the target and conditioning explicitly before writing any FPC formula.
- Separate the exact SRSWOR variance of a linearized score mean from the approximate variance of the nonlinear fitted logistic MLE.
- Do not claim that a finite population automatically implies an FPC; explain that the correction is tied to the fixed-frame/design-conditioned target in the relevant variance decomposition.
- Position the possible contribution around finite-sample behaviour and estimated-weight uncertainty under the project's exact independent-validation design, only after a direct derivation and clean-room verification.
- Avoid claiming Berger (2025) has already solved the exact project problem unless an equation-level comparison demonstrates that it has.

## 6. Evidence and limitations

This review checked the publisher's full-text pages for publication metadata, the summary, the unconditional/design-based distinction, the logistic-regression estimating equation, the multistage design, and the variance estimator. It also checked the publisher's article page for Berger (2023) and the indexed Biometrika record for Benhin et al. (2005).

This is not an exhaustive search of all survey-sampling, missing-data, inverse-probability-weighting, two-phase sampling, or finite-population logistic-regression literature. A submission-level novelty review still needs backward/forward citation searching and exact equation-level comparison with the missing original manuscript.

## References

- Berger, Y. G. (2025 online; 2026 issue). Unconditional Variance Estimation Under Complex Surveys. *International Statistical Review*, 94(3), 516–542. https://doi.org/10.1111/insr.70001
- Berger, Y. G. (2023). Unconditional empirical likelihood approach for analytic use of public survey data. *Scandinavian Journal of Statistics*, 50(1), 383–410. https://doi.org/10.1111/sjos.12590
- Benhin, E., Rao, J. N. K., & Scott, A. J. (2005). Mean estimating equation approach to analysing cluster-correlated data with nonignorable cluster sizes. *Biometrika*, 92(2), 435–450. https://doi.org/10.1093/biomet/92.2.435

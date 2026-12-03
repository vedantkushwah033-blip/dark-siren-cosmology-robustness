# FPC literature audit and novelty reassessment

**Date:** 3 December 2026  
**Branch:** `research/fpc-research-checkpoint-20261130`  
**Purpose:** Extend the FPC paper's literature audit using primary publisher and institutional records. This is a targeted literature audit, not a systematic review.

## Executive finding

A highly relevant published paper was identified that materially changes the novelty assessment:

**Yves G. Berger (2025), “Unconditional Variance Estimation Under Complex Surveys,” International Statistical Review, 94(3), 516–542. DOI: 10.1111/insr.70001.**

Berger develops unconditional variance inference for parameters defined by estimating equations, explicitly includes logistic regression, and explains why finite-population correction terms disappear when the target is a superpopulation/model parameter rather than a finite-population parameter. The paper treats without-replacement sampling, potentially non-negligible sampling fractions, informative inclusion probabilities, and multistage designs.

This is not a peripheral citation. It overlaps directly with the broad theoretical claim that an unconditional/superpopulation logistic-regression target does not use the design-based FPC. Consequently, the FPC manuscript must not claim that it newly discovers the general distinction between fixed-population and superpopulation targets, or the absence of FPC under unconditional logistic estimating-equation inference.

The project may still have a narrower contribution if it establishes and transparently evaluates finite-sample discrepancies for the particular fixed-frame logistic MLE and validation-subsampling design, including rare-event behaviour, first-order approximation error, estimator existence/failure, and a verified independent implementation. That contribution is not established by the currently available table alone.

## 1. Primary source: Berger (2025)

Publisher record:
- Yves G. Berger.
- “Unconditional Variance Estimation Under Complex Surveys.”
- *International Statistical Review*, Volume 94, Issue 3, pages 516–542.
- First published online 4 September 2025.
- DOI: 10.1111/insr.70001.
- Open-access publisher record: https://onlinelibrary.wiley.com/doi/10.1111/insr.70001

### 1.1 Direct overlap with this project

The article's abstract states that unconditional variance estimation does not involve finite-population corrections or joint-inclusion probabilities, even with large sampling fractions and without-replacement sampling. It considers parameters defined by estimating equations, including generalized linear models.

More specifically:

- Section 2 distinguishes a finite-population parameter \(\theta_N\) from a distribution-defined parameter \(\theta_0\). The distinction is the target and conditioning set, not merely whether the observed frame is numerically finite.
- Section 3 derives the simple-random-sampling-without-replacement example. For a superpopulation mean, the design-conditional variance component contains the FPC, while the between-frame component restores the unconditional variance target. The unconditional variance is not the design-conditional variance.
- Section 6 considers informative unequal-probability sampling without replacement and moment-condition estimators. The theorem gives an asymptotically unbiased/consistent unconditional variance estimator without the design FPC or joint-inclusion probabilities under its stated regularity conditions.
- Section 7 treats stratified multistage designs and general estimating equations. Example 3 explicitly gives the logistic-regression estimating function
  \[
  g(y_i,\theta)=x_i\{Y_i-\operatorname{expit}(x_i^\top\theta)\}.
  \]
  Thus logistic regression is not merely an analogy; it is named explicitly.
- The article's sandwich construction uses the derivative of the estimating equation and the unconditional variance of the estimating-equation total.

### 1.2 What Berger does not automatically settle for this manuscript

The project should compare assumptions and estimands carefully rather than say the two works are identical.

Berger's article:
- develops a broad unconditional inference framework for survey sampling, including informative unequal-probability and multistage designs;
- gives general estimating-equation theory and a logistic-regression example;
- establishes asymptotic properties under stated regularity conditions;
- does not, from the publisher article inspected here, establish the exact finite-frame Monte Carlo discrepancy values in the project's archived table;
- does not validate this project's particular finite-frame logistic solver, separation/failure policy, Hessian-concentration bound, or remainder constants;
- does not independently reproduce this project's T1/T2 experiment.

The manuscript must not overstate these distinctions: the absence of FPC for the unconditional target and the general estimating-equation/logistic setting are already treated in Berger. Any residual contribution must be formulated as a narrower finite-sample, design-specific investigation and then supported by reproducible evidence.

## 2. Earlier and neighbouring literature

### 2.1 Benhin, Rao and Scott — inverse sampling and census regression

Institutional record:
- E. Benhin, J. N. K. Rao, and A. J. Scott (2003), “Undoing Complex Survey Data Structures: Some Theory and Applications of Inverse Sampling,” *Survey Methodology*, Issue 2003002; Statistics Canada catalogue record lists release date 27 January 2004.
- Official record: https://www150.statcan.gc.ca/n1/en/catalogue/12-001-X20030026787

The record describes a combined estimating-equations approach for complex parameters, including ratios and “census” linear and logistic regression parameters. It is relevant to regression estimating equations and repeated subsampling/inverse-sampling ideas. It is not the same as the project's particular validation-sample FPC comparison, but it makes it inappropriate to imply that logistic estimating equations under repeated subsampling are themselves novel.

Bibliographic caution: the earlier audit addendum used the phrase “Rao, Scott and Benhin (2002)” as a literature anchor. The Statistics Canada journal article is a 2003 issue item released in 2004. A 2002 symposium/proceedings item also exists under a related title. The final bibliography must identify the exact version actually cited rather than conflate conference and journal records.

### 2.2 Wang (2025) — two-phase validation/calibration and logistic regression

- Lingxiao Wang (2025), “Using model-assisted calibration methods to improve efficiency of regression analyses using two-phase samples or pooled samples under complex survey designs,” *Biometrics*, 81(3), ujaf092. DOI: 10.1093/biomtc/ujaf092.
- Publisher record: https://academic.oup.com/biometrics/article/81/3/ujaf092/8211797
- PubMed record: https://pubmed.ncbi.nlm.nih.gov/40705495/

This paper studies two-phase samples where a second-phase subsample is drawn from a first-phase sample, and explicitly illustrates the method using logistic regression. It calibrates Phase II weights to Phase I score information, establishes consistency, and develops variance estimation under two-phase and pooled complex designs.

Relevance:
- It is close to validation-sample regression and estimated/calibrated weights.
- It establishes that two-phase logistic-regression inference and variance estimation are active, developed topics.
- It does not appear to be a direct treatment of this project's fixed-frame-versus-regenerated-frame FPC comparison or its exact finite-frame logistic-MLE remainder problem.
- It should be included in the related-work discussion if the manuscript retains two-phase validation language, while carefully explaining the differences in target, design, estimator, and objective.

### 2.3 McCullagh (2008) — sampling bias and logistic models

- Peter McCullagh (2008), “Sampling Bias and Logistic Models,” *Journal of the Royal Statistical Society: Series B*, 70(4), 643–677. DOI: 10.1111/j.1467-9868.2007.00660.x.
- Publisher record: https://academic.oup.com/jrsssb/article/70/4/643/7109508
- Author-hosted PDF: https://www.stat.uchicago.edu/~pmcc/pubs/RSSB2008.pdf

This is foundational background for the distinction between regression conditional on a fixed covariate configuration and regression when the sample and covariates are random under a sampling scheme. It is directly relevant to how the manuscript states its sampling assumptions and target. It should be read before making claims about logistic model parameters under sampling.

### 2.4 Bellec and Koriyama (2024) — without-replacement subsampling in logistic regression

- Pierre C. Bellec and Takuya Koriyama (2024), “Asymptotics of Resampling without Replacement in Robust and Logistic Regression,” arXiv:2404.02070.
- arXiv record: https://arxiv.org/abs/2404.02070

This paper studies proportional-dimensional asymptotics for repeated fixed-size subsampling without replacement from a given dataset, including logistic regression and correlations between estimators fitted on overlapping subsamples. Its focus is high-dimensional subsampling/bagging, not the project's low-dimensional finite-frame validation-sample variance target. It is a useful neighbouring reference, not a direct derivation of the project's FPC formula.

### 2.5 Two-phase validation designs in measurement-error work

Amorim et al. (2021), “Two-Phase Sampling Designs for Data Validation in Settings with Covariate Measurement Error and Continuous Outcome,” describes validation samples as a two-phase sampling problem and compares SRS with more efficient designs using phase-one information. This supports the broad validation-design context, but the target, measurement-error structure, and outcome differ from the current logistic catalogue-inclusion setting.

PubMed Central record: https://pmc.ncbi.nlm.nih.gov/articles/PMC8715909/

## 3. Revised novelty and contribution assessment

### Claims that should be removed or sharply narrowed

Do not claim:
1. that this project first distinguishes finite-population and superpopulation variance targets;
2. that it first explains why an FPC is absent for an unconditional/superpopulation target under without-replacement sampling;
3. that it first extends unconditional estimating-equation variance to logistic regression;
4. that it first studies two-phase validation sampling for regression;
5. that the two-phase SRSWOR combinatorial identity alone establishes a new logistic-estimator variance theorem.

These broad topics have clear prior art, especially Berger (2025), Benhin, Rao and Scott (2003), and Wang (2025).

### Narrower contribution that may remain defensible

A possible contribution, subject to verification, is:

> A finite-sample computational investigation of the accuracy of first-order variance approximations for a finite-frame logistic inclusion-probability estimator under explicitly defined SRSWOR validation designs, contrasting conditional fixed-frame inference with inference averaged over regenerated frames, and documenting how rare events, sampling fractions, model specification, and estimator failures affect the approximation.

This is a candidate contribution statement, not a proven novelty claim. A proper novelty search must still inspect the full relevant literature and verify the paper's actual estimator, simulation protocol, and results.

### What the archived data currently support

The 496-row TSV supports descriptive empirical-to-oracle variance comparisons for the listed settings. It also exposes a small number of unsuccessful fits. It does not establish:
- the Monte Carlo uncertainty of the T2 aggregate comparisons;
- the reasons for the unsuccessful fits;
- the exact generating DGP and random-number streams;
- the validity of the original remainder proof;
- independent implementation reproducibility;
- literature-wide novelty.

The paper must therefore distinguish a reproduced mathematical identity, an archived numerical observation, and a result independently re-executed from source.

## 4. Implications for the paper's structure

A more defensible paper structure would be:

1. **Introduction:** state the applied motivation and the specific finite-sample approximation question. Explicitly acknowledge the unconditional-inference literature.
2. **Estimands and conditioning sets:** define the finite-frame parameter and superpopulation parameter separately. Explain which is fixed and which is random.
3. **Sampling designs:** define T1 and T2 precisely, including the order of frame generation and SRSWOR selection.
4. **First-order theory:** derive the linearized estimating equation and separate conditional design variance from between-frame variance. Position this as a design-specific derivation, not a new general no-FPC principle.
5. **Finite-sample remainder and existence:** state estimator existence/no-separation assumptions, Hessian regularity, and a valid design-appropriate concentration argument.
6. **Simulation design:** state attempted fits, successful fits, failure causes, seeds, frame counts, and within-frame replication.
7. **Results:** report both point estimates and Monte Carlo uncertainty; separate T1 frame-level variability from T2 replicate-level uncertainty.
8. **Discussion:** compare results with Berger (2025), Wang (2025), Benhin et al. (2003), and McCullagh (2008). State exactly what is and is not new.

## 5. Bibliographic entries to verify and add

The following are verified at the publisher/institutional-record level for title, author, and publication metadata. The final LaTeX entries should still be checked against the manuscript's bibliography style and DOI formatting.

- Berger, Y. G. (2025). Unconditional Variance Estimation Under Complex Surveys. *International Statistical Review*, 94(3), 516–542. https://doi.org/10.1111/insr.70001
- Benhin, E., Rao, J. N. K., & Scott, A. J. (2003). Undoing Complex Survey Data Structures: Some Theory and Applications of Inverse Sampling. *Survey Methodology*, issue 2003002. Statistics Canada.
- Wang, L. (2025). Using model-assisted calibration methods to improve efficiency of regression analyses using two-phase samples or pooled samples under complex survey designs. *Biometrics*, 81(3), ujaf092. https://doi.org/10.1093/biomtc/ujaf092
- McCullagh, P. (2008). Sampling Bias and Logistic Models. *Journal of the Royal Statistical Society: Series B*, 70(4), 643–677. https://doi.org/10.1111/j.1467-9868.2007.00660.x
- Bellec, P. C., & Koriyama, T. (2024). Asymptotics of Resampling without Replacement in Robust and Logistic Regression. arXiv:2404.02070.

## 6. Updated blockers and next work

1. Obtain the actual `fpc_paper/paper.tex`, compiled PDF, and bibliography. Repository tree and code search on the inspected FPC checkpoint did not locate `fpc_paper/` or `paper.tex`.
2. Read the full manuscript before making line-level edits; this literature memo must not be mistaken for the paper itself.
3. Obtain the exact code/configuration/seed/logs for the archived 496-row table.
4. Recover T2 replicate-level output; aggregate-only T2 rows are insufficient for replicate-level Monte Carlo uncertainty.
5. Explain the seven implied unsuccessful fits and quantify whether conditioning on fit success changes the estimand.
6. Obtain the later 64-setting independent implementation and report, then audit code independence and exact matching of estimands/configurations.
7. Compare the manuscript's remainder proof with the actual estimator and its fixed-frame SRSWOR design. Use a finite-population concentration theorem where required; do not substitute an IID Hoeffding bound.
8. Reassess the contribution statement after the full literature search, not before.
9. Only then edit and compile the manuscript.

## 7. Final assessment

The theoretical distinction at the heart of the project's T1/T2 framing is established prior art. Berger (2025) is especially important because it explicitly covers unconditional estimating-equation inference and logistic regression. The paper should now be framed as a carefully scoped finite-sample numerical and proof study, if the missing code and manuscript evidence support that narrower contribution. At present, the actual manuscript, simulation source, T2 replicate outputs, and independent implementation remain unavailable in the inspected repository branch. No submission-readiness claim is justified.

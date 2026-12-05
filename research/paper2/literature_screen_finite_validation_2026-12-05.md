# Paper 2 literature screen — finite-frame validation uncertainty

**Prepared:** 2026-12-05  
**Scope:** finite-population validation sampling, nonlinear logistic estimating equations, conditional/unconditional variance, and SRSWOR concentration.  
**Status:** targeted verified screen; not a systematic review.

## 1. Directly important prior art

### Berger (2025), published 4 September 2025
Yves G. Berger, “Unconditional Variance Estimation Under Complex Surveys,” International Statistical Review, 94(3), 516–542. DOI: https://doi.org/10.1111/insr.70001.

The paper develops an unconditional survey-inference framework where both population variables and the sample are random. Its abstract explicitly treats estimating-equation parameters, including generalized linear models, and states that unconditional variance estimation omits finite-population corrections even for large sampling fractions under without-replacement sampling. This is direct prior art for the conditional-versus-unconditional distinction.

**Framing consequence:** Paper 2 must not claim novelty for the generic statement that FPCs appear in conditional design inference but can disappear under an unconditional framework. The possible contribution must be narrower and specifically concern conditional finite-frame logistic-MLE linearization, its remainder, existence, and finite-sample accuracy under a specified validation design.

### Bardenet and Maillard (2015)
Rémi Bardenet and Odalric-Ambrym Maillard, “Concentration inequalities for sampling without replacement,” Bernoulli, 21(3), 1361–1385. DOI: https://doi.org/10.3150/14-BEJ605. Project Euclid article:
https://projecteuclid.org/journals/bernoulli/volume-21/issue-3/Concentration-inequalities-for-sampling-without-replacement/10.3150/14-BEJ605.pdf

The article develops Hoeffding–Serfling and Bernstein–Serfling bounds for sampling without replacement. It is relevant to entrywise concentration of finite-frame score and Hessian sample means. Its inequalities are scalar; an operator-norm statement for a logistic Hessian still requires a justified coordinate union bound, matrix argument, or net.

**Framing consequence:** use SRSWOR-valid concentration, not an IID Hoeffding inequality silently applied to the validation sample.

## 2. Adjacent logistic-likelihood asymptotic literature

### Arratia, Goldstein, and Langholz (2005)
Richard Arratia, Larry Goldstein, and Bryan Langholz, “Local Central Limit Theorems, the High-Order Correlations of Rejective Sampling and Logistic Likelihood Asymptotics,” The Annals of Statistics, 33(2), 871–914. DOI: https://doi.org/10.1214/009053604000000706.
Full article:
https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/rem.pdf

The article develops asymptotics for conditional and unconditional logistic likelihood estimators in unmatched case-control designs, using rejective-sampling dependence structure and high-order local limit results. This is relevant adjacent prior art, but its sampling model and estimand are not identical to fixed-frame SRSWOR validation sampling for a finite-frame inclusion-probability logistic MLE.

**Framing consequence:** avoid broad novelty claims about logistic likelihood asymptotics under dependent sampling. Identify the precise finite-frame estimand, validation design, and remainder result that would distinguish this paper.

## 3. Implications for Paper 2

The defensible potential contribution is not “the FPC is required” or “unconditional inference has no FPC.” Those principles are covered by prior work. A narrower contribution may involve:

1. An explicit fixed-frame finite-population target for inclusion-probability logistic coefficients.
2. A correct SRSWOR linearization whose covariance is exact for the associated one-step estimator.
3. A rigorous, conditional-on-existence control of the nonlinear sample-MLE remainder.
4. Empirical characterization of the probability of a finite sample MLE and the success-conditional covariance distortion when prevalence and validation size are small.
5. Reproducible raw replicate ledgers and independent covariance reconstructions.

Whether this is novel remains unverified. It requires a wider literature search on finite-population logistic regression, survey-weighted estimating equations, validation/subsampling designs, and existence/separation under random subsampling.

## 4. Verified source records

- Berger, DOI 10.1111/insr.70001: https://onlinelibrary.wiley.com/doi/10.1111/insr.70001
- Bardenet & Maillard, DOI 10.3150/14-BEJ605: https://projecteuclid.org/journals/bernoulli/volume-21/issue-3/Concentration-inequalities-for-sampling-without-replacement/10.3150/14-BEJ605.pdf
- Arratia, Goldstein & Langholz, DOI 10.1214/009053604000000706: https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/rem.pdf

This note is not a complete bibliography and does not certify novelty.


## 5. Additional literature retrieved on 2026-12-05

### Demnati and Rao (2004) — directly relevant logistic calibration variance prior art
Abdellatif Demnati and J. N. K. Rao, “Linearization variance estimators for survey data,” *Survey Methodology*, 30(1), 17–26 (2004). Statistics Canada catalogue record: https://www150.statcan.gc.ca/n1/en/catalogue/12-001-X20040016991.

The official Statistics Canada description says the paper develops Taylor-linearization variance estimators for nonlinear finite-population (census) parameters and estimators that are explicit or implicit solutions of estimating equations. It specifically studies logistic-regression parameter estimators with calibration weights and extends the approach to two-phase sampling.

**Consequence:** a generic claim to have introduced Taylor-linearized variance estimation for logistic-regression parameters in survey sampling is not defensible. Paper 2 needs to isolate what is different: the explicitly finite-frame inclusion-model target, an SRSWOR validation subsample, the exact one-step covariance identity, and rigorous treatment of the nonlinear sample-MLE existence/remainder event.

### McCullagh (2008) — sampling-plan effects in logistic models
Peter McCullagh, “Sampling Bias and Logistic Models,” *Journal of the Royal Statistical Society: Series B*, 70(4), 643–677 (2008). DOI: https://doi.org/10.1111/j.1467-9868.2007.00660.x.

The paper analyses how sampling plans affect the distributional structure underlying logistic regression. The work is not the same fixed-frame design-based target studied here, but it is important prior art on the interaction between sample selection and logistic-model inference.

**Consequence:** avoid broad novelty claims concerning sampling bias in logistic regression or the importance of specifying the sampling scheme.

### Abuhasel (2026) — finite-population M-estimation under SRSWOR
Khaled Ali Abuhasel, “A robust methodology for finite population mean estimation based on Generalized M estimation,” *Scientific Reports*, 16, 5182 (2026), published 13 January 2026. DOI: https://doi.org/10.1038/s41598-026-35592-5.

This recent paper derives first-order bias/MSE expressions and studies generalized M-estimation-based finite-population mean estimators under SRSWOR and stratified double sampling. It is not a logistic coefficient estimator and has a different estimand, but establishes that first-order finite-population M-estimation under SRSWOR is an active and recently published topic.

**Consequence:** Paper 2's positioning must be precise about the logistic score, coefficient target, nonlinear MLE existence, and validation-frame conditioning. "Finite-population M-estimation under SRSWOR" alone is not a novelty claim.

### Separation diagnostics in sparse logistic regression
Paul D. Allison? No—do not attribute this source to a guessed author. The verified article is “Separation in Logistic Regression: Causes, Consequences, and Control,” *American Journal of Epidemiology*, 187(4), 864–870 (2018), DOI: https://doi.org/10.1093/aje/kwx299.

The article describes complete/quasi-complete separation, sparse-data contexts, and the possibility of infinite maximum-likelihood estimates. It supports the methodological requirement to make existence/failure reporting explicit. It is not a design-based SRSWOR paper.

## 6. Updated novelty assessment

The literature screen now rules out several overly broad formulations:
- "first use of Taylor linearization for logistic regression under survey sampling" — contradicted by Demnati and Rao (2004);
- "first consideration of sampling-plan effects for logistic models" — contradicted by McCullagh (2008);
- "first finite-population M-estimation under SRSWOR" — contradicted in a broader, non-logistic sense by Abuhasel (2026);
- "first recognition that sparse logistic samples can have non-finite MLEs" — contradicted by established separation literature.

The remaining candidate is narrower and still unproven: a finite-frame, SRSWOR-specific characterization of (i) an exact one-step design covariance, (ii) the nonlinear logistic sample-MLE's existence probability and success-conditioning effects, and (iii) a quantified inverse-Hessian/Taylor remainder under explicit finite-frame regularity assumptions. A systematic search specifically for this exact combination remains necessary.


## 7. Additional targeted web-verified literature (5 December 2026)

### Survey-logistic estimation and design-based precision (SAS/STAT documentation)
The SAS/STAT survey-data inference guide distinguishes finite-population quantities and sample-based pseudo-maximum-likelihood estimation, and explicitly states that design-based precision differs in general from model-based precision. It documents design-based survey logistic regression in the SURVEYLOGISTIC procedure.

- SAS/STAT, “Inference Principles for Survey Data”: https://support.sas.com/documentation/cdl/en/statug/66103/HTML/default/statug_intromod_sect021.htm
- SAS/STAT, “Existence of Maximum Likelihood Estimates” for SURVEYLOGISTIC: https://support.sas.com/documentation/cdl/en/statug/63033/HTML/default/statug_surveylogistic_a0000000352.htm

The SURVEYLOGISTIC existence page explicitly distinguishes complete separation, quasi-complete separation, and overlap, and notes that complete/quasi-complete separation may yield infinite estimates. This confirms that fit-existence monitoring and separation classification are established issues, not by themselves a novelty claim. The implemented Paper 2 separation diagnostic is narrower: it is exact only for an intercept plus one continuous scalar covariate and checks disjoint outcome-class ranges; it is not a multivariable general-purpose algorithm.

### Dey et al. (2025) — systematic review of logistic regression in complex surveys
Devjit Dey et al., “The proper application of logistic regression model in complex survey data: a systematic review,” *BMC Medical Research Methodology*, 25, 15 (22 January 2025). DOI: 10.1186/s12874-024-02454-5. Open access: https://pmc.ncbi.nlm.nih.gov/articles/PMC11752662/

The review describes weighted/pseudo-maximum-likelihood logistic regression, survey weights, stratification and clustering, and standard-error adjustment through Taylor linearization or resampling. It provides a broad methodological overview rather than the same conditional finite-frame SRSWOR inclusion-model problem.

**Consequence:** generic statements that logistic regression in complex surveys requires sampling-design-aware variance estimation are well established.

### Šinkovec, Geroldinger, and Heinze (2019) — separation under sparse logistic samples
Hana Šinkovec, Angelika Geroldinger, and Georg Heinze, “Bring More Data!—A Good Advice? Removing Separation in Logistic Regression by Increasing Sample Size,” *International Journal of Environmental Research and Public Health*, 16(23), 4658 (22 November 2019). DOI: 10.3390/ijerph16234658. https://www.mdpi.com/1660-4601/16/23/4658

This simulation study addresses finite-sample MLE non-existence under separation, especially with unbalanced outcomes and small samples. It compares increasing sample size until separation disappears with Firth correction, finding the latter more cost-efficient in most studied scenarios. It is not an SRSWOR finite-frame design paper, but is direct prior art for rare-event separation and the importance of not silently treating fit failure as ordinary non-convergence.

### Wang, Zhu, and Ma (2018) — logistic subsampling
HaiYing Wang, Rong Zhu, and Ping Ma, “Optimal Subsampling for Large Sample Logistic Regression,” *Journal of the American Statistical Association*, 113(522), 829–844 (2018). DOI: 10.1080/01621459.2017.1292914. Open article: https://pmc.ncbi.nlm.nih.gov/articles/PMC6075720/

The paper develops consistency/asymptotic normality and optimal probability designs for subsampling logistic-regression data in massive-data settings. Its subsampling framework is adjacent rather than identical to conditional fixed-size SRSWOR from a realized finite validation frame; the exact sampling design must be checked in the full paper before claiming any direct equivalence.

### Reaffirmed novelty boundaries

The new sources further rule out broad positioning around (i) general survey-design-aware logistic regression, (ii) generic Taylor linearization or replication-based standard errors, and (iii) existence/separation problems in rare-event logistic MLE.

The candidate contribution remains sharply limited to a conditional, realized-finite-frame, fixed-size SRSWOR validation design: the exact one-step covariance identity, matched-draw nonlinear-MLE/one-step comparisons, and a rigorous characterization of finite-MLE existence and nonlinear remainder. The deterministic scalar-eigenvalue certificate tested on 48,000 draws passed zero times and is empirically vacuous in the tested designs; this is a negative finding that motivates an information-geometric proof route, not a validated practical classifier.

This remains a targeted literature update and does not certify novelty.


## 8. Additional primary-source screening

### Morel (1989) — early logistic regression under complex survey designs
Jorge G. Morel, “Logistic Regression Under Complex Survey Designs,” *Survey Methodology*, 15(2), 203–223 (December 1989). Official Statistics Canada PDF: https://www150.statcan.gc.ca/n1/pub/12-001-x/1989002/article/14567-eng.pdf.

The abstract explicitly presents consistent estimation of generalized logistic-function parameters and their asymptotic covariance under complex survey designs, including a Taylor-series covariance method and a small-sample correction. It compares this approach with maximum likelihood that ignores the survey design.

**Consequence:** survey-design-aware logistic regression and Taylor-based covariance estimation have a long history. Paper 2 cannot claim these broad ideas as new.

### Graubard and Korn (2011) — conditional logistic regression with survey data
Barry I. Graubard and Edward L. Korn, “Conditional Logistic Regression With Survey Data,” *Statistics in Biopharmaceutical Research*, 3(2), 398–408 (2011; online 2012). DOI: 10.1198/sbr.2010.10002.

This work considers clustered observations and complex survey selection with differential inclusion probabilities. It discusses weighted estimation, bias when within-cluster sample sizes are small, a weighted pseudo-pairwise likelihood alternative, and design-based variance estimators.

**Difference from Paper 2:** their conditional likelihood removes cluster effects and uses joint inclusion probabilities for pairs. It is not the unconditional logistic inclusion-probability coefficient target defined on a realized finite validation frame under fixed-size SRSWOR. Still, it is relevant prior art for likelihood-based logistic inference in probability samples.

### Optimal surrogate-assisted sampling for outcome validation (2025)
“Optimal Surrogate-Assisted Sampling for Cost-Efficient Validation of Electronic Health Record Outcomes,” *Statistics in Medicine*, DOI: 10.1002/sim.70095. Open full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC12097881/.

The paper studies outcome validation in logistic regression and formulates a general validation subsampling algorithm. The full-text methods state that the validation sample is drawn **with replacement** and estimates are fit using inverse sampling-probability weights. This differs from the present fixed-size SRSWOR finite-frame validation design, but it is modern direct adjacent work on the role of validation sampling in logistic regression.

**Consequence:** Paper 2 needs to describe the fixed-size without-replacement design explicitly and should not imply novelty for validation sampling plus logistic regression in general.

## 9. Refined scope statement

The increasingly well-established prior art now includes:
- complex-survey logistic regression and Taylor covariance (Morel 1989; Demnati & Rao 2004, 2010);
- sampling-plan effects in logistic models (McCullagh 2008);
- survey conditional-logistic likelihood and design-based variance (Graubard & Korn 2011);
- unconditional estimating-equation variance (Berger 2025);
- modern surrogate-assisted logistic outcome validation, using with-replacement sampling (2025);
- sparse-data separation and finite-MLE existence issues.

A defensible research question must therefore be narrowly framed around the **conditional finite-frame estimand and fixed-size SRSWOR design**, not around generic survey logistic regression or the generic use of FPCs. The empirical program's most distinctive evidence so far is the matched-draw comparison of the nonlinear sample MLE to the exact one-step estimator, together with explicit MLE existence/failure accounting across finite frames and validation fractions. The theoretical contribution remains pending a non-vacuous, rigorous finite-MLE remainder argument; the scalar certificate was empirically vacuous, and the information-whitened certificate experiment is not yet adjudicated.

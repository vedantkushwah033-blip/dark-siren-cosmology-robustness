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

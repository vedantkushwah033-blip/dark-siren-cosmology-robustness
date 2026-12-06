# Paper 2 — critical literature review, novelty assessment, and journal strategy

**Prepared:** 2026-12-06  
**Manuscript:** *Uncertainty Quantification for Estimated Inclusion Probabilities under Finite-Population Validation Sampling*  
**Scope:** Paper 2 only. This is a targeted critical literature screen, not a formal systematic review. The review uses indexed-paper method/contribution/limitation extraction, available primary abstracts and official journal/publisher descriptions. Some paywalled full texts were not available for complete theorem-by-theorem verification.

## 1. Executive verdict

The current Paper 2 is **not yet a top-tier statistical-journal paper**. The most defensible contribution is potentially a conditional finite-frame SRSWOR theory for a nonlinear logistic M-estimator: the finite-frame target, the probability that an ordinary sample MLE exists, and a usable non-asymptotic remainder/uncertainty guarantee. That combination is not established by the simulations alone, and its novelty has not yet been demonstrated against all adjacent work.

Several components are already established:
- Complex-survey variance theory for implicitly defined regression and logistic estimators.
- Taylor linearization for logistic-regression coefficients, including calibration weights and two-phase sampling.
- Logistic likelihood asymptotics under fixed-size/rejective sampling and case-control designs.
- Logistic regression with validation subsampling.
- Separation/overlap characterizations and high-dimensional MLE-existence phase transitions.
- General finite-sample and self-concordant Taylor bounds for logistic MLEs.

Therefore, Paper 2 must not claim novelty for “the FPC in logistic regression,” “Taylor linearization for a logistic estimator,” “validation sampling for logistic regression,” “separation can cause an infinite MLE,” or “a derivative bound controls a logistic Taylor remainder.”

The strongest possible new result would be a theorem for **a fixed realized finite frame and fixed-size SRSWOR validation sampling** that delivers: (i) a finite-frame estimand, (ii) a finite-sample or non-asymptotic probability bound for ordinary sample-MLE existence, (iii) a quantitatively useful nonlinear remainder/coverage guarantee, and (iv) a variance/interval procedure whose performance is verified on matched validation draws and real data.

## 2. A crucial terminology correction

The manuscript must distinguish two different probabilities:

- Let (V_i) be the indicator that frame unit (i) is selected into the validation sample (S). Under SRSWOR of size (n) from (M) units, the design inclusion probability is exactly (Pr_d(V_i=1)=n/M). It is known, not estimated by logistic regression.
- Let (R_i) be the event/inclusion/response indicator whose propensity is modelled by (p_i(\beta)=\operatorname{expit}(x_i^\top\beta)). This is a modelled frame-inclusion or response propensity, not the SRSWOR validation design probability.

If the intended target is the probability that a unit entered a parent catalogue, state that explicitly and call it a **frame-inclusion propensity** or **catalogue-inclusion propensity**. Avoid using the bare phrase “inclusion probability” without identifying which sampling stage it belongs to. The current synthetic generator uses Bernoulli labels (R_i\sim\operatorname{Bernoulli}(\operatorname{expit}(x_i^\top\beta_{gen}))), then samples a validation subset. The manuscript should define the two stages separately in its first page.

Also distinguish:
- the generator coefficient (\beta_{gen});
- the realized-frame pseudo-true/logistic census coefficient (\beta_F), which solves the full-frame score equation;
- the sample MLE (\hat\beta_S) based on validation labels;
- the estimated model probabilities (p_i(\hat\beta_S)).

These are different objects. The full-frame coefficient is an oracle finite-population estimand in simulation; its use does not mean it is available to the analyst in an actual validation study.

## 3. Prior-art comparison

| Paper | What it already establishes | Sampling/estimand distinction from Paper 2 | Consequence for novelty |
|---|---|---|---|
| Binder (1983), “On the variances of asymptotically normal estimators from complex surveys,” *International Statistical Review* 51, 279–292, DOI 10.2307/1402588 | General design-based variance theory for estimators defined implicitly; explicitly shows applications to logistic regression, linear regression and log-linear models. | General complex survey designs and asymptotically normal estimators; not the same narrowly specified validation-subsample problem. | The existence of a design-based variance framework for implicitly defined logistic estimators is old. A new FPC/Taylor formula alone is not a contribution. |
| Demnati & Rao (2004), “Linearization variance estimators for survey data,” *Survey Methodology*; official Statistics Canada record | Taylor-linearization variance estimators for estimators defined explicitly or implicitly by estimating equations; logistic-regression parameter estimators with calibration weights; extensions to two-phase sampling. | General survey-weight/calibration setting, not specifically the conditional realized-frame SRSWOR target in Paper 2. | Very close prior art for the variance/linearization part. Paper 2 must add something beyond applying the general machinery to one logistic setup. |
| McCullagh (2008), “Sampling Bias and Logistic Models,” *JRSS-B*, DOI 10.1111/j.1467-9868.2007.00660.x | Shows that sampling plans can change the conditional response distribution underlying logistic regression; natural sampling schemes can induce a mismatch relative to a fixed-covariate regression model. | Focuses on sampling-plan effects and correlated binary outcomes rather than a finite-frame validation-sample remainder. | Do not claim to be first to study sampling-plan effects in logistic regression. |
| Arratia, Goldstein & Langholz (2005), “Local central limit theorems, the high-order correlations of rejective sampling and logistic likelihood asymptotics,” *Annals of Statistics* 33(2), 871–914, DOI 10.1214/009053604000000706 | Develops high-order correlation results for rejective/weighted fixed-size sampling (SRS is a special case) and uses them for asymptotic information, consistency and asymptotic normality of conditional and unconditional logistic likelihood estimators in unmatched case-control designs with equal-size control sets. | Case-control/control-selection likelihood and asymptotic regime; not the same finite-frame pseudo-MLE target and sample-specific deterministic remainder certificate. | This is a major overlap on fixed-size sampling without replacement and logistic likelihood asymptotics. Any novelty claim must be narrowly differentiated from it. |
| Schill, Jöckel, Drescher & Timm (1993), “Logistic analysis in case-control studies under validation sampling,” *Biometrika* 80(2), 339–352, DOI 10.1093/biomet/80.2.339 | Logistic estimating equations for case-control data with two-stage validation when covariates are missing or measured with error; derives consistency, asymptotic normality and a variance formula. | Validation is within case-control sampling; proxy variables are finite-category and measurement error is nondifferential. | Logistic validation subsampling is established. Paper 2 must differentiate its SRSWOR finite-frame estimand and existence/remainder theory. |
| Breslow & Holubkov (1997), “Maximum Likelihood Estimation of Logistic Regression Parameters under Two-phase, Outcome-dependent Sampling,” *JRSS-B* 59(2), 447–461, DOI 10.1111/1467-9868.00078 | ML estimation of logistic coefficients for a hybrid two-phase outcome-dependent sampling design; validation subsampling based on a discrete surrogate; compares ML with pseudo-/weighted-likelihood alternatives. | Outcome-dependent stratified/two-phase sample and measurement-error problem, not simple random validation from a fixed realized frame. | A major prior paper for logistic ML under validation/two-phase designs. |
| Bonnéry, Breidt & Coquet (2018), “Asymptotics for the maximum sample likelihood estimator under informative selection from a finite population,” *Bernoulli* 24(2), 929–955, DOI 10.3150/16-BEJ809 | Gives a precise asymptotic framework for informative selection from finite populations; establishes consistency and asymptotic normality of maximum sample likelihood estimators, allows nuisance selection parameters, and combines model- and design-based variance ideas. | A weighted sample-likelihood/selected-distribution framework across informative selection schemes, not the same conditional SRSWOR validation estimand. | Finite-population likelihood inference and informative sampling are already active theoretical territory. “Finite population + likelihood” is not novel by itself. |
| Rader et al. (2017), “Bias-corrected estimates for logistic regression models for complex surveys,” *Statistical Methods in Medical Research* 26(5), 2257–2269, DOI 10.1177/0962280215596550 | Shows weighted estimating equations can be markedly biased for rare outcomes, interactions and subgroups; proposes bias-corrected WEEs; includes simulation and a Nationwide Inpatient Sample application. | Complex stratified/cluster survey and WEE bias correction, not the fixed-frame SRSWOR MLE remainder. | Rare-outcome bias and convergence issues under complex surveys are already recognized. The current rare-event simulation needs a stronger result. |
| Candès & Sur (2020), “The Phase Transition for the Existence of the Maximum Likelihood Estimate in High-Dimensional Logistic Regression,” *Annals of Statistics*, DOI 10.1214/18-AOS1789 | Sharp high-dimensional Gaussian-covariate phase transition for existence/nonexistence of logistic MLE when (p/n\to\kappa). | Superpopulation Gaussian design and proportional high-dimensional limit, not conditional SRSWOR from a fixed finite frame. | MLE-existence probability is a major, well-developed research topic. A new existence result must exploit the finite-frame design conditioning, not simply restate separation risk. |
| Chardon, Lerasle & Mourtada (2024 preprint), “Finite-sample performance of the maximum likelihood estimator in logistic regression,” arXiv:2411.02137 | Non-asymptotic existence and excess-logistic-risk guarantees for Gaussian and some non-Gaussian covariates, plus misspecification and Bernoulli-design analysis. | Random covariate/response models and predictive risk, not fixed-frame SRSWOR. | Finite-sample MLE existence guarantees already exist. A finite-frame extension needs a clearly new design-based bound. |
| Bellec & Koriyama (2024 preprint), “Asymptotics of resampling without replacement in robust and logistic regression,” arXiv:2404.02070 | Proportional-regime asymptotics for correlations between logistic fits on fixed-size subsets of an observed data matrix; implications for bagging and choosing subsample ratios. | High-dimensional random-design/bagging estimand, not finite-frame survey inference for a census logistic coefficient. | Random subsets without replacement for logistic estimators are already being studied. Clarify why Paper 2 is a different inferential target. |
| Bach (2010), “Self-concordant analysis for logistic regression,” *Electronic Journal of Statistics* 4, 384–414, DOI 10.1214/09-EJS521 | Uses logistic third-derivative control to derive global/local Taylor bounds and non-asymptotic results, including regularized logistic regression. | Optimization/statistical learning setting rather than finite-population SRSWOR uncertainty. | Generic Hessian-Lipschitz/Taylor remainder control is not new. The interval-specific finite-frame certificate may be a novel specialization, but it needs comparison with this general machinery. |
| Sablica, Hornik & Rusch (2026 preprint), “The Geometry of Existence and Uniqueness of Maximum Likelihood Estimation in Categorical Response Models,” arXiv:2610.08100 | A common overlap criterion for MLE existence in a family of latent-polyhedral categorical models; gives an LP method to diagnose separation; binary logistic existence is treated as a solved special case. | Geometry/diagnostics for existence, not a fixed-frame SRSWOR probability law or remainder bound. | Existence/overlap diagnostics are not a new contribution; this recent preprint also needs to be cited in a 2026 manuscript. |

### Direct sources

- Binder: https://doi.org/10.2307/1402588
- Demnati & Rao official Statistics Canada record: https://www150.statcan.gc.ca/n1/en/catalogue/12-001-X20040016991
- McCullagh: https://doi.org/10.1111/j.1467-9868.2007.00660.x
- Arratia et al.: https://doi.org/10.1214/009053604000000706
- Schill et al.: https://doi.org/10.1093/biomet/80.2.339
- Breslow & Holubkov: https://doi.org/10.1111/1467-9868.00078
- Bonnéry et al.: https://doi.org/10.3150/16-BEJ809
- Rader et al.: https://doi.org/10.1177/0962280215596550
- Candès & Sur: https://doi.org/10.1214/18-AOS1789
- Chardon et al.: https://arxiv.org/abs/2411.02137
- Bellec & Koriyama: https://arxiv.org/abs/2404.02070
- Bach: https://doi.org/10.1214/09-EJS521
- Sablica et al.: https://arxiv.org/abs/2610.08100

## 4. What the current experiments do and do not establish

Current reproducible result:
- Six finite frames, (M=1500), five rare-event frames and one reference frame.
- (n\in\{100,300,600,1000,1200,1350\}), 2,000 SRSWOR draws per frame/size, 72,000 attempts.
- 69,342 ordinary sample-MLE fits succeeded; 2,658 failed (2,487 all-zero, 160 complete separation, 11 line-search failures).
- The interval-sharp deterministic sufficient condition passed 3,569/72,000 (4.9569% of attempts; 5.1470% of successful fits).
- Zero certified mathematical/numerical failures and zero observed certified remainder violations; largest observed remainder/bound ratio 0.06886.
- The full RNG replay audit regenerated all six finite frames and all 72,000 SRSWOR samples, checked membership hashes, recomputed Hessians and interval bounds, and refit all 72,000 sample MLEs. Run 47491244829 is recorded in the execution note.

What this does **not** establish:
1. No non-asymptotic probability theorem has yet been proved for the chance that the ordinary sample MLE exists.
2. A zero observed certificate violation in 3,569 certified draws is an empirical validation of the implementation; the deterministic proposition, not the Monte Carlo, is what would justify the guarantee.
3. The pass rate is not an MLE-existence probability. It is the sensitivity/pass frequency of a conservative sufficient condition. It is strongly frame-dependent: 16.175% in the reference frame versus 1.008%–3.517% across the rare frames.
4. The simulation is only an intercept-plus-one-continuous-covariate model (two coefficients). This is too narrow for broad claims about high-dimensional logistic regression.
5. No real survey/administrative-data application or estimated-propensity interval-coverage study is yet in the paper.
6. The exact one-step covariance identity is conditional on the realized frame and exact for the linear one-step estimator. It is not the exact covariance of the nonlinear sample MLE.
7. The oracle covariance uses full-frame (A_M) and (S_{u,M}), which are unavailable in an actual validation problem when the nonsampled labels are unobserved. A practically estimable variance procedure is needed.
8. The present report mainly studies coefficient covariance and MLE existence; it does not yet provide calibrated confidence intervals or simultaneous uncertainty bands for the unit-level probabilities (p_i(\hat\beta)).

## 5. The most important mathematical opportunity

The most promising route is to move beyond the current sample-by-sample sufficient certificate and develop **finite-population probability theory for the MLE-existence event under SRSWOR**.

### 5.1 Exact one-dimensional finite-frame separation probability

For an intercept plus one continuous covariate, ordinary logistic MLE existence is equivalent to overlap of the sampled covariate ranges for the two response classes (after handling all-zero/all-one samples). Because the validation set is a uniform subset of a fixed finite frame, the probability of each separation pattern is a finite combinatorial probability. Develop an exact dynamic-programming or order-statistic formula conditional on the realized finite frame, and compare it with the Monte Carlo failure rate.

This would turn the current 1-D range diagnostic into a design-exact probability result rather than just a counter in a simulation.

### 5.2 Multivariate extension through convex geometry

For (p>1), finite logistic MLE existence is characterized by overlap of the class convex hulls (with the appropriate relative-interior condition). Under SRSWOR from a fixed realized frame, study the probability that the sampled positive and negative convex hulls fail to overlap. A useful theorem could bound this probability in terms of:
- the finite-frame overlap margin / depth;
- the smallest eigenvalue of the frame logistic information;
- maximum or tail covariate norms and leverage;
- the number of positive and negative frame units;
- the sample fraction (n/M).

This has a much more distinctive finite-population character than another generic separation simulation. Candes–Sur and the 2026 categorical-response geometry paper make it essential to state the finite-frame/SRSWOR distinction precisely.

### 5.3 A finite-sample nonlinear-MLE remainder theorem

The interval-sharp local Hessian argument is a useful lemma. Its next step should be a probability statement under SRSWOR:
- use finite-population concentration for the score mean (\bar u_S);
- use matrix concentration / coordinatewise concentration for (H_S(\beta_F)-A_M);
- combine these with the localized interval derivative bound;
- derive an explicit upper bound for the probability that the localization/existence/remainder event fails.

The target is not only a deterministic inequality on a realized sample but a theorem such as
[
\Pr_d\{\text{no finite MLE or }\|r_S\|>\varepsilon\mid F_M\}
\le \delta(M,n,\text{frame regularity}),
]
with all constants and finite-population correction terms explicit. If the bound is too loose, state that and improve the conditions rather than presenting a weak bound as a major result.

### 5.4 Correct uncertainty for the actual target

The paper needs a feasible variance/interval procedure for the unknown finite-frame target (\beta_F). The exact oracle covariance of the one-step expansion is not itself a field-ready estimator when the full-frame labels are unobserved. Construct and evaluate a plug-in/design-based procedure, carefully distinguishing:
- conditional design covariance given the realized frame;
- unconditional variance when the frame itself is regenerated;
- the distribution conditional on successful existence of the sample MLE;
- a penalized/Firth estimator (which changes the estimand) versus the ordinary MLE.

For the headline “uncertainty quantification for inclusion probabilities,” add coverage and calibration results for (p_i(\hat\beta)), finite-population totals such as (\sum_i p_i(\hat\beta)), and perhaps simultaneous bands over units. Delta-method intervals alone may be too weak; assess finite-sample coverage under rare events and separation.

## 6. Prioritized upgrade plan

### Priority 1 — fix scope and estimand
Write the two sampling stages and all target quantities unambiguously. Define the validation inclusion indicator separately from the modelled frame-inclusion/response indicator. Define the full-frame coefficient as a finite-population pseudo-true parameter. Explain that it is oracle-known only in the simulation.

### Priority 2 — develop a theorem that changes what practitioners can do
Aim for an SRSWOR finite-frame non-asymptotic bound for the ordinary logistic MLE's existence and nonlinear remainder. The one-dimensional exact finite-frame separation probability is a tractable first result; the multivariate extension is the high-value target. Include finite-population concentration and the sampling fraction explicitly.

### Priority 3 — generalize beyond two coefficients
At minimum, test (p=3,5,10) and a broader range of frame sizes, with predictors drawn from realistic bounded, heavy-tailed, correlated and high-leverage finite frames. Separate fixed-(p) asymptotics from proportional (p/n) regimes. Benchmark the geometry-based existence diagnostic with linear programming.

### Priority 4 — add genuinely usable uncertainty quantification
Compare:
- the nonlinear sample MLE;
- the all-draw one-step expansion;
- standard survey-weighted pseudo-MLE / Taylor linearization;
- replicate-weight/jackknife or bootstrap methods that respect SRSWOR;
- Firth/bias-reduced logistic regression as a sensitivity estimator, clearly noting that it is not the same ordinary-MLE target.

Report design bias, covariance-matrix error, 95% coverage, interval length, failure probability, conditional-on-success distortions, and probability-scale calibration.

### Priority 5 — add an application that makes the method matter
Use a fully observed finite frame from an administrative/survey setting or a well-documented public dataset where labels can be deliberately masked to create an actual validation exercise. Keep the frame fixed, repeatedly draw validation samples without replacement, and compare predicted inclusion/response probabilities and uncertainty against the known full-frame benchmark. The example should motivate a decision someone genuinely needs to make, not merely reproduce the synthetic design.

### Priority 6 — reproducibility and exposition
Retain the GitHub raw ledgers, seed manifests, hashes, independent RNG replay, and audit logs. Add a compact, auditable notebook/script for the final tables and figures. Make the proof independent of implementation details; the simulation should test the theorem, not be used to invent it.

## 7. What would be genuinely high-impact?

A convincing stronger paper would contain all three:
1. **A new finite-population SRSWOR theorem** for existence/separation probability or an explicit nonlinear-MLE remainder/coverage guarantee, beyond Binder/Demnati–Rao and beyond random-design high-dimensional phase-transition results.
2. **An estimable uncertainty procedure** with demonstrated finite-sample coverage for frame-inclusion propensities under realistic rare-event regimes, including failures.
3. **An application** showing a meaningful improvement over existing survey-logistic, two-phase validation, and separation-aware methods.

A local derivative constant refinement plus many simulation replicates is not enough to outrank the prior work. The best path is a new finite-frame design-based existence/remainder theorem and its usable inference procedure. No journal outcome or admissions outcome can be guaranteed.

## 8. Journal and publisher strategy

The publisher is not the source of prestige; the **journal and its editorial bar** matter.

| Journal | Publisher / society | Fit and submission bar for this manuscript |
|---|---|---|
| *The Annals of Statistics* | Institute of Mathematical Statistics (IMS) | Highest reach for a genuinely important theorem in modern mathematical statistics. The journal explicitly emphasizes importance and originality. Current paper is far too narrow; a finite-frame non-asymptotic separation/existence theorem with broad significance could make it a stretch target. |
| *Journal of the Royal Statistical Society: Series B (Statistical Methodology)* | Oxford University Press, on behalf of the Royal Statistical Society | Probably the most natural top-tier stretch if the work develops a general inferential method, has theory directed to statistical methodology, and demonstrates a real data problem. The editors explicitly say routine special cases, routine simulation, and purely mathematical theory without methodological relevance are likely to be rejected. |
| *Journal of the American Statistical Association (JASA)* | Taylor & Francis, published on behalf of the American Statistical Association | Broad top-tier outlet for statistical theory, methods and applications. A feasible estimator and intervals, general theory, strong simulation and a compelling application are needed; a narrow diagnostic certificate is insufficient. |
| *Biometrika* | Oxford University Press in partnership with the Biometrika Trust | Excellent fit for a sharp original methodological/theoretical contribution with direct or potential application value. A rigorously new finite-sample theorem could fit; current narrow simulation is not enough. |
| *Bernoulli* | Bernoulli Society for Mathematical Statistics and Probability | Strong option if the paper becomes primarily a transferable probability/statistical-theory result. The journal stresses original ideas and motivation, not technical execution alone. |
| *Journal of Survey Statistics and Methodology (JSSAM)* | Oxford University Press; sponsored by AAPOR and ASA | Best topical fit for a strong survey/validation sampling methodology paper. It welcomes theoretical and applied work when theory is motivated by an important applied survey problem and applied results are generalizable. It is a respected specialist journal, not a consolation prize. |
| *Survey Methodology* | Statistics Canada | Strong specialist outlet for a well-developed, useful finite-population survey method; peer reviewed and open access. Especially appropriate if the contribution centers on design-based inference, estimation and survey nonresponse/validation. |
| *Journal of Statistical Planning and Inference* | Elsevier | Reasonable specialist target for rigorous sampling-design, inference and asymptotic results if the paper has a solid theorem but narrower practical reach. |
| *Statistical Methods in Medical Research* | SAGE | Only a natural target if the paper is anchored by a real biostatistical/medical validation problem and a generalizable method; the current purely synthetic study is not a strong fit. |

### My recommended order

- **If the finite-frame probability theorem and practical intervals become genuinely general:** submit first to *JRSS-B* or *JASA*; consider *Biometrika* depending on the method's conceptual novelty. *Annals of Statistics* is a reach only if the theorem itself is a major advance in finite-population probability or statistical theory.
- **If the main contribution stays a conditional finite-frame survey method with a solid but specialized theorem:** *JSSAM* is the best first target; *Survey Methodology* is a very credible specialist alternative; *Journal of Statistical Planning and Inference* is another option.
- **If it becomes principally a mathematical theorem with broad probability insight:** *Bernoulli* is appropriate.
- Do not submit the same manuscript to multiple journals simultaneously.

Official journal scope:
- Annals of Statistics: https://imstat.org/journals-and-publications/annals-of-statistics/
- JRSS-B: https://academic.oup.com/jrsssb/pages/about
- JASA: https://www.tandfonline.com/journals/uasa20
- Biometrika: https://academic.oup.com/biomet/pages/publishing-in-biometrika
- Bernoulli: https://www.bernoullisociety.org/publications/bernoulli-journal/bernoulli-journal-aims-and-scope
- JSSAM: https://academic.oup.com/Jssam/pages/About
- Survey Methodology: https://www150.statcan.gc.ca/n1/pub/12-001-x/index-eng.htm
- Journal of Statistical Planning and Inference: https://shop.elsevier.com/journals/journal-of-statistical-planning-and-inference/0378-3758

## 9. Suggested title

The current title risks confusing validation-design inclusion probabilities with modelled frame-inclusion propensities. A clearer option is:

**“Finite-Population Inference for Logistic Frame-Inclusion Propensities under SRSWOR Validation: MLE Existence and Nonlinear Uncertainty.”**

If the paper ultimately proves an SRSWOR existence-probability theorem, put that theorem first in the title/abstract. Do not advertise “uncertainty quantification” unless the paper includes a feasible interval/variance procedure and coverage study.

## 10. Review process and source-access limitations

The first literature screen used SciSpace paper search and methods/contribution/limitations extraction, together with official publisher and Statistics Canada source records. Consensus research could not run because the connected account reported exhausted usage for this billing period; Elicit could not run because the connected account plan does not include API access. Consequently this is a targeted critical screen, **not yet a systematic review and not a complete full-text audit of every paper**. The references above identify the nearest prior art and should be read in full before a novelty claim is finalized.

**Bottom line:** the current interval-sharp simulation is a useful verified lemma/implementation result, but it is not yet more impactful than Binder, Demnati–Rao, Arratia et al., or the modern logistic-existence literature. To make it competitive for JASA/JRSS-B/Biometrika, the project needs a new fixed-frame SRSWOR probability theorem, a feasible uncertainty procedure, and a compelling application. For the current direction, JSSAM is the best topical match.

# Phase 7: literature comparison and novelty assessment (2026-12-13)

Scope: Track A only (independent-validation Poisson-Gamma-Beta count model, estimand = unseen count u). Track B (the repository's disjoint-validation logistic inclusion model) is **not** assessed here and nothing is merged. No theorem or model was changed; no manuscript text is written. The exploratory exact-enumeration results (FPC-BMC-EXACT-001) are not used as evidence.

## 0. How the reading was done (limits that matter)
Papers were read through the WebFetch tool, which returns answers from a small summarising model, not raw PDF text I read myself. Coverage: Ritov et al. ~98% of the text; Pompe et al. characters 0-200,000 of 263,030 (theorem statements seen through summary); Morikawa et al. 100,000 of 112,903; Liao-Zigler, Jacob et al., Frazier-Nott, Banerjee, Raftery (a 1987 working-paper version, OCR garbled) as single-pass summaries; Ericson (1969) returned only a JSTOR cover page, so its content is **not read**. Search was ~15 web queries, not a systematic review (no Web of Science / MathSciNet / Google Scholar, no hand search of *Bayesian Analysis* volumes). **Absence of a hit is weak evidence.** Anyone citing these works must re-read the PDFs.

## 1. Bibliographic verification
| Work | Verified details | Status |
|---|---|---|
| Morikawa, Kim, Chang. *Coherent and robust Bayesian inference under informative sampling via sample-level weight models* | arXiv:2609.16225 ([arxiv.org/abs/2609.16225](https://arxiv.org/abs/2609.16225)); venue, year, DOI not shown on the page | Preprint; no journal found |
| Pompe, Kasprzak, Jacob. *Asymptotics of cut distributions and robust modular inference using Posterior Bootstrap* | arXiv:2110.11149 ([link](https://arxiv.org/abs/2110.11149)); versions up to v4; the "2021" is the v1 date. Authors are **three**, not "Pompe et al." as a two-author paper | Preprint; journal publication not found |
| Liao, Zigler. *Uncertainty in the design stage of two-stage Bayesian propensity score analysis* | arXiv:1809.05038; DOI 10.1002/sim.8486 ([doi.org](https://doi.org/10.1002/sim.8486)) from an index listing; journal is *Statistics in Medicine*; year/volume/pages not confirmed (I believe 2020) | DOI from index listing |
| Ritov, Bickel, Gamst, Kleijn. *The Bayesian analysis of complex, high-dimensional models: can it be CODA?* | *Statistical Science* 29(4):619-639, 2014 (page-confirmed); DOI 10.1214/14-STS483 carried from earlier session, **not shown on the page this session** | Journal paper |
| Plummer. *Cuts in Bayesian graphical models* | *Stat. Comput.* 25:37-43, 2015, DOI 10.1007/s11222-014-9503-z ([link](https://doi.org/10.1007/s11222-014-9503-z)) | Verified |
| Jacob, Murray, Holmes, Robert. *Better together? Statistical learning in models made of modules* | arXiv:1708.08719 ([link](https://arxiv.org/abs/1708.08719)); journal not found | Preprint |
| Frazier, Nott. *Posterior risk of modular and semi-modular Bayesian inference* | arXiv:2301.10911 ([link](https://arxiv.org/abs/2301.10911)); venue not stated | Preprint |
| Zigler et al. *Model feedback in Bayesian propensity score estimation* | *Biometrics* 69(1):263-273, 2013, DOI 10.1111/j.1541-0420.2012.01830.x | Verified from page |
| McCandless et al. *Cutting feedback in Bayesian regression adjustment for the propensity score* | *Int. J. Biostat.* 6(2), 2010 (title confirmed by search; author list from memory) | Partial |
| Raftery. *Inference for the binomial N parameter: a hierarchical Bayes approach* | *Biometrika* 75(2), 1988 (details from memory); the version I read is a 1987 report "Bayes empirical Bayes approach" | Partial |
| Ericson. *Subjective Bayesian models in sampling finite populations* | *JRSS B* 31(2):195-233, 1969 | Citation verified; **content not read** |
| Banerjee. *Finite population survey sampling: an unapologetic Bayesian perspective* | arXiv:2306.10635 ([link](https://arxiv.org/abs/2306.10635)); venue not stated | Preprint |
| Royle. *N-mixture models for estimating population size from spatially replicated counts* | *Biometrics* 60:108-115, 2004 (page range from index); DOI not verified | Partial |
| Little. *Calibrated Bayes: a Bayes/frequentist roadmap* | *Am. Statistician* 60(3):213-223, 2006 | Verified (index) |
| Ghosh, Meeden. *Bayesian methods for finite population sampling*, Chapman & Hall, 1997 | catalogue record only | Not read |

## 2. Full-text comparison (what each paper actually does)
| Paper | Model | Inferential target | Relation to Track A |
|---|---|---|---|
| Morikawa-Kim-Chang | superpopulation regression under informative (Poisson) sampling; weights modelled at sample level; no validation sample | regression parameters theta | Closest *survey-Bayes* competitor. They prove sandwich-type calibration (LLB Thm 1, DML-Bayes Prop 3), state cut/plug-in is first-order equivalent only when theta-eta cross-information vanishes, and **report 70% coverage for a loss-likelihood-bootstrap procedure under nonlinear selection** at n~1000. No finite-population count, no Poisson-Gamma, no FPC. |
| Pompe-Kasprzak-Jacob | two-module parametric i.i.d. models | theta1, theta2 | General asymptotics of cut posteriors: BvM (Thm 1) with covariance H^-1 differing from the two-step estimator's Sigma except under conditions; coverage "might be smaller or larger than nominal". This **already answers the general version of the calibration question** asymptotically. Track A would be a finite-sample, exactly solvable instance. |
| Liao-Zigler | two-stage Bayesian propensity score | causal effect | Rubin-rule variance decomposition (within + between design) is the same structure as the extra estimated-weight term; no joint-vs-cut theorem stated. |
| Ritov et al. | Robins-Ritov i.i.d. sampling, known/unknown selection prob g | E(Y) | Concerns the likelihood-principle failure of Bayes with ignorable-looking priors when g is a nonparametric nuisance. Track A is parametric (Beta-Binomial), so CODA-type obstructions do not arise; the paper does not treat Poisson-Gamma counts. |
| Jacob et al. 2017 | general modular models | any | Differ by feedback term pi(Y2 | theta1); cut and joint theta1-marginals agree when the feedback term does not vary with theta1 (stated in prose, not as a theorem on the page I read). |
| Plummer 2015 | graphical-model cuts | any | Defines the cut distribution as used; not an equality condition. |
| Frazier-Nott | local misspecification, modular/semi-modular | theta1 | Cut = larger variance, calibrated; joint = smaller variance, biased under misspecification. Related to the ordering of variances (claim C) under misspecification, not to the well-specified conjugate case. |
| Raftery 1988 | Binomial(N,theta), N Poisson, gamma/vague priors | N | **Closest model.** Same family (unknown count, unknown capture probability, Poisson-Gamma-type priors). Shows long posterior tails (n=1: posterior x1/{N(N+1)}, tail ~N^-2, hence infinite mean: my own reading of the formula). Uses no validation sample and no cut. |
| Royle 2004 | N-mixture, Poisson N, binomial detection | N | Same hierarchy applied with MCMC; not a cut comparison. |
| Banerjee (2306.10635) | Normal finite-population mean | mean | States posterior variance of finite-population mean as (1-f)(1+f0)/(n+n0)-type factor: the **same functional form** as claim D, in a Normal model. |

## 3. Novelty of each claimed result (judged against what I could read)
Standards: NOVEL / KNOWN / DIRECT CONSEQUENCE of conjugacy or textbook identity.

**A. Cut equals joint iff the feedback term is constant; here iff s=rho=0 (Thm 2).**
General principle: KNOWN (Plummer 2015 definition; Jacob et al. 2017 feedback-term remark; Pompe et al. eq. 5). Model-specific content: with scale-invariant prior sum_N C(N,c) pi^c (1-pi)^(N-c)/N = 1/c, constant in pi, so the catalogue count carries no information on pi. This is a one-line identity; the vague prior p(N) ~ 1/N is exactly Raftery's prior (verified in the 1987 text), and his observation that such priors make the problem scale-like is of the same flavour; I did not find the cut=joint statement written out, but it is an immediate consequence of the general principle. **Assessment: DIRECT CONSEQUENCE; not publishable alone. Pedagogical value only.** (The "iff" for s,rho>0 is a nonconstancy check.)

**B. Closed-form cut moments; finiteness iff alpha>1 (mean), alpha>2 (variance) (Thm 3).**
The cut/joint law of u is a beta-negative-binomial. Its moments and existence thresholds are standard BNB facts (Johnson-Kotz-Kemp; recalled, not re-read here) and the heavy-tail behaviour of the binomial-N posterior is documented (Raftery; Kahn 1987 as cited by Raftery). **Assessment: KNOWN distribution + KNOWN heavy-tail phenomenon in a new notation. The practical warning (Beta(1,1) prior with zero validation hits gives an infinite posterior mean) is useful but not a theorem-level contribution.** Not publishable alone.

**C. Cut posterior has larger mean and variance than plug-in (Thm 3 / Jensen).**
Jensen's inequality and the law of total variance. The same "between-uncertainty adds to within-uncertainty" structure is the basis of Rubin's rules used in Liao-Zigler, is the stated reason cut is more diffuse than plug-in in Jacob et al., and is the extra Sigma-vs-H^-1 term in Pompe et al. The statement depends on which plug-in is used (posterior mean of pi vs MLE vs mode); my claim holds for the posterior-mean plug-in only. **Assessment: KNOWN principle; DIRECT CONSEQUENCE here.**

**D. Bayesian FPC: Var(pi_F|r) = (1-n/M)(1+(a+b)/M) Var(pi|r) (Thm 4).**
Derivation: Beta-Binomial predictive variance m p q (a+b+M)/(a+b+n+1) divided by M^2. I verified algebra by exact rational arithmetic earlier. The identical structure (1-f)(1+f0) appears in the Normal-model finite-population mean (Banerjee 2306.10635); the Beta-Binomial/Polya-urn finite-population posterior is a classical object (Ericson 1969; Ghosh-Meeden 1997; Polya posterior literature; not read by me). **Assessment: KNOWN in form; DIRECT CONSEQUENCE of Beta-Binomial conjugacy. As a "Bayesian FPC" it is a correct textbook identity, not a methodological contribution.** Its one useful message (the FPC arises from predictive structure of a finite frame, with a prior-dependent factor, not from design randomisation) is already in Banerjee-style expositions.

## 4. The combined contribution
Components searched: unknown N + Poisson-Gamma prior (Raftery, Royle: **studied**); independent calibration/validation information on detection (standard in measurement-error/"double sampling" thinking; not located as a specific Bayesian cut paper); Beta selection model (Raftery/Royle use Beta/uniform on theta: **studied**); plug-in/cut/joint comparison (Jacob et al., Pompe et al., Zigler/McCandless in propensity scores: **studied in other models**); finite-population correction (Banerjee, classical Beta-Binomial: **studied**). **I did not find one paper combining all six**, but every ingredient is established and the combination is a specialisation of the general modular-inference setting to a conjugate model where everything is closed form. A negative search from ~15 queries is not a proof of absence. I judge the combination "unpublished as stated, not novel in method".

## 5. What is genuinely new (honest)
* An explicit, verified, closed-form worked example (Track A) in which plug-in, cut and joint can be compared exactly, with a documented independent verification suite. Value: a **benchmark / teaching example**, and a reference implementation for Track B checks.
* The explicit warning that with scale-invariant priors the cut equals the joint and posterior moments of u can be infinite.
Nothing in claims A-D is, to my reading, a new theorem.

## 6. Journal fit (*Bayesian Analysis*)
* Mathematically correct but elementary: **yes** (all four results).
* Useful pedagogical example: **yes**.
* Potentially publishable methodological contribution: **no**, on current evidence.
* Contribution requiring substantial new theory: that is what would be needed. Pompe et al. already give asymptotic calibration theory for cut posteriors; Morikawa et al. (2026) address calibration of modular Bayesian procedures under informative sampling and show coverage failures. A paper would need a result they do not have, e.g. finite-sample or non-asymptotic coverage of cut posteriors for finite-population functionals with estimated selection probabilities in a *non-conjugate* model (Track B), plus a theory that explains the observed failures. That is not supplied by Track A and cannot be done without introducing new theorems (barred in this phase).

## 7. Overlooked / competing works to read next
Pompe-Kasprzak-Jacob (Thm 1-3 proofs in full); Morikawa-Kim-Chang (full theorems); Carmona-Nicholls 2020 *semi-modular inference* (arXiv:2003.06804, seen in results, not read); Liu-Bayarri-Berger 2009 *Bayesian Analysis* 4(1) on modularization (not re-verified here); Kahn 1987 and Draper-Guttman 1971 on binomial N; Royle 2004; Ericson 1969 and Ghosh-Meeden 1997 for the Beta-Binomial FPC; Little 2006 for the calibration framing; Zigler et al. 2013 and McCandless et al. 2010 for cut feedback in propensity scores; Frazier-Nott (semi-modular risk). Not searched: survey-statistics literature on estimated propensity weights for nonprobability samples (Chen-Li-Wu, Wang et al.), and astronomy completeness papers for Track B.

## 8. GO / NO-GO
**NO-GO for developing Track A as it stands toward *Bayesian Analysis*.** Reasons: (1) every one of claims A-D is a direct consequence of established results (feedback-term principle, BNB moments, Jensen / total variance, Beta-Binomial predictive variance); (2) the general version of the calibration question already has asymptotic theory (Pompe et al.) and a 2026 competitor on informative sampling (Morikawa et al.); (3) the model is a toy with no covariates, no outcome functional and no non-conjugate component; (4) no frequentist-coverage theorem exists; (5) the exploratory enumeration cannot substitute for theory.
**Correction to my earlier advice:** my strategy report recommended Topic 1 on the basis that the gap was real; this review finds that, in the conjugate setting, the gap is closed by existing general theory. That recommendation was too optimistic.
**What would change the verdict (not a recommendation to proceed):** a precisely stated open problem in Track B (logistic selection model, disjoint validation split, finite-population functional) that the cited theory does not already solve, shown by reading the Pompe and Morikawa proofs in full. Until such a statement exists, additional Phases 4-6 investment is not justified. A short note or software/teaching appendix using Track A as a benchmark is the realistic use of the existing work.

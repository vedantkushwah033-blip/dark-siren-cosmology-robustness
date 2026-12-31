# 15. Phase I page-level literature audit (from the PDFs supplied by the project owner)

Date: 2026-12-14. Branch: research/bayesian-modular-calibration-phaseI-pagelevel-20261214.
Status vocabulary as in docs/13: ESTABLISHED / VERIFIED / CONJECTURE / UNRESOLVED / REPORTED.
Page numbers are PDF page numbers of the supplied files (pdftotext -layout). No simulations were run, no manuscript was prepared, nothing was submitted.

## 0. What was supplied and what is still missing

| Source (supplied file) | Version | PDF pages | Read at page level in this audit |
|---|---|---|---|
| Pompe & Jacob (and coauthors), "Bernstein-von Mises for cut posteriors", arXiv 2110.11149 | v4, 12 Mar 2026 | 64 | pp. 3-9, 14, 17-18, 21-23 (statements, assumptions A.1-A.7, Sec 2.4, Discussion). Proofs B/C and experiments NOT read. |
| Williams & Savitsky, pseudo-posterior adjustment, arXiv 1807.11796 | v2 | 45 | pp. 14-17 (A1-A7, Theorems 1-3). Post-processing and simulations NOT read. |
| Chen, Li & Wu, doubly robust inference with nonprobability samples, arXiv 1805.06432 | v1 | 25 | pp. 5-9 (estimation of propensity, Theorems 1-2). Appendix conditions C1-C6 (pp. 15-16) located, NOT read in detail. |
| Morikawa et al., Bayesian inference under informative sampling, arXiv 2609.16225 | v1 | 36 | pp. 3-4, 30 (Procedures I/II, Theorem B.1 first part). Proposition 3, simulation study NOT re-read. |
| Jacob, Murray, Holmes, Robert, "Better together?", arXiv 1708.08719 | v1 | 31 | p. 1 and a keyword scan. No numbered theorem/proposition/lemma exists in the text (regex scan). |
| Liao & Zigler, two-stage Bayesian PS, arXiv 1809.05038 | v2 | 23 | p. 1 and keyword scan. No numbered theorem exists. |
| Plummer, "Cuts in Bayesian graphical models", Stat Comput 25:37-43 | journal version, 7 pp. | 7 | pp. 1-3. No numbered theorem. |

Still missing: Wang, Kim & Yang, Biometrika 105(1):91-102 (2018) and its supplement. Not supplied; arXiv/OUP are unreachable from this session.

### Correction to docs/14
docs/14 and my earlier summaries called the Plummer file a "7-page 2015 WU talk". That is wrong. The file named Plummer_WU_2015.pdf is the published Stat Comput 2015 paper (pp. 37-43; header "Received 18 March 2014 / Accepted 4 August 2014"). Only its electronic supplementary material is absent. (Status: VERIFIED from p. 1.)

## 1. Exact source statements relevant to the project

### 1.1 Cut distribution (Plummer p. 2; Pompe p. 4)
Plummer eq. (2): p*(theta, phi) = p(theta | Y, phi) p(phi | Z), versus full posterior eq. (3) p(phi | Y, Z). "p*, while being a valid probability distribution, is not a true posterior." Plummer p. 1 lists a validation/reliability sub-study in measurement-error models as a motivating case for cutting. ESTABLISHED (definition).

### 1.2 Pompe v4 Theorem 1 (p. 6) and what it needs
- Setting (Sec 2.1, p. 4): i.i.d. pairs (X1j, X2j) from p*; f2 may depend on x1j; losses are generalised (log-losses), so misspecification is allowed.
- Theorem 1: under A.1-A.7 and consistency of the two-step M-estimator to (theta1*, theta2*), TV distance between sqrt(n)(theta - theta_hat) under the cut posterior and Normal(0, H^-1) tends to 0 in P*-probability; H^-1 is eq. (13).
- p. 6 text: H^-1 = Sigma (the 2SM sandwich, eq. (11)) when I1*=J1*, I2*=J2*, R_I*=0; "in general the coverage might be smaller or larger than the nominal value". I1*=J1* alone is sufficient for nominal coverage of theta1 under the cut. The extra term in the theta2 variance vanishes when R_J*=0.
- Assumptions (Appendix A.3, pp. 21-23):
  - A.1: prior pi1 continuous and positive at theta1*; pi2 continuously differentiable and positive at theta2*.
  - A.2: uniform strong identifiability of module 1 on the complement of a ball, and of module 2 jointly (second part) with probability tending to 1.
  - A.3: L2 and L three times differentiable near theta_hat a.s., with Lipschitz-type bound M1 bounded in probability.
  - A.4: second derivatives of log f1, log f2 dominated by integrable M2, M3 independent of theta.
  - A.5: Hessian-based matrices J1(theta1), J2(theta1,theta2) positive definite on a ball.
  - A.6, A.7: derivative bounds on L2 integrated against pi2 and bounded in probability; ensure convergence of the scaled log-feedback term.
- Theorem 4 (p. 18, adaptation of Miller 2021, Thm 4): general BvM for cut posteriors; conditions (0)-(3) on priors, local quadratic expansion, and strong identifiability.
- Theorem 2 (p. 7): Laplace approximation TV error <= C(d1,d2) n^-1/2 with probability >= p(n,d1,d2); Remark 2 says dimension dependence must be handled case by case.
- Theorem 3 (p. 9): Algorithm 1 (PBMI, posterior bootstrap for modular inference) is asymptotically Normal(0, Sigma) i.e. has the 2SM sandwich variance, hence nominal frequentist coverage for the pseudo-true value. Under C.24-C.28.
- Discussion (p. 14): cut posterior, Cut-Laplace and PBMI share the centre and rate; variance differs under misspecification; PBMI is preferred if the goal is frequentist confidence intervals. Future avenues named: more than two modules, semi/nonparametric settings, different relative-size regimes, higher-order asymptotics.

### 1.3 Pompe Section 2.4 (pp. 6-7): the independent-samples regime
This is the regime of the project's Track A/B (validation sample independent of the event sample). The text: two datasets independent under p*, f2 does not depend on x1, hence R_I* = 0; n1/n2 -> alpha; Theorem 1 holds with asymptotic variance H-tilde^-1 in eq. (14): the theta1 block is (alpha J1*)^-1; the theta2 block is (J2*)^-1 + (J2*)^-1 R_J*^T (alpha J1*)^-1 R_J* (J2*)^-1. Remark 3 (p. 8): in Theorem 2 replace n by n2. Example 1 (p. 7) is a two-module biased-data example (Liu et al. 2009).
My own one-line check (not in the source; DERIVED, not verified by simulation): by independence the 2SM variance for theta2 is (J2*)^-1 [I2* + R_J* (alpha J1*)^-1 I1* (alpha J1*)^-1 R_J*^T ...] (J2*)^-1 in the same form, so (14) coincides with the sandwich variance when I1*=J1*, I2*=J2*. The source states Theorem 1 is available in this regime but, in the pages read, does not itself restate the coverage conclusion for it.

### 1.4 Williams-Savitsky (pp. 14-17)
Known inclusion probabilities pi_i. Conditions A1-A7 include (A5) inclusion probabilities bounded away from zero with 1/min pi <= gamma, (A6) restricted dependence, (A7) constant sampling fraction. Theorem 1: pseudo-MLE expansion. Theorem 2 (eq. 13): variance H^-1 J^pi H^-1 = H^-1[J + N^-1 sum E((1/pi - 1) l' l'^T)] H^-1 <= gamma H^-1 (an upper bound, not exact). Theorem 3: pseudo-posterior is asymptotically N(theta_hat, N^-1 H^-1), failing the sandwich because Bartlett's second identity fails under informative sampling. Inclusion probabilities are treated as KNOWN; no estimation of pi.

### 1.5 Chen-Li-Wu (pp. 5-9)
Nonprobability sample S_A, reference probability sample S_B with known design weights d_i^B. Propensity model logistic pi_i^A = pi(x_i, theta0); theta estimated by the pseudo log-likelihood (3.2) in which sum_N log(1 - pi) is replaced by the Horvitz-Thompson estimator over S_B. Theorem 1 (p. 7, Hajek IPW): variance V = N^-2 sum (1 - pi) pi (y/pi - b'x)^2 + b' D b, with D = N^-2 V_p(sum_{S_B} d_i pi_i x_i); frequentist, joint design-model framework, N, n_A, n_B -> infinity, conditions A1-A3, C1-C6 (Appendix). Theorem 2 (p. 9): DR estimator, doubly robust consistency, variance with a design term W. This is a frequentist analogue in which a reference sample estimates the selection mechanism and its design variance enters through b'Db.

### 1.6 Morikawa et al. (pp. 3-4, 30)
Procedure I: coherent parametric posterior for the sample-level model, Theorem B.1 (p. 30) requires Poisson sampling with inclusion probabilities bounded away from 0 and 1, correct specification of the sample-level joint density (ii), finite non-singular information, and positive continuous prior; conclusion is BvM and efficiency under correct specification. Procedure II: orthogonalised-score loss-likelihood bootstrap giving sandwich credible intervals (pp. 3-4, Proposition 3 cited on p. 3). Neither procedure estimates the weights from an independent validation sample; both concern informative sampling of the analysis data.

### 1.7 Jacob et al., Liao-Zigler
Jacob et al. (abstract p. 1): criteria to choose between modular and full-model approaches under misspecification, mainly predictive (KL) arguments; no numbered theorems. Liao-Zigler (p. 1): propagating design-stage (propensity score) uncertainty into the analysis stage; variance combined using Rubin's rules (lines 425-427 of the extracted text); no theorems.

## 2. Comparison matrix against the project's results

| Project result | Closest source statement | Verdict |
|---|---|---|
| Proposition P (coverage = 2 Phi(1.96/sqrt(1+rho)) - 1, rho = catalogue-noise share) | Pompe Thm 1 + Sec 2.4 (eq. 14): cut posterior variance omits the module-1 sampling variability that the sandwich includes only through the cut structure; Chen-Li-Wu Thm 1 term b'Db for the reference-sample variance | The algebra (Gaussian coverage when the true variance is (1+rho) times the reported one) is a standard fact. Its content is a corollary of Pompe/2SM sandwich theory plus the delta method. It is not a new theorem. ESTABLISHED as a corollary; novelty NOT claimed. |
| Cut = joint iff feedback is constant (Track A, A) | Pompe pp. 4-6 definition of feedback term; Plummer eqs. (2)-(3) | Direct consequence of definitions. |
| Cut vs plug-in ordering | Jacob et al. pp. 1-, Pompe p. 14 | Known qualitatively; Track A statement is a Jensen/total-variance corollary. |
| Frequentist-calibrated alternative for the independent-validation regime | Pompe Thm 3 / Algorithm 1 (PBMI), p. 9 | Exists (asymptotically, i.i.d.-pair setting, parametric). Any claim that plug-in/cut calibration is the open problem must reckon with PBMI. |
| Track B coded method | Plummer eq. (2) vs docs/11 s4 | Coded formula is the joint marginal, not the cut (BMC-024); Pompe Thm 1 does not describe it. |

## 3. Findings that change earlier statements

1. ESTABLISHED: Pompe Thm 1 covers the independent-sample regime of this project via Sec 2.4 (eq. 14), for i.i.d. data and parametric modules satisfying A.1-A.7. The earlier "narrow gap" framing must be restricted to what lies outside that: (a) finite-population functional targets and design-based (Bernoulli-thinning) catalogue noise, (b) selection probabilities learned by non-parametric/sieve models, (c) non-i.i.d. frames.
2. ESTABLISHED: Williams-Savitsky Thm 2 is an upper bound (13c); Theorem 3's covariance is H^-1, not the sandwich.
3. ESTABLISHED: Pompe's own Discussion (p. 14) lists semi/nonparametric settings and different relative-size regimes as future avenues. This is a pointer, not proof of an open problem. A related paper cited on p. 3 of Pompe, Tan, Nott & Frazier (2025), arXiv:2509.18708, "Optimization-centric cutting feedback for semiparametric models", has NOT been read and must be examined in the Direction C search.
4. The Plummer file is the journal paper (see s0).
5. Proposition P remains unverified at its three assumptions (uniformity over catalogues, differentiability of the catalogue map, information equality); this audit did not touch them.

## 4. What this audit does not establish
- Proofs of Pompe's Theorems 1-3, appendix conditions B.17-B.23, C.24-C.28, and the Chen-Li-Wu appendix conditions C1-C6 were not read.
- Morikawa's simulation numbers earlier recorded (coverage about 70 percent) were not re-checked here; they stay REPORTED.
- Wang-Kim-Yang is not read. Statements about it in earlier docs remain REPORTED/summary-level.
- No originality claim is made. Phase I is complete for the seven supplied papers at the depth listed in s0, and NOT complete for Wang-Kim-Yang.

## 5. Addendum (2026-12-14, 01:53 IST): Wang-Kim-Yang supplement received

File: asx073_supp.pdf, Biometrika (2017) xx, pp. 1-5 (5 pages). This is the SUPPLEMENT only; the main paper (Biometrika 105(1):91-102) is still NOT supplied.

What pp. 1-4 contain (read in full):
- S1: adaptive rejection Metropolis sampling within Gibbs (computational).
- S2 (p. 2-4): a "sketch of the proof of Theorem 1" (the theorem itself is in the unsupplied main paper). Assumptions: finite populations drawn from a superpopulation with finite fourth moments (Isaki-Fuller); ball B_n of radius r_n ~ n^(tau-1/2), 0<tau<1/2. (C1) asymptotic normality of theta-hat and of the estimating function U-hat(theta) on B_n; (C2) prior positive and Lipschitz; (C3) consistent design-variance estimation of var{U-hat(theta)}; (C4) the same for var(theta-hat | theta), with a sufficient set under SRS (Lipschitz Fisher information). Conclusion (S9)-(S10): the "approximate posterior" built from the normal sampling density of U-hat(theta) (or theta-hat) times the prior is asymptotically Normal(theta-hat, V-hat(theta-hat)) in probability.
- S3 (p. 4-5): calibration-estimation example (not read in detail).

Consequences (ESTABLISHED for what is in the supplement; the theorem statement and simulations are NOT verified):
1. The framework treats the design as known and conditions on a design-consistent variance estimator V-hat; it does not involve a separate validation sample whose sampling variability feeds a second module. It is a frequentist-calibrated "approximate Bayes" posterior via the sampling distribution of an estimator, closer to a confidence-distribution construction than to a cut posterior.
2. The proof is explicitly a sketch; it uses "o(1)" replacements with an informal step "roughly speaking" for (S10). I make no judgement of correctness beyond noting it is a sketch.
3. Phase I is therefore still incomplete for this paper (main text needed). Earlier summary-level statements about it remain REPORTED.

Also attached in the same message, not yet processed: ASA_AIG_COMPLETE_RESEARCH_HANDOVER (6,580 lines, the earlier FPC handover dossier) and COMPLEX_MATHS.pdf (13 pages, "Finite-Population Corrections under Independent Validation Sampling", v2, 1 Dec 2026). These are the project owner's own earlier material (the FPC / dark-siren study, a different project from the ISBA work); I have only read the title page of the latter. No claim is made about them here.

## 6. Direction C, first pass (2026-12-14 08:45 IST): WEB-FETCH SUMMARY LEVEL ONLY

Neither paper below was read as a PDF by me; WebFetch returns summaries, not page-level statements. Status: REPORTED.

- Tan, Nott & Frazier (arXiv:2509.18708): cut posterior defined by a variational optimisation with Renyi-divergence regulariser, modules with parametric and nonparametric parts. Reported results (Sec. 4): PAC-Bayes-type concentration (Lemmas 2-3, Corollaries 1-2) under Assumptions 1-4 (loss existence, exponential-moment bounds, prior-mass-type rates). No BvM and no coverage theorem seen; coverage only in simulations. Sec. 4 assumes iid pairs with n1=n2; Sec. 5 uses separate samples with n1 >> n2 in simulation. No finite-population framework seen. Text beyond ~100,000 of 132,267 characters (incl. appendices/proofs) not seen.
- Frazier & Nott (arXiv:2202.09968v4), "Cutting feedback and modularized analyses in generalized Bayesian inference": abstract reports a large-sample result for one module's parameters conditional on the others (justifying conditional Laplace approximations), plus diagnostics and a semi-modular posterior. Theorem statements, assumptions and any coverage content NOT seen.

Gate status correction (the plan pasted by the project owner marks gates 2 and 3 "Started"): that is accurate only for abstract/summary level. Gates 2-4 require the PDFs.

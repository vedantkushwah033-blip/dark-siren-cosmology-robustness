# Three-Paper Final External Review Package

Date: 2026-12-29. Status: **not yet reviewed by an independent human**. This file prepares a focused review request. It does not claim that any external review has occurred. AI cross-checking, internal reproduction and comparison with prior outputs are not independent human review.

## 1. Why review is needed

The programme makes claims about finite-catalogue variance, nonlinear score-root bias, clustered variance estimation, joint versus cut posteriors, misspecified Bayesian targets, limiting scores under estimated inclusion probabilities, weak overlap and common-target equivalence. Several claims are negative, conditional or explicitly unproved. An independent statistician or mathematically trained reviewer should check the derivations, assumptions and numerical logic before any manuscript is submitted.

The current evidence supports **NO-GO** for all three papers as originally proposed. The review is therefore not a request to approve a submission. It is a check of whether the documented negatives and remaining narrow contributions are correct.

## 2. Package contents for a reviewer

| item | file | what to check |
|---|---|---|
| Paper 1 assessment | `P1_FINAL_COMPLETION_AND_CONTRIBUTION_ASSESSMENT.md` | first-order variance/crossing argument; small-`N` allocation dependence; cluster variance failure; zero observed failures |
| Paper 2 assessment | `P2_FINAL_COMPLETION_AND_CONTRIBUTION_ASSESSMENT.md` | joint/cut ratio; Gaussian misspecification example; Laplace regularity; exact count and four-cell convergence |
| Paper 3 assessment | `P3_FINAL_COMPLETION_AND_CONTRIBUTION_ASSESSMENT.md` | limiting score; pseudo-true target; weak-overlap counterexample; common-target distinctions; HT/Hájek scope; doubly robust assessment |
| dependency and overlap | `THREE_PAPER_FINAL_DEPENDENCY_AND_OVERLAP_REPORT.md` | whether shared results are correctly assigned and whether any novelty is double-counted |
| claim ledger | `THREE_PAPER_FINAL_CLAIM_EVIDENCE_LEDGER.csv` | whether each claim's evidence type and status match the actual evidence |
| reference verification | `THREE_PAPER_FINAL_REFERENCE_VERIFICATION.csv` | whether any cited work pre-empts a claim or is described too strongly |
| reproducibility report | `THREE_PAPER_FINAL_REPRODUCIBILITY_REPORT.md` | seeds, parameters, failure accounting, independent checks |
| code and results | `research_materials/code/`, `research_materials/results/`, `figures/` | rerun or inspect key outputs |

## 3. Mathematical statements to review

### Paper 1

1. Let `H_hat` solve a weighted score equation. Under differentiability and a non-singular slope, write `H_hat - H* = -A^{-1}(event mean + catalogue mean + validation mean) + R_n`. Is the first-order decomposition correctly applied to the actual nonlinear estimator?
2. Is the crossing `n_e^*(N_p) = c(pi, design) N_p` valid only under stable bin occupancy? Are the stated reasons for not proving a general second-order remainder correct?
3. Does the higher-replicate evidence really justify the conclusion that no tested cluster variance estimator is reliable across `m=2,4,8`?
4. Are the zero observed failure rates handled correctly as conditional-equals-unconditional only for these runs?

### Paper 2

1. Is the identity `p_J(theta,h|V,E)/p_C(theta,h|V,E) = p(E|theta)/p(E|V)` correct under the stated conditional-independence and propriety conditions? Are there hidden conditions?
2. Does the Gaussian misspecification example correctly show different cut and joint pseudo-targets? Does it support the stated conclusion that more validation or event data do not remove the distortion?
3. Are the Laplace regularity conditions, error order and listed failure cases correct? Is the claim that this is a standard conditional Laplace result, not a new theorem, accurate?
4. Does the four-cell comparison support numerical convergence only, and not a new posterior construction?
5. Is the literature comparison with Plummer, Pompe et al., Frazier and Nott, and Heng et al. accurate at the stated reading level?

### Paper 3

1. Is the selected-likelihood score with the detection normalisation written correctly? Does every term match the defined selected law and truncated event distribution?
2. Does the conditional argmax argument require any assumptions missing from the compactness, uniform convergence and unique-separation list?
3. Are the pseudo-true equations and the S0–S5 independent checks correctly interpreted?
4. Is the power-law weak-overlap threshold `alpha >= 1` for infinite HT variance correct under the stated moment condition? Is the restricted theorem/counterexample stated with the right scope?
5. Are the common-target distinctions correct: same numerical target, same score, same posterior centre, same asymptotic variance and same finite-sample estimator?
6. Is the degree-zero HT/Hájek proof correctly scoped, and is the refusal to treat it as a new contribution appropriate?
7. Is the conclusion that no new doubly robust theorem was established correct, or is there a valid restricted result that the package missed?

## 4. Specific questions for the reviewer

Please answer each in writing and state your confidence.

1. Identify any mathematical error, hidden assumption or invalid transfer of a scalar weighted-mean result to the nonlinear dark-siren likelihood.
2. Identify any claim that overstates novelty relative to the cited literature, especially Kalomenopoulos et al. (2026), CHIMERA/Borghi et al. (2026), VanWyngarden et al. (2026), Plummer (2015), Pompe et al. (2026), Frazier and Nott (2023), Ma and Wang (2020), or Heng, Shen and Guo (2026).
3. Check whether the Paper 1 cluster negative result is adequately supported by the reported `R=300`/`R=600` simulations and whether Monte Carlo uncertainty is reported honestly.
4. Check whether the Paper 2 exact count and logistic numerical checks are sufficient for the limited claim made, or whether a convergence criterion is missing.
5. Check whether the Paper 3 limiting-score theorem can be strengthened to primitive assumptions under a realistic selection model, or whether the current conditional statement is the defensible limit.
6. Check whether any valid narrow paper remains after the NO-GO decisions. If yes, state the precise research question and the minimum additional evidence required.
7. Confirm that the package does not claim human review, observational validation or recovery of missing original Paper 3 files.

## 5. Reviewer expertise needed

- **Primary:** survey sampling, design-based variance estimation, clustered jackknife/bootstrap, estimating equations and M-estimation.
- **Secondary:** Bayesian asymptotics, cut/modular posteriors, misspecified Bayesian inference.
- **Application check:** dark-siren host-catalogue likelihoods and galaxy-catalogue selection.
- A single reviewer with survey-sampling and M-estimation expertise can check most of Papers 1 and 3. A Bayesian asymptotics reviewer is needed for Paper 2's cut/Laplace claims.

## 6. Independence and disclosure

- The reviewer should have no authorship or financial conflict with this programme.
- The reviewer should record whether they read the code, reran it, or checked only the mathematical statements.
- The programme should disclose AI assistance in code, numerical checks and drafting. AI assistance is not a substitute for independent human review.
- Until a signed or written external review is received, every report must retain the status: **no independent human review obtained**.

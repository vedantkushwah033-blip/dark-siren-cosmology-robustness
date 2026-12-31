# 09 — Prior art and originality matrix

Date: 2026-12-26. Status: literature audit based on sources read in this
mission. Reading level is stated for each source; "snippet" means only a
search excerpt or abstract was available, not the full derivation. No
original Paper 3 manuscript was available, so the comparison is against the
derived claims in 03–05 rather than against the missing text.

## 1. Matrix

| Ref | Source (year) | Relevant established result | Paper 3 claim it covers | Reading level in this audit | Implication for originality |
|---|---|---|---|---|---|
| R1 | Horvitz & Thompson (1952), JASA | Inverse-inclusion-probability estimator of a finite-population total; design variance depends on `1/pi`. | Known-weight HT limit and variance; positivity need. | Search snippet only. | Standard textbook result; not new. |
| R2 | Rosenbaum & Rubin (1983), Biometrika | Propensity score; weak-overlap and positivity warnings; estimated score in causal adjustment. | Estimated inclusion probabilities; need for overlap. | Search snippet only. | Standard; weak-overlap warnings predate Paper 3 by decades. |
| R3 | Deville & Särndal (1992), JASA | Calibration estimators with auxiliary totals; constraints on weights. | Calibration as alternative to IPW; target change under constraints. | Search snippet only. | Standard survey calibration; not new. |
| R4 | White (1982), Econometrica | Misspecified MLE converges to the pseudo-true parameter. | Working inclusion model converges to `pi_w != pi`; `O(1)` target bias. | Search snippet only. | Core misspecification result is standard. |
| R5 | Robins, Rotnitzky & Zhao (1994), JASA | IPW and augmented estimating equations with missing data; double robustness roots. | Weighted estimating equations under selection; DR alternatives. | Search snippet only. | DR and IPW theory pre-exist; Paper 3 adds no new estimating-equation class found here. |
| R6 | Newey & McFadden (1994), Handbook of Econometrics, Ch. 36 | Extremum/argmax theorem; M-estimation with estimated nuisance; two-step variance expansions. | Nonlinear limit `theta_hat -> theta*(f_w)`; validation-nuisance variance term. | PDF, relevant sections read. | The dark-siren limiting theorem in 05 is a direct application of this template, not a new theorem. |
| R7 | Newey (1990), Econometrica | Two-step semiparametric estimators; influence functions with generated regressors. | Estimated weights and two-sample variance decomposition. | Search snippet only. | Standard two-step inference. |
| R8 | Hirano, Imbens & Ridder (2003), Econometrica | Efficient estimation with estimated propensity score; same-sample estimation can improve efficiency. | Whether estimated weights add or reduce variance. | Search snippet only. | Audit's opposite-sign finding is design-specific (independent validation); no generic novelty. |
| R9 | Kang & Schafer (2007), Statistical Science | Simulation comparison of IPW, regression, DR under misspecification; DR fails when both models wrong. | Competing estimator comparison; misspecification bias. | Search snippet only. | Benchmark simulation literature already exists; Paper 3's comparison must be positioned against it. |
| R10 | Crump, Hotz, Imbens & Mitnik (2009), Biometrika | Limited overlap; optimal trimming and overlap weights change the estimand. | Weak-overlap trimming bias and target change. | Search snippet only. | Positivity and trimming-target trade-off are standard. |
| R11 | Khan & Tamer (2010), Econometrica | Irregular identification and inverse-weight estimation under support/weak-overlap conditions. | Nonstandard rates and infinite moments at weak overlap. | Search snippet only. | Weak-overlap limit theory already exists in this form. |
| R12 | Saegusa & Wellner (2013), Annals of Statistics | Weighted likelihood estimation under two-phase sampling; pseudo-true targets and efficiency. | Selected/weighted likelihood with validation-estimated weights; nonlinear target. | Abstract and PDF snippets. | Two-phase weighted likelihood theory covers the structural template used in 05. |
| R13 | Haziza & Beaumont (2017), WIREs Computational Statistics | Review of survey weighting under nonresponse; weight stabilisation, trimming, calibration, variance. | Fallbacks, stabilisation, trimming, ESS. | Abstract only. | Practical remedies and their bias costs are standard review material. |
| R14 | Ma & Wang (2020), biostatistics/survey methodology | Estimated propensity/inclusion weights; target and efficiency under weighting; overlap diagnostics. | Estimated-weight limits, target under misspecification, overlap diagnostics. | Full HTML main text read. | Covers the core estimated-weight message; Paper 3 needs a distinct contribution beyond this. |
| R15 | CHIMERA Collaboration (2026), A&A | Dark-siren cosmological inference with galaxy catalogue selection/incompleteness weighting. | Dark-siren host weighting and catalogue selection in the literature. | Full HTML, relevant sections read. | Establishes that dark-siren selection/weighting is an active applied area; the Paper 3 toy application is not a new scientific setting. |
| R16 | dark-siren incompleteness/weighting papers found in web search (2024–2026) | Catalogue completeness, host-weighting and selection effects in GW host inference. | Motivation for host weights `h(z)` and selection `pi(z)`. | Search snippets only. | Applied context exists; must be cited and compared before any novelty claim. |
| R17 | Repository `research_completion/15_journal_readiness/` documents | Prior internal audit of FPC/Hájek estimated weights in this repo. | Internal prior material on weighted means and estimated weights. | Existing repo files read in prior mission (summary). | Internal prior art already covers part of the scalar message. |
| R18 | Repository `research/project_completion/scripts/dsr_theory.py` and `shared_inclusion_likelihood.py` | Toy dark-siren truth, quadratic inclusion, selected likelihood with detection denominator and shared inclusion nodes. | The specific model and score audited in 05. | Source read and cross-checked numerically. | Paper 3's proposed model is already in the repo; the audit uses it. |

## 2. What is genuinely covered by prior art

1. **HT/Hájek limits, positivity and variance.** R1, R2, R10, R14.
2. **Misspecified inclusion/propensity models converge to a pseudo-true curve with `O(1)` bias.** R4, R6, R14.
3. **Estimated weights change variance; the sign depends on sampling design.** R6, R8, R14.
4. **Weak overlap causes undefined weights, infinite moments, and trimming/overlap weight target changes.** R2, R10, R11, R13.
5. **Calibration/DGREG and DR alternatives.** R3, R5, R9.
6. **Weighted likelihood under two-phase sampling with a nonlinear pseudo-true target.** R12; the argmax limit in 05 is the special case of the standard extremum theorem R6.
7. **Dark-siren selection/host weighting as an applied problem.** R15, R16, R18.

## 3. What the audit found that is not in the prior art list

These are the only candidate contributions found so far. They are small:

- An explicit, detection-normalised dark-siren score and a pseudo-target
  diagnostic for the repository toy model (the mathematical limit itself is
  the standard argmax theorem).
- A mean-preserving perturbation counterexample showing that moment balance
  does not imply equality of the dark-siren pseudo-target (`+0.086` at
  `eps = 0.8`).
- A four-stratum two-sample weak-overlap design with exact empty-cell
  formula, MC agreement, pre-specified fallback comparisons, and ESS
  bimodality (Section 10 of 06).

None of these is a new theorem. They are at the level of an applied
methodological note or a simulation study. They are not enough for a
methods journal paper on their own, and they do not constitute the claimed
Paper 3 contribution because the original manuscript's claimed theorem and
original simulations are missing.

## 4. Answer to the key originality question

**Does the proposed Paper 3 result go beyond standard IPW/M-estimation and
survey theory?** On the available evidence, **no**. The scalar parts
(consistency, misspecification, weak overlap, trimming) are standard results
in R1–R4, R10, R13, R14. The nonlinear dark-siren limit is the standard
extremum/M-estimation theorem (R6, also R12) applied to the selected
likelihood already implemented in the repository (R18). Correct
specification being sufficient for recovery is standard; the audit refutes
the stronger necessity claim for Hájek (04). No new estimating equation, no
new identification result, and no new empirical data were found.

## 5. Claims that need a full-text check before any future submission

- Ma & Wang (2020) and Saegusa & Wellner (2013): confirm whether they state
  a selected-likelihood pseudo-target with a detection normalisation
  analogous to the dark-siren score. Only if they do not, and only if the
  Paper 3 theorem is stated with primitive assumptions, could a narrow
  methodological novelty be argued.
- CHIMERA (2026) and the dark-siren selection papers: check the actual
  catalogue selection model and whether the host-weighting issue is already
  treated. Snippets are not enough for a novelty claim.
- R13 review: check the exact fallback/trimming results already tabulated.

The existence of these open full-text checks is another reason the decision
in 14 is NO-GO until the original materials are recovered and the full-text
comparison is done.

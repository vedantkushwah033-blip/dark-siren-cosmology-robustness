# 13 — Journal Readiness Report (JASA Focus)

**Date:** 2026-12-26.  
**Inputs:** `03` prior-art review, `04` novelty matrix, `05`–`06` theory, `07` limitations, `09`–`11` simulations/validation, `12` reproducibility audit.  
**Note:** No manuscript file exists in the workspace (`00`). This report evaluates the reconstructed programme, not a submitted PDF.

---

## 1. Bottom line

**The reconstructed work is not ready for JASA.** The mathematical development is coherent and mostly standard; the central theorem set is correct as a combination of known results, but it does not contain a new statistical method or a new theorem that a JASA Theory and Methods editor would recognise as original. The empirical validation is synthetic only and includes a negative result in the realistic mock (design-corrected coverage 0.70). Under JASA's originality and methodological-contribution bar, the appropriate decision is **NO-GO**.

---

## 2. Assessment against JASA expectations

| Criterion | Assessment | Evidence |
|---|---|---|
| **Originality of the method** | **Fail.** The correction is the diagonal Horvitz–Thompson/Binder linearisation; the variance decomposition is the law of total variance / two-phase M-estimation theory; the failure under dependent designs is classical survey sampling | `03` §§2–3, `04` N01–N11, `06` §§3–7 |
| **New theorem** | **Fail.** Theorems 1–5 are standard Z-estimator, design-CLT, law of total variance, HT unbiasedness and Taylor remainder results. No new minimax, efficiency, identification or design-robust result is proved | `05`, `06`, `04` |
| **Correctness of results** | **Sound under stated assumptions.** The proofs are complete for the idealised Bernoulli/fixed-parent model; the diagonal unbiasedness claim is correctly qualified | `06`, `07`, `10` |
| **Depth of theory** | **Moderate, but routine.** Explicit derivations and assumptions are given; no surprising theorem; second-order remainder is standard | `06` |
| **Simulation design** | **Adequate for verification, not for a methods paper.** Fixed-parent and superpopulation comparisons, rate scaling, design variants, MCSE reported; but simplified Gaussian-mixture score, not real dark-siren hierarchical likelihood | `09`, `10` |
| **Realistic/observational validation** | **Fail for JASA.** No real data. The synthetic "realistic" mock shows the design correction undercovers at weight ESS \(\approx47\) and is defeated by a magnitude cut | `11`, `10` §8 |
| **Reproducibility** | **Good, with one archived-run gap.** Code, seeds, hashes, re-run scripts, check outputs supplied; a preliminary failed cluster run was overwritten and is only in the log (documented) | `12` |
| **Presentation** | No manuscript; deliverables are an internal research dossier, not a JASA-formatted article | All files |
| **Positioning vs dark-siren literature** | Possible applied interest, but the field already treats catalogue selection systematically via simulations and hierarchical methods; the explicit analytic variance is a translation, not a methodological advance | `03` §5, `11` |

---

## 3. What a JASA submission would need

To make a credible JASA Theory and Methods contribution, at least one of the following would be required:

1. **A genuinely new estimator or variance estimator** valid under a broad class of dependent selection designs without joint inclusion probabilities (e.g. a design-robust calibration or debiased estimator with a new asymptotic theory).
2. **A new efficiency/minimax result** for finite-catalogue plug-in estimation, showing optimality or a fundamental lower bound, not only a decomposition.
3. **Identification-robust inference** for dark-siren \(H_0\) when the score curvature \(J\) is near zero, with new weak-identification asymptotics and confidence sets.
4. **A general two-phase/nuisance-measure framework** with new theorems beyond Saegusa–Wellner (2013) and Binder (1983), for example handling estimated selection functions, dependent sampling and misspecification jointly with uniform guarantees.
5. **Convincing real-data validation** showing the correction changes a published dark-siren \(H_0\) inference and that the assumptions hold (less central for a pure theory paper, but important for a JASA Applications and Case Studies submission).

None of these is present. Adding more simulations of the same diagonal correction would not change the originality verdict.

---

## 4. What could be salvageable, and where

| Possible output | Venue type | Requirements before submission |
|---|---|---|
| Applied systematics note: "Finite-catalogue variance and design-based correction for dark-siren \(H_0\)" | Astronomy methods journal (e.g. A&A/ApJ/MNRAS methods section) or a survey-methodology journal as a case study | Real catalogue + real GW events; full pipeline; honest reporting that naive/diagonal formulas fail under clustering and low ESS; comparison with existing simulation-based systematics; careful claim of only an applied translation |
| Teaching/case-study note on the FPC and clustering in plug-in estimators | Survey methodology or statistics education venue | Reframe around known survey theory; no novelty claim; clear attribution to Horvitz–Thompson, Binder, Särndal et al., Saegusa–Wellner |
| Software/toolkit paper | Astronomy software venue | Real use cases, validated pipeline, documentation |

Even these would not be JASA Theory and Methods papers. An applied statistics journal might consider a well-validated case study only if the astronomical application is real and substantial.

---

## 5. Reviewer-style major concerns

1. **Novelty.** The main theorem is a direct consequence of Binder (1983), the law of total variance and standard M-estimation. The correction formula is the textbook HT variance estimator. The authors must cite these and explain what is new; on the current evidence, nothing is.
2. **Unqualified unbiasedness claim.** The diagonal correction is design-unbiased only under independent Bernoulli sampling with known inclusion probabilities and known influence. Fixed-size, stratified, clustered and estimated-\(\pi\) designs violate this; the superpopulation target requires dropping the FPC. The paper must state these conditions or withdraw the claim.
3. **Validation gap.** No real data; the realistic mock has only \(N=4000\), weight ESS \(\approx47\), and coverage 0.70 for the corrected procedure. The claim of practical relevance is not established.
4. **Theory gaps.** No joint two-phase theorem with estimated selection probabilities; no theorem for spatially dependent designs; no weak-identification analysis; no misspecification bound.
5. **Overclaiming the "does not average out" slogan.** True only for fixed \(N\) and non-degenerate influence. When \(N\to\infty\) with \(n_e\), the catalogue variance vanishes; the slogan must be qualified.
6. **Simulation realism.** The likelihood is a simplified Gaussian mixture; real dark-siren analyses use hierarchical population models, selection effects and correlated GW distance posteriors. The simulations verify algebra, not the astronomical problem.

---

## 6. Minor issues and presentation

- The mission's manuscript does not exist in the workspace; the dossier reconstructs the model. A real submission would need a clean manuscript with literature review, proofs and figures.
- The preliminary failed cluster run is not archived; result overwritten. This must be fixed before any submission claiming full reproducibility (archive every run).
- Tables use many variants; a paper would need a clear primary analysis and a limited set of pre-specified secondary analyses.
- The term "new inference method" in `08` is a recommended synthesis, not a new method; the manuscript must not call it new.

---

## 7. Readiness verdict

| Question | Answer |
|---|---|
| Is the theory correct under its stated assumptions? | Yes (standard but sound). |
| Is the central correction novel? | No. |
| Is there a new theorem suitable for JASA? | No. |
| Is there a real-data validation? | No. |
| Does the realistic synthetic validation support the correction? | Only partially: bias reduced, coverage 0.70 (not nominal). |
| Ready for JASA submission? | **No.** |
| Ready for an applied astronomy methods note with real data? | Not yet; requires real data and reframing as an applied translation with explicit limitations. |
| Recommended decision | **C — NO-GO for JASA.** |

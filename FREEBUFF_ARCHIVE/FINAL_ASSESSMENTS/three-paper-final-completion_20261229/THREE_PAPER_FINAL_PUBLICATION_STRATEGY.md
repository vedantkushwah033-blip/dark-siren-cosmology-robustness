# Three-Paper Final Publication Strategy

Date: 2026-12-29. Basis: the completed evidence in this final package. No publication target is forced. The evidence does not support three independent original-theory papers.

## 1. Recommended decision

**No submission now. Do not submit the existing three-paper programme.**

After independent human review, the strongest defensible route is **at most one consolidated, clearly labelled applied verification and cautionary paper** using the valid parts of Papers 1 and 3, with the Paper 2 material either as a short supplementary verification section or as a separate reproducibility note only if reviewers judge it useful. That consolidated paper is **not yet ready** because it lacks real-data validation and external review.

The current evidence does **not** justify:

- Paper 1 as a statistical-methodology paper.
- Paper 2 as an original-theory paper.
- Paper 3 as an original-theory paper.
- Three separate submissions that count shared ideas as independent discoveries.

## 2. Why three papers fail

| paper | failed requirement | evidence |
|---|---|---|
| P1 | new method or theorem | first-order variance/crossing is standard survey linearisation; no validated cluster estimator across `m`; `N_p=400` bias is allocation-dependent; no real-data validation |
| P2 | original method or theorem | joint/cut ratio is standard modular Bayes; misspecification example is standard pseudo-true behaviour; Laplace is standard; exact computations are verification, not new theory; recent propensity-propagation work targets the same uncertainty problem |
| P3 | original method or theorem | limiting score is standard conditional M-estimation; weak-overlap failure and trimming target change are standard positivity/IPW phenomena; no new doubly robust theorem; original Paper 3 files and `75/4000` result are missing |

## 3. Strongest remaining structure: one consolidated paper

**Working title:** *Catalogue incompleteness, estimated selection and uncertainty in dark-siren H0 inference: verification and failure modes in a low-redshift benchmark.*

**Scope:** an applied verification and cautionary study, not a new general statistical theory.

**Core content that is defensible:**

1. A clear model statement for inverse-inclusion-weighted host-catalogue dark-siren inference.
2. The first-order event/catalogue variance decomposition and its crossing under stable bin occupancy, labelled as a first-order approximation.
3. The negative cluster result: diagonal variance collapses, whole-block understates by about half, and no tested jackknife/bootstrap estimator is stable across cluster sizes. Report failure rates and Monte Carlo uncertainty.
4. The nonlinear selected score and detection normalisation; the pseudo-true target under correct specification and misspecification.
5. The exact Gaussian misspecification example for joint/cut posteriors as a short Bayesian supplementary section.
6. The weak-overlap and trimming demonstration, with the distinction between same target and equivalent inference.
7. Explicit limitations: synthetic only, no real GW/sky-map/host pipeline, no observational validation, no new theorem, no new doubly robust method.

**What to leave out of a consolidated paper:**

- Any claim of general novelty for variance decomposition, HT/Hájek scaling, cut posteriors, Laplace, or M-estimation.
- Any claim that the `N_p=400` bias is a robust intrinsic law.
- Any claim that an unvalidated cluster correction is recommended.
- The unverified `75/4000` result.
- The missing original Paper 3 theorem and simulations.
- The P1/P3 crossing as a general exact identity.

## 4. Alternative if external review finds stronger novelty

If an independent reviewer identifies a genuine restricted theorem, the only credible split would be:

- **P1:** negative applied study on clustered catalogue variance and design dependence; requires external review and preferably a real catalogue-selection benchmark.
- **P3:** a restricted methodological note on pseudo-target distortion for the detection-normalised selected likelihood; requires primitive assumptions or a sharp counterexample and full-text comparison with recent propensity-propagation work.
- **P2:** a short verification/reproducibility note, not a theory paper; combine with P3 rather than submit separately unless a distinct Bayesian theorem is proved.

This split is **conditional**. It should not be planned or advertised until the reviewer supplies a concrete theorem-level gap.

## 5. Conditions before any submission

1. Written independent human review of the mathematical claims and code.
2. Real GW-event, sky-map, distance-posterior, host-association and catalogue-selection validation for any empirical claim.
3. Full-text reading of the closest recent work, especially Heng, Shen and Guo (2026), Pompe et al. (2026), Kalomenopoulos et al. (2026), CHIMERA/Borghi et al. (2026), VanWyngarden et al. (2026), Ma and Wang (2020), and Dalang and Baker (2024).
4. A clean reproducibility check from a fresh copy of the final package.
5. A novelty statement limited to the evidence: applied formulation, numerical verification, negative/qualifying result.
6. Removal of all claims that the package does not support.

## 6. Stop criteria

Do not prepare a manuscript if any of these remain unresolved:

- No external review.
- No real-data validation, if the paper makes any practical/observational claim.
- No primitive justification for the limiting theorem, if it is presented as a theory result.
- No validated cluster variance method, if a correction is recommended.
- No recovery of the original Paper 3 files, if the original `75/4000` or original theorem is cited.

## 7. Recommended ordering of future work

1. Obtain external review of the three assessments.
2. Decide whether the consolidated verification/cautionary paper has a defensible contribution.
3. If yes, build the real-data feasibility pipeline and pre-register metrics.
4. Run the consolidated paper's analyses only after the pipeline and metrics are fixed.
5. Submit one paper, not three, unless a reviewer-supported theorem-level result justifies a split.

**Final publication recommendation: NO-GO for the three-paper submission plan; zero submissions now; one consolidated applied verification paper is the only credible future route, conditional on review and real-data evidence.**

# Three-Paper Final Completion Report

Date: 2026-12-29. Scope: programme-wide audit and reconciliation for the existing three-paper dark-siren programme. This report completes the programme-wide tasks after the individual Paper 1, Paper 2 and Paper 3 completion assessments. No fourth project was started, no paper was abandoned, and no old manuscript, code, dataset or output was overwritten. All final deliverables are in `three-paper-final-completion_20261229/`; copied code, results and full texts are under `research_materials/`.

## 1. Overall decision

**NO-GO for the three-paper programme as currently framed.**

| paper | final decision | short reason |
|---|---|---|
| Paper 1 — finite-catalogue uncertainty | **NO-GO** | Standard survey-sampling linearisation; direct prior art now read in full; no reliable clustered estimator; no observational validation; old `N=400` bias is partly an allocation artifact. |
| Paper 2 — finite-validation uncertainty and Bayesian propagation | **NO-GO** (as an original-theory paper) | Joint/cut relation is standard modular Bayes; misspecification counterexample is standard pseudo-true theory; Laplace is standard; exact verification and four-cell numerics do not create a new theorem. |
| Paper 3 — selection adjustment and common-target comparability | **NO-GO** | Limiting score is standard extremum/M-estimation theory with high-level conditions; weak-overlap results are standard positivity/IPW; no new doubly robust theorem; original Paper 3 files remain missing. |

A narrower applied/verification note might be possible for some parts only after external human review and, for Paper 1, real-data validation. That is not the current three-paper programme.

## 2. Shared architecture verification

There is a shared **conceptual** architecture:

- A validation/catalogue module supplies inclusion weights or host weights.
- A target/event module uses those weights in a likelihood or estimating equation.
- The underlying synthetic setting uses a low-redshift Euclidean distance model, Gaussian distance error and a detection threshold where applicable.

There is **no single shared simulation engine** across the three papers. The codebases are distinct:

- Paper 1: binned galaxy host distribution, constant Bernoulli thinning `pi`, pseudo-true `H*(q)` and event-likelihood fits; old mission code under `finite-catalogue-research/mission_20261229/code/`.
- Paper 2: exact count models D-A/D-B and logistic validation posteriors; old corpus under `modular-calibration-worktree-5afeaa0d/research/bayesian_modular_calibration/`, with new exact/quadrature code under `three-paper-completion_20261229/code/`.
- Paper 3: nonlinear selected dark-siren likelihood with host weighting, validation-estimated logistic inclusion, detection normalisation and weak-overlap strata; old audit under `dark-siren-worktree-61e97a54/programme_20261226/PAPER3_FINAL_COMPLETION_20261226/`, with new independent checks under `three-paper-completion_20261229/code/`.

No cross-paper code import was needed except that Paper 1 follow-ups reused the old Paper 1 core as the verified estimator implementation; Paper 2 and Paper 3 new scripts are separate implementations. This reuse is a precision extension, not an independent reimplementation of Paper 1.

## 3. Duplicated and independent findings

### 3.1 Duplicated or overlapping findings

- **Validation/selection uncertainty appears in all three papers**, but at different levels: Paper 1 studies catalogue thinning at known constant `pi`; Paper 2 studies validation-sample uncertainty in the inclusion parameter; Paper 3 studies nonlinear pseudo-target distortion under estimated/misspecified inclusion. These are related, not duplicate results, and should not be pooled into one claim.
- **IPW and positivity/overlap** are standard background for Paper 1 and Paper 3. The weak-overlap failure is not a new discovery.
- **Synthetic Gaussian-distance dark-siren likelihood** is shared conceptually by Paper 1 and Paper 3; the implementations and estimands differ (pseudo-true `H*(q)` vs selected likelihood with detection normalisation).
- **Bootstrap/jackknife replication** appears in Paper 1; standard survey replication theory already covers it.

### 3.2 Independent or new verification findings

- Paper 1: higher-replicate scan shows the `N_p=400` bias is strongly allocation-dependent; fixed quotas give about `-0.80`, multinomial allocation gives about `+0.23`. This is a new negative/qualifying result about the old evidence.
- Paper 1: higher-replicate cluster recheck confirms the Stage V pattern that no candidate variance estimator is reliable across cluster sizes (`results/paper1_cluster_recheck.csv`).
- Paper 2: independent exact count scan and Tier 0 anchors agree to `1e-15`; four-cell logistic comparison shows Laplace-centred Gauss-Hermite matches dense grid to `1e-7` and MCMC/SMC to about `0.003`.
- Paper 3: independent high-resolution pseudo-target recomputation agrees with the audit targets to about `0.0015` `H0` units.
- Paper 3: continuous power-law weak-overlap study shows failure rates rising from `0` at `alpha=0.25` to `0.479` at `alpha=2.0`, with ESS falling from `1201` to `117`; finite-bin `mean(1/pi)` rises from `1.32` to `77.3`.

## 4. Numerical discrepancy reconciliation

1. **Paper 1 `N_p=400` bias:** old Stage IV gave `-0.8087` (`R=300`, MCSE `0.087`). New fixed-quota `R=400` gives `-0.803 ± 0.078`; new `R=1000` gives `-0.644 ± 0.049`. The old and new fixed-quota values agree within Monte Carlo uncertainty; the larger `R=1000` value is shifted by seed/replication. The separate multinomial allocation gives `+0.230 ± 0.099`, showing the bias is design-sensitive. This is reconciled as a genuine allocation/occupancy dependence, not a code conflict.
2. **Paper 1 clustered variance:** old Stage V (`R=200`) gave jackknife variance ratio `0.916`, whole-block `0.503`, bootstrap FPC `0.750`, raw bootstrap `1.499`. The new higher-replicate recheck uses the same verified implementation and fresh seeds; results are in `PAPER1_FINAL_COMPLETION_REPORT.md` and `results/paper1_cluster_recheck.csv`. No conflict with Stage V is claimed; the recheck is a precision extension.
3. **Paper 2 proper-prior anchors:** initial new run with truncation `cmax=umax=140` gave lower coverage and table mass `0.968`; this was a truncation error. With `cmax=umax=300`, the new code reproduces Tier 0 values to about `1e-15`. The final report uses the corrected values.
4. **Paper 2 logistic bridge logZ:** GH/grid/importance agree to about `1e-7`; bridge differs by up to `0.022` log units in one cell because of finite MCMC/bridge sampling. This is a numerical-method discrepancy, not a mathematical contradiction; the bridge estimate is reported as less accurate.
5. **Paper 3 pseudo-targets:** audit values and independent high-resolution values differ by at most about `0.0015` `H0` units, consistent with grid/quadrature discretisation. No conflict.
6. **Paper 3 75/4000 versus 81/4000:** the original 75/4000 event is missing and cannot be reproduced. The new 81/4000 is the saturated plug-in failure count in a newly defined design at `pi_min=0.01`; it is not evidence that the original result was correct or incorrect.
7. **Withdrawn 0.9669 value:** the old unsourced 0.9669 value is not used anywhere in the new reports.

## 5. Bibliography verification

Full texts downloaded and inspected in this mission (or earlier in this mission before summary) include:

- Kalomenopoulos et al. (2026), MNRAS 552(1), stag1662, DOI `10.1093/mnras/stag1662`, arXiv:2511.12334v2.
- Borghi et al. (2026), A&A 706, A199, DOI `10.1051/0004-6361/202557354`, arXiv:2509.18243v2.
- VanWyngarden et al. (2026), ApJ 1008, 52, DOI `10.3847/1538-4357/ae8c3d`, arXiv:2511.04786v1.
- Gair et al. (2023), AJ 166, 22, DOI `10.3847/1538-3881/acca78`, arXiv:2212.08694.
- Fishbach et al. (2019), ApJL 871, L13, DOI `10.3847/2041-8213/aaf96e`, arXiv:1807.05667.
- Gray, Messenger & Veitch (2022), MNRAS 512, 1127–1140, DOI `10.1093/mnras/stac366`, arXiv:2111.04629.
- Essick & Farr (2022), arXiv:2204.00461.
- Ma & Wang (2020), JASA 115(532), 1851–1860, DOI `10.1080/01621459.2019.1660173`, arXiv:1810.11397.
- Saegusa & Wellner (2013), Ann. Statist. 41(1), 269–295, DOI `10.1214/12-AOS1073`, arXiv:1112.4951 (downloaded; relevant sections inspected).

Metadata/abstract/search-excerpt only: Farr (2019), Farr et al. (2019), Gray et al. (2020), Golomb & Talbot (2023), Essick (2023), Palmese et al. (2020), Datrier et al. (2026), Des Y6/GWTC-4 (2026), Barbieri et al. (2026), Leyde et al. (2026), the 2025 dark-siren systematics papers, and classical survey-statistics books/papers. No full-text claim is made for these.

**Resolved in the finalisation pass (abstract/metadata level unless stated):**

- "Heng, Shen and Guo" is Heng, Shen and Guo (2026), *Propensity Score Propagation: A General Framework for Design-Based Inference with Unknown Propensity Scores*, arXiv:2601.13150. Abstract and metadata inspected; full text not read. It directly targets propagation of estimated-propensity uncertainty and further limits any general novelty claim for validation-uncertainty propagation.
- "Hartman, Hazlett and Sadeghpour" is Hartman, Hazlett and Sadeghpour (2025), *Inference with weights: Residualization produces short, valid intervals for varying estimands and varying resampling processes*, arXiv:2507.19607. Abstract and metadata inspected; full text not read.
- "Trott & Huterer" is Trott and Huterer (2021), arXiv:2112.00241, published 2023 in *Physics of the Dark Universe* 40, 101208, DOI `10.1016/j.dark.2023.101208`.
- The variance-completion line is Dalang and Baker (2024), JCAP 02, 024, DOI `10.1088/1475-7516/2024/02/024`; Dalang, Fiorini and Baker (2026), JCAP 01, 034, DOI `10.1088/1475-7516/2026/01/034`; and Leyde, Baker and Enzi (2024), arXiv:2409.20531. These are dark-siren context, not Paper 3 methodological prior art.

The machine-readable ledger is `THREE_PAPER_FINAL_REFERENCE_VERIFICATION.csv` (63 rows; 61 distinct works/reference groups, with access level recorded per row).

## 6. Claim-to-evidence ledger and evidence categories

The ledger is `THREE_PAPER_FINAL_CLAIM_EVIDENCE_LEDGER.csv`. Categories used:

- **Exact:** Tier 0 D-A/D-B count coverage; D-A scale-invariant joint=cut; exact joint/cut ratio; exact proper-prior anchors; exact power-law moment threshold; deterministic pseudo-target equations.
- **Asymptotic:** Paper 1 first-order linearisation and scaling/crossing; Paper 2 conditional Laplace approximation; Paper 3 conditional extremum limit with high-level assumptions.
- **Approximate:** Paper 1 finite-sample coverage; Paper 2 Laplace/GH and bridge numerics; Paper 3 independent pseudo-target quadrature values.
- **Empirical:** Paper 1 Stage IV/V/VI, small-`N`, allocation and cluster scans; Paper 2 four-cell logistic simulation; Paper 3 weak-overlap and continuous power-law simulations.
- **Unproved / conditional:** primitive uniform convergence and general uniqueness for Paper 3; second-order remainder for Paper 1; general misspecification theorem for Paper 2; existence of a reliable nonlinear clustered variance estimator; all real-data/observational validity claims.

## 7. Independent reproduction

- Paper 1: old core verified in prior mission; new small-`N` and cluster scripts reuse that core for precision extensions. No new independent Paper 1 implementation was written for the cluster recheck.
- Paper 2: Tier 0 exact anchors reproduced by new independent code to `1e-15`; logistic posterior independently computed by grid, GH, MCMC, SMC and bridge/importance and compared.
- Paper 3: pseudo-targets independently recomputed by a new implementation; continuous weak-overlap simulated independently from the old four-stratum toy.

AI checks are not independent human review. No external human statistical/mathematical review was obtained. This remains an explicit blocker.

## 8. Manuscript packages and publication readiness

No new manuscript package is prepared. The existing manuscripts and old packages are preserved unchanged. Publication readiness:

- Paper 1: NO-GO as a statistical methodology paper; a narrow applied cautionary note would require real-data validation, a clear negative-result framing and external review.
- Paper 2: NO-GO as an original-theory paper; a reproducibility/verification note is the only plausible narrower route, requiring reframing and external review.
- Paper 3: NO-GO as an original-theory paper; original files are missing and the recovered results are standard/conditional.

## 9. Completed tasks

- Preflight audit and preservation baseline.
- Full-text inspection of direct prior art (Kalomenopoulos, CHIMERA, VanWyngarden, plus earlier downloaded full texts).
- Real-data access probe (SDSS DR18 success; GWOSC/GLADE+ blockers documented).
- Paper 1: small-`N` bias scan, parent-allocation test, higher-replicate cluster recheck, six-question reassessment.
- Paper 2: exact joint/cut derivation, misspecification counterexample, Laplace theory and failure cases, exact count validation-size scan, four-cell logistic quadrature/MCMC/SMC/bridge comparison, validation-size study.
- Paper 3: limiting-score/pseudo-true summary, weak-overlap theory, independent pseudo-target recomputation, continuous power-law weak-overlap study, estimated-inclusion sensitivity, doubly robust novelty check.
- Programme-wide: shared-architecture audit, duplication/independent-findings audit, discrepancy reconciliation, bibliography verification, claim-to-evidence ledger, preservation hash check.
- All three individual completion reports and this programme report.

## 10. Unresolved tasks and blockers

1. Independent human review was not obtained for any paper.
2. Real GW-event + sky-map + real-catalogue observational validation was not completed; the full pipeline and event data access remain unresolved. SDSS access alone is not validation.
3. GWOSC exact event API and GLADE+ access remain unresolved.
4. Several secondary prior-art items were read only as metadata/abstracts/search excerpts.
5. Paper 3 original manuscript, script, seed and 75/4000 output remain missing.
6. No reliable nonlinear clustered-design variance estimator was found.
7. No genuinely original theorem or method was established for Paper 2 or Paper 3; Paper 1 remains standard/negative.
8. General uniqueness and primitive uniform-convergence conditions for Paper 3 remain open.
9. The old `N_p=400` bias is not robust to parent allocation; the remaining very-small-`N` positive bias needs a dedicated theoretical analysis if ever pursued.

## 11. Deliverables and exact locations

Root: `three-paper-final-completion_20261229/`.

**Required final deliverables**

- `P1_FINAL_COMPLETION_AND_CONTRIBUTION_ASSESSMENT.md`
- `P2_FINAL_COMPLETION_AND_CONTRIBUTION_ASSESSMENT.md`
- `P3_FINAL_COMPLETION_AND_CONTRIBUTION_ASSESSMENT.md`
- `THREE_PAPER_FINAL_DEPENDENCY_AND_OVERLAP_REPORT.md`
- `THREE_PAPER_FINAL_CLAIM_EVIDENCE_LEDGER.csv`
- `THREE_PAPER_FINAL_REFERENCE_VERIFICATION.csv`
- `THREE_PAPER_FINAL_REPRODUCIBILITY_REPORT.md`
- `THREE_PAPER_FINAL_EXTERNAL_REVIEW_PACKAGE.md`
- `THREE_PAPER_FINAL_PUBLICATION_STRATEGY.md`
- `THREE_PAPER_FINAL_COMPLETION_REPORT.md` (this file)

**Supporting final-package files**

- `MISSION_STATUS.md`
- `PREFLIGHT_GIT_STATUS.txt`
- `FINAL_HASHES.txt`
- `research_materials/code/` — all mission scripts, including `paper1_smallN.py`, `paper1_parent_allocation.py`, `paper1_cluster_recheck.py`, `paper2_count_exact.py`, `paper2_logistic_quadrature.py`, `paper3_independent_pseudo.py`, `paper3_weak_overlap_continuous.py`, `make_final_figures.py`
- `research_materials/results/` — all JSON/CSV/stdout/meta outputs from the mission, including the raw result tables and the original `bibliography_verification.csv` and `claim_to_evidence_ledger.csv`
- `research_materials/fulltexts/` — downloaded prior-art PDFs, extracted texts and the SDSS test CSV
- `figures/` — four verification plots generated from the preserved results

**Preserved earlier mission** (unchanged): `three-paper-completion_20261229/` contains the earlier reports and the same research materials under its original names.

## 12. Final evidence-based decision and remaining work

**Overall decision: NO-GO for the three-paper programme as currently framed.** The programme does not support three independent submissions. It also does not yet support one consolidated submission without external review and real-data validation. The strongest future route is one consolidated applied verification and cautionary paper, described in `THREE_PAPER_FINAL_PUBLICATION_STRATEGY.md`.

**Completed in the programme:** preflight; full-text inspection of the closest prior art; Paper 1 small-`N`, allocation and cluster rechecks with failure accounting; Paper 2 exact and multi-method numerical verification; Paper 3 independent pseudo-target and continuous weak-overlap studies; dependency/overlap reconciliation; reference verification; claim-to-evidence ledger; reproducibility package; external review package; publication strategy; final hash audit.

**Still blocked or unresolved:** independent human review; a real GW-event/sky-map/host-association and catalogue-selection observational validation; full-text inspection of several secondary and newly located references; recovery of the original Paper 3 manuscript, script and `75/4000` output; a validated nonlinear clustered-design variance estimator; primitive uniform-convergence and uniqueness conditions for the Paper 3 limit. These are external or open scientific dependencies, not tasks that can be completed by more re-summarising of the existing files.

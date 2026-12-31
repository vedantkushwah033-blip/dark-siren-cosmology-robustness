# Phase 2 Final Gate Assessment

Date: 2026-12-31.

## Verdict: CONDITIONAL GO

A scientifically defensible methods/diagnostic paper now exists, with a compiled manuscript and supplement, a clear mathematical explanation of the clustered-design failure, new simulations that define the domain of validity of the cluster repair, stronger real-data completeness evidence, and corrected claims about novelty. Specified conditions remain before submission: external human review, author metadata/declarations, final MNRAS layout polish, and author confirmation of data redistribution and APC.

This is **not** a validated H0 measurement and **not** a new general theorem.

## Gate-by-gate table

| Gate | Status | Evidence and output paths |
|---|---|---|
| A. Computational reproduction | PASS | Phase 1 tests rerun 9/9 (`06_REPRODUCIBILITY/phase1_tests_rerun.txt`); Phase 2 checks 17/17 (`06_REPRODUCIBILITY/phase2_tests_output.txt`); all 86 non-self Phase 1 hashes verify OK (`06_REPRODUCIBILITY/phase1_hash_check.txt`; `FINAL_HASHES.txt` itself is self-referential and excluded) |
| B. Audit of prior claims | PASS | Shapley exact; Prop. 6 brute-force 0 violations with exact quantiles; Cor. 1.1 scaling clarified; cluster ratio denominator issue identified (`00_AUDIT/phase1_audit_report.md`, `audit_phase1.json`) |
| C. Cluster failure explanation | PASS | Design effect `1+(m-1)rho`; linear MCAR diagonal ratio 0.549 vs cluster 1.011; nonlinear m=4 diagonal catalogue ratio 0.19 (`01_CLUSTER_ROBUSTNESS/cluster_robustness_report.md`, `sim_cluster_linear_results.csv`, `sim_cluster_dark_siren_results.json`) |
| D. Cluster repair | PARTIAL / SCOPED | Cluster HT and jackknife restore coverage under MCAR equal/mixed cluster designs (coverage 0.87--0.98); informative selection coverage 0.80--0.88, not repaired; no general repair claimed (`01_CLUSTER_ROBUSTNESS/`, manuscript Section 9--10) |
| E. Mathematical contribution | PASS at application level | Prop. 6 is standard Horowitz--Manski (1995) bound, correctly proved in supplement; no new theorem (`03_MATH_REASSESSMENT/mathematical_reassessment.md`, `supplement.tex`) |
| F. Real-data completeness | PARTIAL, IMPROVED | SDSS DR18 aggregate counts obtained; raw spec/photo ratio 0.36--0.76 in r=15--18.5; host weighting shifts implied H0 by ~27 km/s/Mpc; full selection function and host model unavailable; no selection-corrected inference (`02_REAL_DATA_COMPLETENESS/real_data_completeness_report.md`) |
| G. External scientific review | PENDING / BLOCKED | Reviewer package and request prepared; no human review obtained (`04_EXTERNAL_REVIEW/reviewer_package.md`; internal mock clearly not external) |
| H. Manuscript completeness | PASS (scientific), placeholders remain | Main PDF 9 pages and supplement PDF 5 pages compiled with Tectonic; no undefined refs; abstract 219 words; 4 figures and 4 tables traceable; MNRAS-class draft compiles to 7 pages with minor warnings (`05_MANUSCRIPT/`, `05_MANUSCRIPT/build_mnras/`) |
| I. Journal requirements | PASS (assessed) | Current MNRAS and Astronomy & Computing requirements documented; MNRAS fully OA APC GBP 2,356; Data Availability Statement required; AI disclosure required (`05_MANUSCRIPT/submission_package/journal_requirements_assessment.md`) |
| J. Submission readiness | NOT READY | Requires external review, author metadata/declarations, final MNRAS float polish, data redistribution confirmation, APC/waiver confirmation; no submission made |

## Five distinct assessments

1. **Scientific validity:** PASS for the scoped claims. The reproduction, attribution, finite-catalogue theory, cluster failure explanation and standard bound application are sound. The clustered repair is valid only under MCAR/ignorable cluster sampling; informative selection remains an open failure mode.
2. **Methodological novelty:** LOW to MODERATE, application-level only. The statistical tools are standard (Horvitz--Thompson, design effect, Horowitz--Manski). The original contribution is the combined dark-siren diagnostic, attribution and clustered-design stress test.
3. **Empirical validity:** PARTIAL. The historical values are reproduced and diagnosed; the SDSS extracts are public and hashed. No selection-corrected H0 measurement is made. The preserved SDSS extract contains 47.9% of rows at r>17.77 and its provenance must be documented before any selection-corrected use.
4. **Manuscript completeness:** HIGH for scientific content and PDF production. Author names, affiliations, contributions, funding, COI and acknowledgements are placeholders and must be supplied by the authors.
5. **Journal submission readiness:** NOT READY. The paper is a defensible candidate for MNRAS after external review and author/declaration completion. Astronomy and Computing is a secondary option only with a computational-methods reframing.

## What improved in Phase 2

- Mathematical and simulation explanation of the cluster failure, with corrected denominators and new linear/nonlinear simulations across `m`, `rho`, `f` and MCAR/informative designs.
- Clear domain of validity: cluster-robust inference works under MCAR/ignorable cluster sampling, not under informative selection.
- Empirical SDSS DR18 aggregate completeness query and host-weighting sensitivity analysis.
- Proposition 6 reassessed against Horowitz--Manski (1995) and Manski (2003); novelty claims narrowed.
- Theorem 3 proof wording and Corollary 1.1 normalisation clarified; proposition numbering fixed in the manuscript.
- LaTeX compilation resolved with Tectonic; main, supplement and MNRAS-class draft compiled and visually inspected.
- Journal requirements updated to current official pages (MNRAS fully OA and APC; required Data Availability Statement; AI disclosure).
- Full reproducibility rerun: Phase 1 9/9, Phase 2 17/17, 86/86 non-self Phase 1 hashes OK.

## What failed or remains limited

- No validated interval repair under informative unequal-probability cluster selection.
- No full SDSS DR18 selection function or host-population model; no selection-corrected inference.
- Sharp bounds with random `d_L` remain unproved; only fixed-distance bounds are sharp.
- Host-weighting sensitivity (~27 km/s/Mpc at zero contamination) is comparable to the statistical bound widths at small delta.
- MNRAS-class draft has one minor 19.5pt output overfull warning and underfull boxes; final float/table polish is needed.
- No external human review; no author metadata; no submission.

## What remains blocked

1. External human review (essential for the submission gate).
2. Author metadata, contributions, funding, COI and AI-use declaration.
3. Full SDSS selection function and host-population model (required for any validated cosmological H0 inference; not required for the scoped diagnostic paper).
4. Author confirmation of data redistribution terms and APC/waiver coverage.

## Final statement

The manuscript is **not yet ready for submission**. It is scientifically defensible as a scoped methods/diagnostic paper and is ready for external review once author metadata are supplied. If external review raises a critical flaw in the scoped claims, the verdict must be revisited.

# Phase 2 Consolidated Report

Date: 2026-12-31. Workspace: `FREEBUFF_DARK_SIREN_PHASE2/`. The original repository and `FREEBUFF_DARK_SIREN_COMPLETION/` are unchanged (86/86 non-self hashes OK; the Phase 1 manifest's own self-hash naturally fails because a file cannot contain its own SHA-256).

## Final verdict: CONDITIONAL GO

A scientifically defensible paper exists, but specified requirements remain before submission: external human review, author metadata/declarations, final MNRAS layout polish, data redistribution confirmation and APC/waiver confirmation. No submission was made and no external reviewer was contacted.

## What improved

1. **Audit completed.** Shapley recomputation is exact; Proposition 6 has zero violations under exact discrete quantiles (an earlier `np.interp` result of 187 violations was an interpolation artifact); Corollary 1.1 scaling was clarified; the Phase 1 cluster ratio denominator was identified as the total empirical variance (including event variance), not the catalogue variance.
2. **Clustered-design failure resolved mathematically and by simulation.** The diagonal estimator omits the within-cluster covariance and is too small by the design effect `1+(m-1)rho`. New linear simulations (160 cells, R=1000) give MCAR mean diagonal ratio 0.549 versus cluster HT 1.011, with coverage 0.772 versus 0.941; at rho=1 the ratios match `1/(1+(m-1)rho)`. New nonlinear dark-siren simulations (6 scenarios, R=60) reproduce the m=4 failure (catalogue-component diagonal ratio 0.19, coverage 0.767) and show cluster HT/jackknife coverage 0.87--0.98 under MCAR cluster designs.
3. **Domain of validity defined.** Under informative unequal-probability cluster selection, the point estimator stays unbiased but intervals undercover: cluster HT 0.804, jackknife 0.876, bootstrap 0.869. No repair is claimed there.
4. **Real-data validation strengthened.** SDSS DR18 SkyServer aggregate counts show raw spectroscopic/photometric ratios of 0.36--0.76 for r=15--18.5 (and lower when restricted to z=0.005--0.12), demonstrating non-representative selection. Host weighting shifts the zero-contamination implied H0 from 118.7 (uniform) to 91.4 (sky x flux^2) km/s/Mpc, a ~27 km/s/Mpc systematic. No full selection function or host-population model was available, so no selection-corrected inference is claimed.
5. **Mathematical contribution reassessed honestly.** Proposition 6 is the standard Horowitz--Manski (1995) contamination bound, with a correct proof; the new value is application-level only (dark-siren host-redshift median, fixed-distance H0 illustration, event-likelihood envelope). No new theorem is claimed.
6. **Manuscript revised and compiled.** Main manuscript (9 pages) and supplement (5 pages) compiled with Tectonic; no undefined references or overfull boxes in the article-class PDF; 4 figures and 4 tables traceable to outputs; abstract 219 words. An MNRAS-class draft also compiles (7 pages, one minor 19.5pt overfull warning). The stray wording in the Theorem 3 proof, proposition numbering, cluster denominators, completeness results and novelty wording were fixed.
7. **Journal requirements updated.** Current MNRAS is fully open access (APC GBP 2,356 for Papers; 20% RAS member discount), requires a Data Availability Statement and AI-use disclosure; single-anonymous review. Astronomy and Computing is a secondary option (hybrid; about USD 2,780 OA APC), suitable only with a computational-methods reframing.
8. **Reproducibility verified again.** Phase 1 tests 9/9 pass; new Phase 2 checks 17/17 pass; Phase 1 package hash check 86/86 non-self OK.

## What failed or remains weak

- No cluster interval repair under informative selection.
- No full SDSS selection function/host-population model; no validated H0 measurement (H0 ~ 171 remains a diagnostic).
- Sharp ratio-estimator bounds with random d_L are not proved.
- The preserved SDSS extract includes 47.9% of rows at r>17.77 and needs provenance/selection documentation before any selection-corrected use.
- MNRAS-class draft needs final float/table polish and author metadata.
- No external human review exists.

## What remains blocked

1. External human review (gate PENDING).
2. Author names, affiliations, contributions, funding, COI and acknowledgements.
3. Full SDSS DR18 selection function and host-population model (for a validated H0 measurement).
4. Author confirmation of data redistribution terms and APC/waiver coverage.

## Gate summary

| Gate | Status |
|---|---|
| Scientific validity (scoped) | PASS |
| Methodological novelty | LOW/MODERATE, application-level only |
| Empirical validity | PARTIAL (diagnostic; no selection-corrected H0) |
| Manuscript completeness | Scientific content PASS; metadata placeholders remain |
| Journal submission readiness | NOT READY |
| External review | PENDING |
| Final verdict | CONDITIONAL GO |

## Key output paths

- `00_AUDIT/phase1_audit_report.md`, `audit_phase1.json`
- `01_CLUSTER_ROBUSTNESS/cluster_robustness_report.md`, `sim_cluster_linear_results.csv`, `sim_cluster_dark_siren_results.json`
- `02_REAL_DATA_COMPLETENESS/real_data_completeness_report.md`, `sdss_completeness_counts.json`, `sdss_completeness_analysis.json`, `sdss_magnitude_completeness.csv`
- `03_MATH_REASSESSMENT/mathematical_reassessment.md`
- `04_EXTERNAL_REVIEW/reviewer_package.md`, `internal_referee_report.md`
- `05_MANUSCRIPT/main_manuscript.tex`, `supplement.tex`, `build/main_manuscript.pdf`, `build/supplement.pdf`, `build_mnras/main_manuscript_mnras.pdf`, `submission_package/`
- `06_REPRODUCIBILITY/verify_phase2.py`, `phase2_tests_output.txt`, `phase1_tests_rerun.txt`, `phase1_hash_check.txt`
- `07_FINAL_ASSESSMENT/final_gate_assessment.md`, `pdf_render/`
- `FINAL_HASHES.txt`, `PHASE2_CHANGES.md`

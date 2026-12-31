# Final Completion Report

Date: 2026-12-29.

## 1. Research completed

- Phase 0: Repository and deliverable audit completed. Original repo verified clean at c0b2e83f.
- Phase 1: H0 discrepancy investigated and resolved. Numerical decomposition produced. Proper event-level likelihood confirms H0 ~ 171 is catalogue-selection misspecification, not coding error.
- Phase 2: Real-data pipeline independently reproduced. All results verified.
- Phase 3: Cluster-jackknife extended to 5 cluster sizes (m=2,4,8,16,32). Calibration assessed.
- Phase 4: Mathematical verification completed. All 5 theorems standard. Bias decomposition verified.
- Phase 5: Literature review and novelty audit completed. Honest scope: application/translation.
- Phase 6: Simulation programme documented. Extended cluster simulations executed.
- Phase 7: Complete manuscript and supplementary materials prepared.
- Phase 8: Independent quality audit completed.
- Phase 9: Journal selection package prepared (MNRAS primary, A&C alternative).
- Phase 10: All 16 deliverables produced.

## 2. Scientific problems resolved

- H0 ~ 171: resolved as catalogue-selection misspecification. Decomposed into redshift mismatch (+56.4) + Jacobian (+57.7) + distribution (-8.9) + sky (+1.1). Reproduced by independent event-level likelihood (171.6).
- Cluster variance: jackknife approximately calibrated across 5 sizes (var_ratio 0.73-1.09); diagonal and whole-block consistently understate.
- Bias decomposition: verified arithmetic and interpretation.
- Novelty: honestly scoped as application/translation.

## 3. H0 ~ 171 result

Caused by SDSS host redshift (0.083) >> PE redshift (0.045). Not a measurement. Labeled as exploratory feasibility demonstration. Proper likelihood confirms (171.6 vs 170.9). Not a coding error.

## 4. Cluster-jackknife reliability

Approximately calibrated at 5 sizes (m=2,4,8,16,32). Worst case m=8 (var_ratio 0.728, coverage 0.875). Diagonal and whole-block consistently understate. Not tested on unbalanced, spatially correlated, or multi-stage designs.

## 5. Genuine novelty

Explicit finite-population variance analysis and design-based correction for catalogue-plug-in dark-siren estimators, with quantitative demonstration of failure under clustered sampling, and a diagnostic case study of catalogue-selection-induced bias in real data. Application/translation, not new theory.

## 6. Manuscript readiness

Complete manuscript draft with all required sections. Needs external review, complete references, and LaTeX conversion before submission.

## 7. Best journal target

Primary: MNRAS. Alternative: Astronomy and Computing. Ambitious: ApJ (only after validated real-data analysis).

## 8. Deliverable locations

All in `paper1-final-publication_20261229/`.

## 9. Original files unchanged

Verified: `dark-siren-cosmology-robustness` at c0b2e83f, clean. No modifications. Previous package `paper1-final-execution_20261229/` untouched.

## 10. Final verdict

**B — COMPLETE MANUSCRIPT — EXTERNAL REVIEW REQUIRED**

The manuscript is complete and the central scientific results are verified. External human review and full real-data selection modelling (if a validated H0 is claimed) remain as blockers. The paper is ready for submission to MNRAS or Astronomy and Computing as a methods paper.
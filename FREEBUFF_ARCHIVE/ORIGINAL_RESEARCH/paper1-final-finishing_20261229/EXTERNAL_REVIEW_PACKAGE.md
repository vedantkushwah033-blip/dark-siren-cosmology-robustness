# External Review Package

Date: 2026-12-29.

## 1. Contents of the review package

- Final manuscript: `FINAL_MANUSCRIPT.pdf` (and `FINAL_MANUSCRIPT.md`).
- Supplementary material: `SUPPLEMENTARY_MATERIAL.md`.
- Mathematical appendix: `MATHEMATICAL_APPENDIX.md`.
- Reproducibility instructions: `REPRODUCIBILITY_README.md`.
- Claim-evidence ledger: `CLAIM_EVIDENCE_LEDGER.csv`.
- Verified references: `VERIFIED_REFERENCES.md`.
- Cluster extension report: `CLUSTER_EXTENSION_REPORT.md`.
- Real-data reproduction report: `REAL_DATA_REPRODUCTION_REPORT.md`.
- H0 discrepancy resolution: `H0_DISCREPANCY_RESOLUTION.md`.
- Simulation report: `SIMULATION_REPORT.md`.
- Literature and novelty audit: `LITERATURE_AND_NOVELTY_AUDIT.md`.
- Independent quality audit: `FINAL_INDEPENDENT_QUALITY_AUDIT.md`.

## 2. Main methodological contribution

Explicit finite-population variance analysis and design-based Horvitz-Thompson correction for catalogue-plug-in dark-siren H0 estimators, with quantitative demonstration that the diagonal correction fails under clustered sampling (variance ratios 0.01–0.56 across five cluster sizes) and that a cluster-level jackknife is approximately calibrated (0.73–1.09).

## 3. Known limitations (to be disclosed to reviewers)

1. All five theorems are standard results applied to this setting; no new theorem is claimed.
2. Cluster jackknife tested at only one design (one-stage SRS, M=128, equal clusters, constant influence within cluster).
3. Real-data analysis is exploratory; no validated H0 measurement.
4. Simulation model is a toy (K=32 bins, Gaussian noise, no full cosmology).
5. References were recently verified; some entries are textbooks without DOIs.
6. No independent human review has been conducted.

## 4. Questions requiring independent expert assessment

1. Are the five theorems correctly stated and applied? (Statistical theory expert.)
2. Is the Horvitz-Thompson linearization valid for the nonlinear dark-siren estimator? (Survey sampling expert.)
3. Does the cluster jackknife remain calibrated under unbalanced and spatially correlated designs? (Spatial statistics expert.)
4. Is the H0 ~ 171 decomposition (redshift mismatch + Jacobian) complete and correct? (Cosmology/GW expert.)
5. Is the novelty honestly scoped, or should additional prior art be cited? (Literature expert.)
6. Is the real-data pilot's labelling as "exploratory feasibility demonstration" appropriate? (Observational cosmology expert.)

## 5. Reviewer identification

See `EXPERT_REVIEWER_SHORTLIST.md` for candidate reviewers with relevant expertise and publicly available contact information. No contact has been made.
# Remaining Issues

Date: 2026-12-29.

## 1. Scientific blockers

1. No independent human review of the mathematics. The five theorems are standard results verified by the author/agent, but no external statistician has reviewed them.
2. Cluster jackknife tested at only 5 configurations (m=2,4,8,16,32), all one-stage SRS with equal clusters and constant influence. No unbalanced, unequal-probability, spatially correlated, or multi-stage designs.
3. Real-data analysis is exploratory only. No validated H0 measurement. Full selection modelling (SDSS selection function, host population, cosmological model, GW selection, redshift uncertainties) not built.
4. No validated nonlinear clustered-design variance estimator. The cluster jackknife is approximately calibrated but not proven for nonlinear estimators.
5. References list is incomplete (placeholder in manuscript).

## 2. Methodological gaps

6. Simulation toy model (K=32 bins, Gaussian noise) does not capture full cosmological likelihood.
7. No sensitivity analysis on the number of clusters M (fixed at 128).
8. R=80 for sensitivity configs gives large MCSE (~0.11 for var_ratio); larger R needed for firm per-m conclusions.
9. No independent replication of any experiment by a second team.

## 3. Manuscript gaps

10. References incomplete.
11. No figures generated (figures/ empty). Tables present.
12. Author list, affiliations, ORCID not included (to be added by authors).
13. No LaTeX conversion (PDF not generated; no pandoc/pdflatex available).

## 4. What is NOT a blocker

- The H0 ~ 171 result is correctly diagnosed and labeled (not a measurement).
- The mathematical results are verified (standard, no errors).
- The simulation programme is reproducible.
- The novelty is honestly scoped.
- The cluster jackknife shows promising calibration.

## 5. Recommended next steps (in priority order)

1. Obtain external human statistical/mathematical review using EXTERNAL_REVIEW_PACKAGE.md.
2. Complete the references list.
3. Extend cluster-jackknife to unbalanced and spatially correlated designs.
4. Build full real-data pipeline with pre-registered metrics if a validated H0 is needed.
5. Convert manuscript to LaTeX and generate PDF for submission.
6. Submit to MNRAS as primary target.
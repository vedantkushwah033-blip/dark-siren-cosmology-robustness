# Final Independent Quality Audit

Date: 2026-12-29. Conducted as a hostile but fair journal referee.

## 1. Research question importance
Is the research question important? Yes. Finite-catalogue uncertainty is a known but under-quantified problem in dark-siren cosmology. Every dark-siren H0 analysis uses a galaxy catalogue; none fully accounts for the finite-population variance of the catalogue itself. The question "does this uncertainty average out with more events?" has a clear, non-obvious answer (no, under fixed catalogue).

## 2. Methodological contribution
Is the contribution genuinely useful? Partially. The finite-population variance decomposition is standard statistics applied to a new setting. The cluster-jackknife calibration study is useful but limited. The real-data diagnostic (H0 ~ 171 decomposition) is a genuine contribution to understanding catalogue-selection effects. Overall: a modest but defensible methods contribution.

## 3. Literature positioning
Is the positioning accurate? Yes. The novelty assessment honestly scopes all components as low-novelty application/translation. No standard result is presented as novel. The literature review covers recent 2026 work on dark-siren clustering, completeness, and robustness tests.

## 4. Assumptions defensibility
Are assumptions defensible? The simulation assumptions (K=32 bins, Gaussian noise, no cosmology) are clearly stated as a toy model. The real-data pilot assumptions (low-z Euclidean, no selection correction) are documented as limitations. The cluster simulation assumes one-stage SRS with equal clusters, which is restrictive.

## 5. Mathematical results
Are the mathematical results correct? Yes. All five theorems verified as standard. Bias decomposition arithmetic verified: -0.803 = -0.711 + -0.091; +0.230 = 0 + 0.230. No errors found.

## 6. Computational results reproducibility
Are results reproducible? Yes. All scripts run and produce reported outputs. Random seeds documented. Data preserved. Hashes generated.

## 7. Real-data interpretation
Is the real-data interpretation justified? Yes, with caveats. The H0 ~ 171 is correctly labeled as exploratory and not a measurement. The decomposition into redshift mismatch + Jacobian is numerically sound. The proper event-level likelihood confirms the result (171.6 vs 170.9). However, the low-z approximation and lack of selection modelling mean no validated H0 can be claimed.

## 8. Simulations adequacy
Are simulations adequate? Partially. Experiments A-H cover key scenarios with R=300-4000. The cluster extension covers 5 sizes. But: no unbalanced clusters, no unequal probabilities in clustered designs, no spatial correlation, no multi-stage designs. R=80 for sensitivity configs is small.

## 9. Alternative explanations addressed
Yes. The H0 diagnostic tests sky region, weighting, magnitude cuts, and PE redshift. The decomposition isolates redshift mismatch and Jacobian. Coding error ruled out by independent likelihood.

## 10. Reproducibility by another researcher
Can another researcher reproduce the main findings? Yes, from the provided scripts, data, and seeds. The cluster stage5 script requires the finite-catalogue-research code directory (core.py), which is available.

## 11. Issues found and corrected
- Earlier wording "no reliable estimator across m" revised to "approximately calibrated at 3 configurations" based on data.
- Bias decomposition rounding differences resolved (verified -0.803 = -0.711 + -0.091).
- H0 ~ 171 reclassified from potential measurement to exploratory feasibility demonstration.

## 12. Remaining concerns
- No independent human review of mathematics.
- Cluster jackknife not tested on unbalanced or spatially correlated designs.
- Real-data analysis not validated.
- No validated nonlinear clustered-design variance estimator.
- References list is incomplete (placeholder).

## 13. Verdict

The paper is a defensible methods contribution with honest limitations. It is ready for submission to MNRAS or Astronomy and Computing as a methods paper, provided the remaining issues (external review, references, validated real-data analysis if claimed) are addressed. The central scientific result (finite-catalogue variance persists; diagonal correction fails under clustering) is well-supported. The real-data pilot is correctly not presented as a measurement.
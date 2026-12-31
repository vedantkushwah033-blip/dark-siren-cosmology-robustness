# Phase 3 Assessment: Mathematical Contribution and Novelty

Date: 2026-12-31.

## 1. Proposition 6

Proposition 6 is the standard Horowitz-Manski contamination bound:

- Horowitz and Manski (1995), Econometrica 63(2), 281-302, DOI 10.2307/2951627.
- Manski (2003), Partial Identification of Probability Distributions, Springer, DOI 10.1007/b97478.

The sharp quantile interval, CDF-envelope proof and endpoint construction are already established. Phase 2 found zero violations in 4,000 brute-force cases, and the Phase 1 coverage simulation gives 1.000. The theorem label should be read as an application result, not a new general theorem.

## 2. What the dark-siren application adds

- A clear translation of the quantile bound to the low-redshift host-redshift estimator `H0 = c z / d_L` at fixed `d_L`, with a diagnostic table.
- A linear-in-`q` likelihood envelope (`Corollary 6.2`) that shows how missing hosts enter the event-level likelihood.
- An empirical demonstration on GW230529 + SDSS DR18 that host weighting alone shifts the implied H0 by about 27 km/s/Mpc, and that the contamination interval grows from about 7 km/s/Mpc at delta=0.05 to about 165 km/s/Mpc at delta=0.50.
- A provenance finding that the SDSS spectroscopic extract is a mixed targeted compilation, which shows precisely why the representativeness assumption fails in practice.

## 3. What is not new

- The Horvitz-Thompson variance, design effect `1+(m-1)rho`, cluster jackknife/bootstrap and finite-catalogue persistent variance are standard survey-sampling theory.
- The cluster failure is a textbook consequence of omitted covariance; the contribution is the explicit diagnosis and stress test for this dark-siren estimator.
- No new general identification theorem, estimator or inference method is introduced.

## 4. Closest competing research

| Work | Focus | Relation to this paper |
|---|---|---|
| Borghi et al. (A&A 706, A199, 2026) | Catalogue incompleteness and host weighting in CHIMERA | Models completeness parametrically; this paper diagnoses finite-catalogue variance, clustering and contamination sensitivity. |
| Datrier & Hendry (MNRAS 549, stag828, 2026) | Robust magnitude-completeness test for gwcosmo | Tests completeness; this paper shows the representation assumption fails and quantifies weighted H0 sensitivity. |
| Cross-Parkin et al. (JCAP 10, 038, 2026) | Methodological sensitivity in cross-correlation H0 | Studies cross-correlation choices; this paper studies catalogue plug-in variance, clustered failure and H0-discrepancy attribution. |
| Gray et al. (2022); Kalomenopoulos et al. (2026) | Pixelated incompleteness; galaxy clustering effects | Close to the clustering/completeness theme; this paper adds a direct design-based variance diagnosis and interval limits. |
| Standard survey statistics (Horvitz-Thompson; Kish; Cochran; Horowitz-Manski) | Variance and partial identification tools | All formulas used here are standard; the paper applies and tests them. |

## 5. Practical value

The practical value is a transparent diagnostic package: reproduce the H0 discrepancy, separate bookkeeping from selection, explain why the diagonal variance fails under clustering, and show how fast contamination bounds widen. It is useful for authors and referees who need to audit dark-siren catalogue analyses. It does not replace a selection-function and host-population model.

## 6. Novelty verdict

Low-to-moderate, application-level. This is sufficient for an honest specialist methods/diagnostic paper only if the manuscript continues to avoid general-theorem and measurement claims.

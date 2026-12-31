# Literature and Novelty Audit

Date: 2026-12-31. Web verification of primary sources performed on 2026-12-31.

## 1. Verified primary sources

- Borghi, Moresco, Tagliazucchi and Cuomo, "Echoes from the dark: Galaxy catalog incompleteness in standard siren cosmology", A&A 706, A199 (2026), DOI 10.1051/0004-6361/202557354, arXiv:2509.18243. Verified on the A&A site and arXiv. Uses the CHIMERA pipeline; varying completeness; host mass weighting; simulations with 100 BBH events.
- Datrier and Hendry, "Implementing a robust test of galaxy catalogue completeness for dark siren measurements of the Hubble constant", MNRAS 549(1), stag828 (2026), DOI 10.1093/mnras/stag828, arXiv:2502.14164. Verified on arXiv and Oxford Academic. Magnitude-completeness test for gwcosmo; GLADE/GLADE+ GWTC-1 and GWTC-3.
- Cross-Parkin, Howlett, Giani, Blake and Davis, "Dark siren cross-correlations and the sensitivity of H0 to methodological choices", JCAP 10 (2026) 038, DOI 10.1088/1475-7516/2026/10/038, arXiv:2605.06783. Verified on arXiv and INSPIRE. Cross-correlation method; selection effects in theory prediction.

Additional verified relevant work: "How Low Can You Go: Constraining the Effects of Catalog Incompleteness on Dark Siren Cosmology", ApJ (2026), arXiv:2511.04786 (IOPscience).

## 2. Literature matrix

See `literature_matrix.csv` for the full matrix (research question, method, completeness/selection treatment, findings, limitations, difference).

## 3. What is already established

1. Catalogue incompleteness and host weighting bias dark-siren H0 (Borghi et al.; Gray et al.; Datrier and Hendry).
2. Selection effects can be modelled in hierarchical or cross-correlation likelihoods (Borghi et al.; Cross-Parkin et al.).
3. Survey-sampling variance formulas, Taylor linearisation, cluster sampling and jackknife are standard (Horvitz-Thompson; Binder; Kish; Cochran; Rao-Wu).
4. Partial-identification bounds under contamination are standard (Manski).

## 4. Three closest competing approaches

1. CHIMERA / Borghi et al. (2026): full hierarchical modelling of completeness and host weighting. Difference: requires a completeness parameterisation; this work derives model-free sharp bounds and a finite-catalogue variance diagnostic under unknown completeness.
2. Datrier and Hendry (2026): estimates a magnitude completeness limit inside gwcosmo. Difference: gives a data-driven completeness threshold, not bounds on H0 under arbitrary missing-host redshift distributions.
3. Cross-Parkin et al. (2026): cross-correlation likelihood with selection in the theory prediction. Difference: different estimator (cross-correlation), not catalogue plug-in weighting; no finite-population variance analysis.

## 5. What is genuinely new here

1. Explicit finite-population variance decomposition and design-based correction for the catalogue-plug-in dark-siren H0 estimator, with a quantitative demonstration that the diagonal correction fails under clustered sampling.
2. Order-averaged attribution of the 105 km/s/Mpc discrepancy to host-redshift mismatch, pair-distribution spread and the flat-prior H0/dL^3 weight, including interaction terms and power-tilt refutation.
3. Sharp contamination bounds for the host-redshift median and implied H0 under unknown completeness, applied to GW230529 + SDSS DR18.

## 6. What is not new

- The Horvitz-Thompson linearised variance and its exact unbiasedness under independent Bernoulli sampling.
- The persistence of catalogue variance (standard plug-in / two-sample theory).
- Cluster-jackknife resampling.
- The contamination bounds themselves (Manski-type), and the incompleteness effect on dark-siren H0.

## 7. Novelty classification

- New statistical theorem or method: NO. The mathematics is standard prior art.
- New identification/bounding framework: NO in general; the application to host-z contamination in dark-siren inference is a modest new application.
- Genuine contribution: application/translation with a careful diagnostic case study and a sharp sensitivity-bound illustration. Moderate novelty for an astronomy methods journal; not sufficient for a general statistics journal.

## 8. Recommendation

Do not claim a new general theorem or a validated H0 measurement. Position as a methods/diagnostic paper: finite-catalogue uncertainty and catalogue-selection sensitivity in dark-siren H0 inference.

# Research Summary

**Title:** Finite Galaxy-Catalogue Uncertainty and Catalogue-Selection Sensitivity in Dark-Siren H0 Inference.

**One sentence:** The historical dark-siren H0 ~ 171 km/s/Mpc result from GW230529 with an SDSS galaxy catalogue is reproduced, explained as catalogue-selection and weighting sensitivity, and used to delimit what finite-catalogue methods can and cannot claim.

## What the paper does

1. **Independent reproduction.** An independent implementation matches the historical estimator medians (65.68, 113.19, 170.91, 171.62 km/s/Mpc) to better than 0.004 km/s/Mpc.
2. **Shapley attribution.** The 41 km/s/Mpc difference between raw host-z pair weighting (113.19) and flat-prior weighting (170.91) decomposes exactly into host-redshift (48.67), full-distribution (25.80) and flat-weight (30.75) contributions, with large interactions. A pure power-law tilt is rejected.
3. **Finite-catalogue variance.** Under independent Bernoulli sampling the diagonal variance estimator is valid. Under clustered sampling it fails by the design effect `1+(m-1)rho`; cluster HT and jackknife restore coverage under MCAR cluster designs.
4. **Limits.** Under informative unequal-probability selection the point estimator stays unbiased but intervals undercover. A Phase 3 simulation tests jackknife and bootstrap variants; none is uniformly calibrated (best studentized bootstrap mean 0.952, range 0.898-0.978).
5. **Contamination bounds.** Proposition 6 applies the standard Horowitz-Manski bound to the dark-siren quantile. Bounds widen strongly with the allowed missing fraction. Host weighting alone shifts the fixed-dL implied H0 from 118.7 to 91.4 km/s/Mpc.
6. **Data provenance.** The SDSS DR18 spectroscopic extract has no r<17.77 cut. 47.9% of rows are fainter, from lowz_lrg/southern/legacy/BOSS programs; 34 rows have photometric type 6. It is a mixed targeted sample, not a complete main-sample catalogue.

## What the paper does not claim

- No H0 measurement.
- No new general theorem.
- No selection-corrected cosmological inference.
- No validated general repair for informative cluster selection.
- No external human review yet.

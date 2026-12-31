# Competing Methods and Positioning

Date: 2026-12-31.

## Three closest approaches

1. **CHIMERA / Borghi et al. (2026)** - full hierarchical Bayesian inference with a completeness model and host mass weighting. Strength: uses all catalogue information and models selection probabilistically. Limitation: results depend on the completeness parameterisation and host model. Our relation: we ask what can be said with no completeness parameterisation, using sharp contamination bounds and a finite-catalogue variance diagnostic. We do not claim to outperform CHIMERA on real inference.

2. **gwcosmo completeness test / Datrier and Hendry (2026)** - estimates a magnitude completeness limit without a luminosity function prior. Strength: simple, data-driven threshold. Limitation: magnitude limit is not a bound on H0 under arbitrary missing-host redshift distributions. Our relation: complementary sensitivity tool; both can be used together.

3. **Dark-siren cross-correlations / Cross-Parkin et al. (2026)** - uses shared large-scale structure and puts selection effects into the theory prediction. Strength: avoids explicit missing-population modelling. Limitation: different estimator and different systematics; not a plug-in catalogue likelihood. Our relation: our variance analysis applies to the standard catalogue plug-in estimator, not to cross-correlations.

## Also relevant

- Gray et al. (2020, 2022): pixelated completeness correction in gwcosmo.
- Kalomenopoulos et al. (2026): clustering effects on dark-siren H0 in simulations.
- McMahon et al. (2026): DES Y6 Gold + GWTC-4 H0 = 71.7 (+22.7/-18.3).
- "How Low Can You Go" (2026): bright magnitude cuts may suffice for well-localised events.

## Positioning statement

Our methods are standard survey-sampling and partial-identification tools applied to the dark-siren catalogue plug-in estimator. The defensible contribution is diagnostic: independent reproduction, quantitative attribution of a 105 km/s/Mpc discrepancy, demonstration of clustered-design failure, and a sharp sensitivity-bound illustration. We do not claim a new general method or to supersede the papers above.

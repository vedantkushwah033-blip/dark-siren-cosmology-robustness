# Paper 3 exact shared-latent PPP pilot readout

**Status:** exploratory pilot; not a final scientific result.  
**Workflow run:** 47486089450  
**Branch:** `research/paper3-bayesian-missing-galaxies-20261205`  
**Seed:** 20261206  
**Replicates:** 50  
**Monte Carlo validation draws:** 30,000

## Experiment configuration

- True $H_0$: 70.0
- GW events per replicate: 4
- Parent PPP rate: 1,200
- Completeness truth: intercept 0.8, slope -1.4
- Compared exact shared-latent PPP marginalization with an independent expected-intensity approximation.

## Pilot metrics

| Metric | Exact shared-latent | Independent intensity approximation |
|---|---:|---:|
| Bias | -0.16197896410930682 | -0.1602232848352611 |
| RMSE | 5.047896947591607 | 5.048810245877613 |
| 68% interval coverage | 0.70 | 0.70 |
| 95% interval coverage | 0.94 | 0.94 |
| Mean 68% interval width | 11.426204442057138 | 11.421610677541539 |
| Mean 95% interval width | 22.061082121955597 | 22.05551080009639 |

## Independent shared-catalogue Monte Carlo identity check

- Exact marginal likelihood: 8.454499342945696e-13
- Monte Carlo mean: 8.452159361434123e-13
- Monte Carlo standard error: 3.3173684570395296e-16
- Standardized discrepancy: -0.7053728103694701
- Relative difference: -0.0002767735162846101

The exact-vs-Monte-Carlo check is consistent at substantially less than one Monte Carlo standard error in standardized magnitude.

## Runtime

288.604380607605 seconds for the 50-replicate experiment.

## Interpretation limits

This is a small synthetic pilot, not a real-data cosmological measurement. It uses redshift only, uniform host probability over the parent galaxy population, a fixed parent PPP rate and known parent redshift shape. It omits sky positions, galaxy marks, peculiar velocities and detector selection. Posterior grids are finite and coverage estimates are pilot-scale. The likelihood is exact only under the stated shared-PPP/uniform-host assumptions.

The near-identical pilot summaries do **not** establish that the independent approximation is generally valid or that the exact model has a measurable practical advantage. A larger, preregistered comparison with regimes designed to expose shared-host dependence is required.

## Data persistence note

The experiment completed successfully, but the workflow's direct Git push failed because the runner's `GITHUB_TOKEN` had read-only Contents permission (HTTP 403). The runner did create the seven raw-output files locally. A subsequent workflow revision adds a GitHub Actions artifact upload step so the raw compressed galaxy and event tables, replicate table, posterior JSON, Monte Carlo check and manifest can be retained independently of the Git push. Do not treat the raw files as archived on the branch until their artifact or commit is verified.

# Paper 3 exact shared-latent PPP: 200-replicate readout

Run date: 2026-12-05 (UTC workflow timestamp)
Workflow run: https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47490447067
Research branch: `research/paper3-bayesian-missing-galaxies-20261205`

## Reproducibility and archive status

The 200-replicate run completed successfully. The workflow's exact-likelihood test suite passed, the 200 synthetic datasets were generated, the raw data artifact uploaded, and all run outputs were committed to the Paper 3 research branch.

Archive directory: `artifacts/paper3_exact_latent_20261207/`

The directory contains:
- `paper3_exact_latent_galaxies.csv.gz`: all simulated parent galaxies across replicates, with catalogue inclusion and host-use indicators.
- `paper3_exact_latent_events.csv.gz`: event-level host identities, host catalogue status, redshifts, true/observed distances and noise scales.
- `paper3_exact_latent_replicates.csv`: replicate-level posterior summaries for both likelihood arms.
- `paper3_exact_latent_first_posterior.json`: first replicate's posterior grid and supporting data.
- `paper3_exact_latent_mc_check.json`: direct Monte Carlo integration check.
- `paper3_exact_latent_summary.json`: aggregate metrics and limitations.
- `paper3_exact_latent_manifest.json`: software versions, hashes and runtime.

The GitHub Actions artifact is named `paper3-exact-shared-latent-raw-data`, artifact ID `15920801359`, SHA-256 digest `ad76fc6d5a322e4977ecfca2d8d920cf3280141864e57347c4e0c6955f387278`, with expiry 2027-03-05. The files are also committed in Git, so the archive is not dependent on the 90-day Actions retention window.

## Experiment configuration

- Replicates: 200
- Base seed: 20261207; replicate seeds increment by 10007.
- True (H_0): 70 km s\(^{-1}\) Mpc\(^{-1}\)
- Events per synthetic dataset: 4
- Parent PPP rate: 1200
- Completeness truth: logistic intercept 0.8, slope -1.4
- Posterior grid: 13 values of (H_0), 7 intercept values, 7 slope values.
- Direct shared-catalogue Monte Carlo check: 100,000 draws.
- Runtime: 1,987.77 seconds (about 33.1 minutes).

## Aggregate results

| Metric | Exact shared-latent | Independent expected-intensity approximation |
|---|---:|---:|
| Bias (km s\(^{-1}\) Mpc\(^{-1}\)) | 0.70825 | 0.71052 |
| RMSE (km s\(^{-1}\) Mpc\(^{-1}\)) | 5.64044 | 5.64173 |
| 68% interval coverage | 0.630 | 0.630 |
| 95% interval coverage | 0.985 | 0.985 |
| Mean 68% interval width | 11.55245 | 11.54759 |
| Mean 95% interval width | 22.23259 | 22.22666 |

The direct Monte Carlo identity check gave:
- Exact marginal likelihood: (1.5447003066\times10^{-12})
- Monte Carlo mean: (1.5445495271\times10^{-12})
- Monte Carlo standard error: (2.9464317093\times10^{-16})
- Standardized discrepancy: -0.5117
- Relative difference: -0.00009761

## Interpretation

1. The independent Monte Carlo check is consistent with the derived exact shared-PPP marginal likelihood at this tested parameter point.
2. The two likelihood arms give nearly indistinguishable aggregate posterior performance in this configuration. This is a substantive negative result for the claim that exact shared-latent marginalization necessarily improves (H_0) point estimation or interval coverage in this regime.
3. The observed 68% coverage of 63% is below nominal, while 95% coverage of 98.5% is above nominal. The calibration is not yet satisfactory and must be studied rather than hidden.
4. The current posterior grid is coarse and bounded to (H_0\in[55,85]). Grid effects and boundary truncation may affect interval calibration.
5. The experiment is synthetic, redshift-only, has four events, uniform host probabilities, fixed parent PPP rate and known parent redshift shape. It omits sky positions, galaxy marks, peculiar velocities, redshift errors and detector selection. No claim about real GW data follows.

## Next registered run

The workflow has been advanced to a 300-replicate run with 200,000 direct Monte Carlo draws, a new seed and a separate output directory:
`artifacts/paper3_exact_latent_20261208/`.

This is a replication/calibration extension, not a change to the scientific model. The run must be checked for successful tests, complete artifact upload, branch commit and unchanged `main` before it is reported as complete.

## Scope firewall

This document concerns Paper 3 only: Bayesian hierarchical modelling of a shared latent missing-galaxy population. It does not incorporate Paper 1 galaxy-host reconstruction or Paper 2 finite-population validation/IPW/FPC methods.

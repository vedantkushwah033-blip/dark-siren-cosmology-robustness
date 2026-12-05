# Paper 3 — Bayesian hierarchical modelling of missing galaxy populations

**Status:** exploratory synthetic prototype; not publication-ready.  
**Date:** 2026-12-05.  
**Scope:** Paper 3 only. No Paper 1 host-reconstruction development and no Paper 2 finite-population validation or inclusion-probability uncertainty work.

## Research question

Can a Bayesian model that represents the unobserved part of a galaxy population propagate catalogue incompleteness into dark-siren cosmological inference more coherently than an observed-catalogue-only host mixture?

This is not a novelty claim. Missing-host and catalogue-selection modelling are established topics; a targeted literature review is required before claiming a contribution.

## Synthetic population model

The parent population is a Poisson point process on redshift:
\[
N_{\rm parent}\sim\operatorname{Poisson}(\Lambda),\quad
p(z)=\frac{3z^2}{z_{\max}^3-z_{\min}^3},\quad z\in[0.01,0.25].
\]
The pilot fixes \(\Lambda=3000\) and the parent redshift shape. Catalogue inclusion is a redshift-dependent thinning process:
\[
R_i\mid z_i,\eta\sim\operatorname{Bernoulli}\{c(z_i\mid\eta)\},\quad
c(z\mid\eta)=\operatorname{logit}^{-1}(\eta_0+\eta_1x(z)),
\]
where \(x(z)=2(z-z_{\min})/(z_{\max}-z_{\min})-1\). The missing population has PPP intensity
\[
\lambda_{\rm miss}(z\mid\eta)=\Lambda p(z)\{1-c(z\mid\eta)\}.
\]

Observed catalogue counts in ten redshift bins have independent Poisson likelihood with means
\[
\mu_j(\eta)=\Lambda\int_{B_j}p(z)c(z\mid\eta)\,dz.
\]

## Current posterior approximation

For GW distance datum \(d_k\), define Gaussian distance likelihood \(g(d_k\mid z,H_0)\). The prototype uses
\[
f(d_k\mid H_0,\eta,C_{\rm obs})=
\frac{\sum_{z_i\in C_{\rm obs}}g(d_k\mid z_i,H_0)
+\Lambda\int p(z)\{1-c(z\mid\eta)\}g(d_k\mid z,H_0)\,dz}
{N_{\rm obs}+\Lambda\int p(z)\{1-c(z\mid\eta)\}\,dz}.
\]
The finite-grid posterior is
\[
p(H_0,\eta\mid D_{\rm cat},D_{\rm GW})\propto
p(H_0)p(\eta)L_{\rm cat}(\eta)\prod_k f(d_k\mid H_0,\eta,C_{\rm obs}).
\]

**Critical qualification:** the missing term integrates the *expected PPP intensity*. This is not exact marginalization over one shared finite latent missing-galaxy realization across all GW events. The product of normalized expected-intensity event densities is a tractable approximation. An exact shared-realization model must account for dependence when multiple events can share a latent host. This is a central next task, not a result already solved.

The current pilot also fixes \(\Lambda\) and the parent redshift distribution, and uses a coarsened ten-bin catalogue likelihood. It is a restricted hierarchical prototype, not yet the final paper model.

## Simulation design

- 500 independent datasets; seed schedule \(s_r=20261205+10007r\).
- True \(H_0=70\) km s\(^{-1}\) Mpc\(^{-1}\), \(\Omega_m=0.3\).
- True completeness coefficients \((\eta_0,\eta_1)=(0.8,-1.4)\).
- Parent PPP rate 3000; ten GW events per replicate.
- GW hosts are sampled uniformly from the full simulated parent population.
- Distance noise: \(\sigma_k=\max(20\,\mathrm{Mpc},0.07d_{L,k}^{\rm true})\).
- Posterior grid: 41 H0 points, 11 intercept points, 11 slope points.
- Arms: hierarchical expected-missing-intensity; observed-only; oracle full-parent simulation-only.

## Pilot results

All results are synthetic and exploratory, not real GW measurements.

| Arm | Median bias | Median RMSE | 68% coverage | 95% coverage | Mean 68% width | Mean 95% width |
|---|---:|---:|---:|---:|---:|---:|
| Hierarchical | +0.727 | 4.041 | 0.692 | 0.962 | 8.027 | 16.028 |
| Observed-only | -1.204 | 4.069 | 0.672 | 0.954 | 8.824 | 17.491 |
| Oracle simulation-only | +0.737 | 4.041 | 0.690 | 0.962 | 8.018 | 16.004 |

Units are km s\(^{-1}\) Mpc\(^{-1}\). Coverage is empirical across 500 repeated datasets; Wilson 95% Monte Carlo intervals are in the JSON summary. Across replicates, posterior mean completeness intercept averaged 0.808 (truth 0.8; RMSE 0.126) and slope averaged -1.393 (truth -1.4; RMSE 0.192).

The hierarchical arm has slightly better empirical coverage and narrower intervals than observed-only in this design, but RMSEs are effectively indistinguishable. This does not establish superiority or general calibration improvement. A single-dataset grid refinement changed the H0 median by about 0.215; this is not a global convergence proof.

## Validation and limitations

- Five focused tests passed locally.
- 500-replicate fixed-truth simulation completed.
- Grid-refinement diagnostic completed on one deterministic dataset.
- No real LVK or survey data; no sky position, luminosity, stellar mass, detector selection, peculiar velocity, or redshift measurement error.
- Parent rate and redshift shape are fixed, not inferred.
- Missing galaxies are integrated at the intensity level, not explicitly sampled as a shared latent catalogue.
- Full repository test suite and independent external likelihood implementation have not been run.

## Next research tasks

1. Derive and implement exact shared-latent-population marginalization or a validated latent-population sampler.
2. Infer parent rate and redshift-population parameters; study identifiability.
3. Add galaxy marks and sky positions only after the redshift-only model is validated.
4. Keep catalogue inclusion distinct from GW detector selection.
5. Run prior-based SBC, multi-truth fixed-parameter coverage, prior sensitivity, misspecification and broad grid convergence.
6. Perform targeted literature review before any novelty claim.

## Reproducibility

The simulation is deterministic from the code and 500-seed schedule. GitHub Actions run `47485378000` completed successfully on this research branch; the five focused Paper 3 tests passed, the 500-replicate simulation completed, and the artifact-archiving step succeeded. The branch stores the replicate CSV/JSON summaries, example posterior, grid diagnostic, manifest, all 1,499,843 parent-galaxy records in ten base64-wrapped gzip CSV chunks, and all 5,000 GW-event records in a compressed export under `artifacts/paper3_pilot_20261205/`. The workflow runtime was about 47 seconds for the simulation step (about 66 seconds including grid check and raw-data export). The main branch was not changed.

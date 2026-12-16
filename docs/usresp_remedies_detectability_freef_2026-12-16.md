# Coverage collapse, remedies, detectability, free-f and reproducibility checks (16 Dec 2026)

All cells: truth H0=70, hidden host z=0.035, f=0.30 (and f=0 controls), noise 5% and 10%, 2,000 replicates, nested 100-event pools; seeds in each JSON `_meta`. Code: `usresp_darksiren/stat_dev.py`, `asymp.py`, `free_f.py`, `fig3.py`; results in `usresp_darksiren/results/`. Costs (1 core): stat_dev 8 s per cell; free_f 104-140 s per cell; asymptotics seconds. Figure: `figures/fig3_remedies_coverage.png`.

## 1. Reproducibility audit (so far)
- **Test suite** at `ecb26088`, run without stopping at first failure: 655 passed, 1 failed, 374 s. The failure, `tests/test_prior_threshold_factorial.py::test_experiment_manifest_records_design_and_artifact_counts`, raises `importlib.metadata.PackageNotFoundError: dark-siren-cosmology-robustness` because the package is not pip-installed in this sandbox and the test calls `version()` unguarded (`build_manifest` itself records `package_version=None` by design). So it is an environment issue; I did not edit the test. I have not run the suite with the package installed (pip installs are disabled here), so the claim that it then passes is **not verified**. This branch has 656 tests; the longer phase-I branch has more.
- **Archive hashes recorded in the repository** (`docs/corrected_hidden_host_rerun_provenance_2026-10-27.md`, present on the checkpoint branches, e.g. commit `adc34da1`; not on this branch's base): surface run 40417072115 / artifact 12696905126 `c2c2c485d6b5357ffe58c1540a013b0da3cbdbada48c653094d08f1ce1974974`; assumptions run 40417072147 / 12696226361 `ee684f9ee3b59717f62c6149ea15e05cb0ea3bf2ff1703294e0b7006dc4b9ff8`; prior-support run 40417072086 / 12695694723 `0e82705ebc2cb6808bb320a0b3e7e9b94a4d8fa2bcb9dd51cf567366fdcc4fab`; paired run 40417072077 / 12695609236 `ab680e0de5256397f76513f320a99b81f40fcc5ca11c9efa4dabf5b4aa779743`. GitHub's current metadata digests for the first three are identical. Historical (pre-correction) hashes: surface `452cc37b…bd67`, assumptions `94b3cb3f…4356`, prior-support `61f78104…9c16`, paired `abc6f451…0d47`. The repo document states that the corrected and historical artifacts were downloaded and compared row by row (max numeric difference 8.7e-12). **I have not seen the archive files**; the byte-level audit is still open.

## 2. Coverage-collapse relation
Setting: one-parameter misspecified model, n i.i.d. events. Let H0† be the pseudo-true value, delta = H0† - H0*, I = -E_g l''(H0†), J = E_g l'(H0†)^2 (per event; g = true mixture). Under the usual regularity conditions (Kleijn & van der Vaart 2012; White 1982; not re-proved here): the maximum-likelihood estimate is asymptotically N(H0†, J/(n I^2)) and the posterior is asymptotically N(estimate, 1/(n I)). Hence the nominal 100(1-alpha)% central interval (z = z_{1-alpha/2}) covers H0* with probability

  cov(n) -> Phi(z r - tau) - Phi(-z r - tau),  r = sqrt(I/J) (the ratio of posterior to sandwich standard deviation, since V_post = 1/(nI) and V_sand = J/(n I^2)),  tau = sqrt(n) * delta * I / sqrt(J).

Coverage therefore depends on (z, r, tau) only; tau grows like sqrt(n), so coverage -> 0 for delta != 0 and the decay is exponential in n. The relation is asymptotic: it assumes the posterior is near-Gaussian and ignores the prior boundary [50,90] and the truncation of d at 0.
Per-event constants from quadrature (`asymp.py`):
| noise | H0† | delta | I | J | r | tau at n=5/10/30/100 |
|---|---|---|---|---|---|---|
| 5% | 74.40 | 4.40 | 0.0719 | 0.2452 | 0.54 | 1.43 / 2.02 / 3.50 / 6.39 |
| 10% | 74.15 | 4.15 | 0.0163 | 0.0262 | 0.79 | 0.93 / 1.32 / 2.28 / 4.16 |

(In the table r = sqrt(I/J) and tau uses sigma_s = sqrt(J)/I.) Check of the score at H0†: E_g l' = 8e-4 and 4e-4, i.e. the stationarity condition holds to quadrature accuracy.

Prediction vs 2,000-replicate Monte Carlo (standard posterior of the omitted arm, coverage of the true H0):
| noise | n | MC 68% | formula 68% | MC 95% (se) | formula 95% |
|---|---|---|---|---|---|
| 5% | 5 | 0.158 | 0.162 | 0.325 (0.010) | 0.350 |
| 5% | 10 | 0.063 | 0.064 | 0.151 (0.008) | 0.168 |
| 5% | 30 | 0.002 | 0.001 | 0.005 (0.002) | 0.007 |
| 5% | 100 | 0.000 | 0.000 | 0.000 (0.000) | 0.000 |
| 10% | 5 | 0.384 | 0.398 | 0.720 (0.010) | 0.723 |
| 10% | 10 | 0.261 | 0.279 | 0.568 (0.011) | 0.587 |
| 10% | 30 | 0.062 | 0.066 | 0.199 (0.009) | 0.230 |
| 10% | 100 | 0.001 | 0.000 | 0.002 (0.001) | 0.004 |

The formula tracks the simulations within about 0.03 at every n (largest gap 0.031 at 10% noise, n=30, 95%) without fitting any parameter. Its errors are largest at small n and moderate tau, as expected for an asymptotic result. It is a description of the mechanism (bias fixed, width ~ n^-1/2), not a new theorem. At 20% noise, and in the tie case z_h=0.03, I have not tested it.

## 3. Remedies (coverage of the true H0 is the target; 95% intervals, f=0.30)
Sandwich: theta_hat +- z sqrt(sum s_i^2)/|l''| (Muller 2013 style, finite-difference scores and curvature at the posterior mode, step 0.2). Tempered: posterior proportional to exp(eta * loglik) with eta = min(1, |l''| / sum s_i^2) estimated from the data (a width-matching tempering, not full SafeBayes).
| noise | method | n=5 | n=10 | n=30 | n=100 | covers H0† at n=100 |
|---|---|---|---|---|---|---|
| 5% | standard posterior | 0.325 | 0.151 | 0.005 | 0.000 | 0.710 |
| 5% | sandwich | 0.564 | 0.428 | 0.050 | 0.000 | 0.947 |
| 5% | tempered | 0.551 | 0.380 | 0.041 | 0.000 | 0.947 |
| 10% | standard posterior | 0.720 | 0.568 | 0.199 | 0.002 | 0.884 |
| 10% | sandwich | 0.648 | 0.646 | 0.344 | 0.013 | 0.945 |
| 10% | tempered | 0.762 | 0.656 | 0.322 | 0.012 | 0.946 |

- Both remedies widen the intervals and raise coverage of H0† to 0.94-0.95 at n=100 (the standard posterior reaches 0.71-0.88 of H0†), but coverage of the true H0 is 0.000-0.013 at n=100. They correct the width for the misspecified model; they cannot remove the bias delta. This is the expected consequence of their target being H0†, not a failure of implementation.
- Small-n cost with a correct model (f=0 controls, coverage of 70): the sandwich interval covers only 0.82-0.83 at n=5 and 0.89-0.90 at n=10, reaching 0.94-0.95 at n=100; the tempered posterior stays 0.95-0.97 (mean eta about 0.93, never above 1 by construction).
- I did not implement full SafeBayes (grid over eta with prequential loss) nor a bootstrap interval; both also target H0†.

## 4. Free-f missing-host analysis (coverage of the true H0, 95%, 2,000 replicates)
Prior f ~ U[0, 0.6] on a 0.02 grid, H0 ~ U[50, 90] on a 0.1 grid (the coarser H0 grid is a small discretisation difference from the main runs).
| noise | f | missing component | n=5 | n=10 | n=30 | n=100 | mean posterior f at n=100 |
|---|---|---|---|---|---|---|---|
| 5% | 0.3 | point host, location known | 0.954 | 0.953 | 0.952 | 0.957 | 0.30 |
| 5% | 0.3 | volume-uniform (mis-shaped) | 0.706 | 0.593 | 0.352 | 0.071 | 0.19 |
| 10% | 0.3 | point host, location known | 0.951 | 0.955 | 0.948 | 0.949 | 0.30 |
| 10% | 0.3 | volume-uniform (mis-shaped) | 0.768 | 0.571 | 0.204 | 0.003 | 0.08 |
| 5% | 0.0 | point host, location known | 0.957 | 0.956 | 0.956 | 0.951 | 0.01 |
| 5% | 0.0 | volume-uniform (mis-shaped) | 0.977 | 0.965 | 0.954 | 0.949 | 0.01 |
| 10% | 0.0 | point host, location known | 0.940 | 0.943 | 0.938 | 0.953 | 0.03 |
| 10% | 0.0 | volume-uniform (mis-shaped) | 0.963 | 0.964 | 0.958 | 0.958 | 0.01 |

- If the missing component has the right shape and location, free f restores nominal coverage at every n (0.948-0.957 at f=0.30), recovers f (mean 0.30), and costs width: the 95% interval is 1.7 vs 1.46 (5% noise, n=100) for the oracle arm, and 8.7 vs 6.7 at n=5.
- If the missing component is mis-shaped (spread uniformly in comoving volume while the truth is a single host), free f does not protect: coverage still collapses (0.07 at 5% noise and 0.003 at 10% noise at n=100). With f=0 it is harmless (0.95-0.98).
- This is the main warning for the paper: a flexible fraction is not enough; the shape of the missing population matters. I tested one mis-shaped alternative only; "volume-uniform" is my simplified stand-in, not the gwcosmo implementation.
- The "known location" variant uses information (z_h) an analyst would not have. It is an upper bound, not a competitor that can be deployed.

## 5. Posterior-predictive detectability
Statistic: Kolmogorov-Smirnov distance of the probability-integral-transform values u_i = F(d_i; theta_hat) from uniform, with theta_hat the posterior mode of the omitted model. Threshold: the 95th percentile of the same statistic in f=0 replicates at the same noise (null calibrated by simulation at the true parameters; an analyst would need a parametric bootstrap at theta_hat, not tested here). Power at f=0.30:
| noise | n=5 | n=10 | n=30 | n=100 |
|---|---|---|---|---|
| 5% | 0.33 | 0.58 | 0.95 | 1.00 |
| 10% | 0.23 | 0.38 | 0.77 | 1.00 |
Against these, coverage of the standard 95% interval is 0.33/0.15/0.005/0.000 (5%) and 0.72/0.57/0.20/0.002 (10%). At n=10 the interval is already failing while the test detects the omission in 58% (5%) and 38% (10%) of data sets. Detection becomes reliable only once coverage has essentially collapsed. One statistic only; other tests (for example a likelihood-based check against the free-f model) were not tried.

## 6. What this does and does not support
Supported (in this toy model, these cells): the mechanism and size of coverage collapse; the asymptotic formula; remedies for the interval width but not the bias; free-f as an effective fix only when the missing shape is right; detectability lagging damage.
Not supported: any claim about real GW data, selection effects, unknown sigma, hidden hosts spread over redshift (only one mis-shaped variant), or truths other than 70 (not run).

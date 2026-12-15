# Multi-event results, validation and compute cost (15 Dec 2026)

Scope (approved by the user, 15 Dec 10:23 IST): truth H0=70, noise 5% and 10%, f in {0, 0.30}, hidden host z_h=0.035, omitted-host vs oracle arms. No n=1 reruns, no bootstrap, no sensitivity sweep. All sensitivity configurations remain **not run**.
Code: `usresp_darksiren/hh_model.py` (independent reimplementation, equal to the repo to 1e-16), `mc_multi.py` (Monte Carlo), `exact_multi.py` (quadrature). Intervals: equal-tailed from the trapezoid CDF on the repo's 0.025-wide H0 grid over the prior [50,90] (the quadrature uses a 0.05 grid). Events are independent; the n-event posterior multiplies single-event likelihoods under the uniform prior. sigma is the value for H0=70 for every event.
For f=0 the oracle arm equals the omitted arm, so it is not run separately.

## 1. Validation of exact n=2 and n=3 against independent Monte Carlo
Exact = quadrature over the event noise grid (finest of two resolutions). MC = 200,000 replicates (seed 20261215); MC standard error about 0.0010 (68%) and 0.0002-0.0011 (95%). Quadrature accuracy is the difference between its two resolutions (n=3: up to 0.0075).
| noise | f | arm | n | exact 68 / 95 | MC 68 / 95 | MC - exact |
|---|---|---|---|---|---|---|
| 5% | 0.0 | omitted | 1 | 0.6755 / 0.9517 | 0.6765 / 0.9523 | +0.0010 / +0.0006 |
| 5% | 0.0 | omitted | 2 | 0.6743 / 0.9485 | 0.6772 / 0.9495 | +0.0029 / +0.0010 |
| 5% | 0.0 | omitted | 3 | 0.6794 / 0.9449 | 0.6782 / 0.9494 | -0.0012 / +0.0045 |
| 5% | 0.3 | omitted | 1 | 0.4757 / 0.6912 | 0.4768 / 0.6921 | +0.0011 / +0.0009 |
| 5% | 0.3 | omitted | 2 | 0.3478 / 0.5481 | 0.3477 / 0.5487 | -0.0001 / +0.0006 |
| 5% | 0.3 | omitted | 3 | 0.2683 / 0.4580 | 0.2663 / 0.4626 | -0.0019 / +0.0046 |
| 5% | 0.3 | oracle | 1 | 0.6788 / 0.9546 | 0.6762 / 0.9559 | -0.0026 / +0.0013 |
| 5% | 0.3 | oracle | 2 | 0.6762 / 0.9487 | 0.6775 / 0.9489 | +0.0013 / +0.0002 |
| 5% | 0.3 | oracle | 3 | 0.6764 / 0.9485 | 0.6781 / 0.9487 | +0.0017 / +0.0002 |
| 10% | 0.0 | omitted | 1 | 0.7341 / 0.9910 | 0.7351 / 0.9911 | +0.0010 / +0.0001 |
| 10% | 0.0 | omitted | 2 | 0.6976 / 0.9637 | 0.6968 / 0.9651 | -0.0008 / +0.0014 |
| 10% | 0.0 | omitted | 3 | 0.6808 / 0.9541 | 0.6817 / 0.9547 | +0.0009 / +0.0006 |
| 10% | 0.3 | omitted | 1 | 0.6345 / 0.9936 | 0.6353 / 0.9938 | +0.0008 / +0.0001 |
| 10% | 0.3 | omitted | 2 | 0.5272 / 0.8739 | 0.5286 / 0.8741 | +0.0014 / +0.0002 |
| 10% | 0.3 | omitted | 3 | 0.4538 / 0.8059 | 0.4595 / 0.8032 | +0.0056 / -0.0027 |
| 10% | 0.3 | oracle | 1 | 0.8626 / 0.9893 | 0.8638 / 0.9894 | +0.0012 / +0.0001 |
| 10% | 0.3 | oracle | 2 | 0.7170 / 0.9746 | 0.7199 / 0.9752 | +0.0030 / +0.0006 |
| 10% | 0.3 | oracle | 3 | 0.6899 / 0.9620 | 0.6902 / 0.9622 | +0.0003 / +0.0001 |

Largest |MC - exact| over the 16 cases: 0.0056. For n=1,2 all differences are at most 0.003; for n=3 they (up to 0.0056) are of the same size as the quadrature spread. **Exact n=2 and n=3 values are independently confirmed to about +-0.005.**

## 2. Primary experiment: n = 5, 10, 30, 100 (2,000 replicates per cell, seed 20261216)
Nested design: the n-event data set is the first n events of a 100-event pool per replicate; the same data feed both arms. MC standard error is at most 0.0112 (largest where coverage is about 0.5) and 0.0045-0.0053 near 0.95. Mean error = posterior median - 70.

| noise | f | arm | n | cov 68 | cov 95 | se 68 / 95 | mean error | RMSE | mean 95% width |
|---|---|---|---|---|---|---|---|---|---|
| 5% | 0 | omitted | 5 | 0.708 | 0.956 | 0.0102 / 0.0046 | +0.10 | 1.74 | 7.02 |
| 5% | 0 | omitted | 10 | 0.666 | 0.957 | 0.0105 / 0.0046 | +0.10 | 1.24 | 4.83 |
| 5% | 0 | omitted | 30 | 0.674 | 0.953 | 0.0105 / 0.0048 | +0.01 | 0.70 | 2.75 |
| 5% | 0 | omitted | 100 | 0.678 | 0.959 | 0.0104 / 0.0045 | +0.00 | 0.38 | 1.50 |
| 5% | 0.3 | omitted | 5 | 0.176 | 0.344 | 0.0085 / 0.0106 | +4.33 | 5.32 | 6.74 |
| 5% | 0.3 | omitted | 10 | 0.060 | 0.144 | 0.0053 / 0.0079 | +4.46 | 4.95 | 4.70 |
| 5% | 0.3 | omitted | 30 | 0.001 | 0.005 | 0.0005 / 0.0017 | +4.40 | 4.56 | 2.68 |
| 5% | 0.3 | omitted | 100 | 0.000 | 0.000 | 0.0000 / 0.0000 | +4.41 | 4.46 | 1.46 |
| 5% | 0.3 | oracle | 5 | 0.701 | 0.958 | 0.0102 / 0.0045 | +0.17 | 2.17 | 8.51 |
| 5% | 0.3 | oracle | 10 | 0.689 | 0.945 | 0.0104 / 0.0051 | +0.15 | 1.47 | 5.60 |
| 5% | 0.3 | oracle | 30 | 0.671 | 0.941 | 0.0105 / 0.0053 | +0.02 | 0.80 | 3.07 |
| 5% | 0.3 | oracle | 100 | 0.684 | 0.955 | 0.0104 / 0.0046 | +0.00 | 0.42 | 1.66 |
| 10% | 0 | omitted | 5 | 0.707 | 0.955 | 0.0102 / 0.0046 | +0.56 | 3.69 | 14.63 |
| 10% | 0 | omitted | 10 | 0.670 | 0.954 | 0.0105 / 0.0047 | +0.38 | 2.62 | 9.96 |
| 10% | 0 | omitted | 30 | 0.673 | 0.955 | 0.0105 / 0.0046 | +0.06 | 1.42 | 5.56 |
| 10% | 0 | omitted | 100 | 0.678 | 0.958 | 0.0104 / 0.0045 | +0.02 | 0.76 | 3.02 |
| 10% | 0.3 | omitted | 5 | 0.380 | 0.708 | 0.0109 / 0.0102 | +4.33 | 6.30 | 14.51 |
| 10% | 0.3 | omitted | 10 | 0.244 | 0.528 | 0.0096 / 0.0112 | +4.43 | 5.51 | 10.14 |
| 10% | 0.3 | omitted | 30 | 0.059 | 0.203 | 0.0052 / 0.0090 | +4.19 | 4.57 | 5.69 |
| 10% | 0.3 | omitted | 100 | 0.001 | 0.004 | 0.0005 / 0.0015 | +4.18 | 4.30 | 3.09 |
| 10% | 0.3 | oracle | 5 | 0.697 | 0.958 | 0.0103 / 0.0045 | +0.80 | 4.35 | 16.70 |
| 10% | 0.3 | oracle | 10 | 0.676 | 0.941 | 0.0105 / 0.0053 | +0.55 | 3.06 | 11.57 |
| 10% | 0.3 | oracle | 30 | 0.671 | 0.948 | 0.0105 / 0.0050 | +0.12 | 1.67 | 6.44 |
| 10% | 0.3 | oracle | 100 | 0.666 | 0.952 | 0.0105 / 0.0048 | +0.03 | 0.90 | 3.49 |

Findings (these cells only):
- Omitting a 30% hidden host makes coverage collapse as n grows: 95% coverage 0.34, 0.14, 0.005, 0.000 at 5% noise (n=5,10,30,100) and 0.71, 0.53, 0.20, 0.004 at 10% noise.
- The oracle arm stays at nominal within Monte Carlo error: 95% coverage 0.941-0.958 at all n; 68% coverage 0.666-0.701.
- With no hidden host (f=0) the omitted-host analysis is also nominal (0.953-0.959 at 95%).
- The omitted arm's mean error at n=100 (+4.41 at 5%, +4.18 at 10%) matches the numerical pseudo-true shift (+4.40, +4.15; see the derivation doc), as expected once the posterior concentrates.
- That error is a bias that does not shrink with n while the interval width does, hence the collapse.

## 3. Actual compute cost (single CPU core of the cloud container, wall clock)
| step | cost |
|---|---|
| Exact n=1 quadrature, 432 cell-arms, sigma/100 steps | 163 s |
| Exact n=1 quadrature, sigma/200 steps | 361 s |
| Exact n=2,3 quadrature (4 cells, two resolutions) | 93 s total |
| Validation MC, 4 cells x 200,000 replicates x 3 events | 82-92 s per cell (about 350 s) |
| Primary MC, 4 cells x 2,000 replicates x 100-event pool | 14-15 s per cell (about 58 s) |
| Regeneration of the 200-replicate surface experiment (earlier) | 108 s |
The primary experiment was far cheaper than my earlier estimate (an hour) because the nested pool computes each event's likelihood once and reuses it for every n and both arms. Seeds are in each JSON `_meta`.
At this cost the primary cells could be repeated at 20,000 replicates in about 2.5 minutes per cell (se 0.0033 at 68%, 0.0015 at 95%). Not done: awaiting your instruction on scope.

## 4. Figures (`usresp_darksiren/figures/`)
- `fig1_fixed_truth_vs_prior_average`: exact fixed-truth 95% coverage versus truth (fixed sigma, f=0.3, z_h=0.035, n=1); prior-average oracle 0.949, omitted 0.880.
- `fig2_coverage_vs_events`: coverage versus n (log scale); n=1-3 from 200,000 replicates, n=5-100 from 2,000, with 95% MC bars.

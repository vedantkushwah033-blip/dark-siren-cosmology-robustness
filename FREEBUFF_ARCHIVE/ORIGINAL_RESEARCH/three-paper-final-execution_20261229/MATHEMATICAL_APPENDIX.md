# Mathematical Appendix

## 1. Mean-allocation shift decomposition

Let H* be the dark-siren estimator. For parent allocation q over K bins, define the mean allocation shift:

  Δ_mean = H*(q_bar) - H*(q_uniform)

where q_bar is the mean realised allocation. The nonlinear remainder is:

  Δ_nonlin = E[H*(q)] - H*(q_bar).

Total bias = Δ_mean + Δ_nonlin.

At N_p=400, K=32: fixed_quota Δ_mean = -0.711, Δ_nonlin = -0.091, total = -0.803. Multinomial Δ_mean = 0, Δ_nonlin = +0.230, total = +0.230.

## 2. Cluster variance ratio

Variance ratio = Var(estimator estimate) / Var(true parameter). Ratio < 1 means understatement. Whole-block ratios 0.48–0.53 mean variance is understated by ~50%. Cluster jackknife ratios 0.89–1.09 are near 1.

## 3. Wilson interval for coverage

Coverage CI: p ± z * sqrt(p(1-p)/R), with p = coverage rate, R = replicates, z = 1.96. Approximate log-ratio MC interval for variance ratio: exp(log(r) ± 1.96 * SE_log), SE_log = sqrt(2/(R-1)).

## 4. Exploratory H0 pair weighting

H0 estimate from (z_galaxy, d_L_PE) pairs: H0 = cz/d_L (low-z). Flat-prior weighting: w ∝ H0/d_L^3 (exploratory low-z approximation). Not a validated measurement.
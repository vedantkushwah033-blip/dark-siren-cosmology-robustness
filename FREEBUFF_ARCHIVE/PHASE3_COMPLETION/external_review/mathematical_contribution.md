# Mathematical Contribution

## Proposition 6

Let `F0` be the observed host distribution and `F = (1-delta) F0 + delta F1`, with `delta` the maximum missing fraction and `F1` arbitrary. Then the sharp identified set for `Q_p(F)` is

```
[Q_{info(p)}(F0), Q_{info(p)+delta}(F0)]
```

with `info(p) = max(0, (p-delta)/(1-delta))`, clipped to `[0,1]`. The proof uses the CDF envelope `(1-delta)F0(q) <= F(q) <= (1-delta)F0(q) + delta` and endpoint mass constructions.

This is the Horowitz-Manski (1995) contamination bound, with the standard Manski (2003) presentation. The manuscript cites both and states that no new general theorem is claimed.

## Corollary 1.1

For the sample-normalised raw histogram, the finite-catalogue variance of the diagonal estimator is

```
Var(Hhat - H0) = (1 - pi)/(pi N) * E_q[phi^2] + O(N^-2)
```

where `phi(q) = H(q) - H0`. This clarifies the fixed-catalogue persistent variance and the role of the effective sample size.

## Application results

- Linear-in-`q` likelihood envelope: `L(H) = integral_0^1 L(H; q) dF(q)` is bounded between the observed-part average and the missing-mass envelope; the bound is sharp within the discrete contamination model.
- Fixed-`dL` quantile translation: `H0 = c z / dL`, giving an immediate mapping from host-redshift quantiles to H0 intervals.
- Cluster design: the diagonal variance misses the intracluster covariance; the correction factor is `1+(m-1)rho` for equal-size clusters, which is standard survey-sampling theory.

## Honest novelty statement

Application-level and diagnostic. The mathematical tools are established; the value is the explicit dark-siren diagnosis, reproducible checks and practical sensitivity table.

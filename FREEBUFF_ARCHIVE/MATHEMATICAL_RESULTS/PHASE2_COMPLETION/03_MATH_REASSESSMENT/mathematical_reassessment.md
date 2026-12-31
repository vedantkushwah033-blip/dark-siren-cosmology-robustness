# Phase 2 Mathematical Reassessment

Date: 2026-12-31.

## 1. Proposition 6 and prior literature

Proposition 6 states that for an observed distribution `q_obs` on `[a,b]` and the contamination class

```
q = (1 - delta) q_obs + delta r,   0 <= delta <= delta_max < 1,   r arbitrary on [a,b],
```

the sharp identified set for the `alpha`-quantile `Q_q(alpha)` is

```
[ Q_obs(max(0, (alpha - delta_max)/(1 - delta_max))),
  Q_obs(min(1, alpha/(1 - delta_max))) ].
```

This is the standard Horowitz--Manski contamination bound. The original result is:

- Horowitz, J. L. and Manski, C. F. (1995), "Identification and Robustness with Contaminated and Corrupted Data," *Econometrica* 63(2), 281--302, DOI 10.2307/2951627.
- Textbook treatment: Manski, C. F. (2003), *Partial Identification of Probability Distributions*, Springer, DOI 10.1007/b97478.

Horowitz and Manski (1995) derive sharp bounds on the distribution and on parameters that respect stochastic dominance; quantiles are a special case. The CDF-envelope proof in the Phase 1 document is correct and is the standard proof. The Phase 1 simulation (R=2000) confirming coverage 1.000 checks the implementation, not a new theorem.

## 2. What is already established

- The sharp quantile bound, its CDF-envelope proof, and sharpness under arbitrary missing mass.
- Extensions to misclassification, covariate information, and missing-data models (Molinari; Manski; Horowitz--Manski 1998, 2000).
- The logical point that contamination bounds are informative only if the observed-part share is bounded away from zero and the support is bounded.

## 3. What is new in this application

- Application to the dark-siren host-redshift estimation problem in the low-redshift estimator `H0 = c z / d_L`, with a diagnostic table at median `d_L`.
- Translation of the distributional bound to the event-level likelihood (`Corollary 6.2` in Phase 1), which is linear in `q`.
- Demonstration, with real SDSS+GWH data, that the bound width grows from ~7 to ~165 km/s/Mpc as `delta_max` goes from 0.05 to 0.50, and that choosing a luminosity-weighted host prior shifts the point-implied value by ~27 km/s/Mpc before any contamination allowance.
- None of this is a new general theorem; the contribution is application-level and diagnostic.

## 4. Assumptions and limits

- The observed part `q_obs` must be representative of the non-missing component. SDSS targeting is magnitude- and redshift-dependent, so this fails in practice (see `02_REAL_DATA_COMPLETENESS`).
- `delta_max` must be specified externally; it is not identified from the data.
- The support `[a,b]` must be bounded; the bound is finite only under that support restriction.
- For random `d_L`, `H0 = c z/d_L` is not a monotone function of `z` alone; only fixed-`d_L` (or fixed-`d`) bounds are proved. The empirical `H0` interval at the median `d_L` is an illustration, not a confidence interval or a sharp bound for the ratio estimator.
- The likelihood bound `Corollary 6.2` is an envelope on a single likelihood value; it is not by itself an identification region for the maximiser `H0` unless monotonicity/ordering is established.

## 5. Practical value

The bounds are a transparent, assumption-light sensitivity diagnostic: for small `delta_max` they show how fast the inferred `H0` range widens, and they make the cost of unknown completeness explicit. For `delta_max >= 0.3` they are too wide for cosmological inference. They cannot replace a selection function and host-population model.

## 6. Verdict on the mathematical contribution

Honest description: **standard partial-identification bounds, correctly proved and applied to dark-siren host-redshift completeness**. Not a new theorem, not a new general method. The novelty gate is satisfied only at the application/diagnostic level.

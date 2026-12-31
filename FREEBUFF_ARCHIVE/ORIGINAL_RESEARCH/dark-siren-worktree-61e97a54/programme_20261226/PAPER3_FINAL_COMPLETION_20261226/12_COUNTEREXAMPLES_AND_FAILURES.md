# 12 — Counterexamples and failures

Date: 2026-12-26. Status: independent analytic counterexamples and simulation
failures. Each counterexample is exact unless marked as Monte Carlo. None
depends on the missing original manuscript.

## 1. Correct specification is not necessary for Hájek

Three strata with equal parent probability `1/3`, outcomes
`m = (1, 2, 3)`, parent mean `mu_P = 2`. True inclusion probabilities
`pi = (0.2, 0.4, 0.8)`. Wrong working model `pi_w = (0.2, 0.2, 0.8)`.

```
r = pi / pi_w = (1, 2, 1)
E_P[r] = 4/3
E_P[r m] = 8/3
mu_HJ = (8/3)/(4/3) = 2 = mu_P
mu_HT = E_P[r m] = 8/3 != 2
```

The working model is wrong in stratum 2, yet Hájek recovers the parent mean
and HT does not. This refutes the claim that correct inclusion-model
specification is necessary for parent-target recovery under Hájek. The exact
condition is `E_P[r(m - mu_P)] = 0`, not `r = 1` pointwise.

## 2. Correct total weight is not sufficient

Same design, working model `pi_w = (0.4, 0.2, 0.8)`. Then
`r = pi / pi_w = (0.5, 1.5, 1)`, so `E_P[r] = 1` (total weight is correctly
calibrated), but

```
E_P[r m] = (0.5*1 + 1.5*2 + 1*3)/3 = 6.5/3 = 2.1667
mu_HJ = 2.1667 != 2
```

Calibration to the total weight alone does not satisfy the Hájek orthogonality
condition. Any paper claim that normalisation or total-weight calibration
makes the estimator robust is false.

## 3. Constant weight-scale error

Let `pi_w(x) = c pi(x)` with `c > 0`. Then `r = 1/c`, so

```
mu_HJ = E_P[(1/c) m] / E_P[1/c] = mu_P,
mu_HT = E_P[(1/c) m] = mu_P / c.
```

A pure scale error is harmless for Hájek and harmful for HT with known parent
size. This is why the two estimators cannot be treated as interchangeable.

## 4. Mean balance does not imply the dark-siren target

Start from the true host density `f_true(z)` and perturb
`f_eps(z) ∝ f_true(z) (1 + eps h(z))` where `h` is a degree-2 polynomial
orthogonal to `1` and `z` under `f_true`. Then the mean redshift is unchanged
to machine precision while the variance changes. Numerical quadrature gives:

| eps | mean z difference | variance difference | H0 pseudo-target | distortion vs 69.998 |
|---:|---:|---:|---:|---:|
| 0.0 | 0 | 0 | 69.998 | 0 |
| 0.2 | 5.6e-17 | 1.82e-05 | 70.020 | +0.020 |
| 0.4 | 5.6e-17 | 3.64e-05 | 70.042 | +0.042 |
| 0.8 | 5.6e-17 | 7.29e-05 | 70.086 | +0.086 |

The effect is small in this smooth family, but it is exact and nonzero. Even
a perfect weighted-mean recovery of redshift does not prove recovery of the
nonlinear pseudo-target.

## 5. Weak-overlap conditioning sign reversal

In the four-stratum design (06/07), the saturated plug-in conditional bias
changes sign as `pi_min` falls:

| pi_min | p_success | HJ conditional bias | conditional variance | unconditional Jeffreys bias |
|---:|---:|---:|---:|---:|
| 0.01 | 0.980 | +0.183 | 1.617 | +0.015 |
| 0.005 | 0.890 | -0.139 | 2.046 | -0.128 |
| 0.002 | 0.766 | -1.302 | 1.648 | -0.704 |
| 0.001 | 0.782 | -1.892 | 0.705 | -1.182 |

Conditioning on successful estimation removes the replications with the most
extreme weights. At `0.001` the conditional absolute bias (1.89) exceeds the
unconditional bias of the pre-specified Jeffreys fallback (1.18), while the
conditional variance (0.705) is much smaller than the unconditional variance
(2.677). A conditional table can thus look more precise and be more biased.
This is a failure mode of reporting, not a theorem about the estimator.

## 6. Heavy-tail threshold

For `X ~ Uniform(0,1)` and `pi(x) = x^alpha`, the Oracle HT variance involves
`E[1/pi] = integral_0^1 x^{-alpha} dx`, finite iff `alpha < 1`. At `alpha = 1`
the variance is infinite; near `alpha = 1` it diverges like `(1-alpha)^{-1}`.
No finite-sample correction, bootstrap, or stabilisation repairs an infinite
variance limit when `alpha >= 1` and the outcome is bounded away from zero in
the tail. If `m(x) ~ x^{-beta}`, the condition is `alpha + 2 beta < 1`.

## 7. Outcome-dependent selection with omitted interaction

In S5 the true selection is
`P(R = 1 | z,y) = expit(alpha - 1.5 x + 1.5 y + 2 x y)` and the host weight
is `h(z) exp(log(4) y)`. The working joint logistic model uses `[1, x, y]` and
omits the interaction. The true `H0 = 70`, but the pseudo-target computed from
the working host-density limit is `71.334` (distortion `+1.334`), with L1
density distortion 0.096. In the finite simulation the mean at E=300 is
71.273 (cluster MCSE 0.192), close to the wrong target, not to 70. Marginal
inclusion weights do not recover a joint event likelihood that depends on
`Y`.

## 8. More events do not fix misspecification

In S1 the working linear model is fitted to quadratic truth `gamma = 1`.
The expected log-likelihood is maximised at `H0 = 73.228`. Simulation means:

| E | mean H0 | cluster MCSE |
|---:|---:|---:|
| 10 | 75.853 | 0.904 |
| 30 | 73.963 | 0.519 |
| 100 | 73.388 | 0.430 |
| 300 | 73.312 | 0.404 |

The mean moves toward 73.228 as E grows and does not move toward 70. This is
the empirical signature of an `O(1)` target distortion plus `O(E^{-1/2})`
noise. A manuscript that reports only that the estimate "converges as events
increase" without naming the pseudo-target would mislead.

## 9. Effective sample size misleads at weak overlap

At `pi_min = 0.001` the oracle-weight Kish ESS has mean 356, SD 245, p05 4.7,
median 516, p95 550. It is bimodal: two thirds of replications have no
selected low-stratum unit and therefore a high ESS; the remaining third
contain weight-1000 units and have ESS near 5. A mean ESS of 356 looks
comfortable while the estimator is unreliable in most replications. ESS
summaries must include the lower quantiles and the empty-stratum rate.

## 10. Fallbacks stabilise but bias

All five pre-specified fallbacks (Jeffreys, Laplace, floor 0.005, floor
0.001, pooling) produce a defined estimate in all 4000 replications at every
`pi_min`. At `pi_min = 0.001` their biases are `-1.182`, `-1.517`, `-1.731`,
`-1.015`, and `-1.957` respectively. The floor with the smallest variance
(`0.549` at 0.005) has one of the largest biases. A smaller RMSE does not
mean the parent target was recovered; it can mean the estimator moved to a
different target.

## 11. Summary table of failures

| # | Claim tested | Failure type | Verdict |
|---:|---|---|---|
| 1 | Correct `pi` necessary for Hájek | analytic counterexample | false |
| 2 | Total weight correct is sufficient | analytic counterexample | false |
| 3 | HT and Hájek interchangeable | analytic scale error | false |
| 4 | Mean balance implies dark-siren target | mean-preserving perturbation | false |
| 5 | Conditioning on success is harmless | Monte Carlo, sign reversal | false |
| 6 | Weak overlap only affects variance | power-law threshold | false (infinite variance, undefined weights) |
| 7 | Marginal weights suffice under Y-dependent selection | S5 target distortion +1.334 | false |
| 8 | More events remove misspecification bias | S1 mean stuck at 73.3 | false |
| 9 | Mean ESS measures overlap reliability | bimodal ESS at 0.001 | false |
| 10 | Fallbacks restore the target | bias -1.0 to -2.0 at 0.001 | false |

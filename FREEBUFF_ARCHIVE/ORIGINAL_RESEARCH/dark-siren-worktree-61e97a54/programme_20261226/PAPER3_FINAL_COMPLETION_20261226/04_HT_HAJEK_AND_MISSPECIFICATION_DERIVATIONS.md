# 04 — Horvitz–Thompson, Hájek and misspecification derivations

Date: 2026-12-26. Status: independent derivations; standard results are marked
as such. No original manuscript derivation was available to compare line by
line.

## 1. Assumptions for the scalar limits

Let `(X_i, R_i)` be i.i.d. (or an SRS from a fixed frame that is the target)
with `R_i | X_i ~ Bernoulli(pi(X_i))`. Let `m(X)` be measurable and satisfy
the integrability conditions below. Let `w_n(X)` be measurable weights
estimated from a validation sample, and suppose there is a deterministic
`w_inf(x)` such that

```
sup_{x in S} |w_n(x) - w_inf(x)| ->p 0
```

on every bounded set `S` where the selected law has mass, and that the
selected sample is large enough for a law of large numbers. Let
`r(x) = pi(x) w_inf(x) = pi(x)/pi_w(x)`.

### Lemma 1 (Horvitz–Thompson limit)

If `E_P[ |pi w_inf m| ] < infinity`, then the parent-sample HT estimator

```
mu_hat_HT = n^{-1} sum_i R_i w_n(X_i) m(X_i)
```

satisfies

```
mu_hat_HT ->p E_P[ r(X) m(X) ] .
```

This is the ordinary law of large numbers applied to the i.i.d. variables
`R_i w_n(X_i) m(X_i)`, with the weight limit handled by a triangular-array
argument. No finite-population correction changes this probability limit.

If the catalogue is observed only through retained units and the parent sample
size is not available, the HT estimator cannot be formed with the `n^{-1}`
normalisation. Its self-normalised version is the Hájek estimator below.

### Lemma 2 (Hájek limit)

If `E_P[ |r| ] < infinity`, `E_P[ |r m| ] < infinity`, and
`E_P[ r ] > 0`, then

```
mu_hat_HJ = [ sum_i R_i w_n(X_i) m(X_i) ] / [ sum_i R_i w_n(X_i) ]
          ->p E_P[ r(X) m(X) ] / E_P[ r(X) ] .
```

This is the continuous mapping theorem applied to the ratio of two sample
means. The denominator condition excludes the case in which the working
weights put positive selected mass only where the true expected weight is
zero.

The same formulas hold under the selected law `Q`: write
`E_Q[w m]/E_Q[w]`; the factor `pi_bar` cancels in the ratio and appears in the
HT total. This reconciles the manuscript's `mu*_HJ` and `mu*_HT` with the
parent-law formulas.

## 2. Correct specification, sufficiency, and necessity

Set `mu_P = E_P[m]`.

**Correct specification is sufficient.** If `pi_w(x) = pi(x)` on the support
of `P`, then `r = 1`, so `mu_HJ = mu_P` and (with the correct parent
normalisation) `mu_HT = mu_P`. If `pi_w = c pi` for a positive constant `c`,
the Hajek target is still `mu_P`, while the HT target is `mu_P/c`; the
constant cancels in the ratio and not in the total.

**Correct specification is not necessary for Hájek.** The exact condition is

```
E_P[ r(X) { m(X) - mu_P } ] = 0 .              (H)
```

Condition (H) is a single moment condition. It can hold with
`pi_w != pi` when the relative error `r = pi/pi_w` is orthogonal to the
centred outcome. If `m` takes finitely many values, (H) only requires balance
within each outcome level, not equality of the inclusion curves. If `m` is
constant, every positive working weight recovers `mu_P`; the problem is
trivial and carries no information about selection.

**Total-weight calibration is not sufficient.** Even if
`E_P[r] = 1` (equivalently `E_Q[w_inf] = 1`), the ratio target can differ from
`mu_P` whenever `r` is correlated with `m - mu_P`.

### Exact three-stratum counterexample

Let `P` put probability `1/3` on each of three strata with
`m = (1, 2, 3)`, so `mu_P = 2`. Let the true inclusion probabilities be
`pi = (0.2, 0.4, 0.8)`. Let a misspecified working model produce
`pi_w = (0.2, 0.2, 0.8)`. Then

```
r = pi / pi_w = (1, 2, 1),
E_P[r] = 4/3,
E_P[r m] = (1*1 + 2*2 + 1*3)/3 = 8/3,
mu_HJ = (8/3)/(4/3) = 2 = mu_P .
```

The working model is wrong in stratum 2, yet Hájek recovers the parent mean.
The HT estimator with known parent size targets `E_P[r m] = 8/3`, not `2`.
This example refutes the manuscript's suggestion that correct inclusion-model
specification is necessary for parent-target recovery under Hájek. It also
shows why HT and Hájek must be separated.

Now change the working model to `pi_w = (0.4, 0.2, 0.8)`. Then
`r = pi/pi_w = (0.5, 1.5, 1)`, so `E_P[r] = 1` (total weight is correctly
calibrated) but

```
E_P[r m] = (0.5*1 + 1.5*2 + 1*3)/3 = 6.5/3 = 2.1667,
mu_HJ = 2.1667 / 1 = 2.1667 != 2 .
```

Thus `E_P[r] = 1` is not enough; (H) is the relevant Hájek condition. For HT with
known parent size, the target is `2.1667`; total weight calibration does not
repair it either.

## 3. Validation-fitted inclusion probabilities

Let the validation sample be an SRS of size `n_v` from `P`. For a logistic
working model `pi_theta(x) = expit(g(x)^T theta)`, the validation MLE solves

```
n_v^{-1} sum_{j in validation} (R_j - pi_theta(X_j)) g(X_j) = 0 .
```

Under standard M-estimation regularity (compact parameter set, finite moments,
positive-definite information at the limit), `theta_hat ->p theta*`, where

```
E_P[ (pi(X) - pi_{theta*}(X)) g(X) ] = 0 .       (V)
```

The same population score equation holds when `X` is replaced by `(X,Y)` and
the validation sample observes `Y`. Equation (V) defines the pseudo-true
inclusion curve. If the working model contains the true curve, then
`pi_{theta*} = pi` (subject to identifiability). If it does not, the validation
sample estimates the pseudo-true curve with increasing precision as `n_v`
grows. This is the mechanism behind the target distortions in 05.

If validation is SRSWOR from a finite frame of size `M`, the sample score has
a design covariance with the usual `(1 - n_v/M)` factor, but the probability
limit of `theta_hat` is the frame's M-estimator. The FPC changes the variance,
not the limit. This corrects any wording that treats the FPC as changing the
target.

Validation and catalogue must be independent for the simple two-sample
variance decomposition. If the same labels are used both to fit `pi_hat` and
to form the weighted catalogue, the target limit is unchanged under regularity
but the variance and finite-sample bias can differ (the estimated-propensity
literature; see 09).

## 4. Estimated weights: target, bias, and variance

Write the working weight as `w(X; theta_hat)`. For the Hájek estimator, a
first-order expansion around `(mu_P, theta*)` gives

```
mu_hat_HJ - mu_P
  ≈ [ n^{-1} sum_i R_i w(X_i; theta*) (m(X_i) - mu_P) ] / E_P[ r ]  +  B^T (theta_hat - theta*),
```

where `B = E_P[ R (m - mu_P) d w(X; theta*)/d theta ] / E_P[r]` (with the
appropriate finite-population covariance term when the parent sample is not
i.i.d.). The first term is the catalogue-sampling error; the second is the
validation-estimation error. In the pseudo-true world `theta*` is fixed by
(V), and the first term has mean zero by (H). The second term has mean zero for
`theta_hat` centred at `theta*` to first order, but it adds variance. With an
independent validation sample, the two error terms are uncorrelated to first
order, so the variance is approximately

```
Var(mu_hat_HJ) ≈ Var_catalogue + B^T Var(theta_hat) B + o_p(n^{-1}) .
```

The second term is positive semidefinite. Thus, with an independent validation
sample, estimating weights does not create an efficiency gain over oracle
weights; it adds a nonnegative term. This is the opposite of the well-known
same-sample result for some estimated-propensity estimators (Rosenbaum and
Rubin 1983; Hirano, Imbens and Ridder 2003), where the estimated score can
change the influence function and reduce variance. The sign depends on the
sampling design and on whether the weight model is fitted on the same units.
This distinction was not established by the manuscript.

Under misspecification, `theta_hat -> theta* != theta_true`; the bias term
`mu(w_inf) - mu_P` is `O_p(1)` and does not vanish with `n_v` or with
catalogue size. The variance formula above describes fluctuations around the
wrong limit, not around `mu_P`.

## 5. Types of inclusion-probability estimate

| Type | Limit `pi_w` | Effect on target | Variance / bias note |
|---|---|---|---|
| Known `pi` | `pi` | `mu_HJ = mu_HT = mu_P` | oracle; requires true selection weights |
| Correct parametric `pi_theta` | `pi` if identified | recovers `mu_P` | adds validation variance; may be small if `n_v` is large |
| Misspecified parametric | pseudo-true `pi_{theta*}` | biased unless (H) holds | bias `O_p(1)`; more validation data do not help |
| Nonparametric | `pi` under positivity and smoothing | recovers `mu_P` asymptotically | slower rates; positivity and smoothing sensitivity; inference harder |
| Regularised / penalised | typically `pi_w != pi` | target changes; can shrink extreme weights | bias-variance trade; no automatic target protection |
| Calibrated to known totals | constrained weights | target is a calibrated population; can enforce selected balance | requires correct auxiliary totals and feasible positive weights |
| Cross-fitted | same limit as the chosen estimator | does not repair misspecification | removes own-observation overfitting; variance requires cross-fold care |

**Cross-fitting.** Cross-fitting separates the units used to estimate `pi` from
the units used in the weighted empirical measure. It removes the
own-observation dependence that arises when the same units are used for both
steps. It does not make a misspecified `pi_w` equal to `pi`. If the validation
model is misspecified, every fold estimates the same pseudo-true curve.

**Regularisation.** A small ridge penalty or boundary smoothing can make
weights finite when an unpenalised logistic fit separates or an empirical
stratum is empty. The limit then includes the penalty, so the target is
generally not `mu_P`. This trade-off must be reported; it cannot be presented
as an innocuous numerical fix.

**Calibration.** Weighting to known auxiliary totals (Deville and Särndal
1992) imposes calibration equations. If a known total involves `m` or its
predictors, calibration can enforce the orthogonality condition (H) directly,
or can remove part of the selection error. It requires correct known totals,
feasible positive weights, and a target that is the calibrated population.
Calibration to totals unrelated to `m` does not guarantee (H).

## 6. What is proved, what is assumed

- Lemmas 1–2 are standard laws of large numbers applied to weighted sums and
  ratios; the only care needed is the weight limit and integrability.
- The validation pseudo-true equation (V) is standard misspecified
  M-estimation (White 1982; Newey and McFadden 1994).
- The variance decomposition is the standard two-step M-estimation expansion
  (Newey and McFadden 1994, Section 6). It is not a new theorem.
- Uniform convergence of `w_n` on the selected support and uniform integrability
  under weak overlap are not automatic. They require separate assumptions:
  bounded features, positive overlap for the working model, and control of
  `1/pi_w`. In the weak-overlap regime, the expansion can fail; see 06.
- All statements here are for a scalar weighted mean. They do not prove the
  dark-siren result; 05 treats the nonlinear likelihood separately.

## 7. Conclusion

1. The manuscript's suggestion that correct inclusion-model specification is
   necessary for parent-target recovery is too strong for Hájek. Correct
   specification is sufficient; the exact condition is (H), and it can hold
   for misspecified weights.
2. HT with a known parent normalisation is not protected by the ratio
   cancellation. A constant scale error biases it; total-weight calibration
   alone does not guarantee it.
3. With an independent validation sample, estimating weights adds a
   nonnegative variance term to the Hájek estimator. With the same sample, the
   sign can reverse; this needs the actual design, not a generic claim.
4. Under misspecification, the limit is `mu(w_inf)`. More validation data or
   more catalogue data only estimate that wrong target more precisely. Weak
   overlap can make the limit undefined, or make its variance infinite.

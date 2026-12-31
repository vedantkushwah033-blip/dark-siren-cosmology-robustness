# 03 — Estimand and target framework

Date: 2026-12-26. Status: independent audit derivation. The original Paper 3
manuscript was not available (see 01 and 02). This file defines the targets
needed to judge the claimed weighted-mean and dark-siren results.

## 1. Notation

- `P` is the parent distribution of a unit `X` (possibly with an outcome or
  host property `Y`). In a finite version, `P_N = N^{-1} sum_{i=1}^N delta_{X_i}`.
- `R in {0,1}` is the catalogue inclusion indicator. We observe `R` in a
  validation sample. The catalogue contains only units with `R = 1`.
- `pi(x) = P(R = 1 | X = x)` is the true inclusion probability, or
  `pi(x,y) = P(R = 1 | X = x, Y = y)` when selection depends on `Y`.
- `m(X)` (or `m(X,Y)`) is the bounded scientific quantity of interest. In the
  scalar problem, the parent target is
  `mu_P = E_P[m(X)]`.
- A working inclusion model gives `pi_hat_n(x)` and weights
  `w_n(x) = 1 / pi_hat_n(x)`. Its probability limit, if it exists, is
  `pi_w(x)`, with `w_inf(x) = 1 / pi_w(x)`. A validation sample of size `n_v`
  is independent of the catalogue selection when the design permits that.
- The selected population law is
  `Q(dx) = pi(x) P(dx) / pi_bar`, where `pi_bar = E_P[pi(X)] in (0,1)`.

The original manuscript writes limits as `mu*_HJ = E[w m]/E[w]` and
`mu*_HT = E[w m]`. Those expressions are correct only after one states whether
`E` is over the parent `P`, over the selected law `Q`, or over the validation
design, and how the estimator is normalised. Below I give exact versions.

## 2. Randomness and targets

| Object | Randomness | Target | Meaning |
|---|---|---|---|
| Parent census `P_N` | finite frame fixed | `mu_N = N^{-1} sum m_i` | finite-population census mean; design-based target |
| Superpopulation `P` | i.i.d. units | `mu_P = E_P[m(X)]` | repeated-population target |
| Validation frame | SRSWOR from frame | coefficients `theta_F` or `theta*` | frame or superpopulation the validation design identifies |
| Selected population `Q` | Bernoulli selection `R` | `q(dx) ∝ pi(x) P(dx)` | distribution of retained catalogue units; not the parent |
| Weighted catalogue | catalogue plus validation | `F_{w}` | pseudo-population induced by working weights |
| Dark-siren H0 | event distances plus catalogue | `theta*(f_w)` | maximiser of the expected selected event log-likelihood |

A finite-frame correction (FPC) changes the variance of a validation or
catalogue sample. It does not change the target when the same frame is used.
The target changes when the validation design identifies a different
distribution from the parent (for example, a selected frame, or a convenience
sample).

## 3. Horvitz–Thompson and Hájek limits

Let a parent sample of `n` units be drawn, with `R_i` observed, and let
`w_n(X_i)` converge to `w_inf(X_i)` uniformly enough on the selected support.
Define

```
mu_HT = E_P[ pi(X) w_inf(X) m(X) ] ,
mu_HJ = E_P[ pi(X) w_inf(X) m(X) ] / E_P[ pi(X) w_inf(X) ] .
```

If the estimator is formed from the selected catalogue only, the same
expressions are written under `Q`:

```
mu_HT = pi_bar E_Q[ w_inf(X) m(X) ] ,
mu_HJ = E_Q[ w_inf(X) m(X) ] / E_Q[ w_inf(X) ] .
```

The factor `pi_bar` is the probability that a parent unit is in the catalogue.
It is a normalisation, not part of the scientific target.

The manuscript's expressions are recovered by setting `E = E_Q`:

```
mu*_HT = E_Q[ w(X) m(X) ] ,
mu*_HJ = E_Q[ w(X) m(X) ] / E_Q[ w(X) ] .
```

Under `E = E_P`, the same expressions must include the factor `pi(X)`.
Writing `E_P[w m]/E_P[w]` without `pi` is an error when the sample is selected
with unequal inclusion probabilities.

With the true weights `w_inf(x) = 1/pi(x)`:

```
mu_HT = E_P[m(X)] = mu_P,      mu_HJ = mu_P .
```

The HT identity also requires the estimator to use the correct parent sample
size (or known `N`) so that the normalisation matches. If the HT estimator is
computed on the selected sample with sample mean denominator `n_sel`, it is
a self-normalised estimator and is the Hájek estimator, not the HT estimator.

## 4. Exact recovery conditions under a general weight limit

Set `r(x) = pi(x) / pi_w(x) = pi(x) w_inf(x)`. This is the relative selection
error of the working model. Then

```
mu_HJ = E_P[r(X) m(X)] / E_P[r(X)] ,
mu_HT = E_P[r(X) m(X)] .
```

Consequently:

| Estimator | Exact condition for target `mu_P = E_P[m]` |
|---|---|
| Hájek | `E_P[r(X) {m(X) - mu_P}] = 0` and `0 < E_P[r(X)] < infinity` |
| HT with known parent size | `E_P[r(X) m(X)] = E_P[m(X)]` |
| HT with total weight constrained to `1` | additionally `E_P[r(X)] = 1` |

Correct specification `pi_w = pi` is sufficient for all three, because then
`r = 1`. It is not necessary for the Hájek estimator. The Hajek condition is a
single covariance/orthogonality condition between the selection error `r` and
the centred outcome `m - mu_P`. It can hold while `pi_w != pi` (see 04 for an
exact three-stratum counterexample). It can also fail while `E_P[r] = 1`; total
weight calibration alone is therefore insufficient.

A useful special case is `pi_w(x) = c pi(x)` for a positive constant `c`. Then
`r = 1/c`, so `mu_HJ = mu_P` for every `m` with finite mean, while
`mu_HT = mu_P / c`. Thus a constant scale error is harmless for Hájek and
harmful for HT-with-known-`N`. This is one reason the two targets must not be
treated as interchangeable.

## 5. Validation-estimated inclusion probabilities

Let the validation sample be an SRS from `P` (or from a finite frame whose
empirical law is the target). Fit a working logistic model
`pi_theta(x) = expit(g(x)^T theta)` by maximum likelihood. Under the usual
regularity conditions for a misspecified M-estimator, `theta_hat -> theta*` in
probability, where `theta*` solves

```
E_P[ (R - pi_theta(X)) g(X) ] = 0 .
```

Then `pi_w(x) = pi_{theta*}(x)`. If the working model is correctly specified
and `theta*` is identified, `pi_w = pi`. If the model is misspecified, `pi_w`
is the logistic pseudo-true curve, not `pi`. More validation data do not fix
this: they estimate the wrong limit more precisely.

If the model is nonparametric or a large basis expansion, `pi_hat_n -> pi` in
a suitable norm under positivity and regularity, and the target converges to
`mu_P`; the rate and the validity of the inference depend on the smoother,
dimension, and overlap. Regularised or cross-fitted estimators have their own
limits; cross-fitting removes own-observation overfitting but does not change
`pi_w` to `pi` when the model class is wrong.

If selection depends on `Y`, the validation sample must observe `Y` to identify
`pi(x,y)`. If only `pi(x) = E[pi(x,Y) | X=x]` is estimated and the target is
`m(X)`, the marginal target can still be recovered by marginal weighting. If
the scientific likelihood depends on `Y`, or on the joint law of `(X,Y)`,
marginal weights are generally insufficient; this is demonstrated in 05 and in
the S5 counterexample.

## 6. Dark-siren target is not a weighted mean

For the repository's synthetic dark-siren model (see
`src/dark_siren_robustness/generative_selection.py` and
`src/dark_siren_robustness/shared_inclusion_likelihood.py`):

- parent galaxies have redshift intensity `lambda(z)` on `0.01 <= z <= 0.40`;
- a known merger/host base weight `h(z) = 1 + 1.5(z-0.01)/0.39` defines the
  event-host population;
- catalogue selection is `pi(z)` (or `pi(z,y)` in the outcome-dependent stress
  test);
- weighted catalogue host measure is normalised from
  `h(z_i) / pi_hat_n(z_i)`.

The true host-redshift density for events is

```
f_true(z) ∝ lambda(z) h(z)          (covariate-only selection), or
f_true(z) ∝ lambda(z) E[h(z,Y) | z] (outcome-dependent host weight).
```

The limiting weighted catalogue host density is

```
f_w(z) ∝ lambda(z) h(z) pi(z) / pi_w(z)   (no outcome averaging), or
f_w(z) ∝ lambda(z) E[ h(z,Y) pi(z,Y) / pi_w(z,Y) | z ].
```

For a detected gravitational-wave event with measured distance `d`, the
selected likelihood for `H0 = theta` and host density `f` is

```
L(theta; d | f) = [ integral f(z) phi_sigma(d - c z/theta) dz ]
                 / [ integral f(z) Phi((c z/theta - T)/sigma) dz ] ,
d >= T,
```

where `c = 299792.458 km/s`, `sigma = 140 Mpc`, and `T = 250 Mpc` in the toy
model. The second factor is the detection normalisation. It must be kept:
dropping it changes the target even when `f = f_true`.

The true observed-distance law is `P_0`, the one generated at `H0_true = 70`
from `f_true` and the same threshold. The dark-siren pseudo-true parameter for
a host-density limit `f` is

```
theta*(f) = argmax_theta M(theta; f),
M(theta; f) = E_{D ~ P_0}[ log L(theta; D | f) ] .
```

This is a nonlinear functional of the whole weighted catalogue distribution.
It is not equal to the parent mean of any scalar outcome, and it is not a ratio
of two expectations of the form `E_Q[w m]/E_Q[w]`. A weighted-mean argument
cannot by itself establish recovery for `theta*(f)`.

## 7. Finite-population and event-level targets

- With a finite parent frame `P_N`, the target is the census likelihood implied
  by `P_N` and the fixed event data. The validation and catalogue randomness
  affect variance; they do not turn `P_N` into `P`.
- With a superpopulation `P`, the target is `theta*(f_w)` with
  `f_w` determined by `P`, the selection law, and the working model limit.
- With `E` events and a finite catalogue, the event-level conditional target is
  `theta*(f_hat)` for the realised `f_hat`. As `E` grows with `f_hat` fixed, the
  estimator concentrates at `theta*(f_hat)`, not necessarily at `theta*(f_w)`.
  A second limit in the catalogue/validation sample is needed to reach
  `theta*(f_w)`.

These distinctions are used in 05 and checked in the simulation reported in 11.

## 8. Targets that are not the parent target

The following are different estimands and must not be presented as if they
estimate the same object:

1. The distribution of retained catalogue units, proportional to `pi P`.
2. A trimmed population, with weights `min(1/pi, c)` or units with
   `pi < b` removed (Crump et al. 2009; Ma and Wang 2020).
3. Overlap/equipoise targets (overlap weights, matching weights).
4. A calibrated population, whose weights satisfy chosen auxiliary totals; if
   those totals are wrong, the target is wrong.
5. The pseudo-true target of a misspecified working model, `mu(w_inf)` or
   `theta*(f_w)`.

A comparison between methods that target different objects is not a fair
comparison of bias. 08 states the target of each method explicitly.

## 9. Audit conclusion for the estimand layer

The manuscript's weighted-mean formulas are valid only after the selection
measure is specified and normalisation is fixed. The Hajek estimator is not
protected by correct normalisation or by total-weight calibration alone; it is
protected by the orthogonality condition in Section 4. The dark-siren target is
a nonlinear pseudo-true parameter, not a weighted mean. The next file derives
the scalar results; 05 derives and scopes the nonlinear result.

# 05 — Nonlinear dark-siren limiting theory

Date: 2026-12-26. Status: conditional theorem derived from standard extremum
estimator theory; no new asymptotic theorem is claimed. The original
manuscript's nonlinear derivation was not available. The notation follows the
repository toy model and `src/dark_siren_robustness/shared_inclusion_likelihood.py`.

## 1. The model

Let `z` be host redshift on the compact interval `[z_min, z_max]`, with parent
galaxy intensity `lambda(z) > 0`. Let `h(z,y)` be a known host/merger base
weight, where `y` is an optional host property. Let

```
pi(z) = P(R = 1 | Z = z)       or       pi(z,y) = P(R = 1 | Z = z, Y = y)
```

be the catalogue inclusion probability. A validation sample estimates a
working model `pi_hat_n`. The catalogue consists of selected galaxies
`R_i = 1`, each with normalised host weight

```
q_i(theta_hat) ∝ h(Z_i, Y_i) / pi_hat_n(Z_i, Y_i) .
```

Define the limiting weighted host density

```
f_w(z) = limit of the weighted catalogue host density
       ∝ lambda(z) h(z) pi(z) / pi_w(z)                 (no Y dependence), or
       ∝ lambda(z) E_{Y|z}[ h(z,Y) pi(z,Y) / pi_w(z,Y) ] .
```

The true host density for gravitational-wave events is

```
f_true(z) ∝ lambda(z) h(z)                            (no Y dependence), or
f_true(z) ∝ lambda(z) E_{Y|z}[ h(z,Y) ]               (Y-dependent host weight).
```

The observed distance of a detected event is

```
D = c Z / theta_0 + eps,     eps ~ N(0, sigma^2),     D >= T,
```

where `theta_0 = H0_true`. For a candidate `theta` and host density `f`, the
selected event likelihood is

```
L(theta; d | f) =
  [ integral f(z) phi_sigma(d - c z/theta) dz ]
  / [ integral f(z) Phi((c z/theta - T)/sigma) dz ] ,
  d >= T.                                         (1)
```

The second denominator is the one-sided detection efficiency. It depends on
`theta` and on the weighted catalogue. Omitting it changes the limit; equation
(1) is the likelihood actually used in
`shared_inclusion_likelihood.py` (`node_log_likelihood - n_events * node_log_beta`).

Let `P_0` be the true law of `D` under `f_true` and `theta_0`, restricted to
`d >= T`. For `E` events, define the sample criterion and its limit:

```
M_{E,n}(theta) = E^{-1} sum_{e=1}^E log L(theta; D_e | f_hat_n) ,
M(theta; f)    = E_{D ~ P_0}[ log L(theta; D | f) ] .
```

The events are independent draws from the event-host distribution in the toy
generator. Dependence across events (shared hosts, a GW population model, or a
common catalogue) is discussed in Section 6.

The estimator is

```
theta_hat_{E,n} = argmax_{theta in Theta} M_{E,n}(theta) .
```

## 2. Limiting-score and pseudo-true target

The population score at `(theta, beta)` is

```
s(theta; beta) = E_{D ~ P_0}[ psi(theta; D, beta) ],
psi(theta; d, beta) = partial_theta log L(theta; d | f_beta) ,
```

where `beta` indexes the inclusion-model limit (`beta = theta*` in the logistic
case, or the limit of the validation estimator). The pseudo-true parameter is
a root of `s(theta; beta) = 0` and a global maximiser of
`M(theta; f_beta)`. Writing out the two terms of (1),

```
psi(theta; d, beta) =
  [ integral f_beta(z) partial_theta phi_sigma(d - c z/theta) dz ]
    / [ integral f_beta(z) phi_sigma(d - c z/theta) dz ]
  - [ integral f_beta(z) partial_theta Phi((c z/theta - T)/sigma) dz ]
    / [ integral f_beta(z) Phi((c z/theta - T)/sigma) dz ] .
```

This score contains (i) the galaxy host-mixture numerator, (ii) the event
distance kernel, (iii) the selection-detection normalisation, and (iv) the
estimated inclusion weights through `f_beta`. It is not the score of a weighted
mean. A standard weighted-mean limit does not imply a limit for this score.

## 3. Theorem (conditional extremum limit)

**Assumptions.**

- (A1) `Theta` is compact in `R^d`. For `P_0`-almost every `d` and every
  `f` in a neighbourhood `F` of `f_w`, `theta -> log L(theta; d | f)` is
  continuous for all `d >= T`.
- (A2) Uniform convergence of the criterion:
  `sup_{theta in Theta} |M_{E,n}(theta) - M(theta; f_w)| ->p 0`.
  Sufficient primitive conditions include compact redshift support, a density
  `f_hat_n` bounded above and below on the support, a detection efficiency
  `integral f_hat_n(z) Phi((c z/theta-T)/sigma) dz` bounded away from zero
  uniformly over `Theta`, and uniform convergence of the weighted host
  distribution and of the log-likelihood kernel.
- (A3) Identifiability and separation: `theta*(f_w)` is the unique maximiser of
  `M(theta; f_w)`, and for every `delta > 0`,
  `sup_{||theta - theta*(f_w)|| >= delta} M(theta; f_w) < M(theta*(f_w); f_w)`.

**Conclusion.** The maximiser satisfies

```
theta_hat_{E,n} ->p theta*(f_w).
```

In particular, in the notation of the assignment,
`H0_hat ->p H0*(theta*)` where `H0*` is the pseudo-true maximiser associated
with the inclusion-model limit (and `theta*` denotes the working-model limit).
This is a conditional target result, not a claim that `H0* = H0_true`.

**Proof.** By the argmax theorem (Newey and McFadden 1994, Theorem 2.1;
van der Vaart 1998, Theorem 5.7), (A1)–(A3) imply that any approximate
maximiser of `M_{E,n}` converges in probability to the unique maximiser of the
limit criterion. For any `delta > 0`, (A3) gives a gap `g(delta) > 0` between
the maximum and the supremum outside the `delta`-ball. Uniform convergence (A2)
and the convergence of `M_{E,n}(theta*)` to the maximum imply that, with
probability tending to one, no point outside the ball can be a maximiser.
Thus the maximiser is inside every `delta`-ball. No new empirical-process
argument is supplied beyond (A2); this is the standard argument.

**What the theorem does and does not establish.**

- It establishes a target limit for the actual nonlinear selected likelihood,
  including detection normalisation and shared inclusion parameters, provided
  the host-density limit `f_w` exists and the high-level assumptions hold.
- It does not establish uniform convergence for a particular nonparametric
  inclusion estimator or kernel host-density estimator. Those require separate
  rate and positivity arguments.
- It does not prove that `theta*(f_w)` equals `theta_0`; that is a separate
  recovery condition (Section 4).
- It does not prove uniqueness in general; (A3) is an assumption (Section 5).

## 4. When is the scientific parent parameter recovered?

**Sufficient condition.** Suppose the validation working model is correctly
specified and identified (or consistent nonparametrically), so `pi_w = pi`,
and the weighted catalogue host density converges to the true event host
density `f_w = f_true`. Then `M(theta; f_true)` is the expected log-likelihood
of the correctly specified selected event model. By the Kullback–Leibler
inequality, `theta_0` maximises it. If `theta_0` is unique (A3), then
`theta* = theta_0`. In the toy model the remaining approximation error with a
fine grid was about `-0.0017` km/s/Mpc (see 11).

**Hájek mean balance is not sufficient for the nonlinear target.** The
condition `E_P[r(m-mu)] = 0` guarantees a weighted mean but not a weighted
distribution. Even if the weighted mean redshift equals the parent mean, the
event likelihood in (1) depends on the full convolution of `f_w` with the
distance noise and on the detection normalisation. A higher-moment mismatch
changes `H0*`.

**Exact counterexample.** Starting from the true host density `f_true`, I
constructed a degree-2 perturbation `f_eps(z) ∝ f_true(z)(1 + eps h(z))` with
`h` orthogonal to both `1` and `z` under `f_true`. Thus the weighted mean
redshift is unchanged to machine precision, while the variance changes. On the
toy likelihood:

| eps | mean z difference | variance difference | H0 pseudo-target | H0 distortion |
|---:|---:|---:|---:|---:|
| 0.0 | 0 | 0 | 69.998 | -0.002 |
| 0.2 | ~5.6e-17 | 1.82e-5 | 70.020 | +0.020 |
| 0.4 | ~5.6e-17 | 3.64e-5 | 70.042 | +0.042 |
| 0.8 | ~5.6e-17 | 7.29e-5 | 70.086 | +0.086 |

The effect is small in this smooth family because H0 is driven mostly by the
redshift scale, but it is nonzero and systematic. Matching one moment cannot
prove equality of the nonlinear pseudo-true parameter. The output is saved in
`results/counterexample_mean_vs_distribution.json`.

**Outcome-dependent selection.** If selection depends on `Y` and the event host
weight also depends on `Y`, then knowing the marginal inclusion probability
`pi_R(z) = E[pi(z,Y)|z]` is not enough to recover the event-host distribution.
In the S5 stress test, the true selection is
`P(R=1 | z,y) = expit(alpha - 1.5 x + 1.5 y + 2 x y)` and the host weight is
`h(z) exp(log(4) y)`. The working joint logistic model omits the interaction.
The true H0 is 70; the pseudo-target is 71.3345 (+1.3345). The fitted model
uses all 60 validation/catalogue draws with no fit failure. This is a genuine
target distortion, not finite-sample noise.

## 5. Existence and uniqueness

**Existence.** Under (A1), continuity of `M(theta; f_w)` on a compact `Theta`
gives a maximiser. If `Theta` is unbounded, a coercivity condition
`sup_{||theta|| >= R} M(theta; f_w) < M(theta_0; f_w)` for some `R` gives
existence. The detection denominator must be strictly positive; if a candidate
`theta` places all predicted host distances below the threshold for all
weighted hosts, (1) is undefined or has a zero-efficiency limit.

**Uniqueness.** Not automatic. A Gaussian distance mixture with a multi-modal
host density can produce multiple local maxima in `H0`, especially when the
noise scale is small relative to the separation of redshift peaks. The
separability condition (A3) can fail if two `H0` values produce similar
convolved distance laws. Sufficient conditions include strict concavity of
`M(theta; f_w)` on `Theta` or a single-crossing condition on the score. In the
six toy scenarios, the grid profile had a single interior maximum that
contained the true target; this is a numerical observation on one family, not
a general theorem. The original manuscript did not prove uniqueness as far as
the available evidence shows.

## 6. Estimated inclusion probabilities, dependence, and double asymptotics

### 6.1 Effect of nuisance estimation

| Inclusion-probability regime | Limit of `f_hat` | Effect on `theta_hat` | Additional variance |
|---|---|---|---|
| Known `pi` | `f_true` if selection is correctly weighted | consistent for `theta_0` | oracle |
| Correct estimated parametric `pi` | `f_true` | consistent; `n_hat` tends to the target | adds validation term, positive with independent validation |
| Misspecified parametric `pi` | `f_{theta*}` with `f_{theta*} != f_true` | converges to `theta*(f_{theta*})`; bias `O_p(1)` | fluctuations around the wrong target |
| Nonparametric `pi` | `f_true` under positivity and smoothing | consistent; rates depend on dimension/smoother | slower rates; validation and catalogue dependences |
| Regularised / trimmed / floored | generally `f_w != f_true` | target shifts by penalty/trimming | can stabilise finite-sample variance |
| Cross-fitted | same limit as the chosen estimator | does not repair misspecification | removes own-observation bias; covariance needs cross-fold accounting |
| Calibrated | constrained weighted measure | target is the calibrated host measure | depends on calibration totals and feasibility |

The nonlinear likelihood amplifies misspecification through two channels:
(a) the weighted host density `f_w` can change shape, and (b) the detection
normalisation changes because `theta` and `f_w` both enter it. The second
channel is absent from a weighted-mean analysis.

### 6.2 Several events and shared nuisance parameters

Let `E` be the number of events and let `beta` be the shared inclusion-model
parameter. The event score is `psi(theta; D_e, beta_form)` with
`beta_form = beta_hat_n`. Under independent events conditional on the
catalogue and validation data, a first-order expansion around
`(theta*(beta*), beta*)` gives

```
0 ≈ E^{-1} sum_e psi(theta*; D_e, beta*)
    + A (theta_hat - theta*) + B (beta_hat - beta*)
    + C (f_hat_cat - f*),
```

where `A = partial_theta E[psi]`, `B = partial_beta E[psi]`, and `C` is the
effect of catalogue sampling through `f_hat_cat`. Hence

```
theta_hat - theta*
  ≈ -A^{-1} { E^{-1} sum_e psi_e(theta*; beta*)
              + B (beta_hat - beta*)
              + C (f_hat_cat - f*) }.
```

The first term has variance of order `1/E`; the second has variance of order
`1/n_v`; the third has variance of order `1/n_cat` (with design/FPC constants).
If `E` grows while `n_v` and `n_cat` stay fixed, the last two terms do not
vanish: the estimator concentrates on the random target defined by the fixed
estimated catalogue and validation sample. If `n_v` and `n_cat` also grow, the
variance is the sum (plus covariance if the data sources are not independent):

```
Var(theta_hat) ≈ A^{-1} [ Var_event/E + B Var(beta_hat) B^T
                         + C Var(f_hat_cat) C^T + cross ] A^{-T}.
```

In the toy DGP, validation/catalogue units and event hosts are drawn from
separate frames, so the cross terms are zero to first order; the events are
independent. In a real analysis, events may share host galaxies, a common
catalogue, and a GW population model; then the first term must be replaced by
a long-run covariance of the event scores, and `C` includes the catalogue event
host correlation. This is a specification for future work, not a proved
theorem for the real detector likelihood.

### 6.3 Does the limiting target change with the number of events?

For a fixed host-density limit `f_w`, and for fixed validation/catalogue law,
the target `theta*(f_w)` does **not** depend on `E`: `E` averages the event
score, it does not change the criterion's maximiser. In a finite analysis:

1. With finite `n_cat` and `n_v`, define the random conditional target
   `theta*(f_hat_{n_cat,n_v})`. As `E -> infinity` at fixed `n`, the estimator
   converges to this random target. This conditional target can change when
   `n` changes, even if `E` is fixed or grows.
2. As both `E` and `n` grow, the estimator converges to `theta*(f_w)`.
3. If `pi_w != pi` or the host-density weighting is wrong, the limit remains
   `theta*(f_w) != theta_0` for every `E`. More events reduce variance and
   reveal the distortion; they do not remove it.

The simulation in 11 demonstrates this separation:

| scenario | target | E=10 mean | E=300 mean | bias vs target at E=300 |
|---|---:|---:|---:|---:|
| S0 correct linear | 69.998 | 72.38 | 70.18 | +0.18 |
| S1 linear fitted to quadratic truth | 73.228 | 75.85 | 73.31 | +0.08 |
| S2 quadratic working model | 69.998 | 73.33 | 69.95 | -0.05 |
| S3 floor 0.10, linear fit | 72.614 | 75.84 | 72.23 | -0.39 |
| S4 floor 0.02, linear fit | 71.136 | 74.99 | 71.25 | +0.12 |
| S5 outcome-dependent, misspecified | 71.334 | 74.00 | 71.27 | -0.06 |

For S1, the mean at E=300 is about 3.31 above the true H0=70, and it is close
to the predicted target 73.23. For S3 the mean remains above 72 even at E=300.
The target distortion is `O_p(1)`; event-level variance is `O_p(E^{-1/2})`.
This is the required separation between finite-sample bias, asymptotic target
distortion, and numerical error.

## 7. Heuristic versus proved parts

**Proved / standard.**

- The score in Section 2 is the derivative of the selected likelihood with the
  detection denominator.
- Under (A1)–(A3), the argmax theorem gives convergence to the pseudo-true
  maximiser. This is standard M-estimation theory, not an original theorem.
- Correct specification and `f_w = f_true` imply recovery under identification.
- The first-order influence-function decomposition in Section 6.2 is the
  standard two-step / generated-regressor expansion (Newey and McFadden 1994).

**Conditional / heuristic.**

- Uniform convergence (A2) for a particular validation estimator, kernel or
  spline host-density estimator, and joint event/catalogue asymptotics is not
  proved here. It requires rates, positivity, and entropy conditions.
- Uniqueness (A3) is assumed, not derived for a general `f_w`.
- The toy simulation validates the calculations for one smooth low-redshift
  model; it does not validate the real dark-siren likelihood, real galaxy
  catalogues, or detector selection effects.
- The effect of shared GW population parameters (mass distribution, merger
  rate) and of host-property selection on a real catalogue is not covered.

## 8. Connection to the repository code and what it does not show

- `src/dark_siren_robustness/shared_inclusion_likelihood.py` implements one
  shared inclusion node across events, uses `log_host_weights` normalised
  across the catalogue, includes the detection-efficiency term
  `log_detection_by_host`, and returns KISH ESS and maximum normalised weight.
  That matches the likelihood and the host-weight mechanism audited here.
- The production `posterior_h0_from_distance_grid` path in
  `cosmological_inference.py` builds a Gaussian mixture without the explicit
  detection denominator; that is a different likelihood from
  `shared_inclusion_likelihood.py`. The audit therefore uses the selected
  likelihood of `shared_inclusion_likelihood.py` for the theory, because the
  assignment's question concerns inclusion probabilities and selection
  normalisation.
- The repository generator conditions on detected events and uses a simplified
  low-redshift Euclidean distance. It does not contain a full detector
  likelihood, a GW mass model, or real catalogue selection. No result here
  establishes observational validity.

## 9. Originality assessment of the nonlinear result

The limit `theta_hat ->p theta*(f_w)` is an application of the standard
extremum/argmax theorem to a particular selected likelihood. The fact that the
likelihood is nonlinear does not by itself produce a new theorem: misspecified
M-estimation already defines a pseudo-true parameter, and two-step estimation
already covers estimated nuisance parameters (White 1982; Newey 1990; Newey
and McFadden 1994; Saegusa and Wellner 2013; Ma and Wang 2020). The
dark-siren-specific content is the explicit host-weight and detection-normalised
score, and the transparent pseudo-target diagnostic. That is a useful applied
formulation, but I have not found a mathematical result beyond the standard
template. This is central to the NO-GO decision in 14.

# 37. Data-generating mechanisms (exact specifications)

**Rule for this file.** Every DGP states the population, selection, validation
mechanism, observed data, target, and what is latent. Where the repository
already has code, the file and function are named. A DGP is not allowed to
borrow properties from another DGP (especially D-A, D-B, D-C, D-D below).

## 1. Design D-A — Independent Bernoulli validation (old `fp_modular` model)

Source: `code/fp_modular/model.py`; docs/02 §1.

- Frame: stratum of fixed size `N` (known), target `u=N-c` (number uncatalogued).
- Catalogue: `c | N,pi ~ Bin(N,pi)`, `c = 0` is a boundary.
- Validation: independent sample of `v` units; `r | pi ~ Bin(v,pi)`; independent
  of `c`.
- Observations: `(c, v, r)`; `pi` unknown; `N` either fixed (frequentist view)
  or `N~Pois(lambda)` (Bayesian prior).
- Priors in docs/02: `pi~Beta(a,b)`, `lambda~Gamma(s,rho)`;
  `s=rho=0` is scale-invariant (requires `c>=1`).
- Procedures: plug-in `pihat=(a+r)/(a+b+v)`; cut `pi~Beta(a+r,b+v-r)`; joint
  with `L_c(pi)` feedback. In the scale-invariant case cut = joint exactly.
- This is **not** a finite-population SRSWOR validation design. It was built to
  test conjugate algebra and FPC-like statements (Thm 4).

## 2. Design D-B — Same-frame SRSWOR validation with overlap (Gate 7/8)

Source: docs/16, docs/17, docs/20; `gate7/posterior_coverage.py`;
`gate8/g8_*.py`.

**Finite population.** Strata `k=1..K` of sizes `N_k`; `N=sum N_k`. Case I:
`N` known, `N_k` unknown. Case II: both `N` and `N_k` unknown. In Gate 7 both are
known (degenerate baseline).

**Retention.** `R_i` independent conditional on stratum, `R_i~Bernoulli(theta_k)`
for unit `i` in stratum `k` (working model). Heterogeneity arms:
- `two-point`: half the stratum at `theta_k-d_k`, half at `theta_k+d_k`, with
  `d_k=min(theta_k,1-theta_k)-0.02` (Gate 7 "misspec"), or `d_k=0.02` from the
  boundary (docs/18 two-point 0.05/0.95 at mean 0.5);
- `uniform-spread`: `p_i` equally spaced in `[0.1,0.9]` with mean 0.5;
- `proper-prior` extensions: same but with NB/Poisson priors on `N`.
Catalogue `C={i:R_i=1}`, realized size `M`.

**Validation.** `S` is SRSWOR of size `n` from the whole frame, chosen
independently of `R`. `S` overlaps `C`; the validated retained units count is
`a=sum_{i in S} R_i`. In K-strata notation: `n_k=|S ∩ stratum k|` (random,
multivariate hypergeometric), `a_k=|S ∩ C ∩ stratum k|`,
`b_k=|C ∩ stratum k \ S|`, `M_k=a_k+b_k`; `c_k=n_k-a_k`; `d_k=N_k-n_k-b_k`
(unobserved).

**Exact likelihood (docs/20 R1).**
`P(n_1..n_K,a,b | N,theta) = D(N) G1(theta;a) G2(N,theta;b)` with
`D=prod C(N_k,n_k)/C(N,n)`, `G1=prod Bin(a_k;n_k,theta_k)`,
`G2=prod Bin(b_k;N_k-n_k,theta_k)`.
Equivalent factorisation (docs/17 P2, docs/20 s2):
`P(n,a,b | N,p) = P(n|N) prod_k P(M_k|N_k,p_k) prod_k Hyp(a_k;N_k,M_k,n_k)`.
The hypergeometric factor does not depend on the retention probabilities.

**Observed data.** `(n_k, a_k, b_k)` (equivalently `n_k, a_k, M_k`); overlap
`s_k` identities observed; `N_k`, `N`, `theta_k` estimation targets as specified.

**Targets.**
- `U = N-M` realised unseen total (primary in Gate 8);
- `N(1-theta)` (or `sum_k N_k(1-theta_k)`) expected unseen total (separate);
- `U_k=N_k-M_k` stratum unseen total;
- `Rbar_N=M/N` realised retained fraction and `pbar_N=N^{-1}sum p_i` (Gate 7);
- finite-population mean of a bounded outcome `Y` if defined (new).
Realised targets are random through `(S,R)`; expected targets are fixed given
the p-vector / N.

**Procedures under this DGP.**
- cut (K=1): `theta~Beta(alpha+a, beta+n-a)`, then `d~NB(b+1,theta)`,
  `U=(n-a)+d`.
- coherent joint: exact likelihood (L), including `D` and `G2`.
- naive joint: multiply `Bin(a;n,theta)` and `Bin(M;N,theta)` as if independent
  (double counts `a`); defined to quantify the error.
- plug-in: `theta_hat=(a+1)/(n+2)` (primary) or `a/n` (MLE, undefined at a=0).
- K≥2 allocation A/B/C from docs/20 R-A1–R-A4:
  A (`D` in module 1; catalogue `G2` unused), B (`D` in module 2; preferred on
  information grounds), C (`D` omitted); A+B (squared `D`).

**Possible confusions to avoid.** `S` is SRSWOR but not disjoint from `C`;
`n_k` is random, not fixed by design; `D` is not ancillary for `N_k` when K≥2.

## 3. Design D-C — Disjoint SRSWOR validation split (`validation_design.py`)

Source: `src/dark_siren_robustness/validation_design.py`
`split_disjoint_validation`; docs/06, docs/08 s1.

- Parent frame `U_N`, fixed attributes `(object_id, redshift, retained)`.
- `S` is SRSWOR of size `n` from `U_N` (`rng.choice(..., replace=False)`),
  before conditioning on retention. `validation = {(z_i,R_i): i in S}`.
- `analysis_catalogue = {i in U_N \ S : R_i=1}`. Validation and catalogue are
  disjoint; `n_validation < N`.
- Observed in original code: validation `(z,R)` plus analysis catalogue `z`
  (and, in the two-stage benchmark, event data). In a calibration experiment the
  observed data are `(Z_S,R_S)` and `Z_{C∩(U\S)}`.
- **Unresolved target (must be fixed):**
  (i) full-frame finite-population mean `N^{-1} sum_{i in U_N} a(z_i)` or unseen
  total `N-M`;
  (ii) analysis-frame mean `(N-n)^{-1} sum_{i in U_N\S} a(z_i)` or unseen total
  among non-validation units `(N-n) - |C∩(U\S)| = M - a`.
  These are different random variables. Under (i), validation units are removed
  from the catalogue but still count in the target; under (ii), the target frame
  itself excludes S.
- Design-based vs model-based: if retention indicators are independent
  Bernoulli and S is chosen independently of R, the observed-data likelihood for
  model parameters factorises in the model-based view; a finite-population
  correction belongs to the design-based view of a frame functional (docs/08 s1).
  No theorem currently covers this design's coverage. Do not transfer Gate 7/8
  results (which describe D-B) to D-C.

## 4. Design D-D — Repository Bayesian dark-siren pipeline (Track B)

Source: `src/dark_siren_robustness/generative_selection.py`;
`generate_independent_validation_sample`, `generate_synthetic_population`;
docs/08, docs/11.

- Parent frame: `N_parent` (default 12,000; pilot 1,200) redshifts i.i.d. from
  the fixed density proportional to
  `1 + 2.2 exp(-0.5((z-0.105)/0.025)^2) + 1.6 exp(-0.5((z-0.275)/0.04)^2)` on
  `[0.01,0.40]`.
- Retention: `R_i ~ Bernoulli(p(z_i))` with
  `p(z)=floor + (1-floor)/(1+exp((z-midpoint)/width))`, defaults
  `floor=0.10, midpoint=0.22, width=0.05`. Catalogue `C={i:R_i=1}`.
- Validation: a **separately seeded** frame of `n_validation_frame=4000`
  objects with the same law, then SRSWOR of `n_validation` (default 300).
  Validation is independent of the analysis population. Observed validation
  table is `(validation_id, redshift, retained)`.
  `quadratic_logit` variants exist for stress tests (`generate_quadratic_logit_inclusion_samples`).
- Events: candidate hosts drawn with replacement from all `N_parent` objects with
  probability proportional to `1 + 1.5(z-z_min)/(z_max-z_min)`, independent of
  `R`; `d ~ N(c z/H0_true, sigma_mpc^2)`, detected if `d >= threshold`; first
  `n_detected` detected candidates retained. Events can be hosted by
  uncatalogued objects; hosts are not removed from C.
- Observed: catalogue redshifts; event distances; validation pairs. Truth
  tables (`parent_truth`, `gw_event_truth`, `gw_generation_trace_truth`) must
  not be used by non-oracle inference.
- Working model: logistic polynomial degree `d in {1,2}` for `R|z,theta` with
  Gaussian prior; target `H0` (scalar) through the selected event likelihood
  built from the reweighted catalogue.
- **Implemented posterior is the joint pseudo-model marginal**
  `p_repo(h|E,V) ∝ pi(h) sum_k w_k L(E|h,theta_k)`, not the cut; true cut uses
  per-node normalisation `p_cut(h)=∫ p(h|E,theta) p(theta|V) dtheta` (docs/11 s4,
  BMC-024).
- Conditional independence: given the frame `U`, events, retention and
  validation are mutually independent by construction (docs/11 s2). This is not
  D-B; Frame-level dependence and design-based FPC are absent because hosts are
  drawn with replacement and not removed.

## 5. DGP-E — Covariate-dependent selection with a logistic sieve (new design)

Needed because C1 requires covariate-dependent inclusion, and existing coverage
work contains none for the flexible model.

- Population: `N` units with covariates `x_i in R^p`. Two regimes: (a) fixed
  finite sample of covariates (design-based); (b) `x_i i.i.d. G` with
  `G=Uniform(0,1)` or the Track B redshift density (superpopulation).
- Selection truth: `p_0(x)=expit(f_0(x))`, with `f_0` in
  `{beta_0+beta_1 x, beta_0+beta_1 x+beta_2 x^2, floor-logistic as in D-D,
  step function (misspecification with discontinuity)}`.
  Positivity stress: intercept chosen so `min p_0` over observed `x` is
  `{0.05, 0.01, 0.001}` or `max p_0 = 0.95...0.999`.
- Outcome (where required): `Y_i | x_i ~ N(g(x_i), sigma^2)` or Bernoulli;
  finite-population mean `mu_N = N^{-1} sum_i Y_i` is fixed once the population
  is drawn; a target depending on unretained units is `sum_{i not in C} Y_i`
  (needs the missing `Y_i`; the design must state whether `Y` is observed in
  validation).
- Validation: one of D-B, D-C, D-D depending on the arm (same-frame SRSWOR with
  overlap; disjoint split; independent frame). `S` records `(x_i,R_i)`
  (and `Y_i` only if the arm says so).
- Working model: `logit P(R=1|x) = sum_{j=0}^{d} theta_j phi_j(x)`,
  `theta_0~N(0,5^2)`, `theta_j~N(0,2.5^2)` (repo prior), degree
  `d=1,2,3`; or growing sieve `K_n in {3,5,10}` with Gaussian prior.
- Target: finite-population mean of `Y` (linear) and, separately, the module-2
  pseudo-true parameter. For an outcome-dependent selection extension, the
  target is the finite-population mean of `Y` when `R` depends on `(x,Y)`.
- Likelihood for module 2: weighted pseudo-likelihood
  `prod_{i in C} p(y_i|x_i;psi)^{1/pi_theta(x_i)}` (cut; normalised? must be
  specified) or event likelihood as in Track B; a linear outcome makes the
  choice of weighting explicit.
- Estimation: MAP or posterior; reports must give coverage, width, bias,
  ESS/runtime, and fraction of `n_k=0`.

## 6. DGP-F — Outcome-dependent selection (nonignorable validation; new)

- Population `(X_i,Y_i,R_i)`; `X` observed for all units in C and S as
  appropriate; `Y` observed only for units in the analysis sample (C) and,
  depending on the arm, for S.
- Truth: `R_i | X_i,Y_i ~ Bernoulli(expit(a+b X_i + c Y_i))` with `c != 0`.
- **Identifiability:** if validation observes only `(X,R)`, then the distribution
  of `R|X` integrates over `Y|X,R?` and in general cannot identify `c` or the
  outcome-dependent selection law. A constructive non-identification witness is
  required before any simulation (E6.2). If validation observes `(X,Y,R)`, the
  selection law is identified by logistic regression on validation; the target
  `mu_N` is then a finite-population functional where the catalogue is a
  truncated sample.
- Target: `mu_N`, `P(R=1)`, and `sum_{i not in C} Y_i` only when `Y` is
  observable in validation or modelled.
- Silver rule: do not claim nonignorable inference from a design that only
  observes `(X,R)`; no existing script supports `c != 0`.

## 7. DGP-G — Unknown population count and discrete count posterior (Gate 8 core)

- Single stratum: `N` fixed but unknown with prior `pi(N)`:
  flat on `N>=n+b` (improper), `NB(r,m)` or `Poisson(lambda)` (proper).
- `theta~Beta(1,1)` or `Beta(alpha,beta)`; `M~Bin(N,theta)`;
  `a|N,M,n~Hypergeom(N,M,n)`.
- The catalogue count alone: `P(M|N)=1/(N+1)` under uniform theta (P1), so
  `M` enters only by truncation. Validation identifies through the hypergeometric
  factor. Posterior weight tails: joint/naive `~N^{-(a+1)}`, cut `~d^{-(a+2)}`
  (docs/21 s1).
- Exact computation over full data space is possible for K=1 (N up to ~600
  for coverage) and K=2 tiny N; otherwise use MC.

## 8. Random-number and reproducibility rules

1. Use `numpy.random.SeedSequence` with a registry mapping
   `(experiment, arm, cell, replicate)` to deterministic integer seeds. Store the
   full registry. Never derive seeds from string lengths (the old Gate 7 formula
   `int(1e4*f)+len(spec)*7+len(mode)` produces the same seed for `correct` and
   `misspec`, which is a paired common-random-number design by accident; it
   must be either documented as paired or replaced).
2. Paired arms share the same uniform draws for selection and validation where
   a fair comparison is intended, and the registry records this explicitly.
3. Each replicate draws posterior samples only if exact quantiles cannot be
   computed. When sampling is used, use at least 4,000 draws per replicate and
   report MC quantile error; prefer exact Beta quantiles for `pbar` and exact
   discrete convolution for `Rbar`.
4. A fixed cell must be reproducible bit-for-bit from its seed. Re-run hashes
   are stored in the manifest.
5. Every DGP implementation has a deterministic property test (e.g. generated
   frequencies, total mass, overlap covariance) and a small exact-enumeration
   comparison before any large MC run.

## 9. Which DGP each experiment uses

| Experiment | DGP(s) | Validation design |
|---|---|---|
| E0.2, E2, E3, E4, E7 | D-B, DGP-G | D-B |
| E1 | D-B (cell model) | D-B |
| E5 | DGP-E | D-A / D-B / D-D variants |
| E6 | DGP-F | D-B variant |
| E8 | D-A | D-A |
| E9 | D-C | D-C |
| E10 | D-D (Track B) | D-D |
| E11 | any | static/numerical |

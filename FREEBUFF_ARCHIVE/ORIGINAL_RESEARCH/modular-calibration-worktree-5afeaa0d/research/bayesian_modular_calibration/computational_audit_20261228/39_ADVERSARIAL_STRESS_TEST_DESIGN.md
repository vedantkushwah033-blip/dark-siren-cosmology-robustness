# 39. Adversarial stress-test design

**Purpose.** This is a *falsification* design. It asks where the proposed
methods and claims break. It is not tuned to show success. Every stress
condition below was chosen because an existing theorem or practice makes a
specific prediction that can fail, or because the existing computational work
has a gap.

## 1. Falsification standards (pre-registered)

For each stress condition:
- **Coverage failure**: the 95% interval's coverage CI excludes nominal by a
  pre-specified practical margin (default 0.02 for primary, 0.01 for exact
  computations). Report actual coverage, MCSE/exactness, width and bias.
- **Propriety failure**: posterior improper, no finite mean/variance, undefined
  plug-in, or numerical truncation mass >1e-8; report as its own category.
- **Directional violation**: a theorem predicts (e.g.) `Corr(a,M)=sqrt(f)` or
  `cut=joint` iff `s=rho=0`; a counterexample at the stated assumptions refutes
  the claim or forces an added assumption.
- **Implementation failure**: independent implementations disagree beyond
  tolerance, or the full test suite fails.
- **Scientific failure**: a method cannot be defined for a design the paper
  claims to handle, or a novelty claim is undercut by prior art (literature
  side).
Failures are reported even if other arms succeed. No arm may be quietly
removed.

## 2. Stress suite A — same-frame overlap and dependence (D-B)

| ID | Stress condition | Expected failure mode | Diagnostic | Falsifies if |
|---|---|---|---|---|
| A1 | f = n/N ∈ {0.05, 0.2, 0.5, 0.8, 0.95}, constant theta | Naive joint double counts; cut/coherent differ; coverage of naive degrades; `Corr(a,M)=sqrt(f)` | Exact moments (L1–L4) and coverage; report both targets | A procedure is claimed calibrated while its coverage CI excludes 0.95 by >0.02 |
| A2 | K=1, unknown N; `E[a]≈6` (`theta=0.1,f=0.2`) | Flat-N joint/naive improper at a=0 and low a; coverage conditional on a≥3 differs from marginal | Full data-space sum, report P(a<3)=0.053 | Exclusion of a<3 is presented as marginal coverage |
| A3 | K=1, `theta=0.05, f=0.2` | P(a<3)=0.417, P(a=0)=0.046; flat-N joint improper on 4.6% data | Same, two counts (miss/cover) | A coverage number hides the excluded/improper mass |
| A4 | K=3 with one small stratum, n=30, N_3=20 | n_3=0 occurs; old Gate 7 silently `continue`s | Report P(n_3=0) and run pre-specified zero-stratum rule | Any silent skip or claim unaffected by n_3=0 |
| A5 | Same-frame logistic sieve (E5.2) | Overlap dependence `sqrt(f)` enters modules; cut is not validation-only in the sample | MC coverage; compare to D-D independent validation | Cut under D-B shown equivalent to D-D without proof |

## 3. Stress suite B — positivity, boundary, and sparse counts

| ID | Stress condition | Expected failure mode | Diagnostic | Falsifies if |
|---|---|---|---|---|
| B1 | `theta ∈ {0.001,0.01,0.05,0.1}` with N=300, n=60 | `a=0` frequent; plug-in undefined; flat prior improper/imfinite moments | Exact enumeration; report undefined rate and both bounds | Undefined states are dropped or replaced without a stated rule |
| B2 | `a≈n` (all validated retained), small `b`, flat prior | Posterior mass piles at lower boundary `U=n-a`; boundary insufficiently studied (docs/21 s4) | Exact tail mass and coverage | Boundary mass is ignored or a claim covers a≈n without computation |
| B3 | `n_k=0` or `a_k=0` in a stratum, K≥2 | theta_k, N_k unidentified; posterior prior-driven | Exact/MC; report frequency and wide intervals | Coverage is claimed conditional on all strata being populated without stating the condition |
| B4 | f=0.99, f=0.01; N=100/300 | Few unseen units / tiny validation; discrete interval over/under-coverage; first-order formulas break | Exact K=1 | First-order prediction is asserted outside its regime |
| B5 | `theta→0` or `theta→1` (0.99) | Boundary in Beta posterior; parameters near 0/1; plug-in `(a+1)/(n+2)` regularised | Exact | Symmetry or nominal coverage is claimed without checking both ends |
| B6 | `a=0` with Beta(1,1) prior (alpha=1) | E[1/theta] infinite; posterior mean of U infinite (docs/02 Thm 3 consequence) | Analytic/quadrature check | A finite posterior mean is reported when alpha≤1 |

## 4. Stress suite C — prior and target sensitivity

| ID | Stress condition | Expected failure mode | Diagnostic | Falsifies if |
|---|---|---|---|---|
| C1 | Priors Beta(0.5,0.5), Beta(1,1), Beta(2,2), flat N, Poisson(300), NB(r=2,m=300), mis-centred Poisson(150) with true N=300 | Poisson priors dominate; coverage 0 or 1 reflects prior accuracy; NB weakly informative | Exact K=1 table from docs/21; extend | Prior choice is justified by coverage, not by external information |
| C2 | Proper prior with within-stratum heterogeneity (mean unchanged) | Realised-target invariance proved only for flat prior; proper prior weights misspecified `P(M|N)` | Exact K=1 and MC K=3; compare flat vs NB2 | Invariance is claimed for proper priors |
| C3 | Expected target `N(1-theta)` vs realised `U=N-M` | Different variances; target-specific FPC; no posterior/coverage exists yet | Derivation + exact check after derivation | Same intervals/coverage claimed for both targets |
| C4 | Wrong prior centre (Poisson(150) when N=300) | Coverage collapses (docs/21 s3: ≈0 except when N=100) | Report as prior-accuracy diagnostic, not method failure | Method called robust because prior dominates |

## 5. Stress suite D — selection-model misspecification (covariate/outcome)

| ID | Stress condition | Expected failure mode | Diagnostic | Falsifies if |
|---|---|---|---|---|
| D1 | Truth `p(z)=floor=0.1` logistic, working degree-1/2 logistic | Module 1 misspecified; posterior concentrates at pseudo-true; target bias grows with n_val | DGP-E MC; compare with correctly specified floor=0 | Calibration is claimed for the true target (not pseudo-true) |
| D2 | Truth quadratic logit, working degree-1 | Bias in estimated inclusion probabilities and weights; coverage degrades as n_val grows | DGP-E; `generative_selection.py` quadratic generator | Cut/joint called robust to polynomial misspecification |
| D3 | Truth smooth step (discontinuous), working polynomial | Weight explosion near boundary; finite-sample instability | DGP-E with positivity check | No width/ESS/bias degradation is observed (unlikely) |
| D4 | Outcome-dependent selection `c≠0`, validation only `(x,R)` | Non-identification; arbitrary outcome-dependent selection laws fit the same `(x,R)` law | Constructive witness (E6.2) | Any method claims to identify `mu_N` from `(x,R)` |
| D5 | Outcome-dependent selection, validation `(x,y,R)` | Works under correct model; misspecified working `p(x)` fails | DGP-F MC | Coverage claimed without a correct validation model |
| D6 | Correct inclusion model, misspecified outcome model | Module 2 bias; cut only propagates theta, not outcome uncertainty | DGP-E with linear outcome | Cut claimed to protect against all misspecification |

## 6. Stress suite E — allocation, identifiability, and asymptotic regime

| ID | Stress condition | Expected failure mode | Diagnostic | Falsifies if |
|---|---|---|---|---|
| E1 | K=2, N known, N_1 unknown; allocation A/B/C; D omitted or squared | A discards catalogue; C discards `n_k` information; squared D double counts | Exact docs/18 s7; extend N=30/50 | General spread ranking claimed from N=18 observation |
| E2 | K≥3, N unknown, `N_k` unknown | Unconditional random-`n_k` variance not derived; MC needed; overall U may be non-identified without validation | MC E3.2 | Any asymptotic statement made without random-`n_k` derivation |
| E3 | N_M large, f_N→0 with K_n fixed vs growing sieve | Sieve dimension/posterior contraction; different rates; `n_cat/n_val` ratio | DGP-E MC; no asymptotics claimed until proved | A BvM/coverage claim made from finite-N MC only |
| E4 | Catalogue-only (`n=0`) | P(M|N)=1/(N+1) under uniform theta; no identification of N beyond prior | Exact | Catalogue count alone claimed to identify U under uniform theta |
| E5 | Known theta vs unknown theta | Known theta still needs validation under Poisson prior; P1/P3 boundary | Exact from docs/18 s8 | Claim validation is unnecessary when theta is known |

## 7. Stress suite F — computational and adversarial-input tests

| ID | Stress condition | Expected failure mode | Diagnostic | Falsifies if |
|---|---|---|---|---|
| F1 | Extreme tails `U=10^5` for flat prior alpha≤2 | Divergent mean/variance; truncation and tail-estimate failures | Analytic exponent vs numeric log-log slope | Truncated UI returns finite moments without flag |
| F2 | `theta_hat=0` (MLE at a=0), `p=0` or 1 | NaN/inf in NB log-pmf; silent clipping changes results | Error-path unit tests | A run completes with NaN/undefined silently |
| F3 | Quadrature nodes outside (0,1) / very small alpha | Unclipped grids produce NaN (known historical bug docs/21, docs/23) | Unit test with alpha<1 and beta<1 | Any NaN enters a coverage table |
| F4 | Integer overflow in factorial/combinatorial formulas | Wrong probabilities (e.g. `12**N` NumPy int overflow bug in docs/21 s5) | Compare log-gamma vs exact Fractions | Any test uses naive integer powers over the safe range |
| F5 | Seed-stream dependence/collision | Different arms unexpectedly share streams (Gate 7 seed formula collides correct/misspec) | Registry + first-uniform correlation test | Any claim of independence relies on string-length seeds |
| F6 | Data-space truncation at P<1e-13 and N grid caps | Biased coverage outside the cap; inaccurate proper-prior grid | Report kept mass; compare expanded grid | Kept mass <1-1e-10 reported without expansion/flag |
| F7 | Quantile convention at ties/discrete jumps | Different `searchsorted` sides yield different interval endpoints | Unit test with exact discrete pmfs | Interval endpoints differ between implementations |
| F8 | `n_k=0` in MC code silently skipped | Denominator `reps` includes skips but counts don't; coverage biased | Audit counter | Skip rate not reported |

## 8. Explicit boundary cases with known answers (must be tested)

1. `N=M` (all units retained): `U=0`; cut and joint must concentrate.
2. `n=N` (full census validation): `f=1`; SRSWOR covers the whole frame; `a=M`,
   `b=0`; the Gate 8 posterior should degenerate to exact knowledge; report
   limiting behaviour (note D-C requires n<N).
3. `a=M` (no retained validation units left? not applicable); `b=0`.
4. `theta=0.5`, symmetric two-point heterogeneity — mean unchanged, variance
   effect only.
5. Beta(1,1) prior with `r=0,v=0`: `alpha=1`, infinite mean for cut; flagged.
6. K=2, N=18 exact rows already known; exact reproduction is a regression test.
7. Problem D-A `N=60, pi=0.6, v=10`: the stored exact value 0.6744786 must be
   reproduced to 1e-4; `0.9628187` cut similarly.

## 9. Stress-test run order and stop rules

1. Run deterministic known-answer tests first (F1–F4, F7, §8). A failure stops
   all downstream runs.
2. Exact small-data stress cells (A1 moments, B1–B6 K=1, C1–C4 K=1, E1, E3.2
   tiny) before any MC.
3. MC stress cells only after owner authorisation and only in the approved
   matrix.
4. Any mismatch between an MC cell and its exact anchor triggers stop and
   investigation of code/DGP, not a tolerance increase.
5. All stress results are saved with data + code hash; failures remain in the
   final report.

## 10. What is deliberately NOT a stress test

- Varying only `theta` to make cut look good or bad without a design reason.
- Selecting the prior that yields nominal coverage.
- Treating equal-tailed intervals as uniquely correct; other intervals are
  legitimate comparators but must be pre-registered.
- Declaring independence of modules from a model-based calculation while the
  design is same-frame SRSWOR with overlap (D-B).

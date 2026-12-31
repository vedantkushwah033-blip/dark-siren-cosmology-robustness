# 40. Numerical accuracy benchmark protocol

**Principle.** A numerical result is admissible only when its route, tolerance,
truncation and implementation independence are stated and checked. Exact
algebra in rational arithmetic is the reference where available. Monte Carlo
never substitutes for an exact check when the data space is enumerable.

## 1. Evidence already available (audited in this session)

| Check | Source | Result |
|---|---|---|
| Conditional NegBin law vs adaptive quadrature | `verification/verify_independent.py` V1 | max abs err `1.69e-15` |
| Closed-form prior-predictive joint pmf vs 2-D integration | V2 | max rel err `3.00e-15` |
| Cut pmf = Beta-negative-binomial (s=rho=0) | V3 | max rel err `3.56e-15` |
| BNB mean/variance closed forms | V4 | agreement to displayed precision; mass `1.0000000000000024` |
| Variance decomposition and Jensen | V5a/V5b | lhs=rhs `567.1875`; cut mean/variance ≥ plug-in |
| Joint = cut when s=rho=0 | V6 | max abs diff `5.93e-16` |
| Prior-predictive table sums to 1 | V7a | `0.9999999999999999` |
| Tower property / Bayesian FPC / divergence at alpha=1 | V7b, V8, V10 | all pass; V8 exact rational equality in 5 cases |
| Automated fp_modular tests | `tests/test_fp_modular.py` | 14 passed in 15.08 s (this audit, Python 3.15.2) |
| Gate 8 exact factorisation | `g8_derivations_verification.py`, `g8_ws_generalK_exact.py` | all V1 exact; V2 all equal; 3,393 factorisation identities exact |
| Gate 8 independent grid-vs-closed-form | `g8_ws_independent_checks.py` | max rel diff `5.16e-6`; prior predictive mass `0.97966` (Nmax truncation); Bayes coverage `0.98055 ≥ 0.95` |
| Player-independent Gate 8 plug-in/cut recomputation | `computational_audit_20261228/scripts/diagnose_coverage_discrepancy.py` | exact plug-in values reproduce stored values to ≤4.3e-5; cut `0.953347` at (300,60,0.5) vs stored `0.9533`; cut `0.950945` at f=0.25 |

Limitations of existing evidence:
- `gate7/` and `gate8/` scripts have **no unit tests** in `tests/` (docs/23).
- Gate 7 production MC was run once; its only replication is two pre-specified
  borderline cells (`replicate_borderline.py`, 12,000 reps, z=−1.61 and +1.68),
  not a full independent replication.
- The full repository test suite is incomplete: earlier run 1089 passed, 1
  failed at 1065.9 s then stopped; the failure is the environment-dependent
  manifest test (BMC-047). Not re-run here (no authorisation to modify the test).
- Gate 8 prior-predictive check truncated at Nmax=80; total mass 0.97966, so
  the "Bayes coverage 0.98055" is conditional on that truncated space; this is
  correctly noted in docs/21 but must be declared in any table.

## 2. Required benchmark suite for every new computational route

### 2.1 Exact algebra and pmfs
- Represent rational quantities with `fractions.Fraction` when denominators stay
  manageable (Gate 7/8 exact enumeration); else use high-precision arithmetic
  (`mpmath`, 50 digits) on a grid of at least 20 points including boundary
  values.
- Compare closed-form log-pmf against high-precision evaluation:
  - tolerance `max |log p - log p_ref| ≤ 1e-12` for moderate arguments;
  - tolerance `≤ 1e-9` in extreme tails where `log p < -500`;
  - report actual maximum relative error and worst-case argument.
- Verify normalisation: sum of pmf over full support = 1 within `1e-10`, or
  report tail mass. For integer supports use analytic tail bound/exponent where
  known (e.g. docs/21 slopes `-(a+1)` joint, `-(a+2)` cut).

### 2.2 Quadrature and discrete convolution
- Routes: Gauss–Jacobi for Beta-weight integrals, Gauss–Legendre or adaptive
  `quad` for independent checks, exact summation for discrete mixtures.
- Convergence test: nodes `Nq ∈ {20, 40, 81, 160, 400}` (or adaptive tolerance
  1e-10, 1e-12, 1e-14); report differences for moments, quantiles and coverage.
- For posterior expectations by importance sampling (Track B): report effective
  sample size (ESS), maximum weight, and compare against a deterministic grid on
  at least two test datasets. ESS < 100 invalidates a run.
- Prevent known bugs: clip quadrature nodes to `(0,1)`; never raise NumPy
  integer arrays to large powers; use log-gamma, not direct factorials above
  overflow range.

### 2.3 Complete data-space enumeration
- Report: number of data keys enumerated, total probability (`1 ± 1e-12`),
  probability mass dropped (`P < 1e-13`), and whether improper/undefined states
  exist. Do not condition silently.
- For K=2 or K=3 small-N, count expected combinations before running and confirm
  no keys are skipped; a second independent implementation (different formula
  route, e.g. Beta-integral vs hypergeometric factorisation) must agree exactly
  or within `1e-8` relative.
- For `P(n_k=0)` and `P(a=0)` events, compute analytic probabilities and compare.

### 2.4 Quantiles and intervals
- Fixed convention: equal-tailed interval `[lo,hi]` with
  `lo = min{u: F(u) >= 0.025}`, `hi = min{u: F(u) >= 0.975}`; normalise pmf to
  mass `1` only after checking kept mass is reported.
- Verify quantile agreement across implementations (`searchsorted` vs explicit
  loop) on at least 50 discrete pmfs including boundary cases (`a=0`, `a=n`,
  `b=0`).
- For continuous target intervals by simulation draws: never use fewer than
  4,000 draws per replicate; compare to exact Beta quantiles where available;
  report MCSE of coverage separately from posterior-draw error. Prefer exact
  Beta quantiles for `pbar` and exact discrete convolution for `Rbar`.
- Report empirical interval width and include the boundary rounding (integer
  widths).

### 2.5 Independent recomputation
- Every new coverage table has at least two implementations:
  1. vectorised reference code (NumPy/SciPy);
  2. independent slow code (pure Python loops/exact fractions or a different
     algebraic route).
- Agreement tolerance for coverage: `≤ 1e-9` for exact deterministic, `≤ 2e-4`
  for stored rounded values, or within `1e-4` absolute.
- MC vs exact anchor: |MC − exact| ≤ 3 × MCSE; if not, stop and diagnose before
  using MC anywhere.

### 2.6 Random-number tests
- Seed registry with `SeedSequence`; every replicate stream derived from
  `(experiment_id, arm_id, cell_id, replicate)`. Write the registry to disk.
- Regression test: replay 20 replicates from saved seeds and compare generated
  data checksums bit-for-bit.
- Independence check: first 100,000 uniforms of different arms must pass a
  two-sample KS test at α=0.001; report p-value. If arms are intentionally paired
  (common random numbers), document the pairing and test only against arms that
  should be independent.
- Seed audit finding: Gate 7 seed equals `int(1e4 f)+len(spec)*7+len(mode)`;
  `correct` and `misspec` have equal length 7, so seeds coincide at the same f
  (2054 at f=0.2; 5054 at f=0.5). The frames are therefore paired across
  specification arms. This is not a computational error but is undocumented CRN;
  it must be explicit in any replication.

## 3. Implementation-specific benchmarks

| Component | Benchmark | Pass criterion |
|---|---|---|
| `fp_modular/model.py` | rerun `verify_independent.py` + `test_fp_modular.py` | all V checks pass; 14 tests pass |
| Gate 7 `posterior_coverage.py` | independent implementation with exact Beta quantiles; compare 3000-rep cell to stored within 3 MCSE | any cell differing >3 MCSE is a defect until proven chance |
| Gate 8 `g8_ws_priors_coverage.py` | recompute 3 K=1 cells with independent vectorised code | coverage agreement ≤1e-4 |
| Gate 8 `g8_ws_generalK_exact.py` | re-derive K=2 exact with another route; confirm 3,393 identities | exact equality |
| Gate 8 `g8_ws_independent_checks.py` | extend Nmax until total prior-predictive mass ≥1−1e-8; report Bayes coverage on full space | mass ≥1−1e-8; coverage ≥0.95 |
| New logistic sieve | quadrature/MAP vs MCMC or Gauss–Hermite check; ESS | ESS ≥ 100; SE of posterior means small |
| Interval builder | unit tests on ties, jumps, truncation | exact endpoints match analytic |

## 4. Tolerance table (apply without exception)

| Quantity | Tolerance |
|---|---|
| exact rational identity | 0 (Fractions) |
| closed-form vs high-precision log-pmf | max abs error ≤1e-12 (moderate), ≤1e-9 (tail) |
| normalisation sum | `|sum−1| ≤ 1e-10` or explicit tail report |
| quadrature convergence | change in target quantity ≤1e-8 between successive node sets; else report |
| deterministic exact coverage between implementations | ≤1e-9 absolute |
| stored rounded value vs recomputation | ≤1e-4 absolute |
| MC anchor vs exact | ≤3 MCSE |
| data-space dropped mass | ≤1e-12 reported; if larger, report both covered and excluded mass |
| `P(a=0)`, `P(n_k=0)` analytic vs enumerated | ≤1e-12 relative |

## 5. Failure handling

- Any failed tolerance blocks the corresponding experimental result from
  confirmatory use; report the failure and the failed threshold.
- Numerical fixes are recorded with code diff and rerun; if a previously stored
  value changes, the old file is preserved, the new value is written to a new
  dated file, and the discrepancy is documented (no silent overwrite).
- No "tolerance inflation" to pass a check; if an approximation is only
  accurate to 1e-4, record it and do not use it for exact claims.
- Mutation tests: reintroduce at least four known bugs (wrong Beta update,
  wrong Beta-function argument, dropped FPC prior correction, wrong plug-in
  estimator) into the new code and verify the test suite catches each.

## 6. Reporting checklist for any numerical result

- [ ] Route and code file/commit.
- [ ] Exact vs MC; seed(s) if MC; replicates.
- [ ] Normalisation / kept mass / dropped mass.
- [ ] Quadrature nodes or grid/truncation parameters.
- [ ] Independent implementation and maximum difference.
- [ ] Runtime and environment (Python, NumPy, SciPy, OS).
- [ ] Known limitations or bugs encountered.

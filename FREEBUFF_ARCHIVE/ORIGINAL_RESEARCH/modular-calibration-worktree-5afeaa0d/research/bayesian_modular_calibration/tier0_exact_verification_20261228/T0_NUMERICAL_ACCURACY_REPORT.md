# T0-06 — Numerical Accuracy Audit

Date: 2026-12-29 (Tier 0 run started 2026-12-28). Deterministic; no random
numbers; no Monte Carlo.
Directory: `research/bayesian_modular_calibration/tier0_exact_verification_20261228/`.

## 1. Scope, mathematical specification and tolerances

The audit checks four potential error sources: posterior normalisation,
quadrature convergence, tail/truncation error, and numerical integration error.
All checks are deterministic finite sums or Gauss–Jacobi quadrature.

Mathematical specifications:
- **D-A frequentist** (`t0_coverage_da.py`): fixed `N`, `c~Bin(N,pi)`,
  validation `r~Bin(v,pi)` independent; target `u=N−c`; posterior
  `u | c,r ~ BNB(c; α=a+r, β=b+v−r)` with finite sum truncated at `u≤umax`.
  Exact reference: complete data-space sum with `umax=3000`.
- **D-A Bayes**: prior-predictive over `N` and `u` with table bounds
  `c≤cmax, u≤umax`; posterior integral in `theta` via Gauss–Jacobi quadrature.
- **D-B K1 flat** (`t0_coverage_db.py`): same-frame SRSWOR; flat prior on `N`;
  `theta~Beta(1,1)`; target `U=N−M`; `d=U−(n−a)` has BNB pmf
  `C(b+d,b) B(α+b+1, β+d)/B(α,β)`, `α=1+a`, `β=1+n−a`. Log-normalising
  constant for joint/naive is `Z(α,β0,r)=Σ_{d≥0} C(r+d,r)B(α,β0+d)`.
  Analytic identities (Gauss beta-integral):
  `Z = B(α−r−1,β0)` when `α−r−1>0`, and
  `Σ_{d≥0} C(b+d,b)B(α+b+1,β+d)=B(α,β)`.
  Both identities are checked by independent Gauss–Jacobi quadrature of the
  corresponding beta integral, not by a fixed-D discrete sum.
- **D-B K2** (`t0_coverage_db.py`): Gauss–Jacobi quadrature over each
  `theta_k~Beta(1,1)` with order `nq`; stored reference uses an 81-point
  uniform grid on the posterior mean ±10 posterior sd.
- **D-B proper-prior anchor** (`t0_coverage_db_priors.py`): `N=300,n=60,
  theta=0.5`; priors Poisson(300), Poisson(150), NB(r=2, mean=300),
  NB(r=2, mean=150); flat `theta`; Gauss–Jacobi order `nq=12` and `24`;
  historical `N` grid upper bound `hi` from the prior tail rule.

Declared tolerances (recorded in `results/t0_numerical_accuracy.json`):

| Tolerance key | Value | Meaning |
|---|---|---|
| `normalisation_identity_quadrature_rel_error` | 1e-12 | relative error of Gauss–Jacobi beta-integral normalisation check |
| `k1_bnb_partial_sum_light_tail` | 1e-12 | finite-D partial-sum residual for states without heavy tail |
| `prior_predictive_omitted_mass` | 1e-5 | omitted prior-predictive table mass for D-A Bayes rows |
| `tail_or_truncation_coverage_effect` | 1e-8 | coverage change from `umax=3000` vs `6000`, or proper-prior grid tail fraction |
| `quadrature_coverage_convergence` | 1e-8 | coverage change with quadrature order in D-A Bayes and proper-prior anchor |
| `k2_theta_quadrature_coverage_convergence` | 1e-6 | coverage change from K2 `nq=20` vs `nq=32` |
| K2 stored-value reproduction (T0-02) | 2e-3 | separate stored-grid reproduction tolerance; not an accuracy pass criterion for the exact values |

## 2. Script, command, output, version history

- Script: `scripts/t0_numerical_accuracy.py`.
- Command (from the T0 directory):
  `python -B scripts/t0_numerical_accuracy.py > results/t0_numerical_accuracy_stdout.txt 2>&1`.
- Output: `results/t0_numerical_accuracy.json`,
  `results/t0_numerical_accuracy_stdout.txt` (`"all_pass": true`, `exit=0`).
- **First version outcome (recorded honestly):** the first run of the script
  exited 1. The check `k1_bnb_norm_error` failed because the finite sum to
  `D=300000` for state `(a=0,b=5,n=60)` was 0.998780882, residual 1.219e-3
  (and `(a=1,b=10,n=60)` residual 2.679e-6). The same run showed Gauss `Z`
  finite-sum residual 5.83e-6 for `(a=2,b=10,n=60)`.
- **Diagnosis:** these states have heavy polynomial right tails for the BNB
  pmf (asymptotic term `d^{-(α+1)}`, tail `~D^{-α}`); a fixed-D partial-sum
  tolerance of 1e-12 is not a valid normalisation test for them. The closed
  beta-integral identities are exact for all `α,β>0`. The test was replaced
  by independent Gauss–Jacobi beta-integral identity checks; finite-D partial
  sums remain in the JSON as truncation diagnostics with an explicit
  truncation label. No tolerance was loosened and no result was hidden.
- Final run after this correction: wall time 168.4 s, `all_pass=true`,
  `exit=0`. Sample check values were unchanged between runs. One intermediate
  rerun ended with exit 139 (process crash) before it wrote output; the
  following rerun completed with exit 0, and no result depends on the crashed
  run.

## 3. Numerical output and verdict per check

| Check | Result | Tolerance | Verdict |
|---|---|---|---|
| D-A frequentist truncation `umax=3000` vs `6000`, all 5 rows | max coverage diff 0.0 | 1e-8 | PASS |
| D-A worst posterior-state tail above 3000 (`c=60,r=0,α=2,β=13`) | tail 0.0302094 | reported; not a coverage criterion | see note |
| D-A Bayes omitted table mass (max, `s=0.5,ρ=0.01,v=10,cmax=900`) | 1.6507e-6 | 1e-5 | PASS |
| D-A Bayes Gauss–Jacobi weights, `nq=400`: sum weight err / mean err / second-moment err | 2.22e-16 / 2.28e-15 / 4.72e-16 | — | PASS (machine precision) |
| D-A Bayes coverage order `nq=100` vs `400`, `200` vs `400` | 0.0 / 0.0 all methods | 1e-8 | PASS |
| K1 flat Gauss `Z` beta-integral quadrature (6 states) | max rel err 1.084e-15 | 1e-12 | PASS |
| K1 flat BNB beta-integral quadrature (4 states) | max rel err 9.288e-16 | 1e-12 | PASS |
| K1 flat BNB finite partial sum, light-tail states `a=10,30` | max residual 1.366e-14 | 1e-12 | PASS |
| K1 flat BNB finite partial sum, heavy-tail states `a=0,1` | residuals 1.219e-3, 2.679e-6 at `D=300000`; exactly the truncated tail | diagnostic | truncation-limited; formula exact by identity |
| K1 flat kept data-space mass (5 rows) | min 0.9999999999847; max omitted 1.533e-11 | — | PASS (see stored diff) |
| K1 flat vs stored coverage | max diff 2.331e-15 | machine precision | PASS |
| K2 `nq=20` vs `nq=32` coverage change (3 rows, 4 methods) | 0.0 | 1e-6 | PASS |
| K2 exact vs stored historical grid values | max diff 2.4407e-4 | stored reproduction tolerance 2e-3 | PASS; stored values are quadrature-limited |
| Proper-prior anchor Pois300 `nq=12` vs `24` | 0.0 all methods | 1e-8 | PASS |
| Proper-prior anchor `nq=24` vs stored | max diff 7.77e-16 | — | PASS |
| Proper-prior `N`-grid tail beyond historical `hi` (state n=60,a=30,b=10, 4 priors) | max fraction 1.271e-53 | 1e-8 | PASS |

### 3.1 Details
- D-A frequentist: all rows have coverage difference 0.0 between `umax=3000`
  and `6000`. The worst-state tail above 3000 is 3.02% for `(c=60,r=0)`.
  That state's posterior upper quantile is truncated at 3000, but in the
  fixed-`N` coverage experiment the true value `u=0` is covered in both runs,
  so the coverage difference is 0. **Limitation:** endpoint differences for
  extreme data states were not compared in this run; `umax=3000` can truncate
  an upper endpoint for such states. `results/t0_numerical_accuracy.json`
  records `endpoint_mismatches_3000_vs_6000: null` (not computed).
- D-A Bayes table masses: `(v=10,cmax=300)` 0.9999997377764724 (omitted
  2.622e-7); `(v=40,cmax=300)` 0.9999997377764607 (omitted 2.622e-7);
  `(v=10,cmax=900,s=0.5,ρ=0.01)` 0.9999983493260239 (omitted 1.651e-6).
  Stored masses differ by ≤5.1e-15. Omitted mass below the declared 1e-5
  tolerance.
- Gauss `Z` direct truncation residuals: 5.826e-6 (`a=2,b=10`), 8.845e-8
  (`a=2,b=0`), 9.05e-14 (`a=5,b=20`), 9.14e-16 (`a=10,b=100`), 6.35e-14
  (`a=30,b=10`). These are finite-D tail residuals; quadrature identity
  errors are ≤1.084e-15.
- BNB partial sums to 300000: `(a=0,b=5)` 0.998780882 (residual 1.219e-3,
  truncation-limited); `(a=1,b=10)` 0.999997321 (residual 2.679e-6,
  truncation-limited); `(a=10,b=20)` 1.0000000000000 (residual 1.37e-14);
  `(a=30,b=10)` 1.0000000000000 (residual 8.88e-16). Quadrature identity
  relative errors are 0.0, 0.0, 9.29e-16, 6.95e-16 respectively (200-point
  Gauss–Jacobi).
- K2 quadrature orders 8, 12, 20, 32 gave identical coverage to displayed
  precision for all 3 configurations and all 4 methods (max change 0.0).
  The stored difference max 2.4407e-4 is therefore the historical 81-point
  uniform-grid quadrature error; our `nq=20` values are converged.
- Proper-prior `N` grid upper bounds for state `(n=60,a=30,b=10)`:
  Pois300 707, Pois150 496, NB(r=2,m=300) 6340, NB(r=2,m=150) 3190. Tail
  fractions beyond `hi` are between 0 and 1.27e-53. This tail check covers
  one representative state, not all data states or all 16 non-anchor rows.

## 4. Independent reproduction and error assessment

- The normalisation identities were checked both analytically (Gauss
  beta-integral identity) and numerically with quadrature independent of the
  discrete sums. Quadrature weights reproduce exact beta moments to ≤2.3e-15.
- D-A Bayes order `nq=100` already agrees with `nq=400` to 0.0; K2 order
  `nq=8` already agrees with `nq=32` to 0.0; proper-prior anchor `nq=12`
  agrees with `nq=24` to 0.0. Quadrature error is far below the declared
  tolerances.
- Truncation error: D-A frequentist coverage is unchanged (`umax 3000→6000`);
  D-A Bayes omitted mass ≤1.65e-6; D-B K1 flat kept mass ≥0.9999999999847;
  proper-prior grid tail ≤1.27e-53 for the checked state.
- The first-run failure was a test-design artefact for heavy-tail BNB states.
  It is recorded here and was fixed by a mathematically valid identity test,
  not by relaxing a tolerance. The residual values remain reported.

## 5. Interpretation

- Posterior normalisation and numerical integration are accurate to near
  machine precision for the tested configurations. No material numerical
  error was found in the exact coverage tables.
- Truncation choices used in T0-01/T0-02 are adequate for the reported
  coverage to well below 1e-8, with the stated caveat on D-A extreme-state
  posterior endpoints and the limited tail-state coverage of the proper-prior
  grid check.
- The K2 stored-versus-exact difference (≤2.44e-4) is explained by historical
  quadrature, not by an error in the exact values; our values are converged.

## 6. Verdict

**PASS** for T0-06 after the documented correction of the finite-D BNB test.
Final run: `all_pass=true`, exit 0, wall 168.4 s. The original failing run
(exit 1), the transient exit-139 process crash, and the final passing rerun
are recorded in §2–§3.

## 7. Per-run record

- Mathematical specification: §1.
- Exact input configuration: §1 and §3 (state lists, prior parameters,
  quadrature orders, truncation limits, tolerances).
- Script and command: §2; `scripts/t0_numerical_accuracy.py`;
  `python -B scripts/t0_numerical_accuracy.py > results/t0_numerical_accuracy_stdout.txt 2>&1`.
- Numerical output: §3; `results/t0_numerical_accuracy.json` and stdout log.
- Independent reproduction: beta-integral identities checked by Gauss–Jacobi
  quadrature; moment checks; order-convergence runs; separate T0-01/T0-02
  exact implementations agree with stored values.
- Error assessment: §4.
- Interpretation: §5.
- Pass/fail verdict: **PASS** (§6).

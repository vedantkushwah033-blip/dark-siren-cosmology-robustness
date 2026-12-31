# MISSION T0 — Deterministic Exact Computational Verification: Master Report

Date: 2026-12-28 to 2026-12-29. Tier 0 only. Stop after Tier 0; Tier 1 not started.
Worktree: `modular-calibration-worktree-5afeaa0d` (detached HEAD `5afeaa0d8527a5cebccad83377ff09b6207f1428`).
Research-only directory: `research/bayesian_modular_calibration/tier0_exact_verification_20261228/`.

This master report is the controlling statement for Tier 0. It does not edit
prior accepted audit deliverables 35–45.

## 0. Pre-execution verification and preservation plan

- The main clone `dark-siren-cosmology-robustness` was on branch `main` at
  `c0b2e83fdee072a5a26c56985d3b50d2c47e4069`, clean. No branch was created,
  checked out, merged, rebased, or pushed. All T0 work is in the detached
  worktree `modular-calibration-worktree-5afeaa0d` and only as new untracked
  files under the two research-only audit directories.
- Before T0 execution the worktree had detached HEAD `5afeaa0d8527a5...` and
  the prior audit directory `computational_audit_20261228/` was untracked. T0
  added only `tier0_exact_verification_20261228/`; no historical file or prior
  audit deliverable was overwritten or modified. The manifest script verifies
  all hashes from the prior audit `MANIFEST_SHA256.csv` (historical evidence
  and prior-audit files); see `results/t0_environment.json` and
  `T0_REPRODUCIBILITY_MANIFEST.csv`.
- Restrictions followed: no Monte Carlo, no random numbers, no large
  simulation; deterministic finite sums/quadrature only; read-only historical
  inputs; no commit or push; no silent change to any DGP.
- Exact DGP definitions and track applicability are in
  `T0_LIKELIHOOD_RECONSTRUCTION.md`. Numerical conventions are in
  `T0_NUMERICAL_ACCURACY_REPORT.md`. The 0.9669 decision is in
  `T0_9669_PROVENANCE_AUDIT.md`.
- Environment: Python 3.15.2, numpy 2.5.4, scipy 1.18.1, matplotlib 3.11.2 on
  Windows (Git Bash); no RNG was seeded or used.

## 1. Summary of verdicts

| Task | Scope | Verdict |
|---|---|---|
| T0-01 | D-A exact coverage, 5 frequentist + 3 Bayes prior-predictive rows | **PASS** (max diff vs stored ≤5.1e-15) |
| T0-02 | D-B exact same-frame SRSWOR coverage: K1 flat (5), boundary (5), K2 (3), proper-prior anchor (4 priors) | **PASS** (flat ≤2.33e-15; boundary rounding ≤4.78e-5; K2 ≤2.44e-4; anchor ≤1.22e-15) |
| T0-03 | Matched first-order formulas vs exact coverage | **COMPLETED**; formulas and gaps reported; no Gate 7 formula applied to Gate 8 target |
| T0-04 | Likelihoods A/B/C and K-strata factorisation | **PASS** (exact rational equality, diff 0) |
| T0-05 | Recover 0.9669 or withdraw | **WITHDRAWN: unsourced from modular-calibration corpus** |
| T0-06 | Normalisation, quadrature, truncation, integration error | **PASS** (all checks true after correction of a finite-D test artefact; §7) |

Result files: `T0_EXACT_COVERAGE_RESULTS.csv` (87 rows × 20 columns),
`results/t0_coverage_da.json`, `results/t0_coverage_db.json`,
`results/t0_coverage_db_priors.json`, `results/t0_likelihood_verification.json`,
`results/t0_9669_audit.json`, `results/t0_numerical_accuracy.json`,
`results/t0_environment.json`, and stdout logs listed in the manifest.

## 2. T0-01 — D-A independent-validation exact coverage

### Mathematical specification
- DGP D-A: fixed `N`; `c | pi ~ Bin(N,pi)`; validation `r | pi ~ Bin(v,pi)`
  independent of `c`; estimand `u = N − c` (realised unseen total).
- Priors: `pi ~ Beta(a,b)`; for Bayes rows
  `N | lambda ~ Poisson(lambda)`, `lambda ~ Gamma(shape s, rate rho)`.
  The frequentist rows use a scale-invariant prior (s=rho=0; requires c≥1)
  and `Beta(2,3)` for `pi`.
- Methods: `joint` (full posterior given c,r); `cut` (`pi` posterior from
  validation only, then predict `c`); `plugin` (`pi` fixed at posterior mean
  `(a+r)/(a+b+v)`).
- Equal-tailed 95% integer intervals from the posterior pmf. Coverage is the
  exact sum over the complete data space `(c,r)`; `c=0` has no scale-invariant
  posterior and is counted as a miss in the frequentist table (probability
  recorded; e.g. 5.08e-10 at N=60, pi=0.3 and 1.33e-24 at pi=0.6). No random
  numbers.

### Exact input configuration
- Frequentist rows: `N∈{60,200}`, `pi∈{0.3,0.6}`, `v∈{10,40}`:
  (60,0.3,10), (60,0.3,40), (60,0.6,10), (60,0.6,40), (200,0.3,40);
  `Beta(2,3)`, `umax=3000`, complete data space.
- Bayes rows: `(v=10, cmax=300, s=2, rho=0.05)`,
  `(v=40, cmax=300, s=2, rho=0.05)`, `(v=10, cmax=900, s=0.5, rho=0.01)`;
  `(a,b)=(2,3)`; prior-predictive over N.

### Script, command, output
- Script: `scripts/t0_coverage_da.py`.
- Command: `python scripts/t0_coverage_da.py`.
- Output: `results/t0_coverage_da.json`,
  `results/t0_coverage_da_stdout.txt` (`ALL_PASS True`, exit 0).

### Numerical output
Frequentist rows (exact reproduction, cut / plug-in):

| N | pi | v | cut exact | cut stored | plug-in exact | plug-in stored |
|---|---|---|---|---|---|---|
| 60 | 0.3 | 10 | 0.9729122666351436 | 0.9729122666351434 | 0.6846526921391280 | 0.6846526921391278 |
| 60 | 0.3 | 40 | 0.9533283442824964 | 0.9533283442824962 | 0.8122703201895825 | 0.8122703201895823 |
| 60 | 0.6 | 10 | 0.9628187479075161 | 0.9628187479075162 | 0.6744786468906586 | 0.6744786468906587 |
| 60 | 0.6 | 40 | 0.9558369793032789 | 0.9558369793032788 | 0.8255472436331484 | 0.8255472436331485 |
| 200 | 0.3 | 40 | 0.9576801379667034 | 0.9576801379667029 | 0.6228330700848881 | 0.6228330700848878 |

Max absolute difference vs stored: **4.5e-16** (N=200 cut). Bayes rows
(exact / stored, joint / cut / plug-in):
- v=10, cmax=300: `0.9594614890589291 / 0.9582248979067994 / 0.7562197123139507`
  (stored `0.9594614890589287 / 0.9582248979067993 / 0.7562197123139506`);
  table mass `0.9999997377764724`; max diff 4.44e-16; wall 3.8 s.
- v=40, cmax=300: `0.9594697113727825 / 0.9590079947985601 / 0.8770581014990324`
  (stored `0.9594697113727823 / 0.9590079947985599 / 0.8770581014990321`);
  table mass `0.9999997377764607`; max diff 3.33e-16; wall 13.76 s.
- v=10, cmax=900, s=0.5, rho=0.01:
  `0.9646354243092395 / 0.9644808028509796 / 0.7668769629200077`
  (identical stored); table mass `0.9999983493260239`; max diff 0; wall 53.22 s.

### Independent reproduction
- Two independent computational routes for every frequentist row:
  route A uses closed-form log-pmf via `gammaln`/`betaln`; route B uses a pmf
  recurrence from the `u=0` value using only factorials/products.
- Route A vs route B: max absolute coverage difference **0.0**; pmf maximum
  relative differences 2.5e-11 to 3.0e-11; 0 endpoint mismatches.
- Bayes rows were recomputed independently in `t0_numerical_accuracy.py` only
  for quadrature convergence and here by direct prior-predictive summation;
  the table mass deficit is <2.2e-6 (see T0-06).
- Stored reference: `verification/exact_calibration_results.json`.

### Error assessment, interpretation, verdict
- Rounding/implementation error is at double-precision level (≤5.1e-15).
  Truncation `umax=3000` has negligible effect (T0-06).
- D-A exact cut and plug-in values are reproduced; plug-in undercoverage is
  genuine (about 0.62–0.83), and cut is near nominal for these rows.
- **Verdict: PASS** for T0-01.

## 3. T0-02 — D-B same-frame SRSWOR exact coverage

### Mathematical specification
- DGP D-B (Gate 8 K=1): fixed `N`; `S` is SRSWOR of size `n` independent of
  retention `R_i ~ Bern(theta)`; `a=|S∩C|`, `b=|C\S|`, `M=a+b`; target
  `U=N−M` (realised). Flat prior `pi(N)=1` on `N≥n+b` (improper); `theta~Beta(1,1)`.
- Procedures: `cut` (`theta | a ~ Beta(1+a,1+n−a)`, `d=U−(n−a) ~ BNB(b+1; 1+a,
  1+n−a)`); `joint` (`p(N|a,b) ∝ C(N−n,b) B(M+1,N−M+1)`); `naive`
  (`p(N|a,b) ∝ C(N,M) B(a+M+1,n−a+N−M+1)`); `plug`
  (`theta_hat=(a+1)/(n+2)`, `d ~ NB(b+1,theta_hat)`).
- Equal-tailed 95% integer intervals. Complete data space summation; for flat
  joint/naive `a=0` is improper: primary table counts `a=0` as a miss, and the
  "as cover" bound is also stored in the JSON. Kept mass ≥0.99999999998.
- K=2 boundary/allocation: same D-B with two strata, `theta_k~Beta(1,1)`,
  Gauss–Jacobi quadrature over each `theta_k`, `nq=20`; procedures coherent,
  cutA, cutB, cutC.
- Proper-prior anchor (Gate 8 prior sensitivity, docs/21): `N=300,n=60,
  theta=0.5`, flat `theta`, priors Poisson(300), Poisson(150), NB(r=2, mean=300),
  NB(r=2, mean=150), all four procedures; complete data space.

### Exact input configuration
- K1 flat rows: (N,n,theta) = (300,60,0.5), (300,30,0.5), (300,60,0.1),
  (300,60,0.05), (100,90,0.5). `PTHR=1e-13` for data-space retention.
- Boundary rows: (300,270,0.5), (300,60,0.9), (300,60,0.1),
  (100,90,0.5), (500,25,0.5). For theta=0.1 the table also computes
  conditional `a≥3`; marginal is primary (docs/21 correction); excluded mass
  `a<3` = 0.0530450818.
- K2 rows: stored keys `Nt18_N110_n8_th(0.6,0.3)`, `Nt18_N110_n12_th(0.6,0.3)`,
  `Nt18_N110_n8_th(0.5,0.5)`; `nq=20`; tolerance 2e-3.
- Proper-prior anchor: 4 priors × 4 procedures at (300,60,0.5); 4 rows of the
  stored `exact_coverage_K1.N300_n60_th0.5_*` family. The other 16 proper-prior
  sensitivity rows are **not** independently recomputed in Tier 0 (runtime:
  NB m300 1485 s, NB m150 120 s, Pois300 24.3 s, Pois150 7.48 s for the anchor
  alone); this is a stated Tier 0 scope limit.

### Scripts, commands, outputs
- `scripts/t0_coverage_db.py`: `python scripts/t0_coverage_db.py` →
  `results/t0_coverage_db.json`, `results/t0_coverage_db_stdout.txt`
  (`MAXDIFF ... ALL_PASS True`, exit 0).
- `scripts/t0_coverage_db_priors.py`: `python scripts/t0_coverage_db_priors.py`
  → `results/t0_coverage_db_priors.json` (anchor rows, merge mode across
  filtered invocations, exit 0).
- `scripts/t0_build_csv.py`: `python scripts/t0_build_csv.py` →
  `T0_EXACT_COVERAGE_RESULTS.csv` (87 rows, 20 columns).

### Numerical output
K1 flat exact coverage (cut / joint / naive / plug-in; all flat-prior `a=0` as
miss):

| N | n | theta | cut | joint | naive | plug-in | max diff vs stored |
|---|---|---|---|---|---|---|---|
| 300 | 60 | 0.5 | 0.9533467814659747 | 0.9480909496658877 | 0.9822974791423160 | 0.6381364243633626 | 1.11e-15 |
| 300 | 30 | 0.5 | 0.9528798216395450 | 0.9453358765422273 | 0.9657535316192881 | 0.4933908284048266 | 3.89e-16 |
| 300 | 60 | 0.1 | 0.9531267561692006 | 0.9358624626088150 | 0.9706336198975435 | 0.6316643429473299 | 2.33e-15 |
| 300 | 60 | 0.05 | 0.9551612048214435 | 0.9185649465443176 | 0.9434513677543463 | 0.6466103564693684 | 2.00e-15 |
| 100 | 90 | 0.5 | 0.9668004069875875 | 0.9643521746297190 | 1.0000000000000000 | 0.9564584017608668 | 2.22e-16 |

Boundary rows exact (stored values rounded to 4 decimals; max absolute diff
4.78e-5):

| N | n | theta | cut | joint | naive | plug-in |
|---|---|---|---|---|---|---|
| 300 | 270 | 0.5 | 0.959529558790764 | 0.958061660291899 | 1.000000000000000 | 0.947678371769436 |
| 300 | 60 | 0.9 | 0.956503014167882 | 0.953661993180790 | 0.985179008222966 | 0.651103763194565 |
| 300 | 60 | 0.1 | 0.967043586252159 | 0.972034124409179 | 0.994532040373226 | 0.631664342947330 |
| 100 | 90 | 0.5 | 0.966800406987588 | 0.964352174629719 | 1.000000000000000 | 0.956458401760867 |
| 500 | 25 | 0.5 | 0.952911863848422 | 0.943567420905628 | 0.954793719142898 | 0.362763514110515 |

At (300,60,0.1) conditional on `a≥3`: cut 0.9670435863, joint 0.9720341244,
naive 0.9945320404, marginal plug-in 0.6316643429; conditional plug-in
0.6621572126; excluded `a<3` mass 0.0530450818. The conditional values are a
sensitivity analysis only, not overall coverage (docs/21 correction).

K2 rows (ours vs stored, differences):
- `Nt18_N110_n8_th(0.6,0.3)`: coherent 0.976687397918 (stored 0.976687397918,
  diff 1.1e-16), cutB 0.979948812241 (stored 0.979704740795, diff **2.44e-4**),
  cutC 0.982275769939 (stored 0.982248456700, diff 2.73e-5), cutA
  0.946386946387 (diff 0).
- `Nt18_N110_n12_th(0.6,0.3)`: coherent 0.988121394081, cutB 0.989652694168,
  cutC 0.992987594267 (stored 0.992986916044, diff 6.8e-7), cutA
  0.957013574661; all other diffs ≤2.2e-16.
- `Nt18_N110_n8_th(0.5,0.5)`: coherent 0.979748634312, cutB 0.981252054033
  (stored 0.981024898304, diff 2.27e-4), cutC 0.982663860257 (stored
  0.982436265156, diff 2.28e-4), cutA 0.946386946387 (diff 0).
All within the declared 2e-3 quadrature tolerance; T0-06 confirms convergence
of cutB/cutC.

Proper-prior anchor exact (cut / joint / naive / plug-in; max diff ≤1.22e-15):
- `pois300`: `0.968146138473 / 0.999982587721 / 0.999999984269 / 0.781212599715`
- `pois150`: `0.000288193113 / 0.0 / 0.0 / 4.25865796783e-05`
- `nb_r2_m300`: `0.9534855187 / 0.9538340845 / 0.9870561185 / 0.6347869243`
- `nb_r2_m150`: `0.9532783694 / 0.9549249988 / 0.9834596372 / 0.6372931132`

### Independent reproduction
- `t0_coverage_db.py` does not import Gate 8 code; it re-derives the D-B
  posterior and sums over the complete data space using independent code.
  Stored reference: `gate8/g8_ws_priors_coverage_results.json`,
  `gate8/g8_ws_generalK_exact_results.json`,
  `gate8/g8_boundary_and_identifiability_results.json`.
- K2 uses independent Gauss–Jacobi θ quadrature; the historical stored K2
  values used a different quadrature grid, explaining the ≤2.44e-4 differences.
- Proper-prior anchor engine was validated against stored flat table (≤2.3e-15)
  and four proper-prior rows.

### Error assessment, interpretation, verdict
- Flat K1 reproduction is exact to machine precision. Boundary differences are
  exactly the 4-decimal rounding of stored values. K2 differences are
  quadrature error and are within the declared tolerance and resolved by T0-06.
- Interpretation: cut coverage is near nominal (0.95–0.97) for these rows,
  joint/naive show design-dependent over/undercoverage, and marginal plug-in
  coverage is far below nominal; flat-prior improper `a=0` handling is explicit.
- **Verdict: PASS** for the stated Tier 0 scope (with the 16 remaining
  proper-prior sensitivity rows honestly not recomputed).

## 4. T0-03 — Matched first-order asymptotic comparisons

### Mathematical specification and matching rules
- D-A plug-in: first-order prediction
  `2Φ(1.96√(W/V))−1` with `W = E[Var_plugin(u|c,r)]` and
  `V = Var(E_plugin[u|c,r] − u)` computed under the same D-A DGP and estimand
  `u=N−c`; matching `Beta(2,3)` and scale-invariant N. The exact coverage is
  the T0-01 value.
- D-A cut: same `2Φ(1.96√(W/V))−1` with cut posterior variance and MSE of the
  cut posterior mean, restricted to states with finite variance (`α>2`);
  states with `r=0` (posterior `α=2`, infinite variance) have probability
  0.0282475 (N=60,pi=0.3,v=10), 6.37e-7 (v=40), 1.05e-4 (N=60,pi=0.6,v=10),
  1.21e-16 (v=40), 6.37e-7 (N=200). The formula is therefore an approximate
  finite-variance comparison, not a valid unconditional first-order limit.
- D-B K1 flat plug-in: documented Gate 8 first-order formula
  `2Φ(1.96√f)−1` with `f=(N−n)/N`, same D-B DGP and unknown-N target `U`.
- D-B cut: no derived matched closed-form asymptotic formula for this unknown-N
  target exists in Tier 0; the only comparison shown is the nominal 0.95
  benchmark, labeled as such. Joint/naive and K2 have no matched first-order
  formula here.
- Gate 7 linear-target formulas are for a different estimand and are **not**
  applied to Gate 8 U coverage.

### Exact input configuration and output
Script/command: `scripts/t0_coverage_db.py` and `scripts/t0_coverage_da.py`;
results in `results/t0_coverage_da.json` (`first_order`) and
`results/t0_coverage_db.json` (`first_order_plugin_formula`,
`first_order_plugin_diff`); all rows in `T0_EXACT_COVERAGE_RESULTS.csv`.

D-A plug-in (exact, formula, exact−formula):

| N, pi, v | exact | first-order | exact − first-order |
|---|---|---|---|
| 60, 0.3, 10 | 0.6846527 | 0.7000534 | −0.0154007 |
| 60, 0.3, 40 | 0.8122703 | 0.8067716 | +0.0054987 |
| 60, 0.6, 10 | 0.6744786 | 0.5875735 | +0.0869052 |
| 60, 0.6, 40 | 0.8255472 | 0.7944629 | +0.0310844 |
| 200, 0.3, 40 | 0.6228331 | 0.6058442 | +0.0169889 |

D-A cut (finite-variance formula, exact−formula): (60,0.3,10) exact
0.9729123 vs 0.9996162 (−0.0267039); (60,0.3,40) 0.9533283 vs 0.9690767
(−0.0157484); (60,0.6,10) 0.9628187 vs 0.9748444 (−0.0120257); (60,0.6,40)
0.9558370 vs 0.9531266 (+0.0027104); (200,0.3,40) 0.9576801 vs 0.9681962
(−0.0105160).

D-B K1 flat plug-in (exact, `2Φ(1.96√f)−1`, exact−formula): (300,60,0.5)
0.6381364 vs 0.6192627 (+0.0188737); (300,30,0.5) 0.4933908 vs 0.4646148
(+0.0287761); (300,60,0.1) 0.6316643 vs 0.6192627 (+0.0124016); (300,60,0.05)
0.6466104 vs 0.6192627 (+0.0273476); (100,90,0.5) 0.9564584 vs 0.9370323
(+0.0194261). Boundary rows: (300,270,0.5) 0.9476784 vs 0.9370323
(+0.0106461); (300,60,0.9) 0.6511038 vs 0.6192627 (+0.0317325); (100,90,0.5)
same as above; (500,25,0.5) 0.3627635 vs formula for f=0.05 (+0.0243 approx).

### Error assessment, interpretation, verdict
- D-A plug-in first-order formula does not capture the strong finite-sample
  skew at small `v` (largest gap +0.0869 at N=60,pi=0.6,v=10); the formula is
  a rough Gaussian approximation, not an exact predictor. D-A cut has
  posterior variance larger than MSE (`W/V>1` on these rows), so the
  Gaussian formula overpredicts coverage; the exact cut coverage is lower.
  The `r=0` infinite-variance states mean no unconditional first-order formula
  applies without conditioning; that probability is reported.
- D-B K1 flat plug-in formula systematically underpredicts exact plug-in
  coverage by about 0.012–0.032; the direction is consistent across rows, with
  finite-sample discreteness and the `Beta(1,1)` prior integration not captured
  by the leading-order formula. Cut coverage is compared only to nominal 0.95
  as a benchmark; no derived matched formula is claimed.
- **Verdict: COMPLETED**; all comparisons use matching DGP and estimand;
  comparisons with no matched formula are labeled as benchmarks or omitted.

## 5. T0-04 — Likelihood reconstruction

Full record: `T0_LIKELIHOOD_RECONSTRUCTION.md`.
- **D-A independent validation**: `L=Bin(c;N,pi)Bin(r;v,pi)`, integer exact
  test N=6,v=3,pi=2/5 passed (Cov=0).
- **D-C disjoint SRSWOR** (`validation_design.py`): after removing validation
  S from the analysis catalogue, `a~Bin(n,theta)` and `b~Bin(N−n,theta)`
  independent given theta; exact enumeration N=5,n=2,theta=2/5 over 12 keys,
  max difference 0.
- **D-B same-frame conditional hypergeometric** (Gate 7/8):
  `Bin(M;N,theta)Hyp(a;N,M,n) = Bin(a;n,theta)Bin(b;N−n,theta)`; exact
  enumeration N=5,n=2,theta=2/5, 12 keys, difference 0, covariance and variance
  both 12/25 = n theta(1−theta). K=3 strata Ns=(2,2,1), n=3,
  theta=(2/5,3/5,1/2), 116 keys, total 1, brute force equals `D·G1·G2` exactly.
- Track mapping: Track A/docs/02 → D-A; Gate 7/8 → D-B with conditional
  hypergeometric overlap; `validation_design.py`/frequentist benchmark → D-C
  disjoint; Track B docs/11 separately seeded validation frame → D-D, not
  A/B/C, and not a cut posterior (BMC-024).
- Script `scripts/t0_likelihoods.py`; command `python scripts/t0_likelihoods.py`;
  outputs `results/t0_likelihood_verification.json`,
  `results/t0_likelihoods_stdout.txt`. **Verdict: PASS** (exact; error 0).

## 6. T0-05 — 0.9669 provenance

Full record: `T0_9669_PROVENANCE_AUDIT.md`.
- Script `scripts/t0_9669_audit.py`; command `python scripts/t0_9669_audit.py`;
  outputs `results/t0_9669_audit.json`, `results/t0_9669_audit_stdout.txt`,
  `results/t0_9669_git_history.txt` (Git history commands and responses).
- Literal `0.9669` hits: 16 lines in workspace, all in the prior audit (14) or
  this T0 folder (2); **0** in historical modular-calibration files outside
  audit folders. Modular path Git history: 0 commits. Whole-repo pickaxe hits
  are only Paper 1/FPC/Paper 2 archives: `a436c7a3:research/fpc_replication_A/
  results_A2_seed20261210/cells.csv` row 17 `fixE1_HC3_95=0.9669249999999998`
  and row 36 `ratio_HC3=0.9669704053468569`; neither row contains 0.6745 and
  neither is modular cut coverage.
- Nearest modular candidates: flat D-B (100,90,0.5) cut 0.9668004070 (plug-in
  0.9564584); flat D-B (300,60,0.1) marginal cut 0.9531267562 (plug-in
  0.6316643); conditional `a≥3` at (300,60,0.1) cut 0.9670435863 (joint
  0.9720341, naive 0.9945320; plug-in marginal 0.6316643). None has cut
  0.9669 and the only row with plug-in 0.6745 is D-A (60,0.6,10) with cut
  0.9628187. Conditional 0.9670436 must not be reported as marginal coverage.
- **Verdict: provenance audit complete; 0.9669 formally WITHDRAWN as unsourced.**
  A claimant must supply script, DGP, prior, estimand, conditioning and output
  to reinstate it.

## 7. T0-06 — Numerical accuracy

Full record: `T0_NUMERICAL_ACCURACY_REPORT.md`.
Script `scripts/t0_numerical_accuracy.py`; command
`python scripts/t0_numerical_accuracy.py`; outputs
`results/t0_numerical_accuracy.json`, `results/t0_numerical_accuracy_stdout.txt`.
- Final run: `all_pass=true`, exit 0, wall 168.4 s; results in
  `results/t0_numerical_accuracy.json`. Declared tolerances: beta-identity
  quadrature rel error 1e-12; light-tail partial sum 1e-12; D-A Bayes omitted
  table mass 1e-5; coverage truncation/quadrature effect 1e-8; K2 order
  convergence 1e-6; K2 stored reproduction tolerance 2e-3.
- D-A frequentist `umax=3000` vs `6000`: coverage diff 0.0 on all rows.
  Worst posterior-state tail above 3000 is 3.02% at `(c=60,r=0)`; this state
  still covers true `u=0` in both runs, but extreme-state endpoints were not
  compared (recorded as not computed). D-A Bayes omitted table mass ≤1.651e-6;
  Gauss–Jacobi weight errors ≤2.3e-15; order `nq=100/200/400` coverage diff 0.0.
- D-B K1 flat: Gauss `Z` beta-identity quadrature max rel error 1.084e-15;
  BNB beta-identity quadrature max rel error 9.288e-16; light-tail finite-sum
  residual ≤1.37e-14; heavy-tail states `(a=0,b=5)` and `(a=1,b=10)` have
  finite-D residuals 1.219e-3 and 2.679e-6 at `D=300000`, which are truncated
  tails (the first version of the script failed its fixed-D tolerance test for
  this reason; the valid beta-identity test replaced it). Kept data-space mass
  ≥0.9999999999847; stored diff ≤2.331e-15.
- D-B K2: coverage change `nq=20` vs `nq=32` is 0.0; max diff vs stored is
  2.4407e-4 (historical 81-point grid error), within the 2e-3 stored
  reproduction tolerance. Proper-prior Pois300 anchor `nq=12` vs `24` diff
  0.0; `nq=24` vs stored ≤7.77e-16; grid tail fraction ≤1.27e-53 for the
  checked state. The first accuracy run exited 1 on the ill-posed finite-D
  BNB test; one intermediate rerun crashed with exit 139 before writing
  output; the next rerun exited 0. Full details:
  `T0_NUMERICAL_ACCURACY_REPORT.md`.

## 8. Blockers and stopping point

- Tier 0 is complete. Tier 1 has not been started and must not start without
  explicit authorisation.
- Open limits: the 16 remaining proper-prior sensitivity rows are not
  independently recomputed; missing Kilo theorem files (17–25), Claude
  literature files (29–33), owner decisions D1–D7/C1–C9 remain open; 0.9669 is
  withdrawn; whole-repo Git `-G` was not repeated after timing out, and the
  history evidence is path-limited `-S` search.
- No historical file was modified; no commit, push, merge, rebase or branch
  operation was performed.

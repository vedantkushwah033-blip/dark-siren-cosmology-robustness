# Three-Paper Final Reproducibility Report

Date: 2026-12-29. Purpose: record the exact reproducibility package, commands, parameters, random seeds, failure accounting, independent checks and limits. This report covers the new computations completed in the mission preserved under `research_materials/`. It does not claim that the missing original Paper 3 files were recovered.

## 1. Environment and preservation baseline

- Operating system: Windows, commands run in Git Bash/POSIX syntax.
- Python: `3.15.2`; NumPy `2.5.4`; SciPy `1.18.1`; Matplotlib `3.11.2`.
- Working directory for final package: `three-paper-final-completion_20261229/`.
- Existing work was copied into this new directory. No old manuscript, code, dataset or output was overwritten. No branch switch, commit, push, merge or rebase was performed.
- Git state at the start of the finalisation pass is recorded in `PREFLIGHT_GIT_STATUS.txt`; the main repository and two detached worktrees retain their previous HEADs and dirty/untracked final-output state. The root folder itself is not a Git repository; the actual repositories are subdirectories.
- The final preservation hash audit is `FINAL_HASHES.txt`. It records SHA-256 hashes of the final deliverables and research materials.

## 2. Inputs and output layout

```text
three-paper-final-completion_20261229/
  P1_FINAL_COMPLETION_AND_CONTRIBUTION_ASSESSMENT.md
  P2_FINAL_COMPLETION_AND_CONTRIBUTION_ASSESSMENT.md
  P3_FINAL_COMPLETION_AND_CONTRIBUTION_ASSESSMENT.md
  THREE_PAPER_FINAL_*.md / .csv
  research_materials/code/       # copied mission scripts plus plotting script
  research_materials/results/    # copied raw CSV/JSON/stdout/meta outputs
  research_materials/fulltexts/  # downloaded prior-art PDFs/texts and SDSS probe
  figures/                       # final plots generated from preserved results
```

The copied scripts that use the Paper 1 core now resolve the project root three levels above `research_materials/code/`, so they can run from the new package. Other new scripts read and write only the adjacent `research_materials/results/` directory.

## 3. Reproducible experiments and parameters

### 3.1 Paper 1 small-catalogue scan

- Script: `research_materials/code/paper1_smallN.py`.
- Outputs: `paper1_smallN_summary.csv`, `paper1_smallN_meta.json`, `paper1_smallN_stdout.txt`.
- Design: `H0=70`, relative distance error `s_rel=0.15`, `K=32` equal-probability quadrature bins, inclusion probability `pi=0.4`, fixed-quota parent bins, `N_p = 160, 240, 320, 400, 480, 600, 800, 1600`, `R=1000`.
- Seed: `2026122931`; one derived NumPy generator per catalogue size (`seed + index`).
- Estimand: pseudo-true `H*(q_hat)` of the binned weighted likelihood; record bias, Monte Carlo standard error, empty-bin probability and `N_p * Var`.
- Failure accounting: runs with fewer than two selected galaxies or a non-finite root are counted in `n_fail` and retained in the table. The final summary reports no hidden discard.

### 3.2 Paper 1 parent-allocation counter-test

- Script: `research_materials/code/paper1_parent_allocation.py`.
- Outputs: `paper1_parent_allocation.csv`, `paper1_parent_allocation_meta.json`, `paper1_parent_allocation_stdout.txt`.
- Design: same `H0`, `s_rel`, `K`, `pi`; `N_p = 160, 240, 320, 400, 480, 600`; fixed-quota versus multinomial random parent bins; `R=400`.
- Seed: `2026122935`; deterministic per-size/per-allocation streams.
- Estimand: `H*(q_hat)` bias and MCSE. Non-finite roots are skipped only in the conditional mean and reduce `n_ok`; the `n_ok` column records the count.

### 3.3 Paper 1 clustered-design recheck

- Script: `research_materials/code/paper1_cluster_recheck.py`.
- Outputs: `paper1_cluster_recheck.csv`, `paper1_cluster_recheck_meta.json`, `paper1_cluster_recheck_stdout.txt`.
- Design: 128 clusters, 64 selected without replacement, `pi=0.5`, `n_e=500`; cluster sizes `m=4` with `R=600, B=50`; `m=2` and `m=8` with `R=300, B=30`.
- Seeds: `2026122932`, `2026122942`, `2026122952`.
- Methods: diagonal Bernoulli, whole-block estimated `phi`, whole-block oracle `phi` (benchmark only), delete-one-cluster jackknife, FPC-scaled cluster bootstrap, raw cluster bootstrap.
- Failure accounting: `n_primary_ok`, `primary_fail_rate`, `n_method_fail`, `method_fail_rate`, and unconditional/conditional coverage are stored. Observed primary and resampling failure rates are `0.000` in all three configurations.

### 3.4 Paper 2 exact count-model checks

- Script: `research_materials/code/paper2_count_exact.py`.
- Outputs: `paper2_count_exact.json`, `paper2_count_exact_stdout.txt`.
- Deterministic; no random numbers.
- D-A scan: `N=200`, `pi=0.3`, `Beta(2,3)` prior, `v=5,10,20,40,80`, `umax=1200`.
- Proper-prior anchors: `a=2, b=3, s=2, rho=0.05`, `v=10,40`, `cmax=umax=300`, 200-point Jacobi quadrature per validation success count.
- Gaussian misspecification cells: `(nv,ne) = (30,30), (100,100), (300,100), (300,300)`, true means `mu_v=0.4`, `mu_e=1.2`, `theta0=h0=0`, `a=1`.
- D-B exact anchors are carried from Tier 0 as cross-design values; they are not a new independent run in this script.

### 3.5 Paper 2 four-cell logistic posterior comparison

- Script: `research_materials/code/paper2_logistic_quadrature.py`.
- Outputs: `paper2_logistic_quadrature.json`, `paper2_logistic_quadrature_stdout.txt`.
- Design: `n=300`, `x~N(0,1)`, prior `N(0,2.5^2)`. Truth degree 1 has coefficients `(-0.4,0.9)`; truth degree 2 adds quadratic coefficient `0.6`. Working degree is 1 or 2. Four cells = truth degree crossed with working degree.
- Seed: `2026122933`; derived streams for MCMC, SMC and bridge.
- Methods: Laplace; Laplace-centred Gauss–Hermite (40 nodes in 1D, 400 in 2D); dense grid (161 points in 1D, `101 x 101` in 2D); random-walk MCMC (`25,000` kept draws, `5,000` burn-in); tempered SMC (`2,000` particles, 10 moves); bridge sampling (`30,000` proposal and `30,000` posterior draws); Laplace importance sampling (`30,000` draws).
- Validation-size scan: independent datasets at `n_v=20,50,100,200,500,1000`, truth degree 1 / working degree 2; posterior SD from the Laplace Hessian.

### 3.6 Paper 3 independent pseudo-target check

- Script: `research_materials/code/paper3_independent_pseudo.py`.
- Outputs: `paper3_independent_pseudo.json`, `paper3_independent_pseudo.csv`, `paper3_independent_pseudo_stdout.txt`.
- Deterministic; no random numbers.
- Grid: `4001` redshift points on `[0.01,0.40]`; `1200` distance points on `[250,3000]`; direct bounded scalar maximisation of the expected log-likelihood for scenarios S0–S5.
- Does not import the prior Paper 3 audit code. The audit targets compared in the report are the published values in the preserved audit report, not new outputs from this script.

### 3.7 Paper 3 continuous weak-overlap study

- Script: `research_materials/code/paper3_weak_overlap_continuous.py`.
- Outputs: `paper3_weak_overlap_continuous.csv`, `paper3_weak_overlap_continuous.json`, `paper3_weak_overlap_continuous_stdout.txt`.
- Design: `X~Uniform(0,1)`, `pi(x)=x^alpha`, `m(x)=1+10x`, true parent mean `6`, `K=20` saturation bins, validation and catalogue sizes `1600`, `R=1000`, `alpha = 0.25, 0.5, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5, 2.0`.
- Seed: `2026122934`; one stream per alpha (`seed + 1000 * index`).
- Failure accounting: every failed estimated-weight replication contributes to `p_fail_est`; conditional estimated-weight RMSE uses only successful runs and is labelled conditional. Known-weight HT/Hájek and ESS use all replications.

### 3.8 Figures

- Script: `research_materials/code/make_final_figures.py`.
- Outputs: `figures/p1_cluster_calibration.png`, `p2_exact_count_coverage.png`, `p2_logistic_convergence.png`, `p3_weak_overlap_continuous.png`.
- The script only reads the copied CSV/JSON outputs. It does not rerun simulations.

## 4. Reproduce the checks

From `three-paper-final-completion_20261229/` in Git Bash:

```bash
python -B research_materials/code/paper2_count_exact.py
python -B research_materials/code/paper2_logistic_quadrature.py
python -B research_materials/code/paper3_independent_pseudo.py
python -B research_materials/code/paper3_weak_overlap_continuous.py
python -B research_materials/code/make_final_figures.py
```

Paper 1 scripts depend on the preserved Paper 1 core at:

```text
finite-catalogue-research/mission_20261229/code/core.py
finite-catalogue-research/mission_20261229/code/stage5_clustered.py
```

They can be rerun in the same way. Running any script overwrites its own copied result files in `research_materials/results/`; make a copy of the package first if exact byte preservation of those copies is required. The original mission outputs under `three-paper-completion_20261229/` remain untouched.

## 5. Verification status and residual limits

- Paper 1 follow-ups reuse the previously independently verified core. They are precision extensions and negative/qualifying checks, not new independent implementations.
- Paper 2 proper-prior anchors agree with Tier 0 to about `1e-15`; four-cell Gauss–Hermite agrees with dense grid to at most `1.2e-7` in posterior means. MCMC/SMC agree to about `0.003`; bridge log-normalising constants to about `0.023`.
- Paper 3 independent pseudo-targets agree with the audit targets to about `0.0015` `H0` units. The continuous weak-overlap study is a new design and is not a reproduction of the missing `75/4000` output.
- Random seeds and Monte Carlo uncertainty are recorded. Raw outputs are preserved. Observed failures are recorded rather than hidden.
- No independent human review was obtained. No real GW-event plus catalogue observational validation was completed. No original Paper 3 files were recovered. These remain external blockers, not numerical defects that this package can resolve.

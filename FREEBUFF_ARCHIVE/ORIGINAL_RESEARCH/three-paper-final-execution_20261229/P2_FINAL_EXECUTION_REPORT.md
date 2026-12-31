# Paper 2 Final Execution Report

## 1. Scope

Paper 2 concerns modular (cut) Bayesian inference: joint vs cut posterior, pseudo-true parameters under misspecification, and Laplace/quadrature/MCMC/SMC/bridge computation.

## 2. What was executed

Extracted diagnostics from stored JSON:
- `three-paper-final-completion_20261229/research_materials/results/paper2_logistic_quadrature.json` (4 cells, n_validation scan, 6 sample sizes).
- `three-paper-final-completion_20261229/research_materials/results/paper2_count_exact.json` (count-model checks, proper-prior anchors, Gaussian misspecification cells).

## 3. Key results

### E1 count model (N=200, pi=0.3)

Coverage (cut vs plugin) rises from 0.986/0.408 at v=5 to 0.954/0.728 at v=80. Plugin remains far below nominal. Mean posterior variance cut falls from 25402 to 2060.

### Proper-prior anchors (a=2, b=3, s=2.0, rho=0.05)

Joint coverage ~0.959, cut ~0.959/0.958, plugin ~0.756/0.877. Cut and joint agree; plugin under-covers.

### Gaussian misspecification (4 cells)

Joint pseudo-theta = 0.8/0.8/0.6/0.6; cut pseudo-theta = 0.4 (all cells). Joint bias vs truth 0.4/0.4/0.6/0.6; cut bias 0.8 (all). Joint and cut differ by -0.4/-0.4/-0.2/-0.2.

### E2 logistic quadrature (4 cells: truth1/2 x work1/2)

GH vs grid mean diff <= 1.18e-7. MCMC vs grid <= 0.0033. SMC vs grid <= 0.0027. Bridge logZ diff <= 0.0223. GH ESS 7.18 (truth1_work1) to 400 nodes (truth1_work2).

### Validation sample-size scan

Posterior SD theta0 falls from 0.490 (n=20) to 0.069 (n=1000); theta1 from 0.495 to 0.079. Correlation -0.325 to -0.144.

## 4. Decision

No new theorem. Joint/cut identity is standard modular Bayes; misspecification example is standard pseudo-true theory; Laplace is standard. Exact checks are verification. Paper 2 remains supporting material. Heng et al. (2026) and Hartman et al. (2025) read at full text and directly limit novelty for estimated-weight/validation uncertainty.
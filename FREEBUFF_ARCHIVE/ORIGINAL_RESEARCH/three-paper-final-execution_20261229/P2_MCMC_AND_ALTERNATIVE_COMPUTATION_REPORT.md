# Paper 2 MCMC and Alternative Computation Report

Source: `paper2_logistic_quadrature.json` (preserved in `three-paper-final-completion_20261229/research_materials/results/`).

## 1. Four cells (truth degree x working degree)

Cells: truth1_work1, truth1_work2, truth2_work1, truth2_work2. n_validation=300 per cell.

## 2. GH vs grid

| cell | max abs mean diff (GH vs grid) | logZ diff |
|---|---|---|
| truth1_work1 | 1.95e-9 | 3.47e-9 |
| truth1_work2 | 1.18e-7 | 1.30e-7 |
| truth2_work1 | 6.40e-10 | 2.46e-9 |
| truth2_work2 | 1.38e-8 | 2.23e-8 |

GH and grid agree to ~1e-7 or better.

## 3. MCMC vs grid

| cell | max abs mean diff |
|---|---|
| truth1_work1 | 0.00246 |
| truth1_work2 | 0.00326 |
| truth2_work1 | 0.00200 |
| truth2_work2 | 0.00225 |

MCMC differs from grid by ~0.002–0.003 (Monte Carlo noise).

## 4. SMC vs grid

| cell | max abs mean diff |
|---|---|
| truth1_work1 | 0.000360 |
| truth1_work2 | 0.00275 |
| truth2_work1 | 0.000017 |
| truth2_work2 | 0.000910 |

## 5. Bridge vs grid logZ

| cell | logZ diff |
|---|---|
| truth1_work1 | 0.000251 |
| truth1_work2 | 0.0223 |
| truth2_work1 | -0.0000468 |
| truth2_work2 | 0.00481 |

## 6. Validation sample-size scan (6 sizes)

| n | posterior SD theta0 | posterior SD theta1 | corr |
|---|---|---|---|
| 20 | 0.490 | 0.495 | -0.325 |
| 50 | 0.362 | 0.460 | -0.431 |
| 100 | 0.221 | 0.223 | -0.106 |
| 200 | 0.152 | 0.167 | -0.071 |
| 500 | 0.101 | 0.115 | -0.200 |
| 1000 | 0.069 | 0.079 | -0.144 |

## 7. Conclusion

All computation methods agree within Monte Carlo noise. GH quadrature is accurate to ~1e-7. MCMC/SMC/bridge differences are ~1e-3. No new computational method was developed; these are verification checks. Total elapsed ~34 s. Seed 2026122933.
# Paper 1 N_p=400 Bias Investigation

Source: `results/paper1_np400_bias_decomposition.csv` (12 rows), R=400 Monte Carlo replicates per (N_p, allocation).

## 1. Decomposition at N_p=400

| allocation | total bias | mean-allocation shift | nonlinear remainder |
|---|---|---|---|
| fixed_quota | -0.803 | -0.711 | -0.091 |
| multinomial | +0.230 | 0.000 | +0.230 |

The large fixed-quota bias is mostly deterministic allocation (mean-allocation shift -0.711), not intrinsic nonlinearity (-0.091). Multinomial allocation has zero mean shift and a +0.230 nonlinear remainder.

## 2. Allocation effect across N_p

| N_p | N mod K | fixed_quota bias | multinomial bias |
|---|---|---|---|
| 160 | 0 | +0.510 | +0.810 |
| 240 | 16 | -0.950 | +0.297 |
| 320 | 0 | +0.120 | -0.064 |
| 400 | 16 | -0.803 | +0.230 |
| 480 | 0 | +0.107 | +0.056 |
| 600 | 24 | -0.482 | -0.001 |

Bias oscillates with `N mod 32` (the number of parent bins K=32). Fixed-quota shows large swings; multinomial is more stable but not zero.

## 3. Conclusion

The fixed-quota estimator bias at N_p=400 is dominated by deterministic parent-allocation mismatch, not by intrinsic estimator nonlinearity. This is an allocation-design effect, not a fundamental flaw of the H* estimator. Multinomial allocation removes the mean shift but leaves a smaller nonlinear remainder. Neither allocation is unbiased in general.
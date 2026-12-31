# Mathematical Verification Report

Date: 2026-12-31.

## 1. Results checked independently

| Result | Check | Outcome |
|---|---|---|
| Theorem 1 | Consistency and sandwich CLT for fixed catalogue; conditions match standard Z-estimator theorem | Correct / known |
| Corollary 1.1 | Variance scaling (1-pi)/(pi N); persistence condition pi<1 and non-constant influence | Correct / known |
| Theorem 2 | Triangular-array combination; three rate regimes | Correct / known |
| Theorem 3 | Exact law-of-total-variance identity; bias terms retained | Correct / exact |
| Theorem 4 | E[V_HT_hat] = sum (1-pi_i) y_i^2/pi_i = Var(T_hat) | Algebra verified |
| Proposition 5.1 | Fixed-size SRS ratio (N-1)/N; cluster understatement order 1/m | Correct / known |
| Theorem 5 | Second-order remainder O(N^-1 + n_e^-1) under C^2 | Correct under stated smoothness |
| Proposition 6 | Quantile bounds under contamination | Proof verified; sharpness attained by endpoint point masses and convex interpolation |
| Corollary 6.1 | Monotone linear map H0 = c z / d at fixed d | Correct |
| Corollary 6.2 | Linear-in-q likelihood bounds | Correct |

## 2. Numerical verification of the contamination bounds

- `partial_identification.py` computes the bounds on the real SDSS host redshifts.
- `real_data_bounds`: delta = 0.0 gives z_med 0.08064; delta = 0.05 gives [0.07880, 0.08390]; delta = 0.20 gives [0.07047, 0.08713]; delta = 0.50 saturates at [z_min, z_max] = [0.006858, 0.119296].
- Simulation with R = 2000, delta_true uniform in [0, 0.75], three contamination shapes (point mass, Dirichlet, uniform): coverage of the delta_max = 0.75 bounds is 1.000 (MCSE 0). This is the expected sharpness check, not an empirical validation.
- The conversion uses median dL = 203.62 Mpc. At delta = 0.30 the implied H0 interval is [95.07, 142.48]; at delta = 0.50 it is [10.10, 175.64].

## 3. Consistency with simulation results

- Simulation A: Var(H*) = 0.5833 stays constant as n_e grows from 100 to 3000; event variance falls from 13.18 to 0.364; event-only coverage at n_e = 3000 is 0.8067 while design coverage is 0.955. Matches Corollary 1.1 and Theorem 4.
- Simulation E: diagonal variance ratio 0.249 under cluster SRS (coverage 0.848) and 3.531 under stratified fixed-size sampling (coverage 0.976); design-correct coverage 0.952. Matches Proposition 5.1.

## 4. Novelty classification

All finite-catalogue theorems are standard results. Proposition 6 is a standard Manski-type bound. The contribution is the application, the independent verification, the decomposition and the simulation/empirical diagnostic. No new general theorem is claimed.

## 5. Open mathematical issues

- Sharp bounds for the actual ratio estimator with random dL are not derived.
- No theorem for estimated inclusion probabilities with validation data beyond standard consistency conditions.
- No theorem for non-independent spatial selection beyond the design-based variance recommendation.

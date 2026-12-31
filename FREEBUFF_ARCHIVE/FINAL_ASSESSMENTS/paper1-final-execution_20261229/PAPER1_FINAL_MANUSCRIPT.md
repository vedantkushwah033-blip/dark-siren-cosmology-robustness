# Finite Galaxy-Catalogue Uncertainty in Dark-Siren Cosmology

## Abstract

We study the effect of finite galaxy catalogues on dark-siren Hubble-constant inference. When the catalogue is fixed and the number of gravitational-wave events grows, the estimator converges to a catalogue-dependent random limit. The variance does not vanish. We derive the two-level variance decomposition and a design-based correction. Simulations show the correction works under independent Bernoulli sampling but fails under clustered sampling. A real-data feasibility demonstration with GW230529 and SDSS DR18 reveals strong catalogue-selection sensitivity.

## 1. Introduction

Dark-siren cosmology uses gravitational-wave events without electromagnetic counterparts and galaxy catalogues to infer H0. Catalogue incompleteness introduces uncertainty. We study whether this uncertainty averages out with more events.

## 2. Problem formulation

Let P_N be the parent galaxy population. The catalogue is a random subset with inclusion probabilities pi_i. The estimator solves a score equation. With fixed catalogue, H_hat -> H*(catalogue) as n_e -> infinity. The limit is random.

## 3. Finite-catalogue sampling framework

We define inclusion indicators, catalogue measures (raw, Hajek, estimated-pi), and the event process. The pseudo-true value H*(P) is the solution of the population score.

## 4. Statistical estimator

The dark-siren estimator solves sum_e psi(D_e; H, q_hat) = 0 where q_hat is the catalogue bin histogram.

## 5. Bias analysis

Fixed catalogue introduces bias through mean-allocation shift and nonlinear Jensen effect. For fixed-quota allocation with N mod K != 0, the mean-q shift dominates.

## 6. Variance analysis

Var(H_hat) = Var(H*) + E[Var(H_hat | catalogue)] + smaller terms. The catalogue term persists as n_e -> infinity.

## 7. Cluster-jackknife methodology

For clustered designs, the diagonal formula fails. We use cluster-level jackknife resampling. Simulations show calibration at m=2,4,8 (var ratios 0.892, 0.969, 1.092) but whole-block understates variance (0.48-0.53).

## 8. Mathematical results

Theorems 1-5 establish convergence, joint rates, variance decomposition, design unbiasedness, and remainder bounds. All are standard results applied to this setting.

## 9. Simulation design

Experiments A-H: fixed catalogue (A), growing populations (B), completeness (C), unequal probabilities (D), clustered designs (E), nonlinearity (G), realistic mock (H). All use K=32 bins, H0=70, relative noise 0.15.

## 10. Simulation results

- Experiment A: Var(H*) ~0.58 constant; event variance falls 13.2 to 0.36.
- Experiment E: diagonal var ratio 0.236 (stratified), 0.065 (cluster); coverage 0.77-0.90 vs 0.95 nominal.
- Experiment H: design Hajek coverage 0.698; empirical var 107 vs estimated 41.

## 11. Real-data analysis

Exploratory feasibility demonstration with GW230529 + SDSS DR18. H0 median ~171 (flat-prior) vs 65.7 (PE redshift alone). Root cause: SDSS host z (0.083) >> PE z (0.045). Not a validated measurement.

## 12. Sensitivity and robustness

The H0 result is robust across sky regions and weighting schemes. The root cause is catalogue-selection misspecification, not coding error.

## 13. Discussion

The finite-catalogue uncertainty is real and does not average out. The diagonal correction works for independent Bernoulli but fails for clustered designs. The real-data pilot shows the need for full selection modelling.

## 14. Limitations

- No independent human review.
- Cluster jackknife tested at only 3 configurations.
- Real-data analysis is exploratory.
- No observational H0 measurement.

## 15. Conclusions

Finite catalogue uncertainty persists with fixed N. The design-based correction is standard HT linearization. Clustered designs require cluster-level methods. Real-data validation requires full selection modelling.

## References

(See MASTER_FULL_TEXT_LITERATURE_REVIEW.csv in three-paper-final-execution_20261229/)
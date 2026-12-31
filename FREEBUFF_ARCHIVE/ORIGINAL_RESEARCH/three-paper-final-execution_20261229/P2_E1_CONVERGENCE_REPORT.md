# Paper 2 E1 Convergence Report

Source: `paper2_count_exact.json` (preserved in `three-paper-final-completion_20261229/research_materials/results/`).

## 1. Count model (N=200, pi=0.3, umax=1200)

| v | coverage (cut) | coverage (plugin) | mean post var (cut) | mean post var (plugin) | P(cut var infinite) |
|---|---|---|---|---|---|
| 5 | 0.986 | 0.408 | 25402 | 457 | 0.168 |
| 10 | 0.978 | 0.464 | 31092 | 533 | 0.028 |
| 20 | 0.965 | 0.520 | 15295 | 542 | 0.0008 |
| 40 | 0.958 | 0.623 | 4649 | 516 | 6.4e-7 |
| 80 | 0.954 | 0.728 | 2060 | 493 | 4.1e-13 |

Cut coverage stays near nominal; plugin under-covers badly. As v grows, cut variance falls and infinite-variance probability drops.

## 2. Proper-prior anchors (a=2, b=3, s=2.0, rho=0.05, cmax=umax=300)

| v | joint cov | cut cov | plugin cov | table mass |
|---|---|---|---|---|
| 10 | 0.9595 | 0.9582 | 0.7562 | 0.9999997 |
| 40 | 0.9595 | 0.9590 | 0.8771 | 0.9999997 |

Joint and cut agree; plugin under-covers.

## 3. DB anchor values (from Tier 0)

- N300_n60_theta0.5_flat: cut 0.9533, joint 0.9481, naive 0.9823, plugin 0.6381.
- N300_n60_theta0.1_flat: cut 0.9531, joint 0.9359, naive 0.9707, plugin 0.6317.
- proper_prior_nb_r2_m300: cut 0.9535, joint 0.9538, naive 0.9871, plugin 0.6348.

## 4. Gaussian misspecification (4 cells)

Joint pseudo-theta 0.8/0.8/0.6/0.6; cut pseudo-theta 0.4 (all). Joint bias vs truth 0.4/0.4/0.6/0.6; cut bias 0.8 (all). Joint and cut differ by -0.4/-0.4/-0.2/-0.2. Posterior variances: joint h 0.0333/0.01/0.01/0.01; cut theta 0.0333/0.01/0.00333/0.01.

## 5. Conclusion

Cut and joint posteriors agree in coverage under proper priors. Under misspecification they target different pseudo-true values; this is standard pseudo-true theory, not a new result. Plugin under-covers throughout.
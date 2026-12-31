# Finite Galaxy-Catalogue Uncertainty in Dark-Siren Cosmology

## Title

Finite Galaxy-Catalogue Uncertainty in Dark-Siren Cosmology

## Abstract

We study the effect of finite galaxy catalogues on dark-siren Hubble-constant inference. When the catalogue is fixed and the number of gravitational-wave events grows, the estimator converges to a catalogue-dependent random limit whose variance does not vanish. We derive the two-level variance decomposition (catalogue plus event) and a design-based Horvitz-Thompson correction. Simulations show the correction works under independent Bernoulli sampling but fails under clustered sampling, with variance ratios 0.01-0.56 across five cluster sizes. A real-data feasibility demonstration with GW230529 and SDSS DR18 reveals strong catalogue-selection sensitivity (H0 ~ 171 vs 65.7). We diagnose this as catalogue-selection misspecification, not a measurement, and decompose the shift numerically. The paper provides a diagnostic framework for detecting catalogue-induced bias and honestly reports its limitations.

## 1. Introduction

Dark-siren cosmology uses gravitational-wave events without electromagnetic counterparts together with galaxy catalogues to infer the Hubble constant H0. The method pairs each GW event's distance measurement with candidate host galaxies from a catalogue, weighting by sky position and redshift. Because every galaxy catalogue is finite and incomplete, the catalogue itself introduces uncertainty into the inference.

A natural question is whether this uncertainty averages out as more GW events are observed. The answer is no: when the catalogue is fixed, the estimator converges to a catalogue-dependent random limit H*(catalogue) as the number of events grows, and the variance of H* does not vanish. This finite-population variance is distinct from the event-sampling variance and requires a separate correction.

This paper formalises the finite-catalogue uncertainty for dark-siren H0 inference, derives the two-level variance decomposition, tests a design-based correction, and demonstrates its failure under clustered sampling. We also present an exploratory real-data feasibility demonstration that reveals strong catalogue-selection sensitivity.

## 2. Problem formulation

Let P_N be the parent galaxy population with N galaxies. The catalogue is a random subset selected with inclusion probabilities pi_i. The estimator H_hat solves a score equation over GW events, using the catalogue's redshift distribution q_hat as a plug-in. With a fixed catalogue, H_hat converges to H*(q_hat) as the number of events n_e grows. The limit H* is random because q_hat is random.

The total variance decomposes as:

Var(H_hat) = Var(H*) + E[Var(H_hat | catalogue)] + smaller terms

The first term (catalogue variance) persists regardless of how many events are observed. The second term (event variance) vanishes as n_e grows.

## 3. Finite-catalogue sampling framework

We define inclusion indicators R_i, catalogue measures (raw histogram, Hajek-weighted, estimated-pi), and the event process. The pseudo-true value H*(P) is the solution of the population score. Three catalogue constructions are considered: raw (unweighted), Hajek (pi-weighted), and estimated-pi (logistic fit to selection).

## 4. Statistical estimator

The dark-siren estimator solves sum_e psi(D_e; H, q_hat) = 0, where q_hat is the catalogue bin histogram and psi is the score of the Gaussian mixture likelihood. The influence function phi_i captures how H* changes with catalogue inclusion.

## 5. Bias analysis

Fixed catalogues introduce bias through two channels: (1) mean-allocation shift when the catalogue's expected bin distribution differs from the parent, and (2) nonlinear Jensen effect from the curvature of H*(q). For fixed-quota allocation with N mod K != 0, the mean-allocation shift dominates.

Bias decomposition (N=400, K=32):
- Fixed-quota: total -0.803 = -0.711 (mean allocation) + -0.091 (nonlinear).
- Multinomial: total +0.230 = 0 (mean allocation) + +0.230 (nonlinear).

## 6. Variance analysis

The catalogue variance V_cat is estimated via Horvitz-Thompson linearization:

V_cat = (1/N^2) sum_{i: R_i=1} (1 - pi_i) phi_i^2 / pi_i^2

This is exactly unbiased under independent Bernoulli sampling with known pi. Under clustering, the diagonal formula (which treats units as independent) understates the variance because it ignores within-cluster correlation.

## 7. Cluster-jackknife methodology

For clustered designs, we use cluster-level jackknife resampling: delete one cluster at a time, recompute H*, and estimate variance from the spread. Simulations show this is approximately calibrated across five cluster sizes (m=2,4,8,16,32) with variance ratios 0.73-1.09, while the diagonal formula gives 0.01-0.56 and whole-block gives 0.39-0.56.

## 8. Mathematical results

Five theorems establish: (1) fixed-catalogue convergence, (2) joint rates, (3) variance decomposition, (4) design unbiasedness of the diagonal HT, and (5) remainder bounds. A proposition covers cluster variance underestimation. All are standard results applied to this setting; no new theorem is claimed.

## 9. Simulation design

Experiments A-H: fixed catalogue (A), growing populations (B), superpopulation (B2), completeness (C), unequal probabilities (D), clustered designs (E), nonlinearity (G), realistic mock (H). All use K=32 bins, H0=70, relative noise 0.15. Extended cluster simulations (stage5) cover m=2,4,8,16,32.

## 10. Simulation results

- Experiment A: Var(H*) ~0.58 constant; event variance falls 13.2 to 0.36.
- Experiment E: diagonal var ratio 0.236 (stratified), 0.065 (cluster); coverage 0.77-0.90 vs 0.95 nominal.
- Experiment H: design Hajek coverage 0.698; empirical var 107 vs estimated 41.
- Stage5: cluster jackknife var_ratio 0.73-1.09 across 5 sizes; diagonal 0.01-0.56; whole-block 0.39-0.56.

## 11. Real-data analysis

Exploratory feasibility demonstration with GW230529 + SDSS DR18. H0 median ~171 (flat-prior) vs 65.7 (PE redshift alone). Root cause: SDSS host z (0.083) >> PE z (0.045). Not a validated measurement. Numerical decomposition: redshift mismatch +56.4, Jacobian +57.7, distribution -8.9, sky +1.1. Proper event-level likelihood confirms (171.6).

## 12. Sensitivity and robustness

The H0 result is robust across sky regions (170.5-171.2) and weighting schemes (169.8-172.9). The root cause is catalogue-selection misspecification, not coding error (confirmed by independent likelihood).

## 13. Discussion

The finite-catalogue uncertainty is real and does not average out under a fixed catalogue. The design-based correction is standard HT linearization, exactly unbiased under independent Bernoulli, but fails under clustering. The real-data pilot demonstrates strong catalogue-selection sensitivity and the need for full selection modelling before any H0 inference.

## 14. Limitations

- No independent human review.
- Cluster jackknife tested at only 5 configurations, one design.
- Real-data analysis is exploratory.
- No observational H0 measurement.
- Toy simulation model (no full cosmology).
- References incomplete.

## 15. Conclusions

Finite catalogue uncertainty persists with fixed N. The design-based correction is standard HT linearization. Clustered designs require cluster-level methods. Real-data validation requires full selection modelling. The paper provides a diagnostic framework for detecting catalogue-induced bias.

## References

1. Binder, D. A. "On the Variances of Asymptotically Normal Estimators from Complex Surveys." International Statistical Review 51(3), 279-292 (1983). DOI: 10.2307/1402588.
2. Cochran, W. G. Sampling Techniques. 3rd ed. New York: John Wiley & Sons, 1977.
3. Efron, B. The Jackknife, the Bootstrap and Other Resampling Plans. Philadelphia: SIAM, 1982.
4. Horvitz, D. G., and Thompson, D. J. "A Generalization of Sampling Without Replacement from a Finite Universe." Journal of the American Statistical Association 47(260), 663-685 (1952). DOI: 10.1080/01621459.1952.10483446.
5. Kish, L. Survey Sampling. New York: John Wiley & Sons, 1965.
6. Manski, C. F. Partial Identification of Probability Distributions. New York: Springer, 2003. DOI: 10.1007/b97478.
7. Rao, J. N. K., and Wu, C. F. J. "Resampling Inference with Complex Survey Data." Journal of the American Statistical Association 83(401), 231-241 (1988). DOI: 10.1080/01621459.1988.10478591.
8. van der Vaart, A. W. Asymptotic Statistics. Cambridge: Cambridge University Press, 1998. DOI: 10.1017/CBO9780511802256.
9. Gray, R., Magana Hernandez, I., Qi, H., Sur, A., Brady, P. R., Chen, H.-Y., Farr, W. M., Fishbach, M., Gair, J. R., Ghosh, A., Holz, D. E., Mastrogiovanni, S., Messenger, C., Steer, D. A., and Veitch, J. "Cosmological inference using gravitational wave standard sirens: A mock data analysis." Physical Review D 101(12), 122001 (2020). DOI: 10.1103/PhysRevD.101.122001.
10. Gray, R., Messenger, C., and Veitch, J. "A pixelated approach to galaxy catalogue incompleteness: improving the dark siren measurement of the Hubble constant." Monthly Notices of the Royal Astronomical Society 512(1), 1127-1140 (2022). DOI: 10.1093/mnras/stac366.
11. Holz, D. E., and Hughes, S. A. "Using gravitational-wave standard sirens." The Astrophysical Journal 629(1), 15-22 (2005). DOI: 10.1086/431341.
12. Schutz, B. F. "Determining the Hubble constant from gravitational wave observations." Nature 323, 310-311 (1986). DOI: 10.1038/323310a0.
13. Borghi, N., Moresco, M., Tagliazucchi, M., and Cuomo, G. "Echoes from the dark: Galaxy catalog incompleteness in standard siren cosmology." Astronomy & Astrophysics 706, A199 (2026). DOI: 10.1051/0004-6361/202557354.
14. Kalomenopoulos, M., Barbieri, R., Khochfar, S., Gair, J., and McGibbon, R. J. "Clustering effects on the dark siren determination of H0: a simulation study." Monthly Notices of the Royal Astronomical Society 552(1), stag1662 (2026). DOI: 10.1093/mnras/stag1662.
15. McMahon, I., Laghi, D., Soares-Santos, M., Ackley, K., Dalya, G., Gencel, Y., Sanchez-Cid, D., Andrade-Oliveira, F., MacBride, S., Chapman-Bird, C., Gray, R., and Papadopoulos, A. "Measurement of the Hubble constant using the Dark Energy Survey Year 6 Gold galaxy catalogue and the fourth Gravitational-Wave Transient Catalogue." Monthly Notices of the Royal Astronomical Society 550(1), 1-11 (2026). DOI: 10.1093/mnras/stag1167.

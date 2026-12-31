# Phase 3 Final Scientific Audit

Date: 2026-12-31. This audit reads recorded source files and outputs. It does not rerun completed stochastic experiments. `phase3_audit.py` checks 32 statements and passes 32/32 (`phase3_audit_output.txt`).

## 1. Historical H0 reproduction

`FREEBUFF_DARK_SIREN_COMPLETION/02_INDEPENDENT_REPRODUCTION/independent_reproduction.json` reproduces:

| Quantity | Historical | Independent |
|---|---|---|
| PE self-pairing | 65.68 | 65.6797 |
| Raw host-z pair weighting | 113.19 | 113.1869 |
| Flat-prior pair weighting | 170.91 | 170.9076 |
| Event-level likelihood | 171.62 | 171.6239 |

All differences are below 0.004 km/s/Mpc. The KDE alternative gives 171.6042. Verdict: reproduced. This validates the numerical implementation, not the estimator as a cosmological measurement.

## 2. Shapley decomposition and power tilt

`shapley_decomposition.json` gives Z=48.6725 (host redshift), D=25.8016 (full distribution), W=30.7538 (flat weight); sum = 105.2278, matching the total change. Pairwise interactions are large (D x W about 69.08 at Z=0 and 57.72 at Z=1). The Phase 2 audit recomputed the eight corners with max difference 0.0. The flat/raw weight ratio is `H0/dL^3`; on real host-z pairs the effective exponent is 3.21 and the log-slope is 2.16 with correlation 0.79; PE self-pairs cannot reach 170.91 because their support maximum is 67.57. Verdict: the attribution and the rejection of a pure power tilt are supported.

## 3. Proposition 6 and Corollary 1.1

Proposition 6 is the standard Horowitz-Manski (1995) contamination bound, proved correctly in the supplement. The Phase 2 brute-force check gives 0 violations in 4,000 random cases using exact discrete quantiles (`searchsorted`). Phase 1 simulation coverage is 1.000. Corollary 1.1 uses the sample-normalised raw histogram: `(1-pi)/(pi N) E[phi^2] + O(N^-2)`; the fixed-denominator form would differ. No new general theorem is claimed.

## 4. Clustered-design analysis and informative selection

- Linear MCAR (`sim_cluster_linear_results.csv`, 160 cells, R=1000): mean diagonal ratio 0.549 vs cluster HT 1.011; coverage 0.772 vs 0.941; at rho=1 the diagonal ratio follows `1/(1+(m-1)rho)`. Verdict: mathematical explanation and simulation agree.
- Nonlinear dark-siren simulation (`sim_cluster_dark_siren_results.json`, 6 scenarios, R=60): at m=4 the diagonal catalogue ratio is 0.195 with total coverage 0.767; cluster HT coverage 0.867, jackknife 0.883. Across scenarios cluster HT/jackknife coverage is 0.867-0.983 with zero jackknife failures.
- Phase 3 informative study (`cluster_informative_phase3_results.csv`, 24 cells, R=500, B=100): see `cluster_informative_report.md`. Cluster HT point estimator is unbiased (mean bias 0.001) and HT variance has mean ratio 0.991, but normal/t intervals undercover (mean 0.819/0.823). Jackknife and bootstrap improve to about 0.89-0.90; studentized bootstrap has mean 0.952 but ranges 0.898-0.978. No procedure is uniformly calibrated. Restriction maintained.

## 5. SDSS completeness, host weighting and provenance

- Phase 2 aggregate counts: raw spec/photo ratios 0.36-0.76 for r=15-18.5; lower when z-restricted. Host weighting changes the zero-contamination fixed-d_L H0 from 118.7 (uniform) to 91.4 (sky x flux^2) km/s/Mpc, a ~27 km/s/Mpc systematic. Bounds widen strongly with delta_max. Verdict: supported; not a selection-corrected inference.
- Phase 3 provenance: the spectroscopic SQL query has no r<17.77 cut. DR18 program breakdown of the 3,154 rows: legacy 1,403; southern 1,002; lowz_lrg 605; BOSS 80; eBOSS 33; photoz 27; ELG_SGC 4. The 1,512 rows at r>17.77 (47.9%) are mostly lowz_lrg (600), southern (721), legacy (98), BOSS/eBOSS (65) and photoz (25). There are 34 rows with photometric type 6 rather than galaxy. The catalogue is a mixed targeted compilation, not a uniform main-sample catalogue. This explains the 47.9% tail and reinforces the selection warning.

## 6. Literature differentiation

Primary sources verified in Phase 1/2: Borghi et al. (A&A 706, A199, 2026), Datrier & Hendry (MNRAS 549, stag828, 2026), Cross-Parkin et al. (JCAP 10, 038, 2026); plus Gray et al., Kalomenopoulos et al., McMahon et al. and the "How Low Can You Go" collaboration. Their work covers catalogue completeness modelling, completeness tests and cross-correlation sensitivity. This manuscript's contribution is the combined independent reproduction, order-averaged discrepancy attribution, constrained cluster-design analysis and applied contamination bounds. Mathematical novelty remains application-level.

## 7. Remaining scientific errors or unsupported conclusions found

No new error was found in the reproduction, Shapley attribution, Proposition 6 proof, cluster design-effect explanation or real-data diagnostic values. Two wording/provenance issues were found and fixed in the Phase 3 manuscript:

1. Program totals were refined to exact values (legacy 1,403; southern 1,002) from the DR18 query.
2. The preserved extract includes 34 photometric type-6 rows; the text now states this and the mixed-program composition.

The main unsupported conclusion risk remains claiming a validated H0 or a general cluster repair. Both are explicitly rejected in the current manuscript.

## 8. Verdict on scientific validity

PASS for the scoped methods/diagnostic claims; PARTIAL for empirical validity (diagnostic only, no selection-corrected H0 measurement).

# Supplementary Material: Configurations, Additional Results and Diagnostics

Date: 2026-12-31.

## S1. Simulation configurations

- Software: Python 3.15.2, numpy 2.5.4, scipy 1.18.1, pandas 3.1.0, matplotlib 3.11.2.
- Finite-catalogue model: H0 = 70, K = 32 equal-probability bins, parent z = 0.5 * Beta(2,5), s_rel = 0.15, Gaussian mixture score.
- Experiment A: N = 1600, pi = 0.4, n_e in {100, 300, 1000, 3000}, R = 600 replicates.
- Experiment E: N = 1600, n_e = 800, R = 500, designs cluster SRS and stratified fixed-size.
- Stage V: M = 128 clusters, m_c = 64 selected, pi = 0.5, n_e = 500, m in {2,4,8,16,32}, R_main = 200 (B = 60), R_sens = 80 (B = 30), seeds 2026122905 and 2026122915.
- Contamination simulation: R = 2000, K = 80, delta_true ~ Uniform(0,0.75), delta_max = 0.75, missing mass shapes point-mass, Dirichlet(0.3), uniform; seed 2026123102.
- Power-tilt regression subsample: 200,000 random pairs, seed 2026123101.

## S2. Additional results

- Experiment A: Var(H*) = 0.5833 constant for all n_e; design coverage 0.950, 0.958, 0.958, 0.955; event coverage 0.935, 0.938, 0.898, 0.807.
- Experiment E: cluster SRS diagonal ratio 0.24875, coverage diag 0.848 vs correct 0.952; stratified fixed-size diagonal ratio 3.53134, coverage diag 0.976 vs correct 0.950.
- Prior stage-V sensitivity (preserved outputs): diagonal ratio 0.223 (m=2), 0.124 (m=4), 0.048 (m=8), 0.034 (m=16), 0.013 (m=32). Jackknife ratio 0.958, 0.916, 0.728, 1.094, 0.904. Whole-block ratio 0.454, 0.503, 0.391, 0.559, 0.417. Jackknife coverage 0.912, 0.925, 0.875, 0.912, 0.963.
- Prior stage-VI stress results (negative): spatial tile dependence coverage 0.808 diagonal and 0.884 tile-block; magnitude weight misspecification bias +0.51; photo-z error coverage 0.724 at sigma_z = 0.04; combined misspecification worst coverage 0.740 and bias +1.91.
- Prior realistic mock: design-Hajek coverage 0.698; naive bias -24.7; bright-cut bias -46.7.
- Fixed-quota N=400 bias decomposition: total -0.803 = -0.711 (mean allocation shift) + -0.091 (nonlinear remainder). Multinomial: +0.230 = 0 + 0.230.

These prior results are reported for completeness and are not re-generated here except A and E.

## S3. Real-data diagnostics

Controlled tests with the independent implementation:
- A flat all hosts: 170.91; A raw all hosts: 113.19.
- B 90% sky: 171.19; C 50% sky: 170.51; D uniform weights: 169.79.
- E PE self: 65.68; F host median z 0.08294 vs PE 0.04461.
- H bright hosts r<17: 165.94; I faint hosts r>=17: 172.85.
- Kish ESS = 1702.8; in-range pairs = 12,201,476; total pairs = 13,202,644.

## S4. Diagnostics and figures

- `../09_MANUSCRIPT/figures/fig1_h0_attribution.png` from Shapley JSON.
- `../09_MANUSCRIPT/figures/fig2_completeness_bounds.png` from partial-identification CSV.
- `../09_MANUSCRIPT/figures/fig3_cluster_variance.png` from preserved stage5_main.csv.

## S5. Additional limitations

- No flat-LCDM distances.
- No GW detection selection.
- No host stellar-mass weighting.
- No SDSS completeness map.
- Only one event.
- Ratio estimator random-dL bounds not derived.
- No external human review.

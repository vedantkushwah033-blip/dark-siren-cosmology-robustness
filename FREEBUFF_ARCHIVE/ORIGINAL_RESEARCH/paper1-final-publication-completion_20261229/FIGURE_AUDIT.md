# Figure Audit

Date: 2026-12-29.

## Figures generated (3)

All figures use actual research outputs. No fabrication or interpolation.

### Figure 1: fig1_h0_decomposition.png
- Source: `results/h0_decomposition.json` (paper1-final-publication_20261229).
- Shows: H0 median under four conditions (PE self-pairing 65.7, host z point 122.1, raw pair weighting 113.2, flat-prior pair weighting 170.9).
- Establishes: the catalogue-selection effect produces H0 ~ 171 vs 65.7.
- Does not establish: a validated cosmological measurement. The pilot is exploratory.

### Figure 2: fig2_cluster_jackknife.png
- Source: `results/stage5_main.csv` (paper1-final-publication_20261229).
- Shows: variance ratio (estimated/empirical) vs cluster size m for three methods (diagonal, whole_block, cluster_jackknife).
- Establishes: cluster jackknife is calibrated (ratio ~0.73-1.09) while diagonal is not (0.01-0.56).
- Does not establish: calibration under unbalanced or spatially correlated designs.

### Figure 3: fig3_bias_decomposition.png
- Source: `results/paper1_np400_bias_decomposition.csv` (paper1-final-publication_20261229).
- Shows: total bias, mean-q shift, and nonlinear remainder for fixed-quota vs multinomial (N=400, K=32).
- Establishes: fixed-quota bias -0.803 = -0.711 + -0.091; multinomial +0.230 = 0 + 0.230.
- Does not establish: generalisation to other N or K values.

## Figures not generated (insufficient data)

- Redshift distribution comparison (PE vs catalogue): requires raw PE samples and catalogue data, not available in publication package. Data exists in finite-catalogue-research but not packaged.
- Event-level H0 likelihood: requires raw PE likelihood chains. Not available in packaged results.
- Simulation coverage results: requires per-replication data not in packaged results.

## Generation script

`figure_generation/generate_figures.py` — reproducible. Run: `python3 figure_generation/generate_figures.py`.

## Insertion into manuscript

Figures are not yet inserted into main.tex or supplement.tex because no LaTeX compiler is available to verify rendering. Captions and cross-references should be added when LaTeX is compiled.
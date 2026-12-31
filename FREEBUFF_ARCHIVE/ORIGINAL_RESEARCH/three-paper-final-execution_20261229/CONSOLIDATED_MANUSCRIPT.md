# Consolidated Manuscript Draft: Finite Catalogues and Clustered Variance in Dark-Siren Cosmology

**Status: external-review draft. Not for submission. Outcome B.**

## Abstract

Dark-siren cosmology with finite galaxy catalogues is sensitive to catalogue realisation, host allocation design, and variance estimation. We present an empirical verification study. Whole-block variance understates true variance by roughly 50% in clustered designs. Cluster jackknife is the best tested method but is not validated for general nonlinear designs. A fixed-quota allocation at N_p=400 produces a bias of -0.803, of which -0.711 is a deterministic mean-allocation shift. An exploratory real-data pilot with GW230529_181500 and SDSS DR18 shows strong catalogue-selection sensitivity and is not a validated H0 measurement.

## 1. Introduction

Dark sirens infer cosmological parameters from gravitational-wave events without electromagnetic counterparts, using galaxy catalogues. Finite catalogues introduce realisation noise. Clustered host populations complicate variance estimation. We verify these effects empirically.

## 2. Methods

- Simulation: finite-catalogue dark-siren estimator with parent allocation (fixed quota vs multinomial), R=400 replicates.
- Clustered design: m=2/4/8 clusters, R=300 replicates, methods: diagonal, whole_block, whole_block_true_phi, cluster_jackknife, cluster_bootstrap_fpc, cluster_bootstrap_raw.
- Real-data pilot: GW230529_181500 PE samples (4,186) from Zenodo; SDSS DR18 spectroscopic (3,154) and photometric (3,691) galaxies in the 99% sky box.

## 3. Results

### 3.1 Cluster variance

Whole-block ratios: 0.479 (m=2), 0.502 (m=4), 0.530 (m=8). Cluster jackknife: 0.892, 0.969, 1.092. Jackknife ratios are within ~1.4 Monte Carlo standard errors of nominal. Whole-block is clearly inadequate.

### 3.2 Allocation bias

At N_p=400: fixed_quota total -0.803 = -0.711 (allocation) + -0.091 (nonlinear). Multinomial: +0.230 = 0 + 0.230. Bias oscillates with N mod 32.

### 3.3 Real-data pilot

Sky-weighted spec median z: 0.083 (bootstrap SD 0.00133). Exploratory flat-prior H0 median: ~171. Not a validated measurement. Strong catalogue-selection sensitivity.

## 4. Discussion

The results are cautionary. Whole-block variance is inadequate for clustered designs. Allocation design dominates bias. Real-data feasibility is demonstrated but not validated. External review and complete selection modelling are required.

## 5. Limitations

- No validated cluster variance estimator for general nonlinear designs.
- Single event; no multi-event combination.
- SDSS spectroscopic incompleteness uncorrected.
- Proper dark-siren likelihood not implemented.
- No independent human review obtained.
# 06 — Realistic synthetic stress tests

**Data type: SYNTHETIC ONLY.** No observational catalogue or real GW data was analysed. Code: `code/stage6_stress.py`; outputs: `results/stage6_A_spatial.csv`, `stage6_B_magnitude.csv`, `stage6_C_redshift_error.csv`, `stage6_D_completeness.csv`, `stage6_E_combined.csv`, `stage6_summary.json`. Roots use tolerances `xtol=1e-10`, `score_tol=1e-9`; seeds 2026122906/16/26/36/46. Failed fits are retained and counted as misses. A first buggy Stage VI run in which spatial tiles were independent of redshift bin is preserved under `results/superseded_stage6_tile_independent/`; it is superseded by the spatially clustered design below.

Design: K=32 equal-probability redshift bins of Beta(2,5) on [0,0.5], H0=70, s_rel=0.15, N=1600, n_e=500, T=40 sky tiles, validation sample 20,000, target host distribution uniform over bins. Tiles are spatially clustered in redshift (tile is tied to bin neighbourhood); sky/tile completeness varies smoothly. Coverage is **unconditional**: any failed fit counts as a miss. The variance estimate used in intervals is event variance plus diagonal (or tile-block where stated); ratios of catalogue variance alone are not the interval performance and are not used as coverage evidence.

## A. Spatial clustering and dependent inclusion

Two designs with the same tile-level marginal completeness: (i) independent Bernoulli galaxy inclusion (π_i=q_tile), (ii) whole-tile selection (R_tile~Bernoulli(q_tile), all galaxies in selected tiles included). N=1600, n_e=500, R=250, known-π Hájek estimator. `V_diag` is the independent-unit linearised variance; `V_tile` is the tile-cluster linearised variance.

| Design | Mode | Bias H | Emp Var H | mean V_diag | mean V_tile | mean V_event | Coverage (diag) | Coverage (tile) | ESS |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Independent | oracle | 0.179 | 2.883 | 0.676 | 1.888 | 2.262 | 0.928 | 0.980 | 640 |
| Independent | raw | 0.179 | 2.883 | 0.676 | 0.302 | 2.262 | 0.928 | 0.920 | 640 |
| Tile-dependent | oracle | 0.071 | 7.223 | 0.495 | 2.671 | 2.529 | **0.808** | **0.884** | 786 |
| Tile-dependent | raw | -0.351 | 6.593 | 0.390 | 0.595 | 2.475 | 0.824 | 0.840 | 855 |

Finding: with tile-dependent inclusion the empirical variance of H rises from 2.88 to 7.22, while the diagonal variance estimate stays about 0.5, so design coverage falls from 0.928 to 0.808 (MCSE 0.025). The tile-block variance improves coverage to 0.884 but still understates the empirical variance (total mean estimate 5.20 vs 7.22); the linearised tile formula is not a full correction for this nonlinear pipeline. Under independent inclusion, the tile-block estimate is conservative (coverage 0.980). Raw weighting adds bias (-0.35) under dependent selection.

## B. Magnitude-dependent completeness and redshift-only weight misspecification

Inclusion probability depends on apparent magnitude (which depends on true z and a scatter in absolute magnitude) and sky tile completeness. Three analyses on the same catalogues/events: raw (no weights), oracle (true unit inclusion probabilities known), zfit (weights from a redshift-only quadratic logistic model fitted on a 20,000 validation sample). R=250.

| Mode | Bias H | Emp Var | mean V_diag | mean V_event | Coverage (diag) | ESS |
|---|---:|---:|---:|---:|---:|---:|
| raw | -5.088 | 2.989 | 0.515 | 2.329 | 0.156 | 760 |
| oracle | 0.086 | 5.513 | 2.880 | 2.357 | 0.936 | 423 |
| zfit | 0.508 | 3.244 | 1.024 | 2.327 | 0.940 | 716 |

Findings: ignoring magnitude selection (raw) gives a large bias (-5.1) and coverage 0.156. Known-π inverse weighting removes bias (0.09, within ~0.75 MCSE of the mean). A redshift-only estimated weight model is **misspecified** and leaves a detectable positive bias +0.51 (MCSE of mean about 0.11) and a catalogue variance estimate of 1.02 versus empirical catalogue variance about 0.91; total interval coverage remains 0.940 (MCSE 0.015) in this event-dominated regime, so coverage alone does not reveal the misspecification. ESS drops from 760 (raw) to 423 (oracle); zfit uses less variable weights (ESS 716) and therefore understates the true design variability; the 0.51 bias is the clearest signal.

## C. Galaxy redshift measurement error

Constant completeness π=0.4, uniform hosts; catalogue redshifts get Gaussian error σ_z(1+z) before binning; events use true redshifts. R=250.

| σ_z | Bias H | Emp Var | mean V_diag | mean V_event | Coverage (event only) | Coverage (event+diag) | ESS |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.041 | 3.033 | 0.674 | 2.231 | 0.900 | 0.940 | 639 |
| 0.01 | 0.123 | 2.800 | 0.660 | 2.224 | 0.916 | 0.948 | 642 |
| 0.02 | 0.691 | 3.228 | 0.678 | 2.303 | 0.884 | 0.936 | 639 |
| 0.04 | 2.380 | 3.054 | 0.667 | 2.495 | 0.656 | **0.724** | 640 |

Finding: photo-z binning creates bias that grows with σ_z: +2.38 at σ_z=0.04 (~1.4 MCSE of the mean, but coverage drops to 0.724 with MCSE 0.028). The thinning-variance formula does not account for redshift-measurement error; bias is the main failure mode, not an increase in catalogue variance (empirical variance stays ~2.8–3.2). This is expected: the estimator targets the binned observed-z distribution, not the true-z distribution.

## D. Varying completeness (constant independent thinning)

N=1600, n_e=500, R=200, known π, raw histogram; target uniform p.

| π | Bias H | Emp Var | mean V_diag | ESS | Coverage (event+diag) | Fail rate |
|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.696 | 11.945 | 9.531 | 80 | 0.950 | 0.0 |
| 0.10 | 0.268 | 7.877 | 4.021 | 160 | 0.910 | 0.0 |
| 0.20 | 0.185 | 3.907 | 1.789 | 319 | 0.985 | 0.0 |
| 0.40 | 0.163 | 2.945 | 0.666 | 642 | 0.945 | 0.0 |
| 0.70 | 0.025 | 3.206 | 0.192 | 1120 | 0.915 | 0.0 |
| 1.00 | 0.266 | 2.721 | 0.000 | 1600 | 0.870 | 0.0 |

Findings: no fit failed even at π=0.05, but ESS falls to 80 and the catalogue variance estimate grows as expected. Coverage stays roughly nominal at low π (MCSE 0.015–0.016) except π=1 (0.870, MCSE 0.024, about 3 MCSE below nominal); π=1 has the same estimator as the event-only analysis, so the 0.87 result should be checked with more replications and is not explained by thinning. At π=0.1 and 0.7 coverage is 0.91–0.92. The variance estimate is biased low at π=0.1 (mean Vcat 4.02 vs empirical total minus event about 5.3) and high at π=0.2 (1.79 vs about 1.56). This shows finite-sample variance-estimator error remains important at very low completeness.

## E. Combined 2×2×2 misspecification (single analysis pipeline: redshift-only weights + diagonal variance)

Factors: magnitude-selection weights (off/on), tile-dependent spatial selection (off/on), redshift error σ_z=0.03 (off/on). N=1600, n_e=400, R=150 per cell. Selected results for the `zfit` pipeline (raw comparator in parentheses where informative).

| Cell (mag, spatial, photo) | Bias zfit | Emp Var | mean V_diag | Coverage zfit (diag) | Bias raw | Coverage raw |
|---|---:|---:|---:|---:|---:|---:|
| 0,0,0 (baseline) | -0.676 | 3.562 | 0.655 | 0.900 | -0.179 | 0.920 |
| 0,0,1 | 1.195 | 4.063 | 0.652 | 0.873 | 1.312 | 0.860 |
| 0,1,0 | 0.325 | 6.460 | 0.453 | 0.833 | -0.171 | 0.827 |
| 0,1,1 | 2.484 | 4.366 | 0.277 | **0.673** | 1.089 | 0.887 |
| 1,0,0 | 0.204 | 4.281 | 1.024 | 0.927 | -5.231 | 0.207 |
| 1,0,1 | 0.820 | 4.205 | 0.874 | 0.913 | -3.808 | 0.467 |
| 1,1,0 | 1.908 | 7.008 | 0.679 | **0.740** | -1.001 | 0.827 |
| 1,1,1 | 1.580 | 5.670 | 0.868 | 0.807 | 0.249 | 0.880 |

Findings: the baseline 0,0,0 cell has coverage 0.900 (MCSE 0.024), within about 2 MCSE of nominal, with a non-zero baseline bias (-0.68, about 2.7 MCSE of the mean) that reflects validation-weighted finite-sample noise; this is a weak point of the pipeline and warrants more replications. The largest degradation is the **combination of magnitude selection and spatial tile dependence**: `(1,1,0)` gives bias +1.91 and coverage 0.740, and `(1,1,1)` gives bias +1.58 and coverage 0.807. Spatial dependence alone (`0,1,0`) drops coverage to 0.833; photo-z alone (`0,0,1`) to 0.873. The diagonal variance misses the clustering term in all spatial cells, and the redshift-only weight model cannot recover the tile/magnitude dependence. No single factor explains all degradation: combined spatial dependence plus weight misspecification is the largest.

## Scope and limitations

These are deliberately simplified synthetic departures, not a realistic survey simulation. They show which assumptions fail and in which direction; they do **not** validate any estimator on real astronomy catalogues. All failure rates were zero in the runs reported here; this does not mean the solver is infallible—solvers can fail at boundaries or with zero-weight bins, and Stage V/E tests of resampling report failure handling. MCSE of coverage is about 0.015–0.035, so small coverage deviations in individual cells are not significant. Runs are kept under fixed seeds and can be repeated with the scripts.

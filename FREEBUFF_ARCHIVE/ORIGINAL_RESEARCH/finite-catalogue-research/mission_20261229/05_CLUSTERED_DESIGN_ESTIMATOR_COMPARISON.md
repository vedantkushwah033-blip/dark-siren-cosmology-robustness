# 05 — Clustered-design estimator comparison

Code: `code/stage5_clustered.py`. Outputs: `results/stage5_main.csv`, `stage5_cluster_size_sensitivity.csv`, `stage5_summary.json`, `stage5_stdout.txt`. Synthetic only. Seeds: main 2026122905, sensitivity 2026122915. Root tolerances `xtol=1e-10`, `score_tol=1e-9`.

## 1. Design and methods

- 128 clusters, 4 clusters per redshift bin (K=32); clusters sampled without replacement: m_c=64 selected, π=0.5, FPC=0.5. Each selected cluster has m identical-bin galaxies: N_p=128m; N ranges 256–4096 over m∈{2,4,8,16,32}. n_e=500 events per replicate, drawn from the uniform host-bin distribution. Main comparison: m=4, R=200, bootstrap B=60. Cluster-size sensitivity: m=2,4,8,16,32; m=4 uses the main R=200 results; other m use R=80, B=30 (coarse).
- Methods:
  1. **Diagonal Bernoulli**: selected-unit sum Σ(1−π)φ̂²/(π²N²) — ignores clustering.
  2. **Whole-block**: (1−f)·var(φ̂_selected_clusters, ddof=1)/m_c, with φ̂ at the realised q̂.
  3. **Whole-block true-φ benchmark**: same with oracle φ at H0 (not implementable in practice; reported only as a benchmark).
  4. **Cluster jackknife**: delete-one-cluster, refit the full nonlinear score root, (1−f)(m_c−1)/m_c Σ(Ĥ_(−j)−mean)².
  5. **Cluster bootstrap FPC-scaled**: B resamples of clusters with replacement, refit each time, (1−f)·Var_b(Ĥ*_b).
  6. **Cluster bootstrap raw**: same without FPC (diagnostic only).
- Every interval is Ĥ ± 1.96·sqrt(V_method + V_event). **Unconditional coverage** counts any failed primary or resampling fit as a miss. Failure rule: a primary failure fails all methods; one failed jackknife delete-one or bootstrap resample fails that method's variance and its coverage is a miss. No failure occurred in these runs (0/200 primary; 0/200 jackknife reps; 0/200 bootstrap reps for main; 0 in sensitivity), so failure rate is 0.000 everywhere. This is reported, not hidden; rare fits can still fail, but they were not observed here.

## 2. Main comparison (m=4, N=512, n_e=500, R=200, B=60)

Point estimate H̃: mean bias **+0.505** (H0=70; MCSE of mean ≈0.24), empirical variance **11.406** (empirical SD 3.377).

| Method | Mean V̂ | Var-est bias (V̂−empVar) | SD ratio | Var ratio | Uncond. coverage (±MCSE) | Cond. coverage | Time/rep (s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Diagonal Bernoulli | 1.413 | −9.993 | 0.352 | 0.124 | **0.775 ± 0.030** | 0.775 | 0.00001 |
| Whole-block (φ̂) | 5.742 | −5.664 | 0.710 | 0.503 | **0.900 ± 0.021** | 0.900 | 0.00002 |
| Whole-block (true φ) | 4.987 | −6.419 | 0.661 | 0.437 | 0.890 ± 0.022 | 0.890 | 0.00002 |
| Cluster jackknife | 10.452 | −0.954 | 0.957 | 0.916 | **0.925 ± 0.019** | 0.925 | 0.153 |
| Cluster bootstrap FPC | 8.550 | −2.856 | 0.866 | 0.750 | **0.940 ± 0.017** | 0.940 | 0.204 |
| Cluster bootstrap raw | 17.100 | +5.695 | 1.224 | 1.499 | 0.965 ± 0.013 | 0.965 | 0.204 |

Key findings:

- The diagonal Bernoulli variance is catastrophically wrong under cluster sampling: variance ratio 0.124, coverage 0.775. This is expected from cluster-sampling theory and confirms the old dossier's qualitative warning on an independent implementation and design.
- Whole-block with estimated φ̂ also underestimates: variance ratio 0.503, coverage 0.900; even the oracle-φ block ratio is 0.437 and coverage 0.890. The linearised block formula does not capture the nonlinear refit variance.
- Cluster jackknife has the best variance ratio (0.916, SD ratio 0.957) and coverage 0.925, but coverage is still ~2.5 percentage points below 0.95 (about 1.3 MCSE) and the variance is 8% low.
- Cluster bootstrap with FPC scaling is slightly conservative on coverage (0.940) but its variance is 25% low; raw bootstrap overestimates variance by 50% and over-covers (0.965).
- Computational cost: jackknife is ~0.15 s/rep and bootstrap (B=60) ~0.20 s/rep; the analytic estimators are computationally negligible. Jackknife and bootstrap cost is dominated by refitting the nonlinear score root.
- **No method is validated.** In particular, a correct theoretical formula for the linearised functional (whole-block) is not sufficient on the actual nonlinear pipeline. The jackknife is the best of these methods but does not clearly attain nominal coverage.

## 3. Cluster-size sensitivity (coarse R=80, B=30 for m≠4)

| m | N_p | Method | Mean V̂ | Emp Var | SD ratio | Var ratio | Uncond. coverage (±MCSE) |
|---:|---:|---|---:|---:|---:|---:|---:|
| 2 | 256 | Diagonal | 2.831 | 12.674 | 0.473 | 0.223 | 0.813 ± 0.044 |
| 2 | 256 | Whole-block | 5.752 | 12.674 | 0.674 | 0.454 | 0.888 ± 0.036 |
| 2 | 256 | Jackknife | 12.138 | 12.674 | 0.979 | 0.958 | 0.913 ± 0.032 |
| 2 | 256 | Bootstrap FPC | 8.928 | 12.674 | 0.839 | 0.704 | 0.950 ± 0.024 |
| 4 | 512 | Diagonal | 1.413 | 11.406 | 0.352 | 0.124 | 0.775 ± 0.030 |
| 4 | 512 | Whole-block | 5.742 | 11.406 | 0.710 | 0.503 | 0.900 ± 0.021 |
| 4 | 512 | Jackknife | 10.452 | 11.406 | 0.957 | 0.916 | 0.925 ± 0.019 |
| 4 | 512 | Bootstrap FPC | 8.550 | 11.406 | 0.866 | 0.750 | 0.940 ± 0.017 |
| 8 | 1024 | Diagonal | 0.666 | 13.844 | 0.219 | 0.048 | 0.675 ± 0.052 |
| 8 | 1024 | Whole-block | 5.410 | 13.844 | 0.625 | 0.391 | 0.838 ± 0.041 |
| 8 | 1024 | Jackknife | 10.074 | 13.844 | 0.853 | 0.728 | 0.875 ± 0.037 |
| 8 | 1024 | Bootstrap FPC | 7.748 | 13.844 | 0.748 | 0.560 | 0.875 ± 0.037 |
| 16 | 2048 | Diagonal | 0.326 | 9.487 | 0.185 | 0.034 | 0.788 ± 0.046 |
| 16 | 2048 | Whole-block | 5.305 | 9.487 | 0.748 | 0.559 | 0.900 ± 0.034 |
| 16 | 2048 | Jackknife | 10.381 | 9.487 | 1.046 | 1.094 | 0.913 ± 0.032 |
| 16 | 2048 | Bootstrap FPC | 8.643 | 9.487 | 0.954 | 0.911 | 0.938 ± 0.027 |
| 32 | 4096 | Diagonal | 0.164 | 12.776 | 0.113 | 0.013 | 0.638 ± 0.054 |
| 32 | 4096 | Whole-block | 5.327 | 12.776 | 0.646 | 0.417 | 0.925 ± 0.029 |
| 32 | 4096 | Jackknife | 11.548 | 12.776 | 0.951 | 0.904 | 0.963 ± 0.021 |
| 32 | 4096 | Bootstrap FPC | 8.483 | 12.776 | 0.815 | 0.664 | 0.963 ± 0.021 |

Findings: the diagonal variance falls approximately as 1/m (2.83, 1.41, 0.67, 0.33, 0.16 for m=2→32) while the empirical variance stays ~9.5–13.8; diagonal coverage therefore remains poor and degrades with larger m. Whole-block and cluster methods are approximately invariant to m (as expected because they operate on the cluster-level bin distribution), though finite empirical variance varies with R=80 noise. Coverage MCSEs at R=80 are 0.021–0.054, so the m-sensitivity coverage differences are mostly not significant; the clear result is the 1/m collapse of the diagonal estimator. For raw bootstrap, the diagnostic mean V̂ also stays ~15–18 (over-estimating).

## 4. Honest negative conclusion

Under clustered catalogue selection, none of the compared estimators is reliable across the tested nonlinear design. Diagonal is invalid; whole-block linearisation understates variance by about half; cluster jackknife gives the closest variance (ratio 0.92) and coverage 0.925 but still misses nominal coverage; FPC bootstrap understates variance by 25% while reaching 0.940 coverage; raw bootstrap overstates. More replications (R>500) are needed to resolve coverage near 0.95 with adequate precision. Do not present any of these as a validated correction for nonlinear dark-siren inference.

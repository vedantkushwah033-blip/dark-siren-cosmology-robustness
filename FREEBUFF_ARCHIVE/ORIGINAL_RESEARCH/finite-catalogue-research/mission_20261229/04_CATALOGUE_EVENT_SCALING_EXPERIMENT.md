# 04 — Catalogue versus event scaling experiment

Code: `code/stage4_scaling.py`. Outputs: `results/stage4_grid.csv`, `stage4_completeness.csv`, `stage4_distribution.csv`, `stage4_summary.json`, `stage4_stdout.txt`. Synthetic only. Seeds: main 2026122904, completeness 2026122914, distribution 2026122924. Root tolerances: `xtol=1e-10`, `score_tol=1e-9`, bracket [15,250]; oracle/nq=64. All 300×25 = 7,500 main fits succeeded (0 failures); sensitivity fits also all succeeded.

Design: N_p ∈ {400, 800, 1600, 3200, 6400}; n_e ∈ {100, 300, 1000, 3000, 10000}; π=0.4; K=32; H0=70; s_rel=0.15. For each N_p, 300 catalogue draws are made (R=300; MCSE of variance ≈8.2%, coverage MCSE ≈0.029). Independent events are drawn once per catalogue and nested prefixes are used for the n_e cells. H*(q) empirical catalogue variance is measured separately from Hhat total variance. R=200 for completeness and distribution sensitivity (variance MCSE ≈10.1%, coverage MCSE ≈0.035).

## 1. Does catalogue uncertainty decrease with N_p? Scaling check

| N_p | Empirical Var(H*) | Empirical SD(H*) | Oracle linearised Vcat | N_p × empirical Vcat | N_p × oracle Vcat |
|---:|---:|---:|---:|---:|---:|
| 400 | 2.263 | 1.504 | 2.361 | 905.2 | 944.4 |
| 800 | 1.035 | 1.017 | 1.181 | 827.7 | 944.4 |
| 1600 | 0.574 | 0.758 | 0.590 | 918.7 | 944.4 |
| 3200 | 0.255 | 0.505 | 0.295 | 814.8 | 944.4 |
| 6400 | 0.148 | 0.385 | 0.148 | 947.0 | 944.4 |

- OLS of log empirical Var(H*) on log N_p: slope **−0.989 ± 0.034** (expected −1).
- OLS of log empirical SD(H*) on log N_p: slope **−0.495 ± 0.017** (expected −0.5).
- Variance and SD are reported separately; the SD slope is half the variance slope, as expected from SD = sqrt(Var).
- The empirical catalogue variance is close to the oracle linearised value at each N; N×Vcat is roughly constant (815–947 vs oracle 944), with deviations comparable to the ~8% MCSE. Note N_p=400 H*(q) has mean bias −0.81 (MCSE of mean ≈0.09) — a small-N nonlinearity/quadrature effect not present at larger N; it is a warning that the first-order approximation is not exact at the smallest N.

## 2. Does catalogue uncertainty stay constant as n_e increases?

For fixed N_p, the empirical total variance of Hhat falls to a floor as n_e grows. For N_p=1600: empirical total variance 10.93 (n_e=100), 3.77 (300), 1.43 (1000), 0.936 (3000), 0.693 (10000); mean V_event falls 11.14 → 0.109 while mean V_cat_diag stays about 0.60–0.97 (at n_e=100 the plug-in Vcat is noisy because phi is evaluated at a poor fit). The same pattern holds at all N_p. Thus catalogue uncertainty does not decrease with event count; event uncertainty does.

## 3. Crossover where event uncertainty becomes smaller than catalogue uncertainty

Crossover estimate: ne* = tau2_event_plug / Vcat_emp(H*), with 2000 bootstrap resamples over whole catalogue replicates for the uncertainty interval.

| N_p | ne* estimate | Bootstrap median | 95% bootstrap interval | Bootstrap SD | ne*/N_p |
|---:|---:|---:|---|---:|---:|
| 400 | 454 | 447 | [316, 593] | 70 | 1.14 |
| 800 | 1196 | 1215 | [869, 1619] | 192 | 1.49 |
| 1600 | 1803 | 1739 | [1376, 2184] | 208 | 1.13 |
| 3200 | 4127 | 4136 | [3304, 5186] | 477 | 1.29 |
| 6400 | 6711 | 6693 | [5632, 8089] | 627 | 1.05 |

Findings: the crossing grows roughly linearly with N_p (ne*/N_p between 1.05 and 1.49), consistent with Vcat ∝ N_p^-1 and Vevent ∝ n_e^-1. The 95% intervals are wide (about ±30–40% of the estimate); a single crossing number is not precise. The event-only interval coverage falls from ~0.9 at small n_e to ~0.3–0.5 at n_e=10000; the design interval coverage stays 0.93–0.97 across the grid (MCSE 0.010–0.015), so ignoring catalogue variance is not a small error once event noise is below catalogue noise.

## 4. Completeness sensitivity (N_p=1600, R=200)

| π | Vcat empirical | Vcat oracle | tau2_event plug | ne* estimate | Design coverage range over n_e |
|---:|---:|---:|---:|---:|---|
| 0.1 | 4.337 | 3.542 | 1574.5 | 363 | 0.925–0.935 |
| 0.2 | 1.591 | 1.574 | 1443.6 | 907 | 0.900–0.955 |
| 0.4 | 0.586 | 0.590 | 1118.4 | 1907 | 0.925–0.970 |
| 0.7 | 0.187 | 0.169 | 1025.5 | 5488 | 0.915–0.965 |
| 1.0 | ~0 | 0 | 1158.1 | infinite | 0.920–0.965 |

The crossing increases with π (more complete catalogue → lower Vcat → need more events to beat it), as predicted by ne* ∝ π/(1−π) at fixed N; at π=1 the catalogue term is zero and no finite crossover exists. At π=0.1 the empirical catalogue variance exceeds the oracle by ~22%, showing the linearised formula is less accurate at low completeness; design coverage nevertheless remains 0.925–0.935 at this N. Completeness changes ne* by more than an order of magnitude between π=0.1 and π=0.7, while the N_p^-1 scaling of Vcat holds at fixed π.

## 5. Galaxy-distribution sensitivity (N_p=1600, π=0.4, R=200)

| Distribution | Vcat empirical | Vcat oracle | N×Vcat oracle | tau2_event plug | ne* estimate |
|---|---:|---:|---:|---:|---:|
| Beta(2,5) baseline | 0.616 | 0.590 | 944 | 1160 | 1883 |
| Beta(1,3) low-z | 0.378 | 0.348 | 556 | 1102 | 2915 |
| Uniform Beta(1,1) | 0.191 | 0.197 | 315 | 540 | 2824 |
| Beta(5,2) high-z | 0.141 | 0.143 | 228 | 350 | 2475 |

Conclusions are sensitive to the underlying redshift distribution: Vcat at fixed N_p differs by a factor ~4 (0.14 to 0.62), and ne* differs by a factor ~1.5 (1883 to 2915) across these four distributions. Design coverage remains mostly 0.89–0.98 across distributions and n_e (MCSE 0.024–0.030), with a few cells at 0.89–0.91 at n_e=100. The N_p^-1 law was checked only for the baseline distribution in this run; the 1600/N ratio differs across distributions, so any quantitative crossover claim must be distribution-specific.

## 6. Summary and limits

- Answers: yes, catalogue uncertainty decreases as N_p^-1 (empirical slopes consistent with −1 and −0.5 for variance and SD); it is approximately constant in n_e; event uncertainty eventually falls below it; the crossover scales roughly linearly with N_p and strongly with completeness; galaxy distribution changes the constants by factors of several.
- Limitations: all synthetic; one quadrature order (nq=64); R=300 limits variance precision to ~8%; nested event prefixes induce correlation across n_e cells (marginal MCSEs remain valid, but crossing intervals from replicate bootstrap are approximate); no real catalogue or survey selection function; the small-N bias at N=400 is unresolved and deserves a dedicated nonlinearity check.

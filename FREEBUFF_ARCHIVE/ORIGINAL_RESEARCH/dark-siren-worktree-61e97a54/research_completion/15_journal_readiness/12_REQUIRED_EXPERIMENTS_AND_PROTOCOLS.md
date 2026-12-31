# 12 — Required experiments and protocols (**none executed; all need approval**)
Common rules: new master seed per experiment; protocol, scripts and thresholds hashed before the run; thresholds placed ≥3 Monte Carlo standard errors from analytic predictions (lesson of H2); report all failures; Monte Carlo SE = √(p(1−p)/R).
| ID | Experiment | Hypothesis | Estimand | Design | Key factors | Estimators | Replicates (justification) | Primary metrics | Cost | Essential? |
|---|---|---|---|---|---|---|---|---|---|---|
| EB | Hájek with fitted weights (F) | Var Ĥ = V_cat+E[gᵀΣg]+cross within 5% | H(β*) | catalogue size N_cat∈{500,2000}, n∈{100,300,1000}, steep/flat π | oracle, plug-in, decomposed | 5,000 per cell (SE of variance ratio ≈1–2%) | variance ratio, coverage of Ĥ | medium | **Essential** |
| EC | Finite-parent Design I (I) | Var β̂ ≈ (1−n/N)·sandwich | β_P | N, M=⌈N·g⌉, n | FPC with M vs N | 5,000 | coverage, ratios | medium | **Essential** |
| ED | Penalised MAP (G) | bias O(1/n); sandwich valid | β* | n grid, λ grid | MAP + centred sandwich | 5,000 | bias×n, variance ratio | low | Essential |
| EE | Rare inclusion / positivity (E,H) | sandwich degrades with small π | β*, Ĥ | π_min∈{0.01,0.05,0.2} | MAP vs MLE, trimmed weights | 5,000 | failure rate, coverage, ESS | medium | Important |
| EF | Misspecification stronger (B) | model-based vs sandwich separate | β* | γ∈{1,2,3}, degree 1 | model vs sandwich | 5,000 | coverage gap | low | Important |
| EG | Exact enumeration tiny frame (file 08) | Prop 5 / penalised MAP exact | β_F | M=8, n=4 | exact | none (exact) | exact bias, variance | trivial | Optional but cheap |
| EH | Design vs model-based uncertainty (K) | posterior ≠ design variance under misspecification | β* | Laplace posterior vs sandwich | | 2,000 | coverage | low | Optional |
| EI | Real-data demonstration | usefulness | public admin/validation data | | | — | — | high effort | Needed for JSSAM Applications |
Independent re-execution of Experiment A from raw files is a precondition for any of these (P0 reproducibility). Replication counts are set by the SE targets above, not by a wish to look impressive.

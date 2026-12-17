# Independent reproduction report, Experiments A–D (2026-12-17)
Authorised scope: reproduce A–D with existing seeds; no new design, no new sweeps. Code: `usresp_darksiren/repro_indep/` (indep.py, repro_check_units.py, repro_run.py). Outputs: `usresp_darksiren/results/repro_indep/` (40 JSON files, one per cell). Original outputs were only read, never modified.

## What "independent" means here (and does not)
Re-written from the model definition without importing or calling exp2/, hh_model.py or any repo function: log-likelihood (explicit truncated-normal mixture, logsumexp), posterior CDF/quantiles (scipy cumulative_trapezoid), PIT (erfc-based Φ), KS and CvM statistics, bootstrap refit, coverage bookkeeping and cell summaries. Components were unit-checked against scipy.stats (truncnorm density and CDF, ks_1samp, cramervonmises, a normal-quantile test): density difference 8.9e-16, PIT 2.2e-16, KS and CvM 0.
Shared by necessity: the model definition, priors, grids, statistics definitions, and the random-number protocol (numpy default_rng(seed) and the order of draws), since reproducing "with the same seeds" means the same random stream. Consequences: this verifies the implementation (arithmetic, bookkeeping, numerical methods), NOT the experimental design or the model choices. A conceptual error in the shared definitions would be reproduced. It is not reproduction by another author. Parameters and seeds were read from each original file's recorded metadata.

## Results
| Experiment | Cells | Replicates compared | Result |
|---|---|---|---|
| B (truth/z_h generality, 2,000 reps) | 10 of 10 | all | all summary metrics agree; max absolute difference 1.4e-14 |
| C (prior-averaged, 4,000 reps) | 12 of 12 | all | max difference 7.1e-15 (coverage, width, edge fraction, binned coverage and counts) |
| D (prior [40,100], 4,800 reps) | 12 of 12 | all | max difference 2.5e-14 |
| A (detection, B=200 bootstrap) | 6 of 6 cells | FIRST 300 of 2,000 replicates per cell, all four n | 0 mismatches in coverage indicators, KS, CvM, θ̂ and both bootstrap p-values across 6 cells × 4 n × 300 reps; max difference in continuous quantities 5.7e-13 |
Experiment A was not re-run for all 2,000 replicates: an independent run costs about 25–40 min per cell (measured trial 6.9 s for 6 reps under load), i.e. several times the original 61 min total, which exceeded your instruction to avoid expensive simulations. The first 300 replicates per cell are exact because the random stream is sequential (the pool is drawn first, then bootstrap draws replicate by replicate). The remaining 1,700 replicates per cell are not independently reproduced. Full A reproduction (about 2.5–4 CPU-hours) is available if you approve it.
No discrepancy, numerical or logical, was found, so nothing in the manuscript needs to change. Disagreement was at floating-point level only; no coverage indicator or test decision differed.

## Verdict for the manuscript's reproduction table
Experiments B, C, D: re-implemented and reproduced for every cell (same code author, shared RNG protocol). Experiment A: re-implemented; reproduced for the first 300 of 2,000 replicates per cell. The manuscript's Table "Reproduction status" currently says B–D were "not independently re-implemented"; that sentence is now out of date and should be updated after you approve the wording (the submission PDFs have not been changed).

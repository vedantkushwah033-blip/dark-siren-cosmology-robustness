# Paper 2 — independent sharp-certificate replication synthesis (720,000 draws)

**Date:** 2026-12-06  
**Branch:** `research/paper2-finite-validation-uncertainty-20261205`

## 1. Purpose

This record compares two separately seeded 360,000-draw datasets using the analytically sharpened global logistic Hessian derivative constant
[
c_* = \sup_\eta |q'(\eta)|=\sqrt3/18,
\quad q(\eta)=p(\eta)(1-p(\eta)).
]
The first dataset is the second-seedset 10,000-replicate ledger, on which the sharp condition was applied by deterministic post-hoc reclassification. The second dataset is a fresh, independently generated fourth frame set whose simulation used the sharp constant directly. These are separate finite-frame experiments and should remain distinguishable in the paper.

## 2. Data sources and independent checks

**Dataset A — post-hoc sharp reclassification**
- Raw simulation: `research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_second_seedset_rep10000/`
- Six frames, 36 frame-by-(n) groups, (n=100,300,600,1000,1200,1350), 10,000 draws/cell.
- Full raw-ledger covariance reconstruction and original sample-Hessian certificate audit passed. The new sharp constant was then analytically reclassified on the exact same stored draws.
- Reclassification output: `sharp_certificate_reclassification.json`.

**Dataset B — fresh sharp-constant replication**
- Raw simulation: `research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_fourth_seedset_sharp_10000/`
- New frame seeds 20261224–20261229, same (M=1500), same six validation sizes and 10,000 draws/cell.
- The runner used (\sqrt3/18) directly. Its independent sample-Hessian audit passed all 36 groups and all 360,000 rows.

## 3. Combined sharp-certificate counts

| Quantity | Dataset A | Dataset B | Combined |
|---|---:|---:|---:|
| Attempts | 360,000 | 360,000 | **720,000** |
| Successful sample MLE fits | 349,287 | 347,904 | **697,191** |
| Failed fits | 10,713 | 12,096 | **22,809** |
| Sharp certificate passes | 863 | 1,130 | **1,993** |
| Pass rate over attempts | 0.2397% | 0.3139% | **0.2768%** |
| Pass rate among successful fits | 0.2471% | 0.3248% | **0.2859%** |

Across the two independent datasets, there were zero certified mathematical non-existence cases, zero certified numerical fit failures, and zero observed violations of the sharp deterministic remainder bound. The maximum observed remainder-to-bound ratios were 0.01634 in Dataset A and 0.01832 in Dataset B.

The global sharp sufficient condition is therefore non-vacuous but still very selective: it certifies fewer than 0.3% of successful fits overall in these datasets.

## 4. Validation-size pattern

Pooled descriptively over the 12 frame/validation-size cells at each (n):

| n | Attempts | Sharp-certificate passes | Pass rate |
|---:|---:|---:|---:|
| 100 | 120,000 | 9 | 0.0075% |
| 300 | 120,000 | 34 | 0.0283% |
| 600 | 120,000 | 77 | 0.0642% |
| 1000 | 120,000 | 257 | 0.2142% |
| 1200 | 120,000 | 495 | 0.4125% |
| 1350 | 120,000 | 1,121 | 0.9342% |

The pass fraction increases with the validation fraction in both frame sets. This is consistent with the certificate's role as a sufficient local-control condition, but does not establish a monotone theorem for arbitrary frames.

## 5. Strong finite-frame heterogeneity

The two reference frames account for 1,124 of 1,993 passes (56.4%) across 120,000 draws; the ten rare-event frames account for the other 869 passes across 600,000 draws.

- Reference-frame pooled pass fraction: 0.9367%.
- Rare-frame pooled pass fraction: 0.1448%.

This is substantial between-frame sensitivity. The combined 0.2768% is only a descriptive weighted average across the twelve realized frames, not a universal or frame-superpopulation probability.

## 6. Paper interpretation

The exact global derivative constant (\sqrt3/18) is preferable to the earlier (1/4) bound and has an independently replicated, nonzero but low certificate sensitivity. However, a better route remains the interval-sharp sample-specific bound of Section 20, which uses the actual finite-frame logits and only invokes the global maximum when a reachable interval contains a critical point.

The current global-sharp results support a conservative theorem candidate, not a useful general-purpose MLE-existence classifier. The interval-sharp experiment has a stronger preliminary standard audit (3,569/72,000 passes), but its full RNG replay/refit audit is a separate and still outstanding verification step. Its conclusions should be kept provisional until that audit completes.

All generated datasets, attempt-level records, manifests, checksums, audit JSON files and run records are stored on this Paper 2 branch. No main/default branch writes were used.

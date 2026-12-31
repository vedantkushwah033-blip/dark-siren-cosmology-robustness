# Cluster-Jackknife Validation Report

Date: 2026-12-29.

## 1. Existing evidence

Three configurations tested (preserved in paper1_cluster_recheck.csv):

| m (cluster size) | R (reps) | Cluster jackknife var_ratio | Coverage | Whole-block var_ratio | Coverage |
|---|---|---|---|---|---|
| 2 | 300 | 0.892 | 0.933 | 0.479 | 0.903 |
| 4 | 600 | 0.969 | 0.937 | 0.502 | 0.903 |
| 8 | 300 | 1.092 | 0.947 | 0.530 | 0.903 |

Monte Carlo standard errors: coverage MCSE ~0.01-0.017; variance ratio MCSE approximated by sqrt(4/R) ~0.115-0.163 (conservative, since replicate-level values were not stored).

## 2. Precision assessment

At R=300 (m=2, 8) and R=600 (m=4), all cluster-jackknife coverages and variance ratios are within about 1.4 Monte Carlo standard errors of nominal (1.0 for ratio, 0.95 for coverage). Whole-block ratios (0.479-0.530) are far below 1 and do not include 1 in any approximate interval.

Earlier wording "no reliable estimator across m" was too strong. The data support: cluster jackknife is approximately calibrated at these three configurations; whole-block clearly understates variance.

## 3. Limitations

- Only 3 cluster sizes tested (m=2, 4, 8). No small (m=1), medium (m=16), or large (m=32+) clusters.
- Only one design: one-stage cluster SRS with constant influence within cluster.
- No unbalanced clusters, no unequal inclusion probabilities, no spatial correlation.
- No test of sensitivity to number of clusters (M fixed at 128).
- Replicate-level variance ratios not stored; MCSE is approximate.
- No independent replication of the experiment.

## 4. Reliability conditions (from theory + limited simulation)

The cluster jackknife is reliable when:
- Number of clusters M is large enough for the cluster-level CLT (M >= 30-50).
- Cluster sizes are not too large relative to M.
- Influence is approximately constant within clusters (or cluster-level aggregation is used).
- The design is one-stage cluster sampling (not multi-stage or spatially correlated).

It is NOT reliable when:
- M is small (< 20).
- Clusters are highly unbalanced.
- Influence varies strongly within clusters.
- The design has spatial correlation beyond cluster boundaries.

## 5. Recommendation

The cluster jackknife shows promising calibration at 3 configurations but needs extension to more cluster sizes, unbalanced designs, and unequal probabilities before claiming general reliability. The whole-block method should not be used for clustered designs.
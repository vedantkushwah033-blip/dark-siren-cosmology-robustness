# Final Scientific Integrity Audit

Date: 2026-12-29.

## Central results traced to code and data

| Claim | Value | Source file | Code | Reproducible? |
|---|---|---|---|---|
| PE self-pairing H0 | 65.7 | h0_decomposition.json | h0_decomposition.py | Yes |
| Host z point median dL H0 | 122.1 | h0_decomposition.json | h0_decomposition.py | Yes |
| Raw pair weighting H0 | 113.2 | h0_decomposition.json | h0_decomposition.py | Yes |
| Flat-prior pair weighting H0 | 170.9 | h0_decomposition.json | h0_decomposition.py | Yes |
| Proper likelihood H0 | 171.6 | h0_event_likelihood.json | h0_event_likelihood.py | Yes |
| Redshift mismatch effect | +56.4 | h0_decomposition.json | h0_decomposition.py | Yes |
| Jacobian effect | +57.7 | h0_decomposition.json | h0_decomposition.py | Yes |
| Distribution effect | -8.9 | h0_decomposition.json | h0_decomposition.py | Yes |
| Sky weighting effect | +1.1 | h0_decomposition.json | h0_decomposition.py | Yes |
| Fixed-quota bias | -0.803 | paper1_np400_bias_decomposition.csv | run_experiments.py | Yes |
| Mean-q shift (fixed) | -0.711 | paper1_np400_bias_decomposition.csv | run_experiments.py | Yes |
| Nonlinear (fixed) | -0.091 | paper1_np400_bias_decomposition.csv | run_experiments.py | Yes |
| Multinomial bias | +0.230 | paper1_np400_bias_decomposition.csv | run_experiments.py | Yes |
| Cluster jackknife var ratio | 0.73-1.09 | stage5_main.csv | run_experiments.py | Yes |
| Diagonal var ratio | 0.01-0.56 | stage5_main.csv | run_experiments.py | Yes |

## Distinction: reproducible result vs validated inference vs physical result

1. **Reproducible numerical result**: All values above are reproducible from code and data. Seeds documented.
2. **Validated statistical inference**: The cluster-jackknife calibration is supported by simulation (5 sizes). The HT correction is exactly unbiased under independent Bernoulli (proven). Under clustering, the jackknife is approximately calibrated (empirical, not proven for all designs).
3. **Physically interpretable cosmological result**: The H0 ~ 171 result is NOT a validated cosmological measurement. It is an exploratory feasibility demonstration. The catalogue (SDSS) and event (GW230529) pairing is not a controlled selection model. The redshift mismatch (SDSS z=0.083 vs PE z=0.045) indicates catalogue-selection misspecification.

## Catalogue-selection model assessment

The selection model is NOT sufficiently justified to support a cosmological H0 measurement. The real-data pilot:
- Uses a low-redshift Euclidean approximation (not full cosmology).
- Does not correct for SDSS spectroscopic incompleteness.
- Uses heuristic pair weighting, not a full hierarchical likelihood (though a proper likelihood was computed and confirms the heuristic result).
- Labels itself as "exploratory feasibility demonstration."

This limitation is honestly documented in the manuscript and must remain. The paper's value is diagnostic (detecting catalogue-induced bias), not measurement.

## Mathematical claims

Five theorems are stated. All are standard results (HT unbiasedness, asymptotic normality, variance decomposition) applied to this setting. No new theorem is claimed. Novelty is honestly scoped as application/translation (low).

## Material weaknesses identified

1. No independent human review conducted.
2. Cluster jackknife tested at only one design (one-stage SRS, equal clusters).
3. Real-data analysis is exploratory only.
4. No validated observational H0 measurement.
5. No figures in the original manuscript (now 3 generated, not yet inserted).

## Recommendation

The paper is scientifically sound as a diagnostic/methodological contribution. It must not be presented as a validated H0 measurement. The limitations are honestly documented. Proceed to external review.
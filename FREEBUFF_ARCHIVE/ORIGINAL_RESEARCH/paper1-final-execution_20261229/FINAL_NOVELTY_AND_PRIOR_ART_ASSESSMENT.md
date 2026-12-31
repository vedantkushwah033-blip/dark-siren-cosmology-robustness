# Final Novelty and Prior-Art Assessment

Date: 2026-12-29.

## 1. Novelty map

| Component | Already in literature? | This paper adds | Novelty |
|---|---|---|---|
| Persistence of catalogue variance | Yes (two-sample plug-in theory) | Application to dark-siren H0 estimator | Low |
| Variance decomposition (catalogue + event) | Yes (law of total variance) | Explicit formula for dark-siren score | Low |
| Diagonal HT variance correction | Yes (HT 1952, Binder 1983) | Application to catalogue-plug-in estimator | None |
| Failure under clustering | Yes (Kish 1965, Cochran 1977) | Demonstration in dark-siren context | Low |
| Unequal probabilities | Yes (survey calibration theory) | Simulation demonstration | Low |
| Realistic mock validation | Partially (dark-siren methodology papers) | Synthetic demonstration | Moderate (application) |
| Real-data analysis | Yes (GWTC-3 dark-siren analyses) | Exploratory feasibility only | None (not validated) |

## 2. What a researcher can establish from this paper that they could not before

1. An explicit statement of the two-level variance decomposition for a dark-siren estimator with a catalogue plug-in, including the finite-population correction distinction.
2. A quantitative demonstration that the diagonal correction fails under clustered sampling (variance ratio ~0.03-0.53 vs 1.0).
3. A real-data feasibility demonstration showing strong catalogue-selection sensitivity (H0 ~ 171).

## 3. What is NOT novel

- The correction formula is standard HT linearization.
- The persistence theorem is standard two-sample theory.
- The variance decomposition is the law of total variance.
- The clustering failure is standard survey sampling.

## 4. Honest novelty claim

"Explicit finite-population variance analysis and design-based correction for catalogue-plug-in dark-siren estimators, with quantitative demonstration of failure under clustered sampling."

This is an application/translation contribution, not a new theorem or method. Suitable for an astronomy methods journal, not a general statistics journal.
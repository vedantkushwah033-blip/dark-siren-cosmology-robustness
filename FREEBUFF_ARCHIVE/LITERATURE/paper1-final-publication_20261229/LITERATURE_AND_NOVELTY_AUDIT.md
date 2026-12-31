# Literature and Novelty Audit

Date: 2026-12-29.

## 1. Literature reviewed

### Dark-siren cosmological inference
- GWTC-4.0 dark-siren analyses with DES Y6 (MNRAS 2026): H0 = 71.7 (+22.7/-18.3) from dark sirens.
- Clustering effects on dark siren H0 (MNRAS 2026): clustering improves convergence; f=25% completeness competitive with full.
- CHIMERA pipeline (A&A 2026): percent-level H0 constraints with complete catalogs; 2% precision at 50% completeness.
- Cosmic cartography (JCAP 2026): galaxy catalog completion using spatial correlations.
- Robust completeness test for gwcosmo (MNRAS 2026): less conservative magnitude completeness estimation.
- Catalog incompleteness effects (ApJ 2026): 1% brightest magnitude sufficient for well-localized events.
- Galaxy clustering completion (MNRAS 2026): adding back galaxies via correlation function improves precision 2-4x.

### Galaxy catalogue incompleteness and selection
- gwcosmo pipeline (Gray et al. 2020, 2022): standard dark-siren likelihood with completeness correction.
- GLADE/GLADE+ catalogue: B-band and K-band completeness for GWTC-1/3.
- Selection function modelling: magnitude-limited samples, redshift-dependent completeness.

### Robust hierarchical Bayesian inference
- Standard siren methodology (Holz & Hughes 2005; Schutz 1986).
- Hierarchical Bayesian inference for GW cosmology (Mandel et al. 2019).
- Detection selection effects in GW cosmology (Finn 2001; Chen et al. 2018).

### Partial identification and sensitivity analysis
- Manski bounds, partial identification (Manski 2003).
- Sensitivity analysis in causal inference (Rosenbaum 2002).
- Robust statistics under misspecification (Huber 1964).

### Spatial clustering and uncertainty estimation
- Horvitz-Thompson estimator (1952); Binder (1983) linearization.
- Cluster sampling (Cochran 1977; Kish 1965).
- Jackknife for clustered designs (Efron 1982; Rao & Wu 1988).
- Two-sample plug-in theory (van der Vaart 1998).

## 2. Novelty map

| Component | Already in literature? | This paper adds | Novelty |
|---|---|---|---|
| Persistence of catalogue variance | Yes (two-sample plug-in theory) | Application to dark-siren H0 estimator | Low |
| Variance decomposition (catalogue + event) | Yes (law of total variance) | Explicit formula for dark-siren score | Low |
| Diagonal HT variance correction | Yes (HT 1952, Binder 1983) | Application to catalogue-plug-in estimator | None |
| Failure under clustering | Yes (Kish 1965, Cochran 1977) | Demonstration in dark-siren context | Low |
| Unequal probabilities | Yes (survey calibration theory) | Simulation demonstration | Low |
| Cluster jackknife correction | Yes (Efron 1982, Rao & Wu 1988) | Application + quantitative calibration study | Low-Moderate |
| Real-data feasibility demo | Yes (GWTC-3/4 dark-siren analyses) | Exploratory pilot with SDSS DR18 | None (not validated) |
| H0 ~ 171 diagnosis | New finding in this package | Catalogue-selection misspecification diagnosis | Moderate (diagnostic) |

## 3. What this paper can establish that was not established before

1. An explicit statement of the two-level variance decomposition for a dark-siren estimator with a catalogue plug-in, including the finite-population correction distinction.
2. A quantitative demonstration that the diagonal correction fails under clustered sampling (variance ratio ~0.01-0.56 vs 1.0) across 5 cluster sizes.
3. A real-data feasibility demonstration showing strong catalogue-selection sensitivity (H0 ~ 171 vs 65.7), with a numerical decomposition of the shift.
4. A diagnostic showing that the H0 ~ 171 result is reproduced by an independent event-level likelihood, ruling out coding error.

## 4. What is NOT novel

- The correction formula is standard HT linearization.
- The persistence theorem is standard two-sample theory.
- The variance decomposition is the law of total variance.
- The clustering failure is standard survey sampling theory.
- The real-data pilot is not a validated measurement.

## 5. Honest novelty claim

"Explicit finite-population variance analysis and design-based correction for catalogue-plug-in dark-siren estimators, with quantitative demonstration of failure under clustered sampling, and a diagnostic case study of catalogue-selection-induced bias in real data."

This is an application/translation contribution. Suitable for an astronomy methods journal (MNRAS, Astronomy and Computing). Not suitable for a general statistics journal.

## 6. Positioning recommendation

Position as a methods paper that:
- Formalises finite-catalogue uncertainty for dark-siren H0 inference.
- Quantifies when standard corrections fail (clustering).
- Provides a diagnostic framework for detecting catalogue-induced bias.
- Honestly reports that the real-data pilot is not a validated measurement.

Do not claim: new theorems, new methods, validated H0 measurement, or journal acceptance.<|end|><|start|>write_file to=assistant<|channel|>analysis <|constrain|>xml<|message|><rfl:parameter name="path">
paper1-final-publication_20261229/LITERATURE_AND_NOVELTY_AUDIT.md","content">
# Literature and Novelty Audit

Date: 2026-12-29.

## 1. Literature reviewed

### Dark-siren cosmological inference
- GWTC-4.0 dark-siren analyses with DES Y6 (MNRAS 2026): H0 = 71.7 (+22.7/-18.3) from dark sirens.
- Clustering effects on dark siren H0 (MNRAS 2026): clustering improves convergence; f=25% completeness competitive with full.
- CHIMERA pipeline (A&A 2026): percent-level H0 constraints with complete catalogs; 2% precision at 50% completeness.
- Cosmic cartography (JCAP 2026): galaxy catalog completion using spatial correlations.
- Robust completeness test for gwcosmo (MNRAS 2026): less conservative magnitude completeness estimation.
- Catalog incompleteness effects (ApJ 2026): 1% brightest magnitude sufficient for well-localized events.
- Galaxy clustering completion (MNRAS 2026): adding back galaxies via correlation function improves precision 2-4x.

### Galaxy catalogue incompleteness and selection
- gwcosmo pipeline (Gray et al. 2020, 2022): standard dark-siren likelihood with completeness correction.
- GLADE/GLADE+ catalogue: B-band and K-band completeness for GWTC-1/3.
- Selection function modelling: magnitude-limited samples, redshift-dependent completeness.

### Robust hierarchical Bayesian inference
- Standard siren methodology (Holz & Hughes 2005; Schutz 1986).
- Hierarchical Bayesian inference for GW cosmology (Mandel et al. 2019).
- Detection selection effects in GW cosmology (Finn 2001; Chen et al. 2018).

### Partial identification and sensitivity analysis
- Manski bounds, partial identification (Manski 2003).
- Sensitivity analysis in causal inference (Rosenbaum 2002).
- Robust statistics under misspecification (Huber 1964).

### Spatial clustering and uncertainty estimation
- Horvitz-Thompson estimator (1952); Binder (1983) linearization.
- Cluster sampling (Cochran 1977; Kish 1965).
- Jackknife for clustered designs (Efron 1982; Rao & Wu 1988).
- Two-sample plug-in theory (van der Vaart 1998).

## 2. Novelty map

| Component | Already in literature? | This paper adds | Novelty |
|---|---|---|---|
| Persistence of catalogue variance | Yes (two-sample plug-in theory) | Application to dark-siren H0 estimator | Low |
| Variance decomposition (catalogue + event) | Yes (law of total variance) | Explicit formula for dark-siren score | Low |
| Diagonal HT variance correction | Yes (HT 1952, Binder 1983) | Application to catalogue-plug-in estimator | None |
| Failure under clustering | Yes (Kish 1965, Cochran 1977) | Demonstration in dark-siren context | Low |
| Unequal probabilities | Yes (survey calibration theory) | Simulation demonstration | Low |
| Cluster jackknife correction | Yes (Efron 1982, Rao & Wu 1988) | Application + quantitative calibration study | Low-Moderate |
| Real-data feasibility demo | Yes (GWTC-3/4 dark-siren analyses) | Exploratory pilot with SDSS DR18 | None (not validated) |
| H0 ~ 171 diagnosis | New finding in this package | Catalogue-selection misspecification diagnosis | Moderate (diagnostic) |

## 3. What this paper can establish that was not established before

1. An explicit statement of the two-level variance decomposition for a dark-siren estimator with a catalogue plug-in, including the finite-population correction distinction.
2. A quantitative demonstration that the diagonal correction fails under clustered sampling (variance ratio ~0.01-0.56 vs 1.0) across 5 cluster sizes.
3. A real-data feasibility demonstration showing strong catalogue-selection sensitivity (H0 ~ 171 vs 65.7), with a numerical decomposition of the shift.
4. A diagnostic showing that the H0 ~ 171 result is reproduced by an independent event-level likelihood, ruling out coding error.

## 4. What is NOT novel

- The correction formula is standard HT linearization.
- The persistence theorem is standard two-sample theory.
- The variance decomposition is the law of total variance.
- The clustering failure is standard survey sampling theory.
- The real-data pilot is not a validated measurement.

## 5. Honest novelty claim

"Explicit finite-population variance analysis and design-based correction for catalogue-plug-in dark-siren estimators, with quantitative demonstration of failure under clustered sampling, and a diagnostic case study of catalogue-selection-induced bias in real data."

This is an application/translation contribution. Suitable for an astronomy methods journal (MNRAS, Astronomy and Computing). Not suitable for a general statistics journal.

## 6. Positioning recommendation

Position as a methods paper that:
- Formalises finite-catalogue uncertainty for dark-siren H0 inference.
- Quantifies when standard corrections fail (clustering).
- Provides a diagnostic framework for detecting catalogue-induced bias.
- Honestly reports that the real-data pilot is not a validated measurement.

Do not claim: new theorems, new methods, validated H0 measurement, or journal acceptance.
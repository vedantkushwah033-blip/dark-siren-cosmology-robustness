# Follow-Up Research Directions

Date: 2026-12-29.

## Direction 1: Cluster-jackknife calibration under realistic designs

- Research question: Does the cluster jackknife remain calibrated under unbalanced cluster sizes, unequal inclusion probabilities, and spatial correlation?
- Methodological gap: Current tests use one-stage SRS with equal clusters. Real galaxy catalogues have clustered, unequal-probability, spatially correlated selection.
- What would be new: Empirical calibration curves for the jackknife under realistic designs; identification of failure modes.
- Relevant literature: Rao & Wu (1988), Cochran (1977), Kish (1965), Kalomenopoulos et al. (2026).
- Work required: Simulation programme with unbalanced/multi-stage/spatially correlated designs; larger R; comparison with bootstrap and linearization alternatives.
- Feasibility: High. Can be done with existing code infrastructure.
- Suitable journals: MNRAS, Statistics in Medicine (methods), JCGS.

## Direction 2: Catalogue-selection diagnostic for dark-siren H0

- Research question: Can the H0 ~ 171 decomposition be turned into a general diagnostic for catalogue-induced bias in any dark-siren analysis?
- Methodological gap: No standard diagnostic exists for detecting catalogue-selection misspecification in dark-siren H0 inference.
- What would be new: A pre-registered diagnostic test (redshift mismatch ratio, Jacobian sensitivity) that flags unreliable H0 posteriors before they are reported.
- Relevant literature: Manski (2003) partial identification; Rosenbaum (2002) sensitivity analysis; Borghi et al. (2026).
- Work required: Formalise the diagnostic, test on multiple GW events and catalogues, define decision thresholds.
- Feasibility: Medium. Requires multiple real-data applications.
- Suitable journals: MNRAS, ApJ.

## Direction 3: Validated dark-siren H0 with full selection modelling

- Research question: What H0 does a fully specified dark-siren analysis of GW230529 + SDSS (or DESI) yield?
- Methodological gap: No existing analysis combines GW230529 with a complete selection model.
- What would be new: First validated H0 from GW230529 under full selection modelling; comparison with the exploratory 171.
- Relevant literature: Gray et al. (2020, 2022), gwcosmo pipeline, McMahon et al. (2026).
- Work required: Build full pipeline (flat-Lambda-CDM, host population, selection function, GW detection); pre-register metrics.
- Feasibility: Medium-High. Requires selection-modelling expertise and additional catalogue data.
- Suitable journals: MNRAS, ApJ, Nature Astronomy.

## Direction 4: Nonlinear clustered-design variance estimator

- Research question: Can a variance estimator be developed that is valid for nonlinear dark-siren estimators under clustering?
- Methodological gap: The cluster jackknife is approximately calibrated but not proven for nonlinear estimators; no validated nonlinear clustered estimator exists.
- What would be new: A new or adapted variance estimator with proven coverage under clustering.
- Relevant literature: Efron (1982), Rao & Wu (1988), Binder (1983).
- Work required: Theoretical derivation, simulation validation across designs, comparison with jackknife and bootstrap.
- Feasibility: Medium. Requires significant theoretical work.
- Suitable journals: JCGS, Bernoulli, MNRAS (methods).

## Direction 5: Finite-catalogue uncertainty in multi-event inference

- Research question: How does finite-catalogue variance scale with the number of events and catalogues in a multi-event dark-siren analysis?
- Methodological gap: Current theory treats a single fixed catalogue; real analyses use multiple events with overlapping catalogues.
- What would be new: Scaling laws for catalogue variance in multi-event settings; optimal catalogue allocation.
- Relevant literature: Mandel et al. (2019), Chen et al. (2018), van der Vaart (1998).
- Work required: Extend the two-level decomposition to multi-event, multi-catalogue settings; simulation validation.
- Feasibility: Medium. Builds on existing framework.
- Suitable journals: MNRAS, ApJ.
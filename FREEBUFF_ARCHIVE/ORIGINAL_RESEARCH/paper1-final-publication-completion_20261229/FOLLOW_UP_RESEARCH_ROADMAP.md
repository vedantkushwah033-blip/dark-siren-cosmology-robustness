# Follow-Up Research Roadmap

Date: 2026-12-29. Five ranked ideas. No implementation started.

## Idea 1 (Strongest): Cluster-jackknife calibration under realistic designs

- Research question: Does the cluster jackknife remain calibrated under unbalanced cluster sizes, unequal inclusion probabilities, and spatial correlation?
- What is new: Empirical calibration curves for the jackknife under realistic designs; identification of failure modes. Paper 1 tested only one-stage SRS with equal clusters.
- Existing literature: Rao & Wu (1988), Cochran (1977), Kish (1965), Kalomenopoulos et al. (2026).
- Mathematical/statistical contribution: None new; empirical calibration study.
- Required data: Simulated catalogues with realistic clustering.
- Computational feasibility: High. Existing code infrastructure supports this.
- Potential failure modes: Jackknife may fail under strong spatial correlation or very unbalanced clusters.
- Independent paper: Yes.
- Suitable journals: MNRAS, Journal of Computational and Graphical Statistics.

## Idea 2: Catalogue-selection diagnostic for dark-siren H0

- Research question: Can the H0 ~ 171 decomposition be turned into a general diagnostic for catalogue-induced bias?
- What is new: A pre-registered diagnostic test (redshift mismatch ratio, Jacobian sensitivity) that flags unreliable H0 posteriors.
- Existing literature: Manski (2003), Rosenbaum (2002), Borghi et al. (2026).
- Mathematical/statistical contribution: Formalisation of a diagnostic statistic with known null distribution.
- Required data: Multiple GW events and catalogues.
- Computational feasibility: Medium.
- Potential failure modes: Threshold selection may be catalogue-dependent.
- Independent paper: Yes.
- Suitable journals: MNRAS, ApJ.

## Idea 3: Validated dark-siren H0 with full selection modelling

- Research question: What H0 does a fully specified dark-siren analysis of GW230529 + SDSS (or DESI) yield?
- What is new: First validated H0 from GW230529 under full selection modelling; comparison with exploratory 171.
- Existing literature: Gray et al. (2020, 2022), gwcosmo pipeline, McMahon et al. (2026).
- Mathematical/statistical contribution: Application, not new method.
- Required data: Full selection model, additional catalogue data.
- Computational feasibility: Medium-High.
- Potential failure modes: Selection model misspecification may dominate.
- Independent paper: Yes.
- Suitable journals: MNRAS, ApJ, Nature Astronomy.

## Idea 4: Nonlinear clustered-design variance estimator

- Research question: Can a variance estimator be developed that is valid for nonlinear dark-siren estimators under clustering?
- What is new: A new or adapted variance estimator with proven coverage under clustering.
- Existing literature: Efron (1982), Rao & Wu (1988), Binder (1983).
- Mathematical/statistical contribution: Theoretical derivation of a nonlinear clustered estimator.
- Required data: Simulated catalogues.
- Computational feasibility: Medium.
- Potential failure modes: May not improve on jackknife; theoretical proof may be intractable.
- Independent paper: Yes, if a new estimator is developed.
- Suitable journals: JCGS, Bernoulli, MNRAS.

## Idea 5: Finite-catalogue uncertainty in multi-event inference

- Research question: How does finite-catalogue variance scale with the number of events and catalogues?
- What is new: Scaling laws for catalogue variance in multi-event settings.
- Existing literature: Mandel et al. (2019), Chen et al. (2018), van der Vaart (1998).
- Mathematical/statistical contribution: Extension of the two-level decomposition to multi-event settings.
- Required data: Simulated multi-event catalogues.
- Computational feasibility: Medium.
- Potential failure modes: Complexity may obscure simple scaling laws.
- Independent paper: Yes.
- Suitable journals: MNRAS, ApJ.

## Ranking

1. Idea 1 (strongest: clear gap, high feasibility, defensible novelty).
2. Idea 2 (strong diagnostic value, medium feasibility).
3. Idea 4 (highest theoretical ambition, medium feasibility).
4. Idea 3 (high impact but depends on external data/expertise).
5. Idea 5 (theoretical extension, medium feasibility).

Strongest recommendation: Idea 1. It addresses a specific, well-defined gap (realistic designs) with clear empirical deliverables and high feasibility.
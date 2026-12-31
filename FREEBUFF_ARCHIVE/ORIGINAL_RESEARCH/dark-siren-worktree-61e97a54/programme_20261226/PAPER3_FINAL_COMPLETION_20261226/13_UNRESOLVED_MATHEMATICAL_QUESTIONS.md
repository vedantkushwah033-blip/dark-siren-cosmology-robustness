# 13 — Unresolved mathematical questions

Date: 2026-12-26. Status: audit gap list. Each item says why it is unresolved
and what would be needed to settle it. These are the questions that must be
answered before any stronger claim than the standard results in 04 can be
defended.

## 1. Primitive conditions for the nonlinear limit

The dark-siren theorem in 05 assumes uniform convergence (A2) and uniqueness
(A3). It does not give primitive conditions for a particular validation
estimator or host-density estimator. Open points:

- Rates and entropy bounds for a kernel, spline, or series estimator of
  `pi(z)` or `pi(z,y)` under weak overlap.
- Uniform integrability of `1/pi_hat_n` on the selected support.
- Joint convergence of the binned/smoothed catalogue host measure and the
  event empirical measure when event count `E`, validation size `n_v`, and
  catalogue size `n_cat` all vary.
- Whether the detection denominator `integral f_hat Phi((cz/theta - T)/sigma) dz`
  can approach zero on part of the parameter grid and what boundary
  condition rules that out.

Without these, 05 is a high-level conditional theorem, not a complete
asymptotic result.

## 2. Uniqueness of the dark-siren pseudo-target

No general uniqueness result is proved. A multimodal host density convolved
with Gaussian distance noise can produce multiple local maxima in `H0`, and
the profile can be nearly flat when the distance-noise scale is large
relative to redshift separation. The six toy scenarios showed a single
interior maximum on the grid, which is a numerical observation only. A
single-crossing or strict-concavity condition on the expected log-likelihood
would settle this for a defined class of host densities.

## 3. Outcome-dependent selection and identification

Under `P(R=1 | z,y)`, the event likelihood depends on the joint host law of
`(z,y)`. S5 shows that marginal weights are not enough when the working
model omits an interaction. Unresolved:

- Exact identification conditions for the event-host distribution from
  catalogue and validation data when `y` is observed only in validation (or
  only in the catalogue).
- Whether the host-weight function `h(z,y)` can be learned rather than
  assumed known.
- Partial identification bounds when `y` is missing in the catalogue.

## 4. Optimal trimming and rates at weak overlap

The audit measured trimming bias but did not derive a data-driven optimal
cap. Open questions:

- Optimal trimming rate balancing bias and variance under `pi_min -> 0`, and
  the corresponding limit target.
- Whether an overlap-weight or trimming rule can be constructed that targets
  the parent `H0` (rather than a trimmed `H0`) under weaker positivity.
- Adaptive choice of fallbacks (Jeffreys, floor, pooling) with valid
  confidence intervals that account for the selection of the rule.

## 5. Dependence across events and shared nuisance parameters

Events may share host galaxies, a common catalogue, and a GW population model.
The audit's variance decomposition assumes independent events and independent
validation/catalogue frames. Unresolved:

- Long-run covariance of event scores when hosts are shared or clustered.
- Propagation of GW mass/rate population parameters into the event distance
  likelihood.
- Cross-terms between the inclusion-parameter estimate and the catalogue
  when the same catalogue supplies both host weights and event hosts.
- Finite-population correction for a joint catalogue-plus-events design.

## 6. Real detector likelihood and real catalogue selection

The toy model uses Euclidean low-redshift distance, Gaussian distance error
with fixed `sigma = 140 Mpc`, a hard threshold `T = 250 Mpc`, and a simple
logistic inclusion curve. Unresolved:

- Real detector selection and distance-measurement error (mass-dependent,
  spin-dependent, sky-dependent, non-Gaussian).
- Real galaxy catalogue incompleteness as a function of magnitude, colour,
  and sky position, not just redshift.
- Spectroscopic/photometric redshift errors.
- Dark-siren host galaxy weighting from a real survey, and catalogue
  cross-matching.

No result in this audit establishes observational validity.

## 7. Relation to the finite-population correction literature in the repository

The existing `research_completion/15_journal_readiness/` documents treat
finite-population corrections and estimated Hájek weights. The audit did not
reconcile every FPC formula with the new four-stratum and dark-siren designs.
Open question: under a fixed frame accessed by two dependent samples
(validation and catalogue), what is the correct joint FPC and how does it
interact with the first-order variance decomposition in 04?

## 8. Full-text prior-art verification

The matrix in 09 has full-text reads only for Ma & Wang (2020), Newey &
McFadden (1994 relevant sections), CHIMERA (2026 relevant sections), and the
Saegusa & Wellner abstract/snippets. Several other references are based on
search snippets only. Before any originality claim, the following must be
read in full:

- Saegusa & Wellner (2013) for weighted likelihood pseudo-true targets;
- Ma & Wang (2020) full proofs for estimated inclusion weights and overlap;
- the dark-siren selection/incompleteness papers for the host-weighting
  model;
- Haziza & Beaumont (2017) for the exact fallback/trimming results already
  tabulated;
- Khan & Tamer (2010) for inverse-weight weak-overlap rates.

## 9. Recovery of the original Paper 3 materials

The following remain unresolved because the original files are missing:

- The actual statement and proof of the Paper 3 theorem, if any.
- The definition of the reported 75/4000 weak-overlap failure event.
- The original dark-siren experiment design, seeds, and outputs.
- The original necessity claim about correct inclusion-model specification
  (whether it was a conjecture or a stated theorem).
- Any original prior-art review that the manuscript relied on.

Without these, the audit cannot determine whether the original manuscript
already contained a correct theorem stronger than 05, or whether it contained
the errors that the counterexamples in 12 would refute.

## 10. Priority ranking

If the author chooses to continue, the highest-value open items are:

1. Recover the original Paper 3 files (or confirm permanently lost).
2. State the exact target and pseudo-target for the dark-siren model with
   primitive assumptions and, if possible, a uniqueness condition.
3. Run a real-data or realistic-likelihood validation before any
   observational claim.
4. Complete the full-text prior-art read for R12, R14, R15 and the dark-siren
   selection papers.
5. Derive rates/trimming for the weak-overlap regime only if a distinct
   theoretical contribution is still claimed.

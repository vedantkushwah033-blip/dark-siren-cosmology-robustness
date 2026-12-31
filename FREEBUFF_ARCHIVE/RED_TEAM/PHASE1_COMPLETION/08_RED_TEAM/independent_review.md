# Adversarial Scientific Red-Team Review

Date: 2026-12-31. Role: hostile but fair journal referee. The reviewer did not rely on the original narrative; every claim was checked against the independent reproduction, simulation outputs, proofs and primary literature.

## 1. Central claims reviewed

1. Finite catalogue variance persists as n_e grows with fixed N.
2. The diagonal Horvitz-Thompson correction is exact only under independent Bernoulli sampling and fails under clustered sampling.
3. Cluster-jackknife is approximately calibrated for the tested equal-cluster design.
4. The 65.68 -> 170.91 shift is caused by host-redshift mismatch, pair-distribution spread and H0/dL^3 reweighting, not by a power tilt or coding error.
5. The H0 ~ 171 result is catalogue-selection misspecification, not a measurement.
6. Sharp contamination bounds are available under the stated model.

## 2. Attack on each claim

### Claim 1 - finite catalogue variance persists
- Attack: this is standard two-sample plug-in theory; with N growing, variance vanishes; "persistence" is only for fixed N.
- Evidence: Theorem 1/Corollary 1.1; Experiment A Var(H*) = 0.583 for n_e 100-3000; event coverage collapses to 0.807 at n_e = 3000.
- Resolution: claim is true under fixed N and non-constant influence; the paper states the fixed-N condition. Not novel.

### Claim 2 - diagonal correction fails under clustering
- Attack: textbook; not a discovery.
- Evidence: Proposition 5.1; Experiment E cluster ratio 0.249, coverage 0.848; stratified ratio 3.531 (conservative).
- Resolution: true and standard. The applied demonstration is useful but low novelty.

### Claim 3 - cluster jackknife calibration
- Attack: only one design, equal clusters, constant within-cluster influence, R = 200 main and 80 sensitivity; no unbalanced or spatially correlated clusters; whole-block and jackknife failures in prior stage VI stress tests.
- Evidence: prior stage V ratios 0.73-1.09; prior stage VI coverage 0.740-0.884 under spatial/magnitude misspecification.
- Resolution: claim must be limited to the tested design. It is limited in the manuscript. Not a validated general estimator.

### Claim 4 - H0 discrepancy explanation
- Attack: maybe a coding bug; maybe a prior error; maybe the event-level likelihood is wrong.
- Evidence: two independent implementations and a KDE variant reproduce 170.91/171.62; event-level likelihood matches pair weighting to 0.7; the exact flat/raw weight ratio is H0/dL^3, not H0^k; PE self-pairing cannot reach 170.91 by any power tilt (max 67.57).
- Resolution: the numerical shift is fully explained. The physical cause (SDSS selection) is plausible but not proven because no selection function is available.

### Claim 5 - not a measurement
- Attack: maybe it is a genuine high H0.
- Evidence: host median z 0.083 vs event z 0.045; single event; low-z Euclidean; no selection correction; no host model; naive pair estimator.
- Resolution: cannot be presented as a measurement. The package labels it exploratory throughout.

### Claim 6 - contamination bounds
- Attack: bounds are standard Manski bounds; assumption of representative observed part fails under magnitude-limited SDSS selection; choice of delta_max is subjective; ratio with random dL is not a monotone quantile transform.
- Evidence: proof of Proposition 6 is correct; counterexamples 2 and 4 in `05_MATHEMATICAL_RESULTS/counterexamples_and_limitations.md`; real bounds widen to near full support at delta = 0.5.
- Resolution: the bounds are valid only under the stated contamination model. The paper states this. The empirical table is a sensitivity illustration, not an inference.

### Attack on novelty
- The three closest papers (Borghi et al. 2026, Datrier and Hendry 2026, Cross-Parkin et al. 2026) cover incompleteness, completeness testing and cross-correlation sensitivity.
- Our contribution is application/translation plus an independent reproduction, an order-averaged discrepancy attribution, and a sharp-bound illustration. No new general theorem.
- Resolution: reframe as a methods/diagnostic paper for an astronomy methods journal; do not submit to a general statistics journal as a new method.

### Attack on reproducibility
- Is data provenance sufficient? Data hashes match preserved files; original access was 2026-12-29. Full SDSS query not re-run.
- Are scripts independent? Yes, separate implementation; simulations A, E and stage V are copied original code, and they reproduce the preserved CSVs exactly.
- Is the external review gate satisfied? No. No human external review has been done.

## 3. Verdict

The work is scientifically defensible for a narrowly scoped methods/diagnostic paper, with no validated observational H0 measurement. Critical objections about novelty and empirical validation are handled by scoping and honest labelling, not by new evidence. External human review, author metadata and LaTeX compilation remain procedural conditions.

# Reviewer-Style Independent Assessment (Internal Phase 2 Mock Referee)

Date: 2026-12-31. **This is not an external human review.** It is an internal adversarial assessment prepared to test the revised manuscript before a real reviewer is found. External review remains pending.

## Summary

The paper is a careful methods/diagnostic study. It reproduces four historical dark-siren H0 numbers, attributes the discrepancy quantitatively, shows that the diagonal catalogue variance correction is invalid under clustering, and illustrates standard contamination bounds. It is not a new statistical theory and not an H0 measurement. In its current, honestly scoped form it is suitable for a specialist astronomy methods audience, subject to external review and author metadata.

## Strengths

1. Independent reproduction (Python) matches all historical values within 0.004 km/s/Mpc, with a KDE cross-check and data hashes.
2. Shapley attribution with eight corners is exact, includes interactions, and avoids overclaiming a single cause.
3. The power-tilt hypothesis is tested and refuted cleanly.
4. The clustered-design failure is now explained mathematically by the design effect `1+(m-1)rho`, with new linear and nonlinear simulations across `m`, `rho`, `f`, and MCAR vs informative selection.
5. Proposition 6 is correctly labelled as a standard Horowitz--Manski bound; the proof is complete.
6. Real-data limitations are stated candidly and are now backed by fresh SDSS DR18 aggregate counts and host-weighting sensitivity.

## Major comments

1. **Novelty remains modest.** The core statistical results are textbook. The paper should continue to be framed as an application/diagnostic paper, not as a methodological breakthrough.
2. **Empirical incompleteness.** The SDSS extract includes galaxies beyond the nominal main-sample limit, and the raw spec/photo ratio is low even at bright magnitudes. The authors should ensure the data extract is fully documented before submission; the current text appropriately refrains from a selection-corrected inference.
3. **Cluster repair scope.** The cluster HT/jackknife is supported only under MCAR/ignorable cluster sampling with equal or balanced clusters. Under informative selection, coverage is ~0.80--0.88. The manuscript must not imply a general repair; the Phase 2 text says this.
4. **Contamination bounds.** The bounds are sharp under the model but assume the observed part is representative. This assumption is empirically doubtful for SDSS; the text says so.
5. **Single-event real-data analysis.** The real-data section is exploratory. This is acceptable for a diagnostic paper but should remain explicit in the abstract and conclusions.

## Minor comments

- Fix the stray "?" in the Theorem 3 proof (already corrected in the Phase 2 supplement).
- Clarify the variance-ratio denominator in the cluster table (done: Phase 2 reports both total and catalogue ratios).
- Check all citations against primary sources (done for the three closest 2026 papers; see `03_MATH_REASSESSMENT` and Phase 1 notes).
- Avoid calling the `H0` bounds "confidence intervals" or "inference".

## Recommendation (mock, not external)

Accept in principle for a specialist methods venue, subject to external review, author metadata, and final proof-checking. Do not submit as a measurement paper.

# Paper 2 execution record — variance-sensitive Bernstein–Serfling certificate probability bound

**Date:** 2026-12-05  
**Successful workflow and independent formula audit:** [GitHub Actions 47492757810](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47492757810)  
**Output directory:** research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_fifth_seedset_interval_sharp_2000/

## 1. Objective

Section 24 derives a frame-conditional lower bound on the probability that the interval-sharp sample-Hessian certificate passes under fixed-size SRSWOR. The Hoeffding–Serfling version was valid but numerically vacuous. This experiment replaces the range-only concentration bound with the variance-sensitive Bernstein–Serfling inequality of Bardenet and Maillard (2015), Theorem 3.5.

The calculation is conditional on each of the six already realized finite frames. It is not an unconditional regenerated-frame probability.

## 2. Frozen calculation

For each frame, the script regenerated the parent frame from its manifest seed, computed the finite-frame logistic MLE and information-whitened score/Hessian populations, and then evaluated ten predeclared confidence allocations:
[
alphain{0.01,0.025,0.05,0.10,0.20,0.30,0.50,0.75,0.90,0.99}.
]

For each score coordinate and Hessian entry it used the finite-population variance and range, applying the theorem's low- and high-sampling-fraction branches. Two-sided coordinate tail budgets were allocated so that the total score-vector failure budget was (alpha/2) and the total Hessian-entry failure budget was (alpha/2).

The resulting coordinate radii were combined into an Euclidean score bound and a Frobenius upper bound on the Hessian operator deviation. These were then inserted into the deterministic interval-sharp sufficient condition. The calculation did not use the observed certificate pass flags to construct the probability bound.

## 3. Main result: still numerically vacuous

Across six frames and six validation sizes:
- 36 frame-by-size cells;
- 360 confidence-allocation evaluations;
- 2,160 score/Hessian coordinate-radius rows;
- **zero cells with a positive guaranteed lower probability**.

Even at the most permissive predeclared (alpha=0.99), 13 of the 36 cells had a Hessian Frobenius radius at least one, so the positive-definiteness step could not be certified. In the remaining 23 cells, the conservative score-radius bound still exceeded the sufficient score threshold by factors ranging from approximately **417 to 138,426**.

Across the best-by-cell rows, the Hessian-radius range was 0.1203–4.8764. Whenever the radius was below one, the sufficient score threshold was only about (2.47\times10^{-6}) to (1.42\times10^{-4}), while the Bernstein–Serfling score-radius bounds remained much larger.

## 4. What this does and does not mean

The bound is valid but uninformative for these frames under the selected coordinatewise union-bound construction. A zero guaranteed lower bound does **not** imply that the actual interval-sharp certificate has zero probability.

The observed certificate pass rate in the same six-frame experiment was 3,569/72,000 = 4.9569%. That empirical rate is entirely compatible with a weak theorem lower bound of zero. The theorem is a guaranteed lower bound, not a fitted estimate of the actual pass probability.

The variance-sensitive refinement did not rescue the closed-form coordinatewise guarantee. The bottleneck remains the combination of worst-case coordinate ranges, information-whitened covariate envelope, and a union bound over score/Hessian coordinates.

## 5. Independent audit and persisted files

The workflow's independent audit:
- regenerated all six finite frames from their declared seeds;
- recalculated each score/Hessian coordinate variance, range, auxiliary tail allocation, and Bernstein–Serfling radius;
- reconstructed every score and Hessian aggregate radius;
- recalculated all 360 frame/design/alpha certificate conditions;
- checked the coordinate table, best-by-cell table, frame envelopes, and their checksums.

The audit passed. The committed output files are:
- `bernstein_serfling_alpha_grid.csv` — 360 frame/design/alpha evaluations;
- `bernstein_serfling_coordinate_radii.csv` — 2,160 coordinate radii;
- `bernstein_serfling_frame_envelopes.csv` — six finite-frame envelopes;
- `bernstein_serfling_best_guarantee_by_frame_n.csv` — 36 best-by-cell rows;
- `bernstein_serfling_probability_summary.json` — method, allocations, and summary.

## 6. Research decision

Do not present this Bernstein–Serfling calculation as a useful nonzero probability guarantee. It is a documented, independently checked negative result. Its value is diagnostic: the variance correction alone is insufficient when used coordinatewise with these worst-case envelopes.

The next theoretical options should retain more of the joint matrix/score structure—for example, a matrix concentration bound for the whitened Hessian and a vector concentration inequality for the score, with a direct joint allocation—rather than another scalar union-bound rearrangement. Any such replacement must be derived from an established finite-population inequality and checked before making a novelty claim.

**Reference:** Rémi Bardenet and Odalric-Ambrym Maillard (2015), “Concentration inequalities for sampling without replacement,” *Bernoulli* 21(3), 1361–1385, DOI 10.3150/14-BEJ605, Theorem 3.5.

This analysis remains exclusively Paper 2.

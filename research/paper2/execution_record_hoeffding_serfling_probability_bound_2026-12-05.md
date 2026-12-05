# Paper 2 execution record — Hoeffding–Serfling certificate-probability bound

**Date:** 2026-12-05  
**Analysis workflow:** [GitHub Actions 47492110620](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47492110620)  
**Output directory:** `research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_fifth_seedset_interval_sharp_2000/`

## 1. What was evaluated

Section 24 of the Paper 2 mathematical note derives a finite-frame SRSWOR probability lower bound for the interval-sharp certificate. The implementation regenerated the six parent frames from their stored seeds, calculated the information-whitened covariate envelope (K_F), and evaluated 999 predeclared values of the auxiliary (delta) parameter for every frame and validation size.

The analysis produced:
- 35,964 frame/design/(delta) rows;
- 36 best-by-frame/design rows;
- six frame-envelope rows.

The independent audit reconstructed every formula-grid entry and verified all output hashes.

## 2. Result: mathematically valid but numerically vacuous

Every clipped probability lower bound was zero. The best (least negative) raw lower bound across all 36 frame/design cells was **−9.4579**.

The main reason is the large frame-specific information-whitened covariate envelope:
- minimum (K_F): 18.8031;
- maximum (K_F): 41.0951.

At the least stringent grid point (delta=0.999), the score-vector union tail term was 4.0, and the Hessian-entry union tail term ranged from approximately 6.46 to 8.00. The resulting union-bound expression exceeded one by a large margin.

The corresponding score threshold was extremely small: approximately (1.8\times10^{-11}) to (3.4\times10^{-11}) at (delta=0.999).

## 3. Interpretation

This is a negative theoretical result about the usefulness of the coordinatewise Hoeffding–Serfling envelope for these finite frames.

A lower bound of zero does **not** mean the certificate has zero actual passage probability. In the same six-frame data, the observed interval-sharp certificate passed 3,569/72,000 draws (4.9569%). It means this particular range-only concentration argument cannot certify a positive lower probability.

The derivation remains valid under its stated finite-population conditions, but its scalar worst-case envelope is too conservative for these rare-event and reference frames. It should not be presented as a useful probability guarantee in the paper.

## 4. Durable outputs

The Paper 2 branch contains:
- `serfling_certificate_bound_delta_grid.csv` (35,964 rows);
- `serfling_certificate_bound_best_by_frame_n.csv` (36 rows);
- `serfling_certificate_frame_envelopes.csv` (six rows);
- `serfling_certificate_probability_bound.json` (summary and SHA-256 values).

The audit confirmed all entries and checksums. This report records the negative finding explicitly so it is not mistaken for evidence of zero true certificate probability.

## 5. Next theoretical direction

A variance-sensitive Bernstein–Serfling route is being evaluated. It uses each finite frame's score and Hessian entry variances as well as their ranges. This is still a coordinatewise union-bound method and may also be conservative; it must be assessed rather than presumed to solve the problem.

Reference: Bardenet and Maillard (2015), “Concentration inequalities for sampling without replacement,” *Bernoulli*, 21(3), 1361–1385, DOI 10.3150/14-BEJ605, Proposition 2.2.

This is strictly Paper 2.

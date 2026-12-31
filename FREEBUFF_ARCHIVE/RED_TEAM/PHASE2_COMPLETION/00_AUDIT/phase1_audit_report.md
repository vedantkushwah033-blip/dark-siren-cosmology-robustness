# Phase 2 Audit of the Phase 1 Completion Package

Date: 2026-12-31. The Phase 1 package was read read-only and is preserved unchanged.

## 1. Independent checks performed

All checks are implemented in `audit_phase1.py` and recorded in `audit_phase1.json`.

| Check | Result |
|---|---|
| Shapley values recomputed from the eight corners | Exact match to Phase 1 (max difference 0.0); sum check 0.0 |
| Shapley sum equals total change 105.2278 | Pass |
| Proposition 6 brute-force simulation, 4,000 random cases | 0 violations with exact discrete quantiles (`searchsorted`) |
| Proposition 6 endpoint sharpness | Attained at mass at `a` and mass at `b` |
| Corollary 1.1 variance scaling | Sample-normalised raw histogram gives `(1-pi)/(pi N)`, matching Phase 1; fixed-N denominator would differ |
| Historical reproduction values | 65.6797, 113.1869, 170.9076, 171.6239; host-z 122.1188; ratio 1.8593 |
| Phase 1 PDF compile status | No PDF existed; TeX was unavailable in Phase 1 |

An earlier check using linear interpolation (`np.interp`) produced 187 apparent violations. That was a numerical interpolation artifact at flat CDF regions; the exact discrete quantile removes it. The proof itself is correct.

## 2. Issues found in Phase 1

1. **Cluster variance ratio denominator.** `stage5_main.csv` reports `var_ratio = V_estimate / total_empirical_variance`, where the denominator includes event-sampling variance. It is not `V_estimate / Var(H*(q_hat))`. The table is internally consistent but the label is misleading; Phase 2 reports both ratios and gives the design-effect explanation.
2. **Theorem 3 proof wording.** `05_MATHEMATICAL_RESULTS/theorems_and_proofs.md` contains a stray "pairwise orthogonal?" rhetorical question. The identity is correct; the Phase 2 supplement rewrites the proof cleanly.
3. **Theorem 3 conditional bias order.** The Phase 1 proof asserts `b = O_p(n_e^-1)`; the expansion is standard, but it should be stated as requiring the second-order score smoothness. The Phase 2 supplement states it conditionally.
4. **Journal facts outdated.** The Phase 1 journal assessment described MNRAS as having optional OA. As of the current official OUP instructions, MNRAS is fully open access with an APC (GBP 2,356 for Papers; 20% RAS member discount), and a 20-page excess-page charge policy was announced by the RAS. Phase 2 updates this.
5. **Completeness model.** Phase 1 assumed the observed catalogue part is representative. Phase 2's SDSS aggregate counts show the spectroscopic/photo ratio varies strongly with magnitude and is ~0.5--0.76 even at bright bins; the representativeness assumption is empirically weak. This is now a stated limitation.
6. **Missing selection function.** The SDSS extract includes galaxies to `r=24.84`, with 47.9% beyond the nominal `r<17.77` main-sample limit, so the catalogue's provenance/targeting must be documented before any selection-corrected inference. No such inference is claimed.
7. **External review.** No human external review exists; remains pending.

## 3. Scientific reading of the H0 values

The reproduced `H0 ~ 171` is driven by the host-redshift distribution and the `H0/dL^3` weight; it is a diagnostic of catalogue-selection sensitivity, not a cosmological measurement. The Phase 1 manuscript already labels it so; the Phase 2 manuscript keeps that language and strengthens it with the host-weighting and completeness evidence.

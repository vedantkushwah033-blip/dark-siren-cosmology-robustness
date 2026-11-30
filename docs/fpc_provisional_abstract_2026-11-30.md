# Provisional FPC abstract — not yet a submission-ready abstract
**Working title:** Finite-Population Corrections under Fixed-Frame and Regenerated-Frame Validation Designs

Finite-population corrections are often associated with sampling without replacement, but their relevance depends on the population defining the estimand and on whether inference is conditional on a realized frame or marginal over frame generation. We study this distinction in a synthetic logistic-regression setting motivated by galaxy-catalogue inclusion modelling for dark-siren cosmology. The numerical design contrasts repeated simple random sampling without replacement from a fixed finite frame (T1) with experiments in which the frame is regenerated across replications (T2). For T1, the design-matched oracle variance includes the finite-population multiplier; for T2, the comparison uses the no-finite-population-correction oracle appropriate to the regenerated-frame target. In the archived numerical table, empirical-to-oracle variance excess for T1 ranges from 15.7% to 55.3% at validation size 100, 3.0% to 12.1% at size 300, and 1.6% to 7.0% at size 500. The corresponding T2 ranges are 16.8%–54.4%, 0.6%–15.8%, and 2.9%–10.0%. These results are descriptive and remain subject to verification against the generating code and replicate-level output. The study distinguishes conditional design-based uncertainty from unconditional superpopulation uncertainty and emphasizes that the finite-population correction is not an automatic adjustment for every without-replacement sample. Conclusions are restricted to the specified synthetic designs.

**Word count:** approximately 185.

## Publication caveats
- Do not use as final until the producing code confirms the output-column definitions and oracle construction.
- T2 uncertainty cannot be reconstructed from the aggregate output currently available.
- Add the exact generating-model details, replication counts, and references from the manuscript.
- This abstract does not claim real-data validation, real Hubble-constant measurement, or LVK/GWTC analysis.
- If used for a conference, first check whether an accepted abstract can be replaced and whether the title/content must match the accepted submission.

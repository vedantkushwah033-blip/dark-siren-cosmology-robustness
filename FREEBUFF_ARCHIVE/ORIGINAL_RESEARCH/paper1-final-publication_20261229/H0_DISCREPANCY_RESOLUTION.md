# H0 Discrepancy Resolution

Date: 2026-12-29. Status: investigation complete. Verdict: catalogue-selection misspecification, not coding error.

## 1. Question

The exploratory pilot reported H0 ~ 171 (flat-prior pair weighting) versus ~65.7 (PE redshift self-pairing). A simple median ratio (host z / PE z = 1.86) does not explain the full factor (171/65.7 = 2.60). The task was to determine the mathematical and computational origin.

## 2. Reproduction

Both results were reproduced independently by re-running `code/real_data_pilot.py` and `code/h0_diagnostic.py` on the preserved data:

- Flat-prior pair weighting, all hosts: H0 median = 170.9 (90% CI 116-217).
- Raw-pair weighting (no Jacobian): H0 median = 113.2.
- PE redshift self-pairing: H0 median = 65.7.
- Host weighted median z = 0.0829; PE median z = 0.0446; ratio = 1.86.
- Kish ESS ~ 1,703; SDSS spec galaxies = 3,154; PE samples = 4,186.

## 3. Controlled tests

| Test | Change | H0 median | Interpretation |
|---|---|---|---|
| A (baseline) | Flat-prior pair weighting, all hosts | 170.9 | Reproduced |
| A-raw | No Jacobian correction | 113.2 | Jacobian raises median by 57.7 |
| B | 90% sky region only | 171.2 | Sky region not the cause |
| C | 50% sky region only | 170.5 | Sky region not the cause |
| D | Uniform host weights | 169.8 | Sky weighting not the cause (effect ~1.1) |
| E | PE redshift (self-pairing) | 65.7 | PE data alone consistent with standard H0 |
| F | Host vs PE redshift | 0.083 vs 0.045 | Host z is 1.86x PE z |
| H | Bright hosts (r < 17) | 165.9 | Magnitude cut not the cause |
| I | Faint hosts (r >= 17) | 172.9 | Magnitude cut not the cause |

## 4. Numerical decomposition (from code/h0_decomposition.py)

| Component | H0 median | Delta from previous |
|---|---|---|
| PE redshift self-pairing (baseline) | 65.7 | — |
| Host z with median dL (point estimate) | 122.1 | +56.4 (redshift mismatch) |
| Raw pair weighting (host z, no Jacobian) | 113.2 | -8.9 (distribution spread) |
| Flat-prior pair weighting (host z, Jacobian) | 170.9 | +57.7 (Jacobian / flat-prior correction) |
| Flat-prior uniform weights | 169.8 | -1.1 (sky weighting, negligible) |

Total shift: 65.7 -> 170.9 = +105.2.

Decomposition of the +105.2:
- Redshift mismatch (host z 1.86x PE z): +56.4
- Distribution spread (raw pairs vs point estimate): -8.9
- Jacobian / flat-prior correction: +57.7
- Sky weighting: +1.1

## 5. Event-level likelihood check (code/h0_event_likelihood.py)

A properly specified low-z hierarchical likelihood was built on the same data:

  L(H0) = integral p(dL | data) p(dL | H0) ddL
        ~ (1/N) sum_i [ q(H0 dL_i / c) * (H0 / c) / dL_i^2 ]

where q(z) is the sky-weighted SDSS host redshift density and p0(dL) ~ dL^2 is the PE distance prior.

Result: H0 median = 171.6 (90% CI ~117-218).

This is within 0.7 of the heuristic pair-weighting result (170.9). Conclusion: the H0 ~ 171 is not a coding error in the pair-weighting. It is a genuine consequence of the redshift mismatch between the SDSS host catalogue and the PE distances, reproduced by an independent, properly specified (low-z) likelihood.

## 6. Root cause

The PE samples have median redshift 0.0446. The SDSS spectroscopic catalogue has sky-weighted median redshift 0.0829. Pairing PE distances with SDSS host redshifts gives H0 = c * z_host / dL_PE, which is ~1.86x higher than using PE redshifts alone.

This is a catalogue-selection effect: SDSS spectroscopic selection extends to z ~ 0.12, while the GW event is at z ~ 0.045. The simple pair-weighting method does not model this mismatch. The Jacobian correction (flat H0 prior) further inflates the result from 113 to 171 because the small-dL pairs (which imply high H0) are upweighted.

Classification: catalogue incompleteness and selection-model misspecification (causes 3 and 4). Not a coding error (cause 1), not an incorrect data product (cause 2), and not a genuine astrophysical measurement (cause 6).

## 7. Assumptions and limitations

The pilot and the event-level likelihood both assume:
- Low-z Euclidean distance relation (H0 = c z / dL), not full flat-Lambda-CDM.
- A single GW event (GW230529), no population inference.
- No GW detection selection (Malmquist bias) correction.
- No host-galaxy population model (mass weighting, morphology).
- SDSS spectroscopic incompleteness not corrected.
- Redshift uncertainties treated as point estimates.
- The host redshift distribution q(z) is taken from the SDSS catalogue as-is, without modelling selection.

## 8. Missing data required for a validated H0

To resolve whether a validated H0 can be obtained from GW230529 + SDSS, the following are missing:
- SDSS spectroscopic selection function (magnitude, colour, sky coverage).
- Host-galaxy population model (mass weighting, morphology, star-formation rate).
- Full cosmological model (flat-Lambda-CDM distances, not Euclidean).
- GW detection probability as a function of H0 (selection normalisation).
- Redshift uncertainties (not just point estimates).
- Completeness correction outside the sky box.
- A pre-registered analysis plan with metrics defined before analysis.

## 9. Conclusion

The H0 ~ 171 result is caused by catalogue-selection misspecification: SDSS host redshifts (median 0.083) are much higher than the PE redshifts (median 0.045), and the pair-weighting method does not model this mismatch. The result is reproduced by an independent event-level likelihood (171.6). It is not a coding error, not a data error, and not a valid H0 measurement. It must be labeled as an exploratory feasibility demonstration.

Recommendation: keep the pilot as supplementary material only. Do not present H0 ~ 171 as a measurement. A validated real-data analysis requires a full pipeline with pre-registered metrics and selection modelling.
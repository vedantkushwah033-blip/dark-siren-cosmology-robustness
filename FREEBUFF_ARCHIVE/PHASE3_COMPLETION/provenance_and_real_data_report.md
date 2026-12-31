# Phase 3 Report: Real-Data Provenance and Validation Limits

Date: 2026-12-31.

## 1. Provenance of the existing SDSS galaxy extract

Source code: `paper1-final-execution_20261229/code/fetch_real_catalogue.py` (identical copy in `three-paper-final-execution_20261229/code/`). The spectroscopic SQL query is:

```sql
SELECT s.specObjID, s.bestObjID, s.ra, s.dec, s.z, s.zErr, s.zWarning,
       p.modelMag_r, p.modelMag_g, p.type AS photoType, p.clean
FROM SpecObjAll s JOIN PhotoPrimary p ON s.bestObjID = p.objID
WHERE s.ra BETWEEN 0.0 AND 6.3 AND s.dec BETWEEN -1.5 AND 1.5
  AND s.z BETWEEN 0.005 AND 0.12 AND s.class = 'GALAXY' AND s.zWarning = 0
ORDER BY s.ra, s.dec
```

There is **no `modelMag_r < 17.77` cut** on the spectroscopic sample. The photometric file does have `modelMag_r < 17.77 AND type = 3`, but it is not used in the H0 estimates. The spectroscopic sample therefore contains every class-GALAXY, zWarning=0 spectrum in the box with 0.005 < z < 0.12, from all SDSS programmes that obtained spectra there.

## 2. New DR18 program breakdown

Query saved in `provenance/sdss_spec_program_breakdown.json` (same box and cuts, grouped by `programname`, magnitude bin and `p.type`). It sums to exactly 3,154 rows, matching the preserved extract.

| Program | Total | r < 17.77 | r >= 17.77 |
|---|---:|---:|---:|
| legacy | 1,403 | 1,305 | 98 |
| southern | 1,002 | 281 | 721 |
| lowz_lrg | 605 | 5 | 600 |
| BOSS | 80 | 45 | 35 |
| eBOSS | 33 | 3 | 30 |
| photoz | 27 | 2 | 25 |
| ELG_SGC | 4 | 1 | 3 |
| **Total** | **3,154** | **1,642** | **1,512** |

The 1,512 rows at r > 17.77 are **47.94%** of the extract. They are not a random tail: lowz_lrg contributes 600 and southern 721, with smaller contributions from legacy, BOSS/eBOSS and photoz. These are targeted/faint programmes with different colour, luminosity and redshift selection from the main galaxy sample.

## 3. Photometric type-6 rows

The query does not require `p.type = 3`. Of the 3,154 rows, **34 have photometric type 6** (SDSS point-source/star class): 24 eBOSS, 3 BOSS, 3 legacy, 3 southern and 1 ELG_SGC; 31 of the 34 are at r >= 17.77. They have spectroscopic class GALAXY and zWarning=0, but photometric classification conflicts with the spectroscopic class. They are retained in the preserved analysis; their count is small (1.1%) but they should be flagged in any future selection model.

## 4. What this means for the real-data analysis

1. The extract is a **heterogeneous targeted spectroscopic compilation**, not a volume-limited, magnitude-limited main-sample or statistically complete catalogue. All-program targeting weights and fibre-collision/redshift-failure corrections are required for a selection-corrected analysis.
2. The Phase 2 contamination model assumes the observed part is representative. The mixed-program composition and magnitude-dependent raw count ratios violate that assumption.
3. The 47.9% tail is explained by the query and programme mix, not by a data corruption. The preserved file and SQL query are consistent. The limitation is scientific (selection), not a numerical bug.
4. The `H0 ~ 171` result remains a catalogue-selection diagnostic, not a measurement.

## 5. Available and unavailable selection information

- **Available:** public SDSS DR18 SkyServer aggregate photo/spec counts by r bin (Phase 2); program-name breakdown (Phase 3); per-row columns ra, dec, z, zErr, modelMag_r/g, photoType, clean, zWarning.
- **Not obtained:** per-object targeting probabilities, fibre-collision weights, redshift-completeness maps, full SDSS selection function, host stellar-mass/star-formation population weights, GW detection selection. These are required for a validated cosmological H0 inference.
- **No claim:** no selection-corrected cosmological inference is made.

## 6. Can the real-data analysis be strengthened further?

The present extract can support honest diagnostic checks (sky cuts, magnitude cuts, weighting sensitivity, programme splits). It cannot support a validated H0 measurement without external selection and host-population modelling. If a future mission builds a full selection function, the 34 type-6 rows and program composition should be handled explicitly.

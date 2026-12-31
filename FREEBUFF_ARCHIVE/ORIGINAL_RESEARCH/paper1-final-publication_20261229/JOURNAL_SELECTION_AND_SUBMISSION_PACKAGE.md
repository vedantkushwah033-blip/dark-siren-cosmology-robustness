# Journal Selection and Submission Package

Date: 2026-12-29.

## 1. Evaluation criteria

- Scope fit: methods for astronomical data analysis.
- Methodological contribution: finite-population variance for catalogue-plug-in estimators.
- Scientific significance: quantifies a known but under-quantified uncertainty in dark-siren cosmology.
- Expected editorial standards: MNRAS, A&A, ApJ, Astronomy and Computing.
- Comparable published work: dark-siren H0 papers in MNRAS 2026 (clustering, completeness, robust tests).

## 2. Recommendations

### Primary: MNRAS (Monthly Notices of the Royal Astronomical Society)
- Scope: astronomy and astrophysics, including methods.
- Fit: dark-siren cosmology methods paper with simulation validation.
- Comparable: multiple 2026 MNRAS papers on dark-siren clustering and completeness.
- Format: full-length research article.
- Estimated acceptance probability: moderate (methods paper, honest limitations).

### Alternative: Astronomy and Computing
- Scope: computational methods in astronomy.
- Fit: reproducible pipeline, simulation study, code availability.
- Format: shorter, methods-focused.
- Advantage: lower bar for novelty, higher emphasis on reproducibility.

### Ambitious: The Astrophysical Journal (ApJ)
- Scope: broader astrophysics.
- Fit: only if framed as a general cosmological methods contribution.
- Risk: ApJ may require stronger astrophysical results (validated H0 measurement), which this paper does not provide.
- Recommendation: submit to MNRAS or A&C first; consider ApJ only after a validated real-data analysis.

## 3. Submission checklist (MNRAS)

- [ ] Title, abstract, keywords.
- [ ] Full manuscript (FINAL_MANUSCRIPT.md converted to LaTeX).
- [ ] Supplementary material (SUPPLEMENTARY_MATERIAL.md).
- [ ] Mathematical appendix (MATHEMATICAL_APPENDIX.md).
- [ ] Figures and tables (none new; reuse from execution package if needed).
- [ ] Data availability statement: data from Zenodo 16053484 and SDSS DR18; preserved in results/.
- [ ] Code availability statement: scripts in code/; reproducibility README.
- [ ] References (complete list needed; currently placeholder).
- [ ] Cover letter draft (below).
- [ ] Author list and affiliations (to be added by authors).
- [ ] Conflict of interest statement.
- [ ] ORCID iDs.

## 4. Cover letter draft

Dear Editor,

We submit "Finite Galaxy-Catalogue Uncertainty in Dark-Siren Cosmology" for consideration as a research article in MNRAS.

The paper formalises the effect of finite galaxy catalogues on dark-siren H0 inference. When the catalogue is fixed and the number of gravitational-wave events grows, the estimator converges to a catalogue-dependent random limit whose variance does not vanish. We derive the two-level variance decomposition, a design-based Horvitz-Thompson correction, and demonstrate that this correction fails under clustered sampling. A real-data feasibility demonstration with GW230529 and SDSS DR18 reveals strong catalogue-selection sensitivity (H0 ~ 171 vs 65.7), which we diagnose as catalogue-selection misspecification rather than a measurement.

The contribution is methodological and diagnostic. We have not claimed a validated H0 measurement. All simulations, real-data pipelines, and analyses are reproducible from the provided scripts and preserved data.

We believe this work is relevant to the growing community of dark-siren cosmology analyses and provides a useful framework for quantifying and detecting catalogue-induced uncertainty.

Sincerely,
[Authors]

## 5. Abstract (final)

We study the effect of finite galaxy catalogues on dark-siren Hubble-constant inference. When the catalogue is fixed and the number of gravitational-wave events grows, the estimator converges to a catalogue-dependent random limit whose variance does not vanish. We derive the two-level variance decomposition and a design-based Horvitz-Thompson correction. Simulations show the correction works under independent Bernoulli sampling but fails under clustered sampling, with variance ratios 0.01-0.56 across five cluster sizes. A real-data feasibility demonstration with GW230529 and SDSS DR18 reveals strong catalogue-selection sensitivity (H0 ~ 171 vs 65.7), which we diagnose as catalogue-selection misspecification rather than a measurement. The paper provides a diagnostic framework for detecting catalogue-induced bias and honestly reports its limitations.

## 6. Keywords

dark siren cosmology, Hubble constant, galaxy catalogue, finite population, variance decomposition, Horvitz-Thompson, clustered sampling, catalogue incompleteness, selection bias.

## 7. Data and code availability statements

Data: GW PE samples from Zenodo 16053484 (GWTC-4.0). SDSS DR18 galaxy catalogues from SkyServer. All preserved in results/.

Code: all scripts in code/. Reproducibility instructions in REPRODUCIBILITY_README.md. Random seeds documented.
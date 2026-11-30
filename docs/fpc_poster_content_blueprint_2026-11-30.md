# FPC poster rebuild — content and layout blueprint
**Status:** content blueprint only; not a rebuilt poster. The original poster PDF/editable source and final figures are not accessible.

## Proposed title
**Finite-Population Corrections under Fixed-Frame and Regenerated-Frame Validation Designs**

## One-sentence message
The finite-population correction depends on the inferential population and conditioning structure—not merely on whether a sample is drawn without replacement.

## Recommended poster structure (three columns)

### Column 1 — Motivation and estimands
**Problem.** Validation samples are often drawn without replacement. A finite-population correction is appropriate for a fixed finite-frame design, but it should not be carried automatically into an unconditional regenerated-frame analysis.

**Two targets.**
- **T1: Fixed frame.** Generate a finite frame once; repeatedly draw SRSWOR validation samples from that same frame. Target conditional design variability around the realized frame.
- **T2: Regenerated frame.** Regenerate the frame across replications, then sample within each frame. Target unconditional superpopulation variability.

**Research question.** When does the finite-population multiplier enter the first-order variance approximation for a logistic inclusion estimator?

### Column 2 — Design and variance theory
**Synthetic inclusion mechanism**
[
q(z)=\operatorname{expit}\{2.5-4(z/z_c)^2\},\qquad z=0.1U^{1/3}.
]
Quadratic and linear working models are represented in the archived output. The linear model is misspecified relative to the quadratic generator; its target must be described as a pseudo-true parameter.

**T1 linearization**
[
\operatorname{Var}_d(\hat\beta_S\mid\mathcal F_M)
\approx\frac{1-n/M}{n}A_M^{-1}S_{u,M}A_M^{-1}.
]

**T2 principle.** Under IID frame regeneration followed by uniform SRSWOR, the selected observations are marginally IID from the superpopulation. The unconditional variance does not receive an additional finite-frame correction merely because the within-frame sample is without replacement.

**Exact nested-design result.** A size-(n) SRSWOR subsample drawn from a size-(M) SRSWOR sample from (N) units is marginally SRSWOR of size (n) from the original (N)-unit population. Conditional and marginal variance statements refer to different populations.

### Column 3 — Preliminary numerical evidence and implications
The archived table contains 496 data rows and 32 groups. Design-matched empirical/oracle variance comparisons are:

| Design | n=100 | n=300 | n=500 |
|---|---:|---:|---:|
| T1 fixed frame | 15.7–55.3% | 3.0–12.1% | 1.6–7.0% |
| T2 regenerated frame | 16.8–54.4% | 0.6–15.8% | 2.9–10.0% |

These are ranges across the available model and (z_c) settings. For T1, empirical variance is compared with `or_fpc`; for T2 it is compared with `or_nofpc`. They are descriptive preliminary results, not final validated findings.

**Interpretation.**
- The design-matched oracle comparison supports using the appropriate FPC/no-FPC reference for the two distinct targets.
- Residual finite-sample variance excess remains, especially at smaller validation sizes.
- A first-order FPC multiplier is not an exact finite-sample variance formula for a nonlinear logistic estimator.

## Figure plan (generate only after raw-code verification)
1. **Figure 1 — Sampling-design schematic:** T1 fixed frame versus T2 regenerated frame. Use a clean flow diagram with conditioning sets clearly labeled.
2. **Figure 2 — Empirical/oracle variance ratio:** one panel per design; points by (n,z_c,) and working model; horizontal reference at 1.
3. **Figure 3 — Coverage comparison:** show FPC-adjusted and unadjusted sandwich coverage with uncertainty intervals only after replicate-level coverage data are available.
4. **Table 1 — Design settings:** list (M,n,z_c), model, number of frames, and successful/attempted fits.

Do not fabricate plots from aggregated summaries. The T2 table has one aggregate row per setting, and raw replicate-level values are not currently available.

## Limitations box
- Synthetic data only.
- No LVK/GWTC/public gravitational-wave data or real Hubble-constant measurement.
- No production-pipeline or real-survey validation.
- Oracle column definitions and source code must be checked before final publication.
- T2 Monte Carlo uncertainty and fit-failure accounting are incomplete in the available file.

## Footer items still required
- Author and affiliation (only in unblinded version).
- Verified references.
- Acknowledgements (unblinded version only).
- Data/code availability statement with stable repository link after the relevant code is actually archived.

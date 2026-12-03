# FPC numerical and mathematical audit addendum

**Audit date:** 3 December 2026  
**Target branch:** `research/fpc-research-checkpoint-20261130`  
**Status:** Independent arithmetic and logic audit of the archived table; not a reproduction of the simulation.

## 1. Scope and source

This addendum audits the repository copy of `data/fpc_uploaded_output_2026-11-30.tsv` and the existing summarizer `scripts/summarize_fpc_uploaded_output.py`. The TSV contains 496 data rows (497 including the header) and 32 setting groups. It does not contain the generating simulation code, replicate-level T2 output, or failure logs.

No simulation was run. No source manuscript was edited because the actual `paper.tex`, bibliography, and compiled manuscript are not present in this branch.

## 2. Independent arithmetic checks

### 2.1 Oracle FPC identity

For every row, the archived values satisfy

\[
\frac{V_{\mathrm{oracle,noFPC}}}{V_{\mathrm{oracle,FPC}}}
=\frac{M}{M-n}
=\frac{1}{1-n/M}
\]

to displayed floating-point precision. The maximum absolute discrepancy over all 496 rows, comparing the two sides, is approximately \(5.6\times10^{-15}\).

This confirms the internal arithmetic consistency of the two oracle columns. It does **not**, by itself, independently validate the simulation or establish that either oracle column is correctly defined for the intended estimand. The empirical comparison remains separate:
- T1 fixed-frame: \(\texttt{emp}/\texttt{or\_fpc}\).
- T2 regenerated-frame: \(\texttt{emp}/\texttt{or\_nofpc}\).

### 2.2 Ratio-of-means versus mean-of-ratios

The archived summarizer reports

\[
R_{\mathrm{pooled}}=
\frac{\overline{V}_{\mathrm{emp}}}
     {\overline{V}_{\mathrm{oracle}}}.
\]

This is a ratio of group means. It is generally not equal to the arithmetic mean of the frame-specific ratios \(r_j=V_{\mathrm{emp},j}/V_{\mathrm{oracle},j}\). Both are legitimate descriptive summaries, but they answer different aggregation questions. The paper must name the chosen estimand and must not describe the ratio of means as the mean frame-level ratio.

### 2.3 Small SD-centering issue in the existing summarizer

The script calculates the T1 between-frame ratio SD using

\[
\sqrt{\frac{1}{J-1}\sum_{j=1}^{J}
(r_j-R_{\mathrm{pooled}})^2}.
\]

The conventional sample SD of the frame-level ratios instead centers at
\(\bar r=J^{-1}\sum_j r_j\). I recalculated all 16 T1 groups using the conventional center. The largest absolute difference from the currently stored SD is approximately \(6\times10^{-5}\); the numerical effect is negligible for this table and does not change the reported excess ranges. Nevertheless, if the summarizer is reused, this centering should be corrected and the output regenerated with a versioned script.

The ratio-of-means point estimate should remain unchanged.

## 3. Fit-success information visible in the archived table

The `n_ok` column reveals a small number of non-full-success cells under the apparent denominators of 300 fits per T1 frame and 3,000 fits per T2 aggregate:

| Design / setting | Encoded successful fits | Apparent attempts | Implied unsuccessful fits |
|---|---:|---:|---:|
| T1, M=4000, n=100, zc=0.07, linear | 8,995 | 9,000 | 5 |
| T2, M=4000, n=100, zc=0.07, linear | 2,998 | 3,000 | 2 |

For T1, the affected frame rows are units 3, 17, 19 (299 each) and 29 (298). All other T1 setting groups encode 300 successful fits per frame. All other T2 setting groups encode 3,000 successful fits.

The attempt denominators above are inferred from the table structure and its `n_ok` values; the original run log was not available to verify them. The table does not identify why the seven fits were unsuccessful. Do not silently treat the reported variance as unconditional over all attempted fits: if the variance was computed only from successful fits, it is conditional on fit success. Obtain the failure logs and state the failure policy before publication.

## 4. What the table supports—and what it does not

The corrected design-matched relative-excess ranges already recorded in the project are:

| Design | n=100 | n=300 | n=500 |
|---|---:|---:|---:|
| T1 fixed frame | 15.7%–55.3% | 3.0%–12.1% | 1.6%–7.0% |
| T2 regenerated frame | 16.8%–54.4% | 0.6%–15.8% | 2.9%–10.0% |

These are ranges over the listed model and \(z_c\) settings, calculated as a ratio of group-mean empirical variance to group-mean design-matched oracle variance. They are not universal bounds or Monte Carlo confidence intervals.

T1 has 30 frame-level rows per setting, so between-frame descriptive dispersion can be calculated. T2 has one aggregate row per setting with `n_ok=3000`; replicate-level T2 variance ratios and Monte Carlo uncertainty cannot be reconstructed from this file. Coverage columns are also aggregated; they must not be treated as raw independent Bernoulli observations to manufacture binomial intervals.

The archived table therefore supports a corrected descriptive arithmetic summary. It does not independently reproduce the simulations, establish uncertainty for T2, explain fit failures, or verify the later 64-setting independent implementation.

## 5. Mathematical interpretation to preserve in the paper

### 5.1 Fixed-frame target

Let \(\mathcal F_M\) be the realized frame and let \(\hat\beta_F\) be its finite-frame logistic MLE. Under SRSWOR validation sampling of size \(n\), the exact design covariance of the centered linearized score mean is

\[
\operatorname{Var}_d(\bar u_S\mid\mathcal F_M)
=\frac{1-n/M}{n}S_{u,M}.
\]

For the nonlinear logistic estimator, the resulting sandwich expression

\[
\operatorname{Var}_d(\hat\beta_S\mid\mathcal F_M)
\approx
\frac{1-n/M}{n}
A_M^{-1}S_{u,M}A_M^{-1}
\]

is a first-order approximation. It is not an exact finite-sample variance identity. The proof must justify replacing the sample Hessian along the Taylor segment by \(A_M\), including the remainder and invertibility conditions.

### 5.2 Regenerated-frame target

If the frame is generated IID from a superpopulation and a fixed-size SRSWOR subsample is selected independently of the generated values, then marginally the selected observations have the IID superpopulation distribution. Thus the unconditional first-order variance for a regular estimator has the usual sandwich scale

\[
n^{-1}A^{-1}BA^{-1},
\]

without an additional finite-frame FPC for this marginal target. Conditional on a realized frame, the design variance still has a finite-population correction. These are different variance targets, not competing formulae for the same conditioning set.

Under model misspecification, define the target as the relevant pseudo-true parameter and retain the sandwich “bread” and “meat”; do not compare a misspecified model's pseudo-true coefficient with the coefficient of the correctly specified generator.

### 5.3 Nested two-phase SRSWOR

If \(S_1\) is an SRSWOR sample of size \(M\) from a fixed \(N\)-unit population and \(S_2\) is an SRSWOR sample of size \(n\le M\) from \(S_1\), then for any fixed \(n\)-subset \(A\),

\[
\Pr(S_2=A)
=\frac{\binom{N-n}{M-n}}{\binom NM}
 \frac{1}{\binom Mn}
=\frac{1}{\binom Nn}.
\]

Therefore \(S_2\) is marginally SRSWOR from the original population. For a finite-population mean, the marginal variance uses \(1-n/N\), while the variance conditional on \(S_1\) uses \(1-n/M\). This exact combinatorial result does not by itself establish an exact variance formula for a nonlinear logistic estimator; that extension still requires a separate estimating-equation argument.

## 6. Hessian concentration correction

For logistic Hessian entries with \(|x_{ij}|\le B_j\) and \(|x_{ik}|\le B_k\), each summand lies in

\[
[-B_jB_k/4,\;B_jB_k/4],
\]

whose width is \(B_jB_k/2\). For independent bounded observations, the corresponding Hoeffding exponent is

\[
\Pr\{|H_{m,jk}-EH_{m,jk}|\ge t\}
\le
2\exp\left(-\frac{8mt^2}{B_j^2B_k^2}\right).
\]

This is not automatically the right inequality for the fixed-frame SRSWOR validation design. The manuscript must use a without-replacement concentration result under its exact assumptions, or clearly isolate an independent-observation argument. An entrywise max-norm bound must not be presented as a spectral-norm bound without an additional dimension-dependent argument.

## 7. Required next actions

1. Recover the actual FPC `paper.tex`, PDF, bibliography, and exact proof of the logistic remainder. Do not substitute this note for the manuscript.
2. Recover the simulation-generating code, frozen configuration, seeds, and logs for the 496-row table.
3. Explain the five T1 and two T2 unsuccessful fits, including whether variance estimates condition on successful fits.
4. Recover T2 replicate-level outputs and calculate Monte Carlo uncertainty at the replicate level.
5. Recover the later 64-setting independent implementation and verify its code independence, estimands, configurations, and agreement metrics.
6. Correct the SD-centering line in a versioned copy of the summarizer if it is used again.
7. Verify all references against the actual bibliography and original publications.
8. Only after those steps, integrate the corrections into the actual manuscript and compile/review the final PDF.

## 8. Literature anchors for the design framework

- Rao, Scott, and Benhin (2002), “Analysis of Complex Survey Data Using Inverse Sampling,” *Proceedings of Statistics Canada Symposium 2002*. The paper develops an estimating-equations approach for census regression parameters, including logistic regression, and distinguishes unconditional subsampling distributions from conditional ones. It is relevant methodological background, not evidence that the present simulation is correct.
- Penn State STAT 506, “Estimating Population Mean and Total under SRS.” This provides a teaching derivation of the standard SRSWOR finite-population variance factor. It is a background source, not a substitute for a proof for the nonlinear logistic estimator.

## 9. Audit conclusion

The archived table's FPC oracle columns are internally consistent to machine precision. The empirical-to-oracle comparisons show residual discrepancies that are larger at smaller validation sizes in the displayed settings. The table also encodes a small number of unsuccessful fits, which need explicit treatment. The most important scientific blockers remain the absent manuscript source, absent generating code and run logs, absent T2 replicate-level output, and unverified logistic remainder proof. No claim of independent reproduction or submission readiness is warranted from this audit alone.

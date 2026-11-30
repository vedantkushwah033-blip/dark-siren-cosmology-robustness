# FPC research checkpoint — 2026-11-30

## Purpose and status

This checkpoint preserves the current discussion and the next research actions for the finite-population correction (FPC) study. It is a research note, not a replacement for the manuscript, code, raw simulation outputs, or an independently verified audit.

**Working title:** *Finite-Population Corrections under Independent Validation Sampling: Implications for Galaxy-Catalogue Inclusion Modelling in Dark-Siren Cosmology.*

**Scope:** synthetic statistical study. Do not describe it as validation of LVK/GWTC data, a production dark-siren pipeline, a real Hubble-constant measurement, or a real survey. The study is not currently established as production-code validation.

## Current evidence and provenance

The user reports the following project status (not independently re-executed in this checkpoint):

- A 9-page draft exists at `fpc_paper/paper.tex` and `fpc_paper/paper.pdf`.
- Core proofs are reported for SRSWOR variance, nested-subsample covariance, no FPC under regenerated frames, and a first-order logistic-estimator variance with a remainder bound.
- The user reports exact enumeration, 615,467 successful fits, a nested-subsample experiment, and 33/33 numerical checks.
- A separate implementation is reported to share no code with the first implementation and to agree across 64 settings. Reported agreement z-scores: mean -0.18, SD 1.06, with 3/64 exceeding 2 in absolute value.
- An oracle check reportedly supports the fixed-frame correction factor (1-n/M), while showing residual variance inflation: approximately 1–13% for (n\geq 300), and up to 56% at (n=100) in rare-event settings.
- These claims require the actual source code, logs, configurations, and oracle output for independent verification. Agreement between implementations does not rule out shared conceptual assumptions.

An accessible uploaded text file, `Pasted text.txt`, contains a tab-separated output with 497 lines (header plus rows). Its columns are:
`test, M, n, zc, kind, unit, n_ok, emp, or_fpc, or_nofpc, mean_sand, mean_sand_fpc, cov95_sand, cov95_sand_fpc`.
It contains T1/T2 results, including many T1 frame-level rows and T2 aggregate rows. Do not treat this older file as the newly reported 64-setting agreement report or the new oracle-check output unless provenance confirms that relationship. The file was read as text but not fully recalculated in this checkpoint.

## Statistical setup and distinctions

### Fixed-frame (T1)

- Generate one finite population of size (M).
- Fit the full-frame logistic coefficient (β_F).
- Repeatedly draw SRSWOR validation samples of size (n) from that fixed frame.
- Conditional first-order design variance:
[
V_d(\hat\beta\mid\mathcal F_M)
\approx
\frac{1-n/M}{n}A_M^{-1}S_{u,M}A_M^{-1},
]
where
[
A_M=M^{-1}\sum_i p_i(1-p_i)x_ix_i^\top,
\qquad
u_i=x_i(R_i-p_i),
]
and (S_{u,M}) is the finite-frame covariance of the score contributions (use explicit centering; verify the full-frame score residual numerically).
- This is a first-order approximation, not an exact finite-sample logistic variance identity. The Hessian replacement and remainder must be stated and justified.

### Regenerated-frame (T2)

- Regenerate an IID frame in each replication, then draw an SRSWOR subsample of size (n).
- Marginally over frame generation and sampling, the selected sample is IID from the superpopulation under the stated IID frame-generation and uniform SRSWOR assumptions.
- The unconditional first-order variance is therefore of sandwich form
[
V(\hat\beta)\approx n^{-1}A^{-1}BA^{-1},
]
with no additional finite-frame FPC in this marginal superpopulation target.
- Keep conditional design variance and unconditional superpopulation variance distinct.

### Correct specification and misspecification

- Under correct specification, information equality gives (A=B) under the usual regularity conditions.
- Under misspecification, generally (A\ne B), and the sandwich form is required.
- For a misspecified logistic model with true event probability (q(z)) and fitted probability (p^*(z)),
[
E[(R-p^*)^2\mid Z=z]
=q(z)(1-q(z))+(q(z)-p^*(z))^2.
]
- Do not compare a misspecified model's pseudo-true coefficient to the coefficient of the correctly specified generating model.

## Corrections to incorporate into the manuscript

### 1. Hessian concentration proof

For logistic Hessian entries,
[
H_{m,jk}(\beta)=m^{-1}\sum_i
p_i(\beta)(1-p_i(\beta))x_{ij}x_{ik}.
]
If (|x_{ij}|\le B_j) and (|x_{ik}|\le B_k), each summand lies in
[
[-B_jB_k/4,\;B_jB_k/4],
]
because (0\le p(1-p)\le 1/4). The interval width is (B_jB_k/2), not (B_jB_k/4). For independent bounded observations, Hoeffding gives
[
\Pr(|H_{m,jk}-EH_{m,jk}|\ge t)
\le 2\exp\left(-\frac{8mt^2}{B_j^2B_k^2}\right).
]
Do not apply this independent-observation bound to SRSWOR without using an appropriate finite-population concentration result. Recheck the exact theorem assumptions and parameter region before inserting the bound.

### 2. Existence of the finite-frame estimator

Explicitly assume the finite-frame logistic MLE exists and is finite. Full column rank alone is insufficient: complete or quasi-complete separation can prevent a finite MLE. State the necessary conditions (including no separation and a finite unique maximizer) and ensure the Hessian inverse is well-defined at the estimator.

### 3. Two-phase SRSWOR proposition

Let a population contain (N) units. Draw (S_1) of size (M) by SRSWOR, then (S_2) of size (n\le M) by SRSWOR from (S_1). For any fixed (n)-subset (A) of the original population,
[
\Pr(S_2=A)
=\frac{\binom{N-n}{M-n}}{\binom NM}
\frac{1}{\binom Mn}
=\frac{1}{\binom Nn}.
]
Thus, marginally over both phases, (S_2) is SRSWOR of size (n) from the original population.

For a finite-population mean, this yields
[
\operatorname{Var}(\bar y_{S_2})
=\frac{1-n/N}{n}S_N^2
]
marginally, whereas conditionally on (S_1),
[
\operatorname{Var}(\bar y_{S_2}\mid S_1)
=\frac{1-n/M}{n}S_M^2.
]
This is an exact sampling-design proposition for the sample mean. Extension to the logistic estimator requires a separate linearization/estimating-equation argument; do not claim the proposition alone proves an exact logistic variance formula.

## Oracle-check reporting

Define relative excess as
[
\text{Excess}=V_{\mathrm{oracle}}/V_{\mathrm{first-order}}-1.
]
Report the first-order FPC factor and the oracle variance comparison separately. The user-reported 1–13% residual inflation for (n\ge300), and up to 56% at (n=100) in rare-event cases, should be described as observed finite-sample discrepancies in the examined settings—not as a universal second-order correction. Include setting-level values, Monte Carlo uncertainty, and exact provenance before making quantitative claims.

## Numerical and implementation audit checklist

- Fix Newton line-search logic: if no step is accepted, return failure; do not update to a rejected candidate.
- Require gradient/score convergence and report full-frame score residual.
- Explicitly center score contributions before computing their finite-frame covariance.
- Guard variance calculations when fewer than two successful fits exist.
- Record attempted fits, successful fits, failed frames, and failure causes; do not silently discard failures.
- Diagnose separation, Hessian minimum eigenvalue, condition number, coefficient norm, fitted probability range, and failure type.
- Keep T1 within-frame variance, between-frame variation, and T2 unconditional variance separate.
- Use the correct aggregation estimand: equal-weight mean of frame-level ratios is not a pooled variance ratio.
- Quantify Monte Carlo uncertainty at both the frame and within-frame levels.
- Report coverage binomial intervals, variance-ratio uncertainty, bias, empirical variance, MSE/RMSE, interval width, and fit failure rates.
- Treat a 2M Monte Carlo oracle as an approximation, not an exact oracle; compare with independent quadrature and quantify its error.
- Examine sampling fractions (n/M), not only sample sizes (n).
- Study the first-order remainder under fixed-(M) and increasing-(M) regimes.
- Do not silently condition on successful fits if failure probability is material.

## Manuscript framing and conclusion

The study is synthetic and statistical. It should not claim universal superiority or real-data validation. The central distinction is the inferential target and conditioning set: fixed-frame conditional design inference versus marginal inference over nested sampling phases or regenerated IID frames.

Suggested cautious conclusion:
> The finite-population correction is determined by the sampling design and the population relative to which inference is conducted. Under fixed-frame validation sampling, the correction reflects the validation sample's fraction of that frame. Under nested sampling, the relevant correction depends on whether inference is conditional on the first-phase sample or marginal over both sampling phases. The oracle experiments support the first-order correction factor in the examined settings, while also indicating residual finite-sample variance inflation, particularly for small validation samples and rare-event conditions. These findings motivate explicit consideration of higher-order effects when applying first-order variance approximations.

## Submission and document work still outstanding

- Inspect and revise the actual `paper.tex`; preserve original files and create corrected copies.
- Rebuild the PDF only after proof and numerical checks pass.
- Verify every reference marked with a dagger (†).
- Prepare blinded full paper (maximum 30 pages) and blinded summary (maximum 4 pages of text, with the competition's additional figure/table/reference allowance).
- Rebuild abstract and poster after final scientific corrections.
- Prepare RAM&A requirements brief only from current official instructions.
- Make a final readiness/eligibility assessment separately from scientific quality.

## ASA AIG Student Paper Competition — eligibility checklist

The competition information previously supplied by the user stated:
- Deadline: 1 Dec 2026, 11:59 PM Pacific = 2 Dec 2026, 1:29 PM India time.
- Student must have been full-time on 1 Dec 2025.
- Candidate must be principal contributor; research primarily conducted while a student.
- Paper must have been submitted to a peer-reviewed publication venue between 1 Dec 2025 and the deadline; a preprint or GitHub repository alone does not meet this condition.
- Advisor/coauthor letter on institutional letterhead, signed, under one page, confirming eligibility and contribution.
- ASA Astrostatistics Interest Group (AIG) membership is specifically required; general ASA membership alone may not suffice.
- Submission requires CV, signed letter, blinded full paper, blinded summary, and original unblinded paper submitted for publication.
- Verify all eligibility points with the competition organizers. Do not claim the user is eligible unless full-time student status on the specified date, peer-reviewed submission, AIG membership, and truthful contribution letter are established.
- User has reported that much work was AI-assisted. The user must be able to explain and defend the derivations and must not overstate authorship or contribution in any advisor letter.

## RAM&A conference context

- Conference: Recent Advances in Mathematics & Applications (RAM&A 2026), NSUT Delhi, 22–24 Dec 2026.
- Paper ID 301; accepted abstract title: “Propagating Finite-Validation Uncertainty in Galaxy-Catalogue Selection for Dark-Siren Cosmology.”
- Official contact previously supplied: rama2026@nsut.ac.in; website: https://rama2026.org.
- User requested registration-fee assistance due to limited household income. A committee reply said the request was under consideration and viewed positively; this is not a confirmed waiver. Do not advise paying an unaffordable fee based on that reply.
- Confirm exact current deadline and submission channel from official instructions before acting; do not confuse abstract deadline, optional full-paper deadline, and registration deadline.

## Repository safety / workflow rules

- Repository: `vedantkushwah033-blip/dark-siren-cosmology-robustness`.
- Preserve the default `main` branch. Do not modify main, merge PRs, or perform destructive Git operations.
- Use research branches only; retain originals and make corrected copies.
- This checkpoint is being saved on branch `research/fpc-research-checkpoint-20261130`, based on `research/asa-paper-resolution-20261128`.
- This file is a checkpoint note only. It does not contain the manuscript, code, complete raw results, PDF, abstract DOCX, or poster PDF.

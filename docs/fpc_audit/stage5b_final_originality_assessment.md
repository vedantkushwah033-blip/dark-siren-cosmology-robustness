# Stage 5b — Final originality assessment (as of 20 Dec 2026; AI review only — no human has verified any item)

## A. Genuinely new mathematical results
**None established.** Candidates whose novelty is *unverified* (primary literature incomplete) and which are at most routine technical results:
1. Prop 5(c′) (truncated-estimator variance expansion for the SRSWOR logistic fit with exponential existence/tail control, plus the reviewer's (1−f)-refined bound — a sketch). Proof AI-reviewed; no human review.
2. Theorem 7′ (invariant second-order block 2Cov_R(H0,b) in the variance of a Hájek estimator with estimated weights; parametrisation-dependence of the 'cross term'). A bounded refinement of a two-step delta-method decomposition.
3. Exact non-existence probability of the logistic MLE under SRSWOR (intercept-only; one covariate with distinct values — the latter from the owner's paper2 branch, small-case brute-force confirmed by me). Neat counting result; novelty unchecked.
## B. New applications / methodological adaptations
- Logistic (nonlinear) analogue of the AAIW descriptive-estimand FPC for validation-fitted inclusion probabilities, with finite-n bounds.
- Target taxonomy (census frame β_F, superpopulation β\*, parent census) for incomplete-catalogue inference with a validation subsample, including the two-phase M-versus-N correction (M-based FPC understates by (1−n/N)/(1−n/M) — an exact elementary fact).
- Variance decomposition for a catalogue-level Hájek estimator with fitted weights and an independent validation sample (adaptation of Newey–McFadden/Kim–Kim to this setting).
## C. Established results being restated
Thm 1 (SRSWOR variance, nested covariances), Thm 2 (regenerated-frame total variance σ²/n), Prop 3 (two-phase SRSWOR), closed-form Wald coverages 2Φ(1.96√(1−f))−1, B−A=E[(π0−π)(1−2π)φφ′], Lemma 4 (M-estimator moment/bias/sandwich expansion), Prop 5(a)(b) first-order linearisation and 'FPC on the sandwich' (AAIW for linear models; design-based logistic linearisation: Binder/Morel), Theorem 7's identity (two-step variance), the superpopulation 'no FPC' principle (Berger 2025 abstract; AAIW).
## D. Numerical evidence
- Exact enumerations (author's two scripts re-run, outputs byte-identical; my independent script; all pass) — sample means only.
- Exact/cheap checks I ran: Lemma 4 intercept-only (bias and variance constants match theory), non-existence count vs LP (134/134), Theorem 7 toy decomposition (residual ≤4e-18).
- **Replication A′:** new code; with the original master seed it regenerates `cells.csv` and the 75-file raw manifest whose SHA-256 prefixes equal those recorded for the original (132e007de4d681ff, 614b79684b47e250), and all 288 transcribed numbers; with a fresh seed all five hypothesis verdicts agree qualitatively (H2/H3a counts differ by one boundary cell). Scope: one generator and β, Design II, synthetic, four evaluation points. Original source files remain unavailable.
- Not tested anywhere: Theorem 7′/weights, penalised MAP, Design I, rare events, real catalogues.
## E. Claims to remove or weaken
1. Any suggestion that the FPC-follows-the-target principle is new (AAIW; Berger; textbook).
2. 5(c): remove; replace by 5(c′) (β̃, explicit fill-in, (1−f) caveat) or state only the first-order claim.
3. 'Reading Lemma 4(3)': remove the link between the lemma's remainder and the n=100 variance deficit.
4. Remark 1: replace by the precise statement (cross term not separable from the same-order curvature term; parametrisation-dependent); do not say 'incorrect'.
5. 'Relative error O(n^{−1/2})' for fixed frames without (1−f).
6. 'Confirmatory' wording for Experiment A until the evidence chain is described exactly: original files absent; A′ reproduces recorded hash prefixes.
7. Unpenalised-MLE variance statements (undefined) → β̃, penalised or conditional on existence.
8. Literature-positioning sentences based on abstracts.
## F. Bottom line
A defensible paper exists only as a **careful methodological/expository contribution (CONDITIONAL GO)** with explicit prior-art attribution, not as a new-theorem paper. Conditions before manuscript revision: (i) owner supplies Berger 2025 / Binder 1983 / Fuller 2009 / Kim–Kim 2007 full texts and resolves 'Chen–Kim (2014)'; (ii) a **qualified human** independently reviews 5(c′) and 7′ — **not yet done**; (iii) owner confirms the stage plan numbering.

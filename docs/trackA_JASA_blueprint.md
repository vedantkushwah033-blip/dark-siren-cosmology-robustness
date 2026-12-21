# Track A (target: JASA T&M) — Decision-theoretic feedback selection under uncertain module reliability: research blueprint

Branch `research/jasa-trackA-feedback-selection-20261221` (from `fdebdeff`). Blueprint only: no theorem is established, no manuscript is begun. All ISBA phases 1–19 untouched. No human review. Literature coverage is **targeted, not a systematic review of JASA/JRSSB 2015–2026** (I have no journal-index access; see §9 for what a real review needs).

## 1. Prior-art matrix (what I actually read, and the level)
| Work | Level | What it already settles |
|---|---|---|
| Carmona & Nicholls 2020 (arXiv:2003.06804), SMI | full page text incl. supplement | η chosen by estimated elpd (CV/WAIC, grid ~20); explicitly no optimality theory; 36% of simulated datasets have η*∉{0,1} |
| Nicholls, Lee, Wu, Carmona 2022 (arXiv:2201.09706) | full text | cut and SMI are valid, order-coherent Gibbs updates for *prequentially additive* losses; η/δ by ELPD |
| Frazier & Nott (arXiv:2301.10911) | chars 0–100k of 184,702 | asymptotics under local misspecification h=f1f2{1+ψᵀζ/√n}; cut unbiased, full biased by I⁻¹η; **only cut credible sets have valid coverage**; stabilised SMP beats cut and full in P-risk for d>2 (Stein-type); proofs unseen |
| Frazier & Nott (arXiv:2202.09968), generalized-Bayes cutting | abstract only | semi-modular posterior + coupling-sensitivity diagnostics; no selection rule seen |
| Liu & Goudie, JRSSB 87(4):1171 (2025) | chars 0–100k and 100k–end of 464k | DAG-general cut; Thm 2 cut = KL-closest to cut-compatible joint; no selection criterion for partial cutting; no "cut=joint" characterisation seen |
| Kock, Frazier, Smith, Nott (arXiv:2603.11457v3, 2026) | abstract only | per-module influence parameters chosen by Bayesian optimisation; "theoretical properties" of the semi-modular posterior proved (unseen) |
| Learning-rate selection: Wu & Martin 2020 (arXiv:2012.11349) | full page | SafeBayes, Holmes–Walker, Lyddon et al., Syring–Martin GPC compared; **no regret/minimax guarantee for rate selection**; GPC lacks a formal validity proof |
| Prediction with expert advice (Vovk's aggregating algorithm; Cesa-Bianchi & Lugosi 2006) | **recalled, not read** | the Bayes mixture of K experts has log-loss regret ≤ log K against the best expert, pointwise; a continuous family costs ~(d/2)log T |
| Shrinkage under local misspecification (Hjort–Claeskens 2003 FIC; Hansen 2016/2017; Stein) | **recalled, not read** | limit-experiment risk comparisons of a biased efficient and an unbiased inefficient estimator; James–Stein-type dominance for d>2 |
| Stein/recentred confidence sets (Hwang–Casella; Tseng–Brown) | recalled only | coverage-valid adaptive sets in the Gaussian limit |
| Bissiri–Holmes–Walker 2016; Grünwald–van Ommen 2017; Syring–Martin 2019; Bhattacharya–Pati–Yang 2019 | recalled only | generalised/fractional posteriors, learning-rate theory |
| This project (Phases 13–19, exact numerics) | own | Bregman/CGF structure of tempered regret; J/I asymmetry; no universal η; no universal J≥I |

## 2. New observation in this phase (deterministic, E1 grid, 48 configs)
`research/trackA_jasa/bma_vs_tempering_E1.py`: Bayesian model averaging of the cut and joint posteriors with data-dependent weights ω(r,c)=w₀Q(r,c)/{w₀Q+(1−w₀)P\*} (w₀=½) has **smaller maximum regret over the two truths than the best fixed tempering η in 48/48 rows (ratio 0.31–0.94)**. This is not a theorem: it is favourable by construction (the truth is exactly one of the two averaged regimes) and says nothing about truths outside the pair. But it shows that a "minimax η" is the wrong object when the uncertainty is a *discrete* reliability regime: averaging dominates fixed tempering, and averaging's pointwise guarantee (regret ≤ log 2) is the standard expert-advice bound.

## 3. What is already implied
- Worst-case (even adversarial-data) log-loss regret ≤ log K against K candidate posteriors/predictives: Vovk/Cesa-Bianchi–Lugosi (recalled). Any “minimax regret guarantee for choosing between cut and joint” in a prequential setting is a corollary.
- Asymptotic risk/shrinkage trade-off between cut and full: Frazier–Nott Lemma 2, Thms 1–2, and the Hansen/Hjort–Claeskens/Stein literature (recalled).
- η-selection by predictive criteria: Carmona–Nicholls, Nicholls et al.
- Coverage of generalized-posterior credible sets by calibration: Syring–Martin (no proof of validity per Wu–Martin).

## 4. Precise remaining questions (candidate, none established)
Q-A1. **Non-prequential, single-dataset coverage-constrained selection.** Under local misspecification (Frazier–Nott Assumption 2) can a data-driven η̂ give credible sets for the shared parameter with asymptotically valid coverage *uniformly over the bias η* and strictly smaller expected volume than the cut set for d>2 — a Stein-type confidence-set result for semi-modular posteriors? Frazier–Nott show cut is valid and full is not; whether a calibrated intermediate η exists is not in the parts I read; Kock et al. 2026 may contain related properties (unseen).
Q-A2. **Finite-sample exact regret theory for count/selection feedback (E1 family):** is there a sharp functional of log Z (e.g. its CGF skewness) that predicts J/I and η* across models? Numerically E1 found no clean statistic (second-order criterion median error 20%); open but low-prospect.
Q-A3. **Which discrete-regime uncertainty sets admit exact minimax feedback rules** in the exponential-family path {fZ^η} (Bregman geometry): classification of when the minimax tempered rule beats averaging (it does not in E1).
Q-A4. **Calibration of η by hierarchical modelling of reliability** (a prior on η/regime and its frequentist behaviour) vs ELPD selection: no theory in the sources read.

## 5. Candidate original results and honest novelty rating
| Candidate | Statement | Prior-art risk | Feasibility | Originality (my rating) |
|---|---|---|---|---|
| A-T1 | Uniform-in-bias asymptotic validity + volume dominance of a Stein-type semi-modular credible set (d>2) | **High** (Stein confidence sets; Frazier–Nott; Kock et al. 2026 unseen) | Medium; needs Frazier–Nott proofs | Low–medium if new |
| A-T2 | Exact regret asymmetry theorem for thinning feedback (J/I increasing in v) | Low for the specific claim, but no proof yet | Low (E1 numerics only; J≥I false in general) | Low (model-specific) |
| A-T3 | Minimax regret of fixed tempering vs averaging in exponential-family path (two-regime) | Medium (expert-advice theory) | High (elementary) | Low |
| A-M1 | Method: cut/joint model averaging with reliability prior, and its calibration | Medium (stacking, BMA) | High | Low |
JASA T&M requires a substantial new theorem or method with broad significance; **none of A-T1…A-M1 currently meets that bar.** A-T1 is the only one with a plausible route, and it depends on unread proofs and on whether Kock et al. already prove it.

## 6. Failure conditions / counterexample targets
- J≥I fails generally (52/3000 grid cases) ⇒ no ordering-based decision rule.
- Fixed η=0.25 worse than cut for Beta(1,1) priors (E1) ⇒ no universal η.
- Averaging weights depend on the correctness of the regime prior; under truths outside the pair regret is unbounded by log 2 (needs a third regime; test).
- Stein-type dominance requires d>2 and fails for d≤2 (Frazier–Nott Thm 2 hypothesis).

## 7. Computational validation plan
1. Exact (deterministic) extension of E1 to a continuum of truths with matched marginals: the Schrödinger/entropic-coupling family γ_t(π,c)∝a_t(π)b_t(c)Z_c(π)^t (Sinkhorn scalings; t=0 neutral, t=1 joint Q). *Derivation (unverified):* the oracle posterior is f·ã_t·Z^t, i.e. a **data-independent prior tilt ã_t plus tempering t** — connecting the “absorb feedback into a data-independent prior transformation” question to selection. Needs a short deterministic Sinkhorn computation (<1 CPU-hour).
2. Gaussian limit-experiment computation of coverage and volume for adaptive η̂ (deterministic numerical integration; no Monte Carlo) before any simulation.
3. Only if (1)–(2) show a clean law: Monte Carlo coverage study (needs your approval; hours on a laptop).

## 8. Applications
Capture–recapture/finite-population with a validation module (existing), copula marginal/dependence modules (Kock et al.), epidemic multi-source models (cut literature). No dataset is yet chosen.

## 9. Suitability
JASA T&M: **not currently suitable**; would need A-T1 proved with real novelty plus a convincing application. A more realistic target for the present material is a methodology/computation paper (e.g. *Bayesian Analysis*, *Statistics and Computing*) or a note. A genuine JASA review of 2015–2026 needs (i) journal table-of-contents access, (ii) Frazier–Nott and Kock et al. full proofs, (iii) a modular-inference expert.

## 10. Prioritised roadmap
1. Obtain & read: Frazier–Nott 2301.10911 proofs; Kock et al. 2603.11457 full; Hansen (2016, 2017), Hjort–Claeskens (2003); Vovk (1990) / Cesa-Bianchi–Lugosi (2006) ch. 3; Syring–Martin (2019); Grünwald–van Ommen (2017). (≈1 session)
2. Decide whether Q-A1 is already proved (kills or confirms the track). (≈1 session)
3. Deterministic Sinkhorn/E1b computation (item 7.1). (≈1 session)
4. Only then attempt a proof of A-T1 in the Gaussian limit experiment; independent human check. (2–4 sessions, uncertain)
5. Manuscript only if 2–4 survive.
**Overall: probability that Track A yields a JASA-level contribution, in my judgement, is low (<10%) before reading Frazier–Nott's proofs and Kock et al.**

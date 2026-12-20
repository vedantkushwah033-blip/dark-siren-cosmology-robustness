# Stage 4 — Literature and prior-art comparison

Access levels: FULL / PARTIAL / ABSTRACT (abstract or record page only) / SECONDARY (cited by a repo note or aggregator) / RECALLED (memory; unverified) / NOT ACCESSED. Searches run 20 Dec 2026 via WebSearch/WebFetch only; the shell cannot reach publisher PDFs. **No paper below was read in full by me in this stage.**

| Source | What it actually establishes (at the level read) | Access | Overlap with manuscript |
|---|---|---|---|
| Abadie, Athey, Imbens, Wooldridge, "Sampling-based versus design-based uncertainty in regression analysis", Econometrica 88(1):265–296 (2020), arXiv:1706.01778 | Distinguishes descriptive (finite-population), causal-sample and causal-population estimands for **linear** regression. Thm 3: √N(θ̂−θ_descr)→N(0,(1−ρ)Γ⁻¹Δ_ehwΓ⁻¹) with ρ the sampling fraction; EHW is conservative for descriptive/causal targets; estimator V̂=(1−ρ̂)V̂_ehw. States explicitly it focuses on linear models and that other settings "would need to be worked out." | PARTIAL (arXiv text extraction via WebFetch; theorem statements seen, proofs not) | **Direct**: Prop 5's "FPC multiplies the sandwich" is the logistic analogue of AAIW Thm 3 |
| Berger, "Unconditional variance estimation under complex surveys", Int. Stat. Rev. (2025) doi 10.1111/insr.70001, Southampton ePrints 504096 | Abstract: samples and variables random; variance estimator with **no FPC and no joint-inclusion probabilities** even with large sampling fractions/without replacement; asymptotically unbiased under unequal-probability, stratified, multistage, informative designs; parameters defined by estimating equations incl. GLM parameters; tests; systematic sampling. Accepted manuscript was under repository embargo until 1 Jul 2026 (now lapsed — the owner may be able to download it) | ABSTRACT | **Direct** for Theorem 2 / "FPC absent for superpopulation target", incl. GLM |
| Berger (2022), Scand. J. Stat., doi 10.1111/sjos.12590, ePrints 456395 | Unconditional empirical-likelihood approach; no negligible-sampling-fraction assumption; estimating equations; inclusion probabilities need not be known | ABSTRACT | Same theme, earlier |
| Chen & Kim (2014), "Population empirical likelihood for nonparametric inference in survey sampling", Statistica Sinica 24:335–355 | Single empirical likelihood defined for the **finite population**, design in the constraints; optimal for some designs; combines auxiliary info | ABSTRACT | Peripheral: finite-population likelihood framework; no logistic FPC or estimated-weights result. *(If a different Chen–Kim 2014 paper was meant, please send title.)* |
| Kim & Kim (2007), Canad. J. Stat. 35(4):501–514 | Weighting by inverse **estimated** response probability; asymptotics; estimator with MLE-estimated probability generally more efficient than with the true probability; variance estimators accounting for estimation (simulation) | ABSTRACT (KAIST record) | **Direct** for Theorem 7 (estimated weights): same-sample estimation *reduces* variance; Theorem 7 concerns an independent validation sample |
| Henmi & Eguchi (2004), Biometrika 91(4):929–941 | Estimated nuisance parameter can improve efficiency; explanation by projected estimating functions | ABSTRACT | Explains the same-sample vs independent-sample distinction |
| Newey & McFadden (1994), Handbook of Econometrics vol. 4 (two-step M-estimators) | First-step estimation changes the second-step variance except under an orthogonality condition (via Wikipedia summary; formula not seen) | SECONDARY | **Direct** for the V_cat+E[g′Σg] structure |
| Binder (1983), Int. Stat. Rev. 51:279–292; Fuller (2009) *Sampling Statistics*; Särndal–Swensson–Wretman (1992) | Taylor-linearisation variance of estimators defined by estimating equations (incl. logistic) under finite-population designs; two-phase variances | RECALLED / NOT ACCESSED | Likely **direct** for Prop 5 and Prop 3; must be checked before any novelty claim |
| Hájek (1960) Magyar Tud. Akad. Mat. Kut. Int. Közl. 5:361–374; Cochran (1977) | Classical SRSWOR variance (1−n/M)S²/n and finite-population CLT | RECALLED (a PDF of Hájek 1960 appears in search results, not opened) | Theorems 1, 3 are textbook |
| Benhin–Rao–Scott (2003), Wang (2025, Biometrics 81(3)), McCullagh (2008, JRSS-B 70(4)), Bellec–Koriyama (2024), Amorim et al. (2021) | per 3 Dec repo note | SECONDARY | Context |
| Cox & Snell (1968); Firth (1993); Albert & Anderson (1984) | O(1/n) bias of MLE; existence/separation in logistic regression | RECALLED | Lemma 4 bias term; Prop 5(c) existence |
| Hoeffding (1963, JASA 58:13–30) | Thm 4: without-replacement sums dominated in convex order by with-replacement | RECALLED (cited in manuscript) | Tool |

## Component-by-component prior-art verdict
- Thm 1 (SRSWOR mean variance, nested covariance): textbook.
- Thm 2 (regenerated frame, total variance σ²/n): textbook law of total variance; Berger/Hartley-Sielken type statement.
- Prop 3 (two-phase SRSWOR: parent FPC): standard two-phase sampling.
- Lemma 4: standard M-estimation expansion (Stage 1).
- Prop 5 (FPC on sandwich for the census logistic coefficient): AAIW Thm 3 (linear) + Binder-type linearisation (nonlinear, RECALLED). **The logistic-specific, uniform-in-frame, finite-n statement with exponential existence bound may not be written down in this exact form; unverified.**
- Thm 7 / 7′: two-step delta method (Newey–McFadden; Kim–Kim for same-sample). Second-order conditional-bias covariance term: not found in any source I accessed — absence of evidence at ABSTRACT level only.
## Open literature questions (need primary texts)
1. Berger 2025 full text: does it treat the census (finite-population) target for GLMs with FPC? Does it treat estimated inclusion probabilities from a separate sample?
2. Binder 1983 / Fuller: explicit logistic-regression FPC on the sandwich.
3. Any paper on exact finite-frame non-existence probabilities of logistic MLE under SRSWOR (paper2 derives it for 1-D; novelty unchecked).
4. Astro-statistics usage (selection-function estimation with validation samples): not searched in this stage.

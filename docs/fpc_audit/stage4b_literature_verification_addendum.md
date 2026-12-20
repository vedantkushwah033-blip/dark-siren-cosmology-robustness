# Stage 4 addendum — remaining literature verification (20 Dec 2026)

Access levels: FULL / PARTIAL / ABSTRACT / RECORD (bibliographic page only) / NOT ACCESSED. The shell cannot reach publisher PDFs; WebFetch gives model-written extractions of pages it is allowed to open. **Nothing below was read in full.** Priority items requested by the owner:

| Item | Result of this attempt | Level | What remains |
|---|---|---|---|
| Berger (2025) ISR, doi 10.1111/insr.70001 | Southampton ePrints 504096: abstract only (no FPC, no joint-inclusion probabilities, estimating-equation parameters incl. GLM, unequal-probability/stratified/multistage/informative designs, tests, ordered systematic sampling). The accepted manuscript was listed as restricted until 1 Jul 2026; not retrievable by me | ABSTRACT | **Owner to download the accepted manuscript** (embargo date has passed) or the OUP/Wiley PDF; needed to decide whether the *census* (finite-population) GLM target, estimated inclusion probabilities, or logistic existence are treated |
| Kim & Kim (2007), Can. J. Stat. 35(4):501–514 | KAIST record: weighting by inverse estimated response probability; estimated-by-MLE version generally more efficient than known-probability version; variance estimators accounting for estimation; extension to regression estimator | ABSTRACT (authors not shown on the record page) | Full text (same-sample vs independent-sample variance formula) |
| Binder (1983), Int. Stat. Rev. 51; doi 10.2307/1402588 | Bibliographic record only (zbMATH 0535.62014; MSC 62D05, 62J05) — no abstract | RECORD | Full text; must check explicit estimating-equation linearisation with design variance |
| Morel (1989), Survey Methodology 1989002 (found while looking for Binder) | Abstract: consistent estimation of generalised logistic model parameters and covariance under complex designs; Taylor linearisation; a positive-definite modification | ABSTRACT | Shows logistic Taylor-linearisation under complex designs is long established (design-based), supporting "not new" for the first-order linearisation |
| Fuller (2009), *Sampling Statistics* | Not reachable (book) | NOT ACCESSED | Owner/library copy: chapters on estimating equations/regression estimators and two-phase |
| Abadie–Athey–Imbens–Wooldridge (2020), Econometrica 88(1):265–296, arXiv:1706.01778 | arXiv text extraction: Thm 3 (descriptive estimand variance (1−ρ)Γ⁻¹Δ_ehwΓ⁻¹, causal-sample no ρ term, causal-population ρΔ_cond+(1−ρ)Δ_ehw), EHW conservative, V̂=(1−ρ̂)V̂_ehw for descriptive, **linear models only** — the paper says other settings "would need to be worked out" | PARTIAL (theorem statements, no proofs) | Proofs not read |
| Chen–Kim (2014) | **Cannot be identified with certainty.** The only Chen & Kim (2014) paper found is Statistica Sinica 24:335–355, *Population empirical likelihood for nonparametric inference in survey sampling* (abstract read: single finite-population EL with the design in the constraints). It has no logistic-FPC or estimated-weights result. A plausibly intended alternative from the same issue is **Kim & Haziza (2014), Statistica Sinica 24:375–394, "Doubly robust inference with missing data in survey sampling"** (abstract read: DR variance estimation, asymptotic properties; page says nothing on finite vs super-population). The repository and manuscript do not contain a "Chen–Kim" citation; the manuscript cites "Chen, Li and Wu" (arXiv:1805.06432, *Doubly robust inference with non-probability survey samples*). **Owner: please state where "Chen–Kim (2014)" came from.** | ABSTRACT | Resolution by owner |
| Henmi–Eguchi (2004) | abstract read (earlier) | ABSTRACT | — |
| Newey–McFadden (1994) | Wikipedia summary only | SECONDARY | formula not seen |

## Exact AAIW (2020) vs manuscript comparison
| Aspect | AAIW Thm 3 (as extracted) | Manuscript Prop 5 |
|---|---|---|
| Model | linear regression (least squares) | logistic MLE (nonlinear root) |
| Finite-population target | descriptive coefficient (census LS fit) | census MLE β_F |
| Variance | (1−ρ)Γ⁻¹Δ_ehwΓ⁻¹/N, ρ=n/N | A_F⁻¹[(1−n/M)S_u²/n]A_F⁻¹ (first order) |
| Superpopulation target | EHW without ρ | A⁻¹BA⁻¹/n, no FPC (Thm 2) |
| Rigor | asymptotic theorem | first-order + finite-n moment/tail bounds (5(b), 5(c′)) |
| Existence issues | none (OLS) | non-existence probability; truncation |
So Prop 5 is a **nonlinear (logistic) analogue** of AAIW's descriptive-estimand result with explicit existence control; the conceptual content is AAIW's. Novelty of the finite-n logistic statement is **unverified** (Binder 1983, Fuller 2009, Berger 2025 full texts missing).

## JSSAM (provisional target) — scope facts retrieved today (OUP pages)
Both theory and applied papers; theory must be motivated by an important applied problem; sections: Survey Statistics (sampling, imputation, weighting, inference), Survey Methodology, Applications. Research articles ≤6,500 words (excl. figures/tables/references/appendices), research notes ≤3,000; double-blind, fully anonymised; data availability statement required (code encouraged, but no identifying repository links); OUP AI-use disclosure policy applies; open-access charge only if OA licence chosen (amount not retrieved). The present 26-page manuscript is far above 6,500 words; an incomplete-catalogue astronomy setting is outside the survey core, so the framing must be survey-statistical (frame, validation subsample, estimated inclusion probabilities, weighting) — fit is **moderate, not assured**. No promise of acceptance or waiver.

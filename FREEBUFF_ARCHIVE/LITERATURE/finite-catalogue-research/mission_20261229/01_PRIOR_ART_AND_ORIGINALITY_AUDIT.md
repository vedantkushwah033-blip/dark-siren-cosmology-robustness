# 01 — Prior-art and originality audit

Date: 2026-12-29. Companion matrix: `01_LITERATURE_MATRIX.csv`.

## 1. Access limitation (important)

This audit used web searches, publisher/arXiv metadata, abstracts and search excerpts. Full texts of almost all external papers were **not** inspected; paywalled books and several articles were **NOT INSPECTED**. No statement below is a full-text inspection unless explicitly marked. The older dossier's literature review was also read, but it is not a substitute for reading the external full texts. Claims about 2026 papers are based on search/abstract metadata only and may change when full texts are read.

## 2. What the literature establishes

### A. Dark-siren and catalogue-incompleteness literature

- The dark-siren likelihood with marginalisation over potential host galaxies and galaxy-catalogue incompleteness is established (Farr 2019; Farr et al. 2019; Fishbach et al. 2019; Palmese et al. 2020; Gair et al. 2023). The Hitchhiker's Guide (Gair et al. 2023) states that a correctly built likelihood gives unbiased posterior inference and that selection and common systematics need care. Therefore the weighted dark-siren likelihood and inverse-inclusion weighting are **not** new.
- Catalogue incompleteness has already been studied as a systematic for dark-siren H0: pixelated incompleteness (Gray, Messenger & Veitch 2022), mock-data challenges (Gray et al. 2020), likelihood/catalogue uncertainty in hierarchical inference (Essick & Farr 2022; Golomb & Talbot 2023; Essick 2023), and completeness tests on real catalogues (2026 MNRAS stag828).
- Recent 2026 work is directly relevant. "Echoes from the dark" (A&A 2026, CHIMERA) studies galaxy-catalogue incompleteness and reports precision degradation with sigmoid completeness. "How Low Can You Go" (ApJ 2026) studies how catalogue depth interacts with clustering. Barbieri et al. (2026, MNRAS stag2358) propose clustering-based completion of missing galaxies. The 2025 ApJ galaxy-weighting systematics paper and 2025 PRD systematic-bias paper show that weighting and systematics in dark-siren H0 are active, recognised problems.
- **Most direct prior art:** Kalomenopoulos, Barbieri, Khochfar, Gair & McGibbon (2026, MNRAS 552(1), stag1662; arXiv:2511.12334) run a dark-siren H0 simulation study that explicitly includes multiple catalogue realisations, fixed-catalogue versus resampled-catalogue scenarios, and completeness levels of 25% and 50%. This overlaps strongly with the proposed claim that finite-catalogue realisation noise matters and does not average out. Full text was not inspected; the overlap must be checked before any originality claim.

### B. Survey-sampling and statistical methodology

- Horvitz–Thompson estimation (1952), ratio/nonlinear variance linearisation (Isaki & Fuller 1982), linearisation variance for complex surveys (Binder 1983, 1996; Demnati & Rao 2004), replication methods (Rao & Wu 1988; Rao, Wu & Yue 1992; survey-bootstrap review Chauvet 2025) and estimating-equation/M-estimator variance (Hidiroglou, Rao & Yung 2000) are mature, standard theory.
- Two-phase/validation sampling with weighted likelihood (Sitter 1997; Saegusa & Wellner 2013) is established and directly relevant when inclusion probabilities are estimated rather than known. That is close to Paper 2 territory and is not developed here.
- Therefore the delta-method/influence variance formula for a smooth functional of estimated inclusion weights, the variance of a score-root estimator, cluster jackknife, cluster bootstrap and FPC formulas are **applications of established survey-sampling theory**, not new mathematical methods. No claim of a new general variance theory is defensible.

## 3. Direct novelty search against the proposed claims

| Proposed claim / element | Prior-art finding | Novelty implication |
|---|---|---|
| Finite galaxy-catalogue uncertainty in dark-siren H0 | Explicitly modelled and simulated in dark-siren literature; 2026 Kalomenopoulos et al. studies multiple realisations and fixed vs resampled catalogues | Broad claim is not new |
| Random catalogue realisation effects on H0 | Directly studied in the 2026 clustering simulation study (abstract/metadata only) | Broad claim is strongly limited |
| Catalogue-thinning variance and weighting | Inverse-inclusion/HT weighting standard; weighting systematics papers exist | Method is standard |
| Interaction between event count and finite catalogue size | Scaling from variance decomposition is expected from tau_e^2/n_e + V_cat; old dossier measured it; prior art on catalogue realisations exists | New quantitative scaling/crossover for this estimator could be a useful application result, but is incremental |
| Cluster-design-dependent correction for a nonlinear dark-siren likelihood | Cluster variance/jackknife/bootstrap are established survey methods; applying and testing them on this nonlinear likelihood is an application, not new theory | Limited methodological novelty; negative results matter |
| Design-based correction where independent Bernoulli variance fails | Known phenomenon in cluster sampling; old dossier already showed failure; survey theory predicts it | Not a new discovery |

## 4. Assessment of the existing dossier's originality and status

The earlier dossier develops a clear model, proofs of linearised identities and useful counterexamples/failure simulations. It is not a published or externally reviewed manuscript. Its own conclusion was NO-GO for JASA because the central HT/diagonal formula is standard, the clustering failure is expected, a superpopulation FPC proposal was wrong, realistic synthetic coverage was poor, and there was no real data. This mission's audit agrees that the broad conceptual claim is anticipated by the dark-siren simulation literature, especially Kalomenopoulos et al. (2026), and that the mathematical machinery is established survey sampling. A defensible contribution can only be a careful application/negative methodological study with a clear, narrow claim; this must be re-evaluated after Stages III–VI.

## 5. What remains inaccessible / unverified

- Full texts of almost all cited papers, especially the 2026 MNRAS/A&A/ApJ papers and the direct prior art arXiv:2511.12334.
- Survey-sampling textbooks (Kish 1965; Cochran 1977; Särndal, Swensson & Wretman 1992; Fuller 2011): NOT INSPECTED.
- No observational data or published H0 catalogue result was reanalysed here.

## 6. Required follow-up before any journal claim

Read the full text of Kalomenopoulos et al. (2026), Gray et al. (2022), Gair et al. (2023), Essick & Farr (2022), and the 2025/2026 completeness and weighting papers; revise the novelty statement if those papers already state the variance decomposition or fixed-catalogue scaling.

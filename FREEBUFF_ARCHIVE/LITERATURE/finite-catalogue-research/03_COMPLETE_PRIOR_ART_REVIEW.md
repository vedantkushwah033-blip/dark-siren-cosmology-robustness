# 03 — Complete Prior-Art Review

**Date:** 2026-12-26.  
**Purpose:** Decide whether the mission's mechanism, theorems, variance correction and inference recommendations are original.  
**Scope:** Published statistical and gravitational-wave literature. Bibliographic details of the key references were checked by web search during this programme. Where a title could not be confirmed with confidence, the reference is given by author, year, journal and topic only; no title or result has been invented. This is a targeted review, not an exhaustive systematic review, and no numerical coverage claim is made.

---

## 1. The claims under review

The mission's working manuscript makes five claims (see `01_CLAIM_EVIDENCE_LEDGER.csv`):

- **C1 (Persistence).** With a fixed finite catalogue and \(n_e\to\infty\), \(\hat H\) converges to a catalogue-dependent random limit \(H^*(\hat P)\) and its variance stays positive.
- **C2 (Decomposition).** The variance splits into a catalogue part and an event part, with relative scaling set by the growth rates of \(N\) and \(n_e\).
- **C3 (Correction).** The diagonal estimator
  \[
  \widehat V_{\rm cat}=\hat I^{-2}\sum_{i:R_i=1}(1-\pi_i)\frac{b_i^2}{\pi_i^2}\left(\frac{\partial S}{\partial W_i}\right)^2
  \]
  estimates the catalogue variance.
- **C4 (Design dependence).** The correction needs design-specific handling (selection probabilities, dependence, validation samples).
- **C5 (Astronomical relevance).** The phenomenon matters for realistic dark-siren \(H_0\) inference.

---

## 2. Strand A — Survey sampling variance and Taylor linearization

### 2.1 Horvitz–Thompson estimation

Horvitz and Thompson (1952, *J. Amer. Statist. Assoc.* 47, 663–685) introduced the inverse-probability estimator of a finite-population total and its variance. For fixed inclusion probabilities \(\pi_i\), the unbiased variance estimator for the total \(\hat T=\sum_{i\in s}y_i/\pi_i\) under Bernoulli sampling is
\[
\widehat V(\hat T)=\sum_{i\in s}(1-\pi_i)\frac{y_i^2}{\pi_i^2}.
\]
This is exactly the diagonal structure of the mission's correction, with \(y_i\) replaced by the influence, \(\hat I^{-2}\) replaced by the linearization constant, and a factor \(1/\hat N^2\) added by the ratio normalisation. The factor \((1-\pi_i)\) is the known finite-population correction for independent Bernoulli sampling. Hájek (1971) and Cochran (1977) give the same formula and the ratio (Hájek) normalisation.

### 2.2 Linearization of smooth statistics (Binder 1983; Särndal et al. 1992)

Binder (1983, *Int. Statist. Rev.* 51, 279–292) gave the general theorem that a smooth functional of estimated finite-population totals is asymptotically normal with variance obtained by linearizing the functional in the unit influence values; the variance estimator is the HT variance of the linearized variable. Särndal, Swensson and Wretman (1992, *Model Assisted Survey Sampling*) give the same theory for general sampling designs, including the \(\pi_{ij}\) (Sen–Yates–Grundy) form
\[
\widehat V(\hat T)=\sum_{i,j\in s}\frac{\pi_{ij}-\pi_i\pi_j}{\pi_{ij}}\frac{y_i}{\pi_i}\frac{y_j}{\pi_j},
\]
and its diagonal special case. Deville and Särndal (1992) and Rao and Wu (1988) cover calibration and resampling. Demnati and Rao (2004, *Survey Methodology* 30, 17–26) give linearized variance estimators for calibration estimators and prove their design consistency.

**Overlap with C3.** The mission's formula is the diagonal HT variance estimator of the linearized estimator. This is a direct textbook special case. **Residual difference:** the mission applies it to a Z-estimator whose "data" is an estimated measure (the catalogue) and whose "parameter" is defined by an event score. That application is an instance of the general theory, not a new variance identity.

### 2.3 Designs with dependence

For fixed-size sampling, stratified sampling and cluster sampling, the diagonal formula is not generally unbiased; the off-diagonal \(\Delta_{ij}=\pi_{ij}-\pi_i\pi_j\) terms are nonzero. Standard results are in Cochran (1977), Kish (1965), Särndal et al. (1992, ch. 4), and Fuller (2011, *Sampling Statistics*):

- Stratified fixed-size, independent strata: the unbiased variance estimator is stratum-specific, with \(\sum_h N_h^2(1-f_h)s_h^2/n_h\).
- One-stage cluster sampling of \(m\) clusters from \(M\): the unbiased estimator uses cluster totals and the between-cluster variance, with factor \((1-m/M)\).
- General designs with correlated inclusion: joint \(\pi_{ij}\) estimators, or resampling (bootstrap, jackknife) for complex surveys (Rao and Wu 1988; Sitter 1997, *J. Amer. Statist. Assoc.*; Rao, Wu and Yue 1992).

**Overlap with C4.** The statements "the diagonal formula fails under clustering or fixed-size sampling" and "use design-specific or resampling variance" are standard facts. The mission's contribution here, if any, is to demonstrate them in the dark-siren setting, not to prove new survey-sampling results.

### 2.4 Variance estimation for non-smooth or two-phase functionals

Isaki and Fuller (1982, *J. Amer. Statist. Assoc.* 77, 89–96) proved asymptotic normality of a class of statistics defined by estimating equations under complex surveys, using a linearization that allows the defining function to depend on estimated parameters. Breidt and Opsomer (2017) review nonparametric and model-assisted survey estimation. These results already cover estimating equations of the form \(\sum_e \psi(D_e;H,\hat P)=0\) with plugged-in survey estimates, provided the relevant design CLT holds.

---

## 3. Strand B — Two-phase sampling, estimated weights and weighted likelihood

### 3.1 Two-phase and validation-sample estimation

Two-phase sampling uses a large first-phase sample and a smaller second-phase validation sample to estimate nuisance quantities (include probabilities, response propensities, weights). Classical theory: Neyman (1938), Cochran (1977), and modern semiparametric treatments by Breslow and Cain (1988), Robins, Rotnitzky and Zhao (1994) and Kim and Yu (2011). The standard result is that estimating \(\pi_i\) with an error of order \(O_p(n_v^{-1/2})\) adds a term to the variance that is omitted if \(\hat\pi_i\) is treated as known; naïve plug-in variance estimators can undercover.

**Overlap with C4/C5.** The validation-sample component is exactly the known "estimated weights add variance" phenomenon. The mission's recommendation to include this term matches the standard theory.

### 3.2 Weighted likelihood and two-phase M-estimation (Saegusa–Wellner 2013)

Saegusa and Wellner (2013, *Ann. Statist.* 41(1), 269–295) study weighted likelihood estimators in the two-phase case. They give asymptotic linearity, distinguish the "plug-in" variance from the full variance that includes estimation of the sampling probabilities, and show when the naive weighted likelihood variance undercovers. Saegusa (2015, *Statistica Sinica*) extends the framework. Chauvet (2020, *J. R. Stat. Soc. B*) gives asymptotic theory for weighted likelihood-type estimators in the related sampling setting.

**Overlap with C1–C3.** The closest formal prior art is this body of work: an estimator that depends on an empirically estimated nuisance distribution (the phase-one/catalogue distribution), with a limiting pseudo-true value conditional on that estimate, and a variance decomposition that separates nuisance-law variation from response/event variation. The mission's Theorems 1–3 are the same structure with a new application name.

---

## 4. Strand C — Finite-population versus superpopulation (the FPC)

- **Fixed finite population (design-based):** randomness comes from the selection \(R\) and events. Variance carries the FPC \((1-\pi)\).
- **Superpopulation (i.i.d. units from \(P_0\)):** the population itself varies. For constant Bernoulli \(\pi\), the variance of the HT mean is \((1/(\pi N))\operatorname{Var}_{P_0}(\phi)\), i.e. the FPC cancels. Using the design-based FPC in a superpopulation target underestimates the variance and overstates coverage.

This distinction is textbook (Cochran 1977; Särndal et al. 1992; Gelman and Carlin? no—only standard texts are cited) and is already noted for two-sample and empirical-measure problems. A recent explicit reminder for empirical-measure plug-in is the general survey-sampling literature; no new mathematics is involved.

**Overlap with C2.** The "catalogue vs event scaling" and the role of the FPC follow immediately from the law of total variance and standard two-sample asymptotics. The mission's Theorem 2 is the standard triangular-array combination of a design CLT and a conditional \(M\)-estimation CLT.

---

## 5. Strand D — Dark-siren \(H_0\) inference and catalogue incompleteness

### 5.1 Dark-siren method

Schutz (1986) proposed statistical standard sirens; Holz and Hughes (2005) used galaxy catalogues; Dalal et al. (2006) and Nissanke et al. (2010) developed the population and localization formalism. Messenger and Read (2012) and Chen and Holz (2018) discuss systematic errors from source assumptions and catalogue incompleteness. Fishbach et al. (2019, *ApJL*) analyse selection effects and host-galaxy weighting for statistical dark sirens. Gray et al. (2020, *Phys. Rev. D* 101, 122001) present hierarchical dark-siren inference; Palmese et al. (2020, *ApJL* 900, L33) report a dark-siren Hubble constant using DES/Pantheon. Abbott et al. (2021, *ApJ* 919, 92 and 2023, *ApJ* 949, 76) report the LIGO–Virgo–KAGRA dark-siren \(H_0\) constraints and their systematics.

None of these papers isolates the specific finite-catalogue variance decomposition of the mission into "thinning noise" with an explicit formula for the catalogue-induced variance and a design-based correction. However, they all treat catalogue incompleteness as a leading systematic; hierarchical and Monte Carlo treatments of galaxy-catalogue uncertainty already exist in the field (e.g. mock-catalogue and predation-distance uncertainty analyses in the references above). The mission's contribution is therefore an explicit analytic variance correction in a setting where the field has largely used simulation-based propagation.

### 5.2 Recent catalogue-incompleteness work (2025–2026)

Web searches identified recent papers on catalogue incompleteness and \(H_0\) inference (ApJ, DOI 10.3847/1538-4357/ae8c3d; A&A, DOI aa57354-25; MNRAS, DOI stag828; MNRAS 512, 1127) that discuss selection-function and incompleteness effects on dark-siren constraints. Their exact content was not audited in full here; they are recorded as context, not as precedence for the specific theorem. None of the reviewed abstracts claimed a design-based finite-population variance identity.

### 5.3 Room for a contribution

Two possible contributions remain open to an astronomy-based paper:

1. An explicit, assumption-transparent statement of the two-level variance decomposition for a dark-siren estimator with a catalogs plug-in, including the FPC distinction.
2. A quantitative demonstration (with realistic mock catalogues) that the diagonal correction behaves as predicted and fails under clustered or magnitude-threshold selection.

Both are applications/illustrations of known statistics. For a general statistics journal they are not new methods; for an astronomy methods journal they could be a useful applied note if the literature still lacks the explicit formula.

---

## 6. Closest prior art, ranked

| Rank | Prior art | What it already contains | What the mission adds |
|---|---|---|---|
| 1 | Binder (1983); Särndal et al. (1992), ch. 5; Demnati–Rao (2004) | Taylor linearization of smooth survey estimators; diagonal HT variance; design-consistent variance estimation under complex designs | Application of the formula to an event-score Z-estimator whose input is a catalogue measure |
| 2 | Saegusa–Wellner (2013); Saegusa (2015); Chauvet (2020) | Two-phase M-estimation with estimated nuisance law; variance decomposition into nuisance-law and response terms; failure of naive variance | Renaming of nuisance law as "finite catalogue"; dark-siren instantiation; explicit FPC discussion |
| 3 | Isaki–Fuller (1982); Breidt–Opsomer (2017) | Asymptotic theory for estimating equations under complex surveys | Special case with an event score |
| 4 | Cochran (1977); Kish (1965); Fuller (2011) | Unbiased variance under stratification, clustering, fixed-size designs; necessity of joint \(\pi_{ij}\) or resampling | Counterexample application in dark-siren context |
| 5 | Gray et al. (2020); Palmese et al. (2020); Fishbach et al. (2019); Abbott et al. (2023) | Dark-siren methodology and systematics; catalogue selection acknowledged; simulation propagation | Explicit analytic catalogue-variance term and design-based estimator |

---

## 7. Verdict on prior art

1. **No new probabilistic mechanism.** "Thinning noise does not average out" is the statement that a plug-in estimator converges to a random functional of the estimated measure. This is the standard two-sample / empirical-measure phenomenon; it follows from the law of total variance and the delta method, both classical.
2. **The correction formula is standard.** It is the diagonal HT estimator of the linearized design variance under independent Bernoulli sampling with known inclusion probabilities. Its exact unbiasedness condition and its failure under dependent designs are textbook results.
3. **The variance-decomposition theorem is standard.** The combination of an event-level M-estimator CLT with a survey-design CLT is a direct product of two known results. The FPC distinction is textbook.
4. **What is arguably new is the packaging and the application**: a single framework that names "finite-catalogue uncertainty" in dark-siren \(H_0\) inference, states the two-level decomposition, gives the design-based estimator, and illustrates failure under realistic clustering. This is an application/translation contribution, not a new theorem.
5. **Novelty level:** **low** for a general statistics journal (JASA/AoS/Biometrika). The claim "the stated correction is novel" is **not supported**. The honest novelty claim for a specialised venue would be "explicit finite-population variance analysis and design-based correction for catalogue-plug-in dark-siren estimators."

**Limits of this review.** No exhaustive citation database crawl was performed. Some 2026 papers are cited only by DOI and were not read in full. A reviewer of a submitted paper could find additional closely related work (for example in the survey-sampling two-phase literature or in recent dark-siren systematics papers). The verdict is based on the well-established core strands, which are sufficient to establish low theoretical novelty regardless of additional papers.

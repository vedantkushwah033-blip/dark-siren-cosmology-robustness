# Team C (Biometrika) report: novelty and paper-access audit

Method note: WebFetch returns model-written extractions of each page, not raw text. "Full text" below means the extraction said it covered the whole body. Any truncation is stated with a character range. Paper-level claims are as reported by that extraction. I did not verify them against raw text. A run cut off by a rate limit was resumed, not restarted; earlier reads were reused.

## 1. Predecessors vs. components (a)-(f)

(a) admissible dependence classes from data/science; (b) propagating estimation uncertainty of restrictions into posterior-sensitivity statements; (c) calibration theorem; (d) certified-error computation; (e) robust-vs-sensitive diagnostics; (f) advantage over existing methods plus real data.

| Predecessor | (a) | (b) | (c) | (d) | (e) | (f) |
|---|---|---|---|---|---|---|
| Lavine–Wasserman–Wolpert 1991 (marginals specified) | Class = all joints with given marginals; no estimation | No | No frequentist calibration (abstract-only access) | LP/linearization (per abstract of the 1993 companion paper) | Informal: shows ECMO conclusion holds under independence-ish priors | ECMO, product-of-means examples |
| Berger 1994 overview | Many classes (not seen; abstract only) | Not seen | Not seen | Not seen | "Diagnostics and sensitivity" listed as a topic | Not seen |
| priorsense / power-scaling (Kallioinen et al.) | No (power-scaling of prior/likelihood only) | No | None: states no formal calibration or coverage guarantee | PSIS/IWMM self-diagnostics, not certified bounds | Yes, a heuristic (D_CJS ≥ 0.05 threshold; Table 2 patterns) | Case studies; local perturbation only |
| Frazier–Nott (cutting feedback) | No dependence class; coupling enters through cross-Hessian | No | BvM-type Gaussian approximations (Thm 1, Cors 1–2); learning-rate calibration is a heuristic | None (empirical Wasserstein check only) | Conditional-kernel and variance-decomposition plots for η given φ | HPV real data |
| Giacomini–Kitagawa 2021 (robust Bayes, set-identified) | Class of priors on the unrevisable conditional | Not for estimated restrictions; the reduced-form posterior is the only random input | Yes: robust credible region has asymptotic frequentist coverage for the identified set when it is convex | Not seen (truncated before the end of the appendix) | No | SVAR monetary policy application |
| Imbens–Manski 2004 | Interval of the form [θL, θU] | Yes: estimated bounds feed an interval | Yes: uniform coverage under Assumption 1 | No | No | Missing-data mean |
| Stoye 2009 | – | Estimated bounds | Uniformity result (extraction failed; see section 3) | – | – | – |
| Chernozhukov–Hong–Tamer 2007 | Criterion-based sets | Estimated criterion | Yes: coverage of the set or of points | Subsampling/simulation; no numerical certificates | No | Not seen |
| Andrews–Soares 2010 (GMS) | Moment inequalities | Moment estimation; first-stage τ̃ in Sec 10.2 with high-level conditions | Yes: uniform asymptotic size | No | No | Simulations only (missing data, interval outcome) |
| Fan–Park 2009 (Fréchet/Makarov bounds on treatment-effect CDF) | Marginal bounds; Kendall's τ treated as known | Estimated marginals (empirical CDFs) plug in | Yes: Thm 3 gives asymptotic coverage ≥ 1−α | Closed-form order-statistic formulas, no LP/OT | No | Simulations (the extraction did not mention real data) |
| Tankov 2011 | Copula values known on a set, or a functional known | Marginals not estimated | – | Closed-form bounds | – | Option pricing |
| Mainik 2015 (empirical margins) | – | Empirical margins, rate results only | Consistency and O_P(n^-1/2) rate; no CIs in the visible text | Monte Carlo | – | – |
| Blanchet–Kang–Murthy (RWPI) | – | Yes: radius from the profile-function limit | Yes: δ = n^-ρ/2 · quantile gives asymptotic confidence region | – | – | Square-root LASSO, logistic regression, SVM |
| Mohajerin Esfahani–Kuhn | – | – | Finite-sample guarantee from a concentration radius; the paper itself calls it over-conservative and recommends bootstrap/CV | Finite convex program or LP | – | Portfolio example |
| Dellaporta–O'Hara–Damoulas 2505.03585 (MMD balls, not the 2409.03492 KL paper) | No dependence | Partly: radius bound with probability 1−δ (Thm 3.6) | Closest: tolerance-level guarantee; no data-driven radius | None (semi-infinite program discretised at 200 points) | No | Simulated only |
| Hagar–Stevens 2312.06437 (prior dependence/copula) | No | No | Not new (cites Gustafson) | None | Chronic-rejection check via Kendall's τ and Fisher information | Simulated only |
| Garbuno-Iñigo et al. 2303.01512 | – | No | Lipschitz bounds in IPMs; no estimated radius | None | – | Synthetic only |
| Peyré–Cuturi | – | – | – | Sinkhorn/OT computation (abstract page only; duality-gap certificates not verified here) | – | – |

Summary of coverage:
- (a) is partly covered by Lavine–Wasserman–Wolpert and Giacomini–Kitagawa (priors with fixed marginals or a fixed reduced-form posterior). I found nothing that builds the class from data.
- (b) and (c) are covered separately: partial-identification inference for estimated bounds, and robust Bayes with frequentist coverage for set-identified models.
- (d) is covered in generic form (LP/OT/Sinkhorn) but not with end-to-end error certificates for likelihood spans of 1e30. I saw nothing that addresses that.
- (e) exists only as heuristics (priorsense, Frazier–Nott).
- (f) real-data illustrations exist for components, not for the combination.

## 2. Access audit

| # | Exact title / authors / year / venue / DOI | Link | ACCESS | Unseen | Why it matters | Priority |
|---|---|---|---|---|---|---|
| 1 | Bayesian inference with specified prior marginals. M. Lavine, L. Wasserman, R. L. Wolpert. 1991. JASA 86(416):964–971. DOI 10.1080/01621459.1991.10475139 (seen on the Duke record) | https://scholars.duke.edu/publication/1113186 | Abstract only (paraphrase on a library record) | All theorems, LP formulation, examples | Closest predecessor. The ECMO and product-of-means examples are reported only in the abstract. | HIGH |
| 2 | Linearization of Bayesian robustness problems. Wasserman, Lavine, Wolpert. 1993 (not 1991). J. Stat. Plan. Inference 37(3):307–316. DOI 10.1016/0378-3758(93)90109-J (seen on the record) | https://scholars.duke.edu/publication/654187 | Abstract only | Algorithm, approximation guarantees | Linearization is the likely basis for the computation. | HIGH |
| 3 | An Overview of Robust Bayesian Analysis. J. O. Berger. Venue/year not on the page; Springer link TEST 3(1):5–124 appeared in the search listings (not verified from the page) | https://www2.stat.duke.edu/~berger/papers/overview.html | Abstract only (the page links a PostScript file I did not fetch) | All of the content | Canonical survey of classes of priors and computation. | HIGH |
| 4 | Cutting feedback and modularized analyses in generalized Bayesian inference. D. T. Frazier, D. J. Nott. arXiv:2202.09968 (2022, v4 Aug 2023); the search listing also shows a JRSS-B 87(4) URL I did not open. DOI not verified | https://www.arxiv.org/pdf/2202.09968 | Partial: characters 0–100,000 of 107,036 | After the middle of Appendix B, plus Appendix C | Gives the module-coupling diagnostics and asymptotics. | HIGH |
| 5 | Detecting and diagnosing prior and likelihood sensitivity with power-scaling. Kallioinen, Paananen, Bürkner, Vehtari. arXiv:2107.14054; Springer link s11222-023-10366-5 in the search listing. DOI not verified | https://arxiv.org/pdf/2107.14054v2 | Full text (v2) | The published version; v2 only was read | Baseline diagnostic to beat or complement. | MED |
| 6 | priorsense (R package manual). CRAN | https://ftp.fau.de/cran/web/packages/priorsense/refman/priorsense.html | Full manual | – | Defines the software baseline. Bundled examples are eight_schools and univariate_normal. | LOW |
| 7 | Confidence intervals for partially identified parameters. Imbens, Manski. 2004. Econometrica 72(6):1845–1857. DOI not verified | https://scholar.harvard.edu/sites/scholar.harvard.edu/files/imbens/files/confidence_intervals_for_partially_identified_parameters.pdf | Full text | – | Template for CIs from estimated bounds. | HIGH |
| 8 | More on confidence intervals for partially identified parameters. Stoye. 2009. Econometrica 77(4):1299–1315. DOI not verified | https://courses.cit.cornell.edu/3200/docs/stoye-ecma2009-pre.pdf | Inaccessible: the fetch redirected, and the redirect target was refused by the allowlist | Everything | Uniform inference for estimated bounds. | MED |
| 9 | Estimation and confidence regions for parameter sets in econometric models. Chernozhukov, Hong, Tamer. Econometrica 75(5):1243–1284 (2007). I read the MIT working paper 06-18B, which may differ from the published version | https://dspace.mit.edu/server/api/core/bitstreams/1f69a4a0-7c71-4f38-89a7-bf3b0afdaefd/content | Partial: 0–100,000 of 120,345 | End of the references | Set confidence regions. | MED |
| 10 | Inference for parameters defined by moment inequalities using generalized moment selection. Andrews, Soares. Econometrica 78(1):119–157 (2010). I read Cowles DP 1631 (2007) | https://cowles.yale.edu/sites/default/files/2022-08/d1631.pdf | Partial: 0–100,000 of 133,179 (working paper) | Appendix B, bibliography | Uniform size. | MED |
| 11 | Partial identification of the distribution of treatment effects and its confidence sets. Y. Fan, S. S. Park. Advances in Econometrics 25 (2009), pp. 3–70 (MPRA 37148). DOI not verified | https://mpra.ub.uni-muenchen.de/37148/1/MPRA_paper_37148.pdf | Partial: about 0–100,000 of 122,781; main text read, proofs not seen | Appendix A (proofs), Appendix B | Closest frequentist analogue to "Fréchet bounds with estimated marginals plus coverage". | HIGH |
| 12 | Fan–Guerre (the search found only the Econometrics listing, v197(1):42–59, 2017) | https://econpapers.repec.org/RePEc:eee:econom:v:197:y:2017:i:1:p:42-59 | Inaccessible: I saw only a search listing. The arXiv 1411.2056 hit is a different paper (J. H. Kim, triangular systems) | Everything | Do not cite 1411.2056 as Fan–Guerre. | MED |
| 13 | Improved Fréchet bounds and model-free pricing of multi-asset options. P. Tankov. J. Appl. Probab. (Cambridge link in the listing); read arXiv:1004.4153v2 (2011) | https://www.arxiv.org/pdf/1004.4153 | Full text | – | Dependence bounds from partial information. | LOW |
| 14 | Risk aggregation with empirical margins. G. Mainik. arXiv:1508.02749 (2015) | https://ar5iv.labs.arxiv.org/html/1508.02749 | Partial: 0–100,000 of 769,703 | Sections 3–6 | Empirical-margin convergence. | LOW |
| 15 | Ansari et al. / Rüschendorf dependence-uncertainty papers | Only search listings seen (e.g. https://ar5iv.labs.arxiv.org/html/1610.09734) | Inaccessible: titles, years and authors not verified | Everything | Unread. | MED |
| 16 | Robust Wasserstein profile inference and applications to machine learning. Blanchet, Kang, Murthy. arXiv:1610.05627; J. Appl. Probab. per the search listing. DOI not verified | https://arxiv.org/pdf/1610.05627 | Partial: 0–100,000 of 162,420 | Rest of the appendices | Calibration of the radius by the profile-function limit. | HIGH |
| 17 | Data-driven distributionally robust optimization using the Wasserstein metric. Mohajerin Esfahani, Kuhn. arXiv:1505.05116 (2015, v2 2016) | https://arxiv.org/pdf/1505.05116 | Partial: 0–100,000 of 133,671 | Rest of Section 7.2, conclusion, references | Source of the concentration radius and LP reformulation. | MED |
| 18 | Computational Optimal Transport. Peyré, Cuturi. arXiv:1803.00567 (v4, 2020) | https://arxiv.org/abs/1803.00567v4 | Abstract only | All of the content | Sinkhorn and duality-gap certificates are unverified here. | HIGH |
| 19 | Robust Bayesian inference for set-identified models. Giacomini, Kitagawa. Econometrica 89(4):1519–1556 (2021). DOI not verified | https://discovery-pp.ucl.ac.uk/10110203/1/Giacomini_ECTA16773.pdf | Partial: 0–100,000 of 131,553 | Remaining appendix proofs | Closest "Bayesian robustness with frequentist calibration". | HIGH |
| 20 | Decision making under model misspecification: DRO with robust Bayesian ambiguity sets. Dellaporta, O'Hara, Damoulas. arXiv:2505.03585 (year not on the page) | https://arxiv.org/pdf/2505.03585 | Full | – | A separate paper from the one you already know (2409.03492, not re-read). | MED |
| 21 | Posterior ramifications of prior dependence structures. Hagar, Stevens. arXiv:2312.06437 (venue not seen) | https://arxiv.org/pdf/2312.06437 | Partial: 0–100,000 of 111,676 | End of the appendix | The only paper I found that studies prior dependence and the posterior directly. | HIGH |
| 22 | Bayesian posterior perturbation analysis with integral probability metrics. Garbuno-Iñigo, Helin, Hoffmann, Hosseini. arXiv:2303.01512 | https://arxiv.org/pdf/2303.01512 | Full | – | Perturbation bounds in IPMs. | MED |
| 23 | Local sensitivity of posterior expectations (Gustafson–Wasserman, Ann. Statist. 24(1)) | Fetch returned a bot-challenge page | Inaccessible | Everything | Local sensitivity baseline. | MED |
| 24 | Gustafson, Bayesian Inference for Partially Identified Models (book) | Search listings only | Inaccessible | Everything | Treats partial identification from a Bayesian standpoint. | MED |

## 3. What was NOT established

- Stoye 2009: the extraction failed, so I state nothing about its results.
- The Lavine–Wasserman–Wolpert theorems are known only from abstracts. The 1991 abstract says nothing about numerical stability, error certificates or estimated constraints, but absence from an abstract does not prove absence from the paper.
- I did not read Esfahani–Kuhn Section 7.2's end or Peyré–Cuturi beyond the abstract. "Certified numerical error for OT" as a published tool is therefore unverified.
- I did not find, in my searches, a paper that combines estimated dependence restrictions with Bayesian posterior bounds. That is search-limited evidence, not proof of absence. The search engine is US-only, and I did not search for 2026 literature exhaustively.

## 4. Candidate datasets (existence judged from sources; nothing downloaded)

- ECMO neonatal trial (Bartlett 1985, Pediatrics; Ware 1989 reanalysis in Statistical Science). The listings show these papers exist and the Lavine–Wasserman–Wolpert abstract says it re-examines the trial. Open availability of the counts was not verified. Tiny data.
- HPV prevalence across 13 countries (Maucort-Boulch et al. 2008), used in Frazier–Nott Sec 4.1. A public data link was not verified.
- Case studies in the power-scaling paper (body fat, banknotes, bacteria, motorcycle crash). The extraction names them. I did not verify where each is hosted.
- priorsense ships eight_schools and univariate_normal examples (manual, verified).
- Giacomini–Kitagawa's SVAR/monetary-policy macro data: the paper uses it, but I did not identify the source series.

## 5. Verdict (adversarial)

- Each ingredient is established separately:
  - partial-identification inference with estimated bounds (Imbens–Manski, Chernozhukov–Hong–Tamer, Andrews–Soares, Fan–Park);
  - robust Bayes with frequentist coverage (Giacomini–Kitagawa);
  - Wasserstein-radius calibration (Blanchet et al.);
  - the LP for prior marginals (Lavine–Wasserman–Wolpert).
- A proposal that only strings these together would be a repackaging.
- The narrow gap I could not close with the sources: a posterior-sensitivity bound over a copula/dependence class where the class's restrictions are themselves estimated from data, with a validity result for the induced bounds. Fan–Park is the nearest, but it treats the marginals as estimated and Kendall's τ as known. Giacomini–Kitagawa treat only one random reduced-form input.
- A calibration theorem there would probably be a delta-method/uniformity argument on a linear-fractional value function over a data-dependent constraint set. Whether it is a real contribution depends on three things:
  - **Directional differentiability.** If the optimal value is directionally differentiable in the constraint estimates, the known tools (Imbens–Manski, Fan–Park, Andrews–Soares) apply; the result would be a corollary.
  - **Posterior ratio.** The posterior is a ratio over a prior class, so the value is a ratio of LP values. Differentiability of that ratio, uniformity over degenerate constraints, and the effect of extreme likelihood ranges are the real mathematical content. I have not seen any source that handles them.
  - **Numerical error.** The 1e30 range needs an error certificate that does not break the asymptotics. This is an engineering contribution and would not by itself justify a calibration claim.
- Net: not a manufactured gap, but narrow. The defensible novelty is the specific combination (b)+(c)+(d) for linear-fractional posterior bounds. Components (a), (e) and (f) as stated look incremental or already available in heuristic form.
- Before committing, someone must read items 1, 2, 3, 18 and 8 in full.

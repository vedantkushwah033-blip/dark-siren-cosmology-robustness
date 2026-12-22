# Team A (JASA) — Prior-art and paper-access audit: adaptive modular Bayes with risk + calibration guarantees

Method caveat: WebFetch returns model-written extractions, not verbatim text. Every theorem statement below is second-hand through that extraction. "Full text" means the extraction covered the whole document, not that I checked proofs line by line. Theorem numbers are given only where an extraction showed them. The first run was cut off by a rate limit and this is the restarted run. The tandfonline (JASA) page and the Project Euclid page both failed to load.

## 1. Bottom line
- Risk dominance of a shrinkage "semi-modular" estimator over the cut posterior is already proved. See Frazier–Nott 2301.10911, Thm 1 and 2. It holds under local misspecification, for every finite η, and for d>2. It is the Stein/James–Stein phenomenon, and Hansen (2014, Thm 3) proved the same kind of result for model averaging.
- The coverage side is already stated, though not as a joint theorem. Frazier–Nott Lemma 2(iv) and Remark 6 say only the cut credible sets are calibrated when η≠0. S-SMP sets are not calibrated whenever ω̂₊>0. The authors treat P-risk and credible-set calibration as separate criteria.
- Not seen anywhere in what I read:
  - (iii) an oracle inequality against cut/joint/SMI;
  - (iv) a formal impossibility theorem pairing risk and calibration;
  - a data-driven η selected with a proven guarantee.
  Absence from the papers I read is not proof of absence in the literature (see §5).
- Frazier–Nott Remark 5 explicitly leaves minimaxity of the S-SMP open. Kock et al. say theory for uncertainty quantification and for the optimal γ is future work.
- Adversarial verdict: (i) is mostly done, (ii) is done for the cut-versus-shrinkage contrast, and (iii)/(iv) are open in the modular-Bayes literature I accessed. Much of (iii)/(iv) in the Gaussian limit experiment is likely a corollary of classical results (Stein, Hjort–Claeskens, Leeb–Pötscher). I did not verify that. See §4.

## 2. What each predecessor establishes
Legend: ✔ = seen established. ◐ = partial or informal. ✘ = not seen. ? = could not check.

| Predecessor | (i) risk/regret | (ii) coverage under defined partial misspec. | (iii) oracle ineq. | (iv) risk–calibration impossibility | Notes |
|---|---|---|---|---|---|
| Frazier–Nott 2301.10911 | ✔ local-asymptotic P-risk dominance of S-SMP over cut (Thm 1 and 2, with Thm C.5/Cor C.3 in the appendix). Thm 1(ii) beats full only on a set E of η. Not minimax (Remark 5). | ◐ Lemma 2(iv) and Remark 6: only cut sets are valid; S-SMP sets are not. | ✘ | ✘ (informal remark only) | Gross-misspecification Cor 1: S-SMP converges to cut. Remark 7: the condition is sufficient only. Assumption 3 excludes quantile losses. ω̂ depends on a user γₙ. |
| Frazier–Nott 2202.09968 | ✘ (Cor 2 says cut is asymptotically inefficient under correct specification) | ✘ (Algorithm 1 is a diagnostic for η|w,φ) | ✘ | ✘ | γ chosen by predictive (Carmona–Nicholls) or conflict-check approaches. No fixed rule. |
| Kock–Frazier–Smith–Nott 2603.11457 | ✘ | ✘ | ✘ | ✘ | Only Thm 1 (γ-dependent concentration) and Lemma 1. γ chosen by Bayesian optimisation of an external utility, with no theory. The paper says uncertainty-quantification and optimal-γ theory is left for future work. |
| Tan–Nott–Frazier 2509.18708 (optimisation-centric cut posterior, Rényi) | ✘ | ✘ (coverage empirical only) | ✘ | ✘ | Lemmas 2–3: PAC-Bayes-style expected-loss bounds. Corollaries 1–2: concentration. Learning rates are not selected with guarantees. |
| Liu–Goudie 2211.03274 | ✘ | ✘ | ✘ | ✘ | Thm 2: cut child-module posterior minimises KL under the cut constraint. A variational characterisation, not a risk result. |
| Carmona–Nicholls 2020; Nicholls et al. 2022 | Per your brief: elpd choice of η, no optimality theory. I did not re-read them. | ? | ? | ? | Only search listings seen this run. |
| Grünwald–van Ommen (SafeBayes) 1412.3730 | ◐ Sec 4.3 summarises an earlier result (Grünwald 2012): under bounded density ratios, the Cesàro-averaged posterior at the learned η concentrates on the KL-optimal distribution. Thm 1 is about a mixability gap under bounded density ratios. | ✘ | ✘ | ✘ | Learning-rate selection by cumulative posterior-expected log loss. Not a modular setting. Mainly empirical for regression. |
| Syring–Martin 1509.00922 | ✘ | ◐ Asymptotic arguments only. No numbered theorems. | ✘ | ✘ | Calibrates the learning rate by bootstrap so that HPD coverage ≈ 1−α. They note calibration may cost rates. |
| Wu–Martin 2012.11349 | ✘ | ✘ | ✘ | ✘ | Empirical comparison of GPC, SafeBayes, Holmes–Walker and Lyddon et al. Says GPC has no formal calibration proof. |
| Bhattacharya–Pati–Yang 1611.01125 (fractional posteriors) | ✔ in a non-modular setting: Thm 3.2 (contraction), Cor 3.8 (Bayes risk bound) | ✘ | ✔ sharp oracle inequalities for the fractional posterior, including Thm 4.2 (convex regression) | ✘ | Misspecification is handled through the KL-minimiser θ*. No cut or modular structure. α is fixed rather than adaptive. |
| Hansen 2014, Quantitative Economics 5:495–530 | ✔ Thm 3: the averaging (James–Stein-type) estimator has asymptotic risk below least squares for all local parameter values | ✘ ("unexplored", Sec 13) | ✘ | ✘ | Local n^{-1/2} framework with random weights. Frequentist, not Bayesian. |
| Charkhi–Claeskens–Hansen (KU Leuven report) | ◐ MSE-optimal averaging | ✘ (inference "beyond scope") | ✘ | ✘ (non-uniqueness of weights only) | Thm 1: weights are random, so the limit is non-Gaussian. This shows why coverage for adaptive weights is hard. |
| Others | not accessed beyond the search listings in §3 | | | | |

## 3. Access audit
Priority: C = critical, H = high, M = medium.

| Paper | Authors, year | Venue / DOI | Open link | ACCESS STATUS | Unseen | Why it matters | Pri |
|---|---|---|---|---|---|---|---|
| Posterior risk of modular and semi-modular Bayesian inference | Frazier & Nott, arXiv 2023 (v3 Nov 2024) | arXiv page lists no journal ref. A search-result listing shows "J. Amer. Statist. Assoc. Vol 121, No 554" at tandfonline URL .../doi/abs/10.1080/01621459.2025.2580690. DOI taken from that URL only; the page itself failed to load, so venue and DOI are listing-based, not verified. | arxiv.org/abs/2301.10911 | Extraction of the whole arXiv PDF (chars 0–100,000 and 100,000–184,702). Extraction only, not verbatim. | Verbatim proofs. The extraction of the main text did not list Lemma 2's full statement. Appendix D details. The JASA published version, which may differ from v3. | Closest prior art for (i) and (ii). | C |
| Cutting feedback and modularized analyses in generalized Bayesian inference | Frazier & Nott, arXiv 2022 (v4) | Venue not verified; DOI not verified | arxiv.org/abs/2202.09968 | Full text via extraction (0–100,000 and 100,000–107,036) | Supplement | Confirms the semi-modular γ has no selection rule and no risk or coverage theorems. | H |
| Bayesian Modular Inference for Copula Models with Potentially Misspecified Marginals | Kock, Frazier, Smith, Nott, arXiv 2026 (v2, dated 3 Apr 2026) | Venue not verified; DOI not verified | arxiv.org/abs/2603.11457 | Partial: chars 0–100,000 of 114,514 | Rest of Appendix D.1, D.2 | Most recent γ-selection work. Confirms Bayesian optimisation with no guarantee. | C |
| Optimization-centric cutting feedback for semiparametric models | Tan, Nott, Frazier, arXiv 2509.18708 | Venue not verified; DOI not verified | arxiv.org/abs/2509.18708 | Partial: 0–100,000 of 132,267 | Rest of the proof of Lemma 3, Appendix B.2, conclusions, references | PAC-Bayes-style bounds in a cut setting. | M |
| A General Framework for Cutting Feedback within Modularised Bayesian Inference | Liu & Goudie, arXiv 2022 (version dated Oct 2024) | JRSSB 87(4):1171 (2025), as given by you; DOI not verified | arxiv.org/abs/2211.03274 | Partial: 0–100,000 of 138,494 | Appendices A–D | Definition of modules and the cut. Variational optimality only. | M |
| Inconsistency of Bayesian Inference for Misspecified Linear Models, and a Proposal for Repairing It | Grünwald & van Ommen, 2014/2017 | Bayesian Analysis 12(4), Dec 2017 (stated on the arXiv page); DOI not verified | arxiv.org/abs/1412.3730 | Partial: 0–100,000 of 181,881 | Discussion and appendices | SafeBayes: adaptive learning rate. | H |
| Calibrating general posterior credible regions | Syring & Martin, arXiv v4 2018 | Page names no venue (I recall Biometrika, not verified); DOI not verified | arxiv.org/abs/1509.00922 | Full text via extraction | Supplement not examined in detail | Calibration-by-tuning precedent for (ii). | H |
| A comparison of learning rate selection methods in generalized Bayesian inference | Wu & Martin, arXiv 2020 | Venue not verified; DOI not verified | arxiv.org/abs/2012.11349 | Full text via extraction | none | Shows no formal calibration guarantees exist for these selectors. | M |
| Bayesian fractional posteriors | Bhattacharya, Pati, Yang, arXiv 2016 (v2) | A Project Euclid listing (aos/1543568581) suggests Annals of Statistics; not verified; DOI not verified | arxiv.org/abs/1611.01125 | Full text via extraction | none | Oracle inequalities for tempered posteriors. | H |
| Model averaging, asymptotic risk, and regressor groups | Hansen, 2014 | Quantitative Economics 5:495–530 (per the paper page); DOI not verified | users.ssc.wisc.edu/~bhansen/papers/qe_14.pdf | Full text via extraction | none | Local-misspecification Stein-type risk dominance. | H |
| Minimum Mean Squared Error Model Averaging in Likelihood Models | Charkhi, Claeskens, Hansen | Venue not stated; not verified | lirias.kuleuven.be/retrieve/327543 | Full text via extraction | none | Random weights give non-Gaussian limits, so inference is hard. | M |
| Better together? Statistical learning in models made of modules | Jacob, Murray, Holmes, Robert, arXiv 1708.08719 | Not verified | arxiv.org/abs/1708.08719 | Inaccessible/not read (search listing only) | all | Origin of cut analyses. | M |
| SMI (Carmona & Nicholls 2020, arXiv 2003.06804); Nicholls et al. 2022 (arXiv 2201.09706) | | Not verified | arxiv.org/abs/2003.06804 | Search listings only this run; you reported prior reading | | η chosen by elpd. | H |
| Using stacking to average Bayesian predictive distributions | Yao, Vehtari, Simpson, Gelman | Listing only; not verified | arxiv.org/abs/1704.02030 | Not read (listing only) | all | Weighting of predictive distributions. | M |
| Can one estimate the conditional distribution of post-model-selection estimators? | Leeb & Pötscher | Listing shows Annals of Statistics vol 34 issue 5 and DOI 10.1214/009053606000000821 (from the URL only) | arxiv.org/abs/math/0702703 | Not read; Project Euclid page was a bot wall | all | Likely source of impossibility for (iv). Unverified. | H |
| Holmes & Walker 2017; Bissiri et al. 2016; Hjort & Claeskens 2003 (JASA); Claeskens & Hjort FIC 2003; Hansen 2007 Econometrica and 2016 efficient shrinkage; Pompe & Jacob 2021; Yu–Nott–Smith (arXiv 2108.11066); Chakraborty et al. (arXiv 2203.09782); Casella–Hwang / Stein confidence sets; Cesa-Bianchi–Lugosi regret | | not verified | | Not accessed (some only appeared in search listings) | all | Should be read before any novelty claim. | H |

## 4. Verdict, adversarial
Roughly implied by existing work:
- (i) in the form "shrinkage between cut and full dominates cut in risk." Frazier–Nott prove it for d>2, and it is a Stein-type phenomenon (Hansen 2014 Thm 3 for model averaging).
- (ii) in the form "only cut credible sets are calibrated under local misspecification." Frazier–Nott Remark 6 states it.
- Any claim that "adaptive η needs no coverage guarantee" is not novel. Carmona–Nicholls, Kock et al. and Frazier–Nott all select η or γ without such guarantees.

My own inference, not verified in any source:
- In the Gaussian limit experiment, bias-vector η is unbounded and the cut estimator has constant risk. So over an unbounded class, the minimax risk equals the cut's and no η-choice can improve the worst case. Improvement then needs either a bounded class or a pointwise/dominance notion.
- That makes the constrained problem "min_η sup_P R subject to sup_P CalError ≤ ε" potentially degenerate for the sup over an unbounded class. A calibrated set must cover at every η, which forces cut-like width. I suspect the Leeb–Pötscher and Stein-confidence-set literature already gives the trade-off in this Gaussian limit, but I did not read it.

Possibly open, stated precisely:
1. A non-asymptotic or non-Gaussian version of risk–calibration trade-offs for modular Bayes, for a compact class {‖η‖≤B}. I found no such result in what I accessed.
2. An oracle inequality for a data-driven γ/η (e.g. over a grid) in the modular setting. None found in the modular papers I read. Fractional-posterior oracle inequalities exist (Bhattacharya et al.) but without cut structure and with fixed α.
3. Whether a data-driven η (as Kock et al. use via BO) preserves any frequentist coverage. Charkhi–Claeskens–Hansen indicate that random weights give non-Gaussian limits, so the answer is non-trivial.
4. Minimaxity of the S-SMP (Frazier–Nott Remark 5 leaves it open).

Do not claim: a gap in (iii)/(iv) in the general literature. I did not read Hjort–Claeskens, Stein confidence-set papers, Leeb–Pötscher, or expert-advice regret papers, and a referee will start there.

## 5. Unverified items and caveats
- Venue and DOI for Frazier–Nott rest on a search-result listing only.
- No search of expert-advice regret (Cesa-Bianchi–Lugosi) or Stein confidence sets was run.
- No "adaptive cutting" paper exists in my results other than Kock et al.'s BO, Carmona–Nicholls' elpd, and Frazier–Nott's γ discussion. A thorough search of other phrasings (e.g. Bayes-factor-based cut/full choice) was not completed.

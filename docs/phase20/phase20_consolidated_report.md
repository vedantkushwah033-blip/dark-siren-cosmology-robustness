# Phase 20 — Three-programme directive (JASA / Annals / Biometrika): Phase 1–2 consolidated report
Date: 22 Dec 2026. Branch: research/three-journal-programme-20261222 (from fdebdeff). AI-only analysis; no qualified human review. Team reports (model output, WebFetch = model-written paraphrases, not verbatim) are in docs/phase20/team{A,B,C}_report.md. Nothing below was proof-checked by a human.

## 0. Status of this phase
Completed: three parallel literature reconnaissances (partial-access), access audit, predecessor/novelty assessment, trivialisation test, candidate-theorem triage, preliminary verdicts.
NOT completed: full-text reading of the critical predecessors (see §2), >=5 fully proved candidate theorems per paper, independent cross-paper reviewer pass, journal-scope reading of recent JASA/AoS/Biometrika papers, any new experiments (none run; no Monte Carlo approved). Essential papers remain inaccessible, so no final novelty claim is possible.

## 1. Architecture / execution
Coordinator + Team A (JASA), Team B (Annals), Team C (Biometrika), run as three parallel sub-agents (first attempt killed by account rate limit, resumed). Tools: WebSearch/WebFetch only (paraphrased extractions, usually first ~100k characters); shell cannot reach publishers/arXiv. Cross-paper reviewer: NOT yet run.

## 2. Paper-access audit (Part IV, condensed; DOIs only where seen in a source; "unverified" otherwise)
Cat.1 Critical (cannot claim novelty without them)
- Lavine, Wasserman & Wolpert (1991) Bayesian Inference with Specified Prior Marginals, JASA 86(416):964-971. DOI seen in one Duke record: 10.1080/01621459.1991.10475139 (another record gave 10.2307/2290512; neither verified). ACCESS: abstract only. Needed: main theorem, prior class, duality/sharpness, ratio-functional treatment. Blocks: every Annals novelty claim. Action: institutional/library access.
- Frazier & Nott, Posterior Risk of Modular and Semi-Modular Bayesian Inference (arXiv 2301.10911; JASA 2026 per user; a listing shows JASA vol 121 no 554, DOI 10.1080/01621459.2025.2580690 — unverified). ACCESS: arXiv v3 extraction of whole text, proofs unseen, published version unseen. Blocks: JASA claims (it already gives Stein-type risk dominance of stabilised SMP over cut, Thms 1-2, d>2; minimaxity left open).
- Kock, Frazier, Smith, Nott arXiv 2603.11457 (2026): partial (0-100k of ~114k; theory concentration only).
- Lavine (1991) Sensitivity in Bayesian statistics: the prior and the likelihood, JASA: inaccessible (metadata only).
- Murphy (2002) Bayesian robustness for multivariate problems, in Distributions with Given Marginals and Statistical Modelling (Springer): abstract + references only. Closest applied predecessor to dependence-robust priors.
Cat.2 Novelty-relevant: Sivaganesan-Berger et al. (1994) Test 3:5-124 (abstract/refs); Berger-Rios Insua-Ruggeri (2000) (not read); DeRobertis-Hartigan (1981) (blocked); Giacomini-Kitagawa (partial, 131k); Imbens-Manski 2004 (full); Chernozhukov-Hong-Tamer, Andrews-Soares, Fan-Park, Stoye 2009 (partial/inaccessible); Hagar-Stevens 2312.06437 (partial); Bartl et al. 1709.00641 (partial); Hansen 2014/2016, Hjort-Claeskens 2003, Charkhi-Claeskens-Hansen, Leeb-Potscher, Stein confidence sets (mixed/unread); Vovk 1990, Cesa-Bianchi-Lugosi 2006 (unread); Carmona-Nicholls 2003.06804 (full page), Liu-Goudie (100k+ of 464k), Tan-Nott-Frazier 2509.18708 (partial), Frazier-Nott 2202.09968 (full via extraction, no risk/coverage theorems).
Cat.3 Appendices/proofs unseen: Frazier-Nott proofs; Kock et al. Appendix D; Liu-Goudie appendices; Fan-Park proofs; Bartl et al. Sec.4 end.
Cat.4 Needs institutional/author access: LWW 1991, Lavine 1991, Murphy 2002 chapter, Stoye 2009, Berger et al. 2000, JASA published Frazier-Nott. Owner must supply PDFs (I will not pay or contact authors).

## 3. Trivialisation test (Team B, checked by coordinator at argument level only)
(A) If L depends on phi only: phi-posterior identical for every coupling (point identified); denominator constant, so posterior mean of psi(theta) is linear in gamma => sharp bounds by Hardy-Littlewood (co-/countermonotone). Independent coupling neutralises theta, but this is the trivial statement that phi-data say nothing about theta a priori. A "neutralisation theorem" there is empty — the directive's warning is correct.
(B) General k(z;phi,theta): independence does NOT neutralise; neutralisation is a feasibility problem (exists coupling with E_gamma[k|theta] const?), the question I had flagged as B2. Ratio functionals make extremisers non-monotone (my LP examples). B2 itself is not yet analysed to a theorem.
Convex-order characterisation for L=p1(theta)p2(phi) (Strassen + gluing) is an application of known tools.

## 4. Predecessor / novelty matrices (summary; see team reports)
JASA: risk dominance of data-dependent shrinkage over cut (Frazier-Nott Thm 1-2; Hansen 2014 analogue), coverage contrast (FN Lemma 2/Remark 6), tempering selection without guarantees (Carmona-Nicholls, Kock et al.). Pre-empted: general idea of adaptive weighting, Stein-type dominance, BMA/expert-advice regret <= log2. Possibly open (unverified): non-asymptotic/non-Gaussian risk-coverage trade-off over bounded bias class; oracle inequality for data-driven eta on a grid; coverage after data-driven eta; minimaxity of S-SMP. Own caution: in the Gaussian limit with unbounded bias the constrained min-sup is degenerate (cut has constant risk) — unverified derivation.
Annals: bounds with specified marginals = LWW 1991 + robust-Bayes LFP/Charnes-Cooper (E-level elementary); duality/attainable sets = Strassen/Kellerer/Kantorovich; non-identification examples exist (ECMO, alpha*beta). Possibly open: inference with estimated marginals/restrictions (but that is Paper 3 territory); structural restrictions with scientific justification — none found.
Biometrika: every ingredient exists (Imbens-Manski, Andrews-Soares, Fan-Park, Giacomini-Kitagawa, Blanchet-Kang-Murthy, priorsense). Narrow open gap (search-limited): posterior-sensitivity bounds over a dependence class whose restrictions are estimated, with a validity theorem. Likely delta-method/uniformity machinery, i.e. possibly a corollary. No verified public real dataset for the combination.

## 5. Candidate contributions (honest status; none counts as a discovery)
JASA: J1 data-driven eta oracle inequality on finite grid (standard via exponential-weights/aggregation; likely known) ; J2 BMA(cut,joint) regret <= log 2 pointwise (known, expert theory); J3 risk-coverage impossibility for bounded-bias Gaussian limit (unproved; likely derivable from Stein/Leeb-Potscher); J4 uniform-in-bias coverage of S-SMP-type set (unproved; may contradict FN Lemma 2 unless re-defined); J5 non-existence of universal eta (E1 numerics: minimax eta differs across priors; a numerical observation, plus trivial two-point proof). Status: none proved new.
Annals: A1 Hardy-Littlewood sharp bounds (known); A2 convex-order attainable set (Strassen application); A3 LP duality for ratio functionals (Dinkelbach/Charnes-Cooper; likely in LWW); A4 neutralisability criterion (open, unproved); A5 impossibility: identification iff coupling restriction pins E[k|theta] (conjecture, trivial in case A); A6 2x2 counterexample showing restrictions cannot rescue identification (elementary).
Biometrika: B1 estimated-restriction bound validity (open, likely corollary); B2 certified LP error bounds (engineering); B3 diagnostics (heuristic); B4 stability of decision across class (definition); B5 ratio-functional uniformity (possible, unproved).

## 6. Distinctness
Paper 3 is the "estimated restrictions" extension of Paper 2; if Paper 2 has no deep theorem, Paper 3 stands alone only if its calibration theorem is novel, otherwise it is a corollary. Paper 1 is independent in subject but heavily pre-empted. Three-paper programme is NOT scientifically defensible now; at most one conditional line.

## 7. Decisions and scores (0-10, uninflated; "readiness" = what exists today)
| | importance | demonstrated originality | math depth | methodological | practical | feasibility | journal suitability | readiness | Decision |
|---|---|---|---|---|---|---|---|---|---|
| Paper 1 JASA | 5 | 1 | 2 | 2 | 4 | 3 | 3 | 0.5 | NO-GO (revisit only if J3/J4 prove viable after reading Frazier-Nott proofs and JASA version) |
| Paper 2 Annals | 4 | 1 | 1 | 1 | 3 | 2 | 1 | 0 | NO-GO |
| Paper 3 Biometrika | 5 | 2 | 2 | 3 | 5 | 4 | 4 | 1 | CONDITIONAL GO to a further read-and-formulate phase only (not to manuscript) |
Condition for Paper 3: obtain LWW 1991, Fan-Park/Andrews-Soares proofs, Stoye; formalise the estimated-restriction posterior-bound problem, find a scientifically justified restriction family and a public dataset; prove validity beyond a delta-method corollary. Prior probability of success: low.

## 8. Next phase / what I need from the owner
PDFs: LWW 1991; Lavine 1991; Murphy 2002 chapter; Frazier-Nott JASA 2026 (published + supplement); Kock et al. 2026 full; Berger et al. 2000 relevant chapter; Stoye 2009; Fan-Park full. A qualified statistician for review. Decision whether to authorise further deterministic theory work on A4/J3/B1 only. No Monte Carlo has been run or will be without approval.

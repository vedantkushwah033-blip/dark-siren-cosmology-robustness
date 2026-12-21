# Phase 16 — remaining prior-art audit, final matrix, GO/NO-GO

Branch `research/isba-discovery-q1-20261221` (continues `f14cd278`). No new mathematics, no simulation. No qualified human has reviewed anything. The fetch tool returns model-written extractions of pages, not verbatim PDFs, so “read” below is always qualified.

## 1. Access achieved this phase (honest)

| Source | Requested | What I actually obtained | Level |
|---|---|---|---|
| Dawid–Stone–Zidek (1973) JRSSB 35:189–233 | original | OUP page: abstract + keywords (improper priors, reducibility, marginalization paradox, group analysis, orbits, right-invariant prior, maximal invariant, subgroup) + references; **“PDF for subscribers only”**; no body text. Secondary only: Wallstrom arXiv:0708.1350 (full extract) | **abstract only** |
| Kahn (1987) Am. Statistician 41:38–40 | original | **Not found.** Search returned only citing papers. Statement of his result via secondary sources: “Beta(a,b) prior on p with π(N)∝1/N^c proper iff a+c>1” (Link 2013 p.2174 full text; Villa–Walker 2014 extract; Berger-type paper arXiv:1809.02443 cites “a+γ>1”) | **not accessed (secondary only)** |
| York & Madigan (1992) Biometrika | original | **Not found.** Secondary: arXiv:1611.02403 §2.3 (extract of full paper): “when π(N)∝1, posterior proper iff δ>1/(k−1); when π(N)∝1/N, proper for any δ>0”; Link 2013 p.2178 (full text): York–Madigan extended Kahn to multinomial with Dirichlet(δ,…,δ), constant prior proper iff δ>1/(K−1) | **not accessed (secondary only)** |
| Berger, Bernardo & Sun (2012) JASA 107:636–648 | original | **Not found.** Search returned repec/econbiz listings, a different BBS handbook chapter (no binomial-N content), and Rousseau's discussion (no binomial-N content). Secondary: Villa–Walker 2014 (full extract: BBS priors include scale prior and an embedding-based prior π(N)∝1/{N(N+4/(n+3))}, per the Comment), Link 2013 p.2174 (full: reference prior ∝1/√{N(N+a+b)}), arXiv:1809.02443 | **not accessed (secondary only)** |
| Link Reply (Ecology 95(9):2677–2679) | original | Duke repository file: Comment (full) + **opening of Reply only** (file length 22,194 characters; nothing beyond). USGS record: metadata, “No abstract available”, no PDF. | **opening only** |
| Raftery tech. reports TR-85 (1986/87) | extra | two DTIC OCR reports (same hierarchical Poisson model; priors p(λ,θ)∝λ⁻¹≡p(N,θ)∝N⁻¹; no statement that θ’s posterior is data-free) | extract, not the 1988 paper |
| arXiv:1809.02443 (full extract) | extra | cites Kahn, Raftery, BBS, Link as above; **does not cite York–Madigan**; Poisson-Gamma mixtures and “p-free feedback” not mentioned | extract of full paper |

**I cannot complete the audit as specified.** No page-level evidence from the five requested originals exists beyond the abstract-level and opening-text items above. I do not claim to have read Kahn, York–Madigan, BBS 2012, or DSZ’s body. Owner action: supply the PDFs (Kahn 1987 Am. Stat. 41:38–40; York & Madigan 1992 Biometrika; BBS 2012 JASA 107:636–648; DSZ 1973 JRSSB 35:189–233; Link Reply Ecology 95:2677–2679).

## 2. Overlap matrix (results of Phase 15 vs. literature)

Evidence column cites only what I read in full text unless marked (S)=secondary.

| Result | Closest prior work | Exact overlap | Evidence (level) |
|---|---|---|---|
| P6 thinning: separability of q_c for c=1,2 iff p(N)=AΓ(N+κ)/N! (N≥1) | Link 2013; Raftery 1988 | κ=0: Σ_N(1/N)C(N,y)p^y(1−p)^{N−y}=1/y, p-free (“posterior for p is the same as the prior”) — Link 2013 p.2176 right col. (full text). κ=1 (flat): factor p⁻¹ per Y_i, posterior Beta(a−k,b) — Link p.2176 Eqs.(3)–(4). Poisson–Gamma representation: Raftery 1988 p.223–224 (full scan, OCR): p(λ,θ)∝λ⁻¹ ⇔ p(N,θ)∝N⁻¹; gamma prior on λ integrated | κ∈{0,1}: **published**. General κ and the *uniqueness over all N-priors* via generating function: not found in Link, Raftery 1988 (pp.2–3 closely read; pp.4–7 keyword-skim), LBB, Hartigan. Kahn/York–Madigan/BBS unread (could contain it) |
| P1–P3 (Poisson/NB/exp-family: clean ⇔ relatively invariant ν) | Hartigan 1964 §4 (OCR, full PDF) | Definition of relatively invariant prior h(zθ)dzθ/dθ=c·h(θ); Haar×character is Hartigan’s object | Hartigan §4 (journal ≈p.838): “Any density which satisfies this relation … is a relatively invariant prior density. In general there are not enough transformations restraining h to determine it uniquely.” |
| Link between Z-factorisation and cut/Bayes representability | Pompe & Jacob 2021 §1.1 (partial); Plummer 2015 | cut=joint iff feedback constant; h-weighted variant is a one-line extension | partial |
| DSZ reducibility / marginalization paradox | DSZ 1973 | Same factorisation structure (marginal posterior depending only on a statistic under improper prior; group/orbit setting) | **abstract + Wallstrom extract only** |
| P5 multinomial: clean ⇔ (a) p_κ and (b) degree-≤N moment matching (independence not necessary) | York–Madigan 1992; Link 2013 p.2178 | York–Madigan treat multinomial N with Dirichlet cells and *propriety*, not feedback/separability; no moment-matching statement known to me | **York–Madigan unread**; Link p.2178 full text mentions only propriety (d>1/(K−1)) |
| P4 multinomial product form | Poisson-process/Hartigan relative invariance on ℝ₊×simplex | direct disintegration corollary | none specific found |

## 3. Novelty assessment

*Thinning classification (P6).* Mathematically it is a short generating-function argument (P′=A(1−x)^{−2b}); the family p_κ is the improper-Gamma(κ,0)–Poisson mixture marginal, whose κ=0 case is 1/N (Raftery; Link). What is possibly unwritten: that separability for c=1,2 *forces* this family among all N-priors. That is a clean characterisation but of a narrow, elementary object; it has no inferential consequence beyond what Link/Raftery already exploit (1/N gives a p-free feedback; flat N gives p⁻¹).
*Multinomial moment matching (P5).* True and slightly surprising (independence is not necessary; only degree-≤N moments are identified because C≤N observations), but it is a consequence of identifiability of low-degree moments, i.e. a restatement of the fact that the likelihood only sees finitely many moments of the composition prior. No new inference, no consequence for coverage/calibration.
*Verdict on novelty:* neither result is shown to be new (three of five key originals unread), and even if new, both are elementary corollaries of relative invariance plus standard uniqueness (Laplace, Hausdorff, Haar, disintegration), as the Phase-15 AI review also judged. Neither has statistical consequence beyond known 1/N-versus-flat behaviour (Link 2013). **No defensible ISBA-level contribution survives.**

## 4. Unresolved limitations
1. Kahn 1987, York–Madigan 1992, BBS 2012, DSZ 1973 body, Link Reply remain unread; any could pre-empt P5/P6.
2. All verification is by me and two blind AI reviewers; no human mathematician has checked.
3. Lattice (non-continuous) exponential families beyond Poisson/NB are open; Stieltjes-indeterminate cases untested.
4. Raftery 1988 pp.4–7 and Hartigan beyond §§1–5 only keyword-skimmed via OCR.

## 5. Decision
**NO-GO — recommend closing the ISBA project.** Basis: (i) the only candidate results are elementary and partly published (Link 2013 full text), (ii) novelty cannot be established and is unlikely to survive reading the remaining originals, (iii) there is no statistical consequence to carry a paper. No manuscript drafted. If the owner later supplies the five PDFs and a qualified human judges P5/P6 to be unpublished, the most they could support is a short note (not an ISBA-level paper); I would not pursue it without that evidence. All branches (`research/isba-*`, `research/isba-discovery-*`) are preserved; `main` untouched.

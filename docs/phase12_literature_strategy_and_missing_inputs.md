# Phase 12 — Prior-art matrix, publication strategy, missing inputs

Date: 20 Dec 2026. Companion to `docs/phase12_independent_audit_report.md`. Documents only.

## 1. Prior-art matrix (access level is what I actually achieved)

| Source | Relevance | Access |
|---|---|---|
| Berger (2025), Int. Stat. Rev. 94(3):516–542, doi 10.1111/insr.70001 | Unconditional variance for estimating equations (logistic named); no FPC for superpopulation target. **Directly removes novelty from the target-follows-FPC claim.** | SECONDARY (3 Dec repo note from publisher record) |
| Benhin–Rao–Scott (2003), Survey Methodology | Census logistic regression, inverse sampling, conditional vs unconditional | SECONDARY |
| Wang (2025), Biometrics 81(3):ujaf092 | Two-phase logistic regression, calibrated weights | SECONDARY |
| McCullagh (2008), JRSS-B 70(4):643–677 | Sampling bias and logistic models; fixed vs random covariates | SECONDARY |
| Abadie–Athey–Imbens–Wooldridge (descriptive vs causal uncertainty) | Cited by the manuscript for fixed/regenerated distinction | RECALLED/manuscript citation |
| Bellec–Koriyama, arXiv:2404.02070 | Subsampling w/o replacement in logistic regression (high-dim) | SECONDARY |
| Hoeffding (1963) | Without-replacement concentration used in Prop 5(b) | RECALLED |
| Henmi–Eguchi, Biometrika 91(4):929–941 | Estimated vs known propensity, variance effect | RECALLED, not reopened |
| Newey–McFadden; Robins–Rotnitzky–Zhao; Särndal; Fuller; Binder; Kim & Kim (2007); Haziza & Beaumont; Hartman–Hazlett–Sadeghpour; Xu (2021); Chen–Li–Wu arXiv:1805.06432 | Plug-in/two-stage variance, linearisation, calibration, FPC | NOT re-accessed this phase (Chen–Li–Wu was FULL text earlier; others recalled only — no claim of having read them) |
| Pompe–Kasprzak–Jacob arXiv:2110.11149; Sabbagh–Stephens arXiv:2602.20371; Breunig–Liu–Yu arXiv:2211.16298; Moss–Rousseau EJS 18(1) 2024; Ma–Wang JASA 115(532) 2020; Crump et al. Biometrika 96(1) 2009; Ray–van der Vaart AoS 48(5) 2020; Ritov et al. Stat. Sci. 29(4) 2014; Khan–Tamer Econometrica 78(6) 2010 | Cut posteriors, overlap, trimming | As recorded in Phases 9–10 (Khan–Tamer abstract only; Moss–Rousseau, Pompe partial) |

The incomplete-access list (Khan–Tamer full text, Moss–Rousseau last ~28k characters, Pompe Lemmas 3–4, the survey-sampling classics above) is **not resolved**; the shell cannot reach publisher PDFs.

## 2. Option evaluation

| Option | Originality | Depth | Work left | Verdict |
|---|---|---|---|---|
| A original methods / B new theorem (irregular positivity, Bayesian cut, Thm 7) | Not established; Ma–Wang, Berger, Henmi–Eguchi, Newey-type results cover the principles | Low | Large, needs simulations | **NO-GO** |
| C bounded methodological extension (finite-frame logistic validation-fit FPC: correct Remark 1 of Thm 7, reformulate Prop 5(c) with penalisation/existence conditioning, state SRSWOR Lemma 4) | Modest; at most a careful finite-frame accounting | Moderate | Moderate; proofs only unless owner authorises Experiment B–D | **CONDITIONAL GO** |
| D rigorous expository/tutorial combining exact identities, Track A cut=joint facts, and honest status map | Educational, no novelty claim | Moderate | Small–moderate | **CONDITIONAL GO** (can be combined with C) |
| E reproducibility/benchmark (frozen Experiment A + independent re-execution) | Useful if re-run | Moderate | Needs permission for compute | Conditional, separate approval |
| F no publication | — | — | — | Fallback |

Candid verdict: **CONDITIONAL GO for a single scoped C+D paper built on the owner's FPC manuscript**, framed as a careful methodological/expository contribution that cites Berger (2025) and states plainly that the main identities are classical. **NO-GO** for any claim of a new theorem. Likely reviewer objections: classical identities, prior art (Berger), synthetic-only evidence, Lemma 4 i.i.d.-only and penalised-only, Thm 7 untested.

## 3. Journal strategy (no acceptance or fee promises; aims/scopes NOT yet checked against live pages)

Candidate families: survey-sampling/methodology journals (e.g. Survey Methodology, JSSAM), general statistical-methodology or teaching-oriented venues, astro-statistics venues for an applied angle. ISBA is not assumed. Scope pages must be fetched before any choice.

## 4. Exact missing inputs from the owner

1. The FPC manuscript **source** (LaTeX/DOCX) and bibliography, plus the "all-labels-equal counterexample" and "overlap variance" text if they exist in another document (not in the PDFs I read).
2. Experiment A frozen artefacts (raw files / manifest) and the 496-row-table generator, seeds, logs (blockers 2–5 of the 3 Dec memo).
3. PDFs for: Berger (2025); Henmi–Eguchi (2004); Newey–McFadden; Robins–Rotnitzky–Zhao (1994); Kim & Kim (2007); Haziza & Beaumont; Hartman–Hazlett–Sadeghpour; Xu (2021); Khan–Tamer (2010); Moss–Rousseau full text. I cannot fetch these from the shell.
4. Decisions: (a) keep/remove `rho_delta_method.py`; (b) application setting (covariates for all frame units: not established); (c) real dataset intended or synthetic only; (d) whether Experiments B–D (weight-level Thm 7, SRSWOR Lemma 4) are authorised — each needs separate cost/purpose/design presentation; (e) target venue; (f) supervisor.
5. AI-use disclosure must state the work was done with Claude; I cannot write an OpenAI/ChatGPT-only disclosure.

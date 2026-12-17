# Research-development plan and gap analysis (2026-12-17) — FOR REVIEW; nothing below has been run
Branch: research/usresp-darksiren-hiddenhost-20261215. No experiment, rewrite or replacement of validated results was done for this document.

## 1. Status of the six priorities
| Priority | Done (evidence) | Gap |
|---|---|---|
| 1 Literature / novelty | Verified details for ~12 refs; five supplied PDFs read in the cited passages (Syring–Martin, Rubin, Bissiri, Frazier, GMS); literature table in docs/usresp_literature_table_2026-12-17.md | Alfradique 2025, VanWyngarden 2025, Mastrogiovanni 2023, Gray 2023, Gray 2026 read at abstract level only; Müller, Kleijn–vdV, Gray 2020, Gair 2023 read in passages; Gair AJ DOI, Frazier DOI, Lilliefors original unverified. Novelty NOT established (absence of a found paper is not evidence). |
| 2 Diagnostics | Bootstrap KS and CvM; false-positive 0.039–0.055; power, joint probability, oracle-calibrated comparison (Exp. A) | Likelihood-ratio vs flexible hidden-host alternative, posterior predictive checks, SBC-type calibration check not run. Sensitivity to truth, f, z_h, host distribution not tested. |
| 3 Independent reproduction | Three archives hash-checked; summaries rebuilt; 3,000-row independent recomputations; surface experiment fully regenerated (86,400 rows, max diff 5.7e-14); exact-vs-MC agreement 0.0056; independent likelihood to 1e-15; Exp A replicated with new seeds at 5%/10% noise; 148 numeric checks | Exp. A–D code (exp2/) not independently re-implemented; assumptions/prior-support archives not seed-regenerated; paired archive never supplied. |
| 4 Unknown noise / host structure / selection | Known σ (computed from true H0) stated as a limitation; one hidden host only | Nothing done: unknown σ, multiple/continuous hidden hosts, mis-shaped missing-host distributions beyond free-f, selection effects. |
| 5 Mathematics | Pseudo-true value numerically; closed form (heuristic); collapse formula Eq.(3) matches MC within 0.031 | Eq.(3) is a corollary of Kleijn–van der Vaart under unchecked regularity (truncation, grid/prior boundary). No bounds on failure probability, joint probability or diagnostic silence. |
| 6 Figures | Five figures, colour, journal layout | Missing: known vs unknown noise, diagnostic comparison, host-distribution comparison, MC error bars on figures. |

## 2. Proposed experiments, by scientific importance (all estimates UNMEASURED unless stated)
Essential (could change the central conclusion):
- E1 Likelihood-ratio test of omitted model vs flexible hidden-host alternative (free f, free z_h on a grid), parametric bootstrap calibrated identically to Exp. A. Could change the conclusion: a model-based test may detect omission far earlier than KS/CvM. Cost: ~20 min per cell for a reduced pilot (500 reps, B=100); ~4–5 h per cell full (earlier estimate, never measured at full scale).
- E2 Posterior predictive check with a discrepancy statistic, plus an SBC-style rank check: cheaper than E1 (no refit loop for PPC); pilot likely minutes per cell. Calibrate by the same fitted-null or prior-predictive procedure so comparisons are fair.
- E3 Unknown noise: joint (H0, σ) posterior with a stated σ prior, coverage of the standard interval, and detection. Could change conclusions (σ inflation may absorb the misfit, lowering power while partly widening intervals). Cost: grid is 2-D, roughly 5–20× Exp. A per cell (estimate).
Important:
- E4 Detection robustness: truths 60/80, z_h=0.025, f=0.15/0.45 for the KS/CvM test. Cost similar to Exp. A per cell (~10 min per cell pair, measured).
- E5 Two hidden hosts and one continuous (volume-weighted) hidden distribution; also a mis-shaped missing-host analysis model. Needs new likelihood code and independent re-implementation first.
Optional:
- E6 Remedies under unknown noise / multiple hosts. E7 Selection effects: only with a derived likelihood; otherwise state as a limitation. No artificial selection model will be described as realistic.
Independent reproduction (R1): write a separate likelihood/interval/PIT implementation and compare to exp2 on shared seeds. Cost: small compute, a few hours of work.

## 3. Mathematics plan
State Eq.(3) as a conditional proposition: assumptions (KvdV conditions, interior pseudo-true value, boundary effects negligible), with an explicit "does not apply" list (20% noise, tie case, small n near prior boundary). A threshold sample size n* where asymptotic coverage falls below a stated level follows directly from Eq.(3) and can be tabulated. A bound on the joint probability would need the dependence between interval miss and test statistic; none is available, so no bound will be claimed.

## 4. Prioritised acquisition list (what I need from you; all optional but ranked)
1. Alfradique et al. 2025 (arXiv 2503.18887) full PDF — closest dark-siren comparison; needed for the novelty paragraph.
2. VanWyngarden et al. 2025 full PDF — wrong host-weighting on mock data; same reason. (Identifier to be confirmed from the repo literature file.)
3. Gray et al. 2026 (arXiv 2609.04991) full PDF — recent catalogue-incompleteness mocks.
4. Mastrogiovanni et al. 2023 (arXiv 2308.02281, JCAP) and Gray et al. 2023 full PDFs.
5. Candidates I recall but have NOT verified (to be checked by search before any citation): Box 1980 (JRSS-A); Bayarri & Berger 2000 (JASA, composite-null p-values); Robins, van der Vaart & Ventura 2000 (JASA); Evans & Moshonov 2006 (Bayesian Analysis); Lyddon, Holmes & Walker 2019 (Biometrika, loss-likelihood bootstrap); Ribatet, Cooley & Davison 2012 (Statistica Sinica); White 1982 (Econometrica). None is cited in the manuscript now.
6. Paired-experiment archive zip, if you want it audited.
7. If available: your original "main 2.pdf" (never received).

## 5. Timing and recommendation
It is 17 Dec 2026, the deadline you gave, and its time zone is unconfirmed. Only E1/E2 pilots are plausible today, and a half-validated result would have to be left out under your own rule ("if an experiment cannot be completed and validated before submission, leave it out"). Recommendation: freeze the current manuscript for USRESP; run E1–E4 afterwards as the journal-development programme.

## 6. Honest status against a 9.5/10 target
The current paper is a transparent toy-model study with verified numerics but limited scope (one hidden host, known noise, two diagnostics, single truth for detection). I would not score it near 9.5 on originality, literature positioning, diagnostic comparison or generality today; scoring will be done after E1–E5 and R1, if approved.

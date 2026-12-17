# First-response research-development report (2026-12-17) — no manuscript rewrite, no new experiment
Branch research/usresp-darksiren-hiddenhost-20261215. Read this with docs/usresp_development_plan_2026-12-17.md (plan, costs, acquisition list) and docs/usresp_literature_table_2026-12-17.md.

## 1. Assessment of the existing manuscript
The manuscript is a transparent toy-model simulation study (my draft: "main 2.pdf" was never supplied, so I cannot compare against it). Numerics are well audited (148/148 checks, archives hash-checked, one experiment fully regenerated, two methods cross-checked). Scope is narrow: one hidden host, known noise, KS/CvM diagnostics only, detection tested at a single truth/z_h.

## 2. Strongest current contribution (claimed modestly)
A quantitative, exactly computed and simulated case study linking three quantities in one controlled model: fixed-truth coverage of the true H0 as events accumulate, power of a fitted-null bootstrap goodness-of-fit test, and the joint probability that the interval misses the truth with no alarm (for example 0.32 at ten events, 5% noise, f=0.30). The mechanisms are established theory (Kleijn–van der Vaart etc.); the contribution is the quantitative demonstration, not a theorem. "Diagnostic lag" is only supported for KS/CvM; it may disappear under a likelihood-ratio test and that must be reported if so.

## 3. Most serious weaknesses
(i) Only two weak, non-model-based diagnostics; a likelihood-ratio test against a flexible hidden-host model could change the headline. (ii) Noise treated as known (computed from the true H0). (iii) Single hidden host, so generality unknown. (iv) Detection results at one truth/z_h/f; B–D single runs. (v) Experiment code not independently re-implemented. (vi) Dark-siren literature read only partly. (vii) Coverage formula's regularity unchecked.

## 4. Literature and novelty (new this turn: five supplied 2025–2026 papers)
Read for this report: abstracts plus keyword-targeted passages (bias, coverage, goodness-of-fit, posterior predictive, p-p plots, misspecification) and Leyde et al.'s novelty section. NOT read in full. Findings are limited to that.
| Paper | What it does | Relation to us |
|---|---|---|
| Datrier & Hendry, arXiv:2502.14164v4 (MNRAS 2026), "Implementing a robust test of galaxy catalogue completeness for dark siren measurements of H0" | Statistical test for the apparent-magnitude completeness limit in gwcosmo; improves H0 precision 1.3–8.6% on GWTC-1/ GLADE(+) data, none on GWTC-3 K-band | A catalogue-level test, not a goodness-of-fit test of the H0 inference model. Possible comparator for "diagnostics of incompleteness"; does not address coverage or diagnostic lag. |
| Tagliazucchi, Gair, Barbieri & Moresco, arXiv:2608.24992v2 (PRD, DOI 10.1103/vmzf-1wxq as printed on the paper) | Gaussian-process line-of-sight reconstruction of missing galaxies; mock data to z≤0.4; 23%/37% tighter H0 than homogeneous completion at 24%/8% completeness | Direct relevance to a "flexible missing-host model" remedy and to mis-shaped (volume-uniform) completion; a mock-data precision study. Keyword search found no coverage or goodness-of-fit diagnostics. |
| Leyde, Baker & Enzi, arXiv:2507.12171v3 (JCAP draft), "Cosmic Cartography II" | Reconstructs the galaxy field (space and magnitude) to complete catalogues; validated on Millennium-based mocks; reports no systematic bias in reconstruction | Same relevance as above; checks reconstruction bias, not interval coverage or test power. |
| Borghi, Moresco, Tagliazucchi & Cuomo, arXiv:2509.18243v2 (A&A), "Echoes from the dark" | 100 BBH mocks, O5-like; H0 precision vs completeness and host weighting; reports robustness to weighting mismodelling at moderate completeness (|ΔH0|<1 km/s/Mpc in the cases it states) | Closest in spirit to Gair et al.: shows when mismodelling matters. Not the same question; it does not examine coverage decay or diagnostic detection. Contrast with our toy: an omitted dominant host produces a fixed bias; their mismodelling is of weights. These are not contradictory because the setups differ. |
| VanWyngarden, Fishbach, Vijaykumar, Guerrero & Holz, arXiv:2511.04786v1, "How low can you go" | Mock catalogues; with clustering, only the brightest ~1% needed for unbiased H0 for well-localised events; without clustering or with large localisation volumes the posterior is biased | Supports that missing hosts can bias H0 and that the effect depends on clustering and localisation. Our hidden host plays a role like a missing clustered neighbour. No coverage-versus-events or diagnostic analysis found. Correction made: first author is M. (Madison) VanWyngarden; my bibliography had "N." |
Novelty assessment: within what I have read (partly), none of the five studies frames the question as coverage of the true H0 versus power of a goodness-of-fit diagnostic as events accumulate. That is an absence in my partial reading, not evidence of novelty. Alfradique 2025, Gray 2026, Mastrogiovanni 2023 and Gray 2023 remain abstract-level.

## 5. Mathematical issues to investigate (post-USRESP)
Regularity and boundary effects behind Eq.(3); where the separated-host closed form fails (20% noise, tie); the posterior-versus-sandwich variance relation; a conditional proposition with explicit "does not apply" list; no bounds on false reassurance unless a dependence argument exists.

## 6. Experiments that could materially change the paper
In order, as you instructed: (1) likelihood-ratio vs flexible hidden host; (2) posterior-predictive and calibration checks; (3) unknown noise; (4) detection robustness; (5) multiple/continuous hidden hosts; (6) selection effects only with a derived likelihood. Each needs a specification, cost, validation plan and your approval first. Items 5–6 should now draw on the missing-galaxy reconstruction approaches in Tagliazucchi et al. and Leyde et al. as defensible "flexible" comparators.

## 7. Papers still needed
Alfradique et al. 2503.18887; Gray et al. 2609.04991; Mastrogiovanni et al. 2305.10488; Gray et al. 2308.02281 (full texts); also full reading of the five new papers is advisable (I can do this after the USRESP deadline). Unverified candidates from the earlier plan stay unverified until searched.

## 8. Ranked roadmap and 9. central question
Roadmap = section 6. Keep the central question but narrow it: it should say "for the diagnostics tested", and be revised if the likelihood-ratio test removes the lag. The broader framing in the new brief (dependence on diagnostic, noise model, host distribution, model flexibility) is the right post-USRESP question and cannot be answered with current evidence.

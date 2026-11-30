# Recent arXiv math.ST screening for the FPC dark-siren project
Date screened: 2026-11-30
Source supplied by user: arXiv Statistics Theory recent-submissions listing, covering 2026-11-30, 2026-11-26, and 2026-11-25 entries.

## Purpose and scope
Screen the supplied list for literature that could affect the framing, methods, or novelty claims of the synthetic finite-population-correction (FPC) study on validation sampling and logistic catalogue-inclusion modelling. This is a relevance screen, not a systematic literature review and not a claim that all 102 listed records were read in full. The supplied page visibly includes entries 1–50 and states that entries 51–102 are on subsequent pages.

## Highest-priority related records

### 1. Two-Stage Randomization with a Learned Balancing Score: Efficiency and Robust Inference
Siyu Zhang, Wei Ma, Jiahui Xin. arXiv:2611.36996 (listed as a 2026-11-30 cross-list from stat.ME).
- Abstract-level topic: two-arm treatment randomization; a two-stage design learns a balancing score in stage one and uses it to guide allocation in stage two; studies oracle variance and robust inference.
- Relevance: useful as a neighbouring reference for *two-stage sampling/randomization* and the distinction between design-based allocation and estimation/inference. It is not the same problem as SRSWOR validation sampling from a finite frame, and the abstract does not establish the FPC result used in this project.
- Action: inspect its full paper only if the manuscript discusses general two-stage designs or learned design information. Do not cite it as direct support for the SRSWOR FPC formula.

### 2. Spillover Inference from Partial Aggregated Relational Data: Identification Boundaries, Polynomial-Time Certification, Survey Design, and Reporting Asymmetry
Yen-hsuan Tseng. arXiv:2611.35560 (listed 2026-11-30 as a cross-list from econ.EM).
- Abstract-level topic: partial aggregated relational data, identification, errors-in-variables, and prospective survey-design choices under a fixed budget.
- Relevance: survey-design context and design trade-offs are adjacent, but its estimand and relational-data setting differ substantially from logistic inclusion-probability estimation in a finite catalogue.
- Action: likely omit from the core literature review unless the paper has a broader paragraph on survey-design applications.

### 3. An iterative procedure for statistical calibration
Haiyi Shi, Don Estep. arXiv:2611.33561 (listed 2026-11-26).
- Abstract-level topic: iterative proportional fitting under multiple pushforward constraints, model calibration, sequential importance sampling, and high-probability parameter regions.
- Relevance: adjacent to calibration and distributional reweighting, but it is not a study of SRSWOR, finite-population variance corrections, or logistic inclusion models.
- Action: cite only if the manuscript explicitly discusses calibration/reweighting methods beyond its inclusion-probability model. It is not a direct FPC reference.

### 4. A Sharp Threshold for Exact Label Recovery in Incomplete Binary Latent Class Models
Jue Wang, Ximo Li, Xiaofei Xu. arXiv:2611.37683 (listed 2026-11-30).
- Abstract-level topic: incomplete binary responses, cross-fitting, estimation of class-specific response probabilities, and exact label recovery thresholds; reports a finite-sample difference between estimated and oracle response probabilities in simulation.
- Relevance: a useful general example that estimated nuisance/response probabilities can have finite-sample consequences even when oracle asymptotic thresholds are preserved. The latent-class target and missingness setting differ from the present project.
- Action: optional contextual citation if the discussion addresses finite-sample effects of estimated probabilities. Do not present it as direct evidence for FPC or catalogue inclusion.

## Lower-priority items
The other visible titles concern optimal transport, dependent regression, classification, tensor testing, functional data, non-identifiable binomial models, Gaussian mixtures, message passing, high-dimensional geometry, quantum inference, panel quantile regression, and related areas. Based on titles and the supplied category descriptions, none appears to directly address the project's central distinction between:
1. conditional design variance for SRSWOR validation sampling from a fixed finite frame; and
2. unconditional superpopulation variance when the frame itself is regenerated IID.

This is a title/abstract-level triage, not proof that no relevant results occur in the full papers.

## Implications for the project's novelty and framing
- The supplied list does not reveal an obvious direct competitor to the precise T1/T2 comparison described in the project notes.
- It does show that two-stage designs, survey-design trade-offs, calibration, and finite-sample oracle-versus-estimated effects are active neighbouring topics.
- Therefore avoid broad novelty claims such as “first study of two-stage sampling,” “first study of calibration,” or “first demonstration of finite-sample nuisance-estimation effects.”
- A defensible narrow framing remains: a synthetic, design-explicit comparison of conditional fixed-frame SRSWOR validation and regenerated-frame superpopulation sampling for logistic catalogue-inclusion modelling, with careful separation of design variance, superpopulation variance, and first-order approximation error.
- A comprehensive novelty claim still requires searches of survey sampling, finite-population logistic regression, two-phase sampling, validation-sample design, and astrostatistics/dark-siren literature—not only this one arXiv category page.

## Reference handling
These papers are recent preprints. Before adding any to the manuscript:
1. inspect the full text and confirm the exact claim being cited;
2. check version/date and publication status;
3. add a citation only where it supports a specific sentence;
4. do not cite an arXiv preprint as peer-reviewed publication evidence.

## Source limitation
The supplied arXiv page contains 261 lines and visibly lists entries 1–50, while indicating a total of 102 entries and further pages. This screen therefore covers only the visible entries and abstract-level information found for the four candidates above.

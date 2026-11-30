# FPC manuscript and submission readiness assessment
**Date:** 30 November 2026  
**Purpose:** candid status review based on currently accessible project context. This is not a substitute for inspection of the actual manuscript, code, bibliography, and submission receipts.

## A. Scientific readiness

| Area | Current assessment | Evidence needed to close |
|---|---|---|
| Research question and scope | Coherent, synthetic fixed-frame vs regenerated-frame FPC question | Exact manuscript framing and estimand definitions |
| Hessian concentration proof | Correction identified; not yet checked against the full proof | Current proof text and exact sampling design |
| Finite-frame estimator existence | Necessary assumption identified | Actual fitting algorithm, separation diagnostics, failure accounting |
| Two-phase SRSWOR proposition | Exact design proposition drafted | Insert and verify notation in paper |
| Logistic first-order variance | Linearization structure is clear | Existing remainder proof and Hessian replacement argument |
| Oracle check | User reports residual inflation after applying FPC | New raw oracle table, code, Monte Carlo uncertainty |
| Independent implementation | User reports 64-setting agreement | Source code, seeds/configs, exact agreement report |
| Numerical reproducibility | User reports 33/33 checks and 615,467 successful fits | Logs, failures, all attempted-fit counts, reproducibility instructions |
| References | Not audited | Full bibliography and every dagger-marked citation |
| Literature novelty | Not established | Claim-by-claim literature review and domain expert feedback |
| External validity | Limited to synthetic designs | Must remain explicitly limited; no real LVK/GWTC claims |

**Assessment:** the mathematics can be improved with the prepared addendum, but the manuscript is not yet verified as submission-ready. The residual oracle inflation should be treated as a result requiring transparent reporting, not hidden by changing the correction factor.

## B. ASA AIG 2027 competition eligibility

The official competition announcement specifies:
1. Candidate must have been a full-time undergraduate, master's, or PhD student on 1 December 2025.
2. Candidate must be the principal contributor, with the research primarily conducted while a student.
3. The paper must have been submitted to a peer-reviewed publication venue between 1 December 2025 and 1 December 2026 deadline.
4. Advisor/coauthor must provide a signed institutional-letterhead letter under one page confirming eligibility and primary responsibility for research and writing.
5. Candidate must be a member of the ASA Astrostatistics Interest Group (AIG).
6. Five PDFs are required: CV, signed letter, blinded full paper (maximum 30 pages, 11 pt, single-spaced, 1-inch margins), blinded summary (maximum 4 pages of text plus up to 4 pages for figures/tables/references), and the original unblinded submitted paper.

Deadline: 1 December 2026, 11:59 PM Pacific, which is 2 December 2026, 1:29 PM India Standard Time.

### Current eligibility status

| Criterion | Current evidence | Status |
|---|---|---|
| Full-time student on 1 Dec 2025 | Current context says early undergraduate in 2026, but does not establish status on the required date | Unverified; potentially a disqualifier |
| Principal contributor | User reports substantial contribution; AI assistance also reported | Must be truthfully verified by advisor/coauthor; do not overstate |
| Peer-reviewed venue submission in eligibility window | RAM&A abstract acceptance is known; no confirmed full-paper submission to a peer-reviewed venue in the required window is established here | Not established; likely major blocker |
| AIG membership | General ASA membership sponsorship is known; AIG membership specifically is not confirmed | Unverified |
| Advisor/coauthor letter | No completed qualifying letter established | Not ready |
| Five-PDF package | CV may exist, but blinded paper, summary and unblinded submitted version not verified | Not ready |

**Candid conclusion:** do not represent the user as eligible at present. Two potentially decisive conditions are unverified: full-time status on 1 December 2025 and submission of the paper to a peer-reviewed publication venue within the specified window. An accepted abstract or a preprint/GitHub upload should not be assumed to satisfy the peer-reviewed-paper-submission requirement. The organizer should answer these questions in writing before any claim of eligibility. The deadline is very close.

### Blinding rules to apply only after eligibility and manuscript content are confirmed

- Change the title substantially from the submitted/preprint title.
- Remove authors, affiliations, acknowledgements, and identifying URLs.
- Remove institution/group/software-download links; neutralize self-references.
- Keep citations to other researchers.
- Do not invent or falsify author contributions.
- Student contributions may be described in first person only if accurate.

## C. Practical readiness decision

- **FPC scientific manuscript:** not ready for final submission until proof, oracle data, reference audit, and reproducibility package are checked.
- **ASA AIG competition:** not submission-ready; eligibility is not established. The user should not submit a false advisor letter or claim peer-reviewed submission without documentary evidence.
- **RAM&A:** abstract acceptance is reported. Registration waiver remains pending, not approved. The official website shows registration pricing through 30 November; obtain written confirmation from the committee before paying or assuming the presenter slot is secure.
- **Repository:** this assessment and supporting addenda are documentation only. The current GitHub repository's main research code concerns a different dark-siren project; the FPC paper source files were not found in the inspected branch. Do not imply the FPC manuscript or its independent implementation is backed up there.

## D. Required evidence to close the assessment

1. Actual `paper.tex`, compiled `paper.pdf`, and bibliography.
2. Independent implementation source and exact 64-setting agreement report.
3. New oracle-check raw output and analysis script.
4. Full list of attempted fits, successful fits, and failure causes.
5. Exact reference list with dagger markers.
6. Evidence of student status on 1 December 2025.
7. Acknowledgement/receipt showing submission to a peer-reviewed venue within the eligibility window, if one exists.
8. Confirmation of AIG membership.
9. Truthful advisor/coauthor letter.

## Addendum — uploaded numerical output re-analysis (30 November 2026)

The full 496-row uploaded table was re-read. The earlier audit had mistakenly treated `or_fpc` as a ratio. The corrected interpretation is that `emp`, `or_fpc`, and `or_nofpc` are variance-scale columns; `or_nofpc/or_fpc` follows (M/(M-n)) to displayed precision. Design-matched empirical/oracle comparisons give:

| Design | n | Relative excess range across displayed settings |
|---|---:|---:|
| T1 fixed frame | 100 | 15.7%–55.3% |
| T1 fixed frame | 300 | 3.0%–12.1% |
| T1 fixed frame | 500 | 1.6%–7.0% |
| T2 regenerated frame | 100 | 16.8%–54.4% |
| T2 regenerated frame | 300 | 0.6%–15.8% |
| T2 regenerated frame | 500 | 2.9%–10.0% |

T1 uses `emp/or_fpc`; T2 uses `emp/or_nofpc`. The output has 30 T1 frame-level rows per setting and one T2 aggregate row with `n_ok=3000`. T2 Monte Carlo uncertainty cannot be recovered from the aggregate table. The generating script and exact definitions of all columns are still needed. Therefore the scientific readiness remains conditional, not final.

New archived artifacts:
- `data/fpc_uploaded_output_2026-11-30.tsv`
- `data/fpc_uploaded_output_corrected_summary_2026-11-30.csv`
- `scripts/summarize_fpc_uploaded_output.py`
- `docs/fpc_uploaded_output_corrected_analysis_2026-11-30.md`

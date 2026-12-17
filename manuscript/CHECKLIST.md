# USRESP compliance and readiness checklist (status 2026-12-16; paper NOT declared submission-ready)

## Satisfied (checked)
- Main text 13 pages including all tables/figures and references (limit 20 excluding references); every section and subsection headed; 11 pt, single spacing, 1-inch margins; PDF output.
- Separate title page with title and abstract only (139 words, limit 150); no author, sponsor or institution names in text; PDF author metadata empty; no repository URL.
- Results come from repository result files; numeric values in tables are generated from them (`make_figures_tables.py`); statements in the text were checked against the JSON results (widths, power, free-fraction ranges corrected after audit).
- Verified vs not-regenerated distinction stated (Table 1, Sec. 3.1, Limitations).
- Draft AI disclosure written (`AI_USE_DISCLOSURE_DRAFT.md`), clearly marked draft.

## Unresolved / needs the author
- Faculty sponsor name and email, submission time zone, exact deadline (17 Dec 2026 is as stated by the author; not in the rules text), eligibility and research dates: placeholders only, nothing invented.
- AI disclosure must be reviewed and completed by the author.
- Font: Liberation Sans used because Arial is not installed; figures use DejaVu Sans, and table digits use a math font. If the competition inspects fonts, rebuild with Arial.
- Literature: Gray 2020, Gair 2023, Kleijn–van der Vaart, Müller, Grünwald–van Ommen read in passages only; five other dark-siren papers only partly (marked "full-text verification pending"). Cook–Gelman–Rubin, Talts et al., Dawid references are from memory and not checked. Journal details for Gray and Gair unverified (arXiv cited). Novelty is not established.
- Regularity conditions for the asymptotic formula not checked; formula untested at 20% noise and tie case.
- Multi-event results only for truth 70, z_h=0.035, 5%/10% noise; single seed per cell for n>=5.
- Test suite: 1 failure (environment, see REPRODUCE.md).
- Independent full audit (second reader/agent) of the manuscript not yet done; the abstract's "essentially zero" and other claims should be re-read by the author.
- Blind-review check of PDF metadata/figure text by the author before upload.

---
## Update 2026-12-17 (after Experiments A-D; manuscript revised)
Main text now 16 pages including references (limit 20 excluding references). Title and abstract rewritten from the new findings (132 words).
New evidence (all single seed per cell, not independently re-implemented): A (bootstrap detection, 2,000 reps, B=200; truth 70, z_h=0.035), B (truths 60/80, z_h=0.025), C/D (prior-averaged coverage, priors [50,90] and [40,100]). Results in docs/usresp_exp_AB_results_2026-12-16.md and docs/usresp_exp_ACD_status_2026-12-16.md.
Corrections made: the earlier claim that prior-averaged checks look fine under omission was removed (they collapse too at 5-10% noise); oracle fixed-truth variation is a small-n boundary effect, with lowest binned values (0.87-0.89) at 20% noise, n=10 in the outermost bins.
Still unresolved: sponsor details, deadline/time zone, AI disclosure review, Arial font, Lilliefors and Bayarri-Berger not read (Lilliefors cited from a secondary source; Bayarri-Berger not cited), Cook/Talts/Dawid from memory, Gray/Gair journal details, five dark-siren papers only partly read, Frazier volume/pages from search record, full independent audit by a second reader NOT done, pytest not re-run after adding new files (no existing file changed; last run 655 passed/1 environment failure at ecb26088).

## Update 2026-12-17 (black-and-white restructure)
Manuscript restructured into the requested 10 sections; all figures regenerated in grayscale into `manuscript/figures_bw/` (originals untouched); title changed to the requested provisional title; abstract 120 words; main text 16 pages incl. references. Experiment A repeated with independent seeds at 5%/10% noise (results/expA_rep). Binomial counts and Wilson CIs in Table 8. NOT done from the latest brief: likelihood-ratio/posterior-predictive diagnostic (cost estimate given in chat), detection robustness across truths/f/z_h, faithful SafeBayes/Syring-Martin, full-text reading of the five dark-siren papers (abstract/keyword level only), second-reader audit. The source file "main 2.pdf" named in the brief was not supplied to me; the manuscript here is my own draft.

## FINAL SUBMISSION-READINESS AUDIT 2026-12-17 (colour figures; paper NOT declared submission-ready)

### Verified and complete
- All five figures inspected individually in colour. One defect found and fixed: legend/annotation overlap in the fixed-truth figure (redrawn as a copy in manuscript/figures/ by make_fig_fixedtruth.py; same data; historical figure untouched). Figures 2-5 clean.
- Full test suite (PYTHONPATH=src:.): 655 passed, 1 failed (test_prior_threshold_factorial manifest test; PackageNotFoundError because the package is not pip-installed; no test edited). Manuscript Sec. 6 states this.
- 148/148 numerical checks pass (manuscript/audit_numbers.py -> audit_numbers_output.txt): abstract, tables, results, conclusion, Wilson 95% CIs (scipy) and replicate counts recomputed from raw result files.
- Independent-seed replicate (seeds 9001-9004) is described as covering 5%/10% noise, truth 70, z_h=0.035 only; no robustness claim beyond what was run.
- Toy-model status: abstract and conclusion state results concern a toy model, not real GW bias.
- Blinding: no author/institution/sponsor/URL strings in PDF text; PDF author metadata empty. Title page = title + one-paragraph abstract (120 words, limit 150). Main report 17 pages including references (limit 20 excluding references). Sections and subsections headed; 11 pt; 1-inch margins.
- Draft AI disclosure exists, separate, marked draft (AI_USE_DISCLOSURE_DRAFT.md).

### Incomplete but non-critical
- Likelihood-ratio / posterior-predictive diagnostic not run (not approved).
- Detection power tested only at truth 70, f=0.30, z_h=0.035; no faithful SafeBayes/Syring-Martin implementation.
- Five dark-siren papers read at abstract/keyword level only; Gair AJ DOI, Frazier JRSS-B DOI, original Lilliefors paper unverified.
- Paired archive never supplied; assumptions/prior-support archives not seed-regenerated; new exp2 code not independently re-implemented; no second-reader audit.
- Liberation Sans used (Arial not installed); figure text in Liberation Sans/DejaVu.

### Submission-critical (author must supply or decide)
- Faculty sponsor name and email (form only), submission time zone, confirmed deadline (17 Dec 2026 is as stated by author; not in rules text), eligibility and research dates: placeholders, nothing invented.
- Review and finalise the AI-use disclosure with an accurate account of your own role.
- Re-typeset in Arial if the competition requires it.
- Your own full read-through before upload; I have not submitted anything.

## 2026-12-17 journal-style version
`journal.tex` (generated by `make_journal.py` from main.tex; main.tex untouched) gives an IEEE-style two-column layout modelled on the reference paper: large centred title, bold-italic abstract, Roman-numeral small-caps headings, "Fig."/"TABLE" captions. 13 pages including references; blinded; same text, numbers and colour figures. DEVIATION FROM SUPPLIED RULES: 10 pt Times-like (TeX Gyre Termes) two-column, not Arial 11/12 single column; use `main.pdf` if the portal enforces the rules strictly. The AI disclosure stays a separate marked draft; the shared winner papers' statements describe their own authors and must not be copied.

## 2026-12-17 freeze for USRESP (per author instruction)
No new experiments before submission; LR, posterior-predictive and calibration diagnostics, unknown noise, robustness, multiple hosts and selection effects are deferred to the post-submission programme (docs/usresp_development_plan_2026-12-17.md; each needs a spec, cost and approval first). Added Table "Reproduction status of each result group" to main.tex separating re-run, independently checked and not-reproduced results. Coverage formula remains labelled an application of existing theory, not a new result. 148/148 numeric checks pass; 0 overfull boxes; main 17 pp, journal version 13 pp.

## 2026-12-17 reproduction wording update (author-approved)
Updated: Table "Reproduction status" (rows Experiment A; B, C, D; caption), Section "Simulation validation and reproducibility" paragraph, Limitations item "Verification scope", REPRODUCE.md, AI disclosure draft (Addendum 2). Full 2,000-replicate reproduction of A NOT run (not approved). "main 2.pdf" not supplied: not read or edited. Outstanding: sponsor, time zone, research dates, AI statement final text, author read-through, Arial if enforced.

## 2026-12-17 final polishing pass
Final submission PDF: submission/USRESP_final_submission.pdf (title page + paper + AI statement). Changes: abstract rewritten (136 words), figure/ caption titles and complete captions for all five figures, four recent dark-siren references added and cited, bibliography bracket tags removed (limits moved into Limitations), duplicate label fixed, Arial-metric font, fixed-truth figure enlarged. Cited/listed references match; all labels resolve; 148/148 numeric checks pass. No results changed.

## 2026-12-17 strengthening pass (attachments main_4.pdf, USRESP_journal_style_report_4.pdf)
Both attachments are earlier versions of this same manuscript (journal_report_4 is byte-identical to the earlier journal PDF; main_4 predates the reproduction wording), so they contained nothing missing from the final. Additions from existing validated outputs only: Fig. 2 (prior-averaged vs fixed-truth coverage, from Exp A, C, D and exact_multi.json; manuscript/make_fig_priorvsfixed.py), Table I (related dark-siren work, from the literature matrix), one explanatory paragraph. No new simulation.

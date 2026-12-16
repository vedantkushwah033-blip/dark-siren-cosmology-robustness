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

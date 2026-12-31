# Final Publication Readiness Audit

Date: 2026-12-29.

## 1. Manuscript-bibliography-supplement agreement

- FINAL_REFERENCES.md (15 entries) reconciles with manuscript in-text citations.
- references.bib contains all 15 entries.
- Supplement consistent with manuscript.
- Numerical values agree across manuscript, supplement, and CSV results.

## 2. Equation, table, figure check

- 2 numbered equations in main.tex.
- 1 table in supplement (diagnostic tests).
- 3 figures generated (fig1_h0_decomposition, fig2_cluster_jackknife, fig3_bias_decomposition).
- Figures not yet inserted into LaTeX (no compiler to verify rendering).
- No equations or sections lost during conversion.

## 3. Citation check

- 15 bibliography entries, all verified. 12 with DOIs, 3 textbooks without DOIs (documented).
- No duplicates. No orphan citations.
- In-text uses author-year shorthand; LaTeX uses numbered keys.

## 4. PDF check

- FINAL_SUBMISSION_MANUSCRIPT.pdf: 5 pages, fpdf2-generated. Contains all 15 sections + references.
- NOT a LaTeX-compiled PDF (no compiler available).
- 3 figures generated but not in PDF.

## 5. Reproducibility check

- All scripts in publication package code/. Seeds documented. Data preserved. Hashes generated.
- Figure generation script: figure_generation/generate_figures.py.
- LaTeX README.md provides compilation instructions.

## 6. Reviewer status (truthful)

- Gmail: connected (2 accounts).
- Invitations drafted: 5. Sent: 0 (no sending tool available; author must send manually).
- Responses: 0. No external review conducted.
- No fabrication.

## 7. Author metadata

- Not included. Author must provide names, affiliations, emails, ORCID, contributions, declarations.

## 8. Journal compliance

- Primary target: MNRAS. Template not applied (standard article class).
- Journal requirements audit: JOURNAL_REQUIREMENTS_AUDIT.md.
- Submission checklist: JOURNAL_SUBMISSION_CHECKLIST.md.

## 9. Scientific integrity

- All central results traced to code and data (FINAL_SCIENTIFIC_INTEGRITY_AUDIT.md).
- H0 ~ 171 honestly labeled as exploratory, not validated measurement.
- Mathematical claims are standard results, not original theorems.
- Limitations explicitly documented.

## 10. Remaining blockers

1. No external human review (B-level).
2. LaTeX not compiled (no compiler).
3. Figures not inserted into manuscript.
4. Author metadata not included.
5. In-text citation format conversion needed.
6. Real-data analysis exploratory only.
7. Invitations not sent (author must send manually).

## 11. Verdict

B — READY AFTER EXTERNAL REVIEW. See FINAL_TASK_STATUS.md.
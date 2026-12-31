# LaTeX Conversion Audit

Date: 2026-12-29.

## Source files

- `latex/main.tex` — main manuscript (15 sections + abstract + references).
- `latex/references.bib` — 15 BibTeX entries.
- `latex/supplement.tex` — supplementary material (7 sections, 2 tables).
- `latex/README.md` — compilation instructions.

## Compilation status

No LaTeX compiler available in the execution environment (pdflatex, xelatex, lualatex, tectonic all not found). Source files are provided for compilation by the authors or in CI.

## Content preservation check

- All 15 sections present: Yes.
- All numerical results preserved (0.803, 0.711, 0.091, 0.230, 170.9, 65.7, 171.6, 0.73-1.09, 0.01-0.56, etc.): Yes.
- All equations preserved (2 numbered equations): Yes.
- All citations present (15): Yes.
- References bibliography: Yes (15 entries).
- Supplementary material: Yes (7 sections, 2 tables).
- No scientific content lost or changed: Yes.

## Known limitations

1. No figures included (none generated in any package).
2. In-text citations use \citep{} (natbib); journal style may need adjustment.
3. No journal-specific template applied (standard article class). MNRAS authors should use mnras.cls.
4. PDF generated with fpdf2, not from LaTeX source. Basic typesetting.

## Missing items for full compilation

- LaTeX distribution (TeX Live or MiKTeX).
- Journal template (e.g., mnras.cls) if targeting MNRAS.
- Figure files (none exist yet).

## Recommendation

Install TeX Live, then run: pdflatex main.tex; bibtex main; pdflatex main.tex; pdflatex main.tex. Inspect output page by page. Apply journal template before submission.
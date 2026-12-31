# LaTeX Compilation Report

Date: 2026-12-29.

## Compiler availability

No LaTeX compiler is available in this environment:
- pdflatex: not found.
- xelatex: not found.
- lualatex: not found.
- tectonic: not found.
- latexmk: not found.
- bibtex/biber: not found.

No package manager (apt, yum, pacman, brew, choco, winget) is available. No pip/uv/conda. Installation of a LaTeX distribution is not possible.

## Source files

- `latex/main.tex` (15 sections + abstract + references)
- `latex/references.bib` (15 entries)
- `latex/supplement.tex` (7 sections, 2 tables)
- `latex/README.md` (compilation instructions)

## Compilation result

FAILED — no compiler available. No PDF was produced from LaTeX source.

## What was done instead

- The manuscript PDF was generated with fpdf2 (5 pages, all sections + references).
- This PDF (`FINAL_SUBMISSION_MANUSCRIPT.pdf`) is NOT a LaTeX-compiled PDF.
- Three figures were generated with matplotlib from actual research data and saved in `figures/`.

## What the author must do

1. Install a LaTeX distribution (TeX Live or MiKTeX).
2. Run: `cd latex/ && pdflatex main.tex && bibtex main && pdflatex main.tex && pdflatex main.tex`
3. Run: `cd latex/ && pdflatex supplement.tex`
4. Inspect every page of both PDFs.
5. Apply journal template (e.g., mnras.cls) before submission.
6. Insert figures with captions and cross-references.

## Source integrity

The LaTeX source preserves all 15 sections, equations, numerical results, citations, references, and supplementary material. No scientific content was changed during conversion.
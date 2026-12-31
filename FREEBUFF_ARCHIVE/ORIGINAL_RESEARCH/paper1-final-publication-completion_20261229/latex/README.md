# LaTeX Compilation Instructions

## Requirements

- A LaTeX distribution (TeX Live, MiKTeX, or MacTeX) with pdflatex and bibtex.
- No LaTeX compiler is available in the current execution environment. The source files below must be compiled by the authors or in a CI environment.

## Files

- `main.tex` — main manuscript.
- `references.bib` — bibliography (15 entries).
- `supplement.tex` — supplementary material.

## Compilation (main manuscript)

```bash
cd latex/
pdflatex main.tex
bibtex main
pdflatex main.tex
pdflatex main.tex
```

Run pdflatex twice after bibtex to resolve cross-references and citation numbers.

## Compilation (supplementary material)

```bash
cd latex/
pdflatex supplement.tex
```

## Notes

- No journal-specific formatting is applied. The authors should apply the target journal's LaTeX class (e.g., mnras.cls for MNRAS) before submission.
- Equations are numbered sequentially. Citations use natbib author-year style via \bibliographystyle{plainnat}.
- The PDF generated in this package (FINAL_SUBMISSION_MANUSCRIPT.pdf) was produced with fpdf2 because no LaTeX compiler was available. It contains the same content but with basic typesetting.
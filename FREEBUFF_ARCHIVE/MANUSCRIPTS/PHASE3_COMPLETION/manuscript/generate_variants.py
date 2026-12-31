"""Generate MNRAS-class draft and blinded versions from the polished manuscript."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
s = open(os.path.join(HERE, "main_manuscript.tex"), encoding="utf-8").read()
BS = chr(92)

# MNRAS class variant
start = s.index(BS + "documentclass")
end = s.index(BS + "begin{document}")
preamble = (
    BS + "documentclass[fleqn,usenatbib]{mnras}\n"
    + BS + "let" + BS + "proof" + BS + "relax\n"
    + BS + "let" + BS + "endproof" + BS + "relax\n"
    + BS + "usepackage{amsmath,amssymb,amsthm}\n"
    + BS + "usepackage{graphicx}\n"
    + BS + "usepackage{booktabs}\n"
    + BS + "usepackage{hyperref}\n"
    + BS + "usepackage{xcolor}\n\n"
    + BS + "newtheorem{theorem}{Theorem}\n"
    + BS + "newtheorem*{corollary11}{Corollary 1.1}\n"
    + BS + "newtheorem*{proposition51}{Proposition 5.1}\n"
    + BS + "newtheorem*{proposition6}{Proposition 6}\n"
    + BS + "newcommand{" + BS + "Htrue}{H_0}\n"
    + BS + "newcommand{" + BS + "Hhat}{" + BS + "hat{H}}\n"
    + BS + "newcommand{" + BS + "qhat}{" + BS + "hat{q}}\n\n"
    + BS + "title[Finite Galaxy-Catalogue Uncertainty in Dark-Siren $H_0$ Inference]{Finite Galaxy-Catalogue Uncertainty and Catalogue-Selection Sensitivity in Dark-Siren $H_0$ Inference}\n"
    + BS + "author{Author names and affiliations to be completed by the authors}\n\n"
)
out = preamble + s[end:]
out = out.replace(BS + "date{December 31, 2026}\n", "")
for a, b in [("figure", "figure*"), ("table", "table*")]:
    out = out.replace(BS + "begin{" + a + "}[t]", BS + "begin{" + b + "}[t]")
    out = out.replace(BS + "end{" + a + "}", BS + "end{" + b + "}")
out = out.replace(BS + "begin{tabular}", BS + "resizebox{" + BS + "textwidth}{!}{" + BS + "begin{tabular}")
out = out.replace(BS + "end{tabular}", BS + "end{tabular}}")
open(os.path.join(HERE, "main_manuscript_mnras.tex"), "w", encoding="utf-8", newline="\n").write(out)

# Blinded article variant: anonymous author, no date, no identifying repo path
b = s.replace("\\author{Author names and affiliations to be completed by the authors}", "\\author{Anonymous}")
b = b.replace("\\date{December 31, 2026}", "\\date{}")
b = b.replace("The GW230529 posterior sample extract and SDSS DR18 catalogue extracts, with SHA-256 hashes, are in the preserved Phase 1 data provenance directory.",
              "The GW230529 posterior sample extract and SDSS DR18 catalogue extracts, with SHA-256 hashes, are available in the anonymized review repository.")
b = b.replace("All reproduction, simulation, attribution and completeness scripts are included in the Phase 1 and Phase 2 packages. The manuscript figures are generated from the recorded outputs.",
              "The anonymized review repository contains all scripts. Figures are generated from the recorded outputs.")
open(os.path.join(HERE, "main_manuscript_blinded.tex"), "w", encoding="utf-8", newline="\n").write(b)
print("generated mnras and blinded variants")

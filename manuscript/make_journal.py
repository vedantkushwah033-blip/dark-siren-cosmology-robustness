"""Builds journal.tex (IEEE-style two-column layout) from main.tex without altering main.tex. Usage: python3 make_journal.py [wide_label,...]"""
import re,sys
wide=set(sys.argv[1].split(',')) if len(sys.argv)>1 and sys.argv[1] else set()
s=open('main.tex').read()
body=s.split('\\begin{document}',1)[1]
abstract=re.search(r'\\textbf\{Abstract\.\} (.*?)\n\\end\{document\}',open('title_page.tex').read().replace('{\\onehalfspacing\\fontsize{12}{16}\\selectfont','').replace('\\par}',''),re.S)
tp=open('title_page.tex').read()
abs_txt=re.search(r'\\selectfont (When a galaxy.*?)\\par\}',tp,re.S).group(1)
pre=r'''% Journal-style (IEEE-like two-column) rendering of the USRESP manuscript. Blinded. Build: xelatex journal.tex (twice).
\documentclass[10pt,twocolumn]{article}
\usepackage[letterpaper,margin=1in,columnsep=0.25in]{geometry}
\usepackage{fontspec}\setmainfont{TeX Gyre Termes}
\usepackage{amsmath,amssymb,amsthm}\usepackage{unicode-math}\setmathfont{Latin Modern Math}
\usepackage{graphicx,booktabs,setspace,caption,enumitem,xcolor,microtype}
\usepackage[hidelinks]{hyperref}
\setlength{\parindent}{1.2em}\setlength{\parskip}{0pt}
\renewcommand\thesection{\Roman{section}}\renewcommand\thesubsection{\Alph{subsection}}
\makeatletter
\def\p@subsection{\thesection.}
\def\@seccntformat#1{\csname the#1\endcsname.\hspace{0.6em}}
\renewcommand\section{\@startsection{section}{1}{0pt}{2.2ex plus .4ex}{1.2ex}{\centering\normalfont\small\scshape}}
\renewcommand\subsection{\@startsection{subsection}{2}{0pt}{1.6ex plus .3ex}{0.8ex}{\normalfont\itshape}}
\renewcommand\refname{References}
\makeatother
\renewcommand\thetable{\Roman{table}}
\captionsetup{font=footnotesize}
\captionsetup[figure]{name=Fig.,labelsep=colon,justification=justified}
\captionsetup[table]{name=TABLE,labelsep=newline,justification=centering,textfont=sc,skip=4pt}
\setlist{nosep,leftmargin=1.2em}
\input{tables_auto.tex}\input{tables_auto2.tex}
\newtheorem{proposition}{Proposition}\theoremstyle{remark}\newtheorem{remark}{Remark}
\renewcommand{\arraystretch}{1.05}
\newcommand{\Hz}{H_0}\newcommand{\Hdag}{H_0^{\dagger}}\newcommand{\Hstar}{H_0^{*}}
\hypersetup{pdftitle={When Does a Dark-Siren Catalogue Omission Become Detectable?},pdfauthor={}}

\begin{document}
\twocolumn[\begin{center}
{\fontsize{24}{29}\selectfont When Does a Dark-Siren Catalogue Omission Become Detectable? A Simulation Study of Bayesian Coverage and Bootstrap Diagnostics\par}
\vspace{16pt}\end{center}]
\noindent\textbf{\textit{Abstract}---ABSTRACT}
\vspace{4pt}
'''.replace('ABSTRACT',abs_txt.strip())
# floats
def fig(m):
    blk=m.group(0)
    if 'fixedtruth' in blk:
        blk=blk.replace('\\begin{figure}[ht]','\\begin{figure*}[t]').replace('\\end{figure}','\\end{figure*}'); blk=re.sub(r'width=0\.\d+\\textwidth','width=0.55\\\\textwidth',blk); return blk
    if 'width=\\textwidth' in blk:
        blk=blk.replace('\\begin{figure}[ht]','\\begin{figure*}[t]').replace('\\end{figure}','\\end{figure*}')
    else:
        blk=blk.replace('\\begin{figure}[ht]','\\begin{figure}[t]')
        blk=re.sub(r'width=0\.\d+\\textwidth','width=\\\\columnwidth',blk)
    return blk
body=body.replace('\\begin{figure}[!ht]','\\begin{figure}[ht]')
body=re.sub(r'\\begin\{figure\}\[ht\].*?\\end\{figure\}',fig,body,flags=re.S)
def tab(m):
    blk=m.group(0); lab=re.search(r'\\label\{(tab:[^}]*)\}',blk)
    w=lab and lab.group(1) in wide
    blk=blk.replace('\\begin{table}[ht]','\\begin{table*}[t]' if w else '\\begin{table}[t]').replace('\\end{table}','\\end{table*}' if w else '\\end{table}')
    blk=blk.replace('\\small','\\footnotesize')
    return blk
body=re.sub(r'\\begin\{table\}\[ht\].*?\\end\{table\}',tab,body,flags=re.S)
body=body.replace('\\bibliographystyle{plain}','\\bibliographystyle{plain}')
def eq(m):
    blk=m.group(0)
    if re.search(r'\\label\{eq:(gen|pseudo|collapse)\}',blk):
        blk=blk.replace('\\begin{equation}','\\begin{equation}\\begin{gathered}',1).replace('\\qquad','\\\\',1)
        blk=re.sub(r',\\\\','\\\\',blk) if False else blk
        blk=blk.replace('\n\\label','\\end{gathered}\n\\label',1)
        blk=blk.replace('\\qquad','\\quad')
    return blk
body=re.sub(r'\\begin\{equation\}.*?\\end\{equation\}',eq,body,flags=re.S)
open('journal.tex','w').write(pre+body)

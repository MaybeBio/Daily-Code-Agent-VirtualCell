# Elsevier LaTeX (`elsarticle`) Compilation Guide — *Computer Methods and Programs in Biomedicine* (v2.4.5)

**Title:** A Deterministic Cluster-Level Abstention Layer for LLM-Based Single-Cell RNA-seq Annotation  
**Author:** Yingkun Huang (Wenzhou Medical University, Wenzhou, China, `HuangYingkun0822@wmu.edu.cn`)

## Included Files
- `manuscript_elsarticle.tex`: Official Elsevier review submission (`preprint,a4paper,12pt,number,sort&compress` with line numbers & Highlights; Structured Abstract <= 250 words, Main Body <= 3,500 words, Tables 1–3, Figures 1–4).
- `manuscript_elsarticle_twocol.tex`: Elsevier two-column proof (`final,5p,times,twocolumn`).
- `supplementary_elsarticle.tex`: Supplementary Methods S1–S5, Tables S1A–S12 (including Table S10D clustering-resolution sensitivity), and Figures S1–S4.
- `Highlights.txt`: Five CMPB highlights (all <= 85 characters).
- `references.bib`: Verified DOI BibTeX entries (`elsarticle-num`; 30 cited in Main Text, 1 in Supplement).
- `figures/`: Main figures `Fig1.png`–`Fig4.png`, supplementary figures `FigS1.png` and `FigS4.png`–`FigS6.png`, and `Graphical_Abstract_CMPB.png`. The supplement captions number these four figures S1–S4.

## Compile Locally or on Overleaf

Tectonic compiled the manuscript and supplementary sources from this ZIP.

- **Overleaf**: Upload `elsarticle_latex_submission_v2.4.5.zip` -> select `manuscript_elsarticle.tex` (or `manuscript_elsarticle_twocol.tex`) -> compile with `pdfLaTeX` or `XeLaTeX`.
- **Local TeX Live / MiKTeX**:
  ```bash
  pdflatex manuscript_elsarticle.tex && bibtex manuscript_elsarticle && pdflatex manuscript_elsarticle.tex && pdflatex manuscript_elsarticle.tex
  ```

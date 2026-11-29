# Elsevier LaTeX (`elsarticle`) Compilation Guide

**Author:** Yingkun Huang (Wenzhou Medical University, Wenzhou, China, `HuangYingkun0822@wmu.edu.cn`)

## Included Files
- `manuscript_elsarticle.tex`: Official Elsevier review submission (`preprint,12pt,number,sort&compress` with line numbers & Highlights).
- `manuscript_elsarticle_twocol.tex`: Official Elsevier published two-column journal proof (`final,5p,times,twocolumn`).
- `supplementary_elsarticle.tex`: Supplementary Methods S1–S4, Tables S1–S11, and Figures S1–S3.
- `references.bib`: 23 verified DOI BibTeX entries (`elsarticle-num`).
- `figures/`: 300-DPI PNGs (`Fig1.png`–`Fig7.png`, `FigS1.png`, `FigS2.png`, `FigS3A.png`, `FigS3B.png`).
- Pre-compiled PDFs generated locally via Tectonic (XeTeX + BibTeX): `manuscript_elsarticle.pdf`, `manuscript_elsarticle_twocol.pdf`, `supplementary_elsarticle.pdf`.

## Compile Locally or on Overleaf
- **Overleaf**: Upload `elsarticle_latex_submission_v2.3.2.zip` -> select `manuscript_elsarticle.tex` (or `manuscript_elsarticle_twocol.tex`) -> compile with `pdfLaTeX` or `XeLaTeX`.
- **Local TeX Live / MiKTeX**:
  ```bash
  pdflatex manuscript_elsarticle.tex && bibtex manuscript_elsarticle && pdflatex manuscript_elsarticle.tex && pdflatex manuscript_elsarticle.tex
  ```

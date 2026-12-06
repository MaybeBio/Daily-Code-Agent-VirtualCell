# Submission Package Guide (v2.4.1 — *Computer Methods and Programs in Biomedicine*)

**Manuscript Title:** A Deterministic Cluster-Level Abstention Layer for LLM-Based Single-Cell RNA-seq Annotation  
**Author:** Yingkun Huang  
**Affiliation:** Wenzhou Medical University, Wenzhou, China  
**Correspondence:** HuangYingkun0822@wmu.edu.cn  
**Counts:** Structured Abstract 242 words (CMPB limit <= 250); Main Body 3,387 words (Sections 1–5, excl. tables/captions/declarations/refs; CMPB limit <= 3,500); 3 Main Tables; 4 Main Figures + Graphical Abstract; 5 Highlights (all <= 85 characters); 12 Supplementary Tables (Tables S1A–S12); 6 Supplementary Figures (Figures S1–S6); 30 Verified DOI References  
**Software Package:** `scddx-guardrail` v2.4.1 (`pyproject.toml`; standalone CLI `tools/run_guardrail_standalone.py` v2.4.1 with `--features` three-way missing-gene attribution; frozen `tools/bio_tools.py` v2.2.1 SHA-256 prefix `de1d36e464971090`; 5/5 automated tests passing in `tests/test_standalone_cli.py`; bundled Seurat/Scanpy 4-cluster examples in `examples/minimal_seurat_scanpy_example/`)

All Elsevier LaTeX PDFs in this package are compiled directly from editable `elsarticle` LaTeX sources via **Tectonic (XeTeX + BibTeX)**, and all Word (`.docx`) submission files are generated reproducibly directly from the finalized `elsarticle` LaTeX sources via `scripts/41_build_cmpb_revised_word_package.py` to guarantee exact content parity.

## 1. Official Elsevier `elsarticle` LaTeX Package (*Computer Methods and Programs in Biomedicine*)
- **Review Submission PDF & Source** (single-column + line numbers + Highlights): `latex_elsarticle/manuscript_elsarticle.pdf` (`manuscript_elsarticle.tex`)
- **Two-Column Journal Proof PDF & Source** (`final,5p,times,twocolumn`): `latex_elsarticle/manuscript_elsarticle_twocol.pdf` (`manuscript_elsarticle_twocol.tex`)
- **Supplementary Materials PDF & Source** (Methods S1–S4, Tables S1A–S12, Figures S1–S6): `latex_elsarticle/supplementary_elsarticle.pdf` (`supplementary_elsarticle.tex`)
- **BibTeX**: `latex_elsarticle/references.bib` (30 cited entries in Main Text, 1 in Supplement)
- **Main Figures & Graphical Abstract (300-DPI PNG)**: `latex_elsarticle/figures/Fig1.png`–`Fig4.png`, `Graphical_Abstract_CMPB.png`
- **Supplementary Figures (300-DPI PNG)**: `latex_elsarticle/figures/FigS1.png`–`FigS6.png`

## 2. Synchronized Elsevier CMPB Word (`.docx`) & Revision Package (`word_elsevier/`)
- `word_elsevier/Manuscript_CMPB.docx` (exact parity with `manuscript_elsarticle.tex`: Title, 242-word Structured Abstract, Keywords, Sections 1–5 [3,387 words], Tables 1–3, Declarations/Availability, embedded Figures 1–4, 30 Vancouver numbered references)
- `word_elsevier/Supplementary_Materials_CMPB.docx` (exact parity with `supplementary_elsarticle.tex`: Methods S1–S4, Tables S1A–S12, embedded Figures S1–S6, Reference)
- `word_elsevier/Title_Page.docx` (revised title, updated counts, author/affiliation/CRediT/declarations)
- `word_elsevier/Highlights.docx` (5 revised CMPB highlights, all <= 85 characters)
- `word_elsevier/Graphical_Abstract_CMPB.png` (synchronized with `latex_elsarticle/figures/Graphical_Abstract_CMPB.png`)
- `word_elsevier/Cover_Letter_CMPB.docx` & `Cover_Letter_CMPB.md` (revised title, honest abstention-layer positioning, CMPB compliance, preprint disclosure note)
- `word_elsevier/Response_to_Reviewer_CMPB.docx` & `Response_to_Reviewer_CMPB.md` (complete point-by-point response addressing Major Comments 1–5, numerical/figure/denominator fixes, and CMPB restructuring)
- `word_elsevier/Declaration_of_Interest_Statement.docx` (updated manuscript title, disclosures preserved)
- `word_elsevier/Ethics_Statement.docx` (updated manuscript title, disclosures preserved)
- `word_elsevier/Generative_AI_Declaration.docx` (updated manuscript title, disclosures preserved)

## 3. Reproducibility & Verification Commands
- **Rebuild Word package:** `python scripts/41_build_cmpb_revised_word_package.py`
- **Run CLI verification suite (5/5 tests):** `python -m unittest discover -s tests -p "test_standalone_cli.py" -v`

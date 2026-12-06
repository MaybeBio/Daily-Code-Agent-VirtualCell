# PaperOrchestra Bundle — Peripheral Nerve Repair CellGemma Study

This directory contains **both** a complete, submission-ready LaTeX manuscript (`manuscript/main.tex`) **and** a drop-in `--raw_materials_dir` formatted for Google Research's [PaperOrchestra](https://github.com/google-research/paper-orchestra) multi-agent paper-writing pipeline.

## Directory Structure

```text
paper_orchestra_bundle/
├── figures/
│   ├── fig1_methodology_workflow.png              # Venice nano-banana-pro (2K 16:9) — Methodology overview
│   ├── fig2_cellular_mechanisms.png               # Venice nano-banana-pro (2K 16:9) — Phase 1 vs Phase 2 cellular mechanisms
│   ├── fig3_crispra_pareto_migration_myelination.png  # 300-DPI Matplotlib — Arm 1 CRISPRa Pareto, P(success), synergy & effector heatmap
│   ├── fig4_crispri_cytokine_validation.png       # 300-DPI Matplotlib — HPA Schwann baseline, Arm 2 CRISPRi, Arm 3A/3B cytokines
│   ├── fig5_small_molecule_pathways.png           # 300-DPI Matplotlib — Arm 4 SMILES drug screen & Enrichr GO/Reactome enrichment
│   └── fig6_sequential_conduit_design.png         # Venice nano-banana-pro (2K 16:9) — Two-stage sequential conduit blueprint
├── manuscript/
│   ├── main.tex                                   # Full submission-ready LaTeX manuscript integrating all 6 figures & 3 tables
│   └── references.bib                             # 69 verified BibTeX citations (exact PMIDs/DOIs incl. all Mukhatyar papers)
└── raw_materials/                                 # Drop-in --raw_materials_dir for PaperOrchestra CLI
    ├── idea_and_hypothesis.md                     # Scientific framing, historical context & pre-registered 4-arm/5-axis design
    ├── experimental_logs.md                       # Complete quantitative results from 900 virtual cells + Enrichr + diagnostics
    ├── literature_synthesis.md                    # PubMed synthesis across 63 PubMed articles + 6 core citations
    └── references.bib                             # Matching verified BibTeX library
```

## Compiling the LaTeX Manuscript Locally (or Overleaf)
Upload `manuscript/main.tex`, `manuscript/references.bib`, and the `figures/` folder to Overleaf (or run locally with TeX Live / MiKTeX):
```bash
cd manuscript
pdflatex main.tex
bibtex main
pdflatex main.tex
pdflatex main.tex
```

## Running Through Google Research's PaperOrchestra CLI (Optional Re-Formatting)
To re-render this study into any target conference/journal template using [PaperOrchestra](https://github.com/google-research/paper-orchestra):
```bash
python paper_writing_cli.py \
  --raw_materials_dir ./paper_orchestra_bundle/raw_materials/ \
  --latex_template_dir /path/to/your_target_template/ \
  --output_dir ./paper_orchestra_output/ \
  --use_plotting false
```
*(Set `--use_plotting false` if keeping our verified 300-DPI figures and Venice cellular schematics from `figures/`.)*

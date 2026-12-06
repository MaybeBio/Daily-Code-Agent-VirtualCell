# Single-Cell Foundation Modeling for Human Myelin Regeneration, Sterol Enzyme Selectivity, and Clemastine-Associated Pyroptosis Deconvolution

**Author:** Garrett M. Gloeb, University of Nebraska Medical Center, Omaha, NE, USA  
**Foundation Model:** [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) (Apache 2.0, Gemma 4 E4B)

## Overview

This repository contains reproducible scripts, preprocessed human demyelination and multiple sclerosis transcriptomic cohorts (`GSE297672`, `GSE268150`, `GSE330029`, `GSE298674`), PubChem/RDKit-audited compound descriptors, 76 local Apple Silicon (`arm64` MPS) `CellGemma` single-cell inferences, three-target `AutoDock Vina v1.2.7` docking across human EBP (`PDB 6OHT`), M1 muscarinic receptor (`PDB 5CXV`), and CYP51A1 (`PDB 3LD6`), statistical post-analysis tables, publication figures, and the compiled LaTeX manuscript.

## Pipeline (`scripts/`)

1. `scripts/prepare_geo_myelin.py` — Downloads and preprocesses human myelinated brain organoids (`GSE297672`), TRAP-MS clemastine+ATP myeloid pyroptosis (`GSE268150`), human iPSC-derived healthy/RRMS/SPMS OPCs (`GSE330029`), and reactive astrocytes (`GSE298674`).
2. `scripts/build_myelin_library.py` — Resolves and audits the 24-compound remyelination & pyroptosis-buffer library (`data/myelin_drug_library.csv`).
3. `scripts/run_myelin_regeneration.py` — Executes 76 deterministic `CellGemma` inferences across human RRMS/SPMS/healthy OPCs, demyelinated organoids, ATP-primed myeloid macrophages, reactive astrocytes, 12 CRISPR knockdowns, and 10 rescue combinations (`results/myelin_lfc_cache/*.npz` referencing `results/decoder_genes.npz` via `scripts/cache_utils.py`).
4. `scripts/myelin_post_analysis.py` — Computes 6 transcriptional modules, 1,000-permutation empirical GEO benchmarks (`results/myelin_empirical_benchmark.csv`), 18,127-gene CRISPR knockdown phenocopy correlations (`results/myelin_crispr_phenocopy.csv`), multi-context replicates and combination pyroptosis rescues (`results/myelin_combos_and_replicates.csv`), and three-target docking integration (`results/myelin_scorecard.csv`).
5. `scripts/plot_myelin_figures.py` — Generates `manuscript/figures/mr_fig1` through `mr_fig4` (300 DPI PNG and vector PDF).

## Manuscript (`manuscript/`)

- [manuscript/myelin_regeneration_cellgemma.pdf](https://github.com/GMGloeb/myelin-regeneration-cellgemma/blob/HEAD/manuscript/myelin_regeneration_cellgemma.pdf)
- [manuscript/myelin_regeneration_cellgemma.tex](https://github.com/GMGloeb/myelin-regeneration-cellgemma/blob/HEAD/manuscript/myelin_regeneration_cellgemma.tex)
- [manuscript/myelin_references.bib](https://github.com/GMGloeb/myelin-regeneration-cellgemma/blob/HEAD/manuscript/myelin_references.bib)

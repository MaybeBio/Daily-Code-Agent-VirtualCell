# SGLT2 Inhibition, Pharmacological Ketosis, and Anti-Warburg Reprogramming in Cancer (`CellGemma`)

**Author:** Garrett M. Gloeb, University of Nebraska Medical Center, Omaha, NE, USA  
**Foundation Model:** [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) (Apache 2.0, Gemma 4 E4B)

## Overview

This repository houses the complete computational workflow, empirical human cancer transcriptomic cohorts, PubChem/RDKit-audited compound library, 76 local Apple Silicon (`arm64` MPS) single-cell foundation model predictions, pH 7.4 3D `AutoDock Vina v1.2.7` human SGLT2 (`PDB 8HDH`) docking structures, statistical post-analysis, publication figures, and compiled LaTeX manuscript investigating pharmacological ketosis induction and SGLT2 inhibition across human cancer cell lines (`A549` NSCLC, `K562` leukemia, `PC3` & `C4-2` prostate cancer) versus non-malignant primary human dermal fibroblasts.

## Reproducibility Pipeline (`scripts/`)

1. `scripts/study5_prepare_cohorts.py` — Downloads and preprocesses empirical human RNA-seq DE benchmarks (`GSE239495` A549 + canagliflozin, `GSE239688` PC3 & 22RV1 + canagliflozin, `GSE269208` C4-2 + $\beta$-hydroxybutyrate, `GSE270919` Jurkat `shBDH1`).
2. `scripts/study5_build_library.py` — Resolves and audits the 24-compound, 6-class metabolic perturbation library (`data/study5_ketosis_cancer_library.csv`, 0 PAINS alerts).
3. `scripts/run_study5_ketosis_cancer.py` — Executes all 76 local `CellGemma` MPS inferences across single-agent screening (`A549`), $n=4$ single-cell replicates, 12 metabolic CRISPR knockdowns, 4 cross-lineage/healthy contexts (`K562`, `PC3`, `C4-2`, `WT_Fibro_Healthy`), and 4 pairwise combinations (`results/study5_lfc_cache/*.npz` referencing `results/decoder_genes.npz` via `scripts/cache_utils.py`).
4. `scripts/study5_post_analysis.py` — Computes 1,000-permutation empirical GEO concordances (`results/study5_empirical_benchmark.csv`), 18,127-gene CRISPR knockdown phenocopy correlations (`results/study5_crispr_phenocopy.csv`), replicate statistics and combination analysis (`results/study5_replicates_and_combos.csv`), cross-lineage selectivity (`results/study5_cross_lineage_matrix.csv`), and native `PDB 8HDH` (`L3R`) redocking validation alongside `study5_scorecard.csv`.
5. `scripts/plot_study5_figures.py` — Generates `manuscript/figures/s5_fig1` through `s5_fig4` (300 DPI PNG and vector PDF).

## Manuscript (`manuscript/`)

- [manuscript/study5_ketosis_sglt2_cancer.pdf](https://github.com/GMGloeb/ketosis-sglt2-cancer/blob/HEAD/manuscript/study5_ketosis_sglt2_cancer.pdf)
- [manuscript/study5_ketosis_sglt2_cancer.tex](https://github.com/GMGloeb/ketosis-sglt2-cancer/blob/HEAD/manuscript/study5_ketosis_sglt2_cancer.tex)
- [manuscript/study5_references.bib](https://github.com/GMGloeb/ketosis-sglt2-cancer/blob/HEAD/manuscript/study5_references.bib)

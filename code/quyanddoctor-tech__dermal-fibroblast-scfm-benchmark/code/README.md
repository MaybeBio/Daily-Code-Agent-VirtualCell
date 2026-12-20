# Fine-Grained Dermal Fibroblast Annotation Benchmark — unified 11-method reanalysis

This repository accompanies:

> **Lightweight Classical Models Remain Competitive With Single-Cell Foundation Models for Fine-Grained Dermal Fibroblast Annotation**  
> Yan Qu, Xinyao Chen, Yuyang Du, Jiapeng Li, and Sai Luo  
> Department of Plastic and Reconstructive Surgery, The First Affiliated Hospital of Harbin Medical University, Harbin 150001, China

**Updated 2026-12-18.** The primary benchmark now compares **11 methods** on two donor-level cohorts.

## 1. Study profile

| Cohort | GEO accession | Tissue / platform | Donors | Cells | Subtypes | CV |
|---|---|---|---:|---:|---:|---|
| Primary | GSE163973 | Keloid / normal scar, 10x Genomics 3' | 6 (3 KF / 3 NF) | 11,915 (8-subtype); 13,477 in 13-cluster supplementary task | 8 (13 supplementary) | 6-fold leave-one-donor-out |
| External | GSE195452 | SSc / healthy control forearm CD90+ fibroblasts, MARS-seq | 141 (88 SSc / 53 HC) | 48,932 | 10 | 5-fold donor-stratified CV |

All feature selection, normalization, scaling, dimensionality reduction and classifier fitting was done inside each training fold. Inference is donor-level.

**Eleven methods**

- Classical / simple baselines: PCA50+LR, HVG2000+MLP(256), CellTypist (majority_voting=False), scVI+LR
- Five frozen foundation-model configurations from four model families: Geneformer V2-104M, TranscriptFormer-Sapiens, UCE 33L, scGPT whole-human and scGPT continual-pretrained
- Fine-tuned: Geneformer V2-FT and scGPT-FT (top four Transformer layers in the main benchmark)

Supplementary analyses: a three-seed donor-by-cell-budget grid (training donors n = 6, 15, 40, 100 × cells per class per donor k = 8, 32, 128, all; 15 paired folds per setting) and a 60-fold four-corner fine-tuning experiment (top two Transformer layers).

## 2. Main results (unified ledger; 4-decimal display)

| Dataset | Best overall / reference | Best frozen | TF-Sapiens | Geneformer V2 frozen |
|---|---|---:|---:|---:|
| GSE163973 (macro-F1) | HVG2000+MLP 0.7556; PCA50+LR 0.7456 | TF-Sapiens 0.7276 | 0.7276 | 0.7231 |
| GSE163973 (BA) | scVI+LR 0.7953; PCA50+LR 0.7904 | Geneformer V2 0.7432 | 0.7375 | 0.7432 |
| GSE195452 (macro-F1) | Geneformer V2-FT 0.7747; PCA50+LR 0.7542 | TranscriptFormer-Sapiens 0.7455 | 0.7455 | 0.7177 |
| GSE195452 (BA) | PCA50+LR 0.8145; scVI+LR 0.8066 | TranscriptFormer-Sapiens 0.7671 | 0.7671 | 0.7533 |

- None of the five frozen configurations exceeded PCA50+LR in either full cohort, on macro-F1 or balanced accuracy.
- In the grid, positive effects after within-model Holm correction were limited to six donors: TranscriptFormer-Sapiens at 8 or 32 cells per class and Geneformer V2 at 8. Under a global 80-test Holm correction only the two (6,8) results survived. From 15 donors onward all five frozen configurations trailed PCA50+LR on macro-F1.
- Fine-tuned Geneformer V2 crossed PCA50+LR only at 100 training donors with all cells (macro-F1 0.7766 vs 0.7525; paired ΔF1 +0.0237, 15/15 folds, Holm p=2.44e-4) and remained below on balanced accuracy (0.7959 vs 0.8133; ΔBA −0.0180; Holm p=9.16e-4).
- Paired 141-donor fine-tuned Geneformer V2 vs PCA50+LR: mean ΔF1 +0.0208 [0.0109, 0.0311]; raw p=1.54e-5, Holm p=6.16e-5; ΔBA −0.0119, Holm p=0.159.

Full values, confidence intervals and adjustments are in results/unified_11methods/ (table1_gse163973_unified.csv, table2_gse195452_unified.csv, table_2d_grid_unified_stats.csv, supp_table_ft_corners_summary.csv, supp_table_ft_corners_60folds.csv). See NUMERIC_AUDIT_FINAL_2026-12-18.md for the 36-check audit (0 conflicts).

## 3. Layout of the 11-method update

- scripts/unified_11methods/
  - eval_paperA_frozen_main.py — per-cell-level logistic probe for frozen embeddings (seed folds; 5 configs × 2 cohorts)
  - exp_2d_scarcity.py — donor-by-cell-budget grid (classical and frozen)
  - extract_tf_sapiens_autodl.py, extract_uce_autodl.py — extraction of the two new frozen FM embeddings on AutoDL
  - exp_ft_corners.py, run_autodl_ft_100all.sh — fine-tuning four-corner grid (60 folds)
  - compute_paperA_unified_stats.py — unifies point estimates, bootstrap CIs, donor-level paired Wilcoxon, Holm/BH, tables
  - plot_paperA_figs_11methods.py — Fig. 1 and Fig. 2 (11 methods)
  - plot_paperA_three_regime.py — Fig. 3 three-regime crossover and supplementary Fig. S2
  - compute_paperA_unified_oof.py — optional CPU-only OOF replay entry point (not needed for the published ledger; see note below)
- results/unified_11methods/ — final CSVs, LaTeX source, figures and audit
  - table1_gse163973_unified.csv/.tex — main Table I
  - table2_gse195452_unified.csv/.tex — main Table II
  - table_2d_grid_unified_stats.csv — 80 model×setting tests
  - supp_table_ft_corners_summary.csv / supp_table_ft_corners_60folds.csv — fine-tuning corners
  - supplementary/ — final supplementary LaTeX source and S4/S5 tables
  - figs/ — final vector figure PDFs and PNG previews
  - SHA256SUMS.txt — checksums for the new results and scripts
- Existing directories (splits/, older scripts/cloud_v1...cloud_v3, results summary) remain for the original nine-method release. The previous README is preserved at docs/legacy/README_2026-12-06_9methods.md.

## 4. What changed from the 9-method release

1. Added TranscriptFormer-Sapiens and UCE 33L frozen embeddings and linear probes; re-ran/anchored all five frozen FMs in one sklearn protocol.
2. Added a 3-seed donor×cell grid on GSE195452 (16 settings per model; 5 frozen FMs) and a 60-fold Geneformer V2 fine-tuning four-corner experiment.
3. Added unified inference: 1,000-replicate cell bootstrap where cell OOF exists; donor-level paired Wilcoxon with Holm and BH; global-80 Holm sensitivity; all CSV/LaTeX tables rebuilt.
4. Fixed the former dual-environment 0.7250 vs 0.7231 discrepancy by anchoring all frozen-FM point estimates to the single AutoDL Linux run. The difference is a numerical solver effect (|Δ|≤0.0019 in GSE163973; ≤0.0006 in GSE195452).
5. Rebuilt the final 11-method figures. Fig. 1 and Fig. 2 show all 11 methods; Fig. 2C shows the nine methods with exported cell-level OOF predictions. Fig. 3 shows the unified three-regime crossover.

## 5. Reproducing the unified outputs

The raw GEO data, pretrained weights, extracted embeddings and per-cell OOF arrays are not redistributed in this repository (the .gitignore excludes them). To replay, start from the original project layout used by the scripts (bioinfo/geo/..., new_plan/..., paperA_results_extracted/project/new_plan/..., and new_plan/out_paperA_main results as present in the archived AutoDL run). In the script copies here, set ROOT at the top of compute_paperA_unified_stats.py, plot_paperA_figs_11methods.py and plot_paperA_three_regime.py to your local project path.

~~~bash
# extraction of the two new frozen models (example: GSE163973; repeat for GSE195452)
python new_plan/extract_tf_sapiens_autodl.py --h5ad bioinfo/geo/fib_h5ad/fib.h5ad --checkpoint-dir checkpoints/tf_sapiens --out bioinfo/geo/fib_h5ad/emb_tf_sapiens.npy --batch-size 16
python new_plan/extract_uce_autodl.py --h5ad bioinfo/geo/fib_h5ad/fib.h5ad --uce-repo UCE --out bioinfo/geo/fib_h5ad/emb_uce.npy --batch-size 32

# frozen linear probe (one example; run for each of 5 configurations and both datasets)
python new_plan/eval_paperA_frozen_main.py --dataset gse163973 --embedding-npy new_plan/out_paperA_main/emb_tf_sapiens_gse163973.npy --method-name TF_Sapiens --out new_plan/out_paperA_main/gse163973_TF_Sapiens

# 2D donor-by-cell grid (example; use --methods classical without embedding args for the paired baseline)
python new_plan/exp_2d_scarcity.py --h5ad bioinfo/geo/gse195452/gse195452_fib_raw.h5ad --splits bioinfo/geo/gse195452/splits_gse195452_5fold.json --out new_plan/out_paperA_2d/TF_Sapiens --methods frozen --embedding-npy new_plan/out_paperA_main/emb_tf_sapiens_gse195452.npy --n-list 6,15,40,100 --cells-list 8,32,128,all --seeds 42,2026,2027 --save-oof

# 60-fold Geneformer V2 fine-tuning corners (remaining folds for (100,all); resume from existing 45 folds)
bash new_plan/run_autodl_ft_100all.sh

# unified statistics, tables and figures
python new_plan/compute_paperA_unified_stats.py
python new_plan/plot_paperA_three_regime.py
python new_plan/plot_paperA_figs_11methods.py

# checksum verification (Linux/macOS; Windows use Get-FileHash)
cd results/unified_11methods && sha256sum -c SHA256SUMS.txt
~~~

**Note on compute_paperA_unified_oof.py.** This optional script was written for a CPU-only replay that would export per-cell OOF predictions; it was not needed because the unified ledger uses the archived AutoDL outputs and donor-level tests. It is included as a reproducibility utility only. TF-Sapiens and UCE 33L have no exported cell-level OOF; their cell-level CIs and 141-donor tests are therefore n.a. and their evidence is donor-level and grid-based, as documented in the manuscript and supplementary files.

## 6. Environment

Primary unified analyses: Python 3.12.10, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, scikit-learn 1.9.1, anndata 0.13.4; AutoDL extraction/evaluation: Linux, PyTorch 2.5.1+cu124, RTX 4090D. See the manuscript and Supplementary Methods for full environment and seed details (seed 2026 for bootstrap/Holm ledger).

## 7. License & contact

- Code license: MIT (see LICENSE).
- Raw datasets: subject to GEO/journal terms (GSE163973, GSE195452).
- Contact: Sai Luo, luosai7766@163.com, Department of Plastic and Reconstructive Surgery, The First Affiliated Hospital of Harbin Medical University, Harbin 150001, China.

# Investigation and Interactive Evaluation of Representation Learning Methods for Single-Cell RNA Sequencing Data

**Yıldız Technical University — Department of Computer Engineering (`BLM9000` Graduation Thesis)**  
**Authors:** Mehmet Çelebi (`23011020`), Mustafa Dane (`23011063`)  
**Advisor:** Research Asst. Dr. Sultan Sevgi Turgut Ögme

- **Final Graduation Thesis (PDF):** [`report/Graduation_Thesis.pdf`](https://github.com/Celebimehmet34/BitirmeProje/blob/HEAD/report/Graduation_Thesis.pdf)
- **Project Demonstration Video:** https://youtu.be/1Drkt1jnyzo

---

## Overview

Single-cell RNA sequencing (scRNA-seq) matrices are sparse (>90% zeros), high-dimensional (~15,000–30,000+ genes), and affected by donor and platform shifts. This project provides:

1. **A strictly leak-free 6 × 14 benchmark** evaluating **7 pretrained single-cell foundation models** (`scGPT`, `Geneformer V2 104M`, `Geneformer V1 10M`, `scFoundation`, `scBERT` with 3 pooling strategies, `GenePT`, `CellPLM 85M`) against **5 classical and generative baselines** (`Raw Counts`, `Log1p + SVD (50D)`, `HVG + PCA (50D)`, `Autoencoder (64D)`, inductive `scVI (30D)`).
2. **Six human benchmark cohorts** spanning 2,000 to 65,877 cells (`Kang PBMC`, `Human Pancreas`, `Human Lung`, `Tabula Sapiens Liver`, `scIB Human Immune`, and full `PBMC 68k`).
3. **Downstream & robustness studies:**
   - Leave-One-Group-Out (LOGO) and 5-fold stratified evaluation across 4 identical probes (`kNN-5`, `LogReg`, `SVM-RBF`, `MLP`) on Macro-F1 and Macro OvR ROC-AUC.
   - Systematic **Harmony** batch-correction impact & **scIB** integration diagnostics (`AvgBIO`, `AvgBatch`, `Overall`).
   - **Four representation fusion strategies** (Concatenation, Probability-Averaging Late Fusion, Equal-Weight `1/M`, and **Learnable Softmax-Weighted Fusion**).
   - **Parameter-efficient LOGO LoRA fine-tuning** (`<1%` trainable weights, `0.38–3.65 GB` peak VRAM) on `Geneformer V1`, `Geneformer V2`, and `CellPLM`.
   - **Statistical & geometric audits:** 6-cohort × 12-model **Friedman–Nemenyi** tests with Critical Difference diagrams, pairwise **Holm–Bonferroni McNemar** tests, and **Linear CKA** representation similarity.
4. **A 14-module local interactive web platform** (`webapp/`) allowing researchers to explore all precomputed results or upload custom `.h5ad` datasets and freely choose models, classifiers, fusion strategies, and metrics with zero coding.

---

## Key Benchmark Highlights

| Cohort | Evaluation Protocol | Log1p + SVD (50D) | Best Zero-Shot FM | Best Fusion / LoRA |
|---|---|---:|---:|---:|
| **Kang PBMC** (2,000 cells, 8 donors) | LOGO CV | 0.9404 | **0.9418** (Geneformer V2) | **0.9450** (Learnable Fusion) |
| **Human Lung** (2,000 cells, 12 donors, 0.8% rare) | LOGO CV | 0.7675 | **0.8588** (scGPT) | **0.9011** (Learnable Fusion) / **0.8740** (V2 LoRA) |
| **Human Pancreas** (2,000 cells, 9 technologies) | LOGO CV | **0.9524** | 0.9198 (scFoundation) | **0.9585** (Geneformer V2 LoRA, `<1%` weights) |
| **Tabula Sapiens Liver** (2,000 cells, 3 batches) | LOGO CV | 0.4633 | **0.6219** (scFoundation) | — |
| **scIB Human Immune** (2,000 cells, 10 batches) | LOGO CV | 0.8281 | **0.8408** (scFoundation, AUC 0.9861) | — |
| **PBMC 68k** (65,877 cells, 11 classes) | 5-Fold Stratified | 0.4400 | **0.5005** (GF V2) / **0.4987** (CellPLM, AUC 0.8924) | — |

- **Harmony trade-off:** Strongly improves severe cross-platform shifts (`Human Pancreas`: `+0.193` scIB on Log1p+SVD, `+0.069` F1 on CellPLM), yet over-corrects milder/unbalanced donor cohorts (`Kang PBMC`: `-0.027` to `-0.054` F1; `TS Liver`: scIB drops on 12/14 variants).
- **Scale gap compression via LoRA:** Updating `0.57%–0.98%` of weights cuts the Geneformer V1–V2 Macro-F1 gap by **75%** on Pancreas (`0.6321 → 0.8989` for V1; `0.8681 → 0.9585` for V2) and **63%** on Kang PBMC.
- **Statistical significance:** Friedman–Nemenyi across 6 cohorts × 12 models yields $\chi^2 = 43.75$ ($p = 8.0 \times 10^{-6}$, $\text{CD} = 6.80$); Holm–Bonferroni McNemar identifies `65/91–86/91` significant pairs on core cohorts.

---

## Quick Start — Local Interactive Web Application

Precomputed benchmark datasets (`data/`), extracted cell embeddings (`work/*_embeddings.h5ad`), out-of-fold probabilities (`work/*_oof_probs.npz`), and LoRA fine-tuning results (`work/finetuning/`) are included so you can inspect all findings immediately after cloning:

```bash
pip install -r webapp/requirements.txt
python webapp/run.py
```

Then open **http://127.0.0.1:8000** in your browser. See [`webapp/README.md`](https://github.com/Celebimehmet34/BitirmeProje/blob/HEAD/webapp/README.md) for setup details and optional foundation-model inference environments.

---

## Repository Structure

```text
.
├── report/
│   └── Graduation_Thesis.pdf          # Final compiled graduation thesis
├── webapp/                            # 14-module FastAPI + Chart.js interactive platform
│   ├── backend/                       # Pipeline runner, analyses, model wrappers, API
│   ├── static/                        # Dark/light theme frontend & interactive charts
│   ├── requirements.txt
│   └── run.py                         # Launch script (http://127.0.0.1:8000)
├── data/                              # 6 ready-to-use benchmark .h5ad cohorts & data/README.md
└── work/                              # Benchmark pipeline, precomputed embeddings & results
    ├── evaluate_benchmark.py          # Leak-free LOGO / 5-fold supervised & scIB evaluation
    ├── run_harmony_study.py           # Systematic before/after Harmony diagnostics
    ├── run_novel_analyses.py          # 4-strategy fusion, few-shot stress test & IFN-β shift
    ├── run_finetuning.py              # Pure-PyTorch leak-free LOGO LoRA fine-tuning
    ├── stat_significance.py           # McNemar & Friedman–Nemenyi + vector CD diagrams
    ├── rep_similarity.py              # Linear CKA & k-NN Jaccard representation similarity
    ├── extract_extended_all_models.py # Unified extractor for extended & 68k cohorts
    ├── run_*_local.py                 # Model-specific native input & extraction scripts
    ├── finetuning/                    # Precomputed LOGO LoRA results & OOF probabilities
    ├── figures/                       # Generated PDF/PNG benchmark figures
    ├── *_embeddings.h5ad              # Precomputed cell embeddings (ready for instant use)
    └── *_results.json / *_summary.csv # Complete numerical benchmark tables
```

*(Large raw datasets, pretrained model checkpoints, and >50 MB `PBMC 68k` full-atlas embedding files are excluded via `.gitignore`; download sources are documented in [`data/README.md`](https://github.com/Celebimehmet34/BitirmeProje/blob/HEAD/data/README.md).)*

---

## Reproducing Core Evaluations

```bash
# Leak-free supervised + scIB benchmark (uses precomputed embeddings)
python work/evaluate_benchmark.py --input data/kang_benchmark_2000.h5ad --tag kang_2000 --label-key cell_type --batch-key replicate --condition-key label

# Harmony impact, representation fusion, few-shot & statistical tests
python work/run_harmony_study.py
python work/run_novel_analyses.py
python work/stat_significance.py
python work/test_new_analyses.py
python work/test_finetuning.py
```

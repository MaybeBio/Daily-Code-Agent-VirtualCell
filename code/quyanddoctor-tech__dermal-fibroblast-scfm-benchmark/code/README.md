# Fine-Grained Dermal Fibroblast Annotation Benchmark (Classical vs. Single-Cell Foundation Models)

Reproducibility code, frozen donor-level cross-validation splits, and evaluation protocols for the manuscript:

> **Lightweight Classical Models Remain Competitive With Single-Cell Foundation Models for Fine-Grained Dermal Fibroblast Annotation**  
> Yan Qu, Xinyao Chen, Yuyang Du, Jiapeng Li, and Sai Luo  
> Department of Plastic and Reconstructive Surgery, Harbin Medical University, China

---

## 1. Study Overview

We benchmark nine cell-annotation methods under strict **donor-level cross-validation** (all feature selection, normalization, scaling, dimensionality reduction, and training strictly inside each training fold) across two independent human fibrotic skin scRNA-seq cohorts (**60,847 core dermal fibroblasts**, **62,409 including author-excluded clusters**, **147 independent donors**):

| Cohort | GEO Accession | Disease | Platform | Donors | Fibroblasts | Subtypes | CV Protocol |
| :--- | :--- | :--- | :--- | ---: | ---: | :--- | :--- |
| Primary | `GSE163973` | Keloid / Normal scar | 10x Genomics 3' | 6 (3 KF / 3 NF) | 11,915 (8-subtype) / 13,477 (13-cluster) | 8 primary (13 supplementary) | 6-fold leave-one-donor-out (LODO) |
| External | `GSE195452` | Systemic sclerosis / Healthy control | MARS-seq (plate-based) | 141 (88 SSc / 53 HC) | 48,932 forearm CD90+ | 10 subtypes | 5-fold donor-stratified CV |

**Evaluated models (9 methods):**
- **Classical CPU baselines:** `PCA50+LR`, `HVG2000+MLP(256)`, `CellTypist` (`majority_voting=False`)
- **Deep generative baseline:** `scVI+LR` (scArches-compatible query projection via `SCVI.load_query_data`)
- **Frozen zero-shot scFMs:** `Geneformer V2-104M` (`hidden_states[12]` mean pooling), `scGPT (whole-human)`, `scGPT (continual-pretrained / scGPT_CP)`
- **Supervised top-layer fine-tuned scFMs:** `Geneformer V2-FT`, `scGPT-FT` (top 4 Transformer layers + MLP head, inverse-frequency class-weighted cross-entropy, nested donor-level early stopping)

---


### 1.1 Headline results

| Setting | Result |
|---|---|
| Primary cohort (GSE163973, 6 donors, 8 subtypes) | PCA50+LR 0.7456; HVG2000+MLP 0.7556; Geneformer V2-FT 0.7454; scGPT-FT 0.7066; zero-shot 0.7250 / 0.6399 / 0.5927 |
| External cohort (GSE195452, 141 donors, 10 subtypes) | Geneformer V2-FT 0.7747 [0.7700, 0.7793]; scGPT-FT 0.7614 [0.7568, 0.7658]; PCA50+LR 0.7542; best BA PCA50+LR 0.8145 |
| Donor scaling (same cohort, fixed folds) | n=6 tie (+0.0004); n=20 -0.0206; n=50 +0.0033 (n.s.); donor-matched full +0.0218 [0.0170, 0.0264]; PCA50+LR leads BA at every rung |
| Compute | PCA50+LR 10.4 s CPU; Geneformer V2-FT 7,253 s; scGPT-FT 6,749 s on one 24 GB GPU |

## 2. Repository Structure

```text
.
├── README.md                                  # This file
├── splits/
│   ├── splits_gse163973_8class_6fold.json     # Frozen 6-fold LODO indices + nested val donor map
│   └── splits_gse195452_5fold.json            # Frozen 5-fold (disease, platform)-stratified splits
├── scripts/
│   ├── local/                                 # CPU classical baselines & symmetric sensitivity controls
│   │   └── run_planC_sensitivity.py           # Leak-free GSE163973 LODO PCA50+LR, MLP (unweighted/balanced) & CellTypist (mv=False/True)
│   ├── cloud_v1/                              # GSE163973 24 GB GPU fine-tuning & scVI (6-fold LODO)
│   │   ├── common_gse163973.py
│   │   ├── run_scvi_lr_6fold.py
│   │   ├── run_geneformer_v2_finetune.py
│   │   ├── run_scgpt_finetune.py
│   │   ├── summarize_cloud_results.py
│   │   ├── requirements_autodl.txt
│   │   └── run_all.sh
│   ├── cloud_v2/                              # 5-donor refit & GSE195452 scVI + Geneformer V2-FT
│   │   ├── code/exp1_refit5.py                # GSE163973 5-donor full refit (round-1 epoch budget)
│   │   ├── code/exp2a_scvi.py                 # GSE195452 5-fold leak-free scVI+LR
│   │   ├── code/exp2b_gf_ft.py                # GSE195452 5-fold Geneformer V2-FT (max_len=1024, dynamic pad)
│   │   └── run_all_v2.sh
│   └── cloud_v3/                              # M1 intra-cohort donor scaling & M2 scGPT external FT
│       ├── code/exp_donor_scaling.py          # GSE195452 nested donor downsampling (n = 6 / 20 / 50)
│       ├── code/exp_scgpt_ext_ft.py           # GSE195452 5-fold scGPT-FT
│       └── run_all_v3.sh
└── results/                                   # Summary tables, bootstrap CIs & donor-level Wilcoxon outputs
```

---

## 3. Data & Pretrained Checkpoint Acquisition

### 3.1 Public GEO Datasets
All raw scRNA-seq count matrices and author metadata are publicly available in NCBI GEO:

1. **GSE163973** (Deng *et al.*, *Nature Communications* 2021; `doi:10.1038/s41467-021-24110-y`):
   - Download `GSE163973_RAW.tar` (6 samples: `KF1–KF3`, `NF1–NF3`) and author metadata tables (`GSE163973_all_meta.csv.gz`, `GSE163973_fib_meta.csv.gz`) from:  
     https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163973
   - Preprocessing notes: strip Seurat merge suffixes (`_1`, `_2`) and Cell Ranger `-1` suffixes before `(sample, barcode)` alignment; intersect across all 6 libraries (`33,538` common Ensembl genes); primary 8 subtypes = `c0–c6, c8` (`n = 11,915`), full 13 clusters = `c0–c12` (`n = 13,477`), coarse 9 lineages (`n = 40,296`).

2. **GSE195452** (Gur *et al.*, *Cell* 2022; `doi:10.1016/j.cell.2022.03.011`):
   - Download `GSE195452_RAW.tar`, `GSE195452_Cell_metadata_v26_anno.txt.gz`, and the two platform series matrices (`GPL18573` NextSeq 500 and `GPL24676` NovaSeq 6000) from:  
     https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE195452
   - Filtering criteria (yielding `48,932` cells × `57,782` human genes across `141` independent donors, `88` SSc / `53` HC, `10` `Fibro_*` subtypes):
     - Exclude non-skin tissues (`blood`, `lung`), non-SSc/HC conditions (`GVHD`, `morphea`, `hip`), pooled controls (`Ctrl_pool`), `Fibro_Bad`, non-CD90+ or LGR5+-targeted FACS plates, 3 leg-skin plates (`-506` cells), 6 SSc donors with `<30` cells (`-99` cells), and `92` `ERCC-` spike-ins.
     - Map gene symbols to unique Ensembl IDs using Geneformer V2 and scGPT vocabularies (`37,450` unique Ensembl IDs capturing `97.00%` of total UMIs; duplicate symbols resolved by highest total count).

### 3.2 Pretrained Foundation Model Checkpoints
- **Geneformer V2-104M** (12-layer BERT, 104.4M params): `ctheodoris/Geneformer` on Hugging Face (`Geneformer-V2-104M`, official `TranscriptomeTokenizer` and `gene_median_dictionary_gc104M`).
- **scGPT** (12-layer Transformer, 512-dim): official `whole-human` (51.3M params) and `continual-pretrained` (`scGPT_CP`, 51.9M params) checkpoints from the `bowang-lab/scGPT` release.
  - Note: our PyTorch 2.x fine-tuning script (`run_scgpt_finetune.py` / `exp_scgpt_ext_ft.py`) loads all `153/153` pretrained backbone tensors into native PyTorch scaled dot-product attention (SDPA), requiring neither `flash-attn` nor legacy `torchtext`.

---

## 4. Frozen Donor-Level Splits

To guarantee zero donor or preprocessing leakage across all methods and hardware environments, split indices are frozen in JSON format prior to model execution:

1. **`splits/splits_gse163973_8class_6fold.json`**
   - 6-fold LODO (`KF1–KF3`, `NF1–NF3`); fold test sizes `840–3,447` cells.
   - Nested early-stopping validation map strictly inside the 5 training donors (holding out 1 same-condition donor per fold while keeping the test donor blind): `KF1->KF2`, `KF2->KF3`, `KF3->KF1`, `NF1->NF2`, `NF2->NF3`, `NF3->NF1`.
   - Separate 5-donor full refit (`exp1_refit5.py`) trains on all 5 training donors for the fixed round-1 optimal epochs (`KF1=4, KF2=9, KF3=2, NF1=7, NF2=5, NF3=6`) with no validation holdout.

2. **`splits/splits_gse195452_5fold.json`**
   - 5-fold donor-stratified split jointly balanced by `(disease, sequencing_platform)` and donor cell count (`27–29` donors and `9,631–10,374` cells per fold; all 10 subtypes present in every fold; rarest subtype `Fibro_ACTA2` spans `109–218` cells/fold).
   - For M1 intra-cohort donor scaling (`exp_donor_scaling.py`), each fold's **test donors stay strictly frozen**, and nested subsets (`n = 6 ⊂ 20 ⊂ 50 ⊂ full`) are sampled strictly inside each fold's training donors with identical subsets shared between `PCA50+LR` and `Geneformer V2-FT`.

---

## 5. Software Environment & Random Seeds

All local workstation analyses (classical baselines, zero-shot inference, and sensitivity controls) were executed with the following pinned package versions:

| Package | Version | Package | Version |
| :--- | :--- | :--- | :--- |
| Python | `3.12.10` | Scanpy | `1.12.6` |
| NumPy | `2.5.5` | AnnData | `0.13.4` |
| pandas | `3.1.2` | CellTypist | `1.7.1` |
| SciPy | `1.18.1` | PyTorch | `2.11.0+cu128` |
| scikit-learn | `1.9.1` | transformers | `4.46.3` |
| scvi-tools | `1.3.3` | datasets | `2.21.0` |
| scgpt | `0.2.4` | | |

> **Cloud GPU environment note:** Cloud fine-tuning and scVI runs (`cloud_v1`–`cloud_v3`) were executed on AutoDL RTX 4090D (24 GB) Linux containers using Python `3.12.3`, PyTorch `2.5.1+cu124` (CUDA `12.4`), `transformers 4.46.3`, `scanpy 1.12.6`, `anndata 0.13.5`, `scikit-learn 1.9.1`, `numpy 2.1.2`, and `pandas 3.1.2`. Exact split indices and random seeds were shared across environments.


**Fixed random seeds:**
- Local CPU / zero-shot classifiers: `seed = 0`
- Cloud GPU fine-tuning & scVI runs: `seed = 42`
- 1,000-iteration vectorized paired bootstrap resampling: `seed = 20261205`

---

## 6. Reproducing the Experiments

### Step 1: Local CPU Baselines & Sensitivity Controls (Workstation CPU / 8 GB GPU)
```bash
# Leak-free primary cohort (GSE163973) classical baselines + symmetric sensitivity controls
# (PCA50+LR, unweighted/balanced HVG2000+MLP, CellTypist majority_voting=False/True)
GSE163973_H5AD=data/gse163973_fib.h5ad python scripts/local/run_planC_sensitivity.py
```

### Step 2: Cloud 24 GB GPU — Primary Cohort Fine-Tuning & scVI (`cloud_v1`)
```bash
cd scripts/cloud_v1
pip install -r requirements_autodl.txt
bash run_all.sh
# Runs sequentially:
#   1. run_scvi_lr_6fold.py           (scVI+LR, n_latent=30, scArches load_query_data)
#   2. run_geneformer_v2_finetune.py  (Geneformer V2-FT, bf16, max_len=2048, top 4 layers)
#   3. run_scgpt_finetune.py          (scGPT-FT, bf16, seq_len=1200, top 4 layers)
#   4. summarize_cloud_results.py     (pooled OOF macro-F1, BA, bootstrap 95% CIs)
```

### Step 3: Cloud 24 GB GPU — 5-Donor Refit & External Cohort (`cloud_v2`)
```bash
cd scripts/cloud_v2
bash run_all_v2.sh
# Runs sequentially:
#   1. code/exp1_refit5.py    (GSE163973 5-donor full refit, Geneformer V2-FT)
#   2. code/exp2a_scvi.py     (GSE195452 5-fold leak-free scVI+LR)
#   3. code/exp2b_gf_ft.py    (GSE195452 5-fold Geneformer V2-FT, max_len=1024, dynamic padding)
```

### Step 4: Cloud 24 GB GPU — Intra-Cohort Donor Scaling & scGPT External Fine-Tuning (`cloud_v3`)
```bash
cd scripts/cloud_v3
bash run_all_v3.sh
# Runs sequentially:
#   1. code/exp_donor_scaling.py  (M1: GSE195452 nested donor-count ablation n = 6 / 20 / 50)
#   2. code/exp_scgpt_ext_ft.py   (M2: GSE195452 5-fold scGPT whole-human top-layer FT)
```

---

## 7. Hardware & Runtime Reference

> Note: Local and cloud timings are reported as order-of-magnitude practical wall-clock indicators rather than hardware-matched microbenchmarks.

| Task | Hardware | End-to-End Runtime |
| :--- | :--- | :--- |
| `PCA50+LR` (GSE163973 6-fold) | Workstation CPU | `10.4 s` |
| `CellTypist` (GSE163973 6-fold) | Workstation CPU | `15.2 s` |
| `HVG2000+MLP(256)` (GSE163973 6-fold) | Workstation CPU | `61.2 s` |
| `Geneformer V2` zero-shot (bf16, GSE163973) | RTX 5060 Laptop (8 GB) | `~18 min` |
| `scGPT-FT` (GSE163973 6-fold, bf16) | Cloud RTX 4090D (24 GB) | `2,191 s` (`36.5 min`, `2,554 MB` VRAM) |
| `Geneformer V2-FT` (GSE163973 6-fold, bf16) | Cloud RTX 4090D (24 GB) | `6,273 s` (`104.5 min`, `5,154 MB` VRAM) |
| `Geneformer V2-FT` (GSE195452 5-fold, dynamic pad) | Cloud RTX 4090D (24 GB) | `7,253 s` (`2.0 h`) |
| `Geneformer V2-FT` donor-scaling sweep (n = 6 / 20 / 50) | Cloud RTX 4090D (24 GB) | `5,289 s` (`1.5 h`; classical baselines `253 s`) |
| `scGPT whole-human-FT` (GSE195452 5-fold, clean re-run) | Cloud RTX 4090D (24 GB) | `6,749 s` (`1.9 h`, `2,297 MB` VRAM) |

---

## 8. License & Contact

- **Code license:** MIT License (see `LICENSE`).
- **Data availability:** Raw datasets remain subject to the original GEO/journal terms (`GSE163973`, `GSE195452`).
- **Correspondence:** Sai Luo (`luosai7766@163.com`), Department of Plastic and Reconstructive Surgery, Harbin Medical University.

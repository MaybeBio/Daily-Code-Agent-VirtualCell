# Cloud bundle v2 — P1-1 / P1-2 supplementary controls

Generated 2026-12-05. Pure PyTorch SDPA, no flash-attn, no torchtext, no flash_attn.
All scripts are self-contained; data are bundled.

## Contents

```
run_all_v2.sh                 # LF line endings, sequential runner
code/env_check.py             # versions / GPU / data presence
code/download_model.py        # Geneformer V2-104M from HF (mirror-aware)
code/common_gf.py             # tokenizer + BERT encoder + helpers
code/exp1_refit5.py           # P1-1: 5-donor full refit (GSE163973)
code/exp2a_scvi.py            # P1-2a: scVI+LR, 5-fold leak-free (GSE195452)
code/exp2b_gf_ft.py           # P1-2b: Geneformer V2-FT, 5-fold (GSE195452)
data/fib8.h5ad                # GSE163973, 11,915 cells x 33,538 genes, 8 subtypes
data/gse195452_fib_raw.h5ad   # GSE195452, 48,932 cells x 57,782 genes, 10 subtypes
data/splits_fine.json         # GSE163973 6-fold LODO definition
data/splits_gse195452_5fold.json
data/token_dictionary_gc104M.pkl
data/gene_median_dictionary_gc104M.pkl
data/best_epochs.json         # KF1=4 KF2=9 KF3=2 NF1=7 NF2=5 NF3=6 (round-1 early stopping)
requirements.txt
```

## Quick start (AutoDL 4090D)

```bash
unzip autodl_upload_v2.zip -d /root/autodl-tmp/v2
cd /root/autodl-tmp/v2
bash run_all_v2.sh
```

Weights default to `/root/autodl-tmp/models/Geneformer-V2-104M`; override with
`MODEL_DIR=/path/to/Geneformer-V2-104M bash run_all_v2.sh`. If missing, the runner
downloads `ctheodoris/Geneformer` (subfolder `Geneformer-V2-104M`) via hf-mirror.

## Protocol notes

* Exp1 (P1-1): each fold retrains Geneformer V2-FT on **all five** training donors for a
  fixed number of epochs (round-1 best epoch), no validation donor, top-4 layers, bf16,
  max_len=2048, seed=42. This removes the ~10%–31% training-cell reduction caused by
  nested early stopping.
* Exp2a (P1-2): per fold, 2000 HVGs are selected on training donors only; SCVI(n_latent=30)
  is fitted on training donors; test donors are projected with `load_query_data`;
  StandardScaler + class-balanced logistic regression.
* Exp2b (P1-2): per fold, 10% of training donors (stratified by disease) are held out for
  early stopping; the remaining ~90% (≈100+ donors) train. Dynamic per-batch padding,
  max_len=1024 (median detected genes 697), bf16, top-4 layers, patience 3.

## Outputs (`outputs/`)

```
oof_gf_v2_ft_refit5.csv        cell, fold, y_true, y_pred
summary_exp1_refit5.json       per-fold macro-F1, time, peak VRAM
oof_gse195452_scvi.csv
summary_exp2a_scvi.json
oof_gse195452_gf_ft.csv
summary_exp2b_gf_ft.json
```

## Expected runtime (4090D, ~2 h total)

| Step | Est. |
|---|---|
| Exp1 6 folds × 2–9 epochs on ~10k cells, max_len 2048 | 60–85 min |
| Exp2a 5 folds scVI 200 + query 100 epochs | 10–15 min |
| Exp2b 5 folds × up to 12 epochs on ~8.8k cells, max_len 1024 | 40–55 min |
| Model download (first run, ~400 MB) | 2–5 min |

## Fallbacks

* OOM in exp1: `--batch 4`; OOM in exp2b: `--batch 4`.
* If HF download fails: place the `Geneformer-V2-104M` folder manually under
  `/root/autodl-tmp/models/` and rerun.
* scvi-tools version drift: pinned floor only; API used is stable across 1.x.

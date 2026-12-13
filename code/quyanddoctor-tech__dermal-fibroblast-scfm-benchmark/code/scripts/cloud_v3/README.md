# Cloud bundle v3 — M1 donor-scaling ablation + M2 scGPT external fine-tuning

Pure PyTorch 2.x SDPA. No scgpt package, no torchtext, no flash-attn.

## Layout

```
run_all_v3.sh                  # LF, sequential runner
code/env_check.py              # versions / GPU / asset presence
code/download_model.py         # Geneformer V2-104M (hf-mirror)
code/common_gf.py              # Geneformer tokenizer + encoder (v2, unchanged)
code/scgpt_sdpa.py             # extracted scGPT backbone (153/153 tensors) + prep
code/exp_donor_scaling.py      # M1
code/exp_scgpt_ext_ft.py       # M2
data/gse195452_fib_raw.h5ad    # 48,932 cells x 57,782 genes
data/splits_gse195452_5fold.json
data/token_dictionary_gc104M.pkl
data/gene_median_dictionary_gc104M.pkl
scgpt_weights/                 # args.json, best_model.pt (205 MB), vocab.json, gene_info.csv
```

## Run

```bash
unzip autodl_upload_v3.zip -d /root/autodl-tmp/v3 && cd /root/autodl-tmp/v3
bash run_all_v3.sh
```

Geneformer weights default to `/root/autodl-tmp/models/Geneformer-V2-104M`; override with
`MODEL_DIR=/path bash run_all_v3.sh`.

## M1 protocol

Fixed disease/platform/test folds (GSE195452 5-fold). Per fold, sample n in {6,20,50} training donors
stratified by disease (seed 42+1000*n+fold). Classical: per-fold 2000 HVG on sampled donors only,
normalize/log1p/scale/PCA50/LR and MLP. Geneformer V2-FT: bf16, max_len=1024, top-4 layers;
n=6 -> 5 train + 1 validation donor; n=20/50 -> 10% training donors for early stopping.
Outputs: `oof_donor_scaling_n{6,20,50}.csv`, `donor_scaling_summary.json`.

## M2 protocol

scGPT_human loaded into the pure-PyTorch SDPA backbone (encoder + value_encoder + 12 transformer layers).
Per fold: 10% of training donors (stratified by disease) held out for early stopping;
top-4 layers + 3-layer head; bf16; max_seq_len=1024; inverse-frequency class weights; patience 3.
Outputs: `oof_gse195452_scgpt_ft.csv`, `summary_scgpt_ext_ft.json`.

## Expected runtime (4090D)

| Step | Est. |
|---|---|
| M1 (n=6/20/50 x 5 folds; GF-FT dominates) | 1.5–2.5 h |
| M2 (5 folds x up to 15 epochs) | 1.5–2 h |
| Geneformer weights download (first run) | 3–5 min |

## Fallbacks

* OOM: `--batch 4` for M2, `--batch 4` for M1 GF.
* Skip Geneformer for a quick classical-only pass: `--skip_gf`.
* If HF download fails, place the Geneformer-V2-104M folder manually and set MODEL_DIR.
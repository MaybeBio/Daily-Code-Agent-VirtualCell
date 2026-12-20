# Cross-species evaluation of single-cell foundation models

Code and per-dataset results for the manuscript *"Evaluating single-cell foundation models across five mammalian species: the verdict depends on how cell identity is defined"*.

## What this repository contains

```
scripts/    analysis code (Python + shell) used to produce every number in the paper
results/    per-dataset result JSONs (accuracies, balanced accuracies, silhouettes, ARIs,
            bootstrap intervals, ablation points) and the per-cell predictions (`*_pred.npz`)
            from which every accuracy and every bootstrap interval can be recomputed
tables/     the ledger (one row per dataset) and the generated manuscript tables
```

The raw datasets are public and are **not** redistributed here; download instructions are below.
Each `results/*.json` corresponds to one dataset and one analysis, and is enough to regenerate every
figure and table without GPU access (see "Reproduce").

## Data

| Species | Accession / collection | Used for |
|---|---|---|
| Pig | GEO GSE326370 (7 tissues) | Geneformer (3 scales) + UCE |
| Cattle | GEO GSE345730 (placental caruncle) | Geneformer (3 scales) |
| Chicken | GEO GSE334069 (ovary/uterus) | Geneformer (3 scales) |
| Human | Tabula Sapiens (CELLxGENE): spleen, fat, lung, muscle | UCE + curated labels |
| Mouse | Tabula Muris Senis (CELLxGENE): whole organism, spleen, lung, bone marrow, limb muscle, kidney, liver, heart | UCE + curated labels |

## Pipeline

1. `scripts/gb_download_cxg.py` — fetch CELLxGENE h5ad files by title substring.
2. `scripts/gb_prep_cellxgene.py` — raw counts, gene symbols as `var_names`, subsample ≤30,000 cells.
3. `scripts/gb_run_uce.sh` — UCE embedding with official weights, `--pad_length 1536 --batch_size 8`.
4. `scripts/uce_eval2.py` — PCA50 / random-projection / UCE scored against **PCA-derived Leiden labels**
   (the field convention); also writes per-cell predictions.
5. `scripts/gb_eval_ext.py` — same three representations scored against **curated `cell_type`** labels,
   with folds formed by donor (GroupKFold); writes per-cell predictions.
6. `scripts/gb_ci.py`, `scripts/gb_ext_ci.py` — donor-clustered bootstrap intervals for paired differences.
7. `scripts/gb_make_ablation.py`, `scripts/gb_ablation.sh` — vocabulary ablation: retain a random subset of
   the model's vocabulary, rebuild the embedding, rescore.
8. `scripts/gb_ledger.py` → `scripts/gb_stats.py` → `scripts/gb_tables.py`, `scripts/gb_supp.py`,
   `scripts/gb_figs.py` — ledger, statistics, tables and figures.
9. `scripts/gb_audit.py` — recomputes 47 quoted statistics from `results/` and asserts each appears in the
   manuscript text.

## Reproduce the figures and tables without a GPU

```bash
python3 scripts/gb_ledger.py     # results/ledger.csv
python3 scripts/gb_stats.py      # results/tokens.json  (every number quoted in the text)
python3 scripts/gb_tables.py     # Tables 1-3
python3 scripts/gb_supp.py       # S1-S3
python3 scripts/gb_figs.py       # Figures 1-4 (PDF + PNG)
python3 scripts/gb_audit.py manuscript.md
```

Model weights are not redistributed: Geneformer (ctheodoris/Geneformer) and UCE (snap-stanford/UCE) are
public, and the three patches required to run UCE's released code are applied by
`scripts/gb_patch_uce.py` / `scripts/gb_patch_evaldata.py`, both recorded in the Methods.

## Licence

MIT (see `LICENSE`). The datasets retain their original licences.

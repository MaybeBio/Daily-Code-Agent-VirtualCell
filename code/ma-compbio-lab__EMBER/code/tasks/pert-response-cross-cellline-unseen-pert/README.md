# pert-response-cross-cellline-unseen-pert

Cross cell line with unseen perturbations: like cross-cellline, but the held-out perturbations are also removed from the other lines (split value `exclude`).

Config: `configs/eval/pert_response_cross_cellline_unseen_pert.yaml` — see the comments there for
the full task definition.

## Expected files (download, not in git)

```
tasks/pert-response-cross-cellline-unseen-pert/
├── hepg2.csv
├── jurkat.csv
├── k562.csv
└── rpe1.csv
```

Download from the Ember dataset on the Hugging Face Hub:
<https://huggingface.co/datasets/NickDST/EMBER-data> → `tasks/pert-response-cross-cellline-unseen-pert/`,
or run `scripts/download_data.sh`.

Columns: `pert, gene, cell_line, lfc, padj, label, neg_type, split_1 … split_10`
— `label` is 1 if `gene` is differentially expressed under `pert`; `split_N`
is one of `train` / `val` / `test` (/ `exclude`, dropped for that fold).

Every perturbation and every gene has exactly two negatives per positive, so the
positive rate is 1/3 (chance AUPRC 0.333). Negatives are tested non-hits; their
`lfc` / `padj` are placeholders (0 / 1), so use only `label` for those rows.

Models are selected on validation macro-pert AUPRC, and the headline test metric
is `macro_pert_auprc` in the summary: AUPRC per test perturbation, averaged.

## Run

```bash
python evaluate.py --config-name pert_response_cross_cellline_unseen_pert cell_line=k562 embed_name=<pkl stem>
scripts/run_pert_response.sh <embed_name>        # all 3 tasks x 4 cell lines
```

Results land in `results/<cell_line>/<embed_name>_mlp_{summary,preds}.csv`.

# Exploration notebooks

Each notebook ends with a plain-language **Summary**: what the analysis
found, and what it proposes doing about it. Run them in order.

| # | notebook | question | runtime (laptop CPU) |
|---|---|---|---|
| 01 | `01_raw_count_characteristics` | What does the raw count matrix look like? | under 10 s |
| 02 | `02_curation_qc_normalization_hvg` | What does each curation step change? | ~10 s |
| 03 | `03_splitting_and_leakage` | How should cells be split, and how much does it matter? | ~15 s |
| 04 | `04_tokenization` | What does each tokenizer keep and discard? | ~20 s |
| 05 | `05_model_architecture` | Does the model have the properties its design claims? | ~25 s |
| 06 | `06_pretraining_dynamics` | Does pretraining improve the cell embedding? | ~2 min |
| 07 | `07_design_ablations` | Which design choice is responsible? | ~2 min |
| 08 | `08_batch_correction_tradeoff` | Does batch correction remove batch, and at what cost? | ~2 min |
| 09 | `09_evaluation_harness` | Can the evaluation itself be trusted? Final test-set comparison | ~45 s |

Notebooks 01–04: set `DATA_PATH` in the second code cell to an `.h5ad` file
to use real data (`OBS_MAP` renames its obs columns to `donor_id`,
`batch_id`, `study_id`, `cell_type`; `RAW_LAYER` names the layer holding raw
counts). Cells that need simulator ground truth skip themselves on real data.

Notebooks 05–09 train small models on the simulator through the repo's own
runner (`src/runners/pretrain.py`). Only notebook 09 scores the test donors;
06–08 use the validation donors.

`nbutils.py` holds chart styling, the data loader and config builders only.
Every method under study is imported from `src/` and called in the notebook
itself.

The saved outputs come from the synthetic simulator. They describe the
simulator and small models, not biology.

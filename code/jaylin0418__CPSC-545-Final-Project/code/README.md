# What Do the Layers Add? Layer-wise Probing of Single-Cell Foundation Models against PCA-based Baselines

Code and result tables for the CPSC 545 final project report of the same name (`report/report.pdf`).
Three frozen single-cell foundation models (scFMs) are read out at every layer with linear probes:
scGPT (whole-human checkpoint), Geneformer (V2-104M) and UCE (33 layers).
The data are two CITE-seq datasets. In Hao et al. 2021 PBMC (blood), 8 donors are profiled and 2 are held out.
In the NeurIPS 2021 bone marrow data, sequencing site 4 is held out.
The probes predict cell type, within-type protein abundance (protein minus its training cell-type mean), sequencing depth and donor.
They are compared with PCA-50, HVG-2000, scVI, PCA-768 (768 PCs of commonly detected genes) and PCA-768+D (PCA-768 plus two depth features).

## Quick start

```bash
python3.12 -m venv .venv && .venv/bin/pip install -r requirements.txt
bash reproduce.sh paper                        # every table, figure and the report, from the stored results (no GPU)
.venv/bin/python tests/test_report_numbers.py  # the stored results give the numbers printed in the report
bash reproduce.sh                              # everything again, from the public downloads (one GPU)
```

`reproduce.sh` runs seven stages in order, and `bash reproduce.sh <stage> ...` runs only some of them:

| Stage | What it does | Writes |
|---|---|---|
| `download` | checkpoints of the three models, the two datasets, the released code used by the fidelity checks | `ckpt/`, `data/` |
| `data` | subsampling, splits, protein targets, thinned copies of 3,000 cells (`src/prepare_*.py`, `make_thinned_data.py`) | `data/` |
| `baselines` | PCA-50, HVG-2000 and scVI fitted on training cells (`make_baselines.py`, `make_scvi_batch.py`) | `emb*/base_*.npy` |
| `embeddings` | mean-pooled and `<cls>` hidden states of every layer, intact, untrained and with interventions (`extract_*.py`) | `emb*/` (about 130 GB) |
| `probes` | linear probes on every layer and baseline (`probe.py`) | `results*/probe_results.csv`, `ablation_probes.csv`, ... |
| `analyses` | cross-validation, stronger baselines, label efficiency, CKA, thinning, erasure, early exit, fidelity (`analyze_*.py`, `check_*.py`) | the other tables in `results*/` |
| `paper` | tables and figures from the result tables, then the report (`make_tables.py`, `make_figures.py`) | `report/` |

Every script runs from this directory, writes to fixed paths and states in its docstring what it computes.
`src/common.py` holds what the scripts share: data loading and splits, the linear probes, and the PCA-50 baseline.

| Path | Contents |
|---|---|
| `src/` | all code, in the order of the stages above |
| `results/`, `results_bmmc/` | result tables of blood and bone marrow. `boot/` holds the 200 bootstrap resamples that the figures and Table 1 read |
| `report/` | `report.tex`, `ref.bib`, the generated `tables/` and `figs/`, and `report.pdf` |
| `tests/` | checks that the stored results give the printed numbers |
| `data/`, `ckpt/`, `emb*/` | not tracked (about 150 GB), recreated by the first four stages |

## Requirements

Python 3.12.3 on aarch64 Linux with one NVIDIA GB10 (CUDA 13.0, 121 GB unified memory), the packages of `requirements.txt`
(a full `pip freeze`, torch from the CUDA 13.0 index). The report is compiled with `tectonic` (or `latexmk -pdf`).
Embedding extraction, probes and most analyses need the GPU. Disk: embeddings about 130 GB, checkpoints 15 GB, data 4 GB.

## Pre-trained models

No foundation-model weights are trained or fine-tuned. The probes, PCA and scVI are fitted on training cells only.

| Model | Files | Source | Local path | Loaded by |
|---|---|---|---|---|
| scGPT, whole-human | `best_model.pt`, `vocab.json`, `args.json` | scGPT release (Google Drive) | `ckpt/scgpt_human/` | `src/extract_scgpt.py` |
| Geneformer V2-104M | `Geneformer-V2-104M/`, `geneformer/*_gc104M.pkl` | Hugging Face `ctheodoris/Geneformer` at `1f7fbae` | `ckpt/geneformer/` | `src/extract_geneformer.py` |
| UCE, 33 layers | `33l_8ep_1024t_1280.torch`, `species_chrom.csv`, ESM-2 gene embeddings | figshare (UCE release) | `ckpt/uce/` | `src/extract_uce.py` |

`extract_scgpt.py` and `extract_uce.py` re-implement the encoders so that every hidden state can be read and the
interventions applied. `extract_geneformer.py` uses the released `transformers.BertModel`.
Table S1 compares all three with the released code (`check_fidelity_*.py`).

## Results

Main probe scores (report Table 1, printed by `src/make_tables.py`). Blood: two held-out donors. Bone marrow: held-out site.
F1: cell-type macro-F1. *r*: within-type protein correlation. R²: log total RNA count.
Best layer: for each column, the layer with the highest score on validation cells. Untrained: mean of three initialisations.

| Representation | Blood F1 | Blood *r* | Blood R² | Bone marrow F1 | Bone marrow *r* | Bone marrow R² |
|---|---|---|---|---|---|---|
| scGPT, layer 0 | .630 | .082 | .911 | .478 | .133 | .903 |
| scGPT, last layer | .756 | .120 | .969 | .525 | .234 | .975 |
| scGPT, best layer (layer) | .751 (9) | .122 (11) | .965 (9) | .538 (8) | .237 (11) | .976 (8) |
| scGPT, untrained | .241 | .030 | .568 | .252 | .064 | .566 |
| Geneformer, layer 0 | .751 | .120 | .969 | .543 | .170 | .960 |
| Geneformer, last layer | .831 | **.162** | .991 | .548 | .246 | .984 |
| Geneformer, best layer (layer) | .825 (9) | **.162** (12) | **.995** (8) | .548 (12) | **.247** (5) | **.987** (7) |
| Geneformer, untrained | .435 | .061 | .905 | .362 | .102 | .858 |
| UCE, layer 0 | .415 | .049 | .698 | .397 | .088 | .797 |
| UCE, last layer | .797 | .152 | .917 | .558 | .230 | .927 |
| UCE, best layer (layer) | .801 (30) | .152 (33) | .917 (33) | .568 (30) | .230 (33) | .942 (7) |
| UCE, untrained | .222 | .026 | .480 | .230 | .081 | .617 |
| PCA-50 | **.833** | .090 | .524 | .567 | .165 | .555 |
| HVG-2000 | .783 | .104 | .684 | **.591** | .191 | .600 |
| scVI-30 | .796 | .060 | .586 | .547 | .107 | .406 |
| scVI-30, donor as batch | .808 | .089 | .379 | .543 | .109 | .375 |
| PCA-768, common genes | .730 | .128 | .873 | .562 | .206 | .844 |

Leave-one-donor-out cross-validation in blood (report Table 2): last layer minus reference, mean and 95% *t*-interval
over eight held-out donors. "− best": the layer chosen on each fold's validation cells.

| Model | F1 − layer 0 | F1 − best | F1 − PCA-50 | *r* − best | *r* − PCA-50 | *r* − PCA-768+D |
|---|---|---|---|---|---|---|
| scGPT | +.133 [.105, .161] | −.001 [−.004, .003] | −.066 [−.078, −.054] | −.001 [−.002, −.000] | +.036 [.030, .041] | −.003 [−.010, .004] |
| Geneformer | +.096 [.060, .132] | +.013 [−.005, .030] | +.024 [.006, .041] | +.002 [.001, .004] | +.056 [.051, .061] | +.018 [.015, .021] |
| UCE | +.334 [.293, .376] | −.006 [−.012, −.000] | −.030 [−.056, −.003] | .000 [.000, .000] | +.046 [.039, .054] | +.008 [.004, .012] |

Where each table and figure of the report comes from (all tables are written by `make_tables.py`, all figures by `make_figures.py`):

| Report item | Script that computes it | Result table |
|---|---|---|
| Table 1 | `probe.py`, `analyze_strong_baselines.py` (PCA-768 row) | `results*/probe_results.csv`, `results*/boot/`, `results*/strong_baselines.csv` |
| Table 2 | `analyze_lodo_tuned.py`, `analyze_protein_lodo.py` | `results/lodo_tuned_tests.csv`, `results/protein_lodo_tests.csv` |
| Table 3 | `analyze_strong_baselines.py` | `results*/strong_baselines.csv` |
| Figure 1, Figure S1 | `probe.py` | `results*/probe_results.csv`, `results*/boot/` |
| Figure 2 | `analyze_embedding_table.py`, `probe.py` on `emb_ablate/` | `results/embedding_table.csv`, `results/ablation_probes.csv` |
| Figure 3 | `analyze_protein_lodo.py`, `analyze_label_efficiency.py` | `results/protein_lodo_tests.csv`, `results/label_efficiency.csv` |
| Figure 4 | `analyze_cross_model.py` | `results/cross_model_refs.csv`, `results/cross_model_layers.csv` |
| Figure S2 | `analyze_label_efficiency.py` | `results*/label_efficiency.csv` |
| Figure S3 | `analyze_thinning.py`, `analyze_erasure.py` | `results/thinning.csv`, `results/erasure.csv` |
| Figure S4, Table S6 | `analyze_early_exit.py` | `results/exit_policy_curves.csv`, `results/exit_risk_control.csv` |
| Table S1 | `check_fidelity_uce_geneformer.py`, `check_fidelity_scgpt.py` | `results/fidelity.csv` |
| Table S3 | `analyze_hierarchy.py` | `results/hierarchy_saturation.csv` |
| Table S4 | `probe.py` on `emb_ablate/` | `results/ablation_probes.csv` |
| Table S5 | `analyze_proteins.py` | `results/protein_clone_reliability.csv` |
| Table S7 | `probe.py` on `emb_input_length/`, `benchmark_speed.py` | `results/input_length_probes.csv`, `results/speed.csv` |
| Text: 58-type residual, technical covariates, per cell type | `analyze_protein_lodo.py` | `results/protein_lodo*.csv` |
| Text: within-type depth R² in cross-validation | `analyze_lodo_tuned.py` | `results/lodo_tuned.csv` |
| Text: fixed-split differences to PCA-50, PCA-768 and PCA-768+D | `analyze_strong_baselines.py` | `results*/strong_baselines_diffs.csv` |
| Text: protein-by-protein comparison with PCA-50 | `analyze_proteins.py` | `results/protein_per_marker.csv` |
| Text and Supplementary B: donor identity, scVI comparisons | `probe.py` | `results*/probe_results.csv`, `results*/boot/` |
| Supplementary E: label-free depth corrections | `analyze_thin_projection.py`, `analyze_token_alignment.py` | `results/thin_projection.csv`, `results/token_alignment.csv` |
| Limitations: resampling scGPT's input genes | `probe.py` on `emb_seeds/` | `results/scgpt_seeds_probes.csv` |

## Reproducibility rules

- The splits are fixed by seed 0 in `prepare_data.py` and `prepare_bmmc.py`. Everything fitted (HVGs, PCA, scVI, cell-type
  means, probe weights) uses training cells only. Penalties, layers and exit thresholds are chosen on validation cells.
- Held-out donors (blood) and the held-out site (bone marrow) are used only for scoring, except that the label-free
  alignment of Supplementary E (`analyze_token_alignment.py`) estimates its target statistics from the unlabelled held-out
  cells it is applied to.
- Every logistic probe starts from zero for each penalty, and the penalty is chosen by validation macro-F1. Every ridge
  penalty is chosen by mean validation R². PCA-50 is always the first 50 of 768 randomised components (`common.pca50`).
- Within a script all representations share one set of 200 bootstrap resamples (seed 0), so differences are paired.
- Every random step has a fixed seed, so a rerun on the same hardware gives the stored tables, except the timings of
  `benchmark_speed.py` (run it on an otherwise idle GPU). This was checked by running the baselines, the probes of four
  representations and every analysis again with the code as released: all their tables were reproduced exactly.
  Embedding extraction was not repeated.

## Tests

```bash
.venv/bin/python tests/test_report_numbers.py     # or: python -m pytest tests (pytest is not in requirements.txt)
```

The tests need no data, embeddings or GPU. They check that every script compiles, that every result table the report
reads exists, that `make_tables.py` gives exactly the tables in `report/tables/` and the interval extents in the captions,
and a few numbers quoted in the text.

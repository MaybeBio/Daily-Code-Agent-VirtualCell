# What Do the Layers Add? Layer-wise Probing of Single-Cell Foundation Models against PCA-based Baselines

- **Course:** CPSC_V 545 101 2026W1, Algorithms for Bioinformatics, University of British Columbia
- **Instructor:** Jiarui Ding
- **Authors:** George Cao, Jie Lin, Wenjie Sun
- **Report:** [`report/report.pdf`](https://github.com/jaylin0418/CPSC-545-Final-Project/blob/HEAD/report/report.pdf)

This repository holds the code, the result tables and the report of our final project. It contains everything
needed to reproduce every table, figure and number of the report.

Three frozen single-cell foundation models (scFMs) are read out at every layer with linear probes: scGPT (whole-human
checkpoint), Geneformer (V2-104M) and UCE (33 layers). The data are two CITE-seq datasets:
- **Blood:** Hao et al. 2021 PBMC. Two of its eight donors are held out.
- **Bone marrow:** NeurIPS 2021. Sequencing site 4 is held out.

The probes predict four targets: cell type, within-type protein abundance (protein minus its training cell-type mean),
sequencing depth and donor. The models are compared with five baselines: PCA-50, HVG-2000, scVI, PCA-768 (768 PCs of
commonly detected genes) and PCA-768+D (PCA-768 plus two depth features).

## Quick start

```bash
python3.12 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python tests/test_report_numbers.py  # the stored results give every table, figure and checked number (no GPU)
bash reproduce.sh paper                        # tables, figures and the report from the stored results (no GPU)
bash reproduce.sh                              # everything again, from the public downloads (one GPU)
```

## Repository layout

| Path | Contents |
|---|---|
| `src/` | all code (one script per step, listed below); `src/common.py` holds what the scripts share: data loading and splits, the linear probes, the PCA-50 baseline |
| `results/`, `results_bmmc/` | result tables of blood and bone marrow; `boot/` holds the 200 bootstrap resamples behind every interval |
| `report/` | `report.tex`, `ref.bib`, the generated `tables/` and `figs/`, and `report.pdf` |
| `tests/` | checks that the stored results give the report (no data, embeddings or GPU) |
| `reproduce.sh` | every step in order, from the public downloads to `report/report.pdf` |
| `data/`, `ckpt/`, `emb*/` | not tracked (about 150 GB), recreated by the first four stages of `reproduce.sh` |

Every script runs from the repository root, writes to fixed paths and states in its docstring what it computes and
which part of the report uses it. Script names start with what the script does:
- `prepare_`, `make_`: build data and baselines
- `extract_`: embed cells
- `analyze_`, `check_`, `describe_`: write result tables
- `make_tables.py`, `make_figures.py`: turn result tables into the report

## Requirements

- **Environment:** Python 3.12.3 on aarch64 Linux with one NVIDIA GB10 (CUDA 13.0, 121 GB unified memory), with the
  packages of `requirements.txt`. That file is a full `pip freeze`, with torch from the CUDA 13.0 index.
- **Report:** compiled with `tectonic` (or `latexmk -pdf`).
- **GPU:** embedding extraction, the probes and most analyses need it. The tests, `make_tables.py`, `make_figures.py`
  and `analyze_paired_bootstrap.py` do not.
- **Disk:** embeddings about 130 GB, checkpoints 15 GB, data 4 GB.

## Reproducing the results

`reproduce.sh` runs seven stages in order. `bash reproduce.sh <stage> ...` runs only the named stages.

| Stage | What it does | Scripts | Writes |
|---|---|---|---|
| `download` | checkpoints of the three models, the two datasets, the released code used by the fidelity checks | (shell) | `ckpt/`, `data/` |
| `data` | subsampling, splits, protein targets, thinned copies of 3,000 cells | `prepare_pbmc.py`, `prepare_bmmc.py`, `make_thinned_data.py` | `data/` |
| `baselines` | PCA-50, HVG-2000 and scVI (also with donor as batch), fitted on training cells | `make_baselines.py`, `make_scvi_donor_batch.py` | `emb*/base_*.npy` |
| `embeddings` | mean-pooled and `<cls>` hidden states of every layer: intact, untrained, and with interventions | `extract_scgpt.py`, `extract_geneformer.py`, `extract_uce.py` | `emb*/` (about 130 GB) |
| `probes` | linear probes on every layer and baseline | `probe.py` | `results*/probe_results.csv`, `results*/boot/`, `ablation_probes.csv`, ... |
| `analyses` | cross-validation, stronger baselines, label efficiency, CKA, thinning, erasure, early exit, fidelity, paired bootstrap | `analyze_*.py`, `check_*.py`, `benchmark_speed.py`, `describe_data.py` | the other tables in `results*/` |
| `paper` | tables and figures from the result tables, then the report | `make_tables.py`, `make_figures.py` | `report/` |

### Where every result of the report comes from

**Tables and figures.** `make_tables.py` writes every table and `make_figures.py` every figure, from the result tables
below. Table S2 (the evaluation design) is written directly in `report.tex`.

| Report item | File in `report/` | Script that computes it | Result table |
|---|---|---|---|
| Table 1 | `tables/probe_scores.tex` | `probe.py`, `analyze_strong_baselines.py` (PCA-768 row) | `results*/probe_results.csv`, `results*/boot/`, `results*/strong_baselines.csv` |
| Table 2 | `tables/lodo.tex` | `analyze_lodo_layers.py`, `analyze_lodo_protein.py` | `results/lodo_layers_tests.csv`, `results/lodo_protein_tests.csv` |
| Table 3 | `tables/strong_baselines.tex` | `analyze_strong_baselines.py` | `results*/strong_baselines.csv` |
| Figure 1 | `figs/fig_layer_scores.pdf` | `probe.py` | `results*/probe_results.csv`, `results*/boot/` |
| Figure 2 | `figs/fig_celltype_source.pdf` | `analyze_embedding_table.py`, `probe.py` | `results/embedding_table.csv`, `results/ablation_probes.csv`, `results/probe_results.csv` |
| Figure 3 | `figs/fig_protein.pdf` | `analyze_lodo_protein.py`, `analyze_label_efficiency.py` | `results/lodo_protein_tests.csv`, `results/label_efficiency.csv` |
| Figure 4 | `figs/fig_similarity.pdf` | `analyze_cross_model.py` | `results/cross_model_refs.csv`, `results/cross_model_layers.csv` |
| Table S1 | `tables/fidelity.tex` | `check_fidelity_uce_geneformer.py`, `check_fidelity_scgpt.py` | `results/fidelity.csv` |
| Table S3 | `tables/hierarchy.tex` | `analyze_hierarchy.py` | `results/hierarchy_saturation.csv` |
| Table S4 | `tables/knockout.tex` | `probe.py` | `results/ablation_probes.csv`, `results/probe_results.csv` |
| Table S5 | `tables/clone_reliability.tex` | `analyze_per_protein.py` | `results/protein_clone_reliability.csv` |
| Table S6 | `tables/early_exit.tex` | `analyze_early_exit.py` | `results/exit_risk_control.csv` |
| Table S7 | `tables/input_length.tex` | `probe.py`, `benchmark_speed.py` | `results/input_length_probes.csv`, `results/probe_results.csv`, `results/speed.csv` |
| Figure S1 | `figs/fig_supp_pooling.pdf` | `probe.py` | `results/probe_results.csv`, `results/boot/` |
| Figure S2 | `figs/fig_supp_label_efficiency.pdf` | `analyze_label_efficiency.py` | `results*/label_efficiency.csv` |
| Figure S3 | `figs/fig_supp_depth.pdf` | `analyze_thinning.py`, `analyze_erasure.py` | `results/thinning.csv`, `results/erasure.csv` |
| Figure S4 | `figs/fig_supp_early_exit.pdf` | `analyze_early_exit.py` | `results/exit_policy_curves.csv`, `results/exit_risk_control.csv` |

**Numbers in the text.**

| Numbers | Script that computes them | Result table |
|---|---|---|
| Paired differences on the fixed split: between layers, against PCA-50, HVG-2000 and scVI, `<cls>` pooling, donor identity | `analyze_paired_bootstrap.py` | `results/paired_bootstrap.csv` |
| Differences to PCA-768 and PCA-768+D on the fixed split | `analyze_strong_baselines.py` | `results*/strong_baselines_diffs.csv` |
| 58-type residual, technical covariates, per cell type | `analyze_lodo_protein.py` | `results/lodo_protein.csv`, `results/lodo_protein_by_type.csv` |
| Within-type depth R² in cross-validation | `analyze_lodo_layers.py` | `results/lodo_layers.csv` |
| Protein-by-protein comparison with PCA-50 | `analyze_per_protein.py` | `results/protein_per_marker.csv` |
| Donor identity accuracy, shuffled-label control | `probe.py` | `results*/probe_results.csv` |
| Split sizes, cell types, majority-class rates, Geneformer input lengths, knockout check | `describe_data.py` | `results/data_summary.csv` |
| Label-free depth corrections (Supplementary E) | `analyze_thin_projection.py`, `analyze_token_alignment.py` | `results/thin_projection.csv`, `results/token_alignment.csv` |
| Resampling scGPT's input genes (Limitations) | `probe.py` | `results/scgpt_seeds_probes.csv` |
| Binomial intervals of the early-exit disagreement (Supplementary F) | `make_figures.py` | `results/exit_risk_control.csv` |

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

### Main probe scores (report Table 1)

Printed by `src/make_tables.py`. Blood: two held-out donors. Bone marrow: held-out site.
- **Metrics.** F1: cell-type macro-F1. *r*: within-type protein correlation. R²: log total RNA count.
- **Best layer.** For each column, the layer with the highest score on validation cells.
- **Untrained.** The mean of three initialisations.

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

### Leave-one-donor-out cross-validation in blood (report Table 2)

Each cell is the last layer minus a reference: the mean and the 95% *t*-interval over the eight held-out donors.
"− best" is the layer chosen on each fold's validation cells.

| Model | F1 − layer 0 | F1 − best | F1 − PCA-50 | *r* − best | *r* − PCA-50 | *r* − PCA-768+D |
|---|---|---|---|---|---|---|
| scGPT | +.133 [.105, .161] | −.001 [−.004, .003] | −.066 [−.078, −.054] | −.001 [−.002, −.000] | +.036 [.030, .041] | −.003 [−.010, .004] |
| Geneformer | +.096 [.060, .132] | +.013 [−.005, .030] | +.024 [.006, .041] | +.002 [.001, .004] | +.056 [.051, .061] | +.018 [.015, .021] |
| UCE | +.334 [.293, .376] | −.006 [−.012, −.000] | −.030 [−.056, −.003] | .000 [.000, .000] | +.046 [.039, .054] | +.008 [.004, .012] |

## Reproducibility rules

- **Splits.** The splits are fixed by seed 0 in `prepare_pbmc.py` and `prepare_bmmc.py`.
- **Training cells only.** Everything that is fitted uses training cells only: HVGs, PCA, scVI, cell-type means and
  probe weights. Penalties, layers and exit thresholds are chosen on validation cells.
- **Held-out cells are only scored.** The held-out donors (blood) and the held-out site (bone marrow) are used only for
  scoring, with one exception. The label-free alignment of Supplementary E (`analyze_token_alignment.py`) estimates its
  target statistics from the unlabelled held-out cells it is applied to.
- **Probes.**
  - Every logistic probe starts from zero for each penalty, and the penalty is chosen by validation macro-F1.
  - Every ridge penalty is chosen by mean validation R².
  - PCA-50 is always the first 50 of 768 randomised components (`common.pca50`).
- **Shared resamples.** Within a script, all representations share one set of 200 bootstrap resamples (seed 0), so
  differences are paired.
- **Seeds.** Every random step has a fixed seed, so a rerun on the same hardware gives the stored tables. The exception
  is the timings of `benchmark_speed.py`, which should be run on an otherwise idle GPU.
- **Rerun check.** The baselines, the probes of four representations and every analysis were run again, and all their
  tables were reproduced exactly. Embedding extraction was not repeated. A later clean-up only removed outputs that the
  report does not use.

## Tests

```bash
.venv/bin/python tests/test_report_numbers.py     # or: python -m pytest tests (pytest is not in requirements.txt)
```

The tests need no data, embeddings or GPU, and take a few seconds. They check that:
- every script compiles
- every result table the report reads exists
- `make_tables.py` gives exactly the tables in `report/tables/` and the interval extents in the captions
- `make_figures.py` redraws every figure in `report/figs/` byte for byte
- the numbers and significance statements quoted in the text follow from `results/paired_bootstrap.csv`,
  `results/data_summary.csv` and the other result tables

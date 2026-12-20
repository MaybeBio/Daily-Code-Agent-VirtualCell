# Do single-cell foundation models know where a cell lives?

CS690A Project 1, Group 5, IIT Kanpur, 2026.

The benchmark asks one question of every embedding: are a cell's most similar cells in the embedding
(its 30 *look-alikes*) also its real neighbours on the tissue? For every cell we compare the cell-type mix of its
30 look-alikes with the mix of its 30 nearest cells on the tissue (Jensen–Shannon divergence, JS; lower is better),
and compare each model with controls: a type-only oracle, random cells, and a positive control that sees positions.
Twelve methods are tested on three datasets (MERFISH mouse brain, Xenium breast cancer, CosMx lung cancer).

This folder holds only the final code. Everything in the report can be rebuilt from it in two ways:

* **Quick check (5 minutes, no data download):** rebuild the report's figures and tables from the saved result files.
* **Full run:** download the data, make the embeddings, rerun every experiment.

---

## 1. Installation

```bash
python -m venv .venv && source .venv/bin/activate      # Python 3.11–3.13
pip install -r requirements.txt
python -m pytest tests                                  # 12 tests of the scoring framework, < 5 s
```

Everything in code section runs on a CPU; only the foundation-model embeddings need a GPU (section 4).

## 2. Quick check: the report's figures and tables

```bash
python figures/build_results.py     # all numbers  -> figures/output/results_master.csv
python figures/make_tables.py       # Tables 1, 2, 3 -> figures/output/tables/*.tex
python figures/make_figures.py      # Figures 2, 3   -> figures/output/figs/fig_main.{pdf,png}, fig_checks.{pdf,png}
```

These read only `results/` (small CSV files saved from the full run, 5 MB) and reproduce the report's main figure
(`fig_main`, plain and within-type JS of every method on the three datasets) exactly. The copies in
`figures/output/` were made this way.

## 3. Data

No raw data is included. One command downloads the public files and builds the `.h5ad` files the code reads:

```bash
bash data/download_data.sh            # all four datasets; or name some: merfish mouse3 xenium cosmx
```

| File made in `data/` | Source | Cells × genes | Used for |
|---|---|---|---|
| `merfish_Zhuang-ABCA-4.h5ad` | Allen Brain Cell Atlas, Zhuang-ABCA-4 (public S3 bucket) | 162,578 × 1,122, 3 slices | main dataset |
| `merfish_Zhuang-ABCA-3_matched.h5ad` | Allen Brain Cell Atlas, Zhuang-ABCA-3 (3 slices matched to ABCA-4) | 152,376 × 1,122 | second mouse (Q6) |
| `Xenium_BreastCancer_Rep1_processed.h5ad` | 10x Genomics, Xenium FFPE Human Breast Cancer Rep1 (10xgenomics.com/datasets) | 164,075 × 313, 3 bands | second technology |
| `CosMx_Lung9Rep1_rawfix.h5ad` | NanoString CosMx SMI NSCLC Lung9_Rep1 (public S3 bucket) | 90,299 × 980, 3 bands | third technology |

MERFISH and the second mouse are built fully by the script. For Xenium and CosMx the script downloads the raw files
and then the two preprocessing notebooks (`data/preprocess_xenium.ipynb`, `data/preprocess_cosmx.ipynb`, CPU,
Colab or Jupyter) package them; `data/fix_cosmx_counts.py` then restores raw integer counts for CosMx.
Every file has raw counts, positions in µm in `obsm["spatial"]`, and `obs["section"]`, `obs["class"]`.

## 4. Embeddings

All embeddings live in `emb/` as `<Model>_<Dataset>.npy` (cells × dimensions) plus `<Model>_<Dataset>_obs.npy`
(cell IDs in the same order, used to align rows). `<Dataset>` is `Zhuang-ABCA-4`, `Xenium-BreastCancer` or
`CosMx-Lung9Rep1` (the notebooks of the late models write `Xenium_BreastCancer_Rep1` / `CosMx_Lung9Rep1`;
both spellings are accepted). Every foundation model is used **zero-shot**, with **genes only**; only the
position-aware methods (Novae, BANKSY, STAGATE, GraphST) see positions.

| Model | Made by | Where it runs | Member |
|---|---|---|---|
| PCA-HVG, scVI, BANKSY | `bash run_experiments.sh baselines` (`embeddings/scvi_baseline.py`, `embeddings/banksy_baseline.py`, `experiments/prep_covet_inputs.py`) | CPU | Shubham |
| Nicheformer | `embeddings/nicheformer_merfish_colab.ipynb` (MERFISH, and the second mouse with `--dataset Zhuang-ABCA-3_matched`), `embeddings/nicheformer_xenium_cosmx_colab.ipynb`; both call `embeddings/nicheformer_embed.py` | Colab T4 | Shubham |
| UCE | `embeddings/uce_kaggle.ipynb` | Kaggle GPU | Shubham |
| scGPT | `embeddings/scgpt_kaggle.ipynb` | Kaggle GPU | Neha |
| scGPT-spatial | `embeddings/scgpt_spatial_kaggle.ipynb` | Kaggle GPU | Neha |
| Novae | `embeddings/novae.ipynb` | GPU | Atharva |
| CellPLM | `embeddings/cellplm.ipynb` | GPU | Atharva |
| Geneformer | `embeddings/embed_geneformer.py` | Colab GPU | Aman |
| STAGATE | `embeddings/embed_stagate.py` | Colab GPU | Aman |
| GraphST | `embeddings/embed_graphst.py` | Colab GPU | Aman |

Notes for the GPU steps:
* Run `bash run_experiments.sh baselines` first: it also writes `data/Xenium_BreastCancer_Rep1_counts.h5ad` and
  `data/CosMx_Lung9Rep1_counts.h5ad` (raw counts in `X`), which the GPU notebooks read.
* The Geneformer, STAGATE and GraphST scripts read `$DATA_DIR` and write `$OUT_DIR`
  (`DATA_DIR=data OUT_DIR=emb python embeddings/embed_stagate.py`).
* The two scGPT notebooks are set to CosMx; for MERFISH or Xenium change `H5AD_PATH` and the output name at the top.
* UCE saves the embedding in two halves (Kaggle's 400 MB file limit); join them with `np.concatenate`.
* Nicheformer needs the pretrained checkpoint (Mendeley link in github.com/theislab/nicheformer) and the mouse→human
  ortholog table `data/orthologs_mouse_human.csv` (`python data/get_orthologs.py`).

## 5. Full run: every experiment

```bash
bash run_experiments.sh all                     # or one or more stages, e.g.  bash run_experiments.sh merfish tests
```

`run_experiments.sh` runs each stage below in turn, writes one log per command to `logs/`, skips embeddings that
are missing (with a warning), and writes to `results/`. A full run takes many hours on a laptop; single stages can be run on their own.

| Stage | What it computes | Report | Output in `results/` |
|---|---|---|---|
| `baselines` | scVI, BANKSY (λ = 0.2, 0.8) and PCA-HVG embeddings; raw-count copies of Xenium/CosMx | Methods | `emb/`, `data/*_counts.h5ad` |
| `merfish` | core benchmark (class and subclass labels), BANKSY, blur control | Q1, Q2, Q4, Table 1, Fig 2, Fig 3a | `core_class/`, `core_subclass/`, `a4_banksy_*/`, `a6_blur/` |
| `xenium` | core benchmark and blur control on Xenium | Q1, Q4, Table 1, Fig 2 | `xenium_core_class/`, `xenium_blur/` |
| `cosmx` | core benchmark and blur control on CosMx | Q1, Q4, Table 1, Fig 2 | `cosmx_core_class/`, `cosmx_blur/` |
| `covet` | second metric, COVET (gene–gene covariance of the neighbourhood), with `scoring/score.py` | Table 1 | `a5_score_fixed/`, `xenium_covet/`, `cosmx_covet/` |
| `tests` | within-type JS W, equivalence with scVI, spike-in, +neighbours, look-alike distance, niche prediction | Q2, Q3, Q7, Q8, Table 2, Fig 3b-c | `extra_tests/`, `extra_tests2/`, `extra_tests3/` |
| `readers` | MLP reader (3 seeds, other training slice, shuffled positions, fewer training cells) | Q5, Table 2 | `a3_reader/`, `a3_reader_uce/`, `reader_xen_cosmx/` |
| `finetune` | linear and MLP reader on frozen scVI / Nicheformer (the baseline for the fine-tune) | Q5, Table 2 | `finetune/` |
| `two_section` | slice-to-slice mapping with scVI, gimVI, Tangram and every embedding | Q6, Table 2 | `two_section_Zhuang-ABCA-4_class/` |
| `two_mouse` | second mouse: core benchmark, niches, mouse-to-mouse mapping | Q6, Table 2 | `two_mouse/` |
| `late_models` | Geneformer, STAGATE, GraphST, Novae, CellPLM, raw-count CosMx scGPT through all tests | Q1–Q8, Table 1 | `new_models/` |
| `summaries` | summary tables, k-sweep (Table 3), then the quick check of section 2 | all | `k_all/`, `figures/output/` |

The Nicheformer fine-tune itself (Q5) needs a GPU: `experiments/nicheformer_finetune_colab.ipynb` runs
`experiments/nicheformer_finetune.py` and `experiments/finetune_knn_score.py`. Its test score (0.102) was read from
that run's output and is the only number typed into `figures/make_tables.py`.
Tangram (`--tangram` in the `two_section` stage) needs `pip install tangram-sc`.

## 6. Folder structure and every file

```
code/
├── README.md                this file
├── requirements.txt         pinned CPU packages
├── run_experiments.sh       runs every CPU experiment, stage by stage (section 5)
├── data/                    download and preprocessing of the four datasets
├── embeddings/              how each model's embedding was made
├── spatialbench/            the shared scoring library (neighbours, metrics)
├── scoring/                 stand-alone scorer with the COVET metric
├── experiments/             one script per experiment of the report
├── figures/                 report figures and tables, built from results/
├── results/                 saved result tables of the full run (small CSV/JSON)
└── tests/                   unit tests of the framework
```

**`data/`**

| File | Purpose |
|---|---|
| `download_data.sh` | downloads the public raw data and builds the `.h5ad` files (section 3) |
| `prep_merfish.py` | downloads Zhuang-ABCA-4 from the Allen bucket; keeps raw counts, labels, x/y in µm |
| `prep_mouse2.py` | picks the three Zhuang-ABCA-3 slices whose cell-class mix matches the ABCA-4 slices |
| `preprocess_xenium.ipynb` | Xenium raw files → `Xenium_BreastCancer_Rep1_processed.h5ad` (QC, Leiden clusters named by marker genes = cell types, 3 bands) |
| `preprocess_cosmx.ipynb` | CosMx raw files → `CosMx_Lung9Rep1_processed.h5ad` (QC, NanoString cell types, 3 bands) |
| `fix_cosmx_counts.py` | restores raw integer counts in the CosMx file → `CosMx_Lung9Rep1_rawfix.h5ad` |
| `get_orthologs.py` | mouse → human gene table for Nicheformer (Ensembl) |

**`embeddings/`** (see the table in section 4)

| File | Purpose |
|---|---|
| `scvi_baseline.py` | scVI, 30-d latent, raw counts, one model over all sections |
| `banksy_baseline.py` | BANKSY: own genes + neighbour average + Gabor term, λ = 0.2 and 0.8, PCA to 20-d |
| `nicheformer_embed.py` | Nicheformer: tokenise genes, run the pretrained transformer, mean of gene tokens = 512-d |
| `nicheformer_merfish_colab.ipynb` | runs `nicheformer_embed.py` on MERFISH in Colab |
| `nicheformer_xenium_cosmx_colab.ipynb` | runs `nicheformer_embed.py` on Xenium or CosMx in Colab |
| `uce_kaggle.ipynb` | UCE (4-layer model) on Kaggle |
| `scgpt_kaggle.ipynb` | scGPT whole-human model, mean-pooled gene tokens |
| `scgpt_spatial_kaggle.ipynb` | scGPT-spatial, same recipe |
| `novae.ipynb` | Novae (brain model for MERFISH, human model for Xenium/CosMx); sees positions |
| `cellplm.ipynb` | CellPLM, released checkpoint |
| `embed_geneformer.py` | Geneformer V2-104M, second-to-last layer |
| `embed_stagate.py` | STAGATE, per section; sees positions |
| `embed_graphst.py` | GraphST, per section; sees positions |

**`spatialbench/`** (imported by every experiment)

| File | Purpose |
|---|---|
| `data.py` | loading, per-section handling, aligning an embedding to the cells by ID |
| `neighbors.py` | k nearest cells on the tissue and in the embedding (cosine) |
| `metrics.py` | neighbourhood type-mix vectors and the JS divergence |
| `embeddings.py` | baselines inside the framework: PCA-HVG, type-only oracle, random, positive control |
| `sweep.py` | scores every representation at every k |

**`scoring/`**

| File | Purpose |
|---|---|
| `score.py` | the team's stand-alone scorer: JS, neighbour overlap and the COVET metric for one embedding |
| `compare_models.py` | compares several `score.py` runs on the same cells |

**`experiments/`**

| File | Purpose | Report |
|---|---|---|
| `core_benchmark.py` | main test: JS at every k, same-type and real-neighbour share, within-type JS, all controls | Q1, Q2 |
| `blur_control.py` | spoils the type-only oracle step by step to see how much mixing types alone lowers JS | Q4 |
| `prep_covet_inputs.py` | raw-count copy of a dataset and its PCA-HVG embedding, for `score.py` | — |
| `within_type_tests.py` | within-type JS per cell, spike-in sensitivity test, equivalence data | Q3, Q7 |
| `within_type_summary.py` | equivalence with scVI (0.01 margin, bootstrap CI) and spike-in summary | Q3, Q7 |
| `neighbour_tests.py` | adds each embedding's neighbour average (as BANKSY does) and retests | Q8 |
| `distance_niche_tests.py` | tissue distance of look-alikes; prediction of 8 tissue niches | Q2, Q8 |
| `reader_probe.py` | linear or MLP reader that predicts the neighbourhood mix from the embedding | Q5 |
| `summarize_readers.py` | mean and spread of the readers over three seeds | Q5 |
| `nicheformer_finetune.py` | fine-tunes Nicheformer to predict the neighbourhood mix (GPU) | Q5 |
| `nicheformer_finetune_colab.ipynb` | runs the fine-tune and its k-NN rescoring in Colab | Q5 |
| `finetune_knn_score.py` | reruns the k-NN test on the fine-tuned embedding | Q5 |
| `two_section_mapping.py` | slice 1 positions hidden, slice 2 known: scVI, gimVI, Tangram, embeddings | Q6 |
| `two_mouse_mapping.py` | the same with a second mouse as reference | Q6 |
| `summarize_late_models.py` | one table for Geneformer, STAGATE, GraphST, Novae, CellPLM on all datasets | Table 1 |
| `equivalence_cosmx_scgpt_rerun.py` | equivalence for the raw-count CosMx scGPT / scGPT-spatial rerun | Q3 |
| `collect_k_sweep.py` | every method at every k on all datasets | Table 3 |

**`figures/`**

| File | Purpose |
|---|---|
| `build_results.py` | collects every number of the report into `output/results_master.csv` |
| `make_tables.py` | writes the report tables as LaTeX (`output/tables/`) |
| `make_figures.py` | draws Figure 2 (`fig_main`) and Figure 3 (`fig_checks`) |
| `output/` | the files these three scripts produced for the report |

**`results/`** holds the tables written by the stages of section 5 (folder names as in the stage table).
Large per-cell files (`.npz`, `.csv.gz`) and logs are left out to keep the submission small; a full run recreates them.

**`tests/test_framework.py`**: checks neighbours, metrics, alignment and the controls on small synthetic data.

## 7. Notes

* Cell-type labels: Allen taxonomy (MERFISH), NanoString's labels (CosMx), Leiden clusters of log-normalised
  expression named by marker genes (Xenium, `data/preprocess_xenium.ipynb`).
* Seeds are fixed (0, and 0–2 for the readers); bootstrap intervals use 1,000 resamples.
* The first CosMx scGPT / scGPT-spatial embeddings were made from log-normalised values; they were rebuilt from raw
  counts (`late_models` stage, `results/new_models/scgpt_cosmx_v2/`), and only the rebuilt ones are used in the report.
  `results/cosmx_core_class/` and `results/cosmx_covet/` still contain rows of the first version; the figure and
  table scripts do not read them.

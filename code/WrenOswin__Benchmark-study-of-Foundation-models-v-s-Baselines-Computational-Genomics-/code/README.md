# CS690 Project 4: Do Single-Cell Foundation Models Beat Simple Baselines?

A zero-shot benchmark of six single-cell foundation models (FMs) against four simple baselines, on three human
scRNA-seq datasets and seven evaluation tasks. Every model turns each cell into an embedding, and every task scores
all embeddings on exactly the same cells and splits.

**Team** (mentor: Prof. Hamim Zafar)

| name | roll number |
|---|---|
| Madhav Dwivedi | 261110034 |
| Rajkumar Chihar | 261110049 |
| Pratham Kumar Singh | 261110046 |
| Wren Oswin | 261110073 |

## Folder structure

```
CS690_Project4/
  README.md     this file
  slides/       presentation (PDF + PowerPoint source)
  report/       report.pdf
  code/         all code; code/README.md explains how to run it
```

## What was compared

| | |
|---|---|
| **Foundation models** | SCimilarity v1.1, TranscriptFormer (tf-exemplar), Tahoe-X1 1B, scGPT (whole-human), Geneformer V2-316M, UCE (33-layer) |
| **Baselines** | HVG+PCA, HVG+PCA+Harmony, scVI, scDREAMER |
| **Datasets** | hao-pbmc (Hao et al. 2021), heart-atlas (Litviňuková et al. 2020), immune-all-human (Luecken et al. 2022) |
| **Tasks** | 1 batch integration (scIB metrics) · 2 label transfer to held-out donors/studies · 3 novelty detection · 4 ablations (single nuclei vs whole cells; label granularity) · 5 layer probing · 6 cross-batch retrieval · 7 summary: FM vs best baseline |

The FMs are used zero-shot (no fine-tuning). For batch integration they are also scored after PCA-50 and after
PCA-50 + Harmony.

## How to reproduce

**On Kaggle (easiest):** import `code/Tasks/tasks.ipynb` into a new Kaggle notebook, turn **Internet on** in
Settings, and **Run All**. The first cell fetches the code and the precomputed embeddings from Kaggle
([wreno1/cgbench-code](https://www.kaggle.com/datasets/wreno1/cgbench-code),
[wreno1/cgbench-embeddings](https://www.kaggle.com/datasets/wreno1/cgbench-embeddings)) and then runs every task.

**Locally:** see [`code/README.md`](https://github.com/WrenOswin/Benchmark-study-of-Foundation-models-v-s-Baselines-Computational-Genomics-/blob/HEAD/code/README.md) for installation, downloading the embeddings (46.6 GB), the exact
commands, the data sources and the full code layout.

The figures are written to `code/Tasks/figures/` and the result tables to `code/Tasks/results/`. The main figure
is `code/Tasks/figures/7_fm_vs_best_baseline.png`.

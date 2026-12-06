# Phase 2: evaluation tasks

All tasks are in one notebook, [`tasks.ipynb`](https://github.com/WrenOswin/Benchmark-study-of-Foundation-models-v-s-Baselines-Computational-Genomics-/blob/HEAD/code/Tasks/tasks.ipynb) (kernel `cgbench: tasks`), which scores the
embeddings (`Embeddings/<model>/<dataset>.h5`) on the 3 datasets: hao-pbmc, heart-atlas, immune-all-human.
One section per task, in this order:

| section | task | question |
|---|---|---|
| 1 | batch integration | Do embeddings remove batch effects but keep cell types? FMs as-is, PCA-50, PCA-50 + Harmony |
| 2 | label transfer | Can a classifier trained on some donors/studies label unseen ones? |
| 3 | novelty detection | Are cell types the reference never saw flagged as new? |
| 4 | ablation: nuclei vs cells | (heart) Do labels transfer between single nuclei and whole cells? |
| 5 | ablation: label granularity | (hao) Do the rankings change at 8 / 30 / 57 cell types? |
| 6 | layer probing | Which layer of each FM holds cell-type and batch information? |
| 7 | retrieval | Do nearest neighbours in other batches have the same cell type? |
| 8 | summary | Where do the FMs beat the best baseline? (reads every result above) |

Each section starts with a description of exactly what it computes. The two setup cells at the top hold every
setting shared by the tasks; each section's own variables carry its task's prefix (`integ`, `transfer`, `novelty`,
`heart`, `hao`, `probe`, `retrieval`, `summary`), so a section can be re-run on its own after the setup cells.

## Running

See [`code/README.md`](https://github.com/WrenOswin/Benchmark-study-of-Foundation-models-v-s-Baselines-Computational-Genomics-/blob/HEAD/code/README.md) for running it on Kaggle or locally. Locally: `python setup_env.py tasks`
(in `code/`) once, then open `tasks.ipynb` on the `cgbench: tasks` kernel and **Run All** (or headless:
`python run_queue.py tasks Tasks/tasks.ipynb` in `code/`, using that environment's Python).

Settings are in `code/Tasks/.env` (the dataset list and folders come from `code/.env`).
Every task **resumes**: finished (dataset, embedding, …) rows in its results file are skipped, so a run can be
stopped and restarted. `OVERWRITE=true` recomputes. **Quick test:** `QUICK_TEST = True` in the setup cell
scores 2,000 cells per dataset and writes to `code/logs/quick_test/`, leaving the real results untouched.

## Embeddings scored

| group | embeddings |
|---|---|
| no batch correction | `hvg_pca`; the 6 FMs as-is (zero-shot); `<fm>_pca50` |
| batch-corrected | `hvg_pca_harmony`, `scvi`, `scdreamer`; `<fm>_pca50_harmony` |

`<fm>_pca50` / `<fm>_pca50_harmony` (the extended study) are made by the batch-integration section
(centred PCA to 50 dims; Harmony with the same version and settings as the `hvg_pca_harmony`
baseline) and saved in `Embeddings/` like any other model, so every task can use them.
Which embeddings each task scores is set by `*_VARIANTS` in `code/Tasks/.env`:
`core` = the 10 models as-is, `all` = core + the 12 derived FM versions (22 per dataset).
Every task uses `all`, so the FMs are compared with and without batch correction everywhere,
like the baselines. Exceptions: layer probing uses the FM layers plus the 10 models' final
embeddings (the derived versions have no layers).

## Shared protocol

* **Splits** (`code/common/cgbench/splits.py`, saved in `data/splits/`, identical for every embedding):
  * hao-pbmc: the dataset's own donor split, reference = train + val donors (P1, P3, P4, P5, P6, P8),
    query = test donors (P2, P7)
  * heart-atlas: held-out donors (≥ 20 % of cells), 3 seeds
  * immune-all-human: leave one study out (10X, Freytag, Oetjen, Sun, Villani)
  * random stratified splits for the in-distribution comparison and for layer probing
* **Classifiers** (`classify.py`): kNN (k = 15, Euclidean, majority vote) and logistic regression
  (standardised, `C` ∈ {0.01, 0.1, 1} chosen on a held-out part of the reference). Scores are
  macro-F1 and accuracy on query cells whose type exists in the reference.
* **Integration metrics** (`integration.py`): kBET, iLISI, graph connectivity and cLISI come from
  scib-metrics on one exact kNN graph (k = 90). Batch and cell-type ASW and the k-means NMI/ARI use
  the same definitions on multithreaded numpy/scikit-learn, because scib-metrics' JAX versions are
  very slow on Windows CPU (608 s vs 43 s for 33k cells × 1280 dims). The ASW values match
  scib-metrics exactly. NMI/ARI can differ in the second or third decimal (different k-means
  random starts).
* **Layer probes** (`classify.torch_logreg`): logistic regression with scikit-learn's objective, fitted
  on the GPU with PyTorch (matches scikit-learn to within 0.002 macro-F1, about 6× faster); `C` is chosen
  once per model and target on its middle layer and reused for all its layers.
* **Retrieval** (`retrieval.py`): cosine kNN; P@1, P@10, mAP@10 macro-averaged over cell types.

## Outputs

* `code/Tasks/results/<task>.csv`: tidy tables, one row per dataset × embedding × split × metric
* `code/Tasks/figures/*.png`

## Figures

Eleven main figures in `code/Tasks/figures/`, numbered in reading order. Batch integration gets the full
scIB table (all metrics, all 22 embeddings); every other task shows **only its most valuable metric**
for the 10 models as **bar charts**: one panel per dataset (or per direction / label level) plus a
panel for the mean.

| figure | metric |
|---|---|
| `1a_batch_integration_hao-pbmc.png`, `1b_..._heart-atlas.png`, `1c_..._immune-all-human.png` | all 8 scIB metrics + batch / cell-type / overall scores, one table per dataset, all 22 embeddings |
| `1_batch_integration_mean.png` | the same, mean over the 3 datasets |
| `2_label_transfer.png` | macro-F1 on unseen donors / studies (logistic regression) |
| `3_novelty.png` | AUROC for flagging a cell type the reference never saw (kNN distance) |
| `4a_ablation_nuclei_vs_cells.png` | heart: macro-F1 when reference and query are different technologies; panels Nuclei→Cells, Cells→Nuclei, mean |
| `4b_ablation_label_granularity.png` | hao: label-transfer macro-F1; panels l1 (8 types), l2 (30), l3 (57), mean |
| `5_layer_probing.png` | line plot: cell-type and batch probes across each FM's layers; baselines as reference lines |
| `6_retrieval.png` | mAP@10 across batches |
| `7_fm_vs_best_baseline.png` | **headline**: each FM (zero-shot) minus the best baseline on every task × dataset (blue = FM wins), with the number of wins |

How to read the bar charts (`2_`, `3_`, `4a`, `4b`, `6_`):

* panels: hao-pbmc | heart-atlas | immune-all-human | mean of the 3 (shaded); same rows in every panel
  (4a: one panel per direction; 4b: one panel per label level)
* colour = model (FMs coloured, baselines grey); each bar is labelled with its value and rank (#1 = best)
* error bars = s.d. over the held-out splits (label transfer), left-out cell types (novelty) or
  query batches (retrieval); the number is in each panel title (no bar = a single split, e.g. hao's
  one donor split in label transfer)
* the **dashed line is the best baseline**: an FM bar that passes it beats every baseline

How to read the batch-integration tables (`1_`, `1a`–`1c`):

* rows always in the same order: the baselines, a line, then the FMs; colour swatch = model
* **Rank** column (bold = top 3)
* **circles** = the metric on each dataset (or level / direction); **bar** = their mean
* circle area / bar length = the score; colour = rank in the column (darker = better)
* the **black tick in each bar is the best baseline**: an FM bar that passes it beats every baseline

`figures/supplementary/` holds the per-cell-type F1 heatmaps and an
overview table of every task, dataset and embedding. All other scores (kNN, accuracy, P@1, NMI/ARI per
level, the FM PCA-50 / Harmony versions outside integration, …) are in the results CSVs and the
tables each section displays.

## Expected run times (this laptop, CPU)

Batch integration is the slowest: about 1 min per 50-dim embedding and up to about 10 min per
2048-dim FM embedding on a 100k-cell dataset. The other tasks are mostly classifier fits.
Logistic regression on high-dimensional FM embeddings dominates there.

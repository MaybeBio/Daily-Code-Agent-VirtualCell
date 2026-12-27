

This page explains how spaGFM scores the quality of cell-level embeddings for **unsupervised clustering** and **supervised label transfer** — the two canonical evaluation tasks for spatial transcriptomics foundation models. It covers the metric dispatch core in `metric_eval.py`, the three downstream evaluation strategies (`kmeans_node`, `knn_node`, `linear_probe_node`) in `model_downstream.py`, and how the command-line evaluation harness stitches metrics, splits, and filtering together. If you want the broader benchmarking workflow (which checkpoints to evaluate, how embeddings are produced), start with [Downstream Task Benchmarking](19-downstream-task-benchmarking); this page zooms into the *scoring layer* of that pipeline.

## Metric Taxonomy and Module Interaction

spaGFM organizes all evaluation metrics into three families, declared as sets at the top of `model_downstream.py`. The **classification** family (`acc`, `acc_macro`, `f1`, `f1_macro`, `mcc`) and **regression** family (`rmse`, `mae`) serve supervised probes, while the **clustering** family (`ari`, `nmi`, `silhouette`) serves unsupervised evaluation. The downstream estimators enforce family membership: `kmeans_node` accepts *only* clustering metrics, while `knn_node` and `linear_probe_node` accept classification/regression metrics and explicitly reject clustering metrics.

```mermaid
graph TD
    subgraph metric_eval["metric_eval.py — metric dispatch"]
        EV["evaluate(pred, y, params, embeddings)"]
        EV --> ACC["acc / acc_macro<br/>torchmetrics Accuracy"]
        EV --> F1["f1 / f1_macro<br/>torchmetrics F1Score"]
        EV --> MCC["mcc<br/>MulticlassMatthewsCorrCoef"]
        EV --> ARI["ari<br/>sklearn adjusted_rand_score"]
        EV --> NMI["nmi<br/>sklearn normalized_mutual_info_score"]
        EV --> SIL["silhouette<br/>sklearn silhouette_score<br/>(uses embeddings, not y)"]
        EV --> REG["rmse / mae<br/>numpy, NaN-masked"]
    end
    subgraph estimators["model_downstream.py — estimators"]
        KM["kmeans_node"] -->|"CLUSTERING_METRICS only"| EV
        KNN["knn_node"] -->|"CLASSIFICATION ∪ REGRESSION"| EV
        LP["linear_probe_node"] -->|"CLASSIFICATION ∪ REGRESSION"| EV
    end
    CLI["CLI_evaluation.py"] --> KM & KNN & LP
```

A single string can carry multiple metric names separated by commas; `normalize_metric_names` splits it into a normalized list, and the first entry becomes the *primary metric* used for model selection across epochs and splits. This multi-metric bundle mechanism is what lets a single evaluation run report, say, `ari,nmi,silhouette` simultaneously without recomputing cluster assignments.

Sources: [metric_eval.py](spaGFM/stRoamer/utils/metric_eval.py#L6-L16), [metric_eval.py](spaGFM/stRoamer/utils/metric_eval.py#L19-L43), [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L15-L17), [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L49-L54), [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L57-L62)

## The Metric Implementations

All metric functions follow a common tensor-to-numpy convention before scoring. For classification metrics, `torchmetrics` estimators consume raw logits directly — `eval_acc` builds an `Accuracy(task="multiclass", num_classes=...)` sized from `y_pred.size(1)`, so predictions are expected as `[N, num_classes]` probability/logit tensors. For agreement-based metrics, the helper `_as_label_array` collapses multi-dimensional predictions via `argmax` and moves them to CPU numpy, because scikit-learn's `adjusted_rand_score` and `normalized_mutual_info_score` operate on flat integer label vectors.

The clustering metrics have one important asymmetry: **`eval_silhouette` ignores ground-truth labels entirely** and scores geometric cohesion of the predicted clusters inside the embedding space, raising a `ValueError` if embeddings were not supplied. It also guards against degenerate cases — fewer than 2 unique clusters, or as many clusters as cells — returning `float("nan")` instead of crashing. Regression metrics (`eval_rmse`, `eval_mae`) handle multi-task targets by averaging per-column scores while masking unlabeled entries with the classic `y == y` NaN check.

| Metric | Library | Input contract | Direction | Ground truth needed |
|---|---|---|---|---|
| `acc`, `acc_macro` | torchmetrics | logits `[N, C]` | higher better | yes |
| `f1`, `f1_macro` | torchmetrics | logits `[N, C]` | higher better | yes |
| `mcc` | torchmetrics | logits `[N, C]` | higher better | yes |
| `ari` | scikit-learn | labels `[N]` (argmax if 2D) | higher better | yes |
| `nmi` | scikit-learn | labels `[N]` (argmax if 2D) | higher better | yes |
| `silhouette` | scikit-learn | labels + embeddings `[N, D]` | higher better | no |
| `rmse`, `mae` | numpy | predictions (squeeze if 1-output) | lower better | yes |

Sources: [metric_eval.py](spaGFM/stRoamer/utils/metric_eval.py#L46-L49), [metric_eval.py](spaGFM/stRoamer/utils/metric_eval.py#L58-L68), [metric_eval.py](spaGFM/stRoamer/utils/metric_eval.py#L119-L137), [metric_eval.py](spaGFM/stRoamer/utils/metric_eval.py#L139-L177)

> [!TIP]
> ARI and NMI are **permutation-invariant**: they measure agreement between partitions, not label identity. This is why `kmeans_node` can compare raw cluster IDs against ground-truth cell types without any Hungarian/linear assignment matching step — a design that keeps the clustering evaluation path dependency-free.

## Clustering Evaluation: `kmeans_node`

`kmeans_node` is the only estimator wired to the clustering metric family. Its signature mirrors the supervised estimators — `kmeans_node(embeddings, y, splits, params, device)` — but splits play no role: clustering runs on the **full dataset**, and validation scores are reported as zeros to keep the summary schema uniform with the supervised estimators. Internally it performs five steps:

1. **Label encoding** — `_encode_class_labels` maps the sorted unique label values to contiguous indices and derives `num_classes` (also enforcing `output_dim` consistency).
2. **Cluster count** — defaults `kmeans_num_clusters` to the number of ground-truth classes, capped at the number of embeddings, with a hard floor of 2 clusters.
3. **PCA projection** — controlled by `PCA_embeddings` (enabled by default in the CLI) with `PCA_n_components` capped at 64; the projection only applies when the embedding dimension exceeds the component budget, and the PCA-transformed coordinates are also what `silhouette` scores use.
4. **Multi-seed KMeans runs** — `kmeans_num_runs` repetitions (default 10) each use `random_state = kmeans_random_state + run_idx`, with `n_init=10` and `max_iter=500` passed straight to scikit-learn.
5. **Aggregation** — `_summarize_metric_results` reports mean and standard deviation across runs, mirroring the split-repetition statistics of the supervised estimators.

```mermaid
flowchart LR
    E["embeddings<br/>[N, D]"] --> ENC["encode labels y<br/>→ num_classes"]
    ENC --> NC["k = kmeans_num_clusters<br/>default: #classes"]
    E --> PCA{"PCA_embeddings?"}
    PCA -->|yes| P["PCA → ≤64 dims"]
    PCA -->|no| K
    P --> K["KMeans × num_runs<br/>seed = base + run_idx"]
    NC --> K
    K --> M["per-run bundle:<br/>ari / nmi / silhouette"]
    M --> S["mean ± std over runs<br/>(val = 0, unsupervised)"]
```

Sources: [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L379-L442), [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L65-L92)

## Label Transfer Evaluation: `knn_node` and `linear_probe_node`

Label transfer treats embeddings as frozen features and measures how well a lightweight model trained on a reference partition recovers held-out labels. Both estimators share the same contract: labels are integer-encoded with `_encode_class_labels`, every metric in the bundle is evaluated on validation and test partitions each epoch (for the probe) or once (for kNN), and the best-validation-epoch test scores are aggregated across repeated splits as mean ± standard deviation.

**`linear_probe_node`** trains a single `nn.Linear(embedding_dim, num_classes)` classifier with Adam (hyperparameters `linear_probe_lr`, `linear_probe_weight_decay`, `linear_probe_epochs`), mini-batched at 200,000 samples. The loss branch is tri-modal: binary cross-entropy when `num_tasks` is set, MSE for regression metrics, and cross-entropy otherwise. After each epoch it re-scores validation and test sets and retains the scores from the epoch with the best primary-metric validation value — for regression, "better" flips to *lower* via `_is_better_metric`.

**`knn_node`** fits scikit-learn `KNeighborsClassifier` (or `KNeighborsRegressor`) on the training partition with configurable `k`, weights, and distance metric, then scores `predict_proba` outputs. A subtle but load-bearing detail: kNN's `predict_proba` only covers classes present in the training partition, so the estimator zero-pads the probability matrix back to the full `num_classes` width using `estimator.classes_` as the column index — guaranteeing that torchmetrics' `num_classes` check passes even under held-out-region splits where some labels never appear in training.

| Aspect | `linear_probe_node` | `knn_node` |
|---|---|---|
| Model | trainable linear head | non-parametric neighbor vote |
| Scored when | best-val epoch per split | single fit per split |
| Output form | logits (cross-entropy) | zero-padded probabilities |
| Cost drivers | `linear_probe_epochs` × splits | kNN fit + predict per split |
| Regression | supported (MSE loss) | supported (`KNeighborsRegressor`) |

Sources: [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L177-L287), [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L289-L376), [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L20-L46)

## The Evaluation Pipeline: Splits, Filtering, and Orchestration

The CLI harness (`CLI_evaluation.py`) turns saved embedding graphs into metric reports. Inputs come either as PyG-style `.pt` graph files or as raw `.h5ad` AnnData files (labels read from `obs`, embeddings from `obsm`, with string labels auto-encoded via `np.unique(..., return_inverse=True)`). Files are grouped into evaluation *steps* by the `step_\d+` pattern in their filenames, so checkpoint sweeps (e.g., different training steps) are evaluated as separate batches. Splits follow [Data Splitting Strategies](17-data-splitting-strategies): random masks at `low` (10/10), `median` (50/25), `high` (60/20), or `very_high` (80/10) ratios, repeated `split_repeat` times — or the spatially aware `fov_group` split, which k-means clusters FOV centroids into regions, holds out roughly a third as test, and drops train/val cells within `buffer_hops` graph hops of any test cell so that random-walk contexts never leak across the split boundary.

```mermaid
flowchart TD
    A["--embedding-dir/*suffix<br/>.pt graphs or .h5ad"] --> B["group by step_N<br/>(regex on filename)"]
    B --> C["load graphs,<br/>build dataset→label map"]
    C --> D["low-abundance label filter<br/>(dataset level)"]
    D --> E{"--method"}
    E -->|kmeans_node| F["splits = []<br/>full-dataset clustering"]
    E -->|knn / linear_probe| G{"--split"}
    G -->|fov_group| H["region split + hop buffer<br/>+ per-split label filter"]
    G -->|low/median/high/very_high| I["random masks ×<br/>split_repeat"]
    F & H & I --> J["estimator returns<br/>{metric: {val, test, std}}"]
    J --> K["save {step}_{method}_spaGFM_{metric}_stat.pt"]
```

Because spatial held-out regions can make a label nearly absent from the training regions, two layers of low-abundance filtering protect metric validity. At the **dataset level**, `filter_low_abundance_labels` removes cells belonging to labels that fail *both* thresholds — frequency below `min_label_ratio` (default 0.01) **and** count below `min_label_count` (default 100) — before splits are generated. At the **split level** (applied only under `fov_group`), `filter_split_labels` re-checks the rule against each split's training cells and shrinks the train/val/test masks to "learnable" labels, since a probe cannot learn a class it never sees and scoring it would register a guaranteed miss. Both safeguards are bypassed for regression metrics.

Sources: [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L43-L234), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L265-L337), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L410-L538), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L609-L613), [eval_filter.py](spaGFM/stRoamer/utils/eval_filter.py#L12-L136), [data_split.py](spaGFM/stRoamer/utils/data_split.py#L7-L96)

> [!TIP]
> The low-abundance rule is an **AND**, not an OR: a label is dropped only if its frequency is below `min_label_ratio` *and* its absolute count is below `min_label_count`. A rare-but-large population (e.g., 0.5% of 500k cells = 2,500 cells) survives the default filter, while a 50-cell sliver of a small dataset is removed. Tune `--min-label-ratio 0` to disable filtering entirely.

## Label Transfer in Practice: The Zero-Shot Tutorial Pattern

The bundled zero-shot tutorial demonstrates the canonical *cross-sample* label transfer that the CLI's within-dataset metrics approximate. Three CosMx lung replicates are embedded with `run_inference`, producing `adata.obsm['X_node_emb_wl_8']` (cell embeddings) and `adata.obsm['X_subgraph_emb_wl_8']` (neighborhood embeddings). Lung5_Rep1 serves as the reference; two scikit-learn `KNeighborsClassifier(n_neighbors=5, n_jobs=-1)` models are fit — one on cell-type labels over cell embeddings, one on niche labels over neighborhood embeddings — and predictions for Rep2/Rep3 are written back as `adata.obs['pred_cell_type']` and `adata.obs['pred_niche']`. Note the deliberate **embedding-to-task pairing**: microenvironment labels transfer from the neighborhood embedding rather than the cell embedding, exploiting the model's dual output streams described in [Dual Transformer Encoder Pipeline](8-dual-transformer-encoder-pipeline).

To quantify such transfers with this repo's tooling, run `CLI_evaluation.py` with `--method knn_node` and classification metrics (`acc,f1_macro,mcc`), or `--method kmeans_node` with `--metric ari,nmi,silhouette` for unsupervised cluster correspondence. The tutorial's spatial scatter visualization then serves as qualitative validation on top of the quantitative split-based scores.

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L321-L371), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L263-L266)

## Choosing Metrics and Interpreting Outputs

Metric selection is constrained by estimator family, so pick the pair together. For clustering studies, `ari` remains the standard for partition agreement with annotated cell types, `nmi` adds sensitivity to finer-grained structure, and `silhouette` provides a label-free geometric quality check that can be compared across datasets without annotations. For label transfer, prefer `f1_macro` or `acc_macro` when cell-type distributions are imbalanced — micro-average `f1` can be dominated by abundant populations like tumor epithelial cells. MCC is the most conservative single number under severe class imbalance.

Result artifacts follow the naming scheme `{step}_{method}_spaGFM_{metric}_stat.pt`, each holding a per-dataset dict with `val`, `test`, and their standard deviations aggregated over splits or KMeans runs; kmeans results always carry `val = 0` because clustering is unsupervised and selection-free. When comparing walk lengths or checkpoints, compare `test` means against `test_std` — and remember that under `fov_group` splits, scores are computed on the *same kept cells* across walk lengths only because the default 48-hop buffer exceeds any walk's reach at length 64.

Sources: [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L563-L613), [data_split.py](spaGFM/stRoamer/utils/data_split.py#L50-L96), [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L441-L442)

## Where to Go Next

- To see how embeddings fed into these metrics are produced zero-shot, continue with [Zero-Shot Embedding Extraction](18-zero-shot-embedding-extraction) and the benchmarking entry points in [Downstream Task Benchmarking](19-downstream-task-benchmarking).
- For the command-line flags referenced throughout this page (`--method`, `--metric`, `--split fov_group`, kmeans/PCA knobs), see [Command-Line Tools Reference](21-command-line-tools-reference).
- To understand why neighborhood embeddings transfer niche labels so well, revisit [Random Walk Neighborhood Serialization](7-random-walk-neighborhood-serialization) and [Dual Transformer Encoder Pipeline](8-dual-transformer-encoder-pipeline).
- For fine-tuned heads that learn task-specific readouts instead of frozen-embedding probes, see [Fine-Tuning Heads and Pooling Strategies](16-fine-tuning-heads-and-pooling-strategies).
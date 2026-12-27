

This page explains how spaGFM quantifies embedding quality on downstream supervised and unsupervised tasks. The benchmarking system operates entirely on **frozen embeddings**: after [Zero-Shot Embedding Extraction](18-zero-shot-embedding-extraction) or fine-tuned inference produces embedding files, this layer answers the question "how good are these vectors?" using three lightweight probe protocols (linear probe, kNN, k-means), a registry of ten metrics, and splitting strategies that include a spatially-aware protocol designed to prevent information leakage in tissue graphs. The entry point is `spaGFM/stRoamer/evaluation/CLI_evaluation.py`, which orchestrates loading, filtering, splitting, probing, and result persistence.

## Benchmarking Architecture Overview

The benchmarking layer sits downstream of inference and is deliberately decoupled from the model: it never loads a checkpoint, only the embedding tensors that inference persisted. This design means benchmarking is cheap (CPU-viable by default), reproducible, and reusable across any embedding source — spaGFM, scGPT, scConcept, or raw expression PCA — as long as the inputs follow the embedding-file contract.

```mermaid
flowchart LR
    A["CLI_inference.py<br/>(embedding extraction)"] -->|"*.pt graphs with<br/>node_emb / subgraph_emb<br/>or .h5ad with obsm keys"| B["Embedding directory<br/>(step_N_{dataset}_spaGFM.pt)"]
    B --> C["CLI_evaluation.py"]
    C --> D["Load + group by step_N regex"]
    D --> E["Low-abundance label filtering<br/>(ratio ∧ count rule)"]
    E --> F["Split generation ×N repeats<br/>(low/median/high/very_high/fov_group)"]
    F --> G{Probe method}
    G -->|linear_probe_node| H["nn.Linear + Adam<br/>best-val epoch"]
    G -->|knn_node| I["sklearn KNeighbors<br/>Classifier/Regressor"]
    G -->|kmeans_node| J["sklearn KMeans<br/>(+PCA, multi-seed)"]
    H --> K["metric_eval.evaluate()"]
    I --> K
    J --> K
    K --> L["{step}_{method}_spaGFM_{metric}_stat.pt"]
```

The pipeline's structure is visible in three cooperating modules: the CLI orchestrator handles discovery, filtering, splitting, and dispatch; `model_downstream.py` implements the three probe protocols; and `metric_eval.py` implements the metric registry they all funnel into.

Sources: [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L1-L40), [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L1-L18), [metric_eval.py](spaGFM/stRoamer/utils/metric_eval.py#L1-L43)

## The Inference → Evaluation File Contract

Benchmarking input is a directory of embedding files produced by [CLI_inference.py](21-command-line-tools-reference). The naming convention carries semantic weight: each output file is named `{checkpoint_basename}_{dataset}_{suffix}` (default suffix `spaGFM.pt`), so a checkpoint like `step_150000.pt` produces files whose names embed the training step.

```mermaid
flowchart LR
    A["checkpoint<br/>step_150000.pt"] --> B["inference output<br/>step_150000_{dataset}_spaGFM.pt"]
    B --> C{"regex (step_\d+)"}
    C -->|"match"| D["grouped by step_150000"]
    C -->|"no match"| E["grouped by file stem"]
    D --> F["One evaluation run scores<br/>every checkpoint group"]
```

`group_embedding_paths` globs `--embedding-dir` against `*{output_suffix}` and groups matches with the regex `(step_\d+)` — files sharing a checkpoint step are evaluated as one batch, enabling side-by-side checkpoint comparison (e.g., "did the model improve at step 150k vs step 50k?") in a single invocation. Files without a `step_N` token are grouped by their stem instead. Source: [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L324-L337)

Two input formats are accepted by `load_graph_file`:

| Format | Discovery | Labels | Embeddings | Dataset key |
|---|---|---|---|---|
| `.pt` (PyG graphs) | `torch.load(..., weights_only=False)` | graph attribute `--label-attr` | graph attribute `--embedding-attr` | graph attribute `--dataset-attr` |
| `.h5ad` (AnnData) | `anndata.read_h5ad` | `.obs[label_attr]` column | `.obsm[embedding_attr]` matrix | `.obs[dataset_attr]` column (must contain exactly one unique value per file) |

The `.h5ad` loader wraps everything in a `SimpleNamespace` that mimics a PyG graph, so both formats feed the identical downstream code path. The natural pairing with inference output is `.pt` graphs carrying `node_emb`/`subgraph_emb` attributes, or `.h5ad` files whose `obsm` keys follow the `X_node_emb_wl_{walk_length}` pattern written by inference.
Sources: [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L265-L321), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L102-L131)

> [!TIP]
> Because `--embedding-attr` is free-form, the same evaluation command can score `node_emb` (cell-level) and `subgraph_emb` (neighborhood-level) from the same directory by running twice with different attribute names — the log line per dataset records which attribute produced each score (`emb={args.embedding_attr}`). Source: [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L512-L520)

## The Three Probe Protocols

`model_downstream.py` defines three evaluation heads, each enforcing its own metric-family contract at entry:

| Protocol | Task type | Supported metrics | Uses splits? | Core estimator | Key hyperparameters |
|---|---|---|---|---|---|
| `linear_probe_node` | classification / multi-label / regression | `acc`, `acc_macro`, `f1`, `f1_macro`, `mcc`, `rmse`, `mae` | Yes (train/val/test) | `nn.Linear(d, C)` + Adam | lr (0.01), weight decay (0.001), epochs (100) |
| `knn_node` | classification / regression | `acc`, `acc_macro`, `f1`, `f1_macro`, `mcc`, `rmse`, `mae` | Yes (train/test, val scored) | `KNeighborsClassifier` / `KNeighborsRegressor` | k (5), batch size (2048) |
| `kmeans_node` | clustering | `ari`, `nmi`, `silhouette` only | No (full dataset) | `sklearn.KMeans` (+optional PCA) | num clusters (defaults to label count), n_init (10), max_iter (500), num_runs (10) |

The metric families are declared as module-level constants — `CLASSIFICATION_METRICS`, `REGRESSION_METRICS`, `CLUSTERING_METRICS` — and `_validate_metrics` rejects any mismatch, so a k-means run cannot accidentally request `f1_macro` and a linear probe cannot score clustering quality.
Sources: [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L15-L17), [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L57-L62)

### Linear probe

The linear probe is the canonical representation-quality benchmark: a single `nn.Linear` layer is trained on frozen train-split embeddings with mini-batch cross-entropy (classification), binary cross-entropy (multi-label via `num_tasks`), or MSE (regression). Per epoch, both validation and test splits are scored, and the checkpoint achieving the best validation score on the primary metric is retained — a form of epoch-level model selection that guards against reporting an overfit late epoch. Over `--split-repeat` independent splits (default 10), results are aggregated into mean ± standard deviation.
Sources: [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L177-L287), [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L214-L285)

String labels are handled transparently: `_encode_class_labels` sorts unique label values and remaps them to contiguous integer classes, validating against `output_dim`.
Sources: [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L20-L34)

### kNN probe

The kNN probe trains nothing — it fits a scikit-learn KNN estimator on train embeddings and predicts on val/test. Classification predictions are probability vectors padded to the full class count (so `torchmetrics` always sees a `num_classes`-wide distribution even when some classes are absent from a split's training cells); regression uses `KNeighborsRegressor` directly. Because there is no training loop, every split is scored once and all splits contribute directly to the mean ± std.
Sources: [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L289-L376)

### k-means probe

The k-means probe clusters the **full dataset** with no train/test distinction — evaluation is intrinsic quality of the embedding's cluster geometry. Two design details matter for reproducibility. First, PCA projection to at most 64 components is **enabled by default** (`--pca-embeddings` / `--no-pca-embeddings` toggle), which stabilizes Euclidean-distance clustering in high dimensions. Second, the probe runs `kmeans_num_runs` full-dataset clusterings with incrementing seeds (`random_state + run_idx`) and reports mean ± std across runs — capturing the variance inherent in k-means initialization rather than a single lucky seed.
Sources: [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L379-L442), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L189-L207)

> [!TIP]
> k-means results are stored with `val = 0` placeholders and only `test` populated (the run-wise scores). Downstream aggregation code reading these `.pt` stat files should treat `val` as absent for clustering runs rather than as a zero score. Source: [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L441-L442)

## Metric Registry

All three probes converge on the single dispatch function `evaluate()` in `metric_eval.py`, which maps a metric name to its implementation:

| Family | Metric | Backend | Notes |
|---|---|---|---|
| Classification | `acc` | torchmetrics `Accuracy` | multiclass, micro average |
| Classification | `acc_macro` | torchmetrics `Accuracy` | macro average over classes |
| Classification | `f1` | torchmetrics `F1Score` | multiclass |
| Classification | `f1_macro` | torchmetrics `F1Score` | macro average (default CLI metric) |
| Classification | `mcc` | torchmetrics `MulticlassMatthewsCorrCoef` | chance-corrected correlation |
| Clustering | `ari` | sklearn `adjusted_rand_score` | permutation-invariant label agreement |
| Clustering | `nmi` | sklearn `normalized_mutual_info_score` | information-theoretic agreement |
| Clustering | `silhouette` | sklearn `silhouette_score` | **requires embeddings** passed to `evaluate()` |
| Regression | `rmse` | NumPy | NaN-aware: per-column masking of unlabeled entries |
| Regression | `mae` | NumPy | NaN-aware, same masking scheme |

Silhouette is the only metric consuming the embedding matrix itself (it measures cluster cohesion/separation in the original space), and `kmeans_node` is the only probe that passes embeddings into the evaluation call. Source: [metric_eval.py](spaGFM/stRoamer/utils/metric_eval.py#L19-L43), [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L428-L437)

The `--metric` flag accepts a comma-separated list (e.g., `--metric "f1_macro,mcc"`); `normalize_metric_names` splits it, the first entry becomes the **primary metric** driving model selection (best-epoch choice in the linear probe) and the output filename, while all listed metrics are computed and nested under a `metrics` dict in the result.
Sources: [metric_eval.py](spaGFM/stRoamer/utils/metric_eval.py#L6-L16), [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L65-L100)

## Data Splitting and Spatial Leakage Control

`get_split` implements five strategies. Four are cell-level random splits with different label budgets; the fifth, `fov_group`, is a spatially-aware protocol unique to spatial-omics benchmarking:

| Setting | Train | Val | Test (remainder) | Mechanism |
|---|---|---|---|---|
| `low` | 10% | 10% | 80% | random permutation of cells |
| `median` | 50% | 25% | 25% | random |
| `high` | 60% | 20% | 20% | random |
| `very_high` | 80% | 10% | 10% | random |
| `fov_group` | remaining regions | ~1 region | ~1/3 of regions | spatial region hold-out + graph-hop buffer |

Random splits are appropriate when cells are independent samples, but in spatial transcriptomics neighboring cells share microenvironments — and worse, spaGFM's embeddings are built from **random walks over the tissue graph**, so a test cell's walk may literally visit training cells. The `fov_group` protocol addresses both. Source: [data_split.py](spaGFM/stRoamer/utils/data_split.py#L7-L42)

```mermaid
flowchart TD
    A["FOV centroids<br/>(mean cell coords per FOV)"] --> B["KMeans → n_regions<br/>contiguous regions"]
    B --> C["Random region assignment:<br/>~1/3 test, ~1/6 val, rest train"]
    C --> D["Dijkstra multi-source from test cells<br/>limit = buffer_hops (48)"]
    D --> E["Drop train/val cells within<br/>48 graph hops of any test cell"]
    E --> F["Final masks:<br/>train / val / test, mutually leak-free"]
```

The buffer of 48 hops is not arbitrary: the docstring records that across 128 random walks per cell, 99% of cells reach within 24 hops at walk length 64, so 48 = 2 × 24 guarantees that *no walk* of a training cell visits a test cell for every supported walk length. This makes all walk-length settings scoreable on identical cell populations. If the buffered split leaves no train or val cells, the function raises immediately with guidance to reduce regions or buffer size. Source: [data_split.py](spaGFM/stRoamer/utils/data_split.py#L50-L96)

The CLI exposes `--split fov_group` with `--split-n-regions` (default 4) and `--split-buffer-hops` (default 48); region layouts are redrawn per split repeat, and the buffer is applied after intersecting with the label-filter keep mask.
Sources: [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L87-L98), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L460-L480)

## Label Filtering Rules

Benchmarking applies a two-tier low-abundance filter to avoid scoring labels that probes cannot reasonably learn:

1. **Dataset-level** (`filter_low_abundance_labels`): a label is removed only if it fails *both* thresholds — frequency below `--min-label-ratio` (default 0.01) **and** absolute count below `--min-label-count` (default 100). All instances carrying removed labels are dropped along with their embeddings, keeping the two matrices row-aligned. The AND semantics mean abundant-but-rare-in-absolute-terms labels (or vice versa) survive. Source: [eval_filter.py](spaGFM/stRoamer/utils/eval_filter.py#L88-L114), [eval_filter.py](spaGFM/stRoamer/utils/eval_filter.py#L40-L43)

2. **Split-level** (`filter_split_labels`): applied per split under `fov_group`. A label present in the dataset may be absent from the training regions of a particular layout; since a probe cannot learn an unrepresented label, it would be scored as a guaranteed miss. The rule recomputes the ratio/count test against *that split's training cells only* and masks affected labels out of train, val, and test for that split — so different repeats may legitimately score slightly different label subsets. Source: [eval_filter.py](spaGFM/stRoamer/utils/eval_filter.py#L117-L136)

Regression metrics bypass filtering entirely (there are no "rare labels" for continuous targets), and the CLI logs this explicitly when `--min-label-ratio` is ignored.
Sources: [eval_filter.py](spaGFM/stRoamer/utils/eval_filter.py#L21-L22), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L563-L570)

## Running a Benchmark End to End

The complete workflow couples two CLIs. Inference first persists embeddings; evaluation then consumes the directory:

```mermaid
flowchart TD
    A["Step 1: extract embeddings<br/>python CLI_inference.py --model-pattern .../step_150000.pt<br/>--graph-paths test1.pt test2.pt --save-path emb/"] 
    A --> B["emb/step_150000_dataset1_spaGFM.pt<br/>emb/step_150000_dataset2_spaGFM.pt"]
    B --> C["Step 2: benchmark<br/>python CLI_evaluation.py --embedding-dir emb/<br/>--output-suffix spaGFM.pt --save-path results/<br/>--method linear_probe_node --label-attr celltype<br/>--embedding-attr node_emb --split low"]
    C --> D["results/step_150000_linear_probe_node_spaGFM_f1_macro_stat.pt"]
```

Command examples for the three protocols:

```bash
# Linear probe (classification, macro F1)
python CLI_evaluation.py \
    --embedding-dir /path/to/corpus_full_317M_8_8 \
    --output-suffix spaGFM.pt \
    --save-path /path/to/output \
    --method linear_probe_node \
    --label-attr celltype --embedding-attr node_emb

# kNN probe with 15 neighbors
python CLI_evaluation.py ... --method knn_node --knn-k 15

# k-means clustering with ARI + NMI (PCA disabled)
python CLI_evaluation.py ... --method kmeans_node --metric "ari,nmi" --no-pca-embeddings
```

The first example is the docstring's own reference invocation; the others show the method-specific knobs layered on the shared interface.
Sources: [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L4-L10), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L43-L234)

Each evaluation writes one stat file **per metric** following `{step_name}_{method}_spaGFM_{metric}_stat.pt` — so a multi-metric run produces parallel files, each containing a `{dataset: result}` dict for that metric alone. Source: [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L607-L613)

## Interpreting the Result Files

Every probe returns a summary dictionary with this shape (single-metric form):

```python
{
    "train": 0, "train_std": 0,
    "val": <mean over splits>,   "val_std": <std over splits>,
    "test": <mean over splits>,  "test_std": <std over splits>,
    "metric": "f1_macro",
}
```

The `train` fields are fixed placeholders — probes never train on test data, so training-set performance is not tracked. For multi-metric runs, the top level carries `{"metric": <primary>, "metrics": {name: <summary>, ...}}`, and the CLI's `build_metric_specific_results` unwraps this nesting when writing per-metric files. In the per-dataset logs, each line reports `val` and `test` to four decimals plus wall-clock time, which is useful for spotting datasets whose probe training dominates runtime.
Sources: [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L65-L92), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L394-L407), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L521-L529)

Reproducibility is anchored at two points: `set_seed(args.seed)` (default 2025) is re-invoked before each dataset's split generation, and probe-level randomness (Adam minibatch shuffling, region layout seeds, k-means seeds) flows from controlled seeds downstream of that point. Source: [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L455-L457)

## Where Benchmarking Fits in the Documentation

This page covered the evaluation mechanics. To go deeper:

- For how the embeddings being scored are produced in zero-shot mode, see [Zero-Shot Embedding Extraction](18-zero-shot-embedding-extraction); for the fine-tuned variant, [Fine-Tuning Inference Tutorial](5-fine-tuning-inference-tutorial).
- For the biological interpretation of clustering agreement scores (ARI/NMI) and label-transfer workflows, continue to [Clustering and Label Transfer Metrics](20-clustering-and-label-transfer-metrics).
- For the supervised alternative — training task-specific heads on top of the encoder rather than probing frozen embeddings — see [Fine-Tuning Heads and Pooling Strategies](16-fine-tuning-heads-and-pooling-strategies).
- For a consolidated flag reference for `CLI_evaluation.py` and companion CLIs, see [Command-Line Tools Reference](21-command-line-tools-reference).

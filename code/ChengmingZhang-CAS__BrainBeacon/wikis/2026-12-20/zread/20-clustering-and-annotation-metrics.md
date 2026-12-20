

BrainBeacon's evaluation system is built around a single principle: **every embedding method should be scored with the same, deterministic metric stack so results are directly comparable**. This page documents the metric library in `brainbeacon/evaluation/` — how clustering agreement, embedding quality, spatial coherence, and annotation accuracy are computed, how the Leiden clustering used inside benchmarks is controlled, and how the benchmark orchestrators wire everything together. All metric formulas and defaults below are verified against the source; nothing here is speculative.

Sources: [metrics.py](brainbeacon/evaluation/metrics.py#L1-L23), [clustering.py](brainbeacon/evaluation/clustering.py#L1-L18)

## Evaluation Module Architecture

The evaluation system splits into four layers: a **pure metric library** (`metrics.py`) that operates on NumPy arrays and knows nothing about AnnData; a **clustering engine** (`clustering.py`) that prepares embeddings, builds neighbor graphs, and runs Leiden; an **annotation benchmark** (`annotation.py`) that consumes the label-transfer classifiers from `label_transfer.py`; and a **visualization layer** (`plotting.py`) shared by both. The spatial metrics additionally depend on a reusable KNN spatial-graph cache to avoid recomputing neighborhoods for every metric.

```mermaid
flowchart TB
    subgraph orch["Benchmark Orchestrators"]
        EC["evaluate_clustering<br/>(clustering.py)"]
        ECP["_evaluate_clustering_precomputed<br/>(graph-reuse fast path)"]
        RA["annotation benchmark<br/>(annotation.py)"]
    end
    subgraph eng["Leiden Clustering Engine"]
        GL["_prepare_leiden_graph<br/>Scanpy neighbors graph"]
        SRS["_search_leiden_resolution<br/>binary search on resolution"]
    end
    subgraph lib["metrics.py — Metric Library"]
        CM["compute_clustering_metrics<br/>ARI / NMI / AMI / Purity ..."]
        EM["compute_embedding_metrics<br/>ASW"]
        SM["compute_spatial_metrics<br/>FIDE / Neighbor Agreement / Entropy"]
        SAM["compute_spatial_autocorr_metrics<br/>Moran's I / Geary's C"]
        US["compute_selected_metrics<br/>unified selector"]
    end
    subgraph infra["Shared Infrastructure"]
        SGC["precompute_spatial_graph<br/>KNN spatial cache"]
        LT["label_transfer.py<br/>KNN / Prototype / LogReg"]
        PL["plotting.py<br/>spatial / UMAP / metric plots"]
    end
    EC --> GL & SRS
    EC --> CM & EM & SM & SAM & PL
    ECP --> SRS & CM & EM
    RA --> LT
    SM & SAM --> SGC
    CM & EM & SM & SAM --> US
```

Four module-level defaults define which metrics run when none are requested: `DEFAULT_CLUSTERING_METRICS = ["ari", "nmi"]`, `DEFAULT_EMBEDDING_METRICS = ["asw"]`, `DEFAULT_SPATIAL_METRICS = ["neighbor_agreement", "label_entropy"]`, and `DEFAULT_SPATIAL_AUTOCORR_METRICS = ["moran_i", "local_moran_i", "geary_c"]`. These defaults are what `evaluate_clustering` computes unless you override them.

Sources: [metrics.py](brainbeacon/evaluation/metrics.py#L16-L23), [clustering.py](brainbeacon/evaluation/clustering.py#L10-L18), [annotation.py](brainbeacon/evaluation/annotation.py#L19)

## Clustering Agreement Metrics

`compute_clustering_metrics(y_true, y_pred, metrics)` compares predicted cluster assignments against ground-truth labels without requiring label alignment. It wraps scikit-learn's information-theoretic and pair-counting scores, plus a custom purity implementation built on a pandas cross-tabulation (maximum column count summed and divided by total cells).

| Metric key | Family | Direction | Notes |
|---|---|---|---|
| `ari` | Pair counting | Higher is better (0 = random, 1 = perfect) | Default; the headline benchmark number |
| `nmi` | Information theory | Higher is better | Default; not chance-adjusted |
| `ami` | Information theory | Higher is better | Chance-adjusted NMI |
| `homogeneity` | Information theory | Higher is better | Each cluster contains one class |
| `completeness` | Information theory | Higher is better | Each class in one cluster |
| `v_measure` | Information theory | Higher is better | Harmonic mean of the two above |
| `purity` | Majority vote (custom) | Higher is better | Computed via `pd.crosstab` of true vs. predicted |

Sources: [metrics.py](brainbeacon/evaluation/metrics.py#L418-L443), [metrics.py](brainbeacon/evaluation/metrics.py#L54-L62)

The purity helper builds a contingency table between true labels and predicted clusters, takes the dominant class count per predicted cluster, and normalizes by the total cell count — rewarding solutions where spatial clusters map cleanly onto biological identities even when cluster and label counts differ. Because ARI and NMI are the defaults, every method evaluated through `evaluate_clustering` carries at least these two scores in its result row, alongside bookkeeping fields such as `n_clusters_true`, `n_clusters_pred`, and the final Leiden `resolution`.

Sources: [metrics.py](brainbeacon/evaluation/metrics.py#L54-L62), [clustering.py](brainbeacon/evaluation/clustering.py#L538-L552)

## Embedding Quality: Silhouette (ASW)

`compute_embedding_metrics(X, labels, metrics)` measures geometric cluster separation directly in the embedding space. The only supported metric is `asw`, which delegates to `sklearn.metrics.silhouette_score`; the alias `silhouette` is transparently rewritten to `asw` for convenience. Two guard conditions return `NaN` instead of crashing: fewer than 2 unique labels, or a label count equal to the number of cells (each point its own cluster makes silhouette undefined or degenerate).

> [!TIP]
> In the clustering pipeline, ASW is computed on the **predicted** cluster labels against the method's embedding — `compute_embedding_metrics(X=X_emb, labels=y_pred)` — not on ground-truth labels. This makes ASW a measure of how internally coherent the Leiden partition is in embedding space, complementing ARI which measures agreement with biology.

Sources: [metrics.py](brainbeacon/evaluation/metrics.py#L450-L469), [clustering.py](brainbeacon/evaluation/clustering.py#L552-L553)

## Spatial Coherence Metrics

Spatial coherence metrics answer a different question: *do predicted labels form contiguous territories on the tissue?* All three metrics in `compute_spatial_metrics` share the same KNN spatial graph, built by `precompute_spatial_graph` from the `adata.obsm["spatial"]` coordinates with a default of 6 nearest neighbors (self excluded).

| Metric | Formula | Interpretation |
|---|---|---|
| `neighbor_agreement` | Fraction of (cell, neighbor) pairs with identical predicted labels | Per-cell view of label smoothness |
| `fide` | Fraction of undirected graph edges whose endpoints share a label | Edge-view spatial continuity score |
| `label_entropy` | Mean Shannon entropy of label distributions in each neighborhood | Lower is more spatially pure |

`neighbor_agreement` broadcasts the predicted label array over the KNN index matrix and compares, giving one boolean per directed neighbor relation. `fide` converts the same index matrix into undirected unique edges via `_knn_indices_to_edge_array` (sorting each row pair and deduplicating), then averages the same-label indicator over edges. `label_entropy` loops over neighborhoods, computes the empirical label distribution, and returns the mean entropy — a degenerate single-label prediction short-circuits to `0.0`.

Sources: [metrics.py](brainbeacon/evaluation/metrics.py#L69-L94), [metrics.py](brainbeacon/evaluation/metrics.py#L213-L254), [metrics.py](brainbeacon/evaluation/metrics.py#L476-L523)

> [!TIP]
> The spatial graph is a **cache, not a side effect**: `precompute_spatial_graph` returns a dict of `knn_indices`, flattened `row_idx`/`col_idx` edge arrays, and edge counts, which `_resolve_spatial_graph_cache` accepts directly. Both `evaluate_clustering` and the benchmark loop build this cache once per slice and pass it to *all* spatial metrics, reducing repeated `NearestNeighbors` fits to a single O(nk) graph construction per slice.

Sources: [metrics.py](brainbeacon/evaluation/metrics.py#L97-L141), [metrics.py](brainbeacon/evaluation/metrics.py#L144-L183), [clustering.py](brainbeacon/evaluation/clustering.py#L555-L578)

## Spatial Autocorrelation Metrics

`compute_spatial_autocorr_metrics` quantifies whether a signal varies smoothly across space, supporting two input modes: **continuous values** (e.g., a gene's expression) passed as `values`, or **discrete labels** (e.g., predicted clusters) passed as `labels`. Providing both raises an error; the two modes are mutually exclusive by design.

| Metric | Formula basis | Direction | Scope |
|---|---|---|---|
| `moran_i` | (n/S₀) · Σ zᵢzⱼ / Σ zᵢ² | Higher = stronger positive autocorrelation | Global |
| `local_moran_i` | Per-sample (zᵢ/m²) · Σⱼ∈N(i) zⱼ | Reported as the mean of local values | Local → aggregated |
| `geary_c` | ((n−1)/(2S₀)) · Σ (xᵢ−xⱼ)² / Σ zᵢ² | **Lower** = stronger positive autocorrelation | Global |

All three are computed from the cached directed KNN edge arrays in O(nk) by gathering `z[row_idx]` and `z[col_idx]` — no dense weight matrix is ever materialized. For the label mode, `_labels_to_one_vs_rest_matrix` converts discrete labels into a one-vs-rest indicator matrix, the chosen statistic is computed per indicator column (constant columns are skipped), and `_aggregate_autocorr_over_label_indicators` returns the mean across classes. This is how `evaluate_clustering` scores predicted clusters with Moran's I: each cluster becomes a binary spatial field whose autocorrelation measures how spatially compact that cluster is.

Sources: [metrics.py](brainbeacon/evaluation/metrics.py#L271-L367), [metrics.py](brainbeacon/evaluation/metrics.py#L370-L411), [metrics.py](brainbeacon/evaluation/metrics.py#L530-L611)

## The Leiden Resolution Search

Spatial benchmarks need cluster counts that are *comparable across methods*, so BrainBeacon does not fix a resolution — it searches for one. `cluster_leiden` accepts a `target_n_clusters`; `_search_leiden_resolution` then binary-searches the Leiden resolution parameter until the predicted cluster count lands within `tolerance = max(1, ⌈target × 0.1⌉)` of the target.

```mermaid
flowchart TD
    A["target_n_clusters<br/>(defaults to # ground-truth labels)"] --> B["init_resolution = max(0.1, target / 10)"]
    B --> C["Initial Leiden run"]
    C --> D{"within tolerance<br/>and ≥ 2 clusters?"}
    D -- "yes" --> H["Accept initial resolution"]
    D -- "no" --> E["Set bounds:<br/>too few clusters → [init, init × 5]<br/>too many → [init / 5, init]"]
    E --> F["Bisect: run Leiden at mid"]
    F --> G{"diff ≤ tolerance?"}
    G -- "yes" --> H
    G -- "no" --> I["Track best (min diff);<br/>narrow bounds toward target"]
    I --> F
    F -- "max_iterations = 10" --> H
```

Three implementation details matter for reproducibility. First, the neighbors graph is built once by `_prepare_leiden_graph` and passed as `adata_graph`, so all resolution trials reuse the same graph — only the Leiden resolution changes. Second, the search keeps the *best* candidate seen (minimum absolute difference, requiring ≥ 2 clusters), not merely the last trial, and records a full `history` of `(resolution, n_clusters, diff)` steps for diagnostics. Third, when `target_n_clusters` is not supplied, `evaluate_clustering` derives it from the number of unique ground-truth labels, which is what makes ARI values comparable across embedding methods on the same slice.

Sources: [clustering.py](brainbeacon/evaluation/clustering.py#L183-L205), [clustering.py](brainbeacon/evaluation/clustering.py#L255-L347), [clustering.py](brainbeacon/evaluation/clustering.py#L350-L403), [clustering.py](brainbeacon/evaluation/clustering.py#L493-L526)

## Annotation Metrics

The annotation benchmark measures label-transfer quality rather than clustering quality. `compute_metrics(y_true, y_pred)` in `annotation.py` returns four scikit-learn classification scores, recorded in a fixed column schema (`METRIC_COLS`) alongside rich metadata columns (`META_COLS`) describing the method, embedding variant, transfer configuration, case, slice, and train/test sizes.

| Column | Computation | Purpose |
|---|---|---|
| `Accuracy` | `accuracy_score` | Overall per-cell correctness |
| `F1_macro` | `f1_score(average="macro", zero_division=0)` | Unweighted mean over classes; robust to imbalance |
| `Precision_macro` | `precision_score(average="macro", zero_division=0)` | False-positive control per class |
| `Recall_macro` | `recall_score(average="macro", zero_division=0)` | False-negative control per class |

Macro averaging is a deliberate choice for cell-type annotation: rare subclasses contribute equally to the score, so a method cannot win by nailing abundant classes while ignoring rare ones. Predictions are produced by the evaluators in `label_transfer.py` — `run_label_transfer` dispatches to `native`/`hnsw`/`faiss` KNN voting, a `prototype` centroid classifier, or `logreg` — and `save_confusion_matrix` renders per-class error structure as a seaborn heatmap for diagnosis.

Sources: [annotation.py](brainbeacon/evaluation/annotation.py#L36-L56), [annotation.py](brainbeacon/evaluation/annotation.py#L476-L483), [label_transfer.py](brainbeacon/evaluation/label_transfer.py#L109-L117), [annotation.py](brainbeacon/evaluation/annotation.py#L486-L499)

The KNN voting path includes an optional `unassigned_threshold`: after predicting, it refits a weighted mean similarity over the top ⌈√K⌉ neighbors and flips predictions below the threshold to `"unassigned"` — a mechanism for abstention on out-of-distribution queries. Experimental protocols are controlled by `set_split`, which supports three modes: stratified `random` splits, `slice`-based splits (train on some tissue sections, test on others), and `fold`-based splits driven by a precomputed fold column; in all modes, labels not shared between train and test are filtered to keep metrics well-defined.

Sources: [label_transfer.py](brainbeacon/evaluation/label_transfer.py#L17-L49), [annotation.py](brainbeacon/evaluation/annotation.py#L301-L402)

## Benchmark Orchestration and Resumability

`evaluate_clustering` is the one-call entry point for a single slice: it resolves the embedding (either a stored `adata.obsm` key or an on-the-fly PCA baseline via `method_name="pca"`), builds the Leiden graph, runs the resolution search, and aggregates clustering, embedding, spatial, and autocorrelation scores into a single flat result dict. If spatial coordinates are absent, spatial keys are filled with `NaN` rather than omitted, so result frames always share a schema. Internally, the benchmark loop uses `_evaluate_clustering_precomputed`, which accepts a prebuilt graph and spatial cache to avoid re-doing that work per label key.

Sources: [clustering.py](brainbeacon/evaluation/clustering.py#L140-L176), [clustering.py](brainbeacon/evaluation/clustering.py#L441-L609), [clustering.py](brainbeacon/evaluation/clustering.py#L612-L784)

Long-running annotation benchmarks are **resumable by construction**: `make_result_key` builds a `(method, variant, transfer, label_key, emb_key)` tuple, `get_completed_result_keys` scans existing `"overall"` rows in prior result CSVs, and `merge_case_results` concatenates old and new frames, deduplicating on the composite key with `keep="last"` so freshly computed rows win. Pair-level CSVs under `results_by_pair/` are validated for completeness before reuse (`validate_pair_result_complete`), guarding against silently skipping missing results. Heavy BLAS work is throttled through `limited_thread_context`, configurable via the `BRAINBEACON_BENCHMARK_THREADS` environment variable (default 8). For an embedding-free sanity baseline, `add_hvg_baseline_embedding` computes a 1,000-HVG `seurat_v3` expression embedding that competes against model embeddings under identical metrics.

Sources: [annotation.py](brainbeacon/evaluation/annotation.py#L94-L137), [annotation.py](brainbeacon/evaluation/annotation.py#L151-L178), [annotation.py](brainbeacon/evaluation/annotation.py#L59-L67), [annotation.py](brainbeacon/evaluation/annotation.py#L181-L196)

Finally, `compute_selected_metrics` is the unified selector: it routes a flat metric-name list (e.g., `["ari", "asw", "fide", "moran_i"]`) to the right family-specific function, raising explicit errors when required inputs like `y_true`/`y_pred` are missing. Downstream aggregation uses `summarize_metrics`, which groups a results DataFrame (by `method` by default) and computes `mean`/`std` for every numeric metric column, producing the `<metric>_mean` / `<metric>_std` column pairs that `plotting.py`'s bar-chart renderer consumes.

Sources: [metrics.py](brainbeacon/evaluation/metrics.py#L618-L726), [metrics.py](brainbeacon/evaluation/metrics.py#L733-L764), [plotting.py](brainbeacon/evaluation/plotting.py#L99-L123)

## Metric Quick Reference and Next Steps

| Family | Function | Metric keys | Default set | Typical consumer |
|---|---|---|---|---|
| Clustering agreement | `compute_clustering_metrics` | ari, nmi, ami, homogeneity, completeness, v_measure, purity | ari, nmi | Clustering benchmarks |
| Embedding geometry | `compute_embedding_metrics` | asw (alias: silhouette) | asw | Clustering benchmarks |
| Spatial coherence | `compute_spatial_metrics` | fide, neighbor_agreement, label_entropy | neighbor_agreement, label_entropy | ST slice evaluation |
| Spatial autocorrelation | `compute_spatial_autocorr_metrics` | moran_i, local_moran_i, geary_c | moran_i, local_moran_i, geary_c | ST slices & gene signals |
| Annotation accuracy | `compute_metrics` (annotation) | Accuracy, F1_macro, Precision_macro, Recall_macro | all four | Label-transfer benchmarks |

For the end-to-end runnable versions of these benchmarks against public datasets — including the RAPIDS-accelerated neighbor construction for slices above 100k cells — continue to [Benchmark Scripts for Public Datasets](21-benchmark-scripts-for-public-datasets). To understand how the label vectors fed into the annotation metrics are produced (spatial anchors, centroid routing, and log-regression heads), see [Cell Label Transfer Methods](15-cell-label-transfer-methods), and for how those embeddings are generated from the model's readout heads, see [Pooling and Readout Strategies](14-pooling-and-readout-strategies). To interpret *why* a method earns its spatial scores rather than just *that* it does, continue to [Interpretability Analysis](22-interpretability-analysis).



The Benchmark Metrics Suite is the measurement layer of scfm-benchscope: it converts raw cell embeddings and patient-level predictions into the standardized scores used across every benchmark table and figure. The suite is organized into two parallel tracks — an **embedding track** that scores representation quality with scIB-derived biological conservation and batch-mixing metrics, and a **classification track** that scores patient-level downstream task performance (AUPRC, AUC, macro-F1, and friends). A shared **bootstrap protocol** quantifies sampling variance, and a **collection layer** folds everything into schema-tagged CSV/JSON exports for dashboards and paper figures.

Sources: [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L481-L538), [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L857-L942), [metrics_captions.md](analysis/embedding/metrics_captions.md#L1-L6)

## Suite Architecture at a Glance

The two tracks are deliberately decoupled. The embedding track consumes any `AnnData` carrying an `obsm` embedding and label/batch columns; the classification track consumes patient-level prediction frames produced by the `ClassifierPipeline` (which is documented in [Classification and Finetuning Tasks](12-classification-and-finetuning-tasks)). Both tracks converge in the reporting layer, where per-run CSVs are aggregated into `results/embedding.metrics.json` and `results/classification.metrics.json` (documented further in [Reporting and Comparison Tools](15-reporting-and-comparison-tools)).

```mermaid
flowchart TB
    subgraph ET["Embedding track"]
        A["AnnData + obsm[embedding]<br/>obs['label'], obs['batch']"] --> B["EmbeddingEvaluator<br/>(stratified subsample ≤ 10k cells)"]
        B --> C["eval_scib_metrics<br/>(kNN graph → scIB + scib-metrics)"]
        C --> D["embedding_metrics.csv per run"]
        D --> E["collect_metrics / bootstrap aggregation"]
        E --> F["embedding.metrics.json"]
    end
    subgraph CT["Classification track"]
        G["Patient-level predictions<br/>(vote / avg / MIL strategies)"] --> H["eval_classifier<br/>(AUC, AUPRC, F1, ...)"]
        H --> I["cls_metrics_{fold}.csv"]
        I --> J["classification.metrics.json"]
    end
```

Sources: [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L481-L538), [collect_metrics.py](src/scfm_cancer_eval/reporting/collect_metrics.py#L1-L18)

## Embedding Track: The `EmbeddingEvaluator` Contract

`EmbeddingEvaluator` is the single entry point for embedding scoring. It is constructed with an `AnnData`, the `embedding_key` under `obsm`, and a save directory; internally it fixes `batch_key='batch'` and `label_key='label'` as the canonical observation columns. Before any metric runs, it **auto-subsamples** to `sample_size=10000` cells using batch-stratified sampling (controllable via `auto_subsample` and `random_state`), then builds a lightweight throwaway `AnnData` — copying the embedding defensively through `_embedding_copy` — so that Scanpy's neighbors/Leiden bookkeeping never mutates caller-owned objects. The result is one `embedding_metrics{suffix}.csv` file keyed by embedding name.

Sources: [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L481-L538)

Inside `eval_scib_metrics`, computation follows a strict dependency order: a shared kNN graph (k=15, cosine) is built once with `_ensure_neighbors` (force-recomputing any stale graph), then every downstream metric reads from that single graph:

```mermaid
flowchart TB
    K["kNN graph: k=15, cosine<br/>(_ensure_neighbors)"] --> L["Leiden resolution grid search<br/>8 resolutions, maximize NMI"]
    L --> M["NMI_cluster/label, ARI_cluster/label,<br/>ASW_label, graph_conn"]
    K --> N{"multiple batches?"}
    N -- "yes" --> O["ASW_batch, batch_ASW, PCR_batch,<br/>iLISI, cLISI, kBET,<br/>knn_batch_purity, batch_pred_acc"]
    M --> P["avg_bio composite"]
    K --> Q["kNN label classifier<br/>(80/20 stratified split)"]
    Q --> R["kNN_label_acc, kNN_label_f1_macro,<br/>knn_label_purity"]
    O --> S["NaN filter → results_dict"]
    P --> S
    R --> S
```

Sources: [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L541-L578), [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L186-L224)

### Biological Conservation Metrics

These metrics answer: *does the embedding preserve cell-type structure?* NMI and ARI are computed between Leiden clusters and ground-truth labels; `ASW_label` is the scIB silhouette width on labels (Euclidean distance); `graph_conn` measures the fraction of each cell type remaining in one connected component of the kNN graph.

| Metric key | Definition | Direction |
|---|---|---|
| `NMI_cluster/label` | NMI between NMI-optimized Leiden clusters and labels | Higher better |
| `ARI_cluster/label` | Chance-adjusted Rand index at that same clustering | Higher better |
| `ASW_label` | scIB label silhouette width, scaled 0–1 | Higher better |
| `graph_conn` | Mean largest-connected-component fraction per cell type | Higher better |
| `knn_label_purity` | Mean fraction of k=15 neighbors sharing the cell's label | Higher better |
| `kNN_label_acc` / `kNN_label_f1_macro` | Distance-weighted kNN classifier on an 80/20 stratified holdout | Higher better |
| `cLISI` | Scaled cell-type local Inverse Simpson index via scib-metrics | Higher better |
| `avg_bio` | Mean of NMI, ARI, and ASW_label | Higher better |

> [!TIP]
> The resolution grid `DEFAULT_LEIDEN_RESOLUTIONS = (0.1 … 1.0)` is grid-searched per embedding to *maximize NMI*, and the winning resolution is recorded as `leiden_resolution` alongside `n_leiden_clusters`. This neutralizes a classic benchmarking bias where fixed-resolution clustering silently penalizes embeddings whose intrinsic granularity differs — every model is scored at its own best clustering.

Sources: [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L26-L35), [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L254-L309), [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L580-L595), [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L657-L664), [metrics_captions.md](analysis/embedding/metrics_captions.md#L7-L97)

### Batch Integration Metrics

Batch metrics are **conditionally computed**: the entire block only executes when `adata.obs[batch_key]` has more than one unique value, so single-dataset runs produce no misleading zeros. Directionality is the key subtlety here — mixing metrics disagree on whether higher is better, and `metrics_captions.md` records this explicitly for figure generation.

| Metric key | Definition | Direction |
|---|---|---|
| `ASW_batch` | Global silhouette width on batch labels | **Lower better** |
| `batch_ASW` | scIB `silhouette_batch`: per-cell-type batch overlap, scaled 0–1 | Higher better |
| `ASW_label/batch` | Same value as `batch_ASW` (legacy alias) | Higher better |
| `PCR_batch` | Variance-weighted R² of 50 PCs regressed on one-hot batch | **Lower better** |
| `iLISI` | Scaled local batch diversity (scib-metrics, JAX) | Higher better |
| `kBET` | Fraction of cells passing per-cell-type χ² batch-equivalence test (α=0.05) | Higher better |
| `knn_batch_purity` | Mean fraction of neighbors from the same batch | **Lower better** |
| `batch_pred_acc` | kNN classifier accuracy predicting batch from embedding | **Lower better** |

Notably, three implementations are **in-house rewrites rather than library calls**: `graph_connectivity` is reimplemented to avoid the deprecated `pd.value_counts`, PCR is computed with sklearn `PCA`/`TruncatedSVD` + `LinearRegression` to dodge Scanpy's `use_highly_variable` deprecation, and iLISI/cLISI/kBET come from the pure-Python/JAX `scib-metrics` package (with a graceful warning-and-skip if it is not installed) instead of the R-dependent scIB path.

Sources: [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L597-L655), [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L38-L58), [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L60-L166), [metrics_captions.md](analysis/embedding/metrics_captions.md#L99-L167)

> [!TIP]
> `eval_scib_metrics` strips all-NaN entries before returning (`results_dict = {k: v for ... if not np.isnan(v)}`). A missing key therefore means "not computable" (e.g., single-batch runs), never zero — any cross-model comparison code must treat absent keys as nulls, not as worst-case scores.

Sources: [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L717-L724)

## Classification Track: `eval_classifier`

`eval_classifier` scores patient-level predictions and returns two artifacts: a one-column `metrics_df` (indexed by metric name) and a full `classification_report` dict with rows forced for **every** class in `label_names` (`labels=all_labels`, `zero_division=0`), so rare classes never crash aggregation. Its threshold-free metrics are encoding-aware: binary tasks collapse a `(n, 2)` probability matrix to the positive-class column, while multiclass tasks use macro-averaged one-vs-rest AUROC and average precision. AUC/AUPRC additionally guard against degenerate folds — if only one class appears in the test split, they are left as `NaN` rather than raised.

| Metric | Binary handling | Multiclass handling | Averaging |
|---|---|---|---|
| `AUC` | ROC over positive-class score | `roc_auc_score(..., average='macro', multi_class='ovr')` | Macro |
| `AUPRC` | `average_precision_score` on positive-class score | Macro OvR on binarized labels | Macro |
| `F1` / `Precision` / `Recall` | Thresholded predicted labels | Same | Macro, `zero_division=0` |
| `Accuracy` | Exact-match fraction | Same | Frequency-weighted |

The companion `plot_classifier` renders the per-run diagnostic figure — raw and normalized confusion matrices plus one-vs-rest ROC and precision-recall curves — saved alongside metrics when `viz=True`.

Sources: [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L857-L942), [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L731-L802)

### Patient-Level Aggregation Strategies

Because cancer benchmarks score *patients*, not cells, cell-level embeddings must be collapsed per patient before `eval_classifier` runs. The metrics suite documents three strategies, each producing one prediction and one score per held-out patient per CV fold:

| Strategy | Mechanism | Classifier |
|---|---|---|
| `vote` | Cell-level predictions aggregated by majority vote (label) + mean probability (score) | Random Forest on cells |
| `avg` | Mean cell embedding per patient, classified directly | Random Forest on patients |
| `MIL` | Attention-based multi-instance learning over each patient's cell bag | `MILExperiment` |

Estimators are drawn from a fixed registry (`random_forest`, `logistic_regression`, `svc`) with pinned `random_state=42` for reproducible fits, and per-fold outputs land in `cls_predictions_{postfix}.csv`, `cls_metrics_{postfix}.csv`, and `cls_report_{postfix}.csv`. The full training/CV machinery is covered in [Classification and Finetuning Tasks](12-classification-and-finetuning-tasks); from the metrics perspective, the contract is simply: *patient-level `(y_test, y_pred, y_pred_score)` in, six metrics plus a per-class report out*.

Sources: [metrics_captions.md](analysis/classification/metrics_captions.md#L9-L33), [metrics_captions.md](analysis/classification/metrics_captions.md#L35-L90), [classify.py](src/scfm_cancer_eval/models/classify.py#L43-L69), [classify.py](src/scfm_cancer_eval/models/classify.py#L83-L102)

## Quantifying Variance: The Stratified Bootstrap Protocol

A single point estimate on one subsample is fragile, so the suite layers a repeated-subsample protocol on top of `EmbeddingEvaluator`. `run_subsampled_eval` draws `n_runs=10` stratified subsamples (default 10,000 cells) with deterministic seeds `base_seed + i`, evaluates the full embedding metric suite on each, and returns one row per repeat. Artifacts are written next to the run's `data.h5ad`: `embedding_bootstrap_runs.csv` (per-repeat metric rows), `embedding_bootstrap_meta.json` (the full protocol: `n_runs`, `sample_size`, `stratify_by`, `base_seed`, `n_jobs`), and — when a `results.json` exists — merged bootstrap statistics inside the run record itself. Stratification keys are chosen defensively: a composite `batch|label` key when both columns exist, falling back to `batch` alone.

```mermaid
flowchart LR
    A["run_dir/data.h5ad"] --> B["densify obsm embedding"]
    B --> C["pick stratify key<br/>(batch_label → batch)"]
    C --> D["for i in 0..n_runs-1:<br/>sample_adata(seed=base_seed+i)"]
    D --> E["EmbeddingEvaluator.evaluate()"]
    E --> F["embedding_bootstrap_runs.csv<br/>embedding_bootstrap_meta.json"]
    F --> G["merge into results.json"]
```

Sources: [embedding_bootstrap.py](src/scfm_cancer_eval/reporting/embedding_bootstrap.py#L1-L29), [embedding_bootstrap.py](src/scfm_cancer_eval/reporting/embedding_bootstrap.py#L32-L110), [embedding_bootstrap.py](src/scfm_cancer_eval/reporting/embedding_bootstrap.py#L131-L160)

## Aggregation into Dashboard Exports

The collection layer turns scattered per-run CSVs into the versioned exports the dashboards consume. `collect_embedding_metrics` recursively scans for `embedding_metrics.csv` files (filtered by a folder substring such as `cell_type`), and for each one joins the sibling `run_summary.json` to recover `run_id`, model, and experiment identifiers — malformed or missing summaries cause the run to be skipped with a stderr note rather than aborting the sweep. Rows are then annotated with `model_display`, `group`, and `exp_display` via the centralized `MODEL_NAME_MAP`/`EXPERIMENT_NAME_MAP`, and multi-embedding CSVs are flattened with `col::metric` composite keys. On the classification side, `CV_METRICS_FILENAMES` normalizes historical filename spellings (`vote_cv_metrics.csv` *and* `votecv_metrics.csv`) for all three strategies.

Export writing is centralized in `write_table_exports`, which emits CSV and JSON *from the same DataFrame* so they cannot diverge: the JSON wraps records in a schema envelope `{"schema": {"name", "version"}, "row_count", "records"}` and is written atomically. The batch bootstrap aggregator `create_bootstrap_metrics_bundle` extends this pattern across all run folders — resolving each model's embedding key via `get_embedding_key` (e.g., `geneformer → X_geneformer`) — and produces `embedding.metrics.mean/std/median.csv` plus a `bootstrap` mirror directory, in a format explicitly kept compatible with `docs/embeddings.html`.

Sources: [collect_metrics.py](src/scfm_cancer_eval/reporting/collect_metrics.py#L20-L24), [collect_metrics.py](src/scfm_cancer_eval/reporting/collect_metrics.py#L62-L86), [collect_metrics.py](src/scfm_cancer_eval/reporting/collect_metrics.py#L112-L200), [bootstrap_metrics.py](src/scfm_cancer_eval/reporting/bootstrap_metrics.py#L48-L65), [bootstrap_metrics.py](src/scfm_cancer_eval/reporting/bootstrap_metrics.py#L136-L172), [bootstrap_metrics.py](src/scfm_cancer_eval/reporting/bootstrap_metrics.py#L1-L6)

## Robustness Patterns for Heterogeneous Models

Because the suite must score embeddings from a dozen heterogeneous models without hand-holding, several defensive patterns recur throughout `eval.py`. Together they implement a *degradation ladder*: metrics degrade to `NaN` (and are subsequently dropped) instead of crashing a 20-model sweep halfway through.

| Pattern | Where | Behavior on failure |
|---|---|---|
| Sparse/object coercion | `_as_2d_array` | Densifies CSR tensors, unwraps 0-d object arrays, rejects non-2D embeddings |
| Tensor normalization | `_embedding_copy` | `torch.Tensor → cpu().numpy()`, sparse `.copy()`, defensive numpy copy |
| Graph conversion fallback | `_neighbors_results_for_scib_metrics` | If `convert_knn_graph_to_idx` fails on irregular sparsity, recomputes kNN via sklearn |
| Stratified split fallback | `_knn_label_prediction_metrics` | Falls back to unstratified split when classes are too rare |
| Single-batch guard | `eval_scib_metrics` / `_knn_batch_prediction_accuracy` | Skips batch block entirely / returns `NaN` for one batch |
| Optional dependency | scib-metrics import | Warns and skips iLISI/cLISI/kBET if not installed |
| Per-metric try/except | purity and kNN blocks | Logs `type(exc).__name__` and continues with remaining metrics |

Sources: [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L157-L204), [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L312-L340), [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L362-L380), [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L628-L655), [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L666-L715)

## Metric Direction Cheat Sheet

The canonical machine-readable definition of every metric — including prose captions used verbatim in figures — lives in the two `metrics_captions.md` files; the analysis notebooks ([Paper Figure Notebooks](24-paper-figure-notebooks)) read from these conventions rather than re-deriving directions.

| Family | Metric keys | Higher better? |
|---|---|---|
| Biology (embedding) | `NMI_cluster/label`, `ARI_cluster/label`, `ASW_label`, `graph_conn`, `avg_bio`, `knn_label_purity`, `kNN_label_acc`, `kNN_label_f1_macro`, `cLISI` | Yes |
| Biology (embedding) | `ASW_batch`, `PCR_batch`, `knn_batch_purity`, `batch_pred_acc` | **No** |
| Batch mixing (embedding) | `batch_ASW` (= `ASW_label/batch`), `iLISI`, `kBET` | Yes |
| Classification | `AUPRC`, `AUC`, `F1`, `Precision`, `Recall`, `Accuracy` | Yes (patient-level, macro-averaged) |

Sources: [metrics_captions.md](analysis/embedding/metrics_captions.md#L169-L204), [metrics_captions.md](analysis/classification/metrics_captions.md#L91-L127)

## Where to Go Next

To understand how experiments produce the `AnnData` and prediction artifacts these metrics consume, continue with [Experiment Runner Pipeline](7-experiment-runner-pipeline) and [Data Loading and Preprocessing](9-data-loading-and-preprocessing). For how per-run metric CSVs become the repository-level `results/*.metrics.json` exports and HTML dashboards, see [Results Schema and Provenance](14-results-schema-and-provenance) and [Reporting and Comparison Tools](15-reporting-and-comparison-tools). The finetuning-specific metric flows (frozen vs. fine-tuned Geneformer comparisons) are detailed in [Classification and Finetuning Tasks](12-classification-and-finetuning-tasks), and the figure-level consumption of these metrics in [Paper Figure Notebooks](24-paper-figure-notebooks).



Once evaluations complete, the reporting subsystem turns scattered `results.json` files into three publishable artifacts: an interactive HTML dashboard, portable JSON/CSV comparison tables, and dashboard-ready metric aggregates. This page covers the `scfm_cancer_eval.reporting` package — its discovery engine, comparison schema, self-contained HTML renderer, and the two specialized collection pipelines (`--collect` and `--bootstrap`) that feed the project's static dashboards. For the underlying `results.json` structure itself, see [Results Schema and Provenance](14-results-schema-and-provenance); for how runs earn an "accepted" review status, see [Scientific Review Gate](23-scientific-review-gate).

Sources: [reporting.md](docs/reporting.md#L1-L119), [__init__.py](src/scfm_cancer_eval/reporting/__init__.py#L1-L58)

## Architecture: Three Modes, One Package

The reporting layer follows a strict funnel architecture. Every entry point begins with **result discovery**, then branches into one of three output modes: the default comparison report, dashboard table collection, or embedding bootstrap aggregation. The default mode itself pipelines through two stages — comparison record construction and HTML rendering — while the specialized modes operate on raw evaluation CSVs instead of `results.json` files.

```mermaid
flowchart TD
    A["CLI / Python API input<br/>files, dirs, or output root"] --> B["discover_results()<br/>rglob results.json + validate"]
    B --> C{"RunSummary per file<br/>review_status, model_id"}
    C -->|default| D["build_comparison_records()<br/>1 record per evaluation"]
    D --> E["write_comparison_exports()<br/>comparison.json + .csv"]
    D --> F["write_html_report()<br/>self-contained report.html"]
    C -->|"--collect"| G["create_collect_metrics_bundle()<br/>CV/embedding CSV → dashboard tables"]
    C -->|"--bootstrap"| H["create_bootstrap_metrics_bundle()<br/>re-run subsampled evaluation"]
    E --> I["ReportBundle"]
    F --> I
    G --> J["docs/results/*.metrics.json<br/>static dashboard data"]
    H --> J
```

The package's public surface deliberately re-exports every stage so library callers can compose the same pipeline as the CLI: `discover_results`, `build_comparison_records`, `write_comparison_exports`, `render_html_report`, `create_report_bundle`, `create_collect_metrics_bundle`, and `create_bootstrap_metrics_bundle`.

Sources: [workflow.py](src/scfm_cancer_eval/reporting/workflow.py#L23-L50), [__init__.py](src/scfm_cancer_eval/reporting/__init__.py#L13-L58)

## Result Discovery: Recursion, Normalization, and Graceful Degradation

Discovery is the defensive entry gate of the entire reporting stack. `discover_results(roots, strict=False, accepted_only=False)` accepts any mix of `results.json` files and directories — directories are searched recursively via `rglob("results.json")` with duplicate paths deduplicated through a `set`. Files that fail to load are not fatal by default: each failure becomes a `DiscoveryIssue` (path + message) that travels alongside the valid results and surfaces later in both `comparison.json` and the HTML report's issues panel.

Sources: [discovery.py](src/scfm_cancer_eval/reporting/discovery.py#L88-L102), [discovery.py](src/scfm_cancer_eval/reporting/discovery.py#L107-L154), [reporting.md](docs/reporting.md#L37-L52)

Each valid file is normalized into a frozen `RunSummary` dataclass that extracts stable comparison keys from the run payload: `model_id` falls back through `embedding.method` → `embedding.model_id` → `"unknown"`, while `dataset_path` and `task_id` each try multiple payload locations before yielding `None`. Critically, discovery also loads the run's **scientific review status** via `load_run_review_status`, which is what enables publication filtering downstream. The review lifecycle that populates this field is documented in [Scientific Review Gate](23-scientific-review-gate).

Sources: [discovery.py](src/scfm_cancer_eval/reporting/discovery.py#L36-L79)

Two behavior switches control the funnel's strictness. With `--strict`, any load failure raises `ResultDiscoveryError` carrying all accumulated issues — appropriate when comparing a known-good set of runs. With `--accepted-only`, runs whose review status is not publishable are silently dropped before comparison; if nothing survives, the workflow raises `ValueError` with a distinct message distinguishing "no accepted review decisions" from "no valid results" — so an empty publication report can never masquerade as a discovery failure.

Sources: [discovery.py](src/scfm_cancer_eval/reporting/discovery.py#L23-L31), [workflow.py](src/scfm_cancer_eval/reporting/workflow.py#L33-L43), [reporting.md](docs/reporting.md#L25-L35)

## The Comparison Record: One Row Per Evaluation

The comparison layer flattens hierarchical run payloads into a stable tabular form. `build_comparison_records` emits **one `ComparisonRecord` per entry in a run's `evaluations` list** — so a run evaluating embedding + classification produces two rows sharing run-level metadata. A run with zero evaluations still produces exactly one row (kind `"run"`, empty metrics), keeping extraction-only and embedding-only runs visible in every export.

> [!TIP]
> The `metric__<name>` CSV convention is the interop contract: metrics are exploded into a union of sorted columns prefixed with `metric__`, so spreadsheet tools and downstream notebooks can reference `metric__silhouette` directly without parsing a nested JSON column. Non-scalar metric values are serialized as compact JSON strings inside their cell.

Sources: [comparison.py](src/scfm_cancer_eval/reporting/comparison.py#L21-L38), [comparison.py](src/scfm_cancer_eval/reporting/comparison.py#L47-L87), [comparison.py](src/scfm_cancer_eval/reporting/comparison.py#L116-L163)

| Field group | Fields | Provenance |
|---|---|---|
| Run identity | `run_id`, `run_status`, `review_status`, `results_path` | `RunSummary` / review loader |
| Comparison keys | `model_id`, `dataset_path`, `task_id` | extracted from payload inputs |
| Evaluation slice | `evaluation_kind`, `evaluation_variant`, `split`, `evaluation_status` | per-evaluation entry |
| Timing | `started_at`, `finished_at` | payload `run` section |
| Measurements | `metrics` (aggregate) | `evaluation.aggregate.metrics` |

Sources: [comparison.py](src/scfm_cancer_eval/reporting/comparison.py#L21-L38), [comparison.py](src/scfm_cancer_eval/reporting/comparison.py#L47-L70)

Exports are versioned and self-describing. `write_comparison_exports` produces `comparison.json` (schema `scfm_eval.comparison` v1.1.0) containing summary counts (`run_count`, `record_count`, `issue_count`, `review_status_counts`), the issues list, and all records — plus `comparison.csv` for spreadsheet consumption. Both files are written atomically, so a crashed report build never leaves a half-written export.

Sources: [comparison.py](src/scfm_cancer_eval/reporting/comparison.py#L17-L18), [comparison.py](src/scfm_cancer_eval/reporting/comparison.py#L89-L114), [comparison.py](src/scfm_cancer_eval/reporting/comparison.py#L165-L207)

## The Self-Contained HTML Report

`render_html_report` generates a **single-file, server-free** interactive dashboard: the entire comparison payload is embedded as JSON directly in the HTML, with `<`, `>`, and `&` escaped to Unicode escapes so the payload can never break out of its inline `<script>` context. There are no external dependencies, no build step, and no fetch calls — `report.html` opens correctly from any filesystem.

Sources: [html_report.py](src/scfm_cancer_eval/reporting/html_report.py#L17-L24), [reporting.md](docs/reporting.md#L10-L17)

The embedded vanilla-JS application provides filtering, sorting, and visualization:

| Feature | Mechanism | Notes |
|---|---|---|
| Text search | case-insensitive match over run_id, model, dataset, task, kind, review status | live on `input` |
| Facet filters | dropdowns for dataset, evaluation kind, review status | combined with search AND-wise |
| Click-to-sort | any column header toggles ↑/↓, nulls sorted last | numeric vs. locale-aware string compare |
| Metric bar chart | metric selector plots top-25 records by any numeric metric | horizontal bars, scaled to min/max |
| Status badges | `evaluation_status` rendered as pill; non-success uses failure styling | light/dark color-scheme aware |
| Issues panel | lists every skipped file with path + error message | hidden when discovery is clean |

Sources: [html_report.py](src/scfm_cancer_eval/reporting/html_report.py#L296-L331), [html_report.py](src/scfm_cancer_eval/reporting/html_report.py#L333-L375), [html_report.py](src/scfm_cancer_eval/reporting/html_report.py#L375-L430)

Because filtering, sorting, and charting all operate on the same embedded payload, the report is fully reproducible: `report.html`, `comparison.json`, and `comparison.csv` describe identical data snapshots produced by a single `create_report_bundle` call, which fails fast with `ValueError` if discovery yields zero valid runs.

Sources: [workflow.py](src/scfm_cancer_eval/reporting/workflow.py#L23-L50), [html_report.py](src/scfm_cancer_eval/reporting/html_report.py#L445-L460)

## Dashboard Table Collection (`--collect`)

The static site's dashboards load pre-aggregated tables rather than raw runs: `classification.html` loads `docs/results/classification.metrics.json` (falling back to CSV), and `embeddings.html` loads `docs/results/embedding_bootstrap/embedding.metrics.bootstrap.json`. The `--collect` mode bridges evaluation outputs to that contract by scanning for `embedding_metrics.csv` files and classification `*cv_metrics.csv` files under the output root, aggregating them into paired CSV/JSON tables with a schema envelope (`row_count` + records).

Sources: [reporting.md](docs/reporting.md#L54-L74), [collect_metrics.py](src/scfm_cancer_eval/reporting/collect_metrics.py#L65-L110)

Collection understands the finetuning task's three aggregation strategies — vote, average, and MIL — by accepting filename variants for each (`vote_cv_metrics.csv`, `mil_cv_metrics.csv`, etc.), and metadata columns (`Metrics`, `fold`) are excluded from metric aggregation. Because scans over large or mounted output trees are slow, the module emits flush-based progress logging at fixed intervals.

Sources: [collect_metrics.py](src/scfm_cancer_eval/reporting/collect_metrics.py#L24-L28), [collect_metrics.py](src/scfm_cancer_eval/reporting/collect_metrics.py#L88-L110)

Publication tables are not raw identifiers: `display_names.py` maps internal run names to paper-facing labels and model-family groups (e.g., `geneformer_V2-104M-i4096` → `GF-V2`, grouped alongside other Geneformer variants; experiments like `brca_pre_post` → "Treatment Naive vs Anti PD1"). This is the layer that makes dashboard rows match the manuscript's figure labels.

Sources: [display_names.py](src/scfm_cancer_eval/reporting/display_names.py#L6-L60), [collect_metrics.py](src/scfm_cancer_eval/reporting/collect_metrics.py#L107-L129)

## Bootstrap Embedding Metrics (`--bootstrap`)

Bootstrap mode is the only reporting pipeline that **re-runs evaluation** rather than just re-shaping stored results. For each run folder whose name matches the folder substring, it extracts the model name by splitting the path on an experiment marker that must appear at least twice, resolves the model's AnnData `obsm` key via a name-heuristic table (`pca` → `X_pca`, `scvi` → `X_scVI`, `geneformer` → `X_geneformer`, …), loads `data.h5ad`, densifies the embedding, and executes `n_runs` stratified subsampled evaluations at a fixed `sample_size` with a deterministic `base_seed`.

> [!TIP]
> Per-model failures never abort the batch: each exception is recorded to `failed_models.csv` (folder, model, embedding key, error type), and aggregation proceeds over successful models. The run only raises if *every* model failed — a deliberate trade-off favoring long unattended bootstrap sessions over strict all-or-nothing semantics.

Sources: [bootstrap_metrics.py](src/scfm_cancer_eval/reporting/bootstrap_metrics.py#L42-L104), [bootstrap_metrics.py](src/scfm_cancer_eval/reporting/bootstrap_metrics.py#L130-L228), [bootstrap_metrics.py](src/scfm_cancer_eval/reporting/bootstrap_metrics.py#L229-L298)

The output set mirrors the `embeddings.html` contract exactly: per-run artifacts (`RUNS_CSV`, `META_JSON`) mirrored into a `bootstrap/` subdirectory, aggregate tables `embedding.metrics.mean.csv`, `.std.csv`, `.median.csv`, and the combined `embedding.metrics.bootstrap.csv/.json` that the dashboard loads. By default the pipeline also merges bootstrap statistics back into each run's `results.json` (disable with `--no-merge-results`), keeping per-run provenance and dashboard data in sync.

Sources: [bootstrap_metrics.py](src/scfm_cancer_eval/reporting/bootstrap_metrics.py#L132-L144), [bootstrap_metrics.py](src/scfm_cancer_eval/reporting/bootstrap_metrics.py#L299-L329), [reporting.md](docs/reporting.md#L76-L86)

## CLI Command Reference

Both `scfm-eval report` and `scfm-eval compare` share the same option block; they differ only in input handling — `report` takes one output root (defaulting to `$SCFM_OUTPUT_PATH` or `./output`), while `compare` takes an explicit list of paths or run directories, searched recursively with duplicates ignored.

| Flag | Applies to | Default | Effect |
|---|---|---|---|
| `-o, --output` | all modes | `<root>/report` | destination for report/metric tables |
| `--strict` | report, compare | off | fail on any missing/invalid result |
| `--accepted-only` | report, compare | off | publish only accepted-review runs |
| `--title` | report, compare | `scFM evaluation report` | HTML report title |
| `--collect` / `--bootstrap` | report | mutually exclusive | switch output mode |
| `--kind` | `--collect` | `all` | restrict to `embedding` or `classification` |
| `--folder-substring` | collect, bootstrap | `cell_type` | path-component filter for run folders |
| `--score-col` | `--collect` | `randomforest` | preferred classifier column in CV metrics |
| `--experiment-marker` | `--bootstrap` | `brca_cell_type` | marker (×2) delimiting model id in path |
| `--n-runs`, `--sample-size` | `--bootstrap` | 10, 10000 | subsample repeats and cells per draw |
| `--base-seed`, `--n-jobs` | `--bootstrap` | 42, -1 | determinism and parallelism |
| `--no-merge-results` | `--bootstrap` | off | skip updating per-run `results.json` |

Sources: [cli.py](src/scfm_cancer_eval/cli.py#L17-L28), [cli.py](src/scfm_cancer_eval/cli.py#L45-L113), [cli.py](src/scfm_cancer_eval/cli.py#L137-L145), [cli.py](src/scfm_cancer_eval/cli.py#L337-L362)

```mermaid
flowchart LR
    CMD["scfm-eval report ROOT"] --> M{"mode flag?"}
    M -->|none| R["report.html<br/>+ comparison.json/.csv"]
    M -->|--collect| C["classification.metrics.*<br/>embedding.metrics.*"]
    M -->|--bootstrap| B["embedding_bootstrap/<br/>mean · std · median · bootstrap"]
    R --> P["open in browser"]
    C --> Q["copy to docs/results/"]
    B --> Q
    ALT["scfm-eval compare A B --strict"] --> R
```

Sources: [cli.py](src/scfm_cancer_eval/cli.py#L364-L446), [reporting.md](docs/reporting.md#L5-L35)

## Python API: Composing the Same Pipeline

Library callers bypass the CLI entirely and receive typed results. `create_report_bundle` returns a frozen `ReportBundle` exposing the `DiscoveryResult` (with `valid_count` and issues), the `ComparisonArtifacts` (JSON/CSV paths), and the `html_path` — enabling programmatic checks like asserting that every model appears in a published comparison before release.

```python
from scfm_cancer_eval.reporting import create_report_bundle

bundle = create_report_bundle(
    ["./output"],
    "./published-report",
    strict=False,
    title="Evaluation comparison",
)
print(bundle.html_path)
print(bundle.discovery.valid_count)
```

Sources: [workflow.py](src/scfm_cancer_eval/reporting/workflow.py#L10-L22), [reporting.md](docs/reporting.md#L101-L119)

Lower-level composition is equally supported: call `discover_results` once, then feed the `DiscoveryResult` into `build_comparison_records` → `build_comparison_payload` (for custom serialization) or straight into `write_html_report` / `write_comparison_exports` — the same decomposition the CLI handlers use internally.

Sources: [__init__.py](src/scfm_cancer_eval/reporting/__init__.py#L13-L58), [cli.py](src/scfm_cancer_eval/cli.py#L364-L386)

## Where This Fits in the Workflow

Reporting is the consumption side of the evaluation contract: it trusts whatever [Experiment Runner Pipeline](7-experiment-runner-pipeline) wrote and whatever the review gate decided, adding no metric computations of its own (bootstrap aside). Recommended reading progression: understand the data first in [Results Schema and Provenance](14-results-schema-and-provenance), then the acceptance filter in [Scientific Review Gate](23-scientific-review-gate). To see how these same metrics become publication figures, continue to [Paper Figure Notebooks](24-paper-figure-notebooks); for the metric definitions themselves, see [Benchmark Metrics Suite](11-benchmark-metrics-suite).

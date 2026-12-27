

The Experiment Runner Pipeline is the execution heart of scfm-benchscope: it takes a single composed experiment YAML and drives it through a fixed, observable sequence of stages — data loading, quality control, preprocessing, optional gene filtering, embedding extraction, visualization, embedding-quality evaluation, and classifier training — before emitting standardized run artifacts. The entire workflow is encapsulated in one orchestrating class, `Experiment`, in `src/scfm_cancer_eval/run/run_exp.py`, with entry points spanning shell scripts, a unified CLI, and a library API. This page explains how those layers connect, how each stage executes, and what artifacts a finished run produces. Configuration *authoring* rules are covered in [YAML Composition System](8-yaml-composition-system); this page focuses on what happens once a config is handed to the runner.

Sources: [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L1-L10), [running-evaluations.md](/docs/running-evaluations.md#L70-L104)

## Execution Context: From Shell Script to Experiment Object

There are three functionally equivalent ways to launch a run, all converging on the same `main()` function. The repository's own batch workflows (e.g., the BRCA benchmark sweep) use `run/*.sh` scripts that invoke the module directly under a *model-specific Pixi environment* — Geneformer runs under `-e geneformer`, scGPT under `-e scgpt`, and baselines like PCA/HVG under the default environment. The packaged CLI `scfm-eval` accepts an optional explicit `run` subcommand, and preserves backward compatibility: any first argument that is not a known command is treated as a YAML path and routed straight to the runner. The unified CLI surface (`report`, `compare`, `candidate`, `plan`, `approval`, `execute`, `review`) handles post-run governance, but `run` is the only command that executes an experiment.

| Entry point | Invocation shape | Environment selection | Typical use |
| --- | --- | --- | --- |
| Shell scripts (`run/`) | `pixi run -e <env> python -m scfm_cancer_eval.run.run_exp <yaml>` | Explicit per script | Batch benchmark sweeps |
| `scfm-eval run <yaml>` | `pixi run -e <env> run-exp <yaml>` (or `scfm-eval <yaml>`) | Via pixi task | Interactive, documented workflow |
| Library API | `Experiment(config_path, ..., model_adapter=...)` | Caller's interpreter | Programmatic evaluation via the adapter protocol |

Sources: [run.sh](/run/run.sh#L1-L36), [cli.py](/src/scfm_cancer_eval/cli.py#L694-L708), [running-evaluations.md](/docs/running-evaluations.md#L70-L90)

The dispatch logic in `cli.py` is deliberately thin: it imports `run_exp.main` lazily and forwards arguments, so the module-level entry point remains the single source of execution truth. The `main()` function parses `config_path` (optional; defaults to `experiment.yaml`), resolves the RNG seed from `--seed`, the `SCFM_EVAL_SEED` environment variable, or the default `42`, seeds the process, constructs the `Experiment`, executes it, writes the standard reports, and persists the timing log as `timing.csv`.

Sources: [cli.py](/src/scfm_cancer_eval/cli.py#L17-L25), [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L843-L903)

```mermaid
flowchart LR
    subgraph Shells["run/*.sh batch scripts"]
        S1["eval_geneformer_V2-104M.sh"]
    end
    subgraph CLI["scfm-eval CLI"]
        C1["run subcommand / bare YAML arg"]
    end
    subgraph Module["run_exp.main()"]
        M1["argparse: path, --seed, --max-cells"]
        M2["set_random_seed()"]
    end
    subgraph Experiment["Experiment orchestrator"]
        E1["config resolution + save_dir"]
        E2["8-stage run()"]
        E3["_write_standard_reports()"]
    end
    S1 -->|"python -m scfm_cancer_eval.run.run_exp"| M1
    C1 -->|"lazy import of run_exp.main"| M1
    M1 --> M2 --> E1 --> E2 --> E3
```

## Configuration Resolution and Run Initialization

Before any stage executes, the `Experiment` constructor establishes the run's identity and its reproducibility contract. Configuration is loaded through the shared YAML loader `load_merged_experiment_config` (the composition mechanics — `includes`, base overlays, path resolution — belong to [YAML Composition System](8-yaml-composition-system)) and decomposed by `_config_sections` into a legacy-shaped tuple: `run_id`, `dataset`, `qc`, `preprocessing`, `hvg`, `embedding`, `classification`, plus an optional `task` block for task metadata such as `label_map`. Relative config paths are resolved under `PARAMS_PATH`; absolute paths are used verbatim and — importantly — route the run's output into an `external/<config-hash>/<stem>/` directory, since naively joining an absolute path onto `OUTPUT_PATH` would silently discard the output root.

Initialization performs six concrete actions in order: (1) build the `save_dir` from the config path shape plus `run_id`; (2) snapshot both the *entry* YAML and the *fully resolved* config (`resolved_config.yaml`) into the run directory — this is the provenance anchor that lets any future reader reproduce the exact configuration that executed; (3) attach a file logger; (4) optionally run an opt-in constraint validation gate when `SCFM_VALIDATE_EXP=1`, which fails fast on embedding/data inconsistencies before any GPU time is spent; (5) null-initialize pipeline state (`data`, `embedding`, `embedding_key`, `results`); and (6) construct a lightweight `run_summary` dict seeded with paths, seed, and an RFC3339 `started_at` timestamp that is finalized later at report time.

Sources: [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L325-L355), [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L362-L486), [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L447-L459)

> [!TIP]
> The thread-capping block at the top of `run_exp.py` runs *before* NumPy/PyTorch are imported and uses `os.environ.setdefault` — it caps BLAS/OpenMP pools at 1 while preserving any user-exported values. Because BLAS thread pools are latched at import time, moving this block after the NumPy import would silently disable it; this ordering is a deliberate determinism/oversubscription guard, not incidental code.

## The Eight-Stage run() Workflow

The entire pipeline is expressed as a single linear method — no scheduler, no DAG framework. Each stage is a small method wrapped in the `@timing` decorator, and several stages are *skippable* via a `skip: true` flag in their config section. Conditional depth comes from three feature toggles read at construction: `feat_config['viz']` gates visualization, `feat_config['eval']` gates embedding-quality evaluation, and a non-null `hvg` section gates gene filtering.

Sources: [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L488-L503)

```mermaid
flowchart TD
    R["run()"] --> L["load_data()<br/>dataset section"]
    L --> Q["qc_data()<br/>qc section (skippable)"]
    Q --> P["preprocess_data()<br/>preprocessing section (skippable)"]
    P --> H{"hvg section<br/>present?"}
    H -->|yes| F["filter_hvg()<br/>(skippable)"]
    H -->|no| X
    F --> X["extract_embeddings()<br/>embedding section"]
    X --> V{"embedding.viz?"}
    V -->|yes| VIS["visualize_embedding()"]
    V -->|no| EV
    VIS --> EV{"embedding.eval?"}
    EV -->|yes| EVAL["evaluate_embedding()"]
    EV -->|no| C
    EVAL --> C["train_classifier()<br/>classification section"]
```

| Stage | Config section | Delegate call | Skip control | Key state produced |
| --- | --- | --- | --- | --- |
| `load_data` | `dataset` | `LoaderClass(...).load()` | — | `self.loader.adata`, optional subsample |
| `qc_data` | `qc` | `loader.qc(**cfg)` | `skip: true` | QC-filtered AnnData |
| `preprocess_data` | `preprocessing` | `loader.scale(**cfg)` | `skip: true` | Normalized expression matrix |
| `filter_hvg` | `hvg` (optional block) | `loader.hvg(**cfg)` | `skip: true` | Gene-restricted matrix |
| `extract_embeddings` | `embedding` | `extractor.fit_transform(loader)` | `skip: true` | `self.embedding`, `data.h5ad` |
| `visualize_embedding` | `embedding.viz: true` | `EmbeddingVisualizer.plot()` | Feature toggle | Plots in `save_dir` |
| `evaluate_embedding` | `embedding.eval: true` | `EmbeddingEvaluator.evaluate()` | Feature toggle | `self.embedding_metrics` |
| `train_classifier` | `classification` | `ClfClass.train(loader)` | `skip: true` | CV metrics CSVs |

Sources: [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L488-L503), [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L581-L610), [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L613-L685)

## Stage Deep Dive: Data Through Embedding

`load_data` instantiates the loader *dynamically* from the config's `module` + `class` pair via `load_class`, which imports through `importlib` after mapping legacy module roots (`data`, `features`, `models`, …) onto the installable `scfm_cancer_eval.` package prefix. Dataset paths are joined against `DATA_PATH`. Two overrides make runs cheap to iterate on: `--max-cells N` (CLI or YAML) subsamples an over-sized dataset *after* load, optionally stratified by an `obs` column via `--max-cells-stratify` (pass an empty string to force uniform sampling), with the RNG state taken from `max_cells_random_state` or the global seed. Every subsampling decision is echoed into the log and the run summary, so a downsampled result can never masquerade as a full-dataset result.

Sources: [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L505-L517), [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L519-L579)

The QC → preprocess → HVG trio follows a uniform *delegation pattern*: the runner does not implement science here; it resolves the config section, honors `skip`, and forwards the section as keyword arguments to the already-instantiated loader (`loader.qc`, `loader.scale`, `loader.hvg`). This keeps the runner a pure orchestrator — the mechanics of filtering and normalization live with the loader, which is documented in [Data Loading and Preprocessing](9-data-loading-and-preprocessing).

Sources: [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L581-L610)

`extract_embeddings` is the stage where the pipeline's extensibility contract is most visible. The extractor can arrive by two routes: injected as a `model_adapter` object (used by the library API described in [Adapter Protocol and Evaluate API](13-adapter-protocol-and-evaluate-api)), or resolved dynamically from the config's `module`/`class` pair. The resulting embedding key is resolved with a three-level fallback: the extractor's own `output_key` attribute, a `get_output_key()` method, and finally the legacy `embedding_method_map` dictionary (e.g., `geneformer → X_geneformer`, `scgpt → X_scGPT`). A `load_cached: true` flag enables reuse of a previously written `data.h5ad` in the save dir — useful when re-running evaluation-only experiments — with silent fallback to recomputation if the cache is unusable. Freshly computed embeddings are always persisted: the matrix plus the original `obs` are repackaged into a new AnnData and written as gzip-compressed `data.h5ad`.

Sources: [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L612-L652), [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L238)

## Stage Deep Dive: Evaluation and Classification

The two evaluation stages are decoupled from the runner through dedicated components. `visualize_embedding` constructs an `EmbeddingVisualizer` over the embedding matrix and `adata.obs`, writing plots into the save dir. `evaluate_embedding` constructs an `EmbeddingEvaluator` with the AnnData, the resolved `embedding_key`, the save dir, and the global seed — the evaluator implements the scIB-derived metric suite (silhouette, graph connectivity, batch-mixing, PCR, Leiden-based labeling over a fixed resolution grid) and returns the metric dictionary stored as `self.embedding_metrics`. Its internals are covered in [Benchmark Metrics Suite](11-benchmark-metrics-suite).

Sources: [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L699-L716), [eval.py](/src/scfm_cancer_eval/evaluation/eval.py#L24-L35)

`train_classifier` resolves the classifier dynamically the same way, but performs one notable config negotiation first: the classifier's `label_map` is inherited through a priority chain — explicit classifier params win, then the optional `task.label_map`, then `dataset.label_map` — so label dictionaries can be defined once per dataset rather than duplicated per experiment. It also injects `random_state` from the global seed and sets `embedding_col` to the resolved embedding key, guaranteeing the classifier reads exactly the matrix the extractor produced. After training, a best-effort parser (`_collect_classification_metrics`) reads the CV metrics CSVs written by the classifier pipeline — preferring `cv/*_cv_metrics.csv` (mean over folds) and falling back to root-level `cls_metrics_*.csv` files.

Sources: [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L654-L685), [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L718-L760)

## Determinism and Timing Instrumentation

Reproducibility is enforced at three layered moments. At *import time*, thread pools are capped (see the tip above) to eliminate oversubscription nondeterminism. At *launch time*, `set_random_seed` seeds `random`, `numpy`, and `torch` (including all CUDA devices), sets `CUBLAS_WORKSPACE_CONFIG=:4096:8` — required for deterministic cuBLAS reductions on GPU — and enables `torch.use_deterministic_algorithms(True, warn_only=True)` with cuDNN benchmarking disabled. At *stage time*, every major method is decorated with `@timing`, which appends `{function, time_seconds}` records to a module-level log that `main()` serializes to `timing.csv` — giving every run a free performance profile of its own stages.

Sources: [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L273-L289), [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L291-L323), [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L897-L900)

> [!TIP]
> The `_write_standard_reports()` call in `main()` is a separate step from `experiment.run()` — this split is what enables library-API consumers to run the pipeline with injected adapters and still receive the full artifact bundle, while CLI users get reports automatically.

## Standard Reports and the Metrics Ledger

A finished run is identified by a deterministic artifact set inside its `save_dir`, which the runner prints at startup. `_write_standard_reports` produces four JSON files in sequence: a compact `metrics.json` (embedding + classification metrics), an updated `run_summary.json` (now including `embedding_key` and `finished_at`), and the schema-versioned `results.json` built by `build_results_json` — carrying metrics, folds-plus-aggregates, and full provenance (config, dataset, task, seed, timestamps). Failures in writing `results.json` are *not* swallowed: the exception is logged and re-raised, since the results contract underpins downstream reporting ([Results Schema and Provenance](14-results-schema-and-provenance)).

Sources: [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L762-L801), [running-evaluations.md](/docs/running-evaluations.md#L106-L125)

| Artifact | Written by | Contents |
| --- | --- | --- |
| `resolved_config.yaml` | Constructor | Fully composed config that executed |
| `data.h5ad` | `extract_embeddings` | Embedding matrix + original `obs` |
| `embedding_metrics.csv` | `EmbeddingEvaluator` | Per-embedding quality metrics |
| `metrics.json` | `_write_standard_reports` | Compact metric summary |
| `run_summary.json` | `_write_standard_reports` | Paths, seed, start/finish timestamps |
| `results.json` | `_write_standard_reports` | Schema v1.1.0 results with provenance |
| `timing.csv` | `main()` | Per-stage wall-clock profile |
| `metrics_runs.csv` (output root) | `_write_standard_reports` | One ledger row per finished run |

The final step appends one row to a global `metrics_runs.csv` ledger at the output root — embedding metrics are flattened under an `emb__` prefix and classifier CV means under `clf_cv__` — creating a single append-only table across all runs that the `scfm-eval report` command and the paper-analysis notebooks consume. Ledger write failures are logged with actionable diagnostics (permissions, disk space, file locks) but do not invalidate the run.

Sources: [run_exp.py](/src/scfm_cancer_eval/run/run_exp.py#L803-L840)

## Where to Go Next

The runner is deliberately thin over its collaborators. To understand *how* the YAML it consumes gets assembled, continue to [YAML Composition System](8-yaml-composition-system); for the loader's `qc`/`scale`/`hvg` implementations, see [Data Loading and Preprocessing](9-data-loading-and-preprocessing); for the extractor contract and adapter route into `extract_embeddings`, see [Embedding Extractor Interface](10-embedding-extractor-interface) and [Adapter Protocol and Evaluate API](13-adapter-protocol-and-evaluate-api); for the metric suite behind `evaluate_embedding`, see [Benchmark Metrics Suite](11-benchmark-metrics-suite); and for why `results.json` matters downstream, see [Results Schema and Provenance](14-results-schema-and-provenance). The per-model Pixi environments visible in every `run/*.sh` line are explained in [Pixi Environment Isolation](16-pixi-environment-isolation).
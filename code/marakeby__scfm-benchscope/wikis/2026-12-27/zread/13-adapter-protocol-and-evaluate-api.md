

This page documents the public library surface of `scfm_cancer_eval`: the **`ModelAdapter` protocol**, the companion contracts (`EvaluationModelConfig`, `RunResult`), and the **`evaluate()`** function that ties them to the experiment runner. Together they let you evaluate a model with a single Python call — no registry entry or model YAML required — while still producing the same validated `results.json` artifacts as CLI runs. The entire public surface is six symbols re-exported lazily from the package root: `evaluate`, `EvaluationOptions`, `ModelAdapter`, `EvaluationModelConfig`, `RunResult`, and `ResultsValidationError`.

Sources: [api.py](src/scfm_cancer_eval/api.py#L1-L21), [\_\_init\_\_.py](src/scfm_cancer_eval/__init__.py#L8-L15), [adding-a-model.md](docs/adding-a-model.md#L1-L5)

## The Three Public Contracts

All cross-boundary types live in one small module, `contracts.py`, deliberately kept free of scientific dependencies so that importing `scfm_cancer_eval` stays lightweight. The three contracts form a clean division of labor: `ModelAdapter` defines *what a model must do*, `EvaluationModelConfig` defines *how to reference a model serializably*, and `RunResult` defines *what you get back*. `RunResult.from_path()` additionally validates the completed run by reading `results.json` and cross-checking the `run_id` against the run that just executed.

Sources: [contracts.py](src/scfm_cancer_eval/contracts.py#L1-L10), [\_\_init\_\_.py](src/scfm_cancer_eval/__init__.py#L33-L41)

| Contract | Kind | Purpose |
|---|---|---|
| `ModelAdapter` | `@runtime_checkable Protocol` | Structural contract: `output_key` attribute + `fit_transform(loader)` method |
| `EvaluationModelConfig` | Frozen dataclass | Serializable reference: `model_id`, `adapter` import path, `params`, optional `output_key` |
| `RunResult` | Frozen dataclass | Validated return value: paths, identity, raw payload, `status`, `evaluations` |

Sources: [contracts.py](src/scfm_cancer_eval/contracts.py#L10-L98)

## The ModelAdapter Protocol

`ModelAdapter` is a `runtime_checkable` `Protocol`, which means it uses **structural typing**: any class exposing an `output_key` string attribute and a `fit_transform(loader)` method satisfies the contract without inheriting from anything. The protocol's docstring states the single responsibility precisely — *"Runtime boundary for a model that produces cell embeddings"* — and `fit_transform` must return the embedding matrix with one row per input cell, storing it under `loader.adata.obsm[self.output_key]`. Because the protocol is checked at runtime (`isinstance` works), the API can validate adapters dynamically, as the test suite proves with a plain `FakeAdapter` class passing `assertIsInstance(adapter, ModelAdapter)`.

Sources: [contracts.py](src/scfm_cancer_eval/contracts.py#L10-L17), [test_api.py](tests/test_api.py#L32-L58)

If your model's dependencies clash with the core framework, the adapter API itself does not change — you simply install the adapter in a separate Pixi environment and import it there (see [Pixi Environment Isolation](16-pixi-environment-isolation)). For adapters that follow the framework's conventions, subclassing `EmbeddingExtractor` gives you constructor matching, a central `DEFAULT_OUTPUT_KEYS` map, and automatic checkpoint-path resolution via `MODELS_PATH_KEYS` (covered in [Embedding Extractor Interface](10-embedding-extractor-interface)).

Sources: [adding-a-model.md](docs/adding-a-model.md#L94-L98), [extractor.py](src/scfm_cancer_eval/features/extractor.py#L10-L54)

## Model Input Options for evaluate()

`evaluate()` accepts a `model` argument in two object forms, or none at all when the experiment YAML already contains an `embedding` section. All three paths converge on the same internal config shape — `EvaluationModelConfig.to_embedding_config()` exists precisely to *"translate this public contract to the existing embedding config shape"* — so downstream metric computation is identical regardless of entry style. A direct adapter object **bypasses YAML model registration** entirely, which is the fastest path for iterating on a new model.

Sources: [api.py](src/scfm_cancer_eval/api.py#L111-L125), [contracts.py](src/scfm_cancer_eval/contracts.py#L29-L35), [test_api.py](tests/test_api.py#L43-L63)

| Option | `model` argument | Config requirement | Best for |
|---|---|---|---|
| Direct adapter | Any duck-typed object with `output_key` + `fit_transform` | `dataset` (or `experiment`) config | Fast iteration; no registry or YAML entry |
| Import-path reference | `EvaluationModelConfig(...)` | `dataset` (or `experiment`) config | Serializable, shareable model references |
| YAML-declared | `None` | `experiment` config with an `embedding` section | Reproducing bundled-model CLI runs |

Sources: [api.py](src/scfm_cancer_eval/api.py#L41-L63), [adding-a-model.md](docs/adding-a-model.md#L6-L83)

The direct-adapter path performs two structural checks before any heavy work: a missing or non-callable `output_key`/`fit_transform` raises `TypeError("model must provide output_key and fit_transform(loader)")`, and the embedding `method` is derived from the adapter's `method` attribute or its class name. `EvaluationModelConfig` performs its own validation up front — `adapter` must be a *fully qualified* class path like `"my_package.models.MyAdapter"`, split with `rpartition(".")` into `module` and `class` components.

Sources: [api.py](src/scfm_cancer_eval/api.py#L51-L63), [contracts.py](src/scfm_cancer_eval/contracts.py#L36-L53)

## The evaluate() Function

`evaluate()` is keyword-only and follows one strict rule: **provide exactly one of `experiment` or `dataset`** — passing both or neither raises `ValueError`. The two modes differ in how much pipeline they enable. `experiment` mode loads a fully-composed experiment config (merging behavior detailed in [YAML Composition System](8-yaml-composition-system)). `dataset` mode builds a minimal config on the fly: it forces `qc.skip` and `preprocessing.skip` to `True`, and then interprets `task` — the default `"embedding"` sets `classification.skip=True` (embedding-only evaluation), while a task config path or mapping is deep-merged into the config to enable classification.

Sources: [api.py](src/scfm_cancer_eval/api.py#L74-L100), [test_api.py](tests/test_api.py#L130-L138)

```mermaid
flowchart TD
    A["evaluate(model=?, experiment=?, dataset=?, task, options)"] --> B{"exactly one of<br/>experiment / dataset?"}
    B -- "both or neither" --> E["ValueError"]
    B -- "experiment" --> F["load_merged_experiment_config()"]
    B -- "dataset" --> G["qc.skip = True<br/>preprocessing.skip = True"]
    G --> H{"task?"}
    H -- "embedding (default)" --> I["classification.skip = True"]
    H -- "task config path/map" --> J["deep_merge task config"]
    F --> K{"model argument?"}
    I --> K
    J --> K
    K -- "ModelAdapter" --> L["build embedding section from<br/>output_key + method (no registry)"]
    K -- "EvaluationModelConfig" --> M["to_embedding_config()<br/>splits adapter import path"]
    K -- "None" --> N["require existing<br/>config['embedding'] section"]
    L --> O["Experiment(resolved_config,<br/>model_adapter=adapter)"]
    M --> O
    N --> O
    O --> P["set_random_seed(options.seed)<br/>run.run() → _write_standard_reports()"]
    P --> Q["RunResult.from_path(<br/>save_dir/results.json, expected_run_id)"]
```

Sources: [api.py](src/scfm_cancer_eval/api.py#L66-L159)

`EvaluationOptions` bundles the runtime knobs that *"do not belong to the model or dataset"* as a frozen dataclass. Note that `max_cells` and `max_cells_stratify` override the YAML `dataset.max_cells` values for quick subsampled tests without editing config files.

Sources: [api.py](src/scfm_cancer_eval/api.py#L24-L32), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L383-L387)

| Option | Type | Default | Effect |
|---|---|---|---|
| `seed` | `int` | `42` | Global RNG seed (random/numpy/torch) applied before the run |
| `max_cells` | `int \| None` | `None` | Cap cell count after loading; overrides YAML |
| `max_cells_stratify` | `str \| None` | `None` | `obs` column for stratified subsampling; `""` forces uniform random |
| `evaluate_embedding` | `bool` | `True` | Toggle the embedding-metric suite |
| `visualize` | `bool` | `False` | Toggle embedding visualization |

Sources: [api.py](src/scfm_cancer_eval/api.py#L24-L32), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L291-L319)

> [!TIP]
> The API defers all scientific imports: `_runner_components()` imports `Experiment` and `set_random_seed` (which pull scanpy, torch, and scIB) *only when an evaluation actually starts*. This is why `import scfm_cancer_eval` is fast even on machines without the full stack installed — the same lazy-load pattern backs the package root's `__getattr__`.

Sources: [api.py](src/scfm_cancer_eval/api.py#L103-L108), [\_\_init\_\_.py](src/scfm_cancer_eval/__init__.py#L33-L41)

## Execution Flow: From Adapter Call to RunResult

Once the config is composed, `evaluate()` hands control to the same `Experiment` runner used by the CLI, passing the direct adapter through the `model_adapter` keyword. The critical integration point is `Experiment.extract_embeddings()`: when `model_adapter` is set, the runner uses the object **as the extractor directly**, skipping dynamic `module`/`class` import entirely; otherwise it resolves the import path from the embedding config as usual. Either way, the runner derives the embedding key from `extractor.output_key` (falling back to a legacy method map, then `X_{method}`), calls `fit_transform(self.loader)`, and persists the returned matrix to `data.h5ad` inside the run's save directory.

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L612-L652), [test_api.py](tests/test_api.py#L140-L173)

```mermaid
sequenceDiagram
    participant U as User code
    participant A as api.evaluate()
    participant C as contracts
    participant R as Experiment runner
    U->>A: evaluate(model=adapter, dataset=..., options=...)
    A->>A: _build_evaluation_config()<br/>(exactly one source; merge task)
    A->>C: adapter satisfies ModelAdapter?
    C-->>A: runtime_checkable Protocol check
    A->>R: set_random_seed(options.seed)
    A->>R: Experiment(source_path, resolved_config,<br/>model_adapter=adapter, output_dir=...)
    R->>R: load_data() → qc_data() → preprocess_data()
    R->>U: adapter.fit_transform(loader)
    U-->>R: embedding matrix (rows = cells)
    R->>R: write obsm[output_key] → data.h5ad
    R->>R: evaluate_embedding() / train_classifier()
    R->>R: _write_standard_reports() → results.json
    R-->>A: save_dir
    A->>C: RunResult.from_path(results.json,<br/>expected_run_id=run.run_id)
    C-->>U: RunResult (validated)
```

Sources: [api.py](src/scfm_cancer_eval/api.py#L126-L159), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L488-L503), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L624-L652)

For API-driven runs, the output layout is deterministic: `output_dir / "api" / run_id` (when no entry YAML config path is involved), and `run_id` defaults to `f"{method}_evaluation"` — e.g. an adapter with `method = "new_model"` produces `new_model_evaluation`. The full pipeline order within `run()` is fixed: `load_data → qc_data → preprocess_data → filter_hvg → extract_embeddings → visualize_embedding → evaluate_embedding → train_classifier`, with each stage skipped according to its config flags.

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L423-L435), [api.py](src/scfm_cancer_eval/api.py#L96-L99), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L488-L503)

> [!TIP]
> The `expected_run_id` check inside `RunResult.from_path()` is a provenance safeguard: if a stale or mismatched `results.json` somehow lands in the output directory, `evaluate()` fails loudly with a `ValueError` instead of returning metrics from a different run.

Sources: [contracts.py](src/scfm_cancer_eval/contracts.py#L66-L90), [api.py](src/scfm_cancer_eval/api.py#L155-L159)

## Reading the RunResult

`RunResult` is the validated face of a completed evaluation. Its fields expose everything needed to locate and interpret artifacts without re-parsing YAML, and its `status`/`evaluations` properties index directly into the `results.json` payload (whose schema is detailed in [Results Schema and Provenance](14-results-schema-and-provenance)). The test suite confirms the end-to-end contract: `result.run_id`, `result.status`, and `result.results_path` are populated from the written `results.json` after the runner executes.

Sources: [contracts.py](src/scfm_cancer_eval/contracts.py#L56-L98), [test_api.py](tests/test_api.py#L114-L128)

| Field / Property | Type | Meaning |
|---|---|---|
| `run_id` | `str` | Identity of the run, validated against `results.json` |
| `output_dir` | `Path` | Directory containing all run artifacts |
| `results_path` | `Path` | Path to `results.json` |
| `metrics_path` | `Path` | Path to sibling `metrics.json` |
| `payload` | `Mapping` | Full validated results document |
| `status` | `str` | `payload["run"]["status"]` (e.g. `"success"`) |
| `evaluations` | `list` | `payload["evaluations"]` metric records |

Sources: [contracts.py](src/scfm_cancer_eval/contracts.py#L64-L98)

## End-to-End Example

The canonical minimal adapter, from the repository's own documentation, shows the complete contract in nine lines of model code plus one call: the adapter declares `output_key`, encodes `loader.adata.X`, writes into `obsm`, and returns the matrix. Checkpoints can be any absolute path for direct adapters; `EmbeddingExtractor` subclasses may instead declare `MODELS_PATH_KEYS` so relative checkpoint values resolve under `SCFM_MODELS_PATH` automatically.

```python
class MyModelAdapter:
    output_key = "X_my_model"

    def __init__(self, checkpoint):
        self.model = load_my_model(checkpoint)

    def fit_transform(self, loader):
        embeddings = self.model.encode(loader.adata.X)
        embeddings = np.asarray(embeddings, dtype=np.float32)
        loader.adata.obsm[self.output_key] = embeddings
        return embeddings

result = evaluate(
    model=MyModelAdapter("/models/my-model"),
    dataset="datasets/brca/cell_type/dataset_full.yaml",
    task="embedding",
    output_dir="./output",
)
```

Sources: [adding-a-model.md](docs/adding-a-model.md#L13-L41), [adding-a-model.md](docs/adding-a-model.md#L85-L93)

For a **serializable** variant — useful when the adapter lives in another installed package or when candidate metadata must be recorded — swap the object for an `EvaluationModelConfig`; the import-path string is split into `module` and `class` at config-translation time, and `params` flow through to the adapter constructor unchanged.

```python
model = EvaluationModelConfig(
    model_id="my-model",
    adapter="my_lab.scfm.MyModelExtractor",
    output_key="X_my_model",
    params={"checkpoint": "/models/my-model"},
)
result = evaluate(model=model, dataset="...", output_dir="./output")
```

Sources: [adding-a-model.md](docs/adding-a-model.md#L43-L62), [contracts.py](src/scfm_cancer_eval/contracts.py#L20-L53)

## Where to Go Next

This API is the programmatic twin of the CLI pipeline. To understand what happens *inside* `fit_transform` for bundled models, continue to [Embedding Extractor Interface](10-embedding-extractor-interface); to see how the `experiment` config argument is composed and merged, see [YAML Composition System](8-yaml-composition-system) and [Experiment Runner Pipeline](7-experiment-runner-pipeline). The exact structure of `RunResult.payload` — schema version, provenance, evaluations — is unpacked in [Results Schema and Provenance](14-results-schema-and-provenance), and the artifacts these runs feed into are compared in [Reporting and Comparison Tools](15-reporting-and-comparison-tools). For a guided first run with your own model, start from [Evaluating Your Own Model](5-evaluating-your-own-model).

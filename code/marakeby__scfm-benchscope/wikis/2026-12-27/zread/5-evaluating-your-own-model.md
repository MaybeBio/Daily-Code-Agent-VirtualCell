

This page shows you how to plug a **single-cell foundation model of your own** into the SCFM-BenchScope benchmark. The core idea is simple: the benchmark only needs a Python object that turns raw single-cell expression data into cell embeddings. Everything else — dataset loading, metric computation, reporting — is handled by the framework. You do not need to modify the benchmark's internals, and there is no registry to edit for the fastest path.

![scfm-benchscope logo](https://github.com/marakeby/scfm-benchscope/blob/main/docs/assets/scfm-benchscope-logo.png?raw=true)

Sources: [adding-a-model.md](docs/adding-a-model.md#L1-L4), [api.py](src/scfm_cancer_eval/api.py#L101-L112)

Before you start, make sure you have completed the earlier steps in this guide: [Installation and Environments](3-installation-and-environments) and [Dataset and Weights Setup](4-dataset-and-weights-setup). Those pages cover installing Pixi environments, downloading benchmark datasets, and preparing checkpoint directories — all of which your custom model evaluation will reuse.

Sources: [running-evaluations.md](docs/running-evaluations.md#L5-L63)

## How Integration Works: The Big Picture

When you evaluate a model, your adapter feeds embeddings into the same experiment runner that evaluates the bundled models. There are three supported integration paths, and they all converge on the same pipeline. Option 1 (a live adapter object) and Option 2 (an importable class path) go through the public `evaluate()` API; Option 3 (a YAML `embedding` block) goes through the command-line runner. The output artifacts are identical in all three cases, which is what makes fair comparison possible.

```mermaid
flowchart LR
    subgraph paths["Three Integration Paths"]
        A["Option 1<br/>Direct adapter object"]
        B["Option 2<br/>EvaluationModelConfig<br/>(import path)"]
        C["Option 3<br/>YAML embedding block"]
    end
    A --> D["evaluate() API<br/>scfm_cancer_eval.api"]
    B --> D
    C --> E["run-exp CLI<br/>pixi run -e ENV"]
    D --> F["Experiment Runner"]
    E --> F
    F --> G["results.json<br/>metrics.json<br/>data.h5ad<br/>metrics_runs.csv"]
```

Sources: [adding-a-model.md](docs/adding-a-model.md#L6-L86), [api.py](src/scfm_cancer_eval/api.py#L120-L161)

The three options differ mainly in *how your adapter is handed to the runner*:

| Option | What you write | Best for | Registry needed? |
| --- | --- | --- | --- |
| **1. Direct adapter object** | A plain Python class with `output_key` and `fit_transform` | Quick experiments in a notebook or script | No |
| **2. Import path** | `EvaluationModelConfig(model_id, adapter, params, output_key)` | Runnable, shareable configurations | No |
| **3. YAML block** | An `embedding:` section pointing at your class | CLI runs alongside bundled models | No |

Sources: [adding-a-model.md](docs/adding-a-model.md#L6-L86), [contracts.py](src/scfm_cancer_eval/contracts.py#L20-L46)

## The Adapter Contract

Every integration path is built on one small protocol, defined in `src/scfm_cancer_eval/contracts.py`. Your model adapter only has to provide two things:

- **`output_key`** — the `AnnData.obsm` key under which the embeddings will be stored (for example, `"X_my_model"`).
- **`fit_transform(loader)`** — a method that receives a data loader, computes one embedding row per input cell, stores the matrix in `loader.adata.obsm[self.output_key]`, and returns it.

Because this is a Python `Protocol` marked `@runtime_checkable`, you do not inherit from anything for Option 1 — if your object has these two members, it *is* a valid `ModelAdapter`. The runner validates this at runtime: if `output_key` is missing or `fit_transform` is not callable, the API raises a `TypeError` with an explicit message.

Sources: [contracts.py](src/scfm_cancer_eval/contracts.py#L11-L17), [api.py](src/scfm_cancer_eval/api.py#L47-L57)

> > [!TIP]
> Inside `fit_transform`, `loader.adata` is the standard AnnData object holding your expression matrix. Storing embeddings in `adata.obsm` is what downstream metrics (clustering, kNN, silhouette) read — returning the array alone is not enough, both must happen.

Sources: [extractor.py](src/scfm_cancer_eval/features/extractor.py#L8-L16), [test_api.py](tests/test_api.py#L31-L37)

## Option 1 — Pass an Adapter Object (Fastest Path)

This is the recommended starting point for beginners. You write a small class that loads your model in the constructor and encodes cells in `fit_transform`, then call the public `evaluate()` function directly. No YAML, no registration, no configuration files — just Python.

```python
import numpy as np


class MyModelAdapter:
    output_key = "X_my_model"

    def __init__(self, checkpoint):
        self.model = load_my_model(checkpoint)

    def fit_transform(self, loader):
        embeddings = self.model.encode(loader.adata.X)
        embeddings = np.asarray(embeddings, dtype=np.float32)
        loader.adata.obsm[self.output_key] = embeddings
        return embeddings
```

Then run the evaluation with one function call. The `dataset` argument points at a bundled dataset YAML (e.g. the BRCA cell-type benchmark), and `task="embedding"` runs the embedding-only metrics:

```python
from scfm_cancer_eval import evaluate

result = evaluate(
    model=MyModelAdapter("/models/my-model"),
    dataset="datasets/brca/cell_type/dataset_full.yaml",
    task="embedding",
    output_dir="./output",
)
```

The returned `result` is a validated `RunResult` object carrying the run ID, output directory, and paths to `results.json` and `metrics.json`. Internally, when the dataset path is used (instead of a full experiment), the framework automatically sets `qc` and `preprocessing` to skip and disables classification, so your run is a clean embedding benchmark.

Sources: [adding-a-model.md](docs/adding-a-model.md#L16-L44), [api.py](src/scfm_cancer_eval/api.py#L58-L73), [contracts.py](src/scfm_cancer_eval/contracts.py#L49-L77)

## Option 2 — Serializable Import Path

If you want the evaluation to be reproducible and shareable as data (rather than live code in a session), wrap the adapter reference in an `EvaluationModelConfig`. It contains a fully qualified import path to your adapter class plus its constructor parameters:

```python
from scfm_cancer_eval import EvaluationModelConfig, evaluate

model = EvaluationModelConfig(
    model_id="my-model",
    adapter="my_lab.scfm.MyModelExtractor",
    output_key="X_my_model",
    params={"checkpoint": "/models/my-model"},
)

result = evaluate(
    model=model,
    dataset="datasets/brca/cell_type/dataset_full.yaml",
    output_dir="./output",
)
```

Under the hood, `to_embedding_config()` splits `"my_lab.scfm.MyModelExtractor"` into `module` and `class`, so the runner imports your class exactly the way it imports bundled extractors. If the string is not a valid dotted path, a `ValueError` tells you the expected format. Your adapter package just needs to be installed in the Pixi environment you run from. The easiest way to match the expected constructor signature is to subclass `scfm_cancer_eval.features.extractor.EmbeddingExtractor`, which we cover next.

Sources: [adding-a-model.md](docs/adding-a-model.md#L46-L68), [contracts.py](src/scfm_cancer_eval/contracts.py#L20-L46)

## Option 3 — YAML Configuration

For command-line runs that sit alongside the bundled models, point a YAML `embedding` block at your class instead of using the Python API:

```yaml
embedding:
  method: my-model
  module: my_lab.scfm
  class: MyModelExtractor
  output_key: X_my_model
  viz: false
  eval: true
  params:
    checkpoint: /models/my-model
```

This block is the exact same shape that `EvaluationModelConfig.to_embedding_config()` produces internally, so Options 2 and 3 are interchangeable representations of one idea. Run it with:

```bash
pixi run -e default run-exp /path/to/my_experiment.yaml
```

The module must be importable in the Pixi environment you run. Short bundled paths such as `features.pca_extractor` are automatically rewritten to the `scfm_cancer_eval` package; any other module path is imported exactly as written. A complete experiment YAML needs the sections `dataset`, `qc`, `preprocessing`, `embedding`, and `classification` after all includes merge — the [Experiment Runner Pipeline](7-experiment-runner-pipeline) page explains the include/merge system in depth.

Sources: [adding-a-model.md](docs/adding-a-model.md#L70-L86), [experiment-configuration.md](docs/experiment-configuration.md#L1-L16)

## Subclassing EmbeddingExtractor (Recommended for Reusable Extractors)

While a duck-typed adapter is enough for a quick test, subclassing `EmbeddingExtractor` gives you conveniences that make real-world extractors easier: automatic `output_key` resolution, config validation, and relative checkpoint-path resolution. The class documentation states the full contract clearly — implement `fit_transform(loader)`, store embeddings in `loader.adata.obsm[output_key]`, and return the matrix.

The repository's `MockEmbeddingExtractor` is a compact, real example of exactly this pattern — it is worth reading before writing your own:

```python
from scfm_cancer_eval.features.extractor import EmbeddingExtractor


class MockEmbeddingExtractor(EmbeddingExtractor):
    """Linear mock embeddings; fast, no GPU, good for pipeline smoke tests."""

    def __init__(self, params):
        super().__init__(params)
        self.out_dim = int(self.params.get("out_dim", 16))
        self.seed = int(self.params.get("seed", 0))

    def fit_transform(self, loader):
        adata = loader.adata
        model = MockEmbeddingModel(n_genes=adata.X.shape[1], out_dim=self.out_dim, seed=self.seed)
        emb = model.transform(adata.X)
        adata.obsm[self.output_key] = emb
        return np.asarray(emb, dtype=np.float32)
```

Two features of the base class matter for you as an integrator:

| Base-class feature | What it does for you |
| --- | --- |
| `DEFAULT_OUTPUT_KEYS` | Maps well-known `method` names to `obsmb` keys; unknown methods fall back to `X_<method>`, or your explicit `output_key` in YAML wins |
| `MODELS_PATH_KEYS` | Declares which `params` keys hold checkpoint paths so relative values resolve under `SCFM_MODELS_PATH` automatically |

Sources: [extractor.py](src/scfm_cancer_eval/features/extractor.py#L8-L56), [mock_extractor.py](src/scfm_cancer_eval/features/mock_extractor.py#L26-L59)

## Handling Model Checkpoints

Checkpoint handling follows one rule: **keep large weights outside the package**. A direct adapter (Option 1) can take any absolute path in its constructor. Extractors that subclass `EmbeddingExtractor` can instead declare `MODELS_PATH_KEYS` — any *relative* value for those parameter keys is then resolved against the `SCFM_MODELS_PATH` environment variable at construction time, while absolute paths pass through untouched:

| Path form | Resolution |
| --- | --- |
| `/abs/path/weights.pt` | Used as-is (normalized) |
| `my-model/best_model.pt` with `SCFM_MODELS_PATH=/mnt/models` | `/mnt/models/my-model/best_model.pt` |
| Empty string | Passed through unchanged |

This mirrors how the benchmark treats datasets: relative `dataset.path` values resolve under `SCFM_DATA_PATH`. A practical habit from the repository docs: record a model version or checksum in your own notes when you compare runs over time, since the adapter itself does not enforce it.

Sources: [adding-a-model.md](docs/adding-a-model.md#L88-L96), [setup_path.py](src/scfm_cancer_eval/setup_path.py#L27-L55), [experiment-configuration.md](docs/experiment-configuration.md#L62-L73)

## Choosing an Environment for Conflicting Dependencies

Foundation models often demand conflicting package versions (different `torch` builds, pinned `scanpy`, CUDA extensions). The framework solves this with **Pixi environment isolation**: each bundled model lives in its own environment, and yours can too. The adapter API does not change across environments — only the environment you launch from does.

```bash
# Bundled baselines in the default environment
pixi run -e default run-exp exp/pca/n50/brca_cell_type.yaml

# A model with its own dependency stack
pixi run -e geneformer run-exp exp/geneformer/V1-10M-i2048/brca_cell_type.yaml
```

Available bundled environments include `default`, `geneformer`, `scvi`, `scgpt`, `scimilarity`, `cellplm`, `state`, `scf`, `nicheformer`, `scconcept`, and `scbert`; `pixi.toml` shows how each is declared so you can copy the pattern for your model. The [Pixi Environment Isolation](16-pixi-environment-isolation) page explains this system in depth.

Sources: [adding-a-model.md](docs/adding-a-model.md#L98-L102), [running-evaluations.md](docs/running-evaluations.md#L68-L86)

## Running the Evaluation and Tuning Options

The `evaluate()` function accepts an optional `EvaluationOptions` object for runtime knobs that belong to neither the model nor the dataset. The defaults are sensible for a first run:

```python
from scfm_cancer_eval import evaluate, EvaluationOptions

result = evaluate(
    model=MyModelAdapter("/models/my-model"),
    dataset="datasets/brca/cell_type/dataset_full.yaml",
    task="embedding",
    output_dir="./output",
    options=EvaluationOptions(seed=42, max_cells=10000),
)
```

| Option | Default | Purpose |
| --- | --- | --- |
| `seed` | `42` | Random seed applied before the run starts |
| `max_cells` | `None` | Cap on cells loaded (useful for quick smoke tests) |
| `max_cells_stratify` | `None` | Column used to stratify the cell cap (e.g. `donor_id`) |
| `evaluate_embedding` | `True` | Compute embedding metrics |
| `visualize` | `False` | Produce visualizations for the run |

The equivalent CLI flags exist for YAML runs: `--seed`, `--max-cells`, and `--max-cells-stratify`. Set `SCFM_VALIDATE_EXP=1` to check model and data constraints before the run starts — recommended for your first custom-model run.

Sources: [api.py](src/scfm_cancer_eval/api.py#L18-L25), [running-evaluations.md](docs/running-evaluations.md#L88-L99)

## Understanding the Results

A finished run writes a standard artifact set into your output directory, and the `RunResult` returned by `evaluate()` points you straight at the two most important ones:

```mermaid
flowchart TD
    R["RunResult from evaluate()"] --> A["results_path → results.json<br/>metrics + provenance"]
    R --> B["metrics_path → metrics.json<br/>compact summary"]
    R --> C["output_dir → data.h5ad,<br/>resolved_config.yaml,<br/>run_summary.json"]
    A --> D["result.payload, result.status,<br/>result.evaluations"]
```

| Artifact | Contents |
| --- | --- |
| `results.json` | Full metrics and provenance: resolved inputs, run identity, evaluations |
| `metrics.json` | Compact metric summary |
| `resolved_config.yaml` | The exact merged configuration that ran |
| `data.h5ad` | Embeddings and observations |
| `metrics_runs.csv` | Flat, one-row-per-run index at the output root |

The `RunResult` object exposes `run_id`, `status`, and `evaluations` properties, and `from_path()` validates that the file's `run_id` matches what was expected — so a stale or mismatched `results.json` is caught for you.

Sources: [contracts.py](src/scfm_cancer_eval/contracts.py#L49-L100), [running-evaluations.md](docs/running-evaluations.md#L101-L117)

## Comparing Your Model with Bundled Models

Because custom and bundled models flow through the same runner, comparison is a matter of *using the same dataset and task for each model*. `results.json` stores the resolved inputs and metrics for every run, and `metrics_runs.csv` under `SCFM_OUTPUT_PATH` accumulates a flat index across runs. To browse results in a browser report:

```bash
scfm-eval report "$SCFM_OUTPUT_PATH"
```

That writes `report/report.html`, `report/comparison.json`, and `report/comparison.csv`. For deeper analysis workflows — including the publication-grade figures — see [Reporting and Comparison Tools](15-reporting-and-comparison-tools) and [Benchmark Metrics Suite](11-benchmark-metrics-suite).

Sources: [adding-a-model.md](docs/adding-a-model.md#L104-L105), [running-evaluations.md](docs/running-evaluations.md#L113-L121)

## Troubleshooting

| Symptom | Likely cause | Fix |
| --- | --- | --- |
| `TypeError: model must provide output_key and fit_transform(loader)` | Adapter missing a contract member | Add both `output_key` (string) and a callable `fit_transform(loader)` |
| `ValueError: adapter must be a fully qualified class path` | `adapter` string not dotted | Use `package.module.ClassName` format |
| `ValueError: provide exactly one of experiment or dataset` | Both or neither config source given | Pass exactly one of `dataset=` or `experiment=` |
| Module not found for `embedding.module` | Adapter not installed in the active Pixi env | Install your package into that environment, or run from `-e default` |
| Checkpoint path resolves to a missing file | Relative path without `MODELS_PATH_KEYS` declared | Declare the key in `MODELS_PATH_KEYS`, or pass an absolute path |
| Metrics differ between runs | Different seed, cell cap, or dataset/task | Keep `EvaluationOptions` identical; check `resolved_config.yaml` per run |

Sources: [api.py](src/scfm_cancer_eval/api.py#L47-L76), [contracts.py](src/scfm_cancer_eval/contracts.py#L29-L38), [test_api.py](tests/test_api.py#L125-L133), [extractor.py](src/scfm_cancer_eval/features/extractor.py#L29-L34)

## Where to Go Next

You now have a working custom-model evaluation. The natural next steps in the documentation:

1. **[Adapter Protocol and Evaluate API](13-adapter-protocol-and-evaluate-api)** — the deep-dive companion to this page, covering the full contract details
2. **[Experiment Runner Pipeline](7-experiment-runner-pipeline)** — what happens inside `Experiment.run()` after your adapter returns embeddings
3. **[Embedding Extractor Interface](10-embedding-extractor-interface)** — internals of the base class you subclassed
4. **[Pixi Environment Isolation](16-pixi-environment-isolation)** — building a dedicated environment for your model's dependencies
5. **[Reporting and Comparison Tools](15-reporting-and-comparison-tools)** — turning `metrics_runs.csv` into comparison tables and reports

If your team integrates many models, the agentic governance track — starting with [Discovery Agent and Model Catalog](19-discovery-agent-and-model-catalog) and [Pre-Run Approval Bundles](22-pre-run-approval-bundles) — adds planning and review gates on top of the same adapter contract you just used.



This page walks you from a fresh clone to your first validated benchmark result in six steps: install the workspace, configure paths, download data and weights, run one experiment, inspect the run directory, and build an offline comparison report. Every command shown here is taken verbatim from the repository's own documentation and entry points, so you can follow along without guessing. The page covers only the shortest working path — deeper topics (environment internals, YAML merge rules, adapter protocol) are handed off to the pages they belong to at the end.

![scFM BenchScope](https://github.com/marakeby/scfm-benchscope/blob/main/docs/assets/scfm-benchscope-logo.png?raw=true)

## The Journey at a Glance

Before diving into commands, it helps to see the whole happy path. The framework has three kinds of inputs you supply (**data**, **weights**, **output locations**) and one decision you make (**which model environment to run in**); everything else — config merging, embedding extraction, metric computation, report generation — is handled by the runner. The diagram below is the map for the rest of this page: each numbered stage corresponds to one section that follows.

```mermaid
flowchart TD
    A["Step 1<br/>pixi install --frozen"] --> B["Step 2<br/>Set SCFM_DATA_PATH /<br/>SCFM_MODELS_PATH / SCFM_OUTPUT_PATH"]
    B --> C["Step 3<br/>pixi run download-data<br/>pixi run download-models"]
    C --> D{"Step 4<br/>Pick your first run"}
    D -->|"CPU baseline<br/>(verify the harness)"| E["pixi run -e default run-exp<br/>exp/pca/n50/brca_cell_type.yaml"]
    D -->|"Pretrained model"| F["pixi run -e scgpt run-exp<br/>exp/scgpt/cancer-i2048/brca_cell_type.yaml"]
    E --> G["Step 5<br/>Run directory:<br/>results.json · metrics.json · data.h5ad"]
    F --> G
    G --> H["Step 6<br/>scfm-eval report $SCFM_OUTPUT_PATH"]
    H --> I["report/report.html<br/>filter · compare · export"]
```

Sources: [README.md](README.md#L11-L55), [docs/running-evaluations.md](docs/running-evaluations.md#L73-L126)

## Step 1: Install the Workspace

The recommended route is **Pixi**, because each model's dependencies live in a separate, locked environment rather than one shared Python install. From the repository root, run three commands: install from the committed lockfile, verify that the scientific stack imports, and optionally run the test suite to confirm your machine is in good shape.

```bash
pixi install --frozen
pixi run -e default check-imports
pixi run -e default test
```

The `--frozen` flag guarantees a reproducible install against the committed `pixi.lock`, so everyone gets identical dependency versions. Note that this workspace officially targets **Linux x86-64** — the `platforms` list in `pixi.toml` contains only `linux-64`, so Windows and macOS users should plan to work inside a container or a Linux VM.

If Pixi does not fit your workflow, two alternatives exist, but they trade away model support:

| Path | Command | Best for | Trade-off |
| --- | --- | --- | --- |
| **Pixi** | `pixi install --frozen` | Running bundled pretrained models | None for evaluation use |
| **pip** | `python -m pip install .` | Using only the Python library (`evaluate()` API) | Does not install any pretrained model's dependencies |
| **Docker** | `docker build -t scfm-eval:default .` | Fully isolated runtime, GPU hosts | Image build step; needs NVIDIA Container Toolkit for GPUs |

Sources: [docs/installation.md](docs/installation.md#L9-L89), [pixi.toml](pixi.toml#L15-L19), [pixi.toml](pixi.toml#L36-L67)

> [!TIP]
> The Pixi design is "one environment per model": a shared core harness (torch, scanpy, anndata, scikit-learn) plus one model-specific feature layered on top, each solved and installed independently under `.pixi/envs/<name>/`. This is why every later command repeats `-e <env-name>` — you are naming the environment, not just switching modes. Models with incompatible pins (e.g. old NumPy) get fully isolated stacks via `no-default-feature`.

Sources: [pixi.toml](pixi.toml#L1-L13), [pixi.toml](pixi.toml#L69-L73)

## Step 2: Point the Framework at Your Data

The runner never hardcodes absolute paths. Instead, three environment variables tell it where datasets, model weights, and results live, and the bundled YAML configs reference them **relatively**. Set these before starting Python or running any experiment:

```bash
export SCFM_DATA_PATH=/path/to/datasets
export SCFM_MODELS_PATH=/path/to/model-weights
export SCFM_OUTPUT_PATH="$PWD/output"
```

| Variable | Used for |
| --- | --- |
| `SCFM_DATA_PATH` | Relative `dataset.path` values |
| `SCFM_MODELS_PATH` | Relative checkpoint paths |
| `SCFM_OUTPUT_PATH` | Run directories and `metrics_runs.csv` |
| `SCFM_PARAMS_PATH` | Optional replacement for the bundled YAML root |

If you prefer files over shell exports, copy `scripts/config/runtime_paths.env.example` and source `scripts/set_runtime_paths.sh` instead — both ship with the repository.

Sources: [README.md](README.md#L14-L16), [docs/running-evaluations.md](docs/running-evaluations.md#L35-L58), [scripts/config/runtime_paths.env.example](scripts/config/runtime_paths.env.example)

## Step 3: Fetch Datasets and Model Weights

Weights and datasets are deliberately **not** inside the Pixi environments; they live outside at the paths you just configured. The repository ships download tasks that cover GCS, HTTP, rsync, Git LFS, and Hugging Face sources. Start by copying the two example config files, edit them to point at your sources, then run the bundled tasks:

```bash
cp scripts/config/data_download.env.example scripts/config/data_download.env
cp scripts/config/model_weights.env.example scripts/config/model_weights.env

# Edit both files, then:
pixi run download-data
pixi run download-models
```

You can equally copy files into `SCFM_DATA_PATH` and `SCFM_MODELS_PATH` yourself — the framework only cares that the files exist where the configs expect them.

Sources: [docs/running-evaluations.md](docs/running-evaluations.md#L60-L71), [pixi.toml](pixi.toml#L23-L34)

## Step 4: Run Your First Experiment

Experiment paths such as `exp/scgpt/cancer-i2048/brca_cell_type.yaml` refer to the **bundled configuration tree** under `src/scfm_cancer_eval/yaml/`. A good first run is the PCA baseline: it needs no model weights and runs on CPU, so it verifies the entire harness (data loading → embedding → metrics → reports) with minimal setup. The Geneformer example shows the same pattern for a pretrained model.

```bash
# PCA baseline (default environment, CPU)
pixi run -e default run-exp exp/pca/n50/brca_cell_type.yaml

# scGPT pretrained model (own environment)
pixi run -e scgpt run-exp exp/scgpt/cancer-i2048/brca_cell_type.yaml
```

To demystify what `run-exp` actually receives, look at the PCA experiment file — it is eight lines of composition, not a monolithic config. The experiment YAML names a dataset and a model; the dataset fragment defines loading, QC, and preprocessing; the model fragment defines the embedding method and its parameters:

```mermaid
flowchart LR
    E["exp/pca/n50/<br/>brca_cell_type.yaml"] -->|"dataset include"| D["datasets/brca/cell_type/<br/>dataset_full.yaml"]
    E -->|"model include"| M["models/pca/n50.yaml"]
    D --> R["Experiment Runner<br/>(merge → load → embed → evaluate)"]
    M --> R
    R --> O["Run directory outputs<br/>Step 5"]
```

The dataset fragment is where `SCFM_DATA_PATH` meets a real file: `path: brca_full/cells_only_13gigs.h5ad` resolves relative to the data root, together with a label key (`cell_types`), a batch key (`donor_id`), and normalization settings. The model fragment declares `method: PCA` with `n_components: 50`. That separation is what lets the same dataset be evaluated against a dozen models.

> [!TIP]
> The `model:`/`dataset:`/`experiment:` indirection is not arbitrary — it is a **composition system**. Relative includes resolve against the bundled YAML tree (or `SCFM_PARAMS_PATH` if set), and external runs land in `$SCFM_OUTPUT_PATH/external/<config-hash>/`. Understanding this makes every `exp/...` path on this page readable, and it is the same mechanism you will use later to write your own experiments.

Sources: [README.md](README.md#L17-L33), [src/scfm_cancer_eval/yaml/exp/pca/n50/brca_cell_type.yaml](src/scfm_cancer_eval/yaml/exp/pca/n50/brca_cell_type.yaml#L1-L8), [src/scfm_cancer_eval/yaml/datasets/brca/cell_type/dataset_full.yaml](src/scfm_cancer_eval/yaml/datasets/brca/cell_type/dataset_full.yaml#L1-L36), [src/scfm_cancer_eval/yaml/models/pca/n50.yaml](src/scfm_cancer_eval/yaml/models/pca/n50.yaml#L1-L10), [docs/running-evaluations.md](docs/running-evaluations.md#L89-L96)

### Choosing a first run

The `-e` flag must match the model. These pairings are documented and used by the repository's own helper scripts:

| Goal | Environment | Bundled experiment |
| --- | --- | --- |
| CPU smoke test / baseline | `default` | `exp/pca/n50/brca_cell_type.yaml` |
| Pretrained transformer | `scgpt` | `exp/scgpt/cancer-i2048/brca_cell_type.yaml` |
| Geneformer V1 | `geneformer` | `exp/geneformer/V1-10M-i2048/brca_cell_type.yaml` |
| scVI | `scvi` | `exp/scvi/default/brca_cell_type.yaml` |

Other available environments: `scimilarity`, `cellplm`, `state`, `scf`, `nicheformer`, `scconcept`, `scbert`. Two optional controls are useful on first runs — capping cell count and fixing the seed keep runtime predictable and results reproducible:

```bash
pixi run -e default run-exp exp/pca/n50/brca_cell_type.yaml \
  --seed 42 \
  --max-cells 10000 \
  --max-cells-stratify donor_id
```

Sources: [README.md](README.md#L28-L33), [docs/running-evaluations.md](docs/running-evaluations.md#L73-L98)

## Step 5: Inspect the Run Directory

The command prints the `save_dir` when the run starts, and a finished run writes a consistent set of files there. As a beginner, treat `results.json` as the single source of truth — it is schema-validated and carries metrics, provenance, inputs, and artifact paths together; the rest are convenience views of the same run.

| File | Contents |
| --- | --- |
| `results.json` | Validated metrics, provenance, inputs, and artifacts |
| `resolved_config.yaml` | The exact merged configuration that ran |
| `run_summary.json` | Paths and timestamps |
| `metrics.json` | Compact embedding and classification metrics |
| `embedding_metrics.csv` | Embedding metrics (if enabled) |
| `data.h5ad` | Generated embeddings plus observations |

The output root also gains `metrics_runs.csv` — one summary row per finished run — which is what the reporting step aggregates.

Sources: [README.md](README.md#L37-L48), [docs/running-evaluations.md](docs/running-evaluations.md#L100-L119)

## Step 6: Build a Comparison Report

One command turns your run directory into a filterable, offline HTML report. This works across as many completed runs as you have — it is the standard way to compare models side by side without a server:

```bash
scfm-eval report "$SCFM_OUTPUT_PATH"
```

The command writes `report/report.html` (filter runs, compare metrics, download stable JSON/CSV exports), plus `report/comparison.json` and `report/comparison.csv` for programmatic use. `report` is one of several subcommands on the `scfm-eval` CLI — the others (`compare`, `candidate`, `contract`, `plan`, `approval`, `execute`, `review`) belong to comparison and model-governance workflows covered on their own pages.

Sources: [README.md](README.md#L50-L55), [docs/running-evaluations.md](docs/running-evaluations.md#L120-L126), [src/scfm_cancer_eval/cli.py](src/scfm_cancer_eval/cli.py#L8-L19)

## Alternative Entry Point: The Python API

If you have an installed model of your own, you can skip YAML authoring entirely and call the public `evaluate()` function with a small adapter object. The contract is deliberately minimal: an object providing an `output_key` attribute and a `fit_transform(loader)` method. The runner builds the rest of the configuration around your adapter.

```python
from scfm_cancer_eval import evaluate

result = evaluate(
    model=MyModelAdapter(checkpoint="/models/my-model"),
    dataset="datasets/brca/cell_type/dataset_full.yaml",
    task="embedding",
    output_dir="./output",
)

print(result.results_path)
print(result.status)
```

What you get back is a `RunResult` — a frozen dataclass exposing `run_id`, `output_dir`, `results_path`, `metrics_path`, the validated `payload`, and convenience properties `status` and `evaluations`. Note that `dataset` and `experiment` are mutually exclusive: pass exactly one. An installed model evaluated this way does not need to be registered in the repository.

Sources: [README.md](README.md#L57-L75), [src/scfm_cancer_eval/api.py](src/scfm_cancer_eval/api.py#L112-L161), [src/scfm_cancer_eval/contracts.py](src/scfm_cancer_eval/contracts.py#L13-L19), [src/scfm_cancer_eval/contracts.py](src/scfm_cancer_eval/contracts.py#L49-L100)

## Troubleshooting First Runs

Three failure modes account for most beginner friction. Check them in this order before digging deeper:

| Symptom | Likely cause | Fix |
| --- | --- | --- |
| `check-imports` fails | Incomplete or stale Pixi install | Re-run `pixi install --frozen`; it installs from the committed `pixi.lock` |
| Dataset or checkpoint not found | `SCFM_*` variables unset in the current shell, or file missing | Re-export the three variables; the dataset fragment's `path` resolves relative to `SCFM_DATA_PATH` |
| CUDA reports `False` on a GPU VM | CPU-only PyTorch in the default environment | Run `pixi run verify-gpu`; if still `False`, use a model environment with CUDA builds (e.g. `geneformer`, `scgpt`) or the Docker route |
| Config errors before a run starts | Model/data constraints not yet checked | Set `SCFM_VALIDATE_EXP=1` to validate constraints before the run starts |

Sources: [docs/installation.md](docs/installation.md#L76-L89), [docs/running-evaluations.md](docs/running-evaluations.md#L97-L98), [docs/running-evaluations.md](docs/running-evaluations.md#L128-L134), [pixi.toml](pixi.toml#L33), [src/scfm_cancer_eval/yaml/datasets/brca/cell_type/dataset_full.yaml](src/scfm_cancer_eval/yaml/datasets/brca/cell_type/dataset_full.yaml#L6)

## Where to Go Next

You have now completed the minimal loop: install → configure → download → run → report. The natural next pages in the catalog, in reading order:

- **[Installation and Environments](3-installation-and-environments)** — the pip/Docker paths, per-environment dependency details, and GPU setups hinted at in Step 1
- **[Dataset and Weights Setup](4-dataset-and-weights-setup)** — everything behind Step 3: download script formats, GCS/Hugging Face sources, and expected directory layouts
- **[Evaluating Your Own Model](5-evaluating-your-own-model)** — the full adapter walkthrough behind the five-line API example above
- **[Architecture Overview](6-architecture-overview)** — the big picture of how the pieces you just used fit together
- **[Reporting and Comparison Tools](15-reporting-and-comparison-tools)** — deeper `report`/`compare` options beyond the single command in Step 6

When you are ready to author custom experiments rather than reuse bundled ones, jump to **[YAML Composition System](8-yaml-composition-system)**, and for the internals of what `run-exp` executes, see **[Experiment Runner Pipeline](7-experiment-runner-pipeline)**.


![scfm-benchscope logo](<https://github.com/marakeby/scfm-benchscope>/blob/main/docs/assets/scfm-benchscope-logo.png?raw=true)

# Bundled Benchmark Suites

scFM BenchScope ships a complete, ready-to-run cancer evaluation suite as configuration files inside the package itself. This page explains what those bundles contain — the dataset definitions, the shared task settings, the per-model experiment files, and the shell scripts that sweep them all — and how a single command turns them into reproducible runs. By the end, you will know exactly what happens when you type `scfm-eval exp/scgpt/cancer-i2048/brca_cell_type.yaml`, and which file to edit if you want to adapt the suite.

This page sits in the *Reproducible Execution* section: [Pixi Environment Isolation](16-pixi-environment-isolation) explains *which Python environment* runs your code, [Per-Model Docker Images](17-per-model-docker-images) explains *which container*, and this page explains *what work is queued up* — the benchmarks themselves.

Sources: [README.md](README.md#L1-L10), [setup_path.py](src/scfm_cancer_eval/setup_path.py#L5-L9)

## What Ships in the Box: the `yaml/` Configuration Tree

The entire benchmark suite lives under `src/scfm_cancer_eval/yaml/`, and the runner finds it automatically: `setup_path.py` defines `PARAMS_PATH` as the `yaml/` folder inside the installed package. Nothing needs to be downloaded or generated — the definitions travel with the code. The README makes this explicit: "Experiment paths such as `exp/scgpt/...` refer to the bundled configuration tree under `src/scfm_cancer_eval/yaml/`."

The tree is organized into five directories, each with a distinct role:

| Directory | Role | Contents |
|---|---|---|
| `yaml/datasets/` | Benchmark datasets | `brca/` (5 sub-benchmarks), `crc/`, `luad/`, `melanoma/`, `pancancer/` |
| `yaml/exp/` | Experiment entry points | One folder per model checkpoint, one YAML per benchmark |
| `yaml/models/` | Embedding extractor settings | One YAML per model checkpoint |
| `yaml/tasks/` | Shared downstream task | `classification.yaml` (RandomForest) |
| `yaml/grids/` | Finetuning sweeps | Geneformer finetune grid definitions |

Sources: [setup_path.py](src/scfm_cancer_eval/setup_path.py#L5-L9), [README.md](README.md#L43-L44)

> [!TIP]
> You can point `SCFM_PARAMS_PATH` at your own `yaml/` tree to run a custom suite without modifying the package — the override takes precedence over the bundled folder. This is the sanctioned way to fork a benchmark while keeping the runner untouched.

## The Benchmark Matrix: 9 Tasks × ~18 Model Configurations

The suite crosses two axes. The **dataset axis** defines nine cancer benchmarks, each stored as a dataset YAML: five breast-cancer tasks (`brca/cell_type`, `brca/cancer_subtype`, `brca/chemo`, `brca/immunotherapy_pre_post`, `brca/outcome`), two lung-adenocarcinoma tasks (`luad/cancer_stage`, `luad/tki`), colorectal mismatch-repair status (`crc/mmr`), and melanoma therapy response (`melanoma/response`). The **model axis** defines the checkpoints under `yaml/exp/`: strong baselines (`hvg`, `pca/n20|n50|n100`, `scvi`), eleven foundation models (`geneformer` V1/V2 variants, `scgpt` cancer + human, `scfoundation`, `scimilarity`, `cellplm`, `scconcept`, `nicheformer`, `state`), plus finetune variants.

Each `exp/<model>/<checkpoint>/<task>.yaml` file is one cell of this matrix — a single benchmark job. For example, `exp/scgpt/cancer-i2048/` contains the nine benchmark files for the scGPT cancer checkpoint, and nearly every other model folder repeats the same nine filenames. This deliberate symmetry is what makes cross-model comparison meaningful: every foundation model is scored on the *identical* nine tasks.

Sources: [brca/cell_type/dataset_full.yaml](src/scfm_cancer_eval/yaml/datasets/brca/cell_type/dataset_full.yaml#L1-L10), [cancer_subtype/cancer_cells.yaml](src/scfm_cancer_eval/yaml/datasets/brca/cancer_subtype/cancer_cells.yaml#L6-L17), [yaml/exp/ tree](src/scfm_cancer_eval/yaml/exp/scgpt/cancer-i2048/brca_cell_type.yaml#L1-L7)

## Anatomy of One Benchmark Job

Every experiment YAML is intentionally tiny because it is a *composition* of the bundled pieces. Look at the scGPT cell-type job: it names the dataset include, the model include, and one override (`classification: skip: True` turns this into an embedding-only benchmark — embeddings are extracted and evaluated, but no classifier is trained).

```mermaid
flowchart TB
    CLI["scfm-eval exp/scgpt/cancer-i2048/brca_cell_type.yaml"] --> EXP
    subgraph BUNDLE["Bundled tree under PARAMS_PATH (yaml/)"]
        EXP["exp/scgpt/cancer-i2048/<br/>brca_cell_type.yaml"] -- "dataset:" --> DS["datasets/brca/cell_type/<br/>dataset_full.yaml"]
        EXP -- "model:" --> MD["models/scgpt/<br/>cancer-i2048.yaml"]
    end
    MD -- "module/class" --> CODE["features.scgpt_extractor<br/>(Python extractor)"]
    DS -- "dataset.path" --> DATA["SCFM_DATA_PATH/<br/>brca_full/cells_only_13gigs.h5ad"]
    MD -- "weights dir" --> WTS["SCFM_MODELS_PATH/scGPT/<br/>checkpoint"]
    EXP -- "deep merge" --> RUN["run_exp runner<br/>(merged config in, results.json out)"]
```

To read this diagram: the CLI path is resolved relative to `PARAMS_PATH`; the entry file lists *includes*, the merger recursively loads each include (guarding against cycles) and deep-merges them, with the entry file's own keys winning last; final absolute locations for data and weights come from environment variables, not from the bundle. The merge logic mirrors the runner exactly via `load_merged_experiment_config`, which also accepts the aliases `bases`/`defaults`, `datasets`, `models`, and `classifications` as include lists.

Sources: [exp/scgpt/cancer-i2048/brca_cell_type.yaml](src/scfm_cancer_eval/yaml/exp/scgpt/cancer-i2048/brca_cell_type.yaml#L1-L7), [models/scgpt/cancer-i2048.yaml](src/scfm_cancer_eval/yaml/models/scgpt/cancer-i2048.yaml#L1-L13), [exp_yaml_merge.py](src/scfm_cancer_eval/utils/exp_yaml_merge.py#L35-L104)

### What the Includes Contain

The **dataset fragment** is the scientific definition of the benchmark. `datasets/brca/cell_type/dataset_full.yaml` pins the loader class (`H5ADLoader`), the data file (`brca_full/cells_only_13gigs.h5ad`, relative to `SCFM_DATA_PATH`), the label and batch columns (`cell_types`, `donor_id`), cohort filters (Pre-timepoint only), fixed train/CV split files under `data_splits/`, the label map, QC thresholds, normalization settings, and the HVG recipe. Because splits ship as fixed JSON files, every model sees the same patients — the fairness guarantee of the whole suite.

The **model fragment** selects the extractor: `models/scgpt/cancer-i2048.yaml` points at `features.scgpt_extractor.scGPT_Exractor` with parameters like `batch_size: 16`, `n_bins: 51`, and `max_seq_len: 2048`. The **task fragment** (`tasks/classification.yaml`) is shared by all classification benchmarks: a RandomForest with `n_estimators: 100`, `max_depth: 5`, cross-validation on, and three aggregation strategies (`avg`, `mil`, `vote`) that convert cell embeddings to patient-level predictions.

Sources: [dataset_full.yaml](src/scfm_cancer_eval/yaml/datasets/brca/cell_type/dataset_full.yaml#L1-L36), [models/scgpt/cancer-i2048.yaml](src/scfm_cancer_eval/yaml/models/scgpt/cancer-i2048.yaml#L1-L13), [tasks/classification.yaml](src/scfm_cancer_eval/yaml/tasks/classification.yaml#L1-L39)

## Where Paths Come From at Runtime

The bundle deliberately separates *what* to run (YAML, shipped) from *where things live* (environment, per machine). Four variables control this, with sensible working-directory defaults:

| Variable | Resolved to | Used for |
|---|---|---|
| `SCFM_PARAMS_PATH` | Bundled `yaml/` by default | Locating experiment/dataset/model YAMLs |
| `SCFM_DATA_PATH` | `./data` by default | Resolving `dataset.path` (h5ad files, split JSONs) |
| `SCFM_MODELS_PATH` | `./models` by default | Resolving relative weight paths via `resolve_under_models_path` |
| `SCFM_OUTPUT_PATH` | `./output` by default | Run directories and the global `metrics_runs.csv` ledger |

The dataset path inside YAML (e.g. `brca_full/cells_only_13gigs.h5ad`) is joined onto `DATA_PATH` at runtime, and the runner derives the output folder from the CLI path itself — a bundled experiment like `exp/scgpt/cancer-i2048/brca_cell_type.yaml` writes to the same-shaped path under `OUTPUT_PATH`, keeping results traceable to their configuration.

Sources: [setup_path.py](src/scfm_cancer_eval/setup_path.py#L13-L42), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L91-L113)

## The `run/` Suite Scripts: Sweeping the Whole Matrix

Typing one benchmark at a time is fine for exploration, but the suite also ships orchestration scripts in `run/`. The modern pattern is **one script per model environment**, each invoking the CLI through its matching Pixi environment. `run/eval_scgpt_cancer.sh` is a readable example: nine lines, one per benchmark, each of the form `pixi run -e scgpt scfm-eval exp/scgpt/cancer-i2048/<task>.yaml` — embedding task first, then the classification tasks grouped by cancer type.

The **master orchestrator** is `run/eval_all.sh`. It runs all seventeen per-model scripts in sequence (PCA and HVG baselines first, foundation models next, Geneformer finetune variants last), and it is engineered for long unattended queues:

| Behavior | Mechanism |
|---|---|
| Continue past failures (default) | `EVAL_CONTINUE_ON_ERROR=1`; failures are counted and reported at the end |
| Stop at first failure | Pass `--fail-fast` |
| Run from any directory | Derives repo root from the script's own path, then `cd`s there |
| Missing script handling | Warns and skips instead of crashing |

Sources: [eval_scgpt_cancer.sh](run/eval_scgpt_cancer.sh#L1-L20), [eval_all.sh](run/eval_all.sh#L1-L83)

> [!TIP]
> The per-model script boundary is not arbitrary: it marks the environment switch. scGPT, Geneformer, and the other foundation models have mutually incompatible dependency sets, so `eval_all.sh` never mixes them inside one process — each line inherits the isolated Pixi environment named on that line. This is why [Pixi Environment Isolation](16-pixi-environment-isolation) and [Per-Model Docker Images](17-per-model-docker-images) pair naturally with this page.

## Legacy vs. Current Suite Layout

The repository carries two generations of suite files side by side, and beginners should recognize both. The **current layout** is what you saw above: entry files under `exp/<model>/<checkpoint>/` with includes named `datasets/...` and `models/...`, invoked through `scfm-eval` in `run/eval_*.sh`. The **legacy layout** appears in `run/run.sh`, `run/run_brca.sh`, and `run/run_subtype.sh`, and in the `exp/subtype/` folder: jobs are named `brca_full/<task>/<model>.yaml`, datasets are referenced as `brca_full/subtype/dataset_shared.yaml`, classification configs live per-task, and model configs sit under a `refactored/models/...` prefix, invoked via the module form `python -m scfm_cancer_eval.run.run_exp`.

Both generations flow through the same merge function, so the semantics are identical — only the file naming and include prefixes differ. The legacy scripts also contain progress annotations (`#Done`, `#error`) from the original benchmark campaign. For new work, prefer the `exp/<model>/<checkpoint>/` layout and the `eval_*.sh` scripts; treat legacy paths as historical record.

Sources: [exp/subtype/scgpt_cancer.yaml](src/scfm_cancer_eval/yaml/exp/subtype/scgpt_cancer.yaml#L1-L8), [run_brca.sh](run/run_brca.sh#L1-L56), [run_subtype.sh](run/run_subtype.sh#L1-L36), [run.sh](run/run.sh#L1-L36)

## Running Your First Bundled Benchmark

The complete loop for a bundled job, for a beginner, is three environment variables plus one command — exactly as the README's quick start shows. Set `SCFM_DATA_PATH`, `SCFM_MODELS_PATH`, and `SCFM_OUTPUT_PATH` (see [Dataset and Weights Setup](4-dataset-and-weights-setup) for obtaining the files), then run one cell of the matrix:

```bash
# scGPT cell-type benchmark: embeddings + embedding metrics only
pixi run -e scgpt run-exp exp/scgpt/cancer-i2048/brca_cell_type.yaml

# A classification benchmark from the same checkpoint
pixi run -e scgpt scfm-eval exp/scgpt/cancer-i2048/brca_subtype.yaml
```

Each completed run prints its run directory containing `results.json` (validated metrics and provenance), `resolved_config.yaml` (the exact merged configuration — your audit trail), `metrics.json`, and `data.h5ad`, and appends a summary row to `$SCFM_OUTPUT_PATH/metrics_runs.csv`. After several runs, `scfm-eval report "$SCFM_OUTPUT_PATH"` builds an offline comparison report.

Sources: [README.md](README.md#L20-L63), [eval_scgpt_cancer.sh](run/eval_scgpt_cancer.sh#L10-L13)

## Where to Go Next

The bundle answers *what to run*; the adjacent pages explain the machinery around it. A logical progression:

1. [Experiment Runner Pipeline](7-experiment-runner-pipeline) — what `run_exp` does step by step after merging your bundle include.
2. [YAML Composition System](8-yaml-composition-system) — deep rules of includes, deep merge, and overrides if you want to author your own experiment files.
3. [Data Loading and Preprocessing](9-data-loading-and-preprocessing) — how the dataset fragments (QC, normalization, splits) are executed.
4. [Benchmark Metrics Suite](11-benchmark-metrics-suite) — what the `metrics.json` numbers mean.
5. [Reporting and Comparison Tools](15-reporting-and-comparison-tools) — turning many bundled runs into comparative reports and paper figures.

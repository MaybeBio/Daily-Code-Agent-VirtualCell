

Welcome to **scFM BenchScope**! This page gives you a beginner-friendly map of the entire repository: what it is for, how its pieces fit together, and where to go next. It is the recommended first stop before diving into installation, configuration, or the deep-dive architecture chapters. By the end of this page you will be able to name the main subsystems — the evaluation engine, the YAML composition system, the metrics suite, the reproducibility tooling, and the agentic governance workflow — and know exactly which catalog page explains each one in depth.

Sources: [README.md](README.md#L5-L8), [docs/README.md](docs/README.md#L1-L22)

## What is scFM BenchScope?

scFM BenchScope (package name `scfm-cancer-eval`) is an evaluation harness for **single-cell foundation models** (scFMs): large pretrained models that turn gene-expression measurements of individual cells into numerical embeddings. The repository lets you score those embeddings — and downstream classifiers built on them — using **reproducible datasets, tasks, and metrics**, so that different models are compared under identical conditions rather than ad-hoc setups. It ships with per-model Python environments, per-model Docker images, a locked dependency graph, and bundled experiment configurations for several cancer cohorts.

![scFM BenchScope logo](https://github.com/marakeby/scfm-benchscope/blob/main/docs/assets/scfm-benchscope-logo.png?raw=true)

The harness is installable as a Python package with two console entry points, `scfm-cancer-eval` and `scfm-eval`, both backed by the same CLI module, and declares its scientific core (PyTorch, Scanpy/AnnData, scikit-learn, scIB metrics) as package dependencies.

Sources: [pyproject.toml](pyproject.toml#L6-L14), [pyproject.toml](pyproject.toml#L28-L49), [README.md](README.md#L7-L8)

## Three ways to run an evaluation

The same engine is reachable through three interfaces, and understanding this is the key mental model of the repository:

1. **CLI + bundled YAML** — the "batch" style used for the paper: `pixi run -e scgpt run-exp exp/scgpt/cancer-i2048/brca_cell_type.yaml`. Paths like `exp/scgpt/...` resolve inside the bundled configuration tree `src/scfm_cancer_eval/yaml/`.
2. **Python API** — evaluate a model that is already installed without modifying the repository, by passing an adapter object that provides `output_key` and a `fit_transform(loader)` method.
3. **Reporting CLI** — after runs complete, `scfm-eval report "$SCFM_OUTPUT_PATH"` builds an offline HTML report for filtering runs and comparing metrics.

Sources: [README.md](README.md#L12-L40), [README.md](README.md#L54-L61), [api.py](src/scfm_cancer_eval/api.py#L111-L120)

The Python API contract is deliberately tiny. The `ModelAdapter` protocol only requires an attribute `output_key` (where in `AnnData.obsm` the embedding is written) and a `fit_transform(loader)` method that returns the embedding matrix; the harness translates that contract into its internal embedding-configuration shape and runs the full pipeline.

Sources: [contracts.py](src/scfm_cancer_eval/contracts.py#L10-L18), [api.py](src/scfm_cancer_eval/api.py#L51-L63)

> [!TIP]
> The public package keeps imports lazy: `scfm_cancer_eval.__init__` only resolves `evaluate`, `ModelAdapter`, `RunResult`, etc. when first accessed, so importing the library does not drag in torch/scanpy. The heavy scientific stack loads only when an evaluation actually starts.

Sources: [\_\_init\_\_.py](src/scfm_cancer_eval/__init__.py#L33-L42), [api.py](src/scfm_cancer_eval/api.py#L103-L108)

## Architecture at a glance

The diagram below shows how a single evaluation flows through the system. **Prerequisite**: read it left-to-right — configuration first, then execution, then outputs — and note the governance loop at the bottom, which gates *which* experiments are allowed to run and which results become "official".

```mermaid
flowchart LR
    subgraph Entry["Entry points"]
        CLI["pixi run -e MODEL run-exp<br/>(CLI)"]
        API["evaluate(model=..., dataset=...)"]
    end

    subgraph Composition["YAML composition"]
        DS["datasets/<br/>brca, crc, luad, ..."]
        MD["models/<br/>geneformer, scgpt, scvi, ..."]
        TK["tasks/<br/>classification"]
        MERGE["merged config<br/>(resolved_config.yaml)"]
        DS --> MERGE
        MD --> MERGE
        TK --> MERGE
    end

    subgraph Engine["Experiment runner (run_exp.py)"]
        LOAD["data loaders"]
        PRE["preprocessing / QC"]
        EXTRACT["embedding extractors<br/>+ your ModelAdapter"]
        CLASS["classification &<br/>finetuning"]
    end

    subgraph Metrics["Benchmark metrics suite"]
        EMB["embedding metrics<br/>scIB: NMI, ARI, ASW,<br/>graph_conn, LISI, kBET, PCR"]
        CLF["classification metrics<br/>accuracy, F1, AUPRC"]
    end

    subgraph Outputs["Validated outputs"]
        RES["results.json<br/>(schema v1.1.0)"]
        MTR["metrics.json"]
        H5AD["data.h5ad"]
        REP["report.html +<br/>metrics_runs.csv"]
    end

    subgraph Gov["Agentic governance loop"]
        DISC["discovery agent<br/>→ candidate files"]
        PLAN["AI integration planner"]
        APR["pre-run approval bundle<br/>(human merge + grant)"]
        REV["scientific review gate<br/>(accept / reject)"]
    end

    CLI --> MERGE
    API --> MERGE
    MERGE --> LOAD --> PRE --> EXTRACT --> EMB
    EXTRACT --> CLASS --> CLF
    EMB --> RES
    CLF --> RES
    RES --> MTR --> REP
    EXTRACT --> H5AD
    DISC --> PLAN --> APR --> EXTRACT
    REV --> REP
```

The runner is the single orchestrator: its module docstring states it handles configuration, data loading, preprocessing, feature extraction, model training, and evaluation in that order, and it caps BLAS/OpenMP thread pools *before* NumPy/PyTorch load for determinism.

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L1-L15)

On the composition side, the API enforces an important rule — you provide **exactly one** of `experiment` (a fully merged YAML) or `dataset` (+ optional `task`), and it merges the pieces with deep-merge semantics, defaulting classification to skipped when you ask for a pure embedding run.

Sources: [api.py](src/scfm_cancer_eval/api.py#L66-L100)

## Repository tour

The top-level directories map one-to-one onto the subsystems above:

```
scfm-benchscope/
├── src/scfm_cancer_eval/   # ← the harness: api, runner, extractors, metrics, schemas
│   ├── api.py               # public evaluate() API
│   ├── contracts.py         # ModelAdapter / RunResult / EvaluationModelConfig
│   ├── run/run_exp.py       # experiment runner pipeline
│   ├── data/                # dataset loaders
│   ├── features/            # per-model embedding extractors
│   ├── evaluation/eval.py   # embedding + classification metrics
│   ├── models/              # classifiers & Geneformer finetuning
│   ├── reporting/           # collect metrics, bootstrap, HTML report
│   ├── onboarding/          # governance: candidate, planner, approval, review
│   ├── schemas/             # JSON schemas (results + governance artifacts)
│   └── yaml/                # bundled datasets/, models/, exp/, tasks/, grids/
├── pixi.toml / pixi.lock   # one Python environment per model, locked
├── scfm_docker/            # per-model Dockerfiles (geneformer, scgpt, ...)
├── run/                    # shell scripts batching evaluations per model
├── scripts/                # download data/weights, VM bootstrap, validators
├── analysis/               # paper figure notebooks (Fig 2–5, Tables 6–9)
├── results/                # committed metric JSONs + bootstrap aggregates
├── docs/                   # narrative docs, static HTML report, catalog
├── planning/ & examples/   # governance workspace examples
└── tests/                  # unit tests incl. adversarial & dual-gate pipeline
```

Everything under `src/scfm_cancer_eval/yaml/` is packaged as data, so experiment configurations travel with the installed package rather than living in loose repo folders.

Sources: [pyproject.toml](pyproject.toml#L57-L62)

## Supported models and baselines

Each model lives behind an embedding extractor in `src/scfm_cancer_eval/features/` and a model YAML in `yaml/models/`. The table summarizes what is bundled today; baselines (PCA/HVG) let you contextualize whether a foundation model actually beats simple reduction methods.

| Family | Variants bundled | Notes |
|---|---|---|
| Geneformer | V1-10M (i2048), V2-104M, V2-104M-CLcancer, V2-316M (+ finetune variants) | finetuning supported, grid search configs included |
| scGPT | cancer-i2048, human-i2048 | needs torchtext via conda (env activation script) |
| scVI | default | scvi-tools based |
| CellPLM | 85M-20231027 | |
| Nicheformer | nicheformer | |
| scFoundation | — | no PyPI package; installed via helper script |
| scIMilarity | v1.1 | |
| State | se600m-epoch16 | |
| scConcept | corpus30m | |
| scBERT | — | isolated env with fully pinned deps |
| Baselines | PCA (n20/n50/n100), HVG (Seurat, 4096) | runnable in the default environment |

Sources: [pixi.toml](pixi.toml#L83-L120), [pixi.toml](pixi.toml#L17-L23), [extractor.py](src/scfm_cancer_eval/features/extractor.py)

## Bundled datasets and benchmark tasks

Experiment configurations are organized as `datasets/<cancer>/<task>.yaml` composed with a model config and an optional task config. The currently bundled benchmark surface covers five cohorts:

| Cohort | Tasks (label columns) |
|---|---|
| BRCA (breast cancer) | cell type, cancer subtype, chemo response, immunotherapy pre/post, outcome |
| CRC (colorectal) | MMR status |
| LUAD (lung adenocarcinoma) | cancer stage, TKI response |
| Melanoma | therapy response |
| Pan-cancer | cell type |

Sources: [task classification YAML](src/scfm_cancer_eval/yaml/tasks/classification.yaml), [api.py](src/scfm_cancer_eval/api.py#L84-L89)

Each evaluation emits metrics from two complementary suites. **Embedding metrics** quantify how well an embedding preserves biology while removing batch effects — e.g., cluster–label NMI and ARI computed on a Leiden resolution grid, silhouette widths, graph connectivity, iLISI/cLISI, kBET, PCR batch score, and kNN label accuracy/F1/purity, plus a composite `avg_bio` biology score. **Classification metrics** score downstream linear/kNN classifiers and finetuned heads on the tasks above. The captions file documents each metric's definition and "higher is better" direction, and the reference metric JSONs show the exact column names recorded per run.

Sources: [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L24-L35), [metrics_captions.md](analysis/embedding/metrics_captions.md#L7-L55), [embedding.metrics.json](results/embedding.metrics.json#L18-L36)

> [!TIP]
> Metric scores in the reference results are computed on 10 stratified bootstrap subsamples of 10,000 cells each, with neighbor graphs using k = 15 and cosine distance — this is why `results/embedding_bootstrap/` ships alongside the raw metrics.

Sources: [metrics_captions.md](analysis/embedding/metrics_captions.md#L1-L4)

## What a run produces

Every run writes a self-describing directory whose primary artifacts are: `results.json` (validated metrics, provenance, inputs, artifacts), `resolved_config.yaml` (the exact merged configuration, so any run can be replayed), `metrics.json` (compact embedding/classification metrics), and `data.h5ad` (the generated embeddings). Completed runs also append a summary row to `$SCFM_OUTPUT_PATH/metrics_runs.csv`, feeding the offline report.

| Artifact | Role |
|---|---|
| `results.json` | full validated payload, schema-checked against `results-v1.1.0.json` |
| `resolved_config.yaml` | exact merged experiment configuration |
| `metrics.json` | compact metrics for downstream aggregation |
| `data.h5ad` | embeddings (`AnnData`) |
| `report/report.html` | filter runs, compare metrics, export CSV/JSON |

Sources: [README.md](README.md#L42-L61), [results-v1.1.0.json](src/scfm_cancer_eval/schemas/results-v1.1.0.json#L6-L14)

The results schema requires a stable top-level shape — `schema`, `run`, `provenance`, `inputs`, `artifacts`, `evaluations`, `timing` — so cross-run comparisons and the reporting tools can rely on a contract rather than conventions. `RunResult.from_path()` re-validates any completed run from its `results.json` and exposes `.status` and `.evaluations` programmatically.

Sources: [results-v1.1.0.json](src/scfm_cancer_eval/schemas/results-v1.1.0.json#L6-L14), [contracts.py](src/scfm_cancer_eval/contracts.py#L66-L98)

## Reproducibility: one environment per model

Foundation models have notoriously conflicting dependencies, so the repository solves this with a **Pixi workspace**: a single `pixi.toml` defines a shared "default" harness environment plus one named environment per model (`pixi run -e geneformer ...`, `pixi run -e scgpt ...`), each solved and installed independently under `.pixi/envs/<name>/`, with a committed `pixi.lock` for reproducible installs. Models with irreconcilable pins (e.g., scBERT, scGPT's torchtext linkage, Geneformer's transformers `<5` constraint) get isolated features or even `no-default-feature` environments, and a set of per-model Dockerfiles under `scfm_docker/` provides fully containerized fallbacks for VM/cloud execution.

Sources: [pixi.toml](pixi.toml#L1-L24), [pixi.toml](pixi.toml#L83-L120)

The workspace also registers operational tasks you will use constantly: `run-exp` (the runner), `test` (unit tests), `validate-yaml-syntax`, `download-models`, `download-data`, `verify-gpu`, and `bootstrap-vm` — so data, weights, and environment setup are scripted rather than manual.

Sources: [pixi.toml](pixi.toml#L32-L45)

## Agentic model governance (the unique part)

Beyond evaluation, BenchScope encodes a full **human-in-the-loop workflow for onboarding new models** with AI assistance but human authority: the *discovery agent* scans for candidate models and writes evidence files; the *AI integration planner* drafts an integration plan (commit, weights, install steps) as a workspace; a *pre-run approval bundle* locks real packages and a run sheet (GPU, time, cost, retries) which a human approves by merging a PR and recording the grant; execution then follows the run sheet step-by-step; and finally a *scientific review gate* accepts, tunes, or rejects results — **official reports keep only accepted runs** (`scfm-eval report ... --accepted-only`). Every stage is backed by a versioned JSON schema and its own onboarding module and tests.

Sources: [docs/integration/README.md](docs/integration/README.md#L1-L58), [docs/README.md](docs/README.md#L11-L21)

> [!TIP]
> The AI never installs code or starts GPU jobs by itself — the planner "writes a plan, it does not run it". The two human gates (before the run: budget; after the run: scientific merit) are enforced by schema-validated artifacts, which is what the adversarial/dual-gate test files in `tests/` verify.

Sources: [docs/integration/README.md](docs/integration/README.md#L3-L9), [docs/integration/README.md](docs/integration/README.md#L48-L54)

The governance artifacts ship as versioned schemas in the package (`model-candidate`, `integration-plan`, `approval-request`, `execution-approval`, `execution-manifest`, `review-decision`, plus `results`), and the `analysis/` notebooks that produce the paper's figures (Fig 2–5, Tables 6–9) consume exactly these validated metric outputs — governance, schema, and research artifacts all share one contract layer.

Sources: [model-candidate-v1.0.0.json](src/scfm_cancer_eval/schemas/model-candidate-v1.0.0.json), [Fig4_a_heatmap.ipynb](analysis/classification/Fig4_a_heatmap.ipynb)

## Suggested reading path

This Overview is the first page of a structured catalog. A productive path for a newcomer:

1. **[Quick Start](2-quick-start)** — run your first bundled experiment end-to-end.
2. **[Installation and Environments](3-installation-and-environments)** — pip vs. Pixi vs. Docker, and GPU notes.
3. **[Dataset and Weights Setup](4-dataset-and-weights-setup)** — fetch the BRCA/CRC/LUAD/... data and model weights via the download scripts.
4. **[Evaluating Your Own Model](5-evaluating-your-own-model)** — implement the two-method `ModelAdapter` and call `evaluate()`.
5. **[Architecture Overview](6-architecture-overview)** — the deep dive that expands everything summarized above, starting with the **[Experiment Runner Pipeline](7-experiment-runner-pipeline)** and **[YAML Composition System](8-yaml-composition-system)**.

If you later need precision on individual layers, jump directly to **[Benchmark Metrics Suite](11-benchmark-metrics-suite)**, **[Adapter Protocol and Evaluate API](13-adapter-protocol-and-evaluate-api)**, **[Results Schema and Provenance](14-results-schema-and-provenance)**, **[Pixi Environment Isolation](16-pixi-environment-isolation)** / **[Per-Model Docker Images](17-per-model-docker-images)**, or the governance chapters beginning at **[Discovery Agent and Model Catalog](19-discovery-agent-and-model-catalog)** through **[Scientific Review Gate](23-scientific-review-gate)** — and for the research side, **[Paper Figure Notebooks](24-paper-figure-notebooks)** and **[Test Suite and Adversarial Gates](25-test-suite-and-adversarial-gates)**.

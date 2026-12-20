
This page gives you a map of **nanomirrors** — what the library is, which models and tasks it supports, how the repository is organized, and where to go next. It is written for first-time users: no prior knowledge of the codebase is assumed, and every deep-dive topic is deferred to a dedicated page in this documentation.
Sources: [README.md](README.md#L25-L27)

## What Is nanomirrors?

nanomirrors provides clean PyTorch implementations of state-of-the-art biological cell models behind **one unified API and framework** — you can run inference, fine-tune, and train in roughly 10 lines of code. Each model is re-implemented from scratch in a small, self-contained file that is numerically verified against the original official code, so you can read the entire implementation in one sitting and still trust the results.
Sources: [README.md](README.md#L25-L27)

![nanomirrors](https://github.com/windmirrorai/nanomirrors/blob/main/assets/nanomirrors.png?raw=true)

The library is built around four design values: **one API for many models** (swap scGPT for Geneformer or State by changing a single string), **readability** (each model is a few hundred lines, not twenty open tabs), **faithfulness** (implementations are tested for numerical equivalence against official code), and **fast iteration** (test a new architecture, objective, or input encoding by changing a few lines).
Sources: [README.md](README.md#L29-L34)

If you are new to this domain, two terms will come up constantly. **Cell embedding** means converting a cell's gene-expression vector into a fixed-size numerical representation (an embedding) that downstream analysis can use. **Perturbation response prediction (PRP)** means predicting how a cell's gene expression changes after a genetic perturbation, such as a CRISPR experiment.
Sources: [README.md](README.md#L63-L84), [README.md](README.md#L109-L128)

## Supported Models and Tasks

You select a model by passing its identifier string to any `Auto*` class. Four checkpoints are currently registered, covering the two core tasks to different degrees:

| Model | Identifier string | Cell embedding | Perturbation response prediction |
|---|---|:---:|:---:|
| **scGPT** | `"scGPT_human"` | ✅ | ✅ |
| **Geneformer V2** | `"Geneformer-V2-104M"` | ✅ | ✅ |
| **Geneformer V1** | `"Geneformer-V1-10M"` | ✅ | ✅ |
| **State** | `"State"` | — | ✅ (ST+HVG mode; SE+ST coming soon) |

Sources: [README.md](README.md#L190-L197), [registry.py](src/nanomirrors/auto/registry.py#L25-L30)

> [!TIP]
> Every identifier in the table above is literally a key in the `_CHECKPOINTS` dictionary inside `auto/registry.py`, mapped to a model *family* (`scgpt`, `geneformer`, or `state`). This single dictionary is the wiring that makes "change one string, change the model" possible — and it is also the place a new model plugs in.

Each model reimplements a published foundation model, and the README documents the original paper, the verification status against the reference implementation, and the license that applies to that model's pretrained weights — worth checking before commercial use.
Sources: [README.md](README.md#L200-L206)

## Two Core Workflows at a Glance

Everything in nanomirrors funnels into one of two task workflows. Both follow the same shape: load something with an `Auto*` facade, feed it `AnnData`-style data, get results.

| Aspect | Cell embedding | Perturbation response prediction |
|---|---|---|
| Question answered | "How do I represent my cells and genes as vectors?" | "What will expression look like after this genetic perturbation?" |
| Python entry points | `AutoModel` + `AutoInputEncoder` | `AutoTrainerForPerturbationResponsePrediction` |
| Key outputs | `model.encode_cell(...)` → shape `(N, D)`; `model.encode_gene(...)` → shape `(N, G, D)` | Trained model plus predicted post-perturbation expression |
| Typical input | Any `AnnData` object (cells as rows, genes as columns) | `AnnData` with perturbation annotations (`obs["perturbation"]`, `obs["is_control"]`, etc.) |
| Ready-made CLI script | `tasks/embedding.py` | `tasks/perturbation_response_prediction.py` |
| Bundled example datasets | — | e.g. `load_dataset("adamson2016")` downloaded automatically from the Hugging Face Hub |

Sources: [example.py](example.py#L1-L20), [README.md](README.md#L109-L128), [README.md](README.md#L156-L184)

The embedding workflow is deliberately minimal: you pass a model name and your gene names/expression matrix, encode the inputs, and call `encode_cell` or `encode_gene`. A complete runnable version of this lives in `example.py` at the repository root.
Sources: [example.py](example.py#L1-L20), [README.md](README.md#L63-L84)

The PRP workflow adds training: `load_dataset` fetches a preprocessed perturbation dataset from the Hugging Face Hub, and `AutoTrainerForPerturbationResponsePrediction.from_model(...)` automatically initializes the model, configs, and the trainer matching your chosen model name.
Sources: [README.md](README.md#L109-L128), [load.py](src/nanomirrors/data/load.py), [training_auto.py](src/nanomirrors/auto/training_auto.py)

Prefer the terminal? Both workflows are available as CLI scripts under `tasks/` — `tasks/embedding.py` accepts a local `.h5ad` file, a remote URL, or (by default) downloads an example dataset for you, while `tasks/perturbation_response_prediction.py` and its per-model siblings handle train/test modes.
Sources: [README.md](README.md#L86-L154), [embedding.py](src/nanomirrors/tasks/embedding.py#L28-L39)

## How the Repository Is Organized

The source tree mirrors the conceptual layering: a thin `auto/` API layer on top, one folder per model family in `models/`, shared data plumbing in `data/`, metrics in `evaluation/`, and ready-to-run CLI entry points in `tasks/`. Two runnable examples sit at the repository root as templates for your own scripts.

```
nanomirrors/
├── example.py                                  # Cell-embedding quick-start script
├── example_perturbation_response_prediction.py # PRP quick-start script
├── pyproject.toml                              # Package metadata + dependencies
├── src/nanomirrors/
│   ├── auto/        # Unified API facades + the model registry
│   ├── models/      # One folder per family: scgpt/, geneformer/, state/
│   │   └── <family>/   configuration_* · input_encoding_* · modeling_* · training_*
│   ├── data/        # AnnData schema, Hub dataset loading, gene ID normalization
│   ├── evaluation/  # Perturbation metrics
│   └── tasks/       # CLI scripts: embedding, PRP, per-model PRP pipelines
└── uv.lock
```

Every model family folder follows the **same four-file convention** — configuration, input encoding, modeling, and training. This symmetry is what lets the registry resolve any component for any family by constructing a module name on the fly.
Sources: [registry.py](src/nanomirrors/auto/registry.py#L10-L30), [registry.py](src/nanomirrors/auto/registry.py#L168-L172)

The `data/` package exposes the small vocabulary you will use most: `CellDataset` for dataloaders, `load_dataset`/`list_datasets` for Hub datasets, `validate_adata` for schema checks, and gene-identifier converters such as `convert_ensembl_to_symbol`. The `tasks/` scripts build on these — for example, `embedding.py` normalizes gene IDs before inference.
Sources: [\_\_init\_\_.py](src/nanomirrors/data/__init__.py#L1-L15), [embedding.py](src/nanomirrors/tasks/embedding.py#L53-L60)

## The Architecture in One Diagram

The following diagram shows how the pieces fit together when you call the library. Your code (or a CLI script) talks only to the `auto/` facade layer; the registry resolves which concrete model family to import; each family package supplies its own config, input encoder, model, and trainer; and pretrained weights are pulled from the Hugging Face Hub.

```mermaid
flowchart TD
    You["Your code, or CLI scripts in tasks/"] --> API["Unified API layer · auto/<br/>AutoModel · AutoInputEncoder · AutoConfig<br/>AutoTrainerForPerturbationResponsePrediction"]
    Data["Data layer · data/<br/>load_dataset · CellDataset · validate_adata<br/>gene ID normalization"] --> API
    API --> Reg["Registry · auto/registry.py<br/>maps model identifier → model family"]
    Reg --> SCGPT["models/scgpt/<br/>config · input encoding · model · trainer"]
    Reg --> GF["models/geneformer/<br/>config · input encoding · model · trainer"]
    Reg --> ST["models/state/<br/>config · input encoding · model · trainer"]
    SCGPT --> Hub["Hugging Face Hub checkpoints"]
    GF --> Hub
    ST --> Hub
    API --> T1["Cell embedding task"]
    API --> T2["Perturbation response prediction task"]
    Eval["evaluation/<br/>perturbation metrics"] --> T2
```

The facades themselves are intentionally tiny. `AutoModel.from_pretrained("scGPT_human")` does nothing except ask the registry to resolve the class and forward the call — all family-specific knowledge lives in the registry tables and the family packages, never in the facade.
Sources: [modeling_auto.py](src/nanomirrors/auto/modeling_auto.py#L5-L22), [\_\_init\_\_.py](src/nanomirrors/auto/__init__.py#L1-L15)

Resolution works in two hops. First, `_CHECKPOINTS` maps your identifier string (e.g. `"Geneformer-V2-104M"`) to a family (`geneformer`); second, `resolve_class` picks the right component class for the requested component and task, then imports it dynamically from `models.<family>.<module>` at call time.
Sources: [registry.py](src/nanomirrors/auto/registry.py#L18-L30), [registry.py](src/nanomirrors/auto/registry.py#L168-L172)

> [!TIP]
> Because imports happen at call time, unsupported combinations fail with an explicit `ValueError` listing which checkpoints *do* support your task — the registry enforces task coverage (e.g. State has no embedding input encoder) instead of crashing deep inside a model file.

## Installation and Requirements

nanomirrors targets Python ≥ 3.10 and is installed from a clone of the repository: either `uv sync` (option A) or `python -m venv .venv` plus `pip install -e .` (option B).
Sources: [README.md](README.md#L36-L51), [pyproject.toml](pyproject.toml#L3)

| Dependency | Role in the project |
|---|---|
| `torch` | The deep-learning framework all models, encoders, and trainers are built on |
| `anndata` | The `AnnData` object model your input data uses |
| `scanpy` | Reading `.h5ad` input files in the CLI tasks |
| `transformers` | Hugging Face integration for checkpoint/tokenizer handling |
| `mygene` | Gene identifier services backing symbol ↔ Ensembl conversion |
| `geomloss`, `tqdm` | Training utilities and progress bars |

Sources: [pyproject.toml](pyproject.toml#L4-L14), [embedding.py](src/nanomirrors/tasks/embedding.py#L1-L11)

## Trust by Construction: Verification and Licensing

Reimplementations are only useful if you can trust them, so every model follows a fixed verification protocol: the official checkpoint is loaded into both the reference code and the nanomirrors version, and outputs on fixed inputs are compared with `torch.allclose(ours, ref, atol=1e-3)`.
Sources: [README.md](README.md#L231-L236)

Licensing has two layers worth remembering: the nanomirrors **code** is Apache 2.0, while each wrapped model's **pretrained weights and model-specific terms** inherit the license of the original model — the reference table above links each one.
Sources: [README.md](README.md#L238-L242)

## Suggested Reading Path

The Get Started section is sequenced so each page builds on the previous one. Begin with [Quick Start](2-quick-start) to run your first model, then go deeper on either workflow — [Cell Embedding Workflow](3-cell-embedding-workflow) or [Perturbation Response Prediction Workflow](4-perturbation-response-prediction-workflow) — and keep [CLI Commands Reference](5-cli-commands-reference) handy for terminal usage.
Sources: [README.md](README.md#L53-L61)

Once you are comfortable using the library, the Deep Dive section explains how it works inside: start with [Architecture Overview](6-architecture-overview) for the full system tour, then follow the Unified API Layer, Model Implementations, Data Layer, and Training/Evaluation tracks as your interests lead — and when you want to plug in your own model, [Extending with New Models](21-extending-with-new-models) is the natural next step.
Sources: [registry.py](src/nanomirrors/auto/registry.py#L1-L5)
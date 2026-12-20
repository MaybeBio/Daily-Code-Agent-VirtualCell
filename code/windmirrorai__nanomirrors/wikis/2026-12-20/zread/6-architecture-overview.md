

![nanomirrors](https://github.com/windmirrorai/nanomirrors/blob/main/assets/nanomirrors.png?raw=true)

nanomirrors is a library of minimal, readable, from-scratch PyTorch reimplementations of state-of-the-art single-cell biology models — currently **scGPT**, **Geneformer**, and **State** — exposed behind one unified API. Every implementation is deliberately small enough to read in one sitting and is verified numerically against the original code, which is the "mirror" in the name: each module mirrors an official implementation through an identical interface. This page maps the repository's layered architecture and the contracts between layers; for hands-on usage start with [Quick Start](2-quick-start) and the two workflow guides ([Cell Embedding Workflow](3-cell-embedding-workflow), [Perturbation Response Prediction Workflow](4-perturbation-response-prediction-workflow)).

Sources: [README.md](README.md#L25-L34), [pyproject.toml](pyproject.toml#L1-L15)

## Design Principles

Four principles shape every architectural decision in the codebase. **One API, many models**: swapping `scGPT_human` for `Geneformer-V2-104M` is a one-string change, because all model families implement the same component interfaces. **Readable**: each model lives in a single self-contained file of a few hundred lines rather than a deep inheritance tree. **Faithful**: implementations are tested for numerical equivalence against official code and papers — the methodology is covered in [Numerical Equivalence Verification Methodology](20-numerical-equivalence-verification-methodology). **Fast iteration**: architectures, objectives, and input encodings are factored so new ideas require changing only a few lines.

Sources: [README.md](README.md#L29-L34)

These principles explain two non-obvious choices. First, there is no abstract base class forcing models into shape — the coupling is instead enforced by a *naming convention* and a registry (details below), keeping model files dependency-free. Second, the package is deliberately lightweight: dependencies are limited to PyTorch, Transformers (used only as a provider of tested backbone primitives), anndata/scanpy for the data contract, and `mygene`/`geomloss` for gene normalization and evaluation losses.

Sources: [pyproject.toml](pyproject.toml#L7-L15)

## Repository Structure at a Glance

The project uses a `src` layout. The four package subdirectories map one-to-one to the four architectural layers described in the next section, while the top-level `tasks/` scripts and example files act as executable entry points (`main.py` itself is only a stub).

```
nanomirrors/
├── src/nanomirrors/
│   ├── auto/                  # Layer 2: Unified API — facades + registry
│   │   ├── registry.py        #   the brain: checkpoint → class resolution
│   │   ├── modeling_auto.py   #   AutoModel, AutoModelForPRP
│   │   ├── input_encoding_auto.py
│   │   ├── configuration_auto.py
│   │   └── training_auto.py   #   AutoTrainerForPerturbationResponsePrediction
│   ├── models/                # Layer 3: From-scratch implementations
│   │   ├── scgpt/             #   uniform 4-module template per family
│   │   ├── geneformer/
│   │   └── state/
│   ├── data/                  # Layer 1: AnnData contract, datasets, Hub loading
│   │   ├── schema.py          #   validate_adata()
│   │   ├── load.py            #   Hugging Face Hub dataset registry
│   │   ├── dataset.py         #   CellDataset (torch Dataset)
│   │   └── perturbation_dataset.py
│   └── tasks/ + evaluation/   # Layer 4: CLI orchestration + metrics
│       ├── embedding.py
│       ├── perturbation_response_prediction.py
│       └── {scgpt,geneformer,state}_prp.py, baselines_prp.py
├── example.py                 # minimal cell-embedding example (~10 lines of API)
├── example_perturbation_response_prediction.py
└── pyproject.toml             # src layout, pinned dependencies
```

Sources: [src/nanomirrors/__init__.py](src/nanomirrors/__init__.py#L1-L11), [pyproject.toml](pyproject.toml#L21-L23), [main.py](main.py#L1-L7)

## The Four-Layer Architecture

<fetching_results>Control flow is strictly top-down: task scripts consume facades, facades resolve concrete classes through the registry, models consume data produced by the data layer. No layer reaches around another.</fetching_results>

```mermaid
flowchart TB
    subgraph Tasks["Layer 4 — Task Orchestration (tasks/)"]
        EMB["embedding.py<br/>(cell/gene embedding CLI)"]
        PRP["perturbation_response_prediction.py<br/>(train + evaluate CLI)"]
    end

    subgraph Auto["Layer 2 — Unified API (auto/)"]
        AM["AutoModel · AutoModelForPRP<br/>AutoInputEncoder · AutoTrainerForPRP"]
        REG["registry.py<br/>resolve_class()"]
    end

    subgraph Models["Layer 3 — Model Implementations (models/)"]
        SCGPT["scgpt/ — configuration · input_encoding · modeling · training"]
        GENE["geneformer/ — same 4-module template"]
        STATE["state/ — same 4-module template"]
    end

    subgraph Data["Layer 1 — Data (data/)"]
        LOAD["load.py — HF Hub datasets"]
        SCHEMA["schema.py — validate_adata()"]
        DS["CellDataset · PerturbationDataset"]
    end

    EMB --> AM
    PRP --> AM
    AM --> REG
    REG -.->|"importlib dynamic import"| Models
    LOAD --> SCHEMA --> DS
    DS --> EMB
    DS --> PRP
    Models -.->|"from_pretrained"| Auto
```

Sources: [src/nanomirrors/__init__.py](src/nanomirrors/__init__.py#L1-L11), [src/nanomirrors/auto/__init__.py](src/nanomirrors/auto/__init__.py#L1-L15), [tasks/embedding.py](tasks/embedding.py#L28-L39), [tasks/perturbation_response_prediction.py](tasks/perturbation_response_prediction.py#L61-L79)

**Layer 1 — Data.** Everything flows through AnnData objects. `data/load.py` maintains a registry of curated perturbation datasets (`adamson2016`, `arc_replogle_nadig`, `norman2019`) stored in the Hugging Face dataset repo `windmirror/perturb_datasets`, downloaded and cached via `hf_hub_download`. `data/schema.py` defines the AnnData *contract* — the required columns and metadata every input must satisfy — and `dataset.py`/`perturbation_dataset.py` wrap validated AnnData into PyTorch `Dataset`s. The full schema is dissected in [AnnData Input Schema and Conventions](14-anndata-input-schema-and-conventions) and hub loading in [Hub Dataset Loading and Caching](15-hub-dataset-loading-and-caching).

Sources: [src/nanomirrors/data/load.py](src/nanomirrors/data/load.py#L4-L36), [src/nanomirrors/data/schema.py](src/nanomirrors/data/schema.py#L22-L59)

**Layer 2 — Unified API.** The `auto/` package provides HuggingFace-Transformers-style facades: `AutoConfig`, `AutoInputEncoder`, `AutoModel`, `AutoModelForPerturbationResponsePrediction`, and `AutoTrainerForPerturbationResponsePrediction`, plus a `list_models()` discovery function. Facades contain no model logic; each is a thin classmethod that delegates to `registry.resolve_class()` to locate the right concrete class, then calls it.

Sources: [src/nanomirrors/auto/__init__.py](src/nanomirrors/auto/__init__.py#L1-L15), [src/nanomirrors/auto/modeling_auto.py](src/nanomirrors/auto/modeling_auto.py#L5-L22)

**Layer 3 — Model implementations.** Each family (`scgpt/`, `geneformer/`, `state/`) follows an identical four-module template — `configuration_*`, `input_encoding_*`, `modeling_*`, `training_*` — so the auto layer can be fully generic. Individual pages cover each family: [scGPT Transformer From Scratch](10-scgpt-transformer-from-scratch), [Geneformer Rank-Value Tokenization](11-geneformer-rank-value-tokenization), [State Bidirectional Set Transformer](12-state-bidirectional-set-transformer).

Sources: [src/nanomirrors/auto/registry.py](src/nanomirrors/auto/registry.py#L18-L22)

**Layer 4 — Task orchestration.** `tasks/` contains runnable CLI scripts that compose the layers: `embedding.py` for zero-training inference, `perturbation_response_prediction.py` for the full train/val/test loop, and per-model variants plus baselines. `evaluation/perturbation_eval.py` provides the perturbation metrics consumed at the end of that loop ([Perturbation Metrics and DE Gene Analysis](19-perturbation-metrics-and-de-gene-analysis)).

Sources: [tasks/embedding.py](tasks/embedding.py#L1-L26), [src/nanomirrors/evaluation/perturbation_eval.py](src/nanomirrors/evaluation/perturbation_eval.py#L1-L10)

## The Registry: Convention-Driven Dynamic Resolution

The registry is the architectural hinge that makes "one API, many models" possible without inheritance. It holds three kinds of declarative tables: a frozen `ModelFamily` dataclass per family (module name + the names of its config, input-encoder, and model classes), a `_CHECKPOINTS` map from public checkpoint names to families (`scGPT_human → scgpt`, `Geneformer-V2-104M → geneformer`, `State → state`, …), and per-task *capability tables* recording which families implement which task-specific components.

Sources: [src/nanomirrors/auto/registry.py](src/nanomirrors/auto/registry.py#L10-L30), [src/nanomirrors/auto/registry.py](src/nanomirrors/auto/registry.py#L36-L70)

Resolution is a three-step lookup: checkpoint name → family → (module, class) pair, where the module name is derived from the naming convention `configuration_{module}`, `input_encoding_{module}`, `modeling_{module}`, or `training_{module}`, and the class is fetched via `importlib.import_module`. Task-aware resolution adds one dimension: asking for a `model` with `task_name="perturbation_response_prediction"` returns the task-specific head class (`scGPTForPerturbationResponsePrediction`, etc.), and unsupported combinations fail fast with an error listing exactly which checkpoints *are* supported.

Sources: [src/nanomirrors/auto/registry.py](src/nanomirrors/auto/registry.py#L72-L124)

```mermaid
sequenceDiagram
    participant T as Task Script
    participant AM as AutoModel
    participant R as registry.resolve_class
    participant M as models/scgpt/modeling_scgpt.py
    T->>AM: from_pretrained("scGPT_human")
    AM->>R: resolve_class("scGPT_human", component="model")
    R->>R: _CHECKPOINTS["scGPT_human"] → family "scgpt"
    R->>R: module = "modeling_scgpt", class = "scGPTModel"
    R->>M: import_module("modeling_scgpt")
    R-->>AM: scGPTModel class object
    AM->>M: scGPTModel.from_pretrained("scGPT_human", ...)
    M-->>T: configured, weight-loaded model
```

Sources: [src/nanomirrors/auto/modeling_auto.py](src/nanomirrors/auto/modeling_auto.py#L5-L18), [src/nanomirrors/auto/registry.py](src/nanomirrors/auto/registry.py#L72-L124)

> [!TIP]
> Because resolution depends only on directory/file naming plus registry entries, **adding a new model family requires no changes to the auto layer** — drop in a directory with the four `*_family.py` modules and register it in `_FAMILIES`/`_CHECKPOINTS`. This is the entire extension protocol, formalized in [Extending with New Models](21-extending-with-new-models).

The composition side of the API mirrors this pattern. `AutoTrainerForPerturbationResponsePrediction.from_model()` is a one-call factory that resolves and wires the trainer config, the task-specific model (invoking its `from_pretrained`), and the trainer itself, then returns a ready-to-run trainer — the exact call the PRP task script makes after data preparation.

Sources: [src/nanomirrors/auto/training_auto.py](src/nanomirrors/auto/training_auto.py#L14-L50)

### Facade API Summary

| Facade | Purpose | Delegates to |
|---|---|---|
| `AutoConfig` | Resolve family config class | `resolve_class(name, "config")` |
| `AutoInputEncoder` / `AutoInputEncoderForPRP` | Build model-specific input encoders | `resolve_class(name, "input_encoder", task_name=...)` |
| `AutoModel` | Load embedding models | `resolve_class(name, "model")` |
| `AutoModelForPerturbationResponsePrediction` | Load task-head models | `resolve_class(name, "model", task_name=...)` |
| `AutoTrainerForPerturbationResponsePrediction` | One-call trainer assembly | `resolve_class` × 3 (trainer_config, model, trainer) |
| `list_models()` | Discovery of supported checkpoints | `_CHECKPOINTS` keys |

Sources: [src/nanomirrors/auto/__init__.py](src/nanomirrors/auto/__init__.py#L6-L14), [src/nanomirrors/auto/modeling_auto.py](src/nanomirrors/auto/modeling_auto.py#L21-L22), [src/nanomirrors/auto/training_auto.py](src/nanomirrors/auto/training_auto.py#L7-L13)

## The Uniform Model Template

Every family implements the same four component roles, which is what allows a single facade to serve all of them. The table below contrasts the three families on the dimensions the architecture actually varies — and shows where the variation is confined:

| Dimension | scGPT | Geneformer | State |
|---|---|---|---|
| Checkpoints | `scGPT_human` | `Geneformer-V1-10M`, `Geneformer-V2-104M` | `State` |
| Gene identifier format | gene symbol | Ensembl ID (rank-value tokenization) | gene symbol |
| Backbone | transformer from scratch | rank-value encoder | bidirectional Llama/GPT-2 (causal attention disabled) |
| Task modules present | config · encoding · model · trainer | same | same |
| PRP head | `scGPTForPerturbationResponsePrediction` | `GeneformerForPerturbationResponsePrediction` | `StateForPerturbationResponsePrediction` |

Sources: [src/nanomirrors/auto/registry.py](src/nanomirrors/auto/registry.py#L18-L30), [tasks/embedding.py](tasks/embedding.py#L21-L26), [src/nanomirrors/auto/registry.py](src/nanomirrors/auto/registry.py#L36-L42)

The State implementation illustrates how the template stays readable while remaining faithful: its backbone reuses Hugging Face's `LlamaModel`/`GPT2Model` primitives as *structural scaffolding* — token embeddings are zeroed and frozen, causal masking is switched off, and rotary embeddings are replaced by a `NoRoPE` module that neutralizes positional information — so the bidirectional set-transformer behavior is achieved in ~100 lines instead of a hand-rolled attention stack. The PRP head then follows a simple dataflow: basal-expression MLP encoder + perturbation encoder, summed, passed through the bidirectional backbone, and reconstructed with a residual projection (`z + h_cell`) through a ReLU output layer.

Sources: [src/nanomirrors/models/state/modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L63-L114), [src/nanomirrors/models/state/modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L47-L60), [src/nanomirrors/models/state/modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L165-L202)

Every task model exposes a `from_pretrained` classmethod with a uniform signature, making it interchangeable behind `AutoModelForPerturbationResponsePrediction`. Note that `from_pretrained` semantics vary by family maturity: State currently builds from scratch from its config and prints that no pretrained weights are loaded, whereas hub-weight loading is the subject of [Checkpoint Loading from Hugging Face Hub](9-checkpoint-loading-from-hugging-face-hub).

Sources: [src/nanomirrors/models/state/modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L208-L229)

> [!TIP]
> The registry's `_TASK_INPUT_ENCODERS` table shows an important capability asymmetry: the PRP task defines perturbation-specific input encoders for scgpt and geneformer only — State's PRP pipeline consumes perturbation encodings differently. This is why `resolve_class` raises a "supported checkpoints" error instead of a generic ImportError when a model/task combination is invalid.

Sources: [src/nanomirrors/auto/registry.py](src/nanomirrors/auto/registry.py#L44-L54)

## The Data Contract: AnnData First

All tasks share a single entry contract: an AnnData object that passes `validate_adata()`. The schema requires gene identity in *both* forms in `adata.var` (`gene_symbol`, `gene_ensembl`) so that any family's gene-format requirement can be satisfied without re-deriving IDs; `data/utils.py::add_gene_symbol_and_ensembl` (via `mygene`) back-fills missing identifiers before validation. Perturbation tasks additionally require `obs.perturbation` and `obs.is_control`, plus `uns` metadata (`perturbation_method`, `covariates`, `organism`), and enforce semantic consistency: control cells must be labeled `control`, `is_control` must agree with the perturbation labels, and at least two distinct perturbations must exist.

Sources: [src/nanomirrors/data/schema.py](src/nanomirrors/data/schema.py#L4-L20), [src/nanomirrors/data/schema.py](src/nanomirrors/data/schema.py#L61-L78), [tasks/embedding.py](tasks/embedding.py#L56-L60)

Validation is a *gate*, not a suggestion: both task scripts call `validate_adata` immediately after loading and before any model code runs, so schema violations surface at startup with precise error messages rather than as silent downstream failures. Control cells play a structural role beyond validation — in the PRP pipeline they are deliberately retained in every split (`train`, `val`, `test` all include the `control` label), which is the foundation of the control-cell pairing strategies covered in [Control-Cell Pairing Strategies](17-control-cell-pairing-strategies).

Sources: [tasks/perturbation_response_prediction.py](tasks/perturbation_response_prediction.py#L108-L125), [tasks/perturbation_response_prediction.py](tasks/perturbation_response_prediction.py#L26-L43)

| AnnData slot | Required keys | Purpose |
|---|---|---|
| `adata.var` | `gene_symbol`, `gene_ensembl` | Dual gene identifiers for all families |
| `adata.obs` (perturbation tasks) | `perturbation`, `is_control` | Perturbation labels; `control` token marks controls |
| `adata.uns` | `perturbation_method`, `covariates`, `organism` | Experiment metadata |
| `adata.obs` (optional) | `split` | Pre-defined `train`/`val`/`test`/`control` split |

Sources: [src/nanomirrors/data/schema.py](src/nanomirrors/data/schema.py#L22-L59), [tasks/perturbation_response_prediction.py](tasks/perturbation_response_prediction.py#L122-L125)

## Task Orchestration: Two Canonical Pipelines

The two task scripts expose the architecture's two runtime shapes. **Cell embedding** (`embedding.py`) is an inference-only pipeline: load or download `.h5ad` → normalize gene identifiers → wrap in `CellDataset` with a worker-sized `DataLoader` → resolve `AutoModel` + `AutoInputEncoder` → run AMP autocast inference (bf16 preferred, with CUDA/MPS/CPU device selection and optional `torch.compile`) → emit `encode_cell`/`encode_gene` embeddings. The model-to-gene-format mapping (`MODEL2GENE_FORMAT`) shows the schema's dual-identifier payoff: the encoder picks `gene_symbol` or `gene_ensembl` from `adata.var` depending on family.

Sources: [tasks/embedding.py](tasks/embedding.py#L41-L76), [tasks/embedding.py](tasks/embedding.py#L80-L119), [tasks/embedding.py](tasks/embedding.py#L21-L26)

**Perturbation response prediction** (`perturbation_response_prediction.py`) is the training pipeline: load (local file, URL, or hub name) → `validate_adata` → derive train/val/test splits (from `obs.split` or a seeded 70/10/20 random assignment preserving controls) → `AutoTrainerForPerturbationResponsePrediction.from_model()` → training with full-seed determinism (`seed_everything` pins Python/NumPy/Torch/CUDA RNGs and cuDNN determinism) and structured logging. The loop mechanics inside each trainer — AMP, early stopping — are detailed in [Trainer Loop Design: AMP and Early Stopping](18-trainer-loop-design-amp-and-early-stopping).

Sources: [tasks/perturbation_response_prediction.py](tasks/perturbation_response_prediction.py#L105-L130), [tasks/perturbation_response_prediction.py](tasks/perturbation_response_prediction.py#L45-L53), [tasks/perturbation_response_prediction.py](tasks/perturbation_response_prediction.py#L61-L89)

## Suggested Reading Path

This overview gave you the map; the Deep Dive section walks each territory in dependency order. A recommended progression for intermediate developers: first the resolution machinery in [Model Registry and Dynamic Class Resolution](7-model-registry-and-dynamic-class-resolution) and the facade behaviors in [Auto Facades: Model, Encoder, Trainer](8-auto-facades-model-encoder-trainer), then the data contract in [AnnData Input Schema and Conventions](14-anndata-input-schema-and-conventions), then any single model family end-to-end — [State Bidirectional Set Transformer](12-state-bidirectional-set-transformer) is the most compact example. Finish with [Extending with New Models](21-extending-with-new-models), which exercises everything at once. If you haven't yet run code, pair this with [Quick Start](2-quick-start) and [CLI Commands Reference](5-cli-commands-reference).

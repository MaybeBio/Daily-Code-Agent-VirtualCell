

Helical is a unified Python framework that packages state-of-the-art bio foundation models — spanning single-cell RNA, DNA sequence, mRNA, and LLM-backed modalities — behind a single, consistent interface. This page maps the architectural skeleton of the `helical` package: the layers, the contracts that bind them, and the canonical pattern every model follows. Understanding these invariants is the fastest route to reading any model implementation in the codebase, because they all share the same anatomy. If you have completed the [Quick Start](2-quick-start), this is where you learn *why* the API looks the way it does before diving into the deeper pages of this catalog.

![Helical](https://github.com/helicalAI/helical/blob/release/docs/assets/logo_and_text_v2.png?raw=true)

The package is deliberately small at its core: one base contract file, one infrastructure directory, one constants directory, and one subdirectory per model. Everything else — tokenizers, mapping tables, fine-tuning logic — hangs off that skeleton.

Sources: [README.md](/README.md#L12-L23)

## Repository Layout at a Glance

The `helical/` package splits responsibilities into four zones, each with a distinct architectural role:

```
helical/
├── __init__.py            # Logging bootstrap (runs on import)
├── constants/             # Immutable settings: cache paths, logging enums
│   ├── paths.py           #   CACHE_DIR_HELICAL (~/.cache/helical/models)
│   └── enums.py           #   LoggingType, LoggingLevel
├── utils/                 # Horizontal infrastructure shared by all models
│   ├── downloader.py      #   Weight fetching + local cache validation
│   ├── mapping.py         #   Gene ID → Ensembl mapping via Ensembl BioMart
│   ├── attn_backend.py    #   Attention implementation & dtype selection
│   ├── converter.py       #   HuggingFace Dataset ↔ AnnData conversion
│   └── logger.py          #   Reusable logger mixin
└── models/                # Vertical model packages
    ├── base_models.py     #   The contract layer (see below)
    ├── fine_tune/         #   Pluggable fine-tuning heads
    └── <model_name>/      #   One self-contained package per model:
        ├── model.py           #   Foundation model class
        ├── *_config.py        #   Configuration class
        ├── fine_tuning_model.py  # Fine-tuned variant
        └── *_utils.py / *_tokenizer.py  # Model-specific helpers
```

Two details of the top-level files matter. The package `__init__` configures root logging and silences `transformers` verbosity at import time, so every Helical session starts with consistent, non-noisy output. The `models/__init__` re-aliases generation output classes that newer `transformers` releases deleted — a compatibility shim that must execute *before* any state-space model (Caduceus, Helix-mRNA) loads, and it also exports the fine-tuning heads used throughout the package.

Sources: [helical/__init__.py](/helical/__init__.py#L1-L19), [helical/models/__init__.py](/helical/models/__init__.py#L1-L14), [helical/constants/paths.py](/helical/constants/paths.py#L1-L9), [helical/constants/enums.py](/helical/constants/enums.py#L4-L19)

## The Layered Architecture

The package follows a strict vertical-slice design: models are self-contained packages sitting on top of a shared contract and shared infrastructure. Nothing in a model package reaches directly into another model package; cross-cutting concerns are always mediated by `helical/utils`.

```mermaid
graph TB
    subgraph User["User-Facing API Layer"]
        CFG["Config Classes<br/>e.g. GeneformerConfig"]
        FT["FineTuningModel Classes<br/>e.g. GeneformerFineTuningModel"]
    end

    subgraph Contract["Contract Layer — base_models.py"]
        HBFM["HelicalBaseFoundationModel<br/>(abstract)"]
        HRNA["HelicalRNAModel"]
        HDNA["HelicalDNAModel"]
        HBFTM["HelicalBaseFineTuningModel<br/>(torch.nn.Module)"]
    end

    subgraph Models["Model Implementations"]
        G["Geneformer"]
        S["ScGPT"]
        U["UCE"]
        M["Helix-mRNA"]
        O["...13 more"]
    end

    subgraph Infra["Infrastructure Layer — helical/utils"]
        DL["Downloader"]
        MP["mapping"]
        AB["attn_backend"]
        CV["converter"]
    end

    CFG --> G
    FT --> HBFTM
    G --> HRNA
    S --> HRNA
    U --> HRNA
    M --> HDNA
    O --> Contract
    HRNA --> HBFM
    HDNA --> HBFM
    G --> DL
    G --> MP
    G --> AB
    Infra --> CACHE[("Cache<br/>~/.cache/helical/models")]
```

The dependency arrows point one way only: model packages consume the contract and the utilities; neither of those ever imports a concrete model. This inversion is what keeps the 14 model packages from tangling together, and it is why adding a new model (covered in [Adding a New Model](21-adding-a-new-model)) never requires touching existing ones.

Sources: [helical/models/base_models.py](/helical/models/base_models.py#L28-L56), [helical/utils/downloader.py](/helical/utils/downloader.py#L27-L41)

## The Base Model Contract

Everything in `helical.models` rests on four classes defined in `base_models.py`. This is the most important file in the package — it defines what a "Helical model" *is*.

| Class | Parent | Role |
|---|---|---|
| `BaseModelProtocol` | `Protocol` (runtime-checkable) | Duck-type check: anything with `process_data` + `get_embeddings` qualifies |
| `HelicalBaseFoundationModel` | `ABC`, `Logger` | Abstract root: declares the two mandatory lifecycle methods |
| `HelicalRNAModel` / `HelicalDNAModel` | `HelicalBaseFoundationModel` | Modality mixins adding input validation (`ensure_rna_data_validity`, `get_valid_dna_sequence`) |
| `HelicalBaseFineTuningModel` | `torch.nn.Module` | Task-model root: composes a base model with a fine-tuning head |

Sources: [helical/models/base_models.py](/helical/models/base_models.py#L22-L56), [helical/models/base_models.py](/helical/models/base_models.py#L58-L187)

The contract itself is minimal by design — two abstract methods define the inference lifecycle:

- **`process_data(adata) → Dataset`** — validates and transforms an `AnnData` object into a HuggingFace `Dataset` ready for the model's tokenizer or forward pass.
- **`get_embeddings(dataset) → ndarray`** — runs batched inference and returns a NumPy array of embeddings.

Every concrete model in the package exposes exactly this pair, which means downstream code (notebooks, pipelines, benchmarking scripts) can swap models without modification. The modality subclasses exist purely to enforce data sanity before expensive GPU work: `HelicalRNAModel` verifies gene-name columns exist and raw counts are integers, while `HelicalDNAModel` validates that sequences contain only the characters `A, C, T, G, N`.

> [!TIP]
> A third base class, `BaseTaskModel`, declares `compile`/`train`/`predict`/`save`/`load` for task-specific (non-embedding) models — it is architecturally reserved for models trained toward a single objective rather than general-purpose embedding extraction.

Sources: [helical/models/base_models.py](/helical/models/base_models.py#L49-L56), [helical/models/base_models.py](/helical/models/base_models.py#L59-L101), [helical/models/base_models.py](/helical/models/base_models.py#L146-L187), [helical/models/base_models.py](/helical/models/base_models.py#L190-L217)

## The Canonical Model Anatomy

Every one of the 14 model packages follows the same three-file pattern. Reading any model reduces to knowing where to look:

| File | Pattern | Responsibility |
|---|---|---|
| `<model>_config.py` | `class <Model>Config` | Parameter validation, model registry maps, file lists, defaults |
| `model.py` | `class <Model>(HelicalRNAModel)` or `(HelicalDNAModel)` | Downloads weights, loads backbone, implements `process_data`/`get_embeddings` |
| `fine_tuning_model.py` | `class <Model>FineTuningModel(HelicalBaseFineTuningModel, <Model>)` | Attaches a task head, implements `train`/`get_outputs`/`forward` |

Geneformer is the canonical example. Its `GeneformerConfig` accepts a `Literal` of valid model names (with automatic deprecation-mapping of old names to new ones), resolves each name into a metadata dict — `input_size`, `embsize`, `special_token`, `model_version` — and computes the list of files the model needs. The config is the single source of truth: the model class reads *everything* from it, including `config`, `files_config`, and `list_of_files_to_download`.

Sources: [helical/models/geneformer/geneformer_config.py](/helical/models/geneformer/geneformer_config.py#L10-L101), [helical/models/geneformer/model.py](/helical/models/geneformer/model.py#L81-L90)

The model constructor then executes a fixed initialization sequence, identical in structure across all models: **download → select attention backend → load backbone → eval mode → device placement**.

```mermaid
flowchart LR
    A["<Model>Config(...)"] --> B["<Model>(config)"]
    B --> C["Downloader.fetch<br/>list_of_files_to_download"]
    C --> D["select_attn_backend(device)"]
    D --> E["from_pretrained<br/>(attn_impl, dtype)"]
    E --> F["model.eval() + .to(device)"]
    F --> G["Ready for<br/>process_data()"]
```

Note the discipline in this sequence: weights are guaranteed present before `from_pretrained` is called, the attention implementation and dtype are decided centrally (see [Attention Backends and GPU Acceleration](20-attention-backends-and-gpu-acceleration)), and the model is always placed in eval mode at construction — fine-tuning classes explicitly re-enable training later.

Sources: [helical/models/geneformer/model.py](/helical/models/geneformer/model.py#L81-L146), [helical/utils/attn_backend.py](/helical/utils/attn_backend.py#L5-L35)

## The Inference Data Pipeline

The two-method contract encodes a four-stage pipeline that every RNA model implements:

```mermaid
flowchart TD
    A["AnnData<br/>(raw counts + gene names)"] --> B["ensure_rna_data_validity<br/>gene column + integer counts"]
    B --> C["ensure_ensembl_ids<br/>gene symbols → Ensembl IDs via BioMart"]
    C --> D["TranscriptomeTokenizer.tokenize_anndata<br/>rank-value encoding"]
    D --> E["HuggingFace Dataset"]
    E --> F["get_embeddings<br/>batched forward pass"]
    F --> G["NumPy embeddings<br/>(n_cells × emb_dim)"]
```

The validation stage is worth pausing on, because it encodes a non-obvious design decision: if the AnnData is indexed by gene *symbols*, Helical transparently maps them to **Ensembl IDs** — querying Ensembl BioMart with retry and exponential backoff, caching the mapping table per process via `lru_cache`. Ensembl IDs are the canonical key because model vocabularies are Ensembl-keyed and contain genes that have no symbol at all; round-tripping through symbols would silently drop them. The pipeline then checks vocabulary membership explicitly rather than relying on shape, so a well-formed but wrong-species AnnData fails loudly instead of tokenizing to nothing.

> [!TIP]
> The `AnnData → Dataset` boundary is bidirectional: `helical/utils/converter.py` implements the reverse conversion (`get_anndata_from_hf_dataset`), reconstructing a sparse AnnData from the dataset's `raw_counts`/`rows` columns — this is what makes the [AnnData and HuggingFace Interoperability](18-anndata-and-huggingface-interoperability) guarantees hold in both directions.

Sources: [helical/models/geneformer/model.py](/helical/models/geneformer/model.py#L148-L211), [helical/utils/mapping.py](/helical/utils/mapping.py#L28-L78), [helical/utils/converter.py](/helical/utils/converter.py#L11-L59)

## The Fine-Tuning Composition Pattern

Fine-tuning is layered onto foundation models through **multiple inheritance** — a composition trick that reuses the entire initialization and data pipeline of the base model while adding task capabilities:

```mermaid
classDiagram
    class HelicalBaseFineTuningModel {
        <<torch.nn.Module>>
        +fine_tuning_head
        +save_model(path)
        +load_model(path)
        +forward()*
        +train()*
        +get_outputs()*
    }
    class Geneformer {
        +process_data(adata)
        +get_embeddings(dataset)
    }
    class GeneformerFineTuningModel {
        +train()
        +get_outputs()
    }
    class HelicalBaseFineTuningHead {
        <<abstract>>
        +set_dim_size(dim)*
    }
    class ClassificationHead {
        +linear: Linear
        +dropout
    }
    HelicalBaseFineTuningModel <|-- GeneformerFineTuningModel
    Geneformer <|-- GeneformerFineTuningModel
    HelicalBaseFineTuningHead <|-- ClassificationHead
    HelicalBaseFineTuningHead <|-- RegressionHead
    HelicalBaseFineTuningModel o-- HelicalBaseFineTuningHead
```

The `__init__` chain is explicit and ordered: first `HelicalBaseFineTuningModel.__init__` resolves the head (either from the string shortcuts `"classification"`/`"regression"` or a custom head instance), then `Geneformer.__init__` performs the standard download-and-load sequence, and finally `set_dim_size` wires the head's linear layer to the model's embedding dimension. This ordering guarantees the head exists before the backbone loads and is dimensionally correct before training.

The heads themselves are deliberately trivial — dropout plus a single linear layer whose input dimension is set late (`set_dim_size`) because the embedding size is only known after the config resolves the chosen checkpoint. Custom tasks are supported by subclassing `HelicalBaseFineTuningHead` and passing the instance directly, which is the extension point explored in [Fine-Tuning Heads](11-fine-tuning-heads).

Checkpoint persistence follows a three-format compatibility ladder in `load_model`: current state-dict checkpoints (backbone + head), backbone-only v2.0.0 checkpoints, and legacy pre-v2.0.0 full-model pickles — loaded with `weights_only=True` first to mitigate arbitrary-code-execution risk from tampered checkpoints.

Sources: [helical/models/geneformer/fine_tuning_model.py](/helical/models/geneformer/fine_tuning_model.py#L95-L107), [helical/models/base_models.py](/helical/models/base_models.py#L220-L269), [helical/models/fine_tune/fine_tuning_heads.py](/helical/models/fine_tune/fine_tuning_heads.py#L6-L121), [helical/models/base_models.py](/helical/models/base_models.py#L283-L360)

## Infrastructure Layer: Cross-Cutting Concerns

The `helical/utils` module isolates everything that is not model logic, so each concern has exactly one owner:

| Utility | Architectural Concern | Key Mechanism |
|---|---|---|
| `Downloader` | Weight acquisition & caching | S3 fetch → atomic `.part` rename → per-process validation set; cache root is overridable via `CACHE_DIR_HELICAL_PREFIX` env var |
| `mapping` | Gene identifier normalization | Ensembl BioMart XML query, exponential backoff (2s → 32s), `lru_cache` per species |
| `attn_backend` | GPU attention strategy | Decision function: `eager`+fp32 when attention outputs needed; `flash_attention_2`+bf16 on CUDA with FA2 installed; `sdpa`+fp32 otherwise |
| `converter` | Serialization boundary | HF `Dataset` ↔ sparse `AnnData` round-trip |
| `logger` | Observability | Mixin applied to foundation models and downloader alike |

The `Downloader` deserves particular attention because every model depends on it. Downloads write to a uniquely-named `.part` file and are moved into place atomically — a concurrent process can never observe a half-written checkpoint and misclassify it as corrupted. Already-validated files are tracked in a class-level `_validated` set, so repeated model instantiations in one process skip redundant HEAD requests entirely. The full lifecycle is detailed in [Weight Downloading and Caching](10-weight-downloading-and-caching).

Sources: [helical/utils/downloader.py](/helical/utils/downloader.py#L27-L100), [helical/constants/paths.py](/helical/constants/paths.py#L1-L9), [helical/utils/mapping.py](/helical/utils/mapping.py#L15-L21), [helical/utils/attn_backend.py](/helical/utils/attn_backend.py#L5-L35)

## Architectural Invariants Summary

For quick reference, these are the rules every model package obeys — the checklist that a new contribution (see [Adding a New Model](21-adding-a-new-model)) must satisfy:

| Invariant | Enforcement |
|---|---|
| One config class per model, owning all parameters and file lists | Constructor reads nothing except from the configurer |
| Inherit exactly one modality base (`HelicalRNAModel`/`HelicalDNAModel`) | Compile-time — no model bypasses data validation |
| Implement `process_data` + `get_embeddings` | Abstract methods in `HelicalBaseFoundationModel` |
| All weights fetched via `Downloader` before `from_pretrained` | Constructor sequence convention |
| Attention backend chosen via `select_attn_backend` | Central decision point, per-model opt-in for FA2 |
| Fine-tuned variants compose head + base via dual inheritance | `HelicalBaseFineTuningModel` + concrete model |

Sources: [helical/models/base_models.py](/helical/models/base_models.py#L28-L56), [helical/models/geneformer/model.py](/helical/models/geneformer/model.py#L81-L146)

## Where to Go Next

This overview established the skeleton; the Deep Dive section examines each load-bearing wall in detail. The natural progression follows the dependency order of the architecture itself:

1. **[Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy)** — a deep examination of the class hierarchy introduced above, including the protocol-vs-ABC design choice.
2. **[Data Pipeline: AnnData to Embeddings](8-data-pipeline-anndata-to-embeddings)** — the full `process_data`/`get_embeddings` lifecycle, stage by stage.
3. **[Model Configuration System](9-model-configuration-system)** — how configs become model registries and file manifests.
4. **[Weight Downloading and Caching](10-weight-downloading-and-caching)** — the S3 cache internals, atomicity guarantees, and offline usage.

If your goal is extending rather than consuming the framework, jump to **[Fine-Tuning Heads](11-fine-tuning-heads)** and **[Fine-Tuning Model Composition](12-fine-tuning-model-composition)** to see the composition pattern from the implementer's side, then use **[Adding a New Model](21-adding-a-new-model)** as the practical capstone.
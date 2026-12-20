

Every model in Helical — from single-cell RNA foundation models to DNA sequence models — exposes the same three-step developer surface: construct with a config, `process_data()`, and `get_embeddings()`. This uniformity is not accidental; it is enforced by a small set of base classes in `helical/models/base_models.py` that act as the architectural spine of the package. This page explains that contract: the abstract classes that define it, the modality specializations that enrich it, the inheritance map of every concrete model, and how the fine-tuning layer extends the hierarchy through multiple inheritance. Configuration mechanics and weight downloading are deliberately out of scope here (covered in [Model Configuration System](9-model-configuration-system) and [Weight Downloading and Caching](10-weight-downloading-and-caching)).

Sources: [base_models.py](helical/models/base_models.py#L1-L55), [geneformer/model.py](helical/models/geneformer/model.py#L40-L64)

## The Two-Layer Contract: Protocol and Abstract Base

The contract exists in two complementary forms. The first is **`BaseModelProtocol`**, a `@runtime_checkable` structural `Protocol` that declares only the two methods every model must be able to do: `process_data(x: AnnData) -> Dataset` and `get_embeddings(dataset: Dataset) -> ndarray`. Because it is a protocol rather than a class, any object implementing these two methods satisfies the contract without inheriting anything — which matters when wrapping third-party models whose internals Helical does not own. The `runtime_checkable` decorator additionally allows `isinstance()` checks against the protocol at runtime.

The second form is **`HelicalBaseFoundationModel`**, an abstract base class (ABC) that all shipped models actually inherit from. It composes two parents: `ABC`, which mandates concrete implementations of the abstract `process_data()` and `get_embeddings()` methods, and `Logger`, a small mixin that wires Python's `logging` module to console and/or file handlers (`debug.log`) based on `LoggingType` and `LoggingLevel` enums. Its constructor signature — `__init__(logging_type=LoggingType.CONSOLE, level=LoggingLevel.INFO)` — is why every concrete model accepts logging configuration uniformly.

| Contract element | Kind | Enforces | Intended for |
|---|---|---|---|
| `BaseModelProtocol` | `Protocol` (structural) | `process_data` + `get_embeddings` signatures | Any object, including foreign wrappers, checkable via `isinstance` |
| `HelicalBaseFoundationModel` | `ABC` + `Logger` mixin | Implementation of abstract methods; uniform logging | All foundation models shipped in Helical |
| `HelicalRNAModel` / `HelicalDNAModel` | Concrete partial bases | Modality-specific data validation | scRNA-seq and DNA/mRNA-sequence models |
| `HelicalBaseFineTuningModel` | `ABC` + `torch.nn.Module` | Head attachment, `forward`/`train`/`get_outputs`, checkpointing | Fine-tuning variants (see [Fine-Tuning Heads](11-fine-tuning-heads)) |

Sources: [base_models.py](helical/models/base_models.py#L22-L55), [logger.py](helical/utils/logger.py#L6-L23)

## The Unified Lifecycle: AnnData In, Embeddings Out

The contract distills each model's usage into a fixed pipeline. You instantiate the model with its config-class (e.g., `GeneformerConfig`), call `process_data()` to convert your input into a model-ready intermediate, then call `get_embeddings()` to run the neural network and return a NumPy array. The docstring example in `Geneformer` is canonical and representative of every base model:

```python
from helical.models.geneformer import Geneformer, GeneformerConfig
import anndata as ad

model_config = GeneformerConfig(model_name="gf-12L-38M-i4096", batch_size=10)
geneformer = Geneformer(model_config)

ann_data = ad.read_h5ad("anndata_file.h5ad")
dataset = geneformer.process_data(ann_data)
embeddings = geneformer.get_embeddings(dataset)
```

```mermaid
flowchart LR
    A["AnnData<br/>(scRNA models)<br/>or list[str] / DataFrame<br/>(sequence models)"] --> B["process_data()"]
    B --> C["datasets.Dataset<br/>or DataLoader"]
    C --> D["get_embeddings()"]
    D --> E["numpy.ndarray<br/>(embeddings)"]
```

One subtlety worth anchoring: `process_data()` does not return tensors ready for the GPU. It returns a **`datasets.Dataset`** (in Geneformer, HyenaDNA, HelixmRNA, Nicheformer) or a **`DataLoader`** (in Tahoe, Cell2Sen, TranscriptFormer), depending on how much batching and tokenization machinery each backend needs. The protocol annotation `-> Dataset` describes the canonical case; the base classes do not constrain the return type further, which lets sequence models accept raw strings instead of `AnnData`. This is why the same lifecycle works for both modalities — the input type and intermediate container flex, but the two-method pipeline and the NumPy output never do.

```mermaid
sequenceDiagram
    participant U as User code
    participant W as Concrete model<br/>(e.g. Geneformer)
    participant M as Inner torch module<br/>(self.model)
    U->>W: ConcreteModel(config)
    W->>W: super().__init__() → Logger
    U->>W: process_data(adata)
    W->>W: validate + tokenize + map IDs
    W-->>U: Dataset / DataLoader
    U->>W: get_embeddings(dataset)
    W->>M: batched forward passes
    M-->>W: hidden states
    W-->>U: numpy.ndarray
```

> [!TIP]
> The class you interact with (e.g., `Geneformer`) is a lightweight orchestration wrapper — it is **not** a `torch.nn.Module`. The actual neural network lives in an inner attribute, typically `self.model` (for example, `HyenaDNA` sets `self.model = HyenaDNAPreTrainedModel().from_pretrained(...)`, and Geneformer instantiates a `BertForMaskedLM`). Consequently, calling `.cuda()` or `.state_dict()` on the wrapper does nothing; device placement and weight access are delegated to `self.model` inside each implementation.

Sources: [geneformer/model.py](helical/models/geneformer/model.py#L40-L64), [hyena_dna/model.py](helical/models/hyena_dna/model.py#L18-L60), [c2s/model.py](helical/models/c2s/model.py#L27-L48), [tahoe/model.py](helical/models/tahoe/model.py#L17-L40)

## Modality Specializations: RNA and DNA Partial Bases

Between the abstract root and the concrete models sit two intermediate classes that encapsulate validation logic specific to a data modality. They are deliberately *partial* — they add shared helpers but do not themselves implement the abstract methods, so they cannot be instantiated directly.

**`HelicalRNAModel`** contributes `ensure_rna_data_validity()`, which guards the three invariants scRNA models rely on: the configured `gene_names` column must exist in `adata.var` (with `"index"` as the default convention, materialized into a column if the index holds strings), `adata.X` must contain integer values when `use_raw_counts=True` (verified via a `total_counts` summary written to `adata.obs`), and missing columns raise a `KeyError` while malformed values raise a `ValueError`. It also provides `get_valid_rna_sequence()`, used by mRNA models, which rejects any sequence containing characters outside `A, C, U, G, N, E` (where `E` marks exon boundaries).

**`HelicalDNAModel`** contributes the DNA counterpart, `get_valid_dna_sequence()`, validating the alphabet `A, C, T, G, N` with an `enforce_characters` switch that allows raw tokenization pipelines to skip the check. Both sequence validators accept either a plain `list[str]` or a `DataFrame` with a `"Sequence"` column, normalizing the input before validation.

| Aspect | `HelicalRNAModel` | `HelicalDNAModel` |
|---|---|---|
| Validation helpers | `ensure_rna_data_validity`, `get_valid_rna_sequence` | `get_valid_dna_sequence` |
| Valid alphabet | `A C U G N E` | `A C T G N` |
| Input forms | `AnnData` (counts) + `list[str]`/`DataFrame` (mRNA sequences) | `list[str]` or `DataFrame` with `"Sequence"` column |
| Failure mode | `KeyError` (missing gene column), `ValueError` (non-integer counts, bad characters) | `KeyError` (missing column), `ValueError` (bad characters) |
| Side effects | Writes `total_counts` to `adata.obs` and `index` column to `adata.var` | None |

A notable exception to the two-branch design is **`Cell2Sen`**, the LLM-backed model (Gemma-based), which inherits `HelicalBaseFoundationModel` directly. It performs its own scanpy-based preprocessing internally, so it needs neither the RNA count validators nor the sequence validators — a demonstration that the modality bases are opt-in layers, not requirements of the contract.

Sources: [base_models.py](helical/models/base_models.py#L58-L143), [base_models.py](helical/models/base_models.py#L146-L187), [c2s/model.py](helical/models/c2s/model.py#L15-L27)

## The Complete Inheritance Map

Verifying every shipped model's class declaration yields a clean three-tier tree. Single-cell RNA models — including transformer-based (Geneformer, scGPT, TranscriptFormer, Tahoe, Nicheformer), protein-embedding-based (UCE), and state-space-based (HelixmRNA) — all subclass `HelicalRNAModel`. DNA models — HyenaDNA, Caduceus, and Evo 2 — subclass `HelicalDNAModel`. Cell2Sen stands alone on the abstract root.

| Model | Direct base class | Domain | `process_data` input (verified) |
|---|---|---|---|
| `Geneformer` | `HelicalRNAModel` | Single-cell RNA (transformer) | `AnnData` → `Dataset` |
| `scGPT` | `HelicalRNAModel` | Single-cell RNA (transformer) | `AnnData` |
| `TranscriptFormer` | `HelicalRNAModel` | Single-cell RNA (transformer) | `AnnData` |
| `Tahoe` | `HelicalRNAModel` | Single-cell RNA (transformer) | `AnnData` → `DataLoader` |
| `UCE` | `HelicalRNAModel` | Single-cell RNA (ESM2 protein embeddings) | `AnnData` |
| `Nicheformer` | `HelicalRNAModel` | Single-cell/spatial RNA (transformer) | `AnnData` |
| `HelixmRNA` | `HelicalRNAModel` | mRNA sequences (Mamba2/SSM) | `list[str]` → `Dataset` |
| `HyenaDNA` | `HelicalDNAModel` | DNA sequences (SSM) | `list[str]` → `Dataset` |
| `Caduceus` | `HelicalDNAModel` | DNA sequences (bidirectional SSM) | `list[str]` |
| `Evo2` | `HelicalDNAModel` | DNA sequences (StripedHyena) | sequences |
| `Cell2Sen` | `HelicalBaseFoundationModel` | LLM-backed cell sentences | `AnnData` → `DataLoader` |

```mermaid
graph TD
    HBFM["HelicalBaseFoundationModel<br/>(ABC + Logger)"]
    RNA["HelicalRNAModel"]
    DNA["HelicalDNAModel"]
    HBFM --> RNA
    HBFM --> DNA
    HBFM --> C2S["Cell2Sen<br/>(LLM-backed)"]
    RNA --> GF["Geneformer"]
    RNA --> SCGPT["scGPT"]
    RNA --> TF["TranscriptFormer"]
    RNA --> TAH["Tahoe"]
    RNA --> UCE["UCE"]
    RNA --> NF["Nicheformer"]
    RNA --> HX["HelixmRNA"]
    DNA --> HY["HyenaDNA"]
    DNA --> CAD["Caduceus"]
    DNA --> EVO["Evo2"]
```

This tree also explains the package's modality grouping in the documentation catalog: pages [Single-Cell RNA Foundation Models](14-single-cell-rna-foundation-models), [DNA Sequence Models](15-dna-sequence-models), [State-Space and mRNA Models](16-state-space-and-mrna-models), and [LLM-Backed Cell Models](17-llm-backed-cell-models) map almost one-to-one onto these branches.

Sources: [geneformer/model.py](helical/models/geneformer/model.py#L19), [scgpt/model.py](helical/models/scgpt/model.py#L24), [transcriptformer/model.py](helical/models/transcriptformer/model.py#L29), [tahoe/model.py](helical/models/tahoe/model.py#L17), [uce/model.py](helical/models/uce/model.py#L27), [nicheformer/model.py](helical/models/nicheformer/model.py#L18), [helix_mrna/model.py](helical/models/helix_mrna/model.py#L21), [hyena_dna/model.py](helical/models/hyena_dna/model.py#L18), [caduceus/model.py](helical/models/caduceus/model.py#L21), [evo_2/model.py](helical/models/evo_2/model.py#L36), [c2s/model.py](helical/models/c2s/model.py#L27)

## The Fine-Tuning Layer: Multiple Inheritance

The base_models module also defines **`HelicalBaseFineTuningModel`**, the base class for all fine-tuning variants — and here the design pivots: unlike the foundation bases, this class *does* inherit from `torch.nn.Module`, because fine-tuned checkpoints must be savable and loadable as state dicts. Its constructor resolves the fine-tuning head from a flexible specification: the strings `"classification"` or `"regression"` combined with an `output_size` are mapped to the corresponding `ClassificationHead`/`RegressionHead` instances (with `output_size` validated as mandatory), while a custom object must be an instance of `HelicalBaseFineTuningHead`. It then declares abstract `forward()`, `train()`, and `get_outputs()` — the methods a fine-tuning model must supply — and provides two concrete persistence methods, `save_model()` and `load_model()`.

Checkpoint compatibility in `load_model()` is explicitly versioned, accepting three formats in order of preference:

| Format | State dict contents | Behavior on load |
|---|---|---|
| Current | `model.*` + `fine_tuning_head.*` keys | Full `load_state_dict` of backbone and head |
| Backbone-only (v2.0.0) | `model.*` keys only | `strict=False` load; head keeps current weights (warning logged) |
| Legacy pickle (pre-v2.0.0) | Full-model pickle object | `state_dict()` extracted, loaded into `self.model` |

The safe `torch.load(path, weights_only=True)` call is attempted first; only on failure does the loader fall back to the legacy pickle path, which the code comments explicitly flag as carrying a deserialization code-execution risk for untrusted files. After any successful load, both backbone and head are set to `eval()` mode.

The composition mechanism is **multiple inheritance with deliberate method resolution order (MRO)**. Every fine-tuning class is declared as `class XFineTuningModel(HelicalBaseFineTuningModel, X)` — the fine-tuning base listed *first*. The verified example is `GeneformerFineTuningModel(HelicalBaseFineTuningModel, Geneformer)`. Because Python resolves names left-to-right through the MRO, the `nn.Module`-based contract (head initialization, `save_model`/`load_model`) takes precedence, while `process_data()` falls through to the foundation model implementation — the fine-tuning class reuses the base model's entire data pipeline without duplicating it.

```mermaid
graph TD
    HFTM["HelicalBaseFineTuningModel<br/>(torch.nn.Module, ABC)"] -->|first in MRO<br/>head + checkpointing| GFTM["GeneformerFineTuningModel"]
    GF["Geneformer<br/>(HelicalRNAModel)"] -->|second in MRO<br/>process_data pipeline| GFTM
```

> [!TIP]
> When writing your own fine-tuning class, preserve the MRO ordering exactly: `HelicalBaseFineTuningModel` must precede the backbone class in the bases tuple. Reversing them changes which `__init__` wins, breaking head resolution and `nn.Module` registration — the head weights would then be absent from saved state dicts, and `load_model` would silently downgrade to the backbone-only branch.

Sources: [base_models.py](helical/models/base_models.py#L220-L360), [geneformer/fine_tuning_model.py](helical/models/geneformer/fine_tuning_model.py#L26)

## `BaseTaskModel`: The Reserved Task Contract

A fifth class, `BaseTaskModel(ABC)`, defines the contract for models trained for a specific end task rather than for embedding extraction. Its abstract surface is the classic task-model lifecycle: `compile()`, `train()`, `predict()`, `save()`, and `load()`. Unlike the foundation contract, it inherits from neither `Logger` nor `torch.nn.Module`, and no shipped model currently extends it — it functions as a reserved extension point signaling how task-specific additions are expected to integrate. If you need supervised task workflows today, the supported path is the fine-tuning layer above (see [Fine-Tuning Model Composition](12-fine-tuning-model-composition) and [Training, Saving and Checkpoint Loading](13-training-saving-and-checkpoint-loading)).

Sources: [base_models.py](helical/models/base_models.py#L190-L217)

## Extending the Hierarchy: What a New Model Must Provide

The contract reduces "adding a model" to a minimal checklist. A new foundation model must subclass `HelicalBaseFoundationModel` (or the appropriate modality base) and implement `__init__` — calling `super().__init__()` to inherit logging, loading weights from its configured source — plus `process_data()` and `get_embeddings()` with the signature semantics described in the lifecycle section. If the model consumes scRNA `AnnData` or raw nucleotide sequences, inheriting `HelicalRNAModel` or `HelicalDNAModel` free-rides on the validation helpers instead of re-implementing them. If a fine-tunable variant is needed, the class must additionally subclass `HelicalBaseFineTuningModel` (listed first) and implement `forward()`, `train()`, and `get_outputs()`. The full procedure, including config-class and downloader integration conventions, is documented step by step in [Adding a New Model](21-adding-a-new-model), and the officially documented public classes mirror this structure exactly: `HelicalBaseFoundationModel`, `HelicalRNAModel`, `HelicalDNAModel`, `HelicalBaseFineTuningModel`, and `HelicalBaseFineTuningHead` are the API surface exposed in the docs.

Sources: [base_models.py](helical/models/base_models.py#L28-L55), [base_models.py](helical/models/base_models.py#L271-L281), [docs/models/base_models.md](docs/models/base_models.md#L1-L26)

## Where to Go Next

Having understood the contract, the natural reading progression is: trace how data flows through `process_data` and `get_embeddings` in [Data Pipeline: AnnData to Embeddings](8-data-pipeline-anndata-to-embeddings), then see how the config objects passed to every constructor are structured in [Model Configuration System](9-model-configuration-system) and how weights reach disk in [Weight Downloading and Caching](10-weight-downloading-and-caching). For supervised workflows, continue with [Fine-Tuning Heads](11-fine-tuning-heads) and [Fine-Tuning Model Composition](12-fine-tuning-model-composition), which build directly on `HelicalBaseFineTuningModel`. Concrete per-model details of each branch of the inheritance tree are covered in the Model Implementations pages ([14-single-cell-rna-foundation-models](14-single-cell-rna-foundation-models), [15-dna-sequence-models](15-dna-sequence-models), [16-state-space-and-mrna-models](16-state-space-and-mrna-models), [17-llm-backed-cell-models](17-llm-backed-cell-models)), and the end-to-end extension guide lives in [Adding a New Model](21-adding-a-new-model).
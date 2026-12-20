

This page explains how Helical composes a pretrained foundation model with a trainable task-specific head to produce a fine-tuning model. It covers the three-part composition stack, the initialization sequence that binds heads to backbone dimensions, the shared forward-pass contract, and the checkpoint lifecycle that persists the composed object. For the internal anatomy of individual heads see [Fine-Tuning Heads](11-fine-tuning-heads); for training mechanics and checkpoint recipes see [Training, Saving and Checkpoint Loading](13-training-saving-and-checkpoint-loading).

Sources: [base_models.py](/helical/models/base_models.py#L220-L281), [fine_tuning_heads.py](/helical/models/fine_tune/fine_tuning_heads.py#L12-L27)

## The Three-Part Composition Stack

Every fine-tuning model in Helical is assembled from three cooperating layers. The first layer is the **foundation model backbone** (e.g., `Geneformer`, `scGPT`, `HyenaDNA`, `Caduceus`), which descends from the abstract `HelicalBaseFoundationModel` and guarantees the inference contract — `process_data` and `get_embeddings` — established in [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy). The second layer is `HelicalBaseFineTuningModel`, a `torch.nn.Module` that acts as the **composition orchestrator**: it resolves the task head, validates it, and defines the abstract surface every composed model must implement (`forward`, `train`, `get_outputs`). The third layer is the task head, a `torch.nn.Module` descending from the abstract `HelicalBaseFineTuningHead` contract (`forward` + `set_dim_size`), with ready-made `ClassificationHead` and `RegressionHead` implementations shipped in the central `helical/models/fine_tune/` module.

Sources: [base_models.py](/helical/models/base_models.py#L28-L55), [base_models.py](/helical/models/base_models.py#L220-L281), [fine_tuning_heads.py](/helical/models/fine_tune/fine_tuning_heads.py#L12-L121)

```mermaid
classDiagram
    class HelicalBaseFoundationModel {
        <<abstract>>
        +process_data()* Dataset
        +get_embeddings()* ndarray
    }
    class HelicalBaseFineTuningModel {
        <<abstract, torch.nn.Module>>
        +fine_tuning_head HelicalBaseFineTuningHead
        +forward()*
        +train()*
        +get_outputs()*
        +save_model(path)
        +load_model(path)
    }
    class HelicalBaseFineTuningHead {
        <<abstract, torch.nn.Module>>
        +forward()*
        +set_dim_size(dim_size)*
    }
    class ClassificationHead {
        +dropout Dropout
        +linear Linear
    }
    class RegressionHead {
        +dropout Dropout
        +linear Linear
    }
    class GeneformerFineTuningModel {
        +Geneformer backbone
        +_forward()
    }
    class scGPTFineTuningModel {
        +scGPT backbone
        +_forward()
    }
    class HyenaDNAFineTuningModel {
        +HyenaDNA backbone
        +_forward()
    }
    class CaduceusFineTuningModel {
        +Caduceus backbone
        +_forward()
    }

    HelicalBaseFineTuningHead <|-- ClassificationHead
    HelicalBaseFineTuningHead <|-- RegressionHead
    HelicalBaseFineTuningModel o-- HelicalBaseFineTuningHead : composes
    HelicalBaseFineTuningModel <|-- GeneformerFineTuningModel
    HelicalBaseFoundationModel <|-- GeneformerFineTuningModel : via Geneformer
    HelicalBaseFineTuningModel <|-- scGPTFineTuningModel
    HelicalBaseFoundationModel <|-- scGPTFineTuningModel : via scGPT
    HelicalBaseFineTuningModel <|-- HyenaDNAFineTuningModel
    HelicalBaseFineTuningModel <|-- CaduceusFineTuningModel
```

The composition is expressed through **cooperative multiple inheritance**: each concrete fine-tuning model inherits simultaneously from `HelicalBaseFineTuningModel` and the concrete backbone. Because `HelicalBaseFineTuningModel` contributes the head attribute and the save/load contract while the backbone contributes the pretrained weights, config, and data pipeline, the resulting class is a single `nn.Module` whose `state_dict` contains both `model.*` (backbone) and `fine_tuning_head.*` (head) key namespaces. Seven composed models currently follow this exact template: UCE, Caduceus, Geneformer, Helix-mRNA, HyenaDNA, Mamba2-mRNA, and scGPT.

Sources: [geneformer/fine_tuning_model.py](/helical/models/geneformer/fine_tuning_model.py#L26-L26), [scgpt/fine_tuning_model.py](/helical/models/scgpt/fine_tuning_model.py#L41-L41), [hyena_dna/fine_tuning_model.py](/helical/models/hyena_dna/fine_tuning_model.py#L20-L20), [caduceus/fine_tuning_model.py](/helical/models/caduceus/fine_tuning_model.py#L21-L21), [examples/fine_tune_models/fine_tune_hyena_dna.py](/examples/fine_tune_models/fine_tune_hyena_dna.py#L1-L38)

## The Composition Sequence

Constructor design follows a strict three-step choreography that every implementation replicates verbatim. First, `HelicalBaseFineTuningModel.__init__` is called explicitly (not via `super()`), which resolves and stores the head. Second, the backbone `__init__` is called, which downloads and loads pretrained weights and populates `self.config`. Third — and critically — the head's `set_dim_size` is invoked with the embedding dimension read from the now-available `self.config`, wiring the head's input projection to the backbone's output dimension. This is a deliberate **two-phase initialization pattern**: heads are constructed dimension-less in phase one, and their input projections are materialized in phase three once the backbone reveals its geometry.

Sources: [scgpt/fine_tuning_model.py](/helical/models/scgpt/fine_tuning_model.py#L71-L80), [geneformer/fine_tuning_model.py](/helical/models/geneformer/fine_tuning_model.py#L95-L107)

```mermaid
sequenceDiagram
    participant U as User
    participant C as GeneformerFineTuningModel
    participant B as HelicalBaseFineTuningModel
    participant H as ClassificationHead
    participant G as Geneformer backbone

    U->>C: __init__(config, head="classification", output_size=N)
    C->>B: __init__(fine_tuning_head, output_size)
    B->>B: "classification" → ClassificationHead(N)
    B->>H: stored as self.fine_tuning_head
    C->>G: __init__(config) — loads weights, sets self.config
    C->>H: set_dim_size(config["embsize"]) — binds Linear input dim
    C-->>U: composed model ready
```

The consequence of this ordering is that the head cannot exist as a functional module until the backbone is initialized — but the backbone can only be initialized after the orchestrator has validated the head specification. Any custom orchestration (for example, swapping heads after construction) must preserve this dependency: the head's `set_dim_size` always requires the backbone's config to already be populated. The dimension lookup key is model-specific, as the table below shows.

Sources: [scgpt/fine_tuning_model.py](/helical/models/scgpt/fine_tuning_model.py#L77-L80), [hyena_dna/fine_tuning_model.py](/helical/models/hyena_dna/fine_tuning_model.py#L73-L76), [caduceus/fine_tuning_model.py](/helical/models/caduceus/fine_tuning_model.py#L69-L72)

| Composed Model | Base Classes | Dimension Config Key | Binding Line |
|---|---|---|---|
| `scGPTFineTuningModel` | `HelicalBaseFineTuningModel, scGPT` | `config["embsize"]` | [scgpt/fine_tuning_model.py#L80](/helical/models/scgpt/fine_tuning_model.py#L80) |
| `GeneformerFineTuningModel` | `HelicalBaseFineTuningModel, Geneformer` | `config["embsize"]` | [geneformer/fine_tuning_model.py#L107](/helical/models/geneformer/fine_tuning_model.py#L107) |
| `HyenaDNAFineTuningModel` | `HelicalBaseFineTuningModel, HyenaDNA` | `config["d_model"]` | [hyena_dna/fine_tuning_model.py#L76](/helical/models/hyena_dna/fine_tuning_model.py#L76) |
| `CaduceusFineTuningModel` | `HelicalBaseFineTuningModel, Caduceus` | `config["embedding_size"]` | [caduceus/fine_tuning_model.py#L72](/helical/models/caduceus/fine_tuning_model.py#L72) |

Sources: [scgpt/fine_tuning_model.py](/helical/models/scgpt/fine_tuning_model.py#L71-L80), [geneformer/fine_tuning_model.py](/helical/models/geneformer/fine_tuning_model.py#L95-L107), [hyena_dna/fine_tuning_model.py](/helical/models/hyena_dna/fine_tuning_model.py#L65-L76), [caduceus/fine_tuning_model.py](/helical/models/caduceus/fine_tuning_model.py#L61-L72)

## Head Resolution and Validation

The orchestrator's constructor accepts the head in two forms and enforces a consistent validation protocol. When given a string literal (`"classification"` or `"regression"`), it looks up the corresponding built-in head class and requires a non-`None` `output_size` — raising a logged `ValueError` otherwise. An unrecognized string raises `NotImplementedError`. When given an object instead, it verifies the object is an instance of `HelicalBaseFineTuningHead` and rejects anything else with a `ValueError`. This means **custom heads are duck-typed through a strict isinstance gate**: they must be real subclasses, not merely callables with compatible signatures.

Sources: [base_models.py](/helical/models/base_models.py#L234-L269)

| Input Form | Resolution Path | `output_size` Requirement | Failure Mode |
|---|---|---|---|
| `"classification"` | → `ClassificationHead(output_size)` | Mandatory | `ValueError` if `None` |
| `"regression"` | → `RegressionHead(output_size)` | Mandatory | `ValueError` if `None` |
| Unknown string | No resolution | — | `NotImplementedError` |
| `HelicalBaseFineTuningHead` instance | Used directly | Ignored (head self-manages dims) | — |
| Any other object | Rejected | — | `ValueError` |

Sources: [base_models.py](/helical/models/base_models.py#L234-L269)

> [!TIP]
> The head is attached as `self.fine_tuning_head` on the composed `nn.Module`, so PyTorch registers its parameters automatically alongside the backbone's. This single registration point is what makes `optimizer = optimizer(self.parameters(), ...)` in each `train()` method cover both backbone and head gradients with no special handling.

Sources: [base_models.py](/helical/models/base_models.py#L269-L269), [scgpt/fine_tuning_model.py](/helical/models/scgpt/fine_tuning_model.py#L204-L207)

## Forward Pass: Backbone → Pooling → Head

Every composed model overrides a private `_forward` that implements the same canonical pipeline: run the backbone, reduce per-token hidden states to a single embedding vector per cell/sequence, then project through `self.fine_tuning_head`. What varies is the pooling strategy, which is intrinsically tied to each backbone's architecture and its `emb_mode`-style config — the same decisions that govern embedding generation in [Data Pipeline: AnnData to Embeddings](8-data-pipeline-anndata-to-embeddings). scGPT pulls the CLS token or mean-pools over non-CLS positions; Geneformer extracts the last hidden state and either takes CLS or applies padding-aware mean pooling; HyenaDNA simply averages across the sequence dimension; Caduceus handles the most complex case, stacking forward and reverse-complement strands for RCPS or conjoined training modes before pooling.

Sources: [scgpt/fine_tuning_model.py](/helical/models/scgpt/fine_tuning_model.py#L111-L126), [geneformer/fine_tuning_model.py](/helical/models/geneformer/fine_tuning_model.py#L132-L153), [hyena_dna/fine_tuning_model.py](/helical/models/hyena_dna/fine_tuning_model.py#L78-L82), [caduceus/fine_tuning_model.py](/helical/models/caduceus/fine_tuning_model.py#L74-L120)

```mermaid
flowchart LR
    A[Processed Dataset] --> B[DataLoader batches]
    B --> C[Backbone: self.model]
    C --> D{Pooling strategy}
    D -->|CLS token| E[First-position embedding]
    D -->|mean pooling| F[Padding-aware average]
    D -->|RCPS / conjoin| G[Strand stacking then pool]
    E --> H[fine_tuning_head]
    F --> H
    G --> H
    H --> I[Task logits]
    I --> J[loss.backward + optimizer.step]
```

Sources: [scgpt/fine_tuning_model.py](/helical/models/scgpt/fine_tuning_model.py#L111-L126), [geneformer/fine_tuning_model.py](/helical/models/geneformer/fine_tuning_model.py#L132-L153), [caduceus/fine_tuning_model.py](/helical/models/caduceus/fine_tuning_model.py#L74-L120)

| Model | Backbone Call | Pooling Logic | Head Application |
|---|---|---|---|
| scGPT | `self.model._encode(...)` | CLS token if `emb_mode == "cls"`, else mean over positions 1..n | `self.fine_tuning_head(embeddings)` |
| Geneformer | `self.model(input_ids, attention_mask)` | CLS if present, else `mean_nonpadding_embs` (eos-aware length correction) | `self.fine_tuning_head(batch_embeddings)` |
| HyenaDNA | `self.model(x)` | `torch.mean(x, dim=1)` | `self.fine_tuning_head(x)` |
| Caduceus | `self.model(input_ids, ...)` | RCPS two-channel stack, conjoin forward+RC, or direct output | pooled → head (pooling continues past L120) |

Sources: [scgpt/fine_tuning_model.py](/helical/models/scgpt/fine_tuning_model.py#L111-L126), [geneformer/fine_tuning_model.py](/helical/models/geneformer/fine_tuning_model.py#L132-L153), [hyena_dna/fine_tuning_model.py](/helical/models/hyena_dna/fine_tuning_model.py#L78-L82), [caduceus/fine_tuning_model.py](/helical/models/caduceus/fine_tuning_model.py#L74-L120)

## The Shared Training Contract

Each composed model implements `train()` against a common signature shape: an optimizer (default `torch.optim.AdamW`), `optimizer_params` (default `{"lr": 0.0001}`), a loss function (default `CrossEntropyLoss`), an epoch count, optional `lr_scheduler_params` wired to HuggingFace's `get_scheduler`, and optional validation data producing per-epoch validation loss. The body of every training loop follows an identical skeleton — build a DataLoader over the model's own processed dataset type, iterate batches calling `_forward`, accumulate loss, `backward`, `step`, `zero_grad` — differing only in how labels are bound (arrays for scGPT/HyenaDNA, a dataset column name for Geneformer). This uniformity is what the heads' `forward` contract makes possible: any head producing logits from pooled embeddings slots into the same optimization loop.

Sources: [scgpt/fine_tuning_model.py](/helical/models/scgpt/fine_tuning_model.py#L128-L165), [geneformer/fine_tuning_model.py](/helical/models/geneformer/fine_tuning_model.py#L155-L167), [hyena_dna/fine_tuning_model.py](/helical/models/hyena_dna/fine_tuning_model.py#L84-L120)

| Parameter | Default | Notes |
|---|---|---|
| `optimizer` | `optim.AdamW` | Receives `self.parameters()` — full composed model |
| `optimizer_params` | `{"lr": 0.0001}` | Must not include model parameters |
| `loss_function` | `CrossEntropyLoss()` | Swap freely for regression tasks |
| `epochs` | `1` | Loop drives `_forward` → loss → backward → step |
| `lr_scheduler_params` | `None` | Passed to `transformers.get_scheduler` |
| `freeze_layers` (Geneformer only) | `2` | Freezes first N BERT encoder layers |

Sources: [scgpt/fine_tuning_model.py](/helical/models/scgpt/fine_tuning_model.py#L128-L140), [geneformer/fine_tuning_model.py](/helical/models/geneformer/fine_tuning_model.py#L155-L167)

Layer freezing is the composition system's only built-in mechanism for controlling backbone plasticity. Geneformer's `train()` accepts `freeze_layers` (default `2`) and disables gradients on the first N encoder layers by walking `self.model.bert.encoder.layer[:freeze_layers]` and setting `requires_grad = False` on every parameter — effectively making the composed model a partially-trainable stack rather than fully fine-tuning everything. Notably, scGPT's signature carries a commented-out `freeze_layers` parameter, indicating per-model divergence in how much freezing support has been ported across backbones. Training, optimizer selection, and checkpoint workflows are covered in depth in [Training, Saving and Checkpoint Loading](13-training-saving-and-checkpoint-loading).

Sources: [geneformer/fine_tuning_model.py](/helical/models/geneformer/fine_tuning_model.py#L226-L235), [scgpt/fine_tuning_model.py](/helical/models/scgpt/fine_tuning_model.py#L136-L139)

## Checkpoint Lifecycle for the Composed Object

Because backbone and head live in one `nn.Module`, persistence operates on the whole composition. `save_model(path)` serializes the complete `state_dict` — both `model.*` and `fine_tuning_head.*` namespaces — via `torch.save`. Its counterpart `load_model(path)` implements a three-tier compatibility protocol that makes checkpoints portable across library versions: (1) *current* checkpoints containing both key namespaces are loaded strictly; (2) *backbone-only* v2.0.0 checkpoints load with `strict=False`, preserving the head's current weights; (3) *legacy* pre-v2.0.0 full-model pickles have their state dict extracted and loaded onto the backbone only. Both paths conclude by switching the composed model to `eval()` mode.

Sources: [base_models.py](/helical/models/base_models.py#L283-L297), [base_models.py](/helical/models/base_models.py#L299-L360)

> [!TIP]
> The safe-load path uses `torch.load(..., weights_only=True)` first, falling back to unrestricted unpickling only for legacy pickles — a documented CWE-502 mitigation. The code comment is explicit: only call `load_model` on checkpoints you trust, since the legacy fallback can execute arbitrary code embedded in a tampered `.pt` file.

Sources: [base_models.py](/helical/models/base_models.py#L318-L337)

```mermaid
flowchart TD
    A[load_model path] --> B{torch.load weights_only=True}
    B -->|succeeds| C[state_dict]
    B -->|fails| D[legacy pickle fallback weights_only=False]
    D --> E[extract .state_dict if needed]
    C --> F{Key inspection}
    E --> F
    F -->|model.* + fine_tuning_head.*| G[Full strict load]
    F -->|model.* only| H[strict=False, head unchanged]
    F -->|no prefixes| I[Backbone-only state_dict load]
    G --> J[Set model + head to eval]
    H --> J
    I --> J
```

Sources: [base_models.py](/helical/models/base_models.py#L299-L360), [examples/fine_tune_models/fine_tune_hyena_dna.py](/examples/fine_tune_models/fine_tune_hyena_dna.py#L26-L30)

## Extending the Pattern: a Custom Head

The composition system's extension point is intentionally narrow. To attach a custom architecture, subclass `HelicalBaseFineTuningHead`, implement `forward` (transform pooled embeddings to task outputs) and `set_dim_size` (construct your input projection for a given dimension), then pass an instance — not the class — as the `fine_tuning_head` argument of any composed model constructor. The orchestrator's isinstance validation accepts it, the backbone's dimension arrives via `set_dim_size` after initialization, and the standard `train`/`get_outputs` loops work unmodified. The full head-construction mechanics and worked examples are detailed in [Fine-Tuning Heads](11-fine-tuning-heads); when building a *new composed model* rather than a new head, replicate the constructor choreography of any existing implementation and follow the integration checklist in [Adding a New Model](21-adding-a-new-model).

Sources: [fine_tuning_heads.py](/helical/models/fine_tuning_heads.py#L12-L27), [base_models.py](/helical/models/base_models.py#L262-L269), [scgpt/fine_tuning_model.py](/helical/models/scgpt/fine_tuning_model.py#L57-L58)

## Composition at a Glance

| Concern | Mechanism | Located In |
|---|---|---|
| Head abstraction | `HelicalBaseFineTuningHead` ABC (`forward`, `set_dim_size`) | `helical/models/fine_tune/fine_tuning_heads.py` |
| Built-in heads | `ClassificationHead`, `RegressionHead` (dropout + linear) | `helical/models/fine_tune/fine_tuning_heads.py` |
| Head resolution & validation | String literal → class, or isinstance gate on instances | `HelicalBaseFineTuningModel.__init__` |
| Dimension binding | `set_dim_size(config[<model-specific-key>])` post-backbone-init | Each composed model's `__init__` |
| Forward contract | `_forward`: backbone → pooling → head | Each composed model |
| Task surface | Abstract `forward`, `train`, `get_outputs` | `HelicalBaseFineTuningModel` |
| Persistence | `save_model` / `load_model` with 3-format compatibility | `HelicalBaseFineTuningModel` |
| Backbone plasticity | `freeze_layers` (Geneformer) via `requires_grad=False` | Each model's `train()` |

Sources: [fine_tuning_heads.py](/helical/models/fine_tune/fine_tuning_heads.py#L1-L121), [base_models.py](/helical/models/base_models.py#L220-L360)

Having understood how fine-tuning models are composed, proceed to [Training, Saving and Checkpoint Loading](13-training-saving-and-checkpoint-loading) for the operational side of the lifecycle, or return to the architectural foundation in [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy) to see how backbones themselves are structured.
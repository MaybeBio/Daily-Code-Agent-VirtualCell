

This page documents the training and persistence layer of Helical's fine-tuning framework: how every fine-tuning model executes its optimization loop, how trained weights are serialized to disk, and how `load_model` restores checkpoints across three historical file formats — including the security posture governing each path. All fine-tuning models (`GeneformerFineTuningModel`, `CaduceusFineTuningModel`, `scGPTFineTuningModel`, `HyenaDNAFineTuningModel`, and others) share one inheritance contract, so mastering it once transfers to the entire model catalog.

## The Composition Pattern Behind the Contract

Every fine-tuning class is built through **cooperative multiple inheritance**: `class XFineTuningModel(HelicalBaseFineTuningModel, XFoundationModel)`. The first parent contributes the `torch.nn.Module` machinery plus the concrete persistence methods (`save_model`/`load_model`); the second parent contributes the pretrained backbone, which is stored as `self.model`, alongside the config and data-processing pipeline. The task-specific head is attached by the base constructor as `self.fine_tuning_head`, resolved either from the string literals `"classification"`/`"regression"` (which require `output_size`) or from a custom `HelicalBaseFineTuningHead` instance. This single `nn.Module` root is what makes a one-line `state_dict()` call capture the entire fine-tuned artifact. Source: [base_models.py](helical/models/base_models.py#L220-L281), [fine_tuning_heads.py](helical/models/fine_tune/fine_tuning_heads.py#L6-L17)

```mermaid
classDiagram
    class HelicalBaseFineTuningModel {
        <<torch.nn.Module>>
        +fine_tuning_head: HelicalBaseFineTuningHead
        +save_model(path) void
        +load_model(path) void
        +train()* void
        +get_outputs()* ndarray
        +forward()* void
    }
    class FoundationModel {
        +model: pretrained backbone
        +config: dict
        +process_data(AnnData) Dataset
        +get_embeddings(dataset) ndarray
    }
    class XFineTuningModel {
        +_forward(...) Tensor
        +train(...) void
        +get_outputs(dataset) ndarray
    }
    class HelicalBaseFineTuningHead {
        <<ABC, nn.Module>>
        +forward()* Tensor
        +set_dim_size(dim)* void
    }
    HelicalBaseFineTuningModel <|-- XFineTuningModel : MRO slot 1
    FoundationModel <|-- XFineTuningModel : MRO slot 2
    HelicalBaseFineTuningHead o-- HelicalBaseFineTuningModel : self.fine_tuning_head
```

The base class declares `forward`, `train`, and `get_outputs` as abstract — each model must implement its own optimization loop and inference path, because pooling semantics, padding schemes, and label plumbing differ per architecture. Only persistence is centralized. Source: [base_models.py](helical/models/base_models.py#L220-L281), [geneformer/fine_tuning_model.py](helical/models/geneformer/fine_tuning_model.py#L146-L205)

> [!TIP]
> Because the backbone lives under `self.model` and the head under `self.fine_tuning_head`, every state dict produced by Helical has exactly two key namespaces: `model.*` and `fine_tuning_head.*`. This key anatomy is precisely what `load_model` inspects to classify an unknown checkpoint file — see the format matrix below.

## The Training Loop: Plain PyTorch by Design

Helical deliberately uses **hand-rolled PyTorch loops** rather than Lightning or HF `Trainer`. The canonical `train()` signature accepts a processed `Dataset` plus injectable components: an optimizer class (default `torch.optim.AdamW`), `optimizer_params` (default `{"lr": 0.0001}`, explicitly excluding model parameters), a loss function (default `CrossEntropyLoss()`), `epochs` (default 1), a layer-freezing policy, an optional validation dataset, and `lr_scheduler_params` fed to HuggingFace's `get_scheduler`. The optimizer is constructed over `self.parameters()` — the full backbone-plus-head graph — so gradient flow is governed entirely by the freezing policy, not by selective parameter registration. Source: [geneformer/fine_tuning_model.py](helical/models/geneformer/fine_tuning_model.py#L146-L224)

Two distinct freezing strategies exist in the catalog. Geneformer's `freeze_layers=2` freezes the **first** N encoder layers (progressive unfreezing rationale: lowest layers encode most general representations); Caduceus inverts this with `trainable_layers=2`, freezing the entire backbone and unfreezing only the **last** N layers — the parameter-efficient fine-tuning convention. scGPT and HyenaDNA expose no freezing parameter at all and train every parameter. Source: [geneformer/fine_tuning_model.py](helical/models/geneformer/fine_tuning_model.py#L226-L235), [caduceus/fine_tuning_model.py](helical/models/caduceus/fine_tuning_model.py#L193-L200)

```mermaid
flowchart TD
    A["train(train_dataset, ...)"] --> B["optimizer = optimizer_cls&#40;self.parameters&#40;&#41;, **optimizer_params&#41;"]
    B --> C{"lr_scheduler_params<br/>provided?"}
    C -->|yes| D["get_scheduler(optimizer=optimizer, ...)"]
    C -->|no| E
    D --> E["Apply freezing policy<br/>requires_grad = False"]
    E --> F["self.to&#40;device&#41; + .train&#40;&#41; mode"]
    F --> G{"epoch &lt; epochs?"}
    G -->|yes| H["Iterate minibatches<br/>(DataLoader or manual slicing)"]
    H --> I["_forward: backbone → pooled embedding → head"]
    I --> J["loss.backward() → optimizer.step() → zero_grad()"]
    J --> K{"Scheduler policy"}
    K -->|per-batch: Caduceus, HyenaDNA| H
    K -->|per-epoch: Geneformer, scGPT| L
    L --> M{"validation_dataset?"}
    M -->|yes| N["torch.no_grad() pass<br/>log val_loss"]
    M -->|no| G
    N --> G
    G -->|no| O["Fine-Tuning Complete"]
```

Beyond these shared mechanics, the loops diverge in batching strategy and label plumbing — differences an advanced user must know to move between models without surprises. Geneformer slices its HF `Dataset` with `trange`, applies dynamic padding (`pad_tensor_list`) and reads labels from a named dataset column; Caduceus and HyenaDNA route through `DataLoader` with a model-specific `_collate_fn`, injecting label arrays as a `"labels"` column via `_add_data_column` before iteration; scGPT uses a specialized `DataCollator` (expression binning, `max_length=1200`, `SequentialSampler`) and slices its label array positionally per batch. Source: [geneformer/fine_tuning_model.py](helical/models/geneformer/fine_tuning_model.py#L217-L284), [caduceus/fine_tuning_model.py](helical/models/caduceus/fine_tuning_model.py#L204-L260), [scgpt/fine_tuning_model.py](helical/models/scgpt/fine_tuning_model.py#L160-L235), [hyena_dna/fine_tuning_model.py](helical/models/hyena_dna/fine_tuning_model.py#L140-L175)

### Train API Comparison Across Models

| Dimension | Geneformer | Caduceus | scGPT | HyenaDNA |
|---|---|---|---|---|
| Label input | Dataset column (`label="cell_types"`) | `train_labels: np.ndarray` | `train_labels: np.ndarray` | `train_labels: list[int]` |
| Supported heads | classification, regression | classification, regression | classification only | classification, regression |
| Freezing policy | `freeze_layers=2` → first N frozen | `trainable_layers=2` → last N trained | none | none |
| Batching | manual `trange` + dynamic padding | `DataLoader` + `_collate_fn` | `DataLoader` + `DataCollator` (binning, `max_length=1200`) | `DataLoader` + `shuffle=True` |
| Scheduler stepping | per epoch | per batch (`num_training_steps=epochs × batches`) | per epoch | per batch (`num_training_steps=epochs × batches`) |
| Distinctive behavior | CLS/EOS-aware mean pooling | forward/reverse-complement conjoin averaging | batch-conditioned encoding, fixed binning seed at inference | shuffle control |
| Validation | `torch.no_grad()` per epoch | `train()`/`eval()` toggled around validation | `torch.no_grad()` per epoch | `torch.no_grad()` per epoch |

Sources: [geneformer/fine_tuning_model.py](helical/models/geneformer/fine_tuning_model.py#L206-L328), [caduceus/fine_tuning_model.py](helical/models/caduceus/fine_tuning_model.py#L229-L293), [scgpt/fine_tuning_model.py](helical/models/scgpt/fine_tuning_model.py#L213-L279), [hyena_dna/fine_tuning_model.py](helical/models/hyena_dna/fine_tuning_model.py#L174-L213), [scgpt/fine_tuning_model.py](helical/models/scgpt/fine_tuning_model.py#L302-L304)

## Saving: Full State-Dict Persistence

`save_model(path)` performs exactly one operation: `torch.save(self.state_dict(), path)`. Because the fine-tuning model is a single `nn.Module` spanning backbone and head, the resulting `.pt` file contains both the (possibly partial-grad, but full-parameter) encoder weights and the trained classification/regression head. There is no sharding, no safetensors conversion, no directory bundle — a single portable tensor archive. Source: [base_models.py](helical/models/base_models.py#L283-L297)

Equally important is what is **not** saved: optimizer state, LR scheduler state, epoch counters, the config object, tokenizers, and vocab mappings are all excluded. A checkpoint is therefore a *weight snapshot*, not a resumable training state — restoring optimizer moments or continuing a schedule mid-run requires external bookkeeping. Model reconstruction follows the standard pattern: instantiate the config and fine-tuning model exactly as before training (this re-downloads/caches the backbone per [Weight Downloading and Caching](10-weight-downloading-and-caching)), then call `load_model`. Source: [base_models.py](helical/models/base_models.py#L283-L297), [fine_tune_geneformer.py](examples/fine_tune_models/fine_tune_geneformer.py#L42-L49)

### End-to-End Workflow (Geneformer)

```python
geneformer_fine_tune.train(train_dataset=dataset, label="cell_types")
outputs = geneformer_fine_tune.get_outputs(dataset)

geneformer_fine_tune.save_model("./geneformer_fine_tuned_model.pt")
geneformer_fine_tune.load_model("./geneformer_fine_tuned_model.pt")   # round-trip verified
```

| Step | API | State effect |
|---|---|---|
| Train | `train(dataset, label=...)` | updates all parameters under the freezing policy |
| Infer | `get_outputs(dataset)` | returns logits as `np.ndarray`, sets `eval()` mode |
| Persist | `save_model(path)` | writes combined `model.*` + `fine_tuning_head.*` state dict |
| Restore | `load_model(path)` | loads weights, leaves both modules in `eval()` mode |

Sources: [fine_tune_geneformer.py](examples/fine_tune_models/fine_tune_geneformer.py#L38-L49), [geneformer/fine_tuning_model.py](helical/models/geneformer/fine_tuning_model.py#L330-L390)

## Checkpoint Loading: A Three-Format Compatibility Engine

`load_model` is the most sophisticated method in the framework because it must remain backward-compatible with two generations of superseded formats. It first attempts a **safe load** (`torch.load(path, weights_only=True)`), which restricts deserialization to tensors and plain types and neutralizes the CWE-502 arbitrary-code-execution risk inherent to PyTorch pickle archives (mitigation tracked in helicalAI/dashboard#1154). If that fails — which normally means a pre-v2.0.0 checkpoint saved as a full-model pickle — it falls back to `weights_only=False` with an explicit warning, extracts the state dict from the unpickled module, and proceeds. The code carries a TODO to remove this execution path in October 2026. Source: [base_models.py](helical/models/base_models.py#L299-L337)

The recovered state dict is then classified by key inspection: presence of `fine_tuning_head.*` prefixes distinguishes a full modern checkpoint from a backbone-only one, and absence of any `model.` prefix indicates a bare backbone state dict (loaded directly into `self.model`). Head-less formats load non-strictly, leaving the freshly initialized head at random weights — a deliberate decision, since an old backbone checkpoint predates the current head architecture. Every successful load terminates by placing both modules in `eval()` mode, so a loaded model is immediately inference-ready without dropout or batch-norm side effects. Source: [base_models.py](helical/models/base_models.py#L339-L359)

```mermaid
flowchart TD
    A["load_model&#40;path&#41;"] --> B["torch.load&#40;path, weights_only=True&#41;<br/>safe deserialization"]
    B -->|"success"| C["state_dict"]
    B -->|"failure → warning"| D["torch.load&#40;path, weights_only=False&#41;<br/>legacy pickle — trusted sources only"]
    D --> E{"isinstance&#40;dict&#41;?"}
    E -->|"no (full-model pickle)"| F["legacy.state_dict&#40;&#41;"]
    E -->|yes| C
    F --> C
    C --> G{"Key prefix inspection"}
    G -->|"model.* + fine_tuning_head.*"| H["load_state_dict&#40;strict=True&#41;<br/>full restore"]
    G -->|"model.* only<br/>(v2.0.0 backbone-only)"| I["load_state_dict&#40;strict=False&#41;<br/>head left unchanged"]
    G -->|"neither prefix"| J["self.model.load_state_dict&#40;state_dict&#41;<br/>head left unchanged"]
    H --> K["model.eval&#40;&#41; + fine_tuning_head.eval&#40;&#41;"]
    I --> K
    J --> K
```

### Checkpoint Format Matrix

| Format | Era | Key signature | Load path | Head weights after load |
|---|---|---|---|---|
| Current | v2.0.0+ | `model.*` + `fine_tuning_head.*` | strict `load_state_dict` | restored from checkpoint |
| Backbone-only | v2.0.0 (earlier `save_model`) | `model.*` only | `load_state_dict(strict=False)` + warning | left unchanged (random init) |
| Legacy pickle | pre-v2.0.0 | full-model pickle (no top-level dict) | `weights_only=False` unpickle → `.state_dict()` extraction | left unchanged (random init) |
| Bare backbone dict | ad hoc | raw tensors, no `model.` prefix | `self.model.load_state_dict` | left unchanged (random init) |

Sources: [base_models.py](helical/models/base_models.py#L299-L359)

> [!TIP]
> The legacy fallback executes unrestricted pickle deserialization — a corrupted or maliciously crafted `.pt` file reaching that branch carries real code-execution risk. Only ever call `load_model` on checkpoints you produced or trust, and prefer regenerating checkpoints with the current `save_model` so the safe `weights_only=True` path is used.

## Custom Heads and Checkpoint Portability

The persistence contract extends seamlessly to custom heads. A custom head is any subclass of `HelicalBaseFineTuningHead` implementing `forward` and `set_dim_size`; the two built-ins (`ClassificationHead`, `RegressionHead`) follow a dropout → single-`Linear` blueprint, with the `Linear` layer materialized lazily inside `set_dim_size` once the model knows its backbone embedding dimension (`config["embsize"]` for Geneformer, `embedding_size` for Caduceus, `d_model` for HyenaDNA). Since every head is a registered `nn.Module` attribute, its parameters are captured by the same `state_dict()` call — custom heads require zero additional serialization logic, and the strict load path restores them identically. Source: [fine_tuning_heads.py](helical/models/fine_tune/fine_tuning_heads.py#L20-L121), [geneformer/fine_tuning_model.py](helical/models/geneformer/fine_tuning_model.py#L95-L108)

## Next Steps

With the training and persistence contract covered, natural continuations are the head zoo in [Fine-Tuning Heads](11-fine-tuning-heads), the architectural rationale behind the composition pattern in [Fine-Tuning Model Composition](12-fine-tuning-model-composition), the underlying class hierarchy in [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy), and applied fine-tuning workflows in [Downstream Task Applications](23-downstream-task-applications). For hands-on execution, the `examples/fine_tune_models/` scripts (`fine_tune_geneformer.py`, `fine_tune_caduceus.py`, `fine_tune_scgpt.py`, and siblings) demonstrate the train → save → load round trip against each supported model.
Sources: [fine_tune_geneformer.py](examples/fine_tune_models/fine_tune_geneformer.py#L36-L49)


Fine-tuning heads are the task-specific modules that convert a foundation model's embeddings into task predictions — class logits, continuous values, or any custom output shape. This page explains the head abstraction in `helical.models.fine_tune`: the abstract contract every head must satisfy, the two built-in heads, how heads are validated and attached to backbone models, and how to write your own. It covers the head modules themselves; how heads are combined with backbone models into trainable pipelines is covered in [Fine-Tuning Model Composition](12-fine-tuning-model-composition).

## Role in the Fine-Tuning Framework

Helical's fine-tuning design separates **representation** from **task**. A foundation model (Geneformer, scGPT, UCE, and others) produces embeddings via `process_data()` and `get_embeddings()`; a *fine-tuning head* is a small `torch.nn.Module` appended on top that maps those embeddings to supervised outputs. The head lives in its own package (`helical/models/fine_tune/`) and is imported by the shared base classes in `helical/models/base_models.py`, so every fine-tuning model in the library composes heads through one identical mechanism rather than per-model plumbing.

```mermaid
flowchart LR
    A["AnnData input"] --> B["Backbone model<br/>(e.g. Geneformer)"]
    B --> C["Embeddings<br/>(CLS or mean-pooled)"]
    C --> D["Fine-Tuning Head<br/>dropout → linear"]
    D --> E["Task outputs<br/>(logits / values)"]
    E --> F["Loss computed<br/>in train()"]
```

Models with published fine-tuning variants include Geneformer, scGPT, UCE, Caduceus, HyenaDNA, Helix-mRNA, and m2-mRNA — each pairs its backbone with a head through the same base class.

Sources: [base_models.py](helical/models/base_models.py#L10-L14), [fine_tuning_heads.py](helical/models/fine_tune/fine_tuning_heads.py#L1-L21), [fine_tune_geneformer.py](examples/fine_tune_models/fine_tune_geneformer.py#L22-L40)

## The Head Contract: `HelicalBaseFineTuningHead`

Every head must subclass `HelicalBaseFineTuningHead`, which inherits from both `torch.nn.Module` and Python's `ABC`. The contract is intentionally minimal — two abstract methods:

| Method | Purpose | When it is called |
|---|---|---|
| `forward(inputs)` | Maps an embedding tensor to task outputs | Every forward pass, training and inference |
| `set_dim_size(dim_size)` | Sizes the head's input projection to match the backbone's embedding dimension | Once, at composition time, after the backbone is initialized |

The two-method split encodes an important design decision: heads are constructed **output-first** — `ClassificationHead(num_classes)` knows how many outputs it needs but not the input dimension, because that depends on which backbone it will be attached to. `set_dim_size()` is the deferred binding step that couples the head to the backbone's `embsize` once it is known.

> [!TIP]
> Notice that `ClassificationHead.__init__` creates only the dropout layer — the `linear` layer is not instantiated until `set_dim_size()` runs. Calling `forward()` on a head that has not been bound to a backbone raises an `AttributeError`. This lazy binding is deliberate: it lets the same head specification be attached to any backbone regardless of its embedding width.

Sources: [fine_tuning_heads.py](helical/models/fine_tune/fine_tuning_heads.py#L6-L21)

## Built-in Heads: Classification and Regression

The package ships two ready-made heads with an identical internal structure — `dropout → linear` — differing only in constructor semantics:

| Property | `ClassificationHead` | `RegressionHead` |
|---|---|---|
| Constructor parameter | `num_classes: int` | `num_outputs: int` |
| Dropout default | `0.02` | `0.02` |
| Linear projection | `(embsize → num_classes)` | `(embsize → num_outputs)` |
| Typical loss (applied in `train()`) | `CrossEntropyLoss` | e.g. MSE-style regression losses |
| Output | Raw logits per class | Raw continuous values |

Neither head applies an activation function internally — both return the raw linear projection. Softmax and loss computation are owned by the fine-tuning model's `train()` method (Geneformer, for instance, defaults to `torch.nn.CrossEntropyLoss`), which keeps the head a pure tensor-to-tensor transform and lets you swap loss functions without touching the head.

Sources: [fine_tuning_heads.py](helical/models/fine_tune/fine_tuning_heads.py#L24-L121), [fine_tuning_model.py](helical/models/geneformer/fine_tuning_model.py#L223-L231)

## Attaching a Head to a Foundation Model

Heads are never used standalone. The abstract `HelicalBaseFineTuningModel` class is the composition gate: every fine-tuning model (e.g., `GeneformerFineTuningModel`, `scGPTFineTuningModel`) inherits from it and delegates head validation and storage to its `__init__`. The gate accepts the head in two forms:

| Specification style | Example | Validation applied |
|---|---|---|
| **String task literal** | `fine_tuning_head="classification"` | Must be `"classification"` or `"regression"`; `output_size` must be provided, otherwise `ValueError`; anything else raises `NotImplementedError` |
| **Custom head instance** | `fine_tuning_head=MyHead()` | Must be an instance of `HelicalBaseFineTuningHead`, otherwise `ValueError`; `output_size` is ignored |

After validation, the resolved head is stored as `self.fine_tuning_head`. The concrete model then completes backbone initialization and calls `set_dim_size()` with its configured embedding size — in Geneformer, `self.fine_tuning_head.set_dim_size(self.config["embsize"])`, and identically in scGPT. From that point on, the model's `_forward()` ends by pushing backbone embeddings through the head.

```mermaid
flowchart TD
    A["fine_tuning_head argument"] --> B{"isinstance str?"}
    B -- "yes" --> C{"which task?"}
    C -- "classification" --> D["output_size required<br/>ClassificationHead(output_size)"]
    C -- "regression" --> E["output_size required<br/>RegressionHead(output_size)"]
    C -- "anything else" --> F["NotImplementedError"]
    B -- "no" --> G{"HelicalBaseFineTuningHead<br/>instance?"}
    G -- "yes" --> H["accepted as-is"]
    G -- "no" --> I["ValueError"]
    D --> J["self.fine_tuning_head = head"]
    E --> J
    H --> J
    J --> K["backbone init completes<br/>head.set_dim_size(config['embsize'])"]
```

> [!TIP]
> Support is per-model, not global: `scGPTFineTuningModel` type-hints its `fine_tuning_head` parameter as `Literal["classification"]` only, even though the shared base class also accepts `"regression"`. When choosing a string literal, check the concrete model's signature — the base class will not stop you from passing `"regression"` to scGPT, but the model may not be validated for that task.

Sources: [base_models.py](helical/models/base_models.py#L220-L282), [fine_tuning_model.py](helical/models/geneformer/fine_tuning_model.py#L99-L114), [fine_tuning_model.py](helical/models/scgpt/fine_tuning_model.py#L60-L67)

## How Embeddings Reach the Head

Inside a fine-tuning model's `_forward()`, the backbone produces token-level hidden states, which are reduced to one embedding per cell before the head sees them. Geneformer applies either CLS-token extraction or mean-pooling over non-padding positions (via `mean_nonpadding_embs`) depending on its `emb_mode`; scGPT similarly slices the CLS position or averages the remaining tokens. The reduced `(batch, embsize)` tensor is then passed directly to `self.fine_tuning_head(...)` — the head's input is always a cell-level embedding vector, never the full token sequence.

Sources: [fine_tuning_model.py](helical/models/geneformer/fine_tuning_model.py#L116-L160), [fine_tuning_model.py](helical/models/scgpt/fine_tuning_model.py#L75-L138)

## Writing a Custom Head

To implement task logic beyond classification or regression, subclass `HelicalBaseFineTuningHead` and implement both abstract methods. `set_dim_size()` must construct whatever projection depends on the backbone's embedding width — it receives `dim_size` (the backbone's `embsize`) and is invoked automatically by the fine-tuning model during composition. The following minimal sketch satisfies the contract and passes the base-class validation gate:

```python
import torch
from helical.models.fine_tune import HelicalBaseFineTuningHead

class MultiTaskHead(HelicalBaseFineTuningHead):
    def __init__(self, num_classes: int):
        super().__init__()
        self.output_size = num_classes

    def set_dim_size(self, dim_size: int) -> None:
        # Called by the fine-tuning model after the backbone is loaded
        self.linear = torch.nn.Linear(dim_size, self.output_size)

    def forward(self, inputs: torch.Tensor) -> torch.Tensor:
        return self.linear(inputs)

model = GeneformerFineTuningModel(
    geneformer_config=GeneformerConfig(model_name="gf-12L-38M-i4096"),
    fine_tuning_head=MultiTaskHead(num_classes=5),  # instance, not a string
)
```

Any `HelicalBaseFineTuningHead` subclass can be passed wherever a string literal is accepted, and your head's weights will flow through the same `save_model()`/`load_model()` checkpoint path as the built-in heads. Design constraints worth keeping in mind: initialize all *shape-independent* layers (dropout, activations) in `__init__`, and defer anything parameterized by the embedding width to `set_dim_size()`.

Sources: [fine_tuning_heads.py](helical/models/fine_tune/fine_tuning_heads.py#L6-L21), [base_models.py](helical/models/base_models.py#L262-L269), [fine_tune_geneformer.py](examples/fine_tune_models/fine_tune_geneformer.py#L22-L27)

## Head State and Checkpoints

Because heads are registered `nn.Module` attributes on the fine-tuning model (`self.fine_tuning_head`), their parameters are automatically included in the model's `state_dict()` under the `fine_tuning_head.*` key prefix. `save_model()` persists backbone and head weights together in a single file, and `load_model()` restores them — with explicit handling for older checkpoint formats that contain backbone weights only, in which case the head keeps its current (untrained) initialization. The full checkpoint lifecycle, including format compatibility and trust considerations for loading, is documented in [Training, Saving and Checkpoint Loading](13-training-saving-and-checkpoint-loading).

Sources: [base_models.py](helical/models/base_models.py#L283-L360)

## Summary and Next Steps

Fine-tuning heads in Helical follow a **small-contract, lazy-binding** pattern: a two-method abstract base (`forward` + `set_dim_size`), two built-in `dropout → linear` implementations, and a composition gate that accepts either a task string or your own subclass. This keeps task logic swappable without touching backbone code and makes head weights first-class citizens of the checkpoint format.

Continue through the Fine-Tuning Framework section in order:

- [Fine-Tuning Model Composition](12-fine-tuning-model-composition) — how `GeneformerFineTuningModel` and friends combine backbone inheritance with head composition, including layer freezing
- [Training, Saving and Checkpoint Loading](13-training-saving-and-checkpoint-loading) — the `train()`/`save_model()`/`load_model()` lifecycle that consumes these heads

For a worked end-to-end example, see the class docstring walkthrough in `GeneformerFineTuningModel` or the runnable script at `examples/fine_tune_models/fine_tune_geneformer.py`.

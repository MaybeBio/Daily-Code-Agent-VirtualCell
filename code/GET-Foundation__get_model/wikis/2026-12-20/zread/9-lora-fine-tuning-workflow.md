

The GET model employs **Low-Rank Adaptation (LoRA)** to enable parameter-efficient fine-tuning of its pretrained Transformer backbone. Rather than updating all model weights during downstream task adaptation, LoRA injects small, trainable low-rank matrices into targeted linear and convolutional layers, freezing the original parameters. This dramatically reduces the number of trainable parameters while preserving the pretrained model's representational capacity. The implementation leverages the `minlora` library and is tightly integrated into the Hydra configuration system and the Lightning training loop, providing a seamless workflow from checkpoint loading through LoRA injection, selective freezing, training, weight extraction, and eventual merging.

## How LoRA Integrates with the GET Architecture

The GET model's fine-tuning architecture consists of four major components: **MotifScanner**, **RegionEmbed**, **Transformer Encoder**, and **Expression Head**. LoRA adapters are selectively injected into three of these — `region_embed`, `encoder`, and `head_exp` — while the `motif_scanner` is frozen by default. This design reflects an architectural principle: the motif scanner encodes fundamental DNA-binding knowledge that generalizes across cell types, whereas the embedding, attention, and prediction layers benefit from task-specific adaptation.

```mermaid
graph TD
    subgraph "Pretrained GET Model"
        MS["MotifScanner<br/><b>FROZEN</b>"]
        RE["RegionEmbed<br/><b>LoRA Applied</b>"]
        ENC["Transformer Encoder<br/><b>LoRA Applied</b>"]
        HE["Expression Head<br/><b>LoRA Applied</b>"]
    end

    MS --> RE --> ENC --> HE

    subgraph "LoRA Injection Detail"
        direction TB
        W["Original Weight W<br/>(Frozen)"] 
        A["LoRA Matrix A<br/>(Trainable, rank×out)"]
        B["LoRA Matrix B<br/>(Trainable, in×rank)"]
        OUT["Output = W·x + A·B·x"]
    end

    style MS fill:#f0f0f0,stroke:#999
    style RE fill:#e6f3ff,stroke:#3399ff
    style ENC fill:#e6f3ff,stroke:#3399ff
    style HE fill:#e6f3ff,stroke:#3399ff
    style W fill:#f0f0f0,stroke:#999
    style A fill:#ffe6e6,stroke:#ff3333
    style B fill:#ffe6e6,stroke:#ff3333
```

The LoRA configuration specifies two layer types with different ranks: `nn.Linear` layers receive rank-8 adapters, and `nn.Conv2d` layers receive rank-4 adapters. This rank asymmetry accounts for the fact that convolutional layers already impose strong spatial inductive biases, requiring less adaptation capacity than fully-connected layers.

Sources: [run.py](get_model/run.py#L115-L165), [config.py](get_model/config/config.py#L276-L308)

## The Four Checkpoint Loading Scenarios

The `LitModel.get_model()` method implements a state machine that handles four distinct combinations of checkpoint contents and configuration flags. This logic determines whether LoRA adapters should be added before or after loading weights, and guards against misconfiguration.

| Scenario | Checkpoint Has LoRA Keys? | `use_lora` Flag? | Behavior |
|----------|:------------------------:|:-----------------:|----------|
| **A** | ✅ | ✅ | Add LoRA by name → Load checkpoint (LoRA weights restored) |
| **B** | ✅ | ❌ | **Raises ValueError** — prevents accidental full fine-tuning with LoRA-tainted checkpoints |
| **C** | ❌ | ✅ | Load checkpoint as base → Add LoRA by name (fresh adapters on pretrained base) |
| **D** | ❌ | ❌ | Load checkpoint directly (standard full fine-tuning, no LoRA) |

**Scenario C** is the most common starting point: you have a pretrained checkpoint without LoRA and want to inject fresh adapters. **Scenario A** supports resuming a previously LoRA-fine-tuned model. **Scenario B** acts as a safety guard, and **Scenario D** falls back to conventional fine-tuning.

```mermaid
flowchart TD
    START["Load Pretrained Checkpoint"] --> CHECK{"LoRA keys in<br/>checkpoint?"}
    CHECK -->|Yes| CHECK2{"use_lora=True?"}
    CHECK -->|No| CHECK3{"use_lora=True?"}
    CHECK2 -->|Yes| A["add_lora_by_name() →<br/>load_state_dict()"]
    CHECK2 -->|No| ERR["❌ ValueError:<br/>LoRA params but use_lora=False"]
    CHECK3 -->|Yes| C["load_state_dict() →<br/>add_lora_by_name()"]
    CHECK3 -->|No| D["load_state_dict()<br/>(standard fine-tune)"]
    A --> FREEZE["freeze_layers()"]
    C --> FREEZE
    D --> FREEZE
```

Sources: [run.py](get_model/run.py#L119-L164)

## FinetuneConfig: LoRA-Specific Parameters

The `FinetuneConfig` dataclass centralizes all LoRA-related configuration. These fields are consumed during model initialization in `LitModel.get_model()` and control checkpoint loading, adapter injection, and layer freezing.

| Parameter | Type | Default | Purpose |
|-----------|------|---------|---------|
| `checkpoint` | `str \| None` | `None` | Path to the pretrained model checkpoint |
| `model_key` | `str` | `"state_dict"` | Key within the checkpoint file to extract the model state |
| `strict` | `bool` | `True` | Whether to enforce exact key matching during `load_state_dict` |
| `use_lora` | `bool` | `False` | Master switch to enable LoRA adapter injection |
| `lora_checkpoint` | `str \| None` | `None` | Path to a separate LoRA-only checkpoint (for resuming or stacking) |
| `lora_rename_config` | `dict \| None` | `None` | Key renaming rules for LoRA checkpoint loading |
| `rename_config` | `dict \| None` | `None` | Key renaming rules for the main checkpoint (maps pretrained key names to fine-tune model names) |
| `layers_with_lora` | `list` | `["region_embed", "encoder", "head_exp"]` | Model submodules that receive LoRA adapters |
| `patterns_to_freeze` | `list` | `["motif_scanner"]` | Parameter name patterns to freeze (disable gradient) |
| `patterns_to_drop` | `list` | `[]` | Parameter name patterns to drop during loading |
| `additional_checkpoints` | `list` | `[]` | Extra checkpoints to load sequentially (for multi-source initialization) |
| `resume_ckpt` | `str \| None` | `None` | Lightning checkpoint path for resuming training |
| `pretrain_checkpoint` | `bool` | `False` | Flag indicating the checkpoint is from pretraining |

> [!TIP]
> The `rename_config` is critical when the pretrained model's layer naming differs from the fine-tuning model. For example, `v1_finetune.yaml` maps `"blocks."` → `"encoder.blocks."` and `"encoder.head."` → `"head_mask."`, bridging the naming gap between pretrain and finetune architectures.

Sources: [config.py](get_model/config/config.py#L276-L308), [v1_finetune.yaml](get_model/config/finetune/v1_finetune.yaml#L1-L11), [lightning.yaml](get_model/config/finetune/lightning.yaml#L1-L6)

## LoRA Adapter Configuration and Injection

The LoRA adapter configuration is defined inline within `LitModel.get_model()`. It specifies which layer types receive adapters and the rank of each adapter:

```python
lora_config = {
    nn.Linear: {
        "weight": partial(LoRAParametrization.from_linear, rank=8),
    },
    nn.Conv2d: {
        "weight": partial(LoRAParametrization.from_conv2d, rank=4),
    },
}
```

The `add_lora_by_name()` function from `minlora` scans the named submodules (those listed in `layers_with_lora`) and applies `LoRAParametrization` to every `nn.Linear` and `nn.Conv2d` layer within them. Under the hood, `minlora` uses PyTorch's `parametrize` API to register the low-rank factorization as a parametrization on the original weight tensor. The original weight is preserved under a key containing `"original"`, while the LoRA matrices are stored under keys containing `"lora"`.

After LoRA injection and checkpoint loading, the `freeze_layers()` method is called on the model. This method iterates over all named parameters and sets `requires_grad = False` for any parameter whose name contains a pattern from `patterns_to_freeze`. With the default pattern `["motif_scanner"]`, all motif scanner parameters become non-trainable. The method also supports `invert_match=True`, which inverts the logic — freezing everything *except* the matched patterns — enabling a "train only specific components" strategy.

Sources: [run.py](get_model/run.py#L127-L205), [model.py](get_model/model/model.py#L246-L273)

## The LoRA Weight Management CLI

The `get_model/lora.py` module provides a command-line interface for managing LoRA weights across the model lifecycle. It exposes five subcommands that handle the extraction, loading, and merging of LoRA parameters:

| Command | Inputs | Output | Use Case |
|---------|--------|--------|----------|
| `extract_lora` | `input_ckpt`, `output_path` | LoRA-only state dict | Isolate adapters for lightweight checkpoint sharing |
| `extract_finetuned` | `input_ckpt`, `output_path` | Full finetuned weights (excludes `"original"` keys) | Export production-ready weights |
| `load_lora` | `input_ckpt`, `lora_ckpt`, `output_path`, `--model_key` | Updated state dict with LoRA loaded | Compose a base model with specific adapters |
| `load_finetuned` | `input_ckpt`, `finetuned_ckpt`, `output_path`, `--model_key` | Updated state dict with finetuned weights | Load a complete fine-tuned model |
| `merge_lora` | `model_ckpt`, `output_path` | Merged model checkpoint (LoRA folded into weights) | Deploy without parametrization overhead |

The `extract_lora_weights()` function uses `minlora.get_lora_state_dict()` to filter only the LoRA parametrization keys from a full state dict. Conversely, `extract_finetuned_weights()` filters *out* any key containing `"original"`, yielding all trainable parameters including both LoRA adapters and any non-LoRA layers that were unfrozen during fine-tuning. The `merge_lora()` function calls `minlora.model.merge_lora()`, which folds the low-rank matrices back into the original weights and removes all parametrizations — producing a clean, inference-optimized model.

```mermaid
flowchart LR
    subgraph "Fine-Tuning Phase"
        PT["Pretrained<br/>Checkpoint"] --> INJECT["Add LoRA<br/>Adapters"]
        INJECT --> TRAIN["Train with<br/>Frozen Base +<br/>Trainable LoRA"]
        TRAIN --> CKPT["LoRA-Fine-tuned<br/>Checkpoint"]
    end

    subgraph "Post-Training Options"
        CKPT --> EXTRACT["extract_lora"] --> LORA_ONLY["LoRA Weights<br/>Only (~small)"]
        CKPT --> EXTRACT2["extract_finetuned"] --> FULL_FT["Finetuned Weights<br/>(LoRA + unfrozen)"]
        CKPT --> MERGE["merge_lora"] --> DEPLOY["Merged Model<br/>(inference-ready)"]
    end

    LORA_ONLY -.->|load_lora| COMPOSE["Compose with<br/>different base"]
```

> [!TIP]
> Use `extract_lora` when you need to share only the task-specific adaptations (typically a few MB) rather than the full model checkpoint (often hundreds of MB). This enables a "one base model, many adapters" deployment pattern where different cell-type or task-specific LoRA weights are swapped in at inference time.

Sources: [lora.py](get_model/lora.py#L1-L141)

## LoRA Checkpoint Resumption and Stacking

Beyond initial adapter injection, the system supports loading a separate LoRA checkpoint via `finetune.lora_checkpoint`. This mechanism serves two purposes: **resuming** a previously interrupted LoRA fine-tuning run, and **stacking** adapters from a prior fine-tuning task onto a new one.

When `lora_checkpoint` is specified and the stage is `fit`, `validate`, or `predict`, the system loads the LoRA checkpoint, applies any `lora_rename_config` key transformations, and loads it into the model with `strict=True`. This ensures that the LoRA adapter weights are exactly matched and restored. The flow for training resumption is:

1. The main `finetune.checkpoint` provides the base pretrained weights (Scenario C above)
2. LoRA adapters are injected via `add_lora_by_name()`
3. The base weights are loaded via `load_state_dict()`
4. The `lora_checkpoint` provides the previously trained LoRA adapter weights
5. These are loaded on top, restoring the exact training state

Sources: [run.py](get_model/run.py#L180-L200)

## Finetune Configuration Variants

The `get_model/config/finetune/` directory contains three YAML configuration variants, each tailored to a different checkpoint source format. Understanding these variants is essential for correctly mapping pretrained weight keys to the fine-tuning model's naming convention.

| Config File | `model_key` | Key Renames | Use Case |
|-------------|-------------|-------------|----------|
| `v1_finetune.yaml` | `"model"` | `blocks.` → `encoder.blocks.`, `fc_norm.` → `encoder.norm.`, `encoder.head.` → `head_mask.`, `region_embed.proj.` → `region_embed.embed.`, `encoder.cls_token` → `cls_token`, `head.` → `head_exp.head.` | Loading from v1 pretrained checkpoints with different naming |
| `v1_pretrain.yaml` | `"model"` | `encoder.head.` → `head_mask.`, `encoder.region_embed` → `region_embed`, `region_embed.proj.` → `region_embed.embed.`, `encoder.cls_token` → `cls_token` | Loading from region pretraining checkpoints |
| `lightning.yaml` | `"state_dict"` | `model.` → `` (strip prefix) | Loading from Lightning Trainer checkpoints which prefix all keys with `model.` |

The `model_key` determines which top-level key in the checkpoint dictionary contains the model weights. Lightning checkpoints nest weights under `"state_dict"` with a `"model."` prefix, while standalone model saves use `"model"` without the prefix. The `rename_config` then bridges any architectural naming differences between the checkpoint's layer names and the target fine-tuning model's layer names.

Sources: [v1_finetune.yaml](get_model/config/finetune/v1_finetune.yaml#L1-L11), [v1_pretrain.yaml](get_model/config/finetune/v1_pretrain.yaml#L1-L8), [lightning.yaml](get_model/config/finetune/lightning.yaml#L1-L6)

## End-to-End LoRA Fine-Tuning Workflow

The following flowchart illustrates the complete LoRA fine-tuning lifecycle, from configuration through training to deployment:

```mermaid
flowchart TD
    A["1. Configure finetune section<br/>in YAML (use_lora: true,<br/>layers_with_lora, checkpoint)"] --> B["2. LitModel.get_model()<br/>instantiates model via Hydra"]
    B --> C["3. Load pretrained checkpoint<br/>+ apply rename_config"]
    C --> D{"LoRA keys in<br/>checkpoint?"}
    D -->|No, use_lora=True| E["4a. Load base weights →<br/>add_lora_by_name()<br/>(fresh adapters)"]
    D -->|Yes, use_lora=True| F["4b. add_lora_by_name() →<br/>load_state_dict()<br/>(restore adapters)"]
    E --> G["5. Load lora_checkpoint<br/>if specified (resume/stack)"]
    F --> G
    G --> H["6. freeze_layers()<br/>(freeze motif_scanner)"]
    H --> I["7. Train with<br/>LayerDecayValueAssigner<br/>+ cosine LR schedule"]
    I --> J["8. Post-training:<br/>extract_lora / merge_lora"]
    J --> K["9. Deploy merged model<br/>or swap LoRA adapters"]
```

To launch a LoRA fine-tuning run, ensure your Hydra configuration sets `finetune.use_lora=true` and points `finetune.checkpoint` to a valid pretrained model. Then execute:

```bash
python get_model/run_region.py --config-name=<your_config> stage=fit
```

Command-line overrides allow quick experimentation without modifying YAML files:

```bash
python get_model/run_region.py --config-name=<your_config> stage=fit \
  finetune.use_lora=true \
  finetune.layers_with_lora="[region_embed,encoder,head_exp]" \
  optimizer.lr=0.0001
```

After training completes, use the LoRA CLI to extract or merge the adapters:

```bash
# Extract only the LoRA weights (lightweight, for sharing)
python -m get_model.lora extract_lora <checkpoint.ckpt> <lora_output.pt>

# Merge LoRA into base weights (for deployment)
python -m get_model.lora merge_lora <model_ckpt.pt> <merged_output.pt>
```

Sources: [run.py](get_model/run.py#L115-L205), [lora.py](get_model/lora.py#L40-L140), [Finetune.md](tutorials/Finetune.md#L1-L95)

## Selective Freezing Strategy

The `freeze_layers()` method provides pattern-based parameter freezing with an optional inversion mode. Combined with `patterns_to_freeze` in the configuration, this enables several training strategies beyond basic LoRA:

| Strategy | `patterns_to_freeze` | `invert_match` | Effect |
|----------|---------------------|----------------|--------|
| **Default LoRA** | `["motif_scanner"]` | `False` | Freeze motif scanner; LoRA layers + other heads are trainable |
| **LoRA-only** | `["motif_scanner", "region_embed", "encoder"]` | `False` | Freeze everything except head_exp (head-only tuning) |
| **Inverted freeze** | `["encoder"]` | `True` | Train *only* the encoder (everything else frozen) |
| **Full fine-tune** | `[]` | `False` | No freezing (all parameters trainable, no LoRA) |

When using LoRA, the `freeze_layers()` call primarily ensures that the motif scanner — which encodes universal DNA motif recognition — remains frozen. The LoRA parametrization itself already prevents gradient updates to the original weights, so explicit freezing of those is unnecessary. The freeze mechanism is complementary to LoRA: it handles non-LoRA layers that should remain static.

Sources: [model.py](get_model/model/model.py#L246-L273), [config.py](get_model/config/config.py#L306)

## Next Steps

With LoRA fine-tuning understood, you can explore how the trained model is interpreted via gradient-based analysis in [Interpretation via Jacobian Analysis](10-interpretation-via-jacobian-analysis), or dive deeper into the configuration system that governs the entire workflow in [Hydra Configuration System](13-hydra-configuration-system). For details on the training loop mechanics (optimizer, scheduler, checkpointing), see [Lightning Training Loop and Run Entry](15-lightning-training-loop-and-run-entry).
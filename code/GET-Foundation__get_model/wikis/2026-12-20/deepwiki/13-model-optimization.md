# Model Optimization

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.DS_Store](.DS_Store)
- [get_model/.DS_Store](get_model/.DS_Store)
- [get_model/config/machine/mac.yaml](get_model/config/machine/mac.yaml)
- [get_model/custom_callbacks.py](get_model/custom_callbacks.py)
- [get_model/lora.py](get_model/lora.py)
- [get_model/model/.DS_Store](get_model/model/.DS_Store)
- [get_model/model/__init__.py](get_model/model/__init__.py)
- [get_model/optim.py](get_model/optim.py)
- [hatch.toml](hatch.toml)

</details>



This document covers optimization strategies, learning rate scheduling, and parameter management in the GET model system. This includes parameter grouping with layer-wise decay, optimizer configuration, Low-Rank Adaptation (LoRA) for parameter-efficient fine-tuning, and specialized checkpoint management for optimized models.

For information about the broader training pipeline that uses these optimization components, see [Training Pipeline](#5.1). For model configuration that affects optimization settings, see [Model Configuration](#6.2).

## Parameter Grouping and Layer Decay

The GET model implements sophisticated parameter grouping strategies that apply different learning rates and weight decay values to different layers of the model. This is particularly important for transformer architectures where deeper layers may benefit from lower learning rates.

### Layer Decay Value Assignment

```mermaid
graph TD
    subgraph "Parameter Analysis"
        PN["Parameter Names"]
        LID["get_num_layer_for_vit()"]
        LDVA["LayerDecayValueAssigner"]
    end
    
    subgraph "Layer Classification"
        EMB["Embeddings (Layer 0)"]
        BLK["Transformer Blocks"]
        POS["Position Bias"]
        OTHER["Other Parameters"]
    end
    
    subgraph "Parameter Groups"
        GD["Decay Groups"]
        GND["No Decay Groups"]
        LRS["Layer-specific LR Scale"]
    end
    
    PN --> LID
    LID --> EMB
    LID --> BLK
    LID --> POS
    LID --> OTHER
    
    LDVA --> EMB
    LDVA --> BLK
    LDVA --> POS
    LDVA --> OTHER
    
    EMB --> GD
    BLK --> GD
    POS --> GND
    OTHER --> GD
    
    GD --> LRS
    GND --> LRS
```

The system automatically classifies parameters into layers based on their names. The `LayerDecayValueAssigner` class assigns scaling factors to different layers, enabling layer-wise learning rate decay.

**Sources:** [get_model/optim.py:16-31](), [get_model/optim.py:33-42]()

### Parameter Group Creation

The `get_parameter_groups` function creates parameter groups with appropriate weight decay and learning rate scaling:

```mermaid
graph LR
    subgraph "Input Parameters"
        MODEL["model.named_parameters()"]
        WD["weight_decay"]
        SKIP["skip_list"]
    end
    
    subgraph "Parameter Classification"
        BIAS["Bias Parameters"]
        NORM["Normalization Layers"]
        WEIGHT["Weight Parameters"]
    end
    
    subgraph "Group Assignment"
        DECAY["decay group"]
        NODECAY["no_decay group"]
        LAYER["layer_N_decay/no_decay"]
    end
    
    MODEL --> BIAS
    MODEL --> NORM
    MODEL --> WEIGHT
    
    BIAS --> NODECAY
    NORM --> NODECAY
    WEIGHT --> DECAY
    
    DECAY --> LAYER
    NODECAY --> LAYER
    
    WD --> DECAY
    SKIP --> NODECAY
```

**Sources:** [get_model/optim.py:44-85]()

## Optimizer Creation

The system supports multiple optimizer types with configurable parameters and advanced features like lookahead optimization.

### Optimizer Factory

```mermaid
graph TD
    subgraph "Configuration"
        ARGS["args.opt"]
        LR["args.lr"]
        WD["args.weight_decay"]
        EPS["args.opt_eps"]
        BETAS["args.opt_betas"]
    end
    
    subgraph "Optimizer Selection"
        SGD["SGD/Nesterov"]
        ADAM["Adam"]
        ADAMW["AdamW"]
        MOMENTUM["Momentum"]
    end
    
    subgraph "Wrappers"
        LOOK["Lookahead"]
        BASE["Base Optimizer"]
    end
    
    subgraph "Output"
        OPT["Configured Optimizer"]
    end
    
    ARGS --> SGD
    ARGS --> ADAM
    ARGS --> ADAMW
    ARGS --> MOMENTUM
    
    LR --> BASE
    WD --> BASE
    EPS --> BASE
    BETAS --> BASE
    
    SGD --> BASE
    ADAM --> BASE
    ADAMW --> BASE
    MOMENTUM --> BASE
    
    BASE --> LOOK
    LOOK --> OPT
    BASE --> OPT
```

The `create_optimizer` function handles optimizer selection, parameter group assignment, and optional lookahead wrapping based on configuration.

**Sources:** [get_model/optim.py:88-144]()

## LoRA Optimization

Low-Rank Adaptation (LoRA) provides parameter-efficient fine-tuning by decomposing weight updates into low-rank matrices, significantly reducing the number of trainable parameters.

### LoRA Weight Management

```mermaid
graph TD
    subgraph "LoRA Operations"
        EXTRACT["extract_lora_weights()"]
        LOAD["load_lora_weights()"]
        MERGE["merge_lora()"]
        FINETUNE["extract_finetuned_weights()"]
    end
    
    subgraph "State Management"
        ORIGINAL["Original Weights"]
        LORA["LoRA Parameters"]
        MERGED["Merged Weights"]
        FILTERED["Filtered State Dict"]
    end
    
    subgraph "Checkpoints"
        BASE["Base Checkpoint"]
        LORA_CKPT["LoRA Checkpoint"]
        FINE_CKPT["Finetuned Checkpoint"]
    end
    
    BASE --> EXTRACT
    EXTRACT --> LORA
    LORA --> LORA_CKPT
    
    BASE --> LOAD
    LORA_CKPT --> LOAD
    LOAD --> MERGED
    
    ORIGINAL --> MERGE
    LORA --> MERGE
    MERGE --> MERGED
    
    BASE --> FINETUNE
    FINETUNE --> FILTERED
    FILTERED --> FINE_CKPT
```

The LoRA system provides utilities for extracting LoRA-specific parameters, loading them into models, and merging them back into full weights when needed.

**Sources:** [get_model/lora.py:8-37]()

### LoRA Command-Line Interface

The system provides a comprehensive CLI for LoRA weight management:

| Command | Purpose | Input | Output |
|---------|---------|-------|--------|
| `extract_lora` | Extract LoRA weights from checkpoint | Full checkpoint | LoRA-only weights |
| `extract_finetuned` | Extract all finetuned weights | Full checkpoint | Non-original weights |
| `load_lora` | Load LoRA weights into model | Base + LoRA checkpoints | Combined state dict |
| `load_finetuned` | Load finetuned weights | Base + finetuned checkpoints | Updated state dict |
| `merge_lora` | Merge LoRA into base weights | LoRA model | Merged weights |

**Sources:** [get_model/lora.py:40-140]()

## Checkpoint Management

The system includes specialized checkpoint callbacks that handle optimized model states, particularly for LoRA and other parameter-efficient methods.

### Finetuned Model Checkpointing

```mermaid
graph TD
    subgraph "Training Process"
        TRAINER["PyTorch Lightning Trainer"]
        CHECKPOINT["Standard Checkpoint"]
        CALLBACK["FinetunedModelCheckpoint"]
    end
    
    subgraph "State Processing"
        FULL["Full State Dict"]
        FILTER["extract_finetuned_weights()"]
        CLEAN["Filtered State Dict"]
    end
    
    subgraph "Output Files"
        LAST["last-finetuned.ckpt"]
        BEST["best-finetuned.ckpt"]
        REGULAR["Regular Checkpoints"]
    end
    
    TRAINER --> CHECKPOINT
    CHECKPOINT --> CALLBACK
    CALLBACK --> FULL
    FULL --> FILTER
    FILTER --> CLEAN
    
    CLEAN --> LAST
    CLEAN --> BEST
    CHECKPOINT --> REGULAR
```

The `FinetunedModelCheckpoint` class extends PyTorch Lightning's standard checkpoint callback to automatically save cleaned versions of checkpoints that exclude original (non-trainable) parameters.

**Sources:** [get_model/custom_callbacks.py:5-29]()

## Integration with Training System

The optimization components integrate seamlessly with the broader GET training system through configuration-driven setup.

### Optimization Workflow

```mermaid
graph LR
    subgraph "Configuration"
        HYDRA["Hydra Config"]
        OPT_CFG["Optimizer Config"]
        TRAIN_CFG["Training Config"]
    end
    
    subgraph "Model Setup"
        MODEL["BaseGETModel"]
        PARAMS["Parameter Groups"]
        LORA_SETUP["LoRA Application"]
    end
    
    subgraph "Optimization"
        OPT["Optimizer Instance"]
        SCHED["LR Scheduler"]
        CALLBACKS["Custom Callbacks"]
    end
    
    subgraph "Training"
        LITMODEL["LitModel"]
        TRAINER["Lightning Trainer"]
    end
    
    HYDRA --> OPT_CFG
    HYDRA --> TRAIN_CFG
    
    OPT_CFG --> MODEL
    MODEL --> PARAMS
    PARAMS --> LORA_SETUP
    
    PARAMS --> OPT
    OPT_CFG --> SCHED
    TRAIN_CFG --> CALLBACKS
    
    OPT --> LITMODEL
    SCHED --> LITMODEL
    CALLBACKS --> TRAINER
    LITMODEL --> TRAINER
```

The optimization system receives configuration through Hydra, sets up parameter groups based on the model architecture, creates optimizers with appropriate settings, and integrates with PyTorch Lightning training loops.

**Sources:** [get_model/optim.py:88-144](), [get_model/custom_callbacks.py:5-29](), [get_model/lora.py:1-141]()

---
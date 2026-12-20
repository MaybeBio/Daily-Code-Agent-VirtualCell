# Training Configuration

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/config/fetal_region.yaml](get_model/config/fetal_region.yaml)
- [get_model/config/machine/pc.yaml](get_model/config/machine/pc.yaml)

</details>



## Purpose and Scope

This document covers the training configuration system in the GET model codebase, specifically focusing on the configuration parameters that control the training process, optimization settings, machine-specific configurations, and finetuning strategies. This page documents how training parameters are structured using Hydra configuration management and how they integrate with the PyTorch Lightning training pipeline.

For information about model architecture configuration, see [Model Configuration](#6.2). For the overall configuration system structure, see [Configuration Structure](#6.1). For the actual training pipeline implementation, see [Training Pipeline](#5.1).

## Training Configuration Structure

The training configuration in GET uses a hierarchical YAML-based system powered by Hydra. Training configurations are composed of multiple configuration groups that can be mixed and matched for different training scenarios.

```mermaid
graph TB
    subgraph "Training Config Composition"
        TC["Training Config YAML"]
        BC["base_region_config"]
        MC["model/GETRegionFinetune"]
        FC["finetune/v1_finetune"]
        MAC["machine/pc_region_v1"]
    end
    
    subgraph "Config Sections"
        TS["training: {...}"]
        OS["optimizer: {...}"]
        MS["machine: {...}"]
        FS["finetune: {...}"]
        DS["dataset: {...}"]
    end
    
    subgraph "Training Pipeline"
        LM["LitModel"]
        TR["Trainer"]
        DM["DataModule"]
    end
    
    TC --> BC
    TC --> MC
    TC --> FC
    TC --> MAC
    
    TC --> TS
    TC --> OS
    TC --> MS
    TC --> FS
    TC --> DS
    
    TS --> TR
    OS --> LM
    MS --> TR
    FS --> LM
    DS --> DM
```

The configuration uses Hydra's defaults mechanism to compose configurations from multiple sources, as shown in the `defaults` section:

| Configuration Group | Purpose | Example |
|-------------------|---------|---------|
| `base_region_config` | Base configuration template | Shared settings across region models |
| `model/GETRegionFinetune` | Model architecture configuration | Transformer parameters, heads |
| `finetune/v1_finetune` | Finetuning strategy | LoRA settings, freezing patterns |
| `machine/pc_region_v1` | Machine-specific settings | Paths, device configuration |

Sources: [get_model/config/fetal_region.yaml:1-6]()

## Training Parameters

The `training` section controls the core training loop behavior including epochs, gradient accumulation, and checkpointing frequency.

```mermaid
graph LR
    subgraph "Training Configuration"
        EP["epochs: 100"]
        WE["warmup_epochs: 1"]
        SF["save_ckpt_freq: 1"] 
        AGB["accumulate_grad_batches: 1"]
        CG["clip_grad: null"]
        FP["use_fp16: false"]
    end
    
    subgraph "PyTorch Lightning Trainer"
        TR["Trainer"]
        CB["Callbacks"]
        OPT["Optimizer"]
    end
    
    EP --> TR
    WE --> OPT
    SF --> CB
    AGB --> TR
    CG --> TR
    FP --> TR
```

### Key Training Parameters

| Parameter | Purpose | Default Value |
|-----------|---------|---------------|
| `epochs` | Total training epochs | 100 |
| `warmup_epochs` | Learning rate warmup period | 1 |
| `save_ckpt_freq` | Checkpoint saving frequency | 1 |
| `accumulate_grad_batches` | Gradient accumulation steps | 1 |
| `clip_grad` | Gradient clipping threshold | null (disabled) |
| `use_fp16` | Mixed precision training | false |

Sources: [get_model/config/fetal_region.yaml:21-28]()

## Optimizer Configuration

The optimizer configuration controls the learning rate schedule, weight decay, and optimization algorithm parameters.

```mermaid
graph TB
    subgraph "Optimizer Config"
        LR["lr: 0.0001"]
        MLR["min_lr: 0.0001"] 
        WD["weight_decay: 0.05"]
        OPT["opt: 'adamw'"]
        EPS["opt_eps: 1e-8"]
        BETAS["opt_betas: [0.9, 0.999]"]
    end
    
    subgraph "Optimization Components"
        ADAM["AdamW Optimizer"]
        SCHED["LR Scheduler"]
        REG["Weight Regularization"]
    end
    
    LR --> SCHED
    MLR --> SCHED
    OPT --> ADAM
    EPS --> ADAM
    BETAS --> ADAM
    WD --> REG
```

### Optimizer Parameters

| Parameter | Description | Default Value |
|-----------|-------------|---------------|
| `lr` | Base learning rate | 0.0001 |
| `min_lr` | Minimum learning rate | 0.0001 |
| `weight_decay` | L2 regularization strength | 0.05 |
| `opt` | Optimizer algorithm | "adamw" |
| `opt_eps` | Numerical stability epsilon | 1e-8 |
| `opt_betas` | Adam momentum parameters | [0.9, 0.999] |

Sources: [get_model/config/fetal_region.yaml:29-36]()

## Machine Configuration

Machine configuration specifies hardware-specific settings including data paths, device allocation, and worker processes.

```mermaid
graph LR
    subgraph "Machine Config"
        DP["data_path"]
        CB["codebase"]
        OD["output_dir"]
        ND["num_devices"]
        NW["num_workers"]
        BS["batch_size"]
    end
    
    subgraph "Runtime Environment"
        DATA["Data Loading"]
        DIST["Distributed Training"]
        IO["I/O Operations"]
    end
    
    DP --> DATA
    ND --> DIST
    NW --> DATA
    BS --> DATA
    OD --> IO
    CB --> IO
```

### Machine Parameters

| Parameter | Purpose | Example Value |
|-----------|---------|---------------|
| `data_path` | Root directory for datasets | "/home/xf2217/Projects/get_data/" |
| `codebase` | GET model codebase path | "/home/xf2217/Projects/get_model/" |
| `output_dir` | Training output directory | "/home/xf2217/output" |
| `num_devices` | Number of GPU devices | 1 |
| `num_workers` | Data loader worker processes | 2 |
| `batch_size` | Training batch size | 8 |

Sources: [get_model/config/machine/pc.yaml:1-6]()

## Finetuning Configuration

The finetuning configuration manages checkpoint loading, parameter freezing, and LoRA (Low-Rank Adaptation) settings for transfer learning scenarios.

```mermaid
graph TB
    subgraph "Finetuning Config"
        PC["pretrain_checkpoint: false"]
        ST["strict: true"]
        UL["use_lora: false"] 
        CK["checkpoint: 'path/to/checkpoint'"]
        PF["patterns_to_freeze: []"]
    end
    
    subgraph "Checkpoint Management"
        LOAD["Checkpoint Loading"]
        FREEZE["Parameter Freezing"]
        LORA["LoRA Adaptation"]
    end
    
    subgraph "Model Components"
        TRANS["Transformer Layers"]
        HEADS["Task Heads"]
        EMB["Embeddings"]
    end
    
    PC --> LOAD
    ST --> LOAD
    CK --> LOAD
    UL --> LORA
    PF --> FREEZE
    
    LOAD --> TRANS
    FREEZE --> TRANS
    LORA --> TRANS
    FREEZE --> HEADS
    FREEZE --> EMB
```

### Finetuning Parameters

| Parameter | Description | Default Value |
|-----------|-------------|---------------|
| `pretrain_checkpoint` | Use pretrained checkpoint | false |
| `strict` | Strict checkpoint loading | true |
| `use_lora` | Enable LoRA adaptation | false |
| `checkpoint` | Path to checkpoint file | Model-specific path |
| `patterns_to_freeze` | Parameter name patterns to freeze | [] (empty list) |

Sources: [get_model/config/fetal_region.yaml:49-55]()

## Training Pipeline Integration

The training configuration flows into the PyTorch Lightning training pipeline through the `LitModel` and `Trainer` components.

```mermaid
graph TD
    subgraph "Config Resolution"
        HC["Hydra Config"]
        YC["YAML Files"]
        CC["Composed Config"]
    end
    
    subgraph "Lightning Components"
        LM["LitModel.configure_optimizers()"]
        TR["pl.Trainer"]
        DM["DataModule"]
        CB["Callbacks"]
    end
    
    subgraph "Training Execution"
        FIT["trainer.fit()"]
        VAL["trainer.validate()"]
        TEST["trainer.test()"]
    end
    
    HC --> YC
    YC --> CC
    
    CC --> LM
    CC --> TR
    CC --> DM
    CC --> CB
    
    LM --> FIT
    TR --> FIT
    DM --> FIT
    CB --> FIT
    
    FIT --> VAL
    FIT --> TEST
```

### Configuration Usage in Training

The training configuration is consumed by various components:

1. **LitModel**: Uses optimizer configuration in `configure_optimizers()` method
2. **Trainer**: Receives training parameters like `epochs`, `accumulate_grad_batches`
3. **DataModule**: Uses machine configuration for `batch_size`, `num_workers`
4. **Callbacks**: Uses `save_ckpt_freq` for checkpoint scheduling

### Task-Specific Configuration

Additional task-specific parameters control evaluation and inference behavior:

| Parameter | Purpose | Default Value |
|-----------|---------|---------------|
| `eval_tss` | Evaluate TSS regions | true |
| `log_image` | Log training images | true |
| `test_mode` | Inference test mode | "inference" |
| `gene_list` | Target gene list file | Model-specific path |

Sources: [get_model/config/fetal_region.yaml:41-57]()

---
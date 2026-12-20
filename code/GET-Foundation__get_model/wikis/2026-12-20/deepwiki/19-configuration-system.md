# Configuration System

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/config/fetal_region.yaml](get_model/config/fetal_region.yaml)
- [get_model/config/machine/pc.yaml](get_model/config/machine/pc.yaml)

</details>



## Purpose and Scope

The Configuration System in GET provides a hierarchical, Hydra-based configuration management framework that orchestrates all aspects of model training, inference, and evaluation. This system enables reproducible experiments through declarative YAML configuration files that specify model architectures, dataset parameters, training hyperparameters, and machine-specific settings.

This document covers the configuration structure, file organization, and integration patterns. For information about model-specific configurations, see [Model Configuration](#6.2). For training-specific parameters, see [Training Configuration](#6.3).

## Configuration Architecture Overview

The GET configuration system is built on Facebook's Hydra framework, providing composition and override capabilities through a structured hierarchy of YAML files. The system supports multiple inheritance patterns, environment-specific overrides, and runtime parameter modification.

### Configuration Hierarchy Structure

```mermaid
graph TD
    HC["Hydra Core Engine"] --> DC["defaults: composition"]
    DC --> BC["base_region_config"]
    DC --> MC["model/GETRegionFinetune@_here_"]
    DC --> FC["finetune/v1_finetune@finetune"]
    DC --> MachC["machine/pc_region_v1"]
    DC --> Self["_self_"]
    
    BC --> DS["dataset: parameters"]
    BC --> TS["training: parameters"]
    BC --> OS["optimizer: parameters"]
    
    MC --> MA["model: architecture"]
    MC --> MH["model: heads"]
    MC --> MP["model: pooling"]
    
    FC --> FP["finetune: checkpoint"]
    FC --> FL["finetune: lora"]
    FC --> FF["finetune: freezing"]
    
    MachC --> DP["data_path"]
    MachC --> CP["codebase"]
    MachC --> OD["output_dir"]
    MachC --> HW["hardware: devices"]
    
    Self --> RN["run: project_name"]
    Self --> TM["task: test_mode"]
    Self --> EV["eval_tss"]
```

**Configuration Composition Flow**

```mermaid
flowchart LR
    YF["YAML Files"] --> HP["Hydra Parser"]
    HP --> CC["Config Composition"]
    CC --> CR["Config Resolution"]
    CR --> DC["DictConfig Object"]
    
    DC --> LM["LitModel"]
    DC --> DM["DataModule"] 
    DC --> TR["Trainer"]
    DC --> CB["Callbacks"]
    
    subgraph "Config Categories"
        MC2["Model Config"]
        DsC["Dataset Config"]
        TrC["Training Config"]
        MaC["Machine Config"]
    end
    
    MC2 --> LM
    DsC --> DM
    TrC --> TR
    MaC --> TR
```

Sources: [get_model/config/fetal_region.yaml:1-6]()

## Configuration File Types and Organization

### Primary Configuration Files

The configuration system organizes settings into specialized file categories, each handling specific aspects of the system:

| Config Type | Purpose | Example Path | Key Sections |
|-------------|---------|--------------|--------------|
| **Main Config** | Entry point, composes other configs | `fetal_region.yaml` | `defaults`, `assembly`, `run` |
| **Base Config** | Common parameters across experiments | `base_region_config` | `dataset`, `training`, `optimizer` |
| **Model Config** | Architecture specifications | `model/GETRegionFinetune` | `model`, `heads`, `pooling` |
| **Machine Config** | Environment-specific settings | `machine/pc.yaml` | `data_path`, `output_dir`, `hardware` |
| **Finetune Config** | Transfer learning parameters | `finetune/v1_finetune` | `checkpoint`, `lora`, `freezing` |

### Configuration Inheritance Patterns

```mermaid
graph TB
    subgraph "Inheritance Chain"
        FC["fetal_region.yaml"] --> BRC["base_region_config"]
        FC --> GRF["model/GETRegionFinetune@_here_"]
        FC --> V1F["finetune/v1_finetune@finetune"]
        FC --> PC["machine/pc_region_v1"]
        
        BRC --> DS["dataset defaults"]
        BRC --> TS["training defaults"]
        BRC --> OS["optimizer defaults"]
        
        GRF --> MA["model architecture"]
        V1F --> FT["finetune settings"]
        PC --> MP["machine paths"]
    end
    
    subgraph "Override Resolution"
        FC --> Self["_self_ overrides"]
        Self --> FP["final parameters"]
        
        DS --> FP
        TS --> FP
        OS --> FP
        MA --> FP
        FT --> FP
        MP --> FP
    end
```

Sources: [get_model/config/fetal_region.yaml:1-6]()

## Dataset Configuration Structure

The dataset configuration section controls data loading, preprocessing, and sampling behavior:

### Core Dataset Parameters

```yaml
dataset:
  root: ${machine.data_path}           # Base data directory
  metadata_path: 'cell_type_align.txt' # Cell type metadata
  num_region_per_sample: 200          # Regions per training sample
  data_type: 'fetal'                  # Dataset variant
  leave_out_celltypes: 'Astrocytes'   # Held-out cell types
  quantitative_atac: true             # ATAC-seq quantification
  sampling_step: 100                  # Sampling interval
```

### Configuration Variable Interpolation

The system supports Hydra's variable interpolation using `${variable.path}` syntax, enabling dynamic path resolution and parameter sharing across configuration sections.

Sources: [get_model/config/fetal_region.yaml:10-20]()

## Training and Optimization Configuration

### Training Parameters Structure

```mermaid
graph LR
    subgraph "Training Config"
        TC["training:"] --> EP["epochs: 100"]
        TC --> WE["warmup_epochs: 1"]
        TC --> AGB["accumulate_grad_batches: 1"]
        TC --> SF["save_ckpt_freq: 1"]
        TC --> CG["clip_grad: null"]
        TC --> FP16["use_fp16: false"]
    end
    
    subgraph "Optimizer Config"
        OC["optimizer:"] --> LR["lr: 0.0001"]
        OC --> MLR["min_lr: 0.0001"]
        OC --> WD["weight_decay: 0.05"]
        OC --> OPT["opt: adamw"]
        OC --> EPS["opt_eps: 1e-8"]
        OC --> BETA["opt_betas: [0.9, 0.999]"]
    end
    
    subgraph "Integration Points"
        TC --> LM["LitModel.configure_optimizers()"]
        OC --> LM
        TC --> TR["Trainer callbacks"]
    end
```

Sources: [get_model/config/fetal_region.yaml:21-35]()

## Machine Configuration System

### Environment-Specific Settings

Machine configurations abstract environment-specific paths and hardware settings, enabling portable experiments across different computing environments:

```yaml
# machine/pc.yaml structure
data_path: "/home/xf2217/Projects/get_data/"     # Data storage root
codebase: "/home/xf2217/Projects/get_model/"     # Code repository path  
output_dir: "/home/xf2217/output"                # Results output directory
num_devices: 1                                   # GPU/TPU device count
num_workers: 2                                   # DataLoader workers
batch_size: 8                                    # Training batch size
```

### Machine Configuration Integration

```mermaid
flowchart TD
    MC["Machine Config"] --> DP["data_path"]
    MC --> CB["codebase"] 
    MC --> OD["output_dir"]
    MC --> HD["hardware settings"]
    
    DP --> DM["DataModule.setup()"]
    CB --> IS["import system paths"]
    OD --> CK["checkpoint saving"]
    OD --> LG["logging outputs"]
    
    HD --> ND["num_devices"]
    HD --> NW["num_workers"] 
    HD --> BS["batch_size"]
    
    ND --> TR["Trainer(devices=...)"]
    NW --> DL["DataLoader(num_workers=...)"]
    BS --> DL
```

Sources: [get_model/config/machine/pc.yaml:1-6]()

## Task and Finetune Configuration

### Task-Specific Parameters

The task configuration section controls inference behavior and evaluation settings:

```yaml
task:
  layer_names: []                                    # Layers for analysis
  test_mode: "inference"                            # Evaluation mode
  gene_list: /path/to/genes_in_Q1.txt              # Target gene list

finetune:
  pretrain_checkpoint: false                        # Use pretrained weights
  strict: true                                      # Strict checkpoint loading
  use_lora: false                                   # LoRA adaptation
  checkpoint: "/path/to/checkpoint-best.pth"        # Model checkpoint path
  patterns_to_freeze: []                            # Parameter freezing patterns
```

### Configuration Integration with Training Pipeline

```mermaid
graph TB
    subgraph "Config Resolution"
        YC["YAML Configs"] --> HC["Hydra Compose"]
        HC --> DC["DictConfig"]
    end
    
    subgraph "System Initialization"
        DC --> DMI["DataModule.__init__(cfg.dataset)"]
        DC --> LMI["LitModel.__init__(cfg.model)"]
        DC --> TRI["Trainer(**cfg.training)"]
    end
    
    subgraph "Runtime Integration"
        DMI --> DL["DataLoader creation"]
        LMI --> MF["Model forward()"]
        TRI --> TL["Training loop"]
        
        DL --> MF
        MF --> TL
    end
    
    subgraph "Checkpoint Management"
        TRI --> CP["Checkpoint callbacks"]
        DC --> CP
        CP --> CS["Checkpoint saving"]
    end
```

Sources: [get_model/config/fetal_region.yaml:41-55]()

## Runtime Configuration Override

The configuration system supports runtime parameter modification through Hydra's command-line override syntax, enabling parameter sweeps and experiment variations without modifying configuration files.

### Common Override Patterns

| Override Type | Syntax Example | Purpose |
|---------------|----------------|---------|
| **Parameter Override** | `+dataset.batch_size=16` | Modify existing parameters |
| **Config Addition** | `+new_param=value` | Add new parameters |
| **Nested Override** | `model.hidden_size=512` | Modify nested configurations |
| **List Override** | `optimizer.opt_betas=[0.95,0.999]` | Override list values |
| **Config Switching** | `machine=gpu_cluster` | Switch configuration groups |

This system enables flexible experimentation while maintaining configuration reproducibility and version control through declarative YAML specifications.

Sources: [get_model/config/fetal_region.yaml:37-48]()

---
# Training CellFM

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [figures/model.png](figures/model.png)
- [readme.md](readme.md)
- [scheduler_sc100m.sh](scheduler_sc100m.sh)
- [worker_sc100m.sh](worker_sc100m.sh)

</details>



This document covers the training infrastructure and procedures for CellFM models, including both single-device and distributed training scenarios. It explains the training scripts, configuration systems, and distributed architecture used to train CellFM on large-scale single-cell datasets.

For information about the data preprocessing pipeline required before training, see [Data Processing](#3). For details about the model architecture being trained, see [Core Architecture](#2). For specific downstream applications and fine-tuning tutorials, see [Applications and Tutorials](#6).

## Training Overview

CellFM supports two primary training modes: single-device training for smaller datasets and distributed training for large-scale foundation model training. The training system is built on the MindSpore framework and supports both full parameter training and efficient LoRA-based fine-tuning.

### Training Entry Points

| Training Mode | Script | Purpose |
|---------------|--------|---------|
| Single Device | `train.py` | Fine-tuning and small-scale training |
| Distributed | `1B_train.py` | Large-scale foundation model training |
| Node-level | `1node_train.sh` | Multi-device training within single node |

### Training Script Parameters

The main training parameters across all training modes include:

- `--data`: Dataset name (must be in workspace/datasets)
- `--batch`: Batch size per device
- `--epoch`: Number of training epochs
- `--load_pretrain`: Load pre-trained CellFM weights
- `--fp16`: Enable half-precision training
- `--lora`: LoRA rank for efficient fine-tuning
- `--workpath`: Absolute path to workspace directory
- `--dist`: Enable distributed training mode

Sources: [readme.md:49-62]()

## Single Device Training Architecture

```mermaid
flowchart TD
    A["User Command"] --> B["train.py"]
    B --> C["Config Loading"]
    C --> D["Data Pipeline"]
    D --> E["SCrna.create_dataset()"]
    
    F["Model Initialization"] --> G["CellFM Model"]
    G --> H["Load Pretrained Weights"]
    
    I["Training Loop"] --> J["Forward Pass"]
    J --> K["Loss Calculation"]
    K --> L["Backward Pass"]
    L --> M["Parameter Update"]
    M --> I
    
    N["LoRA Config"] --> O["LoRA Adapter"]
    O --> G
    
    B --> F
    E --> I
    
    P["MindSpore Context"] --> B
    Q["Device Configuration"] --> P
```

The single-device training pipeline initializes the MindSpore context, loads the dataset using the `SCrna` class, constructs the CellFM model, and executes the training loop with optional LoRA adaptation.

Sources: [readme.md:49-53]()

## Distributed Training Architecture

```mermaid
flowchart TD
    subgraph "Scheduler Node"
        A["scheduler_sc100m.sh"] --> B["MS_ROLE=MS_SCHED"]
        B --> C["1B_train.py --dist"]
        C --> D["Scheduler Process"]
    end
    
    subgraph "Worker Nodes"
        E["worker_sc100m.sh"] --> F["MS_ROLE=MS_WORKER"]
        F --> G["1B_train.py --dist"]
        G --> H["Worker Process 1"]
        G --> I["Worker Process 2"]
        G --> J["Worker Process N"]
    end
    
    subgraph "Communication Layer"
        K["HCCL Communication"]
        L["MS_WORKER_NUM=32"]
        M["MS_SCHED_HOST"]
        N["MS_SCHED_PORT=8448"]
    end
    
    subgraph "Training Coordination"
        O["Parameter Synchronization"]
        P["Gradient Aggregation"]
        Q["Data Sharding"]
    end
    
    D --> K
    H --> K
    I --> K
    J --> K
    
    K --> O
    K --> P
    K --> Q
    
    L --> F
    M --> F
    N --> F
```

The distributed training system uses a scheduler-worker pattern where the scheduler coordinates training and workers handle parallel computation. The `HCCL` (Huawei Collective Communication Library) manages inter-process communication.

Sources: [scheduler_sc100m.sh:32-47](), [worker_sc100m.sh:32-42]()

## Training Configuration System

```mermaid
flowchart LR
    subgraph "Environment Variables"
        A["MS_WORKER_NUM"]
        B["MS_SCHED_HOST"]
        C["MS_SCHED_PORT"]
        D["MS_ROLE"]
        E["MS_NODE_ID"]
    end
    
    subgraph "Training Parameters"
        F["batch_size"]
        G["num_epochs"]
        H["learning_rate"]
        I["data_path"]
    end
    
    subgraph "Model Configuration"
        J["Config Class"]
        K["Config_80M Class"]
        L["LoRA Configuration"]
    end
    
    subgraph "MindSpore Settings"
        M["MS_ENABLE_FORMAT_MODE"]
        N["MS_HCCL_CM_INIT"]
        O["HCCL_DETERMINISTIC"]
    end
    
    A --> D
    B --> D
    C --> D
    
    F --> J
    G --> J
    H --> J
    
    J --> L
    K --> L
    
    M --> O
    N --> O
```

The training system uses multiple configuration layers: environment variables for distributed coordination, training parameters for model behavior, and MindSpore-specific settings for framework operation.

### Distributed Training Environment Setup

| Variable | Purpose | Value |
|----------|---------|--------|
| `MS_WORKER_NUM` | Total worker processes | 32 |
| `MS_SCHED_HOST` | Scheduler IP address | 61.47.2.{ip} |
| `MS_SCHED_PORT` | Communication port | 8448 |
| `MS_ROLE` | Process role | MS_SCHED/MS_WORKER |
| `HCCL_DETERMINISTIC` | Deterministic training | 1 |

Sources: [scheduler_sc100m.sh:33-36](), [worker_sc100m.sh:32-35]()

## Training Pipeline Flow

```mermaid
sequenceDiagram
    participant U as "User"
    participant S as "Scheduler Process"
    participant W as "Worker Processes"
    participant D as "Data Pipeline"
    participant M as "CellFM Model"
    
    U->>S: Execute scheduler_sc100m.sh
    S->>W: Initialize worker processes
    S->>D: Setup data sharding
    
    loop Training Epochs
        D->>W: Distribute batches
        W->>M: Forward pass
        M->>W: Compute loss
        W->>W: Backward pass
        W->>S: Gradient aggregation
        S->>W: Parameter update
    end
    
    S->>U: Training completion
```

The training pipeline coordinates data distribution, model computation, and parameter synchronization across multiple processes using MindSpore's distributed training framework.

### Process Coordination

The distributed training scripts manage process lifecycle through several phases:

1. **Initialization**: `scheduler_sc100m.sh` sets up the scheduler and spawns worker processes
2. **Communication Setup**: Environment variables configure HCCL communication
3. **Training Execution**: `1B_train.py` handles the actual model training with distributed data loading
4. **Synchronization**: Workers coordinate gradients and parameters through the scheduler

The `device$((start/8+1))` directory structure organizes processes by device groups, with each group handling 8 worker processes.

Sources: [scheduler_sc100m.sh:16-47](), [worker_sc100m.sh:16-42]()

## Training Modes and Use Cases

| Training Mode | Dataset Size | Use Case | Script |
|---------------|--------------|----------|--------|
| Single Device | < 1M cells | Fine-tuning, experimentation | `train.py` |
| Single Node | 1-10M cells | Medium-scale training | `1node_train.sh` |
| Multi-Node | 10M+ cells | Foundation model training | `scheduler_sc100m.sh` + `worker_sc100m.sh` |

The training system scales from single-device fine-tuning to distributed foundation model training on datasets containing 100+ million cells, using the same core `CellFM` architecture with different parallelization strategies.

Sources: [readme.md:49-69]()

---
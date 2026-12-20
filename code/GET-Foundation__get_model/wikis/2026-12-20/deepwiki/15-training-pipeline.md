# Training Pipeline

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/config/config.py](get_model/config/config.py)
- [get_model/run.py](get_model/run.py)
- [get_model/run_mpra.py](get_model/run_mpra.py)
- [get_model/run_region.py](get_model/run_region.py)
- [get_model/utils.py](get_model/utils.py)

</details>



This document covers the GET model's training pipeline implementation, including PyTorch Lightning integration, data loading, optimization strategies, and specialized training modes. The training system supports both standard training and advanced scenarios like LoRA fine-tuning, perturbation analysis, and model interpretation.

For information about the dataset system that feeds into this pipeline, see [Dataset System](#3). For details about model architecture components, see [Model System](#4). For configuration management, see [Configuration System](#6).

## Overview

The GET training pipeline is built on PyTorch Lightning and provides a unified framework for training, validation, and inference across different model variants and tasks. The system supports multiple training modes including pretraining, fine-tuning, region-based training, and specialized analysis tasks.

## Core Training Components

### LitModel Architecture

The `LitModel` class serves as the main PyTorch Lightning module that orchestrates training, validation, and prediction steps across all GET model variants.

```mermaid
graph TB
    subgraph "LitModel Core"
        LM["`LitModel`<br/>get_model.run:103"]
        GM["`get_model()`<br/>get_model.run:115"]
        SS["`_shared_step()`<br/>get_model.run:210"]
        CO["`configure_optimizers()`<br/>get_model.run:477"]
    end
    
    subgraph "Training Steps"
        TS["`training_step()`<br/>get_model.run:226"]
        VS["`validation_step()`<br/>get_model.run:236"]
        PS["`predict_step()`<br/>get_model.run:284"]
        IS["`interpret_step()`<br/>get_model.run:351"]
    end
    
    subgraph "Model Management"
        LC["`load_checkpoint()`<br/>get_model.utils:147"]
        LS["`load_state_dict()`<br/>get_model.utils:223"]
        FL["`freeze_layers()`<br/>get_model.utils:204"]
    end
    
    LM --> GM
    LM --> SS
    LM --> CO
    
    SS --> TS
    SS --> VS
    SS --> PS
    
    PS --> IS
    
    GM --> LC
    GM --> LS
    GM --> FL
```

The `LitModel` handles checkpoint loading, LoRA adaptation, layer freezing, and provides specialized prediction modes including perturbation analysis and model interpretation.

Sources: [get_model/run.py:103-538]()

### DataModule System

The data loading system uses PyTorch Lightning's `DataModule` pattern with specialized implementations for different data types and training scenarios.

```mermaid
graph TB
    subgraph "Base DataModule"
        GDM["`GETDataModule`<br/>get_model.run:566"]
        SBD["`_shared_build_dataset()`<br/>get_model.run:571"]
        BTD["`build_training_dataset()`<br/>get_model.run:599"]
        BID["`build_inference_dataset()`<br/>get_model.run:611"]
    end
    
    subgraph "Region DataModules"
        RDM["`RegionDataModule`<br/>get_model.run_region:39"]
        RZDM["`RegionZarrDataModule`<br/>get_model.run_region:403"]
        MPR["`MPRADataModule`<br/>get_model.run_mpra:21"]
    end
    
    subgraph "Dataset Types"
        PTD["`PretrainDataset`"]
        IDS["`InferenceDataset`"]
        PID["`PerturbationInferenceDataset`"]
        RDS["`RegionDataset`"]
        RMD["`RegionMotifDataset`"]
    end
    
    GDM --> SBD
    SBD --> BTD
    SBD --> BID
    
    BTD --> PTD
    BID --> IDS
    BID --> PID
    
    RDM --> RDS
    RZDM --> RMD
    MPR --> RDS
```

Each DataModule handles dataset configuration, data loading, and provides appropriate collation functions for different training modes.

Sources: [get_model/run.py:566-734](), [get_model/run_region.py:39-439](), [get_model/run_mpra.py:21-44]()

## Training Loop Implementation

### Shared Training Step

The core training logic is implemented in the `_shared_step` method that handles forward pass, loss computation, and metric logging across all training phases.

| Component | Responsibility | Implementation |
|-----------|---------------|----------------|
| `model.get_input()` | Input preprocessing | Extracts model inputs from batch |
| `self(input)` | Forward pass | Calls model forward method |
| `model.before_loss()` | Pre-loss processing | Formats predictions and observations |
| `self.loss()` | Loss computation | Computes task-specific losses |
| `model.after_loss()` | Post-loss processing | Handles multi-task loss aggregation |

```mermaid
sequenceDiagram
    participant TS as "training_step"
    participant SS as "_shared_step"
    participant M as "Model"
    participant L as "Loss"
    participant Met as "Metrics"
    
    TS->>SS: batch, batch_idx, stage="train"
    SS->>M: get_input(batch)
    M-->>SS: preprocessed_input
    SS->>SS: forward(preprocessed_input)
    SS->>M: before_loss(output, batch)
    M-->>SS: pred, obs
    SS->>L: loss(pred, obs)
    L-->>SS: computed_loss
    SS->>M: after_loss(computed_loss)
    M-->>SS: final_loss
    SS-->>TS: loss, pred, obs
```

Sources: [get_model/run.py:210-224]()

### Optimization Strategy

The training pipeline implements sophisticated optimization with layer-wise learning rate decay, cosine scheduling, and gradient clipping.

```mermaid
graph LR
    subgraph "Optimizer Configuration"
        CO["`configure_optimizers()`<br/>get_model.run:477"]
        LDA["`LayerDecayValueAssigner`<br/>get_model.optim"]
        OPT["`create_optimizer()`<br/>get_model.optim"]
        CS["`cosine_scheduler()`<br/>get_model.utils:314"]
    end
    
    subgraph "Learning Rate Management"
        LRS["`LambdaLR`<br/>torch.optim.lr_scheduler"]
        WU["Warmup Phase"]
        CD["Cosine Decay"]
    end
    
    CO --> LDA
    CO --> OPT
    CO --> CS
    
    CS --> WU
    CS --> CD
    LRS --> WU
    LRS --> CD
```

The system supports:
- **Layer-wise decay**: Different learning rates for different model layers
- **Cosine annealing**: Smooth learning rate decay with warmup
- **Weight decay**: Configurable weight decay with skip lists for specific parameters
- **Gradient clipping**: Optional gradient norm clipping

Sources: [get_model/run.py:477-537](), [get_model/utils.py:314-345]()

## Specialized Training Modes

### LoRA Fine-tuning

The pipeline supports Low-Rank Adaptation (LoRA) for efficient fine-tuning with minimal parameter updates.

```mermaid
graph TB
    subgraph "LoRA Integration"
        CK["`checkpoint loading`"]
        LC["`lora_config`<br/>get_model.run:127-134"]
        AL["`add_lora_by_name()`<br/>minlora.model"]
        LS["`load_state_dict()`"]
    end
    
    subgraph "LoRA Configuration"
        LL["`Linear layers`<br/>rank=8"]
        CL["`Conv2d layers`<br/>rank=4"]
        LWL["`layers_with_lora`<br/>config pattern"]
    end
    
    subgraph "Training Stages"
        FIT["fit stage"]
        VAL["validate stage"]
        PRED["predict stage"]
    end
    
    CK --> LC
    LC --> AL
    AL --> LS
    
    LC --> LL
    LC --> CL
    LC --> LWL
    
    LS --> FIT
    LS --> VAL
    LS --> PRED
```

The LoRA system handles different parameter loading strategies based on training stage and checkpoint contents.

Sources: [get_model/run.py:127-200]()

### Interpretation and Perturbation

The pipeline provides specialized modes for model interpretation and perturbation analysis.

| Mode | Purpose | Key Methods |
|------|---------|-------------|
| `interpret` | Generate gradients and embeddings | `interpret_step()` |
| `perturb` | Compare wild-type vs. mutant predictions | `perturb_step()` |
| `perturb_interpret` | Combined perturbation and interpretation | `perturb_interpret_step()` |

```mermaid
graph TB
    subgraph "Interpretation Pipeline"
        IS["`interpret_step()`<br/>get_model.run:351"]
        CH["`capture_target_tensor()`<br/>hook function"]
        JC["`jacobian computation`"]
        RH["`hook removal`"]
    end
    
    subgraph "Perturbation Pipeline"
        PS["`perturb_step()`<br/>get_model.run:305"]
        WT["Wild-type batch"]
        MUT["Mutant batch"]
        COMP["Prediction comparison"]
    end
    
    subgraph "Data Accumulation"
        AR["`accumulated_results`<br/>get_model.run:113"]
        SRS["`_save_accumulated_results()`<br/>get_model.run:436"]
        RZ["`recursive_save_to_zarr()`<br/>get_model.utils:281"]
    end
    
    IS --> CH
    CH --> JC
    JC --> RH
    
    PS --> WT
    PS --> MUT
    MUT --> COMP
    
    IS --> AR
    PS --> AR
    AR --> SRS
    SRS --> RZ
```

Sources: [get_model/run.py:284-475]()

## Training Orchestration

### Trainer Setup

The training infrastructure is configured through the `setup_trainer` function which handles device configuration, logging, checkpointing, and mixed precision.

```mermaid
graph TB
    subgraph "Trainer Configuration"
        ST["`setup_trainer()`<br/>get_model.utils:41"]
        DEV["Device/Strategy Selection"]
        LOG["Logger Setup"]
        CB["Callback Configuration"]
    end
    
    subgraph "Logging System"
        WL["`WandbLogger`<br/>get_model.utils:29"]
        CL["`CSVLogger`"]
        LR["`LearningRateMonitor`"]
    end
    
    subgraph "Checkpointing"
        MC["`ModelCheckpoint`"]
        REG["Regular checkpoints"]
        LAST["Last checkpoint"]
        BEST["Best checkpoint"]
    end
    
    subgraph "Training Execution"
        RS["`run_shared()`<br/>get_model.run:736"]
        FIT["trainer.fit()"]
        VAL["trainer.validate()"]
        PRED["trainer.predict()"]
    end
    
    ST --> DEV
    ST --> LOG
    ST --> CB
    
    LOG --> WL
    LOG --> CL
    LOG --> LR
    
    CB --> MC
    MC --> REG
    MC --> LAST
    MC --> BEST
    
    ST --> RS
    RS --> FIT
    RS --> VAL
    RS --> PRED
```

The trainer supports:
- **Multi-GPU training**: DDP strategy for distributed training
- **Mixed precision**: FP16 training with configurable precision
- **Flexible checkpointing**: Configurable checkpoint saving strategies
- **Comprehensive logging**: W&B and CSV logging with hyperparameter tracking

Sources: [get_model/utils.py:41-122](), [get_model/run.py:736-758]()

### Run Functions

The pipeline provides specialized run functions for different training scenarios:

| Function | Purpose | Target Use Case |
|----------|---------|-----------------|
| `run()` | Standard GET training | Pretraining and fine-tuning |
| `run_region()` | Region-based training | Region-level prediction tasks |
| `run_zarr()` | Zarr-based region training | Large-scale region datasets |
| `run_downstream()` | Downstream task evaluation | Task-specific evaluation |

```mermaid
graph LR
    subgraph "Entry Points"
        R["`run()`<br/>get_model.run:751"]
        RR["`run_region()`<br/>get_model.run_region:423"]
        RZ["`run_zarr()`<br/>get_model.run_region:432"]
        RD["`run_downstream()`<br/>get_model.run:760"]
    end
    
    subgraph "Model Types"
        LM["`LitModel`"]
        RLM["`RegionLitModel`"]
    end
    
    subgraph "DataModule Types"
        GDM["`GETDataModule`"]
        RDM["`RegionDataModule`"]
        RZDM["`RegionZarrDataModule`"]
    end
    
    R --> LM
    R --> GDM
    
    RR --> RLM
    RR --> RDM
    
    RZ --> RLM
    RZ --> RZDM
    
    RD --> LM
    RD --> GDM
```

Each run function instantiates appropriate model and data module combinations and delegates to the shared training orchestration.

Sources: [get_model/run.py:751-772](), [get_model/run_region.py:423-439]()

---
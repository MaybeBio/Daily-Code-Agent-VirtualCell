# Training System

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Heimdall/trainer.py](Heimdall/trainer.py)

</details>



The Heimdall training system is an orchestration layer designed to handle multi-task learning on large-scale single-cell datasets. It leverages the `HeimdallTrainer` class to manage the training lifecycle, integrating PyTorch-based optimization with the `accelerate` library for distributed execution, `wandb` for experiment tracking, and custom loss/metric pipelines tailored for genomic data.

## System Overview

The training infrastructure bridges the gap between raw data representations and model predictions. It manages gradient accumulation, learning rate scheduling, and periodic evaluation across multiple tasks (e.g., cell type annotation, gene expression prediction, and spatial neighbor analysis).

### Training Orchestration Flow

The following diagram illustrates how `HeimdallTrainer` coordinates the various components of the training system:

**Heimdall Training Lifecycle**
```mermaid
graph TD
    subgraph "Orchestration Space (HeimdallTrainer)"
        HT["HeimdallTrainer [Heimdall/trainer.py]"]
        LOOP["fit_model() Loop"]
        EPOCH["train_epoch()"]
        VAL["validate_model()"]
    end

    subgraph "Data & Model Space"
        DS["Dataset/Dataloader [Heimdall/datasets.py]"]
        MDL["HeimdallModel [Heimdall/models.py]"]
        PC["PrecomputationContext [Heimdall/cell_representations.py]"]
    end

    subgraph "Optimization & Evaluation"
        LOSS["Loss Functions [Heimdall/losses.py]"]
        MET["Metric Pipeline [Heimdall/trainer.py]"]
        OPT["Optimizer/Scheduler [torch.optim]"]
    end

    HT --> LOOP
    LOOP --> EPOCH
    LOOP --> VAL
    EPOCH --> DS
    EPOCH --> MDL
    EPOCH --> LOSS
    EPOCH --> OPT
    VAL --> MET
    DS -.-> PC
```
Sources: [Heimdall/trainer.py:46-127](), [Heimdall/trainer.py:255-320](), [Heimdall/trainer.py:341-404]()

## Key Components

### HeimdallTrainer: The Training Loop
The `HeimdallTrainer` is the central class responsible for the training lifecycle. It handles:
*   **Initialization**: Wrapping models and optimizers with `accelerate.Accelerator` for multi-GPU support [Heimdall/trainer.py:115-124]().
*   **Training Execution**: The `fit_model` method executes the main loop, managing early stopping and epoch-based progress [Heimdall/trainer.py:255-320]().
*   **Gradient Management**: Support for gradient accumulation (`accumulate_grad_batches`) and clipping (`grad_norm_clip`) [Heimdall/trainer.py:355-365]().
*   **Checkpointing**: Milestone-based saving of model weights and trainer state [Heimdall/trainer.py:756-788]().

For details, see [HeimdallTrainer: Training Loop and Lifecycle](#5.1).

### Loss Functions and Metrics
Heimdall implements a flexible loss system to handle diverse biological tasks. This includes:
*   **Task-Specific Losses**: Support for `MaskedBCEWithLogitsLoss` for multi-label tasks, `FlattenCrossEntropyLoss` for sequence-level tasks (like MLM), and `CrossEntropyFocalLoss` for imbalanced cell type distributions [Heimdall/losses.py:1-120]().
*   **Multi-Task Optimization**: Aggregating losses from multiple heads using task-specific weights [Heimdall/trainer.py:421-455]().
*   **Evaluation Metrics**: Automated calculation of Accuracy, F1-Score, Precision, Recall, and R2-Score using `torchmetrics` [Heimdall/trainer.py:18-26](), [Heimdall/trainer.py:537-590]().

For details, see [Loss Functions and Metrics](#5.2).

## Training Execution Logic

The trainer maps high-level configuration parameters to concrete code entities during the setup phase.

**Code Entity Mapping: Configuration to Implementation**
```mermaid
graph LR
    subgraph "Config Space (Hydra)"
        C_OPT["trainer.optimizer"]
        C_SCHED["trainer.scheduler"]
        C_LOSS["tasks.loss_config"]
    end

    subgraph "Code Entity Space"
        F_OPT["_initialize_optimizer() [Heimdall/trainer.py]"]
        F_SCHED["_initialize_lr_scheduler() [Heimdall/trainer.py]"]
        F_LOSS["instantiate_loss_functions_from_config() [Heimdall/trainer.py]"]
        CLASS_LOSS["Heimdall.losses.MaskedBCEWithLogitsLoss"]
    end

    C_OPT --> F_OPT
    C_SCHED --> F_SCHED
    C_LOSS --> F_LOSS
    F_LOSS --> CLASS_LOSS
```
Sources: [Heimdall/trainer.py:100-112](), [Heimdall/trainer.py:656-695](), [Heimdall/losses.py:10-25]()

### Precomputation and Efficiency
To accelerate training, especially with large-scale frozen gene embeddings (Fg), the system utilizes a `PrecomputationContext`. This allows the trainer to cache intermediate embeddings to disk, significantly reducing the computational overhead during subsequent epochs [Heimdall/trainer.py:209-225]().

### UMAP and Visualization
During evaluation, the trainer can optionally generate UMAP visualizations of the latent cell embeddings. This is managed via the `save_umap` utility, which projects high-dimensional model outputs into 2D space for biological interpretation [Heimdall/trainer.py:40-41](), [Heimdall/trainer.py:592-620]().

## Child Pages
*   **[HeimdallTrainer: Training Loop and Lifecycle](#5.1)**: Deep dive into the `fit`, `train_epoch`, and `validate_model` methods, and the checkpointing system.
*   **[Loss Functions and Metrics](#5.2)**: Detailed breakdown of custom loss implementations and the `torchmetrics` pipeline.

Sources: [Heimdall/trainer.py:46-97](), [Heimdall/trainer.py:255-320](), [Heimdall/losses.py:1-50]()

---
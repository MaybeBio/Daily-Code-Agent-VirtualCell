# HeimdallTrainer: Training Loop and Lifecycle

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
- [Heimdall/trainer.py](Heimdall/trainer.py)
- [LICENSE](LICENSE)
- [requirements.txt](requirements.txt)
- [tests/test_model.py](tests/test_model.py)
- [train.py](train.py)

</details>



The `HeimdallTrainer` class is the central orchestrator for the Heimdall training ecosystem. It manages the transition of data through the model, handles distributed execution via the `accelerate` library, implements optimization logic, and manages the lifecycle of an experiment from initialization to final evaluation.

## Trainer Initialization and Setup

The trainer is initialized via the `setup_trainer` factory function, which composes the model and data representation before instantiating `HeimdallTrainer` [Heimdall/trainer.py:46-49](). During initialization, the trainer wraps the model, optimizer, and learning rate scheduler using `accelerator.prepare()` to ensure compatibility with multi-GPU or mixed-precision environments [Heimdall/trainer.py:115-123]().

### Configuration Mapping
The trainer exposes several properties to access specific sub-configs from the global Hydra configuration:
*   `model_cfg`: Parameters for the encoder backbone and heads [Heimdall/trainer.py:133-134]().
*   `dataset_cfg`: Data loading and preprocessing settings [Heimdall/trainer.py:137-138]().
*   `optimizer_cfg` / `scheduler_cfg`: Optimization hyperparameters [Heimdall/trainer.py:145-150]().

### Component Association Diagram
This diagram illustrates how the `HeimdallTrainer` links high-level training concepts to specific code entities.

| Training Concept | Code Entity | File |
| :--- | :--- | :--- |
| **Orchestrator** | `HeimdallTrainer` | [Heimdall/trainer.py:46]() |
| **Distributed Backend** | `accelerate.Accelerator` | [Heimdall/trainer.py:15]() |
| **Data Source** | `CellRepresentation` | [Heimdall/cell_representations.py:16]() |
| **Model Wrapper** | `HeimdallModel` | [Heimdall/models.py:34]() |
| **Logging** | `wandb` | [Heimdall/trainer.py:32]() |

```mermaid
graph TD
    Trainer["HeimdallTrainer"] --> Accel["accelerate.Accelerator"]
    Trainer --> Model["HeimdallModel (setup_model)"]
    Trainer --> Data["CellRepresentation (setup_data)"]
    
    subgraph Optimization
        Trainer --> Opt["torch.optim.Optimizer"]
        Trainer --> Sch["LRScheduler (get_scheduler)"]
    end
    
    subgraph Lifecycle
        Trainer --> Fit["fit()"]
        Fit --> Epoch["train_epoch()"]
        Epoch --> Val["validate_model()"]
    end
```
**Sources:** [Heimdall/trainer.py:46-123](), [train.py:8-10]()

---

## The Training Lifecycle: `fit()` and `fit_model()`

The entry point for training is the `fit()` method, which is called by the main script [train.py:10](). This method manages the overall flow: training the model, running final evaluations, and optionally generating UMAP visualizations.

### Execution Flow
1.  **`fit_model()`**: Executes the main training loop across specified epochs [Heimdall/trainer.py:46-123]().
2.  **Validation/Test**: After training, the trainer re-evaluates the "best" checkpoint on validation and test sets [Heimdall/trainer.py:46-123]().
3.  **UMAP Generation**: If `skip_umaps` is False, the trainer computes embeddings for the full dataset and saves UMAP plots [Heimdall/trainer.py:91]().

### Training Loop Logic (`train_epoch`)
Each epoch consists of iterating through the `dataloader_train`. The trainer implements:
*   **Gradient Accumulation**: Controlled by `accumulate_grad_batches`, allowing for effectively larger batch sizes on limited hardware [Heimdall/trainer.py:89]().
*   **Gradient Clipping**: Prevents exploding gradients using `grad_norm_clip` [Heimdall/trainer.py:90]().
*   **Mixed Precision**: Leverages `accelerate` for `fp16` or `bf16` (required for Flash Attention) [Heimdall/trainer.py:164-170]().

**Sources:** [Heimdall/trainer.py:46-123](), [Heimdall/trainer.py:164-170](), [train.py:1-15]()

---

## Precomputation and Caching

Heimdall features a `PrecomputationContext` to optimize training by caching intermediate cell embeddings. This is particularly useful when training only prediction heads while keeping the encoder backbone frozen.

### PrecomputationContext Logic
When `save_precomputed` is enabled, the trainer runs a forward pass through the encoder and saves the resulting embeddings to disk. Subsequent runs can then use `get_precomputed` to skip the expensive encoder forward pass [Heimdall/trainer.py:209-220]().

```mermaid
sequenceDiagram
    participant T as HeimdallTrainer
    participant D as CellRepresentation
    participant M as HeimdallModel
    participant C as Cache (Disk)

    T->>D: Request Batch
    D->>T: Return Inputs
    alt get_precomputed == True
        T->>C: Load cached embeddings
        C-->>T: Return Latent Vector
    else save_precomputed == True
        T->>M: Forward Pass (Encoder)
        M-->>T: Return Latent Vector
        T->>C: Save Latent Vector
    end
    T->>M: Forward Pass (Heads)
```
**Sources:** [Heimdall/trainer.py:209-220](), [Heimdall/trainer.py:33-36]()

---

## Checkpointing and Early Stopping

Heimdall uses a milestone-based checkpointing system combined with early stopping to prevent overfitting.

### Milestone Checkpoints
The trainer saves checkpoints based on a set of `CHECKPOINT_KEYS`, ensuring that the model state, task configurations, and tokenization layers (`fg`, `fe`, `fc`) are preserved [Heimdall/trainer.py:47]().

### Early Stopping
*   **Metric Tracking**: The trainer monitors validation performance (e.g., loss or accuracy) for each task.
*   **Patience**: If the monitored metric does not improve for `early_stopping_patience` epochs, training is terminated early [Heimdall/trainer.py:59, 88]().
*   **Best Model Recovery**: The trainer tracks the `best_epoch` and ensures the model state from that epoch is used for final testing [Heimdall/trainer.py:107-109]().

**Sources:** [Heimdall/trainer.py:47-61](), [Heimdall/trainer.py:107-110]()

---

## Optimization and Scheduling

The trainer supports standard PyTorch optimizers and HuggingFace-style learning rate schedulers.

| Feature | Implementation | Source |
| :--- | :--- | :--- |
| **Optimizer** | Initialized via `_initialize_optimizer` from config | [Heimdall/trainer.py:100]() |
| **LR Scheduler** | Initialized via `_initialize_lr_scheduler` (e.g., linear, cosine) | [Heimdall/trainer.py:112]() |
| **Loss Functions** | Instantiated per-task from `scfm.tasks` config | [Heimdall/trainer.py:101]() |
| **Metrics** | Torchmetrics-based (Accuracy, F1, MSE, etc.) | [Heimdall/trainer.py:18-26]() |

**Sources:** [Heimdall/trainer.py:100-113](), [Heimdall/trainer.py:18-26]()

---
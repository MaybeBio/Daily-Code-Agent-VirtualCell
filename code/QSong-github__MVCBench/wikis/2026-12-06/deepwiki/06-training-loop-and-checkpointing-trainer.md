# Training Loop and Checkpointing (Trainer)

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [src/trainer.py](src/trainer.py)

</details>



The `Trainer` class serves as the central orchestration engine for the MVCBench training pipelines. It abstracts the complexities of handling different task types (single-modality vs. multimodal), loss computation, and model persistence, providing a unified interface for the training scripts `train_gene.py`, `train_image.py`, and `train_mvc.py`.

### Trainer Class Overview

The `Trainer` class is defined in [src/trainer.py:9-14](). It is initialized with a model, an optimizer, a target device (CPU/GPU), and a `task_type` string which dictates the internal data flow logic.

| Component | Description |
| :--- | :--- |
| `model` | The neural network instance (`VCModel` or `MVCModel`). |
| `optimizer` | The PyTorch optimizer (typically Adam) used for parameter updates. |
| `task_type` | Dispatches logic between `'gene'` (default, covers both Gene and Image tasks) and `'mvc'` (Multimodal Virtual Cell). |

**Sources:** [src/trainer.py:9-14]()

---

### Task-Specific Loss Computation

The core of the training logic resides in `_compute_loss()`, which handles the branching logic for different dataset structures and model architectures.

#### 1. Single-Modality Logic ('gene' or 'image')
When `task_type` is not `'mvc'`, the trainer expects data from a `BaseDataset` [src/trainer.py:72-82]().
- **Input Parsing**: Unpacks the batch tuple into `x1` (control), `x2` (target), and `drug` embeddings [src/trainer.py:74-77]().
- **Forward Pass**: Calls `self.model(x1, drug)` [src/trainer.py:81]().
- **Loss**: Calculates Mean Squared Error (MSE) between the predicted profile and the actual target profile `x2` [src/trainer.py:82]().

#### 2. Multimodal Virtual Cell Logic ('mvc')
When `task_type == 'mvc'`, the trainer handles paired CellProfiler (CP) and Gene Expression (GE) data [src/trainer.py:55-70]().
- **Input Parsing**: Extracts a dictionary containing `control_cp`, `control_ge`, `drug`, `target_cp`, and `target_ge` [src/trainer.py:57-61]().
- **Forward Pass**: Calls the multimodal model with both control modalities and the drug embedding: `self.model(ctrl_cp, ctrl_ge, drug)` [src/trainer.py:66]().
- **Composite Loss**: Computes a combined loss by summing the MSE of both modalities: `MSE(pred_cp, tgt_cp) + MSE(pred_ge, tgt_ge)` [src/trainer.py:69]().

#### Data Flow and Dispatch
The following diagram illustrates how the `Trainer` routes data based on the `task_type`.

**Trainer Task Dispatch Flow**
```mermaid
graph TD
    subgraph "Input Space"
        B1["Batch (Tuple)"]
        B2["Batch (Dict)"]
    end

    subgraph "src/trainer.py"
        T["Trainer._compute_loss()"]
        M1["VCModel Forward"]
        M2["MVCModel Forward"]
        L1["MSE Loss"]
        L2["Composite MSE Loss"]
    end

    B1 -->|task_type='gene'| T
    B2 -->|task_type='mvc'| T
    
    T -->|Unpack Tuple| M1
    T -->|Unpack Dict| M2
    
    M1 --> L1
    M2 --> L2
```
**Sources:** [src/trainer.py:53-83]()

---

### Training and Evaluation Loops

The `Trainer` implements standard epoch-level management for training and validation.

#### train_epoch()
Iterates through the `DataLoader`, performs backpropagation, and updates weights.
- **Batch Validation**: Skips batches with a size of 1 to avoid batch normalization issues [src/trainer.py:24]().
- **Optimization**: Executes `loss.backward()` and `self.optimizer.step()` [src/trainer.py:26-27]().
- **Loss Tracking**: Aggregates the total loss weighted by batch size to return the mean epoch loss [src/trainer.py:29-32]().

#### evaluate()
Calculates loss on a validation or test set without gradient updates.
- **Mode**: Sets the model to `eval()` mode [src/trainer.py:35]().
- **Context**: Wraps execution in `torch.no_grad()` to save memory and computation [src/trainer.py:42]().

**Sources:** [src/trainer.py:16-32](), [src/trainer.py:34-51]()

---

### Checkpointing and Best-Model Selection

The `Trainer` provides a simple utility for persisting the model state.

- **save_checkpoint()**: Uses `torch.save` to serialize the entire model object to a specified path [src/trainer.py:90-91]().

In the main training scripts (e.g., `train_gene.py`), this is used in a best-model selection pattern:
1. After each epoch, `evaluate()` is called on the validation set.
2. If the current validation loss is the lowest seen so far, `save_checkpoint()` is triggered.
3. After all epochs, the best model is reloaded for the final evaluation on the test set.

**Training Script Interaction**
```mermaid
graph LR
    subgraph "Script Space"
        SG["train_gene.py"]
        SI["train_image.py"]
        SM["train_mvc.py"]
    end

    subgraph "Code Entity: Trainer"
        TE["train_epoch()"]
        EV["evaluate()"]
        SC["save_checkpoint()"]
    end

    SG & SI & SM --> TE
    TE --> EV
    EV -->|If Best Loss| SC
```
**Sources:** [src/trainer.py:90-91]()

---

### Batch Size Utility
Because the batch structure differs between tasks, the helper method `_get_batch_size()` ensures correct loss normalization by checking the first dimension of the modality-specific tensor (either the first element of the tuple or the `control_cp` key in the dictionary) [src/trainer.py:84-89]().

**Sources:** [src/trainer.py:84-89]()

---
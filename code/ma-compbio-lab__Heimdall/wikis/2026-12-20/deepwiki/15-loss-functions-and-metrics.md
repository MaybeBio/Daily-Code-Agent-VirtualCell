# Loss Functions and Metrics

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Heimdall/losses.py](Heimdall/losses.py)
- [sweeps/base_sweep.yaml](sweeps/base_sweep.yaml)

</details>



This page details the implementation of custom loss functions and the metric evaluation pipeline in Heimdall. The system is designed to handle multi-task learning, sparse single-cell data (often containing `NaN` values), and sequence-level vs. cell-level predictions.

## Custom Loss Functions

Heimdall provides specialized loss classes to handle common scenarios in single-cell genomics, such as multi-label binary classification with missing values and sequence-level cross-entropy for Masked Language Modeling (MLM).

### Masked Loss Handling
The `MaskedLossMixin` is used to create loss functions that automatically ignore `NaN` values in the target tensor. This is critical for multi-task datasets where a single cell may have labels for some tasks but not others.

*   **Implementation**: It overrides the `forward` method to identify `NaN` entries, creates a mask, sets those targets to `0` temporarily to avoid numerical errors, and then applies a custom reduction that only considers unmasked entries [Heimdall/losses.py:6-38]().
*   **MaskedBCEWithLogitsLoss**: A concrete implementation combining `MaskedLossMixin` with PyTorch's `BCEWithLogitsLoss` [Heimdall/losses.py:40-42]().

### Flattening Losses
For sequence-based tasks (like MLM or per-gene prediction), the logits and labels often have extra dimensions (e.g., `[batch, sequence_length, classes]`). The `FlattenMixin` automatically reshapes these tensors into a 2D format (`[batch * sequence_length, classes]`) before calculating the loss [Heimdall/losses.py:77-83]().

*   **FlattenCrossEntropyLoss**: Used primarily for gene-level classification tasks where the output is a sequence [Heimdall/losses.py:90-92]().

### Loss Class Hierarchy

The following diagram illustrates how Heimdall extends standard PyTorch loss functions.

**Loss Function Inheritance Structure**
```mermaid
graph TD
    subgraph "PyTorch Base"
        BCE["nn.BCEWithLogitsLoss"]
        CE["nn.CrossEntropyLoss"]
        MOD["nn.Module"]
    end

    subgraph "Heimdall Mixins"
        MLM["MaskedLossMixin"]
        FLM["FlattenMixin"]
    end

    subgraph "Heimdall Implementations"
        MBCE["MaskedBCEWithLogitsLoss"]
        FCE["FlattenCrossEntropyLoss"]
        CEF["CrossEntropyFocalLoss"]
    end

    MLM --> MBCE
    BCE --> MBCE
    
    FLM --> FCE
    CE --> FCE
    
    MOD --> CEF
```
Sources: [Heimdall/losses.py:6-92]()

---

## Metric Pipeline

Heimdall utilizes `torchmetrics` to provide a robust evaluation pipeline. Metrics are instantiated dynamically based on the task type defined in the configuration.

### Task-Specific Metrics
The metrics used depend on the biological task being performed:

| Task Type | Primary Metrics | Code Context |
| :--- | :--- | :--- |
| **Multiclass** | Accuracy, F1-Score, Macro-F1, MatthewsCorrCoef | CTA (Cell Type Annotation) |
| **Binary** | AUROC, AUPRC, Accuracy | Disease Risk, CCI |
| **Regression** | MSE, Pearson/Spearman Correlation | Expression Prediction |
| **MLM** | Perplexity, Accuracy | Geneformer-style Pretraining |

### Handling Confusion Matrices
For classification tasks, Heimdall tracks confusion matrices to allow for post-hoc analysis of model performance across specific cell types or classes. This is typically handled within the validation loop of the `HeimdallTrainer`.

---

## Data Flow: From Prediction to Loss

The following diagram bridges the gap between the model output (Logits) and the final scalar loss used for backpropagation, highlighting where masking and flattening occur.

**Prediction to Loss Data Flow**
```mermaid
graph LR
    subgraph "Model Output"
        Logits["Logits (Tensor)"]
        Targets["Labels (with NaNs)"]
    end

    subgraph "Heimdall Losses"
        direction TB
        F["FlattenMixin.forward()"]
        M["MaskedLossMixin.forward()"]
    end

    subgraph "Final Calculation"
        RL["Reduced Loss (Scalar)"]
    end

    Logits --> F
    Targets --> M
    F -- "Reshaped" --> M
    M -- "Filter NaNs" --> RL
```
Sources: [Heimdall/losses.py:32-37](), [Heimdall/losses.py:82-83]()

---

## Metric Configuration and Tracking

Metrics are tracked separately for training and validation phases. In the `base_sweep.yaml`, the `metric` block defines which calculated value is used to guide hyperparameter optimization.

*   **Metric Goal**: Most experiments target maximizing `valid_MatthewsCorrCoef` [sweeps/base_sweep.yaml:3-5]().
*   **Multi-Task Aggregation**: In multi-task scenarios, losses from different heads are combined (usually summed) before the backward pass, while metrics are reported per-task for granularity.

### Summary Table of Loss Classes

| Class | Base Class | Purpose |
| :--- | :--- | :--- |
| `MaskedBCEWithLogitsLoss` | `BCEWithLogitsLoss` | Multi-label classification where some labels are missing (`NaN`) [Heimdall/losses.py:40](). |
| `FlattenCrossEntropyLoss` | `CrossEntropyLoss` | Sequence-to-sequence classification (e.g., MLM) [Heimdall/losses.py:90](). |
| `CrossEntropyFocalLoss` | `nn.Module` | Handling class imbalance by down-weighting easy samples (Experimental) [Heimdall/losses.py:44](). |

Sources: [Heimdall/losses.py:1-92](), [sweeps/base_sweep.yaml:1-5]()

---
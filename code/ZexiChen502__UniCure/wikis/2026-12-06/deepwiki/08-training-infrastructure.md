# Training Infrastructure

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [loss.py](loss.py)
- [train.py](train.py)

</details>



This document covers the training infrastructure components that enable the UniCure system to learn transcriptomic drug response predictions through a sophisticated two-stage training pipeline. The infrastructure supports distributed training, custom loss functions, and comprehensive evaluation frameworks.

For information about the specific model architectures being trained, see [Model Architectures](#4.1). For details about data loading and preprocessing that feeds into training, see [Data Processing Pipeline](#4.2).

## Training Architecture Overview

The UniCure training infrastructure implements a hierarchical training approach with two primary stages, distributed training capabilities, and specialized loss functions for biological data.

```mermaid
graph TB
    subgraph "Stage 1: Original State Training"
        A["train_original_state_model()"]
        B["ESM2 embeddings + cell sentences"]
        C["MSELoss criterion"]
        D["AdamW optimizer"]
    end
    
    subgraph "Stage 2: Perturbation Training"
        E["train_perturbation_model()"]
        F["UCE + Uni-mol embeddings"]
        G["MMDLoss + Euclidean constraint"]
        H["Distributed training support"]
    end
    
    subgraph "Fine-tuning Pipeline"
        I["finetune()"]
        J["Dataset-specific adaptation"]
        K["WeightedMSELoss option"]
    end
    
    subgraph "Testing Framework"
        L["test_perturbation_model()"]
        M["test_Multiperturbation_model()"]
        N["Evaluation metrics"]
    end
    
    A --> E
    B --> F
    C --> G
    D --> H
    E --> I
    F --> J
    G --> K
    I --> L
    J --> M
    K --> N
```

Sources: [train.py:1-1145](), [loss.py:1-76]()

## Two-Stage Training Pipeline

The training infrastructure implements a sophisticated two-stage approach that first learns baseline cellular states, then models drug-induced perturbations.

### Stage 1: Original State Modeling

The first stage establishes baseline cellular expression patterns using the `train_original_state_model` function.

```mermaid
graph LR
    subgraph "Input Processing"
        A["esm2_emb DataFrame"]
        B["original_exp DataFrame"]
        C["Split features: src + mask"]
    end
    
    subgraph "Training Loop"
        D["TensorDataset creation"]
        E["DataLoader with batch_size"]
        F["model('baseline', src, mask)"]
        G["MSELoss criterion"]
        H["AdamW optimizer"]
        I["MultiStepLR scheduler"]
    end
    
    subgraph "Distributed Support"
        J["accelerator.prepare()"]
        K["accelerator.backward()"]
        L["Early stopping with patience"]
    end
    
    A --> C
    B --> C
    C --> D
    D --> E
    E --> F
    F --> G
    G --> H
    H --> I
    I --> J
    J --> K
    K --> L
```

Sources: [train.py:348-530]()

| Parameter | Purpose | Default Range |
|-----------|---------|---------------|
| `lr_rate` | Learning rate for AdamW optimizer | 1e-5 to 1e-3 |
| `batch_size` | Training batch size | 32-128 |
| `early_stopping_patience` | Epochs to wait for improvement | 20 |
| `num_epochs` | Maximum training epochs | 400-1000 |

### Stage 2: Perturbation Modeling

The second stage learns drug-induced changes using multimodal embeddings and specialized loss functions.

```mermaid
graph TB
    subgraph "Multimodal Input"
        A["UCE cell embeddings"]
        B["Uni-mol drug embeddings"]
        C["Perturbation targets"]
        D["Control baselines"]
    end
    
    subgraph "Training Functions"
        E["train_perturbation_model()"]
        F["train_perturbation_model_acc()"]
        G["train_geo_stage2()"]
    end
    
    subgraph "Loss Computation"
        H["MMDLoss for distribution matching"]
        I["Euclidean distance constraint"]
        J["Combined loss: MMD + λ*euclidean"]
    end
    
    subgraph "Output Generation"
        K["model('pertrub_forward', cells, drugs)"]
        L["Batch sampling with max_batch_size"]
        M["R2 score evaluation"]
    end
    
    A --> E
    B --> E
    C --> E
    D --> E
    E --> H
    F --> H
    G --> H
    H --> I
    I --> J
    J --> K
    K --> L
    L --> M
```

Sources: [train.py:532-887](), [train.py:709-887](), [train.py:172-346]()

## Loss Functions

The training infrastructure provides specialized loss functions designed for biological data characteristics.

### MMDLoss Implementation

The `MMDLoss` class implements Maximum Mean Discrepancy for distribution matching between predicted and real perturbation profiles.

```mermaid
graph LR
    subgraph "MMDLoss Components"
        A["linear_mmd2()"]
        B["guassian_kernel()"]
        C["kernel_type selection"]
    end
    
    subgraph "Linear MMD"
        D["f_of_X.mean(0)"]
        E["f_of_Y.mean(0)"]
        F["delta = X_mean - Y_mean"]
        G["loss = delta @ delta.T"]
    end
    
    subgraph "RBF Kernel MMD"
        H["L2_distance computation"]
        I["bandwidth calculation"]
        J["Gaussian kernel values"]
        K["XX + YY - XY - YX"]
    end
    
    A --> D
    A --> E
    B --> H
    C --> A
    C --> B
    D --> F
    E --> F
    F --> G
    H --> I
    I --> J
    J --> K
```

Sources: [loss.py:5-51]()

### WeightedMSELoss Implementation

The `WeightedMSELoss` provides gene-specific weighting and optional correlation penalties.

| Component | Purpose | Implementation |
|-----------|---------|----------------|
| Gene-specific weights | Weight genes by differential expression | `weights = gene_diff / (gene_diff.mean() + epsilon)` |
| Weighted MSE | Focus on differentially expressed genes | `torch.mean(weights * (outputs - targets) ** 2)` |
| Correlation penalty | Preserve gene co-expression patterns | `torch.mean((output_corr - target_corr) ** 2)` |

Sources: [loss.py:53-75]()

## Distributed Training Support

The infrastructure leverages HuggingFace Accelerate for seamless distributed training across multiple GPUs.

```mermaid
graph TB
    subgraph "Accelerate Integration"
        A["accelerator.prepare()"]
        B["model, dataloader, optimizer"]
        C["accelerator.device assignment"]
    end
    
    subgraph "Distributed Operations"
        D["accelerator.backward(loss)"]
        E["accelerator.gather() for metrics"]
        F["accelerator.wait_for_everyone()"]
    end
    
    subgraph "Process Coordination"
        G["accelerator.is_local_main_process"]
        H["accelerator.is_main_process"]
        I["accelerator.set_trigger() for early stopping"]
        J["accelerator.check_trigger()"]
    end
    
    subgraph "Model Management"
        K["accelerator.unwrap_model()"]
        L["State dict saving"]
        M["Best model checkpointing"]
    end
    
    A --> B
    B --> C
    C --> D
    D --> E
    E --> F
    F --> G
    G --> H
    H --> I
    I --> J
    J --> K
    K --> L
    L --> M
```

Sources: [train.py:200-201](), [train.py:386-387](), [train.py:718-719]()

## Testing and Evaluation Framework

The infrastructure provides comprehensive testing capabilities for both single and multi-drug perturbation scenarios.

### Single Drug Testing

The `test_perturbation_model` function evaluates model performance on individual drug perturbations.

```mermaid
graph LR
    subgraph "Test Input Processing"
        A["(cell_type, drug_name, drug_dose)"]
        B["cell_embeds tensor"]
        C["drug_embed tensor"]
        D["real_outputs_treated"]
    end
    
    subgraph "Batch Processing"
        E["min(input_size, max_size)"]
        F["torch.arange(batch_size)"]
        G["repeated_drug_embed"]
        H["random cell sampling"]
    end
    
    subgraph "Prediction Generation"
        I["model('pertrub_forward')"]
        J["predictions_list accumulation"]
        K["real_outputs_list accumulation"]
        L["DataFrame export to CSV"]
    end
    
    A --> B
    B --> E
    C --> F
    D --> G
    E --> H
    F --> I
    G --> I
    H --> I
    I --> J
    I --> K
    J --> L
    K --> L
```

Sources: [train.py:889-937]()

### Multi-Drug Testing

The `test_Multiperturbation_model` extends testing to combination drug scenarios.

| Test Type | Input Format | Output Columns |
|-----------|--------------|----------------|
| Single drug | `(cell_type, drug_name, drug_dose)` | `['cell_type', 'drug_name', 'drug_dose'] + gene_list` |
| Multi-drug | `(cell_type, drug1_name, drug1_dose, drug2_name, drug2_dose)` | `['cell_type', 'drug1_name', 'drug1_dose', 'drug2_name', 'drug2_dose'] + gene_list` |

Sources: [train.py:939-987]()

## Fine-tuning Infrastructure

The `finetune` function provides dataset-specific adaptation capabilities with early stopping and comprehensive metrics tracking.

```mermaid
graph TB
    subgraph "Fine-tuning Setup"
        A["load_UniCureFT(model_path)"]
        B["train_test_split with train_set_rate"]
        C["TensorDataset creation"]
        D["DataLoader with batch_size=3"]
    end
    
    subgraph "Training Loop"
        E["Adam optimizer with lr=1e-4"]
        F["MSELoss or WeightedMSELoss"]
        G["model(cell_inputs, drug_inputs)"]
        H["pearsonr correlation metrics"]
    end
    
    subgraph "Early Stopping Logic"
        I["patience = 20 epochs"]
        J["best_val_loss tracking"]
        K["best_val_metrics tracking"]
        L["epochs_no_improve counter"]
    end
    
    subgraph "Results Export"
        M["training_results DataFrame"]
        N["CSV export with metrics"]
        O["return best_val_metrics"]
    end
    
    A --> B
    B --> C
    C --> D
    D --> E
    E --> F
    F --> G
    G --> H
    H --> I
    I --> J
    J --> K
    K --> L
    L --> M
    M --> N
    N --> O
```

Sources: [train.py:990-1143]()

---
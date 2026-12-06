# Training Framework

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [train.py](train.py)

</details>



This document describes the core training infrastructure for the UniCure system, including the two-stage training pipeline, original state modeling, perturbation modeling, and evaluation procedures. For information about specific loss functions used in training, see [Loss Functions](#4.3.2). For details about the LoRA implementation used for parameter-efficient training, see [LoRA Implementation](#4.3.3).

## Overview

The UniCure training framework implements a sophisticated two-stage approach designed to progressively build the model's understanding of cellular states and drug perturbations. Stage 1 focuses on learning baseline cellular representations, while Stage 2 introduces perturbation modeling with distribution matching and geometric constraints.

```mermaid
graph TB
    subgraph "Stage 1: Original State Learning"
        A[train_original_state_model]
        B["ESM2 Embeddings + Cell Sentences"]
        C["Baseline Gene Expression"]
        D["MSELoss + R2 Evaluation"]
    end
    
    subgraph "Stage 2: Perturbation Learning" 
        E[train_perturbation_model]
        F["UCE + Uni-mol Embeddings"]
        G["MMDLoss + Euclidean Constraint"]
        H["Distribution Matching"]
    end
    
    subgraph "Testing & Evaluation"
        I[test_perturbation_model]
        J[test_Multiperturbation_model]
        K["Predictions vs Ground Truth"]
    end
    
    subgraph "Fine-tuning"
        L[finetune]
        M["Domain-specific Adaptation"]
    end
    
    B --> A
    C --> A
    A --> D
    
    F --> E
    E --> G
    G --> H
    
    E --> I
    E --> J
    I --> K
    J --> K
    
    A --> L
    E --> L
    L --> M
```

**Training Framework Architecture**

Sources: [train.py:1-1145]()

## Two-Stage Training Pipeline

The training framework implements a sequential two-stage approach where each stage builds upon the previous one to create a comprehensive understanding of cellular drug responses.

### Stage 1: Original State Training

Stage 1 establishes the foundation by learning to predict baseline gene expression patterns from cellular embeddings. The `train_original_state_model` function handles this phase.

```mermaid
graph LR
    subgraph "Input Processing"
        A["esm2_emb.values"]
        B["original_exp.iloc[:, gene_columns_start:]"]
        C["train_test_split"]
    end
    
    subgraph "Model Training"
        D["TensorDataset"]
        E["DataLoader"]
        F["model('baseline', src_batch, mask_batch)"]
        G["MSELoss"]
        H["AdamW Optimizer"]
    end
    
    subgraph "Distributed Training"
        I["accelerator.prepare"]
        J["accelerator.backward"]
        K["accelerator.gather"]
    end
    
    subgraph "Evaluation & Saving"
        L["r2_score calculation"]
        M["Early stopping"]
        N["best_original_state_model.pth"]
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
    
    F --> L
    L --> M
    M --> N
```

**Stage 1 Training Flow**

The training process uses ESM2 embeddings split into source and mask components, with the model learning to predict gene expression values. Key characteristics include:

- **Input Format**: ESM2 embeddings split into `src` and `mask` components [train.py:356-358]()
- **Loss Function**: Standard MSE loss for regression [train.py:377]()
- **Evaluation Metric**: R² score calculated per sample [train.py:426-429]()
- **Scheduler**: MultiStepLR with milestone at epoch 400 [train.py:385]()

Sources: [train.py:348-530]()

### Stage 2: Perturbation Training

Stage 2 introduces drug perturbation modeling using both cellular and chemical embeddings. Multiple variants exist for different training scenarios.

```mermaid
graph TB
    subgraph "Perturbation Training Variants"
        A[train_geo_stage2]
        B[train_perturbation_model]
        C[train_perturbation_model_acc]
    end
    
    subgraph "Input Components"
        D["UCE Embeddings"]
        E["Uni-mol Embeddings"] 
        F["Perturbation Gene Expression"]
        G["Unperturbed Gene Expression"]
    end
    
    subgraph "Loss Computation"
        H["MMDLoss"]
        I["Euclidean Distance Constraint"]
        J["total_loss = loss + lambda_val * euclidean_distance"]
    end
    
    subgraph "Model Forward Pass"
        K["model('perturb_forward', cell_embeds, drug_embed)"]
        L["Repeated Drug Embeddings"]
        M["Batch Size Management"]
    end
    
    D --> A
    E --> A
    F --> A
    G --> A
    
    D --> B
    E --> B
    F --> B
    G --> B
    
    A --> K
    B --> K
    C --> K
    
    K --> H
    K --> I
    H --> J
    I --> J
    
    L --> K
    M --> K
```

**Stage 2 Perturbation Training Components**

The perturbation training phase incorporates several sophisticated elements:

- **Distribution Matching**: Uses `MMDLoss` to align predicted and actual perturbation distributions [train.py:595]()
- **Geometric Constraint**: Euclidean distance penalty to maintain biological plausibility [train.py:598]()
- **Dynamic Batching**: Manages varying batch sizes with `max_batch_size` parameter [train.py:574-580]()
- **Accelerated Training**: `train_perturbation_model_acc` provides distributed training support [train.py:709-887]()

Sources: [train.py:172-346](), [train.py:532-708](), [train.py:709-887]()

## Testing and Evaluation

The framework provides comprehensive testing capabilities for both single and multi-drug perturbation scenarios.

### Single Drug Testing

The `test_perturbation_model` function evaluates model performance on single drug perturbations:

| Parameter | Purpose | Default Value |
|-----------|---------|---------------|
| `max_size` | Maximum batch size for testing | 10 |
| `gene_list` | List of genes for output formatting | Required |
| `device` | CUDA device for inference | `cuda:0` |

```mermaid
graph LR
    subgraph "Test Data Flow"
        A["(cell_type, drug_name, drug_dose)"]
        B["cell_embeds"]
        C["drug_embed"]
        D["real_outputs_treated"]
    end
    
    subgraph "Batch Processing"
        E["min(input_size, max_size)"]
        F["repeated_drug_embed"]
        G["random sampling"]
    end
    
    subgraph "Prediction & Output"
        H["model('pertrub_forward', ...)"]
        I["predictions.csv"]
        J["real_outputs.csv"]
    end
    
    A --> E
    B --> E
    C --> F
    D --> G
    
    E --> H
    F --> H
    G --> H
    
    H --> I
    H --> J
```

**Single Drug Testing Pipeline**

Sources: [train.py:889-938]()

### Multi-Drug Testing

The `test_Multiperturbation_model` function handles combination drug scenarios:

- **Extended Metadata**: Includes `drug1_name`, `drug1_dose`, `drug2_name`, `drug2_dose` [train.py:953-954]()
- **Larger Batch Size**: Default `max_size=512` for better efficiency [train.py:939]()
- **Combined Embeddings**: Processes multiple drug embeddings simultaneously [train.py:967]()

Sources: [train.py:939-988]()

## Fine-tuning Workflow

The `finetune` function provides domain-specific adaptation capabilities for pre-trained models.

```mermaid
graph TB
    subgraph "Data Preparation"
        A["cell_embed, drug_embed"]
        B["perturbed, control"]
        C["train_test_split"]
        D["TensorDataset creation"]
    end
    
    subgraph "Model Setup"
        E["load_UniCureFT(model_path)"]
        F["Adam optimizer"]
        G["MSELoss criterion"]
    end
    
    subgraph "Training Loop"
        H["model(cell_inputs, drug_inputs)"]
        I["loss calculation"]
        J["pearsonr metrics"]
        K["early stopping"]
    end
    
    subgraph "Model Selection"
        L["best_val_metrics tracking"]
        M["patience = 20"]
        N["best_model_state saving"]
    end
    
    A --> C
    B --> C
    C --> D
    
    E --> H
    F --> I
    G --> I
    
    H --> I
    I --> J
    J --> K
    
    K --> L
    L --> M
    M --> N
```

**Fine-tuning Process Flow**

Key fine-tuning characteristics:

- **Dual Optimization**: Tracks both validation loss and Pearson correlation metrics [train.py:1118-1120]()
- **Early Stopping**: 20-epoch patience with metric-based selection [train.py:1038-1131]()
- **Small Batch Size**: Uses batch size of 3 for stable fine-tuning [train.py:1016-1017]()
- **Learning Rate**: Conservative 1e-4 learning rate for fine-tuning [train.py:1023]()

Sources: [train.py:990-1143]()

## Distributed Training Support

The training framework leverages HuggingFace Accelerate for distributed training across multiple GPUs.

### Accelerate Integration

```mermaid
graph LR
    subgraph "Accelerate Setup"
        A["accelerator.prepare"]
        B["model, dataloader, optimizer"]
        C["accelerator.device"]
    end
    
    subgraph "Distributed Operations"
        D["accelerator.backward"]
        E["accelerator.gather"]
        F["accelerator.wait_for_everyone"]
    end
    
    subgraph "Synchronization"
        G["accelerator.is_main_process"]
        H["accelerator.set_trigger"]
        I["accelerator.check_trigger"]
    end
    
    A --> B
    B --> C
    
    D --> E
    E --> F
    
    G --> H
    H --> I
```

**Distributed Training Coordination**

The framework implements several distributed training patterns:

- **Preparation Phase**: `accelerator.prepare()` wraps model, dataloaders, and optimizer [train.py:200-201]()
- **Gradient Synchronization**: `accelerator.backward()` replaces standard `.backward()` [train.py:230]()
- **Metric Aggregation**: `accelerator.gather()` collects metrics across processes [train.py:248-250]()
- **Early Stopping Coordination**: Uses triggers for synchronized early stopping [train.py:325-329]()

Sources: [train.py:175-346](), [train.py:351-530](), [train.py:709-887]()

---
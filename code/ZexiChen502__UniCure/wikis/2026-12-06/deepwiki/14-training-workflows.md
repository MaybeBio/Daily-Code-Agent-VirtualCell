# Training Workflows

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [main.py](main.py)

</details>



This document covers the complete training workflows available in the UniCure system, including the two-stage training process, dataset-specific workflows, and model fine-tuning progressions. For information about the underlying training infrastructure and framework details, see [Training Infrastructure](#4.3). For testing and validation procedures, see [Testing and Validation](#5.1).

## Overview

The UniCure system implements a comprehensive training pipeline that supports multiple datasets and follows a two-stage training approach. The training workflows are orchestrated through the main entry point and support progressive fine-tuning across different biological datasets.

### Two-Stage Training Architecture

```mermaid
flowchart TD
    subgraph "Stage 1: Original State Modeling"
        A["esm2_emb_df"] --> B["train_original_state_model"]
        C["original_exp_df"] --> B
        D["UCE_lora_model"] --> B
        B --> E["best_original_state_model.pth"]
    end
    
    subgraph "Stage 2: Perturbation Modeling"
        E --> F["load_stage1_model"]
        G["train_loader"] --> H["train_perturbation_model"]
        I["val_loader"] --> H
        J["MMDLoss"] --> H
        F --> H
        H --> K["best_model.pth"]
    end
    
    subgraph "Testing Phase"
        K --> L["load_UniCure_pretrained_model"]
        M["test_loader"] --> N["test_perturbation_model"]
        L --> N
        N --> O["Evaluation Results"]
    end
```

**Two-Stage Training Process**

Sources: [main.py:26-68]()

## Dataset Training Workflows

### LINCS2020 Workflow

The LINCS2020 dataset serves as the foundation training for the UniCure system, implementing the complete two-stage approach.

#### Stage 1: Original State Training

```mermaid
flowchart LR
    subgraph "Input Data"
        A["lincs2020_esm2_emb.parquet"]
        B["lincs2020_control.parquet"]
    end
    
    subgraph "Model Setup"
        C["load_uce_pretrained_model"] --> D["UCE_lora_model"]
        E["load_cureall_pretrained_model"] --> F["UniCure"]
        D --> F
    end
    
    subgraph "Training"
        A --> G["train_original_state_model"]
        B --> G
        F --> G
        G --> H["best_stage_1_model.pth"]
    end
```

**LINCS Stage 1 Training Configuration**

| Parameter | Value | Description |
|-----------|--------|-------------|
| Learning Rate | 0.0001 | Adam optimizer learning rate |
| Batch Size | 64 | Training batch size |
| Epochs | 800 | Maximum training epochs |
| Early Stopping | 20 | Patience for early stopping |
| Target Layers | 28-33 | LoRA target layers for UCE |

Sources: [main.py:27-51]()

#### Stage 2: Perturbation Training

The second stage focuses on learning drug perturbation effects using MMD loss for distribution matching.

```mermaid
flowchart LR
    subgraph "Model Loading"
        A["best_original_state_model.pth"] --> B["load_stage1_model"]
    end
    
    subgraph "Data Processing"
        C["lincs_step2_preprocessing"] --> D["train_loader"]
        C --> E["val_loader"]
    end
    
    subgraph "Training Setup"
        F["MMDLoss"] --> G["train_perturbation_model"]
        B --> G
        D --> G
        E --> G
    end
    
    subgraph "Output"
        G --> H["best_model.pth"]
    end
```

**LINCS Stage 2 Training Configuration**

| Parameter | Value | Description |
|-----------|--------|-------------|
| Learning Rate | 1e-5 | Reduced learning rate for fine-tuning |
| Epochs | 800 | Maximum training epochs |
| Loss Function | MMDLoss(kernel_type='rbf') | Distribution matching loss |

Sources: [main.py:54-68]()

### SciPlex Dataset Workflows

The SciPlex workflows demonstrate the progressive fine-tuning approach, where models trained on LINCS are adapted to single-cell datasets.

#### SciPlex3 Training

```mermaid
flowchart TD
    subgraph "Model Progression"
        A["LINCS2020 best_model.pth"] --> B["load_UniCureFTsc"]
        B --> C["UniCure Fine-tuned Single Cell"]
        C --> D["Output Size: 1923 genes"]
    end
    
    subgraph "Training Configuration"
        E["sciplex3_preprocessing"] --> F["train_loader, val_loader"]
        G["MMDLoss"] --> H["train_perturbation_model"]
        C --> H
        F --> H
    end
    
    subgraph "Parameters"
        I["lr_rate: 1e-5"] --> H
        J["lambda_val: 0.01"] --> H
        K["max_batch_size: 512"] --> H
    end
```

**SciPlex3 Training Parameters**

Sources: [main.py:103-126]()

#### SciPlex4 Training

SciPlex4 training builds upon SciPlex3 results and supports multi-perturbation scenarios.

```mermaid
flowchart LR
    subgraph "Input"
        A["SciPlex3 best_model.pth"] --> B["load_UniCureFTsc4"]
    end
    
    subgraph "Adaptation"
        B --> C["Output Size: 1929 genes"]
        C --> D["sciplex4_preprocessing"]
    end
    
    subgraph "Training"
        D --> E["train_perturbation_model"]
        F["MMDLoss"] --> E
        E --> G["best_model.pth"]
    end
    
    subgraph "Testing"
        G --> H["test_Multiperturbation_model"]
    end
```

Sources: [main.py:136-165]()

### Tahoe Training Workflow

The Tahoe dataset represents the largest gene expression output dimension in the training progression.

```mermaid
flowchart TD
    subgraph "Model Setup"
        A["SciPlex3 best_model.pth"] --> B["load_UniCureFTtahoe"]
        B --> C["Output Size: 2990 genes"]
    end
    
    subgraph "Training Configuration"
        D["tahoe_preprocessing"] --> E["train_loader, val_loader"]
        F["lambda_val: 0.001"] --> G["train_perturbation_model"]
        H["early_stopping_patience: 10"] --> G
        C --> G
        E --> G
    end
```

**Tahoe Training Specifications**

| Parameter | Value | Description |
|-----------|--------|-------------|
| Output Size | 2990 | Number of target genes |
| Lambda Value | 0.001 | Regularization parameter |
| Early Stopping | 10 | Reduced patience for convergence |
| Max Batch Size | 512 | Memory-optimized batch size |

Sources: [main.py:168-191]()

## Model Progression Chain

The training workflows implement a progressive fine-tuning strategy where models are successively adapted to new datasets.

```mermaid
flowchart TD
    subgraph "Foundation Training"
        A["UCE Pretrained Model"] --> B["LINCS2020 Stage 1"]
        B --> C["LINCS2020 Stage 2"]
        C --> D["UniCure Base Model"]
    end
    
    subgraph "Single Cell Adaptation"
        D --> E["UniCureFTsc (978→1923)"]
        E --> F["SciPlex3 Training"]
        F --> G["SciPlex3 Model"]
    end
    
    subgraph "Extended Applications"
        G --> H["UniCureFTsc4 (1923→1929)"]
        H --> I["SciPlex4 Training"]
        G --> J["UniCureFTtahoe (1923→2990)"]
        J --> K["Tahoe Training"]
    end
    
    subgraph "Benchmark Variants"
        D --> L["LINCS Benchmark Training"]
        L --> M["LINCS Benchmark Model"]
    end
```

**Model Loading Functions by Dataset**

| Dataset | Loading Function | Output Size | Source Model |
|---------|------------------|-------------|--------------|
| LINCS2020 | `load_UniCure_pretrained_model` | 978 | Base training |
| SciPlex3 | `load_UniCureFTsc` | 1923 | LINCS2020 |
| SciPlex4 | `load_UniCureFTsc4` | 1929 | SciPlex3 |
| Tahoe | `load_UniCureFTtahoe` | 2990 | SciPlex3 |

Sources: [main.py:92-175]()

## Training Configuration Parameters

### Common Training Parameters

All perturbation training workflows share a common parameter structure with dataset-specific modifications.

| Parameter | LINCS | SciPlex3/4 | Tahoe | Description |
|-----------|-------|------------|-------|-------------|
| Learning Rate | 1e-5 | 1e-5 | 1e-5 | Consistent across datasets |
| Max Epochs | 800 | 800 | 800 | Maximum training iterations |
| Lambda Value | N/A | 0.01 | 0.001 | MMD loss regularization |
| Max Batch Size | 64 | 512 | 512 | Memory optimization |
| Early Stopping | 20 | 20 | 10 | Convergence patience |

### Loss Function Configuration

```mermaid
flowchart LR
    subgraph "Loss Components"
        A["MMDLoss"] --> B["RBF Kernel"]
        C["WeightedMSELoss"] --> D["Gene Expression"]
        E["Euclidean Constraint"] --> F["Distribution Matching"]
    end
    
    subgraph "Training Integration"
        B --> G["train_perturbation_model"]
        D --> G
        F --> G
    end
```

Sources: [main.py:65-191]()

## Execution and Workflow Management

The training workflows are managed through the main entry point with selective execution based on dataset requirements.

### Current Execution Configuration

The main execution block demonstrates the typical workflow progression:

```python
# Example execution pattern from main.py
train_sciplex3(4)  # Train on SciPlex3 with seed 4
```

### Seed Management

All training functions accept a `seed` parameter for reproducible results across different experimental runs. The seed affects:
- Data splitting procedures
- Model initialization
- Training randomization

### Accelerator Integration

The LINCS Stage 1 training integrates with the Accelerate framework for distributed training support:

```python
# Accelerator setup pattern
accelerator = Accelerator()
train_lincs_step1(seed, accelerator)
```

Sources: [main.py:194-224]()

---
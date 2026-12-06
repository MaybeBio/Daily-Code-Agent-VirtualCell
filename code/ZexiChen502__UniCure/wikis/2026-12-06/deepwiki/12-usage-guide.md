# Usage Guide

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [main.py](main.py)
- [start_test.py](start_test.py)

</details>



This document provides practical guidance for using the UniCure system to train models, run tests, and manage model workflows. It covers the main entry points, common usage patterns, and operational procedures for working with the multimodal foundation model.

For detailed information about system installation and environment setup, see [Getting Started](#2). For architectural details about the underlying models and components, see [System Architecture](#3) and [Core Components](#4).

## Purpose and Scope

The Usage Guide covers the operational aspects of the UniCure system, including:

- **Quick verification**: Running basic tests to validate system functionality
- **Training workflows**: Executing complete model training pipelines across different datasets
- **Model management**: Loading, saving, and transferring models between training stages
- **Testing and evaluation**: Running model validation and performance assessment

For specific details on testing procedures, see [Testing and Validation](#5.1). For comprehensive training documentation, see [Training Workflows](#5.2). For utility functions and model management, see [Utilities and Model Management](#5.3).

## System Entry Points

The UniCure system provides two primary entry points for different use cases:

```mermaid
flowchart TD
    A["User"] --> B["start_test.py"]
    A --> C["main.py"]
    
    B --> D["test_lincs()"]
    D --> E["Quick Verification"]
    E --> F["System Validation"]
    
    C --> G["Training Functions"]
    C --> H["Testing Functions"]
    
    G --> I["train_lincs_step1()"]
    G --> J["train_lincs_step2()"]
    G --> K["train_sciplex3()"]
    G --> L["train_sciplex4()"]
    G --> M["train_tahoe()"]
    
    H --> N["test_lincs()"]
    H --> O["test_sciplex3()"]
    H --> P["test_sciplex4()"]
    
    style B fill:#e8f5e8
    style C fill:#fff3e0
```

**Entry Point Summary**

| Entry Point | Purpose | Primary Functions |
|-------------|---------|------------------|
| `start_test.py` | Quick system verification | `test_lincs()` |
| `main.py` | Full training and testing workflows | `train_*()`, `test_*()` functions |

Sources: [start_test.py:1-15](), [main.py:1-225]()

## Quick Verification Workflow

For rapid system validation, the `start_test.py` script provides a streamlined testing pathway:

```mermaid
flowchart LR
    A["start_test.py"] --> B["test_lincs(seed=3)"]
    B --> C["lincs_test_preprocessing()"]
    B --> D["load_UniCure_pretrained_model()"]
    C --> E["test_loader, lincs_gene"]
    D --> F["unicure_model"]
    E --> G["test_perturbation_model()"]
    F --> G
    G --> H["Validation Results"]
```

**Quick Test Execution:**
```bash
python start_test.py
```

This workflow:
1. Loads the LINCS test dataset through `lincs_test_preprocessing()`
2. Loads the pre-trained UniCure model from `./requirement/model_weights/best_model.pth`
3. Runs perturbation testing with a maximum batch size of 10

Sources: [start_test.py:6-14]()

## Training Workflow Overview

The complete training system follows a hierarchical progression across datasets, with each stage building upon previous results:

```mermaid
flowchart TD
    subgraph "Foundation Training"
        A["LINCS2020 Stage 1"] --> B["train_original_state_model()"]
        B --> C["LINCS2020 Stage 2"] 
        C --> D["train_perturbation_model()"]
    end
    
    subgraph "Fine-tuning Chain"
        D --> E["SciPlex3 Training"]
        E --> F["train_sciplex3()"]
        F --> G["SciPlex4 Training"]
        G --> H["train_sciplex4()"]
        E --> I["Tahoe Training"]
        I --> J["train_tahoe()"]
    end
    
    subgraph "Model Loading Functions"
        K["load_uce_pretrained_model()"]
        L["load_cureall_pretrained_model()"]
        M["load_stage1_model()"]
        N["load_UniCureFTsc()"]
        O["load_UniCureFTtahoe()"]
    end
    
    B --> K
    C --> L
    D --> M
    F --> N
    J --> O
```

**Training Stage Dependencies:**

| Stage | Input Model | Output Model | Key Function |
|-------|-------------|--------------|--------------|
| LINCS Stage 1 | UCE pre-trained | Original state model | `train_lincs_step1()` |
| LINCS Stage 2 | Stage 1 model | Perturbation model | `train_lincs_step2()` |
| SciPlex3 | LINCS model | Fine-tuned (1923 genes) | `train_sciplex3()` |
| SciPlex4 | SciPlex3 model | Multi-perturbation (1929 genes) | `train_sciplex4()` |
| Tahoe | SciPlex3 model | Extended (2990 genes) | `train_tahoe()` |

Sources: [main.py:26-69](), [main.py:102-127](), [main.py:135-159](), [main.py:168-192]()

## Model Management Pattern

The system uses a consistent pattern for model loading and parameter management across all training stages:

```mermaid
flowchart LR
    A["Load Base Model"] --> B["Configure LoRA Parameters"]
    B --> C["Set Trainable Parameters"]
    C --> D["Initialize Loss Function"]
    D --> E["Execute Training"]
    
    subgraph "Model Loaders"
        F["load_uce_pretrained_model()"]
        G["load_UniCure_pretrained_model()"]
        H["load_UniCureFTsc()"]
        I["load_UniCureFTtahoe()"]
    end
    
    subgraph "Utilities"
        J["get_trainable_parameters()"]
        K["MMDLoss()"]
    end
    
    A --> F
    A --> G
    A --> H
    A --> I
    C --> J
    D --> K
```

**Common Model Management Operations:**

1. **Parameter Inspection**: Check which parameters are trainable vs. frozen
2. **Model Transfer**: Load models from previous training stages
3. **LoRA Configuration**: Apply Low-Rank Adaptation to specific transformer layers
4. **Loss Function Setup**: Configure MMD loss with appropriate parameters

Sources: [main.py:38-46](), [main.py:111-115](), [main.py:144-148](), [main.py:176-180]()

## Dataset-Specific Usage Patterns

Each dataset in the UniCure system has specific requirements and usage patterns:

**LINCS2020 Pattern:**
- Two-stage training: original state → perturbation modeling
- Uses ESM2 embeddings and control data
- Batch size: 64, Learning rates: 0.0001 → 1e-5

**SciPlex3/4 Pattern:**
- Single-stage fine-tuning from LINCS model
- Higher batch sizes (512) for efficiency
- Supports multi-perturbation scenarios

**Tahoe Pattern:**
- Extended gene set (2990 genes)
- Lower lambda values (0.001) for regularization
- Shorter early stopping patience (10 epochs)

Sources: [main.py:48-51](), [main.py:123-126](), [main.py:188-191]()

## Common Execution Examples

**Run Quick Verification:**
```python
# From start_test.py
python start_test.py
```

**Train LINCS Model (Complete Pipeline):**
```python
# Stage 1: Original state training
train_lincs_step1(seed=3, accelerator=accelerator)

# Stage 2: Perturbation training  
train_lincs_step2(seed=3)

# Test the trained model
test_lincs(seed=3)
```

**Fine-tune for SciPlex3:**
```python
# Fine-tune from LINCS model
train_sciplex3(seed=4)

# Test the fine-tuned model
test_sciplex3(seed=4)
```

Sources: [start_test.py:12-14](), [main.py:194-216]()

---
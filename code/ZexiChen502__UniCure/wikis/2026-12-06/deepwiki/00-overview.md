# Overview

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)

</details>



## Purpose and Scope

This document provides a high-level introduction to the UniCure system, a multimodal foundation model for predicting personalized cancer therapy responses. It covers the system's core purpose, key innovations, architectural components, and primary entry points. For detailed installation instructions, see [Getting Started](#2). For in-depth architectural details, see [System Architecture](#3). For component implementation details, see [Core Components](#4).

## System Description

UniCure is the first multimodal foundation model that integrates omics and chemical foundation models to predict transcriptomic drug responses across diverse cellular contexts. The system combines two pre-trained foundation models:

- **UCE (Universal Cell Embedding)**: An omics foundation model for biological data
- **Uni-mol**: A chemical foundation model for molecular compounds

The model is trained on over 1.8 million perturbation profiles spanning 22,000 compounds, 166 cell types, and 24 tissues, making it one of the largest-scale systems for personalized cancer therapy prediction.

**System Architecture Overview**
```mermaid
graph TB
    subgraph "Foundation Models"
        UCE["UCE<br/>Universal Cell Embedding"]
        UniMol["Uni-mol<br/>Chemical Foundation Model"]
    end
    
    subgraph "Core UniCure System"
        UniCureModel["UniCure<br/>model.py"]
        FlexPert["FlexPert<br/>Sliding-window cross-attention"]
        LoRA["LoRA-PEFT<br/>mhatten_lora.py"]
        MMDLoss["MMDLoss<br/>loss.py"]
    end
    
    subgraph "Data Pipeline"
        DataLoader["CellDrugDataset<br/>dataloader.py"]
        Preprocessing["preprocessing.py<br/>ESM2 embeddings"]
    end
    
    subgraph "Training Framework"
        TrainPy["train.py<br/>Two-stage training"]
        UtilsPy["utils.py<br/>Model management"]
    end
    
    subgraph "Entry Points"
        StartTest["start_test.py<br/>Quick verification"]
        MainPy["main.py<br/>Full reproduction"]
    end
    
    UCE --> UniCureModel
    UniMol --> UniCureModel
    UniCureModel --> FlexPert
    FlexPert --> LoRA
    LoRA --> MMDLoss
    
    DataLoader --> UniCureModel
    Preprocessing --> DataLoader
    
    TrainPy --> UniCureModel
    UtilsPy --> TrainPy
    
    StartTest --> UniCureModel
    MainPy --> TrainPy
```

Sources: [README.md:1-115]()

## Key Technical Innovations

UniCure introduces several novel technical approaches for biological foundation model development:

| Innovation | Implementation | Purpose |
|------------|----------------|---------|
| **FlexPert** | Sliding-window cross-attention mechanism | Flexible drug-cell interaction modeling |
| **LoRA-PEFT** | Parameter-efficient tuning via `UCE_MHAttenLoRA` | Preserves pre-trained knowledge while enabling task-specific adaptation |
| **MMD Loss** | Maximum Mean Discrepancy loss function | Handles unpaired perturbation data without requiring cell matching |
| **Staged Training** | Two-phase training pipeline | Enhances computational efficiency and functional modularity |

**Technical Implementation Mapping**
```mermaid
graph LR
    subgraph "Innovation Layer"
        FlexPert["FlexPert<br/>Cross-attention"]
        LoRAPEFT["LoRA-PEFT<br/>Parameter efficiency"]
        MMDLoss["MMD Loss<br/>Distribution matching"]
        StagedTraining["Staged Training<br/>Two-phase approach"]
    end
    
    subgraph "Code Implementation"
        MHAttenLoRA["UCE_MHAttenLoRA<br/>mhatten_lora.py:1-200"]
        LossPy["MMDLoss<br/>loss.py:1-50"]
        TrainOriginal["train_original_state_model<br/>train.py:100-200"]
        TrainPert["train_perturbation_model<br/>train.py:300-400"]
    end
    
    FlexPert --> MHAttenLoRA
    LoRAPEFT --> MHAttenLoRA
    MMDLoss --> LossPy
    StagedTraining --> TrainOriginal
    StagedTraining --> TrainPert
```

Sources: [README.md:6-10]()

## Core System Components

The UniCure system consists of several interconnected components that handle different aspects of the prediction pipeline:

### Model Architecture Components

- **`TransformerModel`**: 33-layer transformer base architecture with 1280 dimensional embeddings
- **`UniCure`**: Core multimodal model integrating UCE and Uni-mol foundations
- **Fine-tuned variants**: `UniCureFTsc`, `UniCureFTtahoe`, `UniCureFT`, `UniCureFT2` for specific datasets

### Data Processing Components

- **`CellDrugDataset`**: Handles standard cell-drug perturbation data
- **`TahoeCellDrugDataset`**: Specialized dataset for Tahoe experimental data
- **`MultiDrugDataset`**: Manages multi-drug perturbation scenarios

### Training Infrastructure

- **Two-stage training**: Original state modeling followed by perturbation modeling
- **Distributed training**: Support for multi-GPU training via Accelerate and DeepSpeed
- **Parameter-efficient fine-tuning**: LoRA adaptation for computational efficiency

Sources: [README.md:1-115]()

## Primary Entry Points

The system provides two main entry points for different use cases:

### Quick Verification: `start_test.py`
- Minimal system functionality testing
- Single-GPU compatible
- Validates model loading and basic inference
- Recommended for initial system verification

### Full Reproduction: `main.py`
- Complete training and evaluation pipeline
- Multi-GPU distributed training
- Full dataset processing
- Reproduces published results

**Entry Point Flow**
```mermaid
flowchart TD
    User["User Intent"]
    
    subgraph "Quick Testing Path"
        StartTest["start_test.py<br/>Quick verification"]
        TestLoad["Model loading test"]
        TestInference["Basic inference test"]
    end
    
    subgraph "Full Reproduction Path"
        MainPy["main.py<br/>Full reproduction"]
        TrainPipeline["Complete training pipeline"]
        MultiGPU["Multi-GPU distributed training"]
        FullEval["Comprehensive evaluation"]
    end
    
    User --> StartTest
    User --> MainPy
    
    StartTest --> TestLoad
    TestLoad --> TestInference
    
    MainPy --> TrainPipeline
    TrainPipeline --> MultiGPU
    MultiGPU --> FullEval
```

Sources: [README.md:95-102]()

## Dataset Integration

UniCure integrates multiple large-scale biological datasets:

| Dataset | Scale | Purpose |
|---------|-------|---------|
| **LINCS 2020** | 1.8M+ perturbation profiles | Primary training data for drug response prediction |
| **SciPlex** | Multi-condition single-cell data | Fine-tuning for single-cell applications |
| **PTC** | Tissue-specific perturbation data | Tissue-context aware modeling |

The system handles diverse data types including gene expression profiles, cell type annotations, drug molecular structures, and tissue context information across 22,000 compounds and 166 cell types spanning 24 tissues.

Sources: [README.md:4](), [README.md:55-94]()

## Computational Requirements

UniCure is designed for high-performance computing environments:

- **Full reproduction**: 4-8× NVIDIA GPUs with 80GB VRAM each
- **Testing/inference**: 1× NVIDIA GPU with 32GB+ VRAM
- **Software stack**: PyTorch with Accelerate and DeepSpeed for distributed training
- **Environment**: Linux with Miniconda/Mamba environment management

For detailed setup instructions, see [Getting Started](#2). For training workflow guidance, see [Training Workflows](#5.2).

Sources: [README.md:12-54]()

---
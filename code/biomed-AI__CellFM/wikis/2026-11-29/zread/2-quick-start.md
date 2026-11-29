

Welcome to CellFM, a large-scale foundation model pre-trained on transcriptomics of 100 million human cells. This guide will help you get started with CellFM quickly, from installation to running your first experiments.

## System Architecture Overview

CellFM follows a transformer-based architecture specifically designed for single-cell transcriptomics analysis. The system consists of several key components working together to provide comprehensive single-cell analysis capabilities.

```mermaid
graph TB
    A[Raw Single-Cell Data<br/>(h5/h5ad format)] --> B[Data Preprocessing<br/>process.ipynb]
    B --> C[CellFM Model<br/>Transformer Architecture]
    C --> D[Training Pipeline<br/>train.py]
    C --> E[Applications]
    
    E --> F[Cell Annotation]
    E --> F2[Gene Function Prediction]
    E --> F3[Batch Effect Correction]
    E --> F4[Perturbation Analysis]
    E --> F5[lncRNA Identification]
    
    G[Pre-trained Weights<br/>HuggingFace] --> C
    H[Configuration<br/>config.py] --> C
```

## Prerequisites and Installation

### System Requirements

- Python 3.9
- MindSpore 2.2.10 (primary framework)
- Optional: PyTorch (for certain tutorials)
- NPU/GPU support recommended for training

### Environment Setup

Create a conda environment and install dependencies:

```bash
# Create conda environment
conda create -n CellFM python=3.9
conda activate CellFM

# Install core dependencies
pip install mindspore==2.2.10
pip install scanpy==1.10
pip install scib==1.1.5

# Optional dependencies for specific tutorials
pip install gears torch
```

## Project Structure

![CellFM Project Structure](https://github.com/biomed-AI/CellFM/blob/main/figures/model.png?raw=true)

The CellFM repository is organized as follows:

| Component | Description | Key Files |
|-----------|-------------|-----------|
| **Core Model** | Main CellFM implementation | [model.py](model.py#L14), [config.py](config.py#L1) |
| **Training** | Training scripts and utilities | [train.py](train.py#L33), [1node_train.sh](1node_train.sh#L1) |
| **Data Processing** | Preprocessing pipelines | [data_process.py](data_process.py), [tutorials/process.ipynb](tutorials/process.ipynb) |
| **Applications** | Tutorial notebooks | [tutorials/](tutorials/) directory |
| **Configuration** | Model and training configs | [config.py](config.py#L1) |

## Quick Start: Three Steps to CellFM

### Step 1: Data Preparation

CellFM accepts single-cell data in h5 or h5ad format. Use the preprocessing pipeline to prepare your data:

```python
# Reference: tutorials/process.ipynb
import scanpy as sc
# Load your single-cell data
adata = sc.read_h5ad('your_data.h5ad')
# Follow the preprocessing steps in process.ipynb
```

> [!TIP]
> The preprocessing pipeline includes filtering, normalization, and formatting steps specific to CellFM's requirements. Always use the provided [process.ipynb](tutorials/process.ipynb) notebook as a reference.

### Step 2: Model Training

Choose between single-device or distributed training:

#### Single Device Training
```bash
python train.py --data HumanPBMC --batch 4 --epoch 5 --load_pretrain
```

#### Distributed Training (8 devices)
```bash
bash 1node_train.sh train 4 5 HumanPBMC
```

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--data` | Dataset name (must be in datasets folder) | Required |
| `--batch` | Batch size per device | 4 |
| `--epoch` | Number of training epochs | 1 |
| `--load_pretrain` | Load pre-trained weights | False |
| `--lora` | LoRA rank for parameter-efficient fine-tuning | 0 |
| `--workpath` | Working directory path | Current directory |

### Step 3: Run Applications

CellFM supports various downstream tasks. Here's how to get started with each:

#### Cell Type Annotation
```bash
# Zero-shot annotation
cd tutorials/CellAnnotation/
jupyter notebook CellAnnotation_zeroshot.ipynb

# Fine-tuning for specific datasets
jupyter notebook CellAnnotation_finetune.ipynb
```

#### Gene Function Prediction
```bash
# Binary classification
jupyter notebooks/tutorials/BinaryclassGeneFunction.ipynb

# Multi-class classification  
jupyter notebooks/tutorials/MulticlassGeneFunction.ipynb
```

#### Batch Effect Correction
```bash
cd tutorials/BatchIntegration/
jupyter notebook BatchIntegration.ipynb
```

## Configuration Options

CellFM provides flexible configuration through [config.py](config.py#L1). Key parameters include:

| Category | Parameter | Description | Value Range |
|----------|-----------|-------------|-------------|
| **Model Architecture** | `enc_dims` | Encoder dimension | 1536 |
| | `enc_nlayers` | Number of encoder layers | 40 |
| | `enc_num_heads` | Number of attention heads | 48 |
| **Training** | `start_lr` | Starting learning rate | 1e-7 |
| | `max_lr` | Maximum learning rate | 1e-6 |
| | `nonz_len` | Non-zero gene length | 2048 |
| **Optimization** | `lora` | LoRA rank for efficient tuning | 0-64 |
| | `dropout` | Dropout rate | 0.1 |

> [!TIP]
> For most applications, start with the default [Config](config.py#L1) class. Use [Config_80M](config.py#L27) for smaller-scale experiments or when working with limited computational resources.

## Next Steps

Now that you have CellFM running, explore the advanced features and applications:

- **[Installation and Setup](3-installation-and-setup)**: Detailed environment configuration
- **[Data Preprocessing Pipeline](4-data-preprocessing-pipeline)**: Comprehensive data preparation guide  
- **[Cell Type Annotation](11-cell-type-annotation)**: Deep dive into cell annotation workflows
- **[Gene Function Prediction](12-gene-function-prediction)**: Advanced gene analysis techniques

## Troubleshooting Common Issues

| Issue | Solution |
|-------|----------|
| **Memory errors** | Reduce batch size or use gradient accumulation |
| **Slow training** | Enable mixed precision with `--fp16` flag |
| **Poor convergence** | Adjust learning rate in [config.py](config.py#L2) |
| **Data format errors** | Ensure data follows preprocessing pipeline in [process.ipynb](tutorials/process.ipynb) |

For more detailed troubleshooting and advanced configurations, refer to the specific documentation pages linked above.
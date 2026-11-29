

This guide provides comprehensive instructions for setting up CellFM, a foundation model for single-cell analysis. CellFM is built on MindSpore framework and requires specific environment configurations for optimal performance.

## System Requirements

CellFM requires specific hardware and software configurations to run effectively:

| Component | Minimum Requirement | Recommended |
|-----------|-------------------|-------------|
| Python | 3.9 | 3.9+ |
| GPU | CUDA-compatible | NVIDIA A100/V100 |
| Memory | 16GB RAM | 32GB+ RAM |
| Storage | 50GB free space | 100GB+ SSD |

## Environment Setup

### Create Conda Environment

Start by creating a dedicated conda environment for CellFM:

```bash
conda create -n CellFM python=3.9
conda activate CellFM
```

### Core Dependencies Installation

Install the essential packages required for CellFM:

```bash
# Core MindSpore framework
pip install mindspore==2.2.10

# Single-cell analysis libraries
pip install scanpy==1.10
pip install scib==1.1.5
```

### Optional Dependencies

Depending on your specific use cases, you may want to install additional packages:

```bash
# For perturbation analysis
pip install gears

# For compatibility with other frameworks
pip install torch
```

> [!TIP]
> MindSpore requires specific CUDA versions (10.1, 11.1, or 11.6). Ensure your system's CUDA installation matches these requirements and that the CUDA libraries are in your LD_LIBRARY_PATH.

## Project Structure Overview

Understanding the CellFM project structure helps with navigation and configuration:

```mermaid
graph TD
    A[CellFM Root] --> B[Core Modules]
    A --> C[Training Scripts]
    A --> D[Tutorials]
    A --> E[Configuration]
    A --> F[Data Files]
    
    B --> B1[model.py]
    B --> B2[attention.py]
    B --> B3[retention.py]
    B --> B4[loss_function.py]
    
    C --> C1[train.py]
    C --> C2[1node_train.sh]
    C --> C3[scheduler_sc100m.sh]
    
    D --> D1[CellAnnotation/]
    D --> D2[GeneFunction/]
    D --> D3[BatchIntegration/]
    D --> D4[Perturbation/]
    
    E --> E1[config.py]
    E --> E2[Config classes]
    
    F --> F1[csv/]
    F --> F2[gene_info.csv]
```

## Configuration Setup

CellFM uses configuration classes to manage model parameters and training settings. The main configuration is defined in [config.py](config.py):

### Default Configuration
```python
class Config:
    start_lr = 1e-7
    max_lr = 1e-6
    min_lr = 5e-7
    lora = 0
    nonz_len = 2048
    mask_len = 2048
    filt_len = 200
    dropout = 0.1
    enc_dims = 1536
    enc_nlayers = 40
    enc_num_heads = 48
    # ... additional parameters
```

### 80M Model Configuration
For smaller models, use [Config_80M](config.py#L27):
```python
class Config_80M:
    start_lr = 1e-7
    max_lr = 1e-6
    min_lr = 5e-7
    factor = 5
    enc_nlayers = 2  # Reduced from 40
    dec_dims = 512
    dec_nlayers = 6
    # ... additional parameters
```

## Training Environment Setup

### Single Node Training

For basic training setup, use the provided scripts:

```bash
# Basic single-node training
bash 1node_train.sh

# Training with checkpoint support
bash 1node_train-checkpoint.sh
```

### Distributed Training Configuration

CellFM supports distributed training across multiple nodes. The training script [train.py](train.py) includes distributed setup:

```python
# Distributed training initialization
if args.dist:
    ms.set_auto_parallel_context(
        parallel_mode=ms.ParallelMode.DATA_PARALLEL, 
        parameter_broadcast=True,
        gradients_mean=True,
        comm_fusion={"allreduce": {"mode": "auto", "config": None}},
    )
    init()
    rank_id = get_rank()
    rank_size = get_group_size()
```

### Key Training Parameters

| Parameter | Description | Default Value |
|-----------|-------------|---------------|
| `--dist` | Enable distributed training | False |
| `--npu` | NPU device ID | 0 |
| `--epoch` | Number of training epochs | 1 |
| `--batch` | Batch size | 4 |
| `--lora` | LoRA parameter efficiency | 0 |
| `--data` | Dataset name | Required |
| `--workpath` | Working directory path | Current directory |

## Tutorial Environment Setup

Each tutorial may have specific requirements. For example, the Chemical Perturbation tutorial includes its own [setup.py](tutorials/ChemicalPerturbation/setup.py) and [requirements.txt](tutorials/ChemicalPerturbation/requirements.txt):

### Chemical Perturbation Tutorial Setup
```bash
cd tutorials/ChemicalPerturbation/
pip install -r requirements.txt
python setup.py install
```

> [!TIP]
> Some tutorials require specific versions of dependencies. Always check the individual tutorial directories for additional setup instructions before running the notebooks.

## Verification and Testing

After installation, verify your setup by running a simple import test:

```python
import mindspore as ms
import scanpy as sc
import numpy as np

print(f"MindSpore version: {ms.__version__}")
print(f"Scanpy version: {sc.__version__}")
print("CellFM environment setup complete!")
```

## Troubleshooting Common Issues

### CUDA Version Conflicts
If you encounter CUDA-related errors, ensure your system has the correct CUDA version installed and accessible:

```bash
# Check CUDA version
nvcc --version

# Check MindSpore CUDA detection
python -c "import mindspore; print(mindspore.get_context())"
```

### Memory Issues
For memory-related problems during training, consider:
- Reducing batch size in training scripts
- Using gradient checkpointing
- Enabling mixed precision training

### Import Errors
If you experience import errors, verify:
- Conda environment is activated
- All dependencies are installed
- Python version compatibility (3.9 required)

## Next Steps

After successful installation, proceed to the [Data Preprocessing Pipeline](4-data-preprocessing-pipeline) to prepare your datasets for CellFM training. For a quick start, you can also visit the [Quick Start](2-quick-start) guide to run your first CellFM experiment.

For detailed understanding of the model architecture, explore the [CellFM Core Model Design](5-cellfm-core-model-design) documentation.
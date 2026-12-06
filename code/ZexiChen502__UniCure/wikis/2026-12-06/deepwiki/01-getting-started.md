# Getting Started

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [environment.yml](environment.yml)
- [environment_full.yml](environment_full.yml)

</details>



This document provides step-by-step instructions for installing and setting up the UniCure foundation model system. It covers environment configuration, data downloads, and initial verification to ensure the system is ready for use.

For information about UniCure's architecture and capabilities, see [Overview](#1). For detailed usage instructions after setup, see [Usage Guide](#5). For training new models, see [Training Workflows](#5.2).

## Prerequisites and System Requirements

UniCure requires substantial computational resources and specific software dependencies. The system is designed for Linux environments with NVIDIA GPU support.

### Hardware Requirements

| Use Case | Minimum Configuration | Recommended Configuration |
|----------|----------------------|---------------------------|
| **Full Model Training** | 4× NVIDIA GPUs (80GB VRAM each) | 8× A100/H100 80GB |
| **Testing and Inference** | 1× NVIDIA GPU (32GB+ VRAM) | 1× NVIDIA GPU (80GB VRAM) |

### Software Requirements

- **Operating System**: Linux (Ubuntu 22.04 LTS or Rocky Linux 8.6+ recommended)
- **Python**: 3.10
- **Environment Manager**: Miniconda or Mamba
- **CUDA**: Compatible version (12.1+ recommended)

Sources: [README.md:12-23]()

## Environment Setup

UniCure provides two environment configuration options: a minimal setup for basic usage and a full development environment.

### Setup Workflow

```mermaid
flowchart TD
    A["Choose Installation Method"] --> B["Conda Environment"]
    A --> C["Manual Installation"]
    
    B --> D["environment.yml<br/>(Minimal Setup)"]
    B --> E["environment_full.yml<br/>(Complete Setup)"]
    
    C --> F["Create Python 3.10 Environment"]
    F --> G["Install PyTorch with CUDA"]
    G --> H["Install accelerate + deepspeed"]
    H --> I["Install Core Dependencies"]
    I --> J["Install lora-pytorch"]
    
    D --> K["Activate unicure Environment"]
    E --> K
    J --> K
    
    K --> L["Verify Installation"]
```

Sources: [README.md:24-53](), [environment.yml:1-33](), [environment_full.yml:1-265]()

### Option 1: Conda Environment (Recommended)

For minimal installation:
```bash
conda env create -f environment.yml
conda activate unicure
```

For full development environment:
```bash
conda env create -f environment_full.yml
conda activate unicure
```

### Option 2: Manual Installation

```bash
# Create base environment
conda create -n unicure python=3.10
conda activate unicure

# Install PyTorch with CUDA support
pip3 install torch torchvision torchaudio --index-url https://download.pytorch.org/whl/cu118

# Install distributed training support
pip install accelerate

# Install core scientific computing dependencies
pip install numpy pandas scikit-learn fastparquet tqdm anndata scanpy lora-pytorch
```

### Key Dependencies

The core dependencies include:

| Component | Purpose | Version |
|-----------|---------|---------|
| `torch` | Deep learning framework | 2.5.1+ |
| `accelerate` | Distributed training | 1.2.1 |
| `lora-pytorch` | Parameter-efficient fine-tuning | 0.2.0 |
| `anndata` | Single-cell data handling | Latest |
| `scanpy` | Single-cell analysis | Latest |

Sources: [environment.yml:10-32](), [environment_full.yml:194-265]()

## Data and Model Weights Setup

UniCure requires substantial datasets and pre-trained model weights that must be downloaded separately due to their size.

### Required Directory Structure

```mermaid
graph TD
    A["UniCure/"] --> B["data/"]
    A --> C["requirement/"]
    
    B --> D["lincs2020/<br/>LINCS L1000 dataset"]
    B --> E["sciplex/<br/>SciPlex dataset"] 
    B --> F["PTC/<br/>Perturbation dataset"]
    
    C --> G["model_weights/<br/>Pre-trained models"]
    C --> H["UCE_pretraining_files/<br/>Foundation model weights"]
    
    G --> I["best_model.rar<br/>(Extract required)"]
    
    H --> J["33l_8ep_1024t_1280.torch<br/>(4.2 GB)"]
    H --> K["all_tokens.torch<br/>(780 MB)"]
    H --> L["species_chrom.csv<br/>(12 KB)"]
```

Sources: [README.md:55-93]()

### Step 1: Download Core Data Folders

Download and replace the following directories in your UniCure installation:

1. **Data folder**: Contains LINCS, SciPlex, and PTC datasets
   - Download location: [Google Drive link from README]
   - Target path: `your_project_path/UniCure/data/`

2. **Requirement folder**: Contains pre-trained model weights and configurations  
   - Download location: [Google Drive link from README]
   - Target path: `your_project_path/UniCure/requirement/`

**Important**: Completely overwrite existing directories when copying these folders.

### Step 2: Extract Model Weights

After downloading the requirement folder:
```bash
cd requirement/model_weights/
unrar x best_model.rar
```

### Step 3: Download UCE Foundation Model Files

Download these files to `requirement/UCE_pretraining_files/`:

| File | Size | Purpose |
|------|------|---------|
| `33l_8ep_1024t_1280.torch` | 4.2 GB | UCE transformer weights |
| `all_tokens.torch` | 780 MB | Gene token embeddings |
| `species_chrom.csv` | 12 KB | Species chromosome mapping |

These files are available from the UCE Figshare repository referenced in the README.

Sources: [README.md:70-93]()

## Installation Verification

After completing the setup, verify that UniCure is properly installed and configured.

### Quick Test Verification

Run the system verification script:
```bash
python start_test.py
```

This script (`start_test.py`) performs basic system checks including:
- Environment dependencies verification
- GPU availability and memory checks  
- Model weight loading validation
- Basic inference pipeline testing

### Expected Directory Structure Validation

Confirm your installation matches this structure:
```
UniCure/
├── data/
│   ├── lincs2020/
│   ├── sciplex/ 
│   └── PTC/
├── requirement/
│   ├── model_weights/
│   │   └── [extracted model files]
│   └── UCE_pretraining_files/
│       ├── 33l_8ep_1024t_1280.torch
│       ├── all_tokens.torch
│       └── species_chrom.csv
├── start_test.py
├── main.py
├── environment.yml
└── environment_full.yml
```

Sources: [README.md:80-103]()

## Next Steps

Once installation is verified, you can proceed with:

### For Testing and Evaluation
- Run comprehensive tests using the procedures in [Testing and Validation](#5.1)
- Explore model inference capabilities

### For Full System Reproduction  
- Execute the complete training pipeline using [Training Workflows](#5.2)
- Run full reproduction with `python main.py`

### For Understanding the System
- Review the [System Architecture](#3) to understand UniCure's design
- Examine [Core Components](#4) for detailed technical information

### For Model Development
- Explore parameter-efficient fine-tuning approaches in [LoRA Implementation](#4.3.3)
- Review training procedures in [Training Framework](#4.3.1)

Sources: [README.md:95-102]()

---
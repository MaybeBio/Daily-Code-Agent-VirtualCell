# Installation and Setup

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [figures/model.png](figures/model.png)
- [readme.md](readme.md)

</details>



This page provides detailed instructions for installing and configuring CellFM, a foundation model for single-cell transcriptomics. For information about using CellFM for specific applications, please refer to the [Applications](#6) section.

## System Requirements

Before installing CellFM, ensure your system meets these requirements:

- Python 3.9
- Conda package manager
- Storage space for datasets and model weights
- For training: NVIDIA GPU or Ascend NPU (recommended for better performance)
- For inference: Standard CPU or basic GPU

## Environment Setup

CellFM runs in a dedicated conda environment. Create and activate this environment with:

```bash
conda create -n CellFM python=3.9
conda activate CellFM
```

## Required Dependencies

The following packages are required to run CellFM:

| Package | Version | Purpose |
|---------|---------|---------|
| mindspore | 2.2.10 | Deep learning framework used by CellFM |
| scanpy | 1.10 | Single-cell analysis toolkit |
| scib | 1.1.5 | Batch correction evaluation tool |

## Optional Dependencies

Depending on your specific use case, you may need these additional packages:

| Package | Purpose |
|---------|---------|
| gears | Gene expression analysis toolkit |
| torch | Required for certain functionalities |

## CellFM Installation Process

```mermaid
flowchart TD
    git["Git Clone Repository"] --> conda["Create Environment<br>conda create -n CellFM python=3.9"]
    conda --> activate["Activate Environment<br>conda activate CellFM"]
    activate --> dependencies["Install Dependencies<br>mindspore=2.2.10<br>scanpy=1.10<br>scib=1.1.5"]
    dependencies --> optional["Install Optional Dependencies<br>gears, torch"]
    optional --> datasets["Download Datasets<br>from Zenodo"]
    datasets --> model["Download Pre-trained Model<br>from Hugging Face"]
    model --> verify["Verify Installation"]
```

Sources: [readme.md:23-40]()

## Installation Steps

1. **Clone the repository**:
   ```bash
   git clone https://github.com/biomed-AI/CellFM.git
   cd CellFM
   ```

2. **Create and activate the conda environment**:
   ```bash
   conda create -n CellFM python=3.9
   conda activate CellFM
   ```

3. **Install required dependencies** (using conda or pip):
   ```bash
   # Example using pip
   pip install mindspore==2.2.10 scanpy==1.10 scib==1.1.5
   ```

4. **Install optional dependencies** if needed:
   ```bash
   pip install gears torch
   ```

5. **Download datasets** from [Zenodo](https://zenodo.org/records/15138665) and place them in a `datasets` directory in your workspace.

6. **Access pre-trained models** from [Hugging Face](https://huggingface.co/ShangguanNingyuan/CellFM/tree/main).

Sources: [readme.md:16-19](), [readme.md:23-40](), [readme.md:71-73]()

## Installation Components and Code Relationships

```mermaid
flowchart TD
    conda["conda environment<br>python=3.9"] --> ms["mindspore=2.2.10"]
    conda --> scanpy["scanpy=1.10"]
    conda --> scib["scib=1.1.5"]
    conda --> opt["Optional Packages<br>gears, torch"]
    
    ms --> train["train.py"]
    scanpy --> dataproc["data_process.py"]
    
    dataproc --> SCrna["SCrna class"]
    dataproc --> Prepare["Prepare class"]
    dataproc --> build["build_dataset function"]
    
    train --> node["1node_train.sh"]
    node --> scheduler["scheduler_sc100m.sh"]
    node --> worker["worker_sc100m.sh"]
```

Sources: [readme.md:33-40](), [data_process.py:105-140](), [data_process.py:19-103](), [data_process.py:142-203]()

## Data Preparation

Before using CellFM, you need to preprocess your scRNA-seq data:

1. Prepare data in h5 or h5ad format
2. Use the tutorial [process.ipynb](https://github.com/biomed-AI/CellFM/blob/main/tutorials/process.ipynb) for guidance
3. The preprocessing steps are implemented in [data_process.py]()

The `SCrna` class loads and initially processes data, while the `Prepare` class handles preprocessing steps like normalization, masking, and padding.

### Data Processing Pipeline

```mermaid
flowchart LR
    rawdata["Raw scRNA-seq<br>h5/h5ad files"] --> SCrna["SCrna class<br>Load data"]
    geneinfo["gene_info.csv"] --> SCrna
    
    SCrna --> filter["Filter cells/genes"]
    filter --> dataset["build_dataset()"]
    
    dataset --> separate["Prepare.seperate()<br>Get non-zero elements"]
    separate --> sample["Prepare.sample()<br>Sample data points"]
    sample --> compress["Prepare.compress()<br>Compress data"]
    compress --> normalize["Prepare.normalize()<br>Normalize values"]
    normalize --> mask["Prepare.mask()<br>Create attention masks"]
    mask --> pad["Prepare.pad_zero()<br>Add padding"]
    pad --> mindsporeDS["MindSpore Dataset<br>Ready for model input"]
```

Sources: [data_process.py:105-140](), [data_process.py:19-103](), [data_process.py:142-203](), [readme.md:43-45]()

## Basic Usage After Installation

After completing the installation and setup, you can use CellFM in the following ways:

### Training on a New Dataset

```bash
python train.py --data YOUR_DATASET --batch 4 --epoch 5 --load_pretrain [--fp16] [--lora LORA_RANK] [--workpath /DIR/TO/WORKSPACE]
```

Key parameters:
- `--data`: Dataset name (must be located in `/DIR/TO/WORKSPACE/datasets`)
- `--batch`: Batch size
- `--epoch`: Number of training epochs
- `--load_pretrain`: Load the pre-trained CellFM weights
- `--fp16`: (Optional) Use half-precision for training
- `--lora`: (Optional) Use LoRA with specified rank for fine-tuning
- `--workpath`: (Optional) Absolute path to workspace directory

Sources: [readme.md:47-63]()

### Distributed Training

For parallel training across multiple devices:

```bash
bash 1node_train.sh train 4 5 YOUR_DATASET
```

This will train on 8 devices, with each device handling a batch size of 4.

Sources: [readme.md:65-69](), [.ipynb_checkpoints/worker_sc100m-checkpoint.sh:1-42](), [.ipynb_checkpoints/scheduler_sc100m-checkpoint.sh:1-47]()

## Accessing Tutorials and Applications

After installation, explore CellFM's capabilities through the provided tutorials:

1. **Cell Annotation**:
   - [CellAnnotation](https://github.com/biomed-AI/CellFM/blob/main/tutorials/CellAnnotation)

2. **Gene Function Prediction**:
   - [BinaryclassGeneFunction.ipynb](https://github.com/biomed-AI/CellFM/blob/main/tutorials/BinaryclassGeneFunction.ipynb)
   - [MulticlassGeneFunction.ipynb](https://github.com/biomed-AI/CellFM/blob/main/tutorials/MulticlassGeneFunction.ipynb)

3. **Batch Effect Correction**:
   - [BatchIntegration.ipynb](https://github.com/biomed-AI/CellFM/blob/main/tutorials/BatchIntegration/BatchIntegration.ipynb)

4. **Gene Perturbation**:
   - [GenePerturbation.ipynb](https://github.com/biomed-AI/CellFM/blob/main/tutorials/Perturbation/GenePerturbation.ipynb)

5. **Cell-type lncRNA Identification**:
   - [IdentifyingCelltypelncRNAs.ipynb](https://github.com/biomed-AI/CellFM/blob/main/tutorials/IdentifyingCelltypelncRNAs.ipynb)

Sources: [readme.md:71-95]()

## Troubleshooting Common Installation Issues

| Issue | Possible Cause | Solution |
|-------|----------------|----------|
| Import error for mindspore | Incorrect version installed | Ensure you have installed mindspore 2.2.10 |
| Gene mapping error | Missing gene_info.csv | Make sure gene_info.csv is in the working directory |
| Dataset not found | Incorrect path | Place datasets in `/DIR/TO/WORKSPACE/datasets` directory |
| Memory errors during training | Batch size too large | Reduce batch size using `--batch` parameter |
| CUDA/GPU errors | Incompatible versions | Check CUDA version compatibility with mindspore/torch |

## Next Steps

After completing installation and setup, you can:
- Learn about CellFM's [Core Architecture](#2)
- Explore the [Data Processing](#3) steps in detail
- Try running the various [Applications](#6)
- Follow step-by-step [Tutorials](#7) for specific tasks

Sources: [readme.md:71-95]()

---
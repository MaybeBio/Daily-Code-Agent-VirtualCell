# Tutorials and Examples

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [get_model/config/finetune_tutorial.yaml](get_model/config/finetune_tutorial.yaml)
- [get_model/dataset/utils.py](get_model/dataset/utils.py)
- [tutorials/finetune_pbmc.ipynb](tutorials/finetune_pbmc.ipynb)
- [tutorials/finetune_pbmc_batac_eval.ipynb](tutorials/finetune_pbmc_batac_eval.ipynb)
- [tutorials/finetune_pbmc_lo.ipynb](tutorials/finetune_pbmc_lo.ipynb)
- [tutorials/infer_astrocyte.ipynb](tutorials/infer_astrocyte.ipynb)
- [tutorials/predict_atac.ipynb](tutorials/predict_atac.ipynb)
- [tutorials/prepare_pbmc.ipynb](tutorials/prepare_pbmc.ipynb)
- [tutorials/pretrain_pbmc.ipynb](tutorials/pretrain_pbmc.ipynb)

</details>



This page provides comprehensive step-by-step tutorials and practical examples for using the GET (General Expression Transformer) foundation model. These tutorials cover the complete workflow from data preprocessing to model training, finetuning, and inference across different genomic tasks.

The tutorials are designed to guide users through real-world applications using provided datasets including PBMC 10k multiome data and astrocyte data. For detailed information about the model architecture, see [Model System](#4). For configuration management details, see [Configuration System](#6).

## Tutorial Workflow Overview

```mermaid
flowchart TD
    A["Data Download"] --> B["prepare_pbmc.ipynb"]
    B --> C["Data Preprocessing"]
    C --> D{"Training Type?"}
    
    D --> E["finetune_pbmc.ipynb<br/>Finetuning"]
    D --> F["predict_atac.ipynb<br/>ATAC Prediction"] 
    D --> G["pretrain_pbmc.ipynb<br/>Continue Pretraining"]
    
    E --> H["Model Interpretation"]
    F --> I["Performance Analysis"]
    G --> J["Checkpoint Evaluation"]
    
    H --> K["infer_astrocyte.ipynb<br/>Inference Examples"]
    I --> K
    J --> K
    
    K --> L["GETHydraCellType Analysis"]
    L --> M["Visualization & Results"]
```

**Tutorial Data Flow and Components**

Sources: [README.md:35-43](), [tutorials/prepare_pbmc.ipynb:32-49](), [tutorials/finetune_pbmc.ipynb:7-26]()

## Configuration and Setup System

```mermaid
graph TB
    subgraph "Base Configuration"
        BC["finetune_tutorial.yaml"]
        BRC["base_region_zarr_config"]
        MC["model/GETRegionFinetune"]
        FC["finetune/v1_finetune"]
        MAC["machine/pc"]
    end
    
    subgraph "Tutorial Scripts"
        FT["finetune_pbmc.ipynb"]
        PP["prepare_pbmc.ipynb"]
        PA["predict_atac.ipynb"]
        PT["pretrain_pbmc.ipynb"]
        IA["infer_astrocyte.ipynb"]
    end
    
    subgraph "Core Functions"
        LC["load_config()"]
        RC["run_zarr()"]
        EC["export_config()"]
        LCY["load_config_from_yaml()"]
    end
    
    subgraph "Data Processing"
        ZP["zarr_path"]
        CT["celltypes"]
        LOC["leave_out_celltypes"]
        LOCH["leave_out_chromosomes"]
    end
    
    BC --> FT
    BC --> PA
    BC --> PT
    BC --> IA
    
    LC --> FT
    LC --> PA
    LC --> PT
    RC --> FT
    RC --> PA
    RC --> PT
    
    FT --> ZP
    FT --> CT
    FT --> LOC
    PA --> LOCH
```

**Configuration System for Tutorials**

Sources: [get_model/config/finetune_tutorial.yaml:1-62](), [tutorials/finetune_pbmc.ipynb:50-51](), [tutorials/predict_atac.ipynb:47-48]()

## Data Preprocessing Pipeline

The data preprocessing workflow transforms raw genomic data into formats suitable for GET model training. The primary tutorial `prepare_pbmc.ipynb` demonstrates processing PBMC 10k multiome data from 10x Genomics.

### Dataset Preparation Steps

| Step | Component | Purpose | Key Files |
|------|-----------|---------|-----------|
| 1 | Raw Data Download | Obtain Cell Ranger ARC processed data | `pbmc_granulocyte_sorted_10k_*` |
| 2 | Peak Processing | Handle ATAC-seq peaks and cCRE regions | `cCRE_hg38.tsv.gz` |
| 3 | Cell Type Annotation | Process RNA and ATAC modalities | `scanpy`, `snapatac2` |
| 4 | Data Conversion | Convert to Zarr format | `pbmc10k_multiome.zarr` |

The preprocessing utilizes several key functions from `get_model.dataset.utils`:

- `generate_paths()` - Creates file path dictionaries for different data types [get_model/dataset/utils.py:9-50]()
- Peak file handling with quantitative vs. binary ATAC modes [get_model/dataset/utils.py:29-32]()

### Cell Type Processing Workflow

```mermaid
flowchart LR
    A["Raw 10x Data"] --> B["scanpy.read_10x_h5()"]
    B --> C["Peak Extraction"]
    C --> D["Cell Type Filtering"]
    D --> E["Quality Control"]
    E --> F["Zarr Conversion"]
    F --> G["pbmc10k_multiome.zarr"]
    
    H["cCRE Regions"] --> I["Peak Union"]
    I --> C
    
    G --> J["RegionMotifDataset"]
    G --> K["Training Ready"]
```

**Cell Type Processing Pipeline**

Sources: [tutorials/prepare_pbmc.ipynb:104-143](), [tutorials/prepare_pbmc.ipynb:174-184](), [get_model/dataset/utils.py:28-50]()

## Model Training Examples

### Finetuning Workflow

The primary finetuning tutorial demonstrates adaptation of pretrained GET models to new cell types using LoRA (Low-Rank Adaptation).

#### Configuration Parameters

```python
# Key configuration elements from finetune_pbmc.ipynb
cfg.dataset.celltypes = ','.join(celltype_for_modeling)
cfg.dataset.leave_out_celltypes = 'cd4_tcm'
cfg.finetune.checkpoint = "./checkpoint-best.pth"
cfg.dataset.quantitative_atac = False  # Binary ATAC for interpretation
```

#### Training Process Flow

```mermaid
sequenceDiagram
    participant C as "Configuration"
    participant M as "Model Loading"
    participant D as "Data Module" 
    participant T as "Training Loop"
    participant E as "Evaluation"
    
    C->>M: load_config('finetune_tutorial_pbmc')
    M->>M: Load pretrained checkpoint
    M->>D: Setup RegionDataModule
    D->>D: Filter celltypes and chromosomes
    D->>T: Provide batched data
    T->>T: LoRA finetuning
    T->>E: Validation metrics
    E->>E: Save best checkpoint
```

**Finetuning Training Sequence**

### ATAC Prediction Training

The `predict_atac.ipynb` tutorial shows training models to predict chromatin accessibility from motif information alone.

#### Model Variants Comparison

| Model Type | Configuration | Purpose | Performance Metric |
|------------|---------------|---------|-------------------|
| `GETRegionFinetuneATAC` | Without pretrain | Baseline comparison | Pearson ~0.71 |
| `GETRegionFinetuneATAC` | With pretrain | Transfer learning | Pearson ~0.72 |
| `GETRegionPretrain` | Masked prediction | Self-supervised | Mask reconstruction |

Sources: [tutorials/predict_atac.ipynb:123-131](), [tutorials/predict_atac.ipynb:208-212](), [tutorials/pretrain_pbmc.ipynb:117-121]()

## Inference and Interpretation Examples

### Model Inference Pipeline

The inference workflow generates predictions and interpretability matrices for trained models using the prediction stage configuration.

```mermaid
flowchart TD
    A["Trained Model<br/>best.ckpt"] --> B["Stage: predict"]
    B --> C["leave_out_celltypes"]
    C --> D["run_zarr(cfg)"]
    D --> E["Jacobian Computation"]
    E --> F["Results Zarr"]
    F --> G["GETHydraCellType.from_config()"]
    G --> H["Analysis & Visualization"]
    
    I["gene_list: 'MYC,SOX10,SOX2,RET'"] --> D
    J["layer_names: ['region_embed']"] --> D
```

**Inference and Interpretation Workflow**

### Results Analysis Components

The `gcell` package provides analysis tools for interpreting model outputs:

- `GETHydraCellType` - Main interface for loading and analyzing results [tutorials/finetune_pbmc.ipynb:500-507]()
- Causal network analysis tools [tutorials/finetune_pbmc.ipynb:48-49]()
- Visualization utilities for motif interpretation

#### Interpretation Output Structure

| Component | Description | File Location |
|-----------|-------------|---------------|
| Predictions | Gene expression predictions | `{celltype}.zarr/predictions` |
| Jacobians | Motif-peak interaction matrices | `{celltype}.zarr/jacobians` |
| Embeddings | Layer representations | `{celltype}.zarr/embeddings` |
| Metadata | Gene and peak annotations | `{celltype}.zarr/metadata` |

Sources: [tutorials/finetune_pbmc.ipynb:194-230](), [tutorials/infer_astrocyte.ipynb:198-229](), [tutorials/finetune_pbmc_batac_eval.ipynb:194-204]()

## Environment and Data Setup

### Installation Methods

The tutorials support multiple installation approaches:

| Method | Command | Use Case |
|--------|---------|----------|
| Pip | `pip install git+https://github.com/GET-Foundation/get_model.git@master` | Model package only |
| Conda | `mamba env create -f env.yml` | Full environment |
| Docker | `docker pull fuxialexander/get_model:latest` | Containerized setup |

### Required Data Downloads

Key datasets for tutorial completion:

```bash
# Tutorial data
wget https://zenodo.org/records/14614947/files/astrocyte.zarr.tar
wget https://zenodo.org/records/14915449/files/pbmc10k_multiome.zarr.tar

# Pretrained checkpoints
aws s3 cp s3://2023-get-xf2217/get_demo/checkpoints/...
```

### Tutorial Execution Notes

- **Mac Users**: Use Jupyter notebook interface rather than VSCode interactive Python [tutorials/finetune_pbmc.ipynb:25-26]()
- **GPU Memory**: Adjust `batch_size` based on available VRAM [tutorials/finetune_pbmc.ipynb:127]()
- **Validation Speed**: Some metrics computation may be slower on MPS acceleration [tutorials/predict_atac.ipynb:164-166]()

Sources: [README.md:50-139](), [tutorials/finetune_pbmc.ipynb:73-76](), [tutorials/infer_astrocyte.ipynb:87-95]()

---
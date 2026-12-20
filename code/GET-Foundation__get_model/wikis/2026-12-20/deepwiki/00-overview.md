# Overview

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
- [MANIFEST.in](MANIFEST.in)
- [README.md](README.md)
- [get_model/config/__init__.py](get_model/config/__init__.py)
- [get_model/config/finetune_tutorial.yaml](get_model/config/finetune_tutorial.yaml)
- [get_model/dataset/utils.py](get_model/dataset/utils.py)
- [pyproject.toml](pyproject.toml)
- [tutorials/finetune_pbmc.ipynb](tutorials/finetune_pbmc.ipynb)
- [tutorials/finetune_pbmc_batac_eval.ipynb](tutorials/finetune_pbmc_batac_eval.ipynb)
- [tutorials/finetune_pbmc_lo.ipynb](tutorials/finetune_pbmc_lo.ipynb)
- [tutorials/infer_astrocyte.ipynb](tutorials/infer_astrocyte.ipynb)
- [tutorials/predict_atac.ipynb](tutorials/predict_atac.ipynb)
- [tutorials/prepare_pbmc.ipynb](tutorials/prepare_pbmc.ipynb)
- [tutorials/pretrain_pbmc.ipynb](tutorials/pretrain_pbmc.ipynb)

</details>



The GET (General Expression Transformer) repository implements a foundation model for predicting transcription across human cell types. This system provides a transformer-based architecture that processes genomic sequences, motif information, and chromatin accessibility data to predict gene expression patterns and perform genomic analysis tasks.

The repository encompasses the complete machine learning pipeline from data preprocessing through model training to inference and interpretation. For specific information about individual components, see [Architecture](#2) for the model design, [Dataset System](#3) for data handling, [Model System](#4) for neural network components, and [Training and Inference](#5) for the ML pipeline.

## System Architecture Overview

The GET model system is built around several interconnected subsystems that handle the complete genomic ML workflow:

```mermaid
graph TB
    subgraph "Core Components"
        BaseGETModel["BaseGETModel<br/>get_model.model.base_model"]
        GETTransformer["GETTransformer<br/>get_model.model.get_model"]
        MotifScanner["MotifScanner<br/>get_model.model.motif_scan"]
    end
    
    subgraph "Data Pipeline"
        RegionMotifDataset["RegionMotifDataset<br/>get_model.dataset.zarr_dataset"]
        Collate["collate_func_region<br/>get_model.dataset.collate"]
        DataModule["GETDataModule<br/>get_model.dataset.dataset"]
    end
    
    subgraph "Training System"
        LitModel["LitModel<br/>get_model.model.lit_model"]
        Trainer["PyTorch Lightning Trainer"]
        ConfigSystem["Hydra Configuration<br/>get_model.config"]
    end
    
    subgraph "Execution"
        RunRegion["run_zarr<br/>get_model.run_region"]
        RunScripts["debug scripts<br/>get_model.debug/"]
    end
    
    RegionMotifDataset --> Collate
    Collate --> DataModule
    BaseGETModel --> GETTransformer
    GETTransformer --> MotifScanner
    DataModule --> LitModel
    BaseGETModel --> LitModel
    ConfigSystem --> LitModel
    ConfigSystem --> DataModule
    LitModel --> Trainer
    Trainer --> RunRegion
    RunScripts --> RunRegion
```

Sources: [README.md:1-200](), [get_model/run_region.py:1-50](), [get_model/model/base_model.py:1-50]()

## Data Processing Architecture

The system processes genomic data through a structured pipeline that converts raw sequencing data into model-ready tensors:

```mermaid
flowchart TD
    subgraph "Raw Data Sources"
        BED["BED files<br/>genomic intervals"]
        FASTA["FASTA files<br/>DNA sequences"]
        H5["H5 files<br/>expression matrices"]
        Fragments["Fragment files<br/>ATAC-seq"]
    end
    
    subgraph "Preprocessing"
        PrepUtils["preprocess_utils<br/>get_model.dataset.preprocess_utils"]
        BedTools["bedtools operations"]
        Tabix["tabix queries"]
    end
    
    subgraph "Storage Layer"
        ZarrArchives["Zarr Archives<br/>.zarr format"]
        NPZFiles["NPZ Files<br/>.natac.npz, .watac.npz"]
    end
    
    subgraph "Dataset Loading"
        RegionMotifDataset2["RegionMotifDataset<br/>zarr_dataset.py:200-400"]
        RegionDataset["RegionDataset<br/>zarr_dataset.py:50-200"]
        Collation["collate_func_region<br/>collate.py:1-100"]
    end
    
    BED --> PrepUtils
    FASTA --> PrepUtils
    H5 --> PrepUtils
    Fragments --> PrepUtils
    
    PrepUtils --> BedTools
    PrepUtils --> Tabix
    
    BedTools --> ZarrArchives
    Tabix --> ZarrArchives
    PrepUtils --> NPZFiles
    
    ZarrArchives --> RegionMotifDataset2
    NPZFiles --> RegionDataset
    
    RegionMotifDataset2 --> Collation
    RegionDataset --> Collation
```

Sources: [get_model/dataset/zarr_dataset.py:1-50](), [get_model/dataset/collate.py:1-50](), [get_model/dataset/utils.py:9-50](), [tutorials/prepare_pbmc.ipynb:1-100]()

## Model Component Architecture

The GET model implements a modular transformer-based architecture with specialized components for genomic sequence processing:

```mermaid
graph TB
    subgraph "Model Hierarchy"
        BaseGETModel2["BaseGETModel<br/>base_model.py:50-100"]
        GETFinetune["GETFinetune<br/>Inherits BaseGETModel"]
        GETPretrain["GETPretrain<br/>Inherits BaseGETModel"]
        GETRegion["GETRegion variants<br/>Region-level models"]
    end
    
    subgraph "Core Processing Components"
        MotifScanner2["MotifScanner<br/>motif_scan.py:Conv1D"]
        RegionEmbed["RegionEmbed<br/>region_embed.py"]
        GETTransformer2["GETTransformer<br/>get_model.py:transformer"]
    end
    
    subgraph "Pooling Mechanisms"
        SplitPool["SplitPool<br/>Basic pooling"]
        ATACSplitPool["ATACSplitPool<br/>ATAC integration"]
        ConvPool["ConvPool<br/>Dilated convolutions"]
    end
    
    subgraph "Task-Specific Heads"
        ExpressionHead["ExpressionHead<br/>gene_head.py"]
        ATACHead["ATACHead<br/>atac_head.py"]
        MaskHead["MaskHead<br/>Self-supervised"]
    end
    
    BaseGETModel2 --> GETFinetune
    BaseGETModel2 --> GETPretrain
    BaseGETModel2 --> GETRegion
    
    MotifScanner2 --> ATACSplitPool
    ATACSplitPool --> RegionEmbed
    RegionEmbed --> GETTransformer2
    
    GETTransformer2 --> ExpressionHead
    GETTransformer2 --> ATACHead
    GETTransformer2 --> MaskHead
    
    GETFinetune --> MotifScanner2
    GETFinetune --> GETTransformer2
    GETFinetune --> ExpressionHead
```

Sources: [get_model/model/base_model.py:1-100](), [get_model/model/get_model.py:1-100](), [get_model/model/motif_scan.py:1-50]()

## Configuration and Execution Flow

The system uses Hydra for configuration management, enabling flexible experiment setup and execution:

```mermaid
flowchart LR
    subgraph "Configuration Layer"
        BaseConfig["base_region_zarr_config<br/>get_model/config/"]
        ModelConfigs["model/*.yaml<br/>GETRegionFinetune, etc."]
        DatasetConfigs["dataset/*.yaml"]
        MachineConfigs["machine/*.yaml"]
    end
    
    subgraph "Runtime Configuration"
        LoadConfig["load_config()<br/>config.py:100-150"]
        HydraConfig["@hydra.main<br/>decorator"]
        ConfigClass["Config dataclasses<br/>config.py:1-100"]
    end
    
    subgraph "Execution Entry Points"
        RunRegion2["run_zarr()<br/>run_region.py:200-300"]
        DebugScripts["debug_run_region.py<br/>get_model/debug/"]
        Tutorials["Tutorial notebooks<br/>tutorials/*.ipynb"]
    end
    
    BaseConfig --> LoadConfig
    ModelConfigs --> LoadConfig
    DatasetConfigs --> LoadConfig
    MachineConfigs --> LoadConfig
    
    LoadConfig --> ConfigClass
    ConfigClass --> HydraConfig
    
    HydraConfig --> RunRegion2
    RunRegion2 --> DebugScripts
    RunRegion2 --> Tutorials
```

Sources: [get_model/config/config.py:1-200](), [get_model/config/finetune_tutorial.yaml:1-62](), [get_model/run_region.py:1-50](), [tutorials/finetune_pbmc.ipynb:1-100]()

## Key Features and Capabilities

The GET model system supports several genomic analysis modes:

| Mode | Purpose | Key Components | Configuration |
|------|---------|----------------|---------------|
| **Finetuning** | Adapt pretrained models to new cell types | `GETFinetune`, LoRA adapters | `finetune_tutorial.yaml` |
| **Pretraining** | Self-supervised learning on genomic sequences | `GETPretrain`, mask prediction | `GETRegionPretrain` |
| **Inference** | Generate predictions and interpretations | Jacobian computation, attention | `stage='predict'` |
| **ATAC Prediction** | Chromatin accessibility modeling | `ATACHead`, motif scanning | `GETRegionFinetuneATAC` |

The system processes multiple data modalities including DNA sequences, transcription factor motifs, chromatin accessibility (ATAC-seq), and gene expression data to provide comprehensive genomic analysis capabilities.

Sources: [tutorials/finetune_pbmc.ipynb:100-200](), [tutorials/predict_atac.ipynb:1-100](), [get_model/config/finetune_tutorial.yaml:1-62](), [README.md:140-200]()

---
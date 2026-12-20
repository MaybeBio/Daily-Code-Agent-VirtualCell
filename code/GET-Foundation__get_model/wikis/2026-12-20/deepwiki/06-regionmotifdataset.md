# RegionMotifDataset

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/dataset/collate.py](get_model/dataset/collate.py)
- [get_model/dataset/zarr_dataset.py](get_model/dataset/zarr_dataset.py)

</details>



This document covers the RegionMotifDataset system, which provides PyTorch dataset classes for loading genomic data from Zarr archives. The RegionMotifDataset is the primary dataset interface for the GET model, handling multi-modal genomic data including motif scans, gene expression, and chromatin accessibility data.

For information about data collation and batch processing, see [Data Collation and Processing](#3.2). For dataset configuration options, see [Dataset Configuration](#3.3).

## Architecture Overview

The RegionMotifDataset system consists of several interconnected classes that handle data loading, preprocessing, and sampling from Zarr-based genomic archives.

### Class Hierarchy and Dependencies

```mermaid
graph TB
    subgraph "Dataset Classes"
        RMD["RegionMotifDataset<br/>zarr_dataset.py:996"]
        IRMD["InferenceRegionMotifDataset<br/>zarr_dataset.py:1187"]
        RD["RegionDataset<br/>zarr_dataset.py:139"]
        IRD["InferenceRegionDataset<br/>zarr_dataset.py:572"]
    end
    
    subgraph "Data Management"
        RM["RegionMotif<br/>zarr_dataset.py:880"]
        RMC["RegionMotifConfig<br/>zarr_dataset.py:869"]
    end
    
    subgraph "Storage Backend"
        ZG["zarr.Group<br/>Zarr Archives"]
        NPZ["NPZ Files<br/>Legacy Format"]
    end
    
    subgraph "Utilities"
        CS["_chromosome_splitter<br/>zarr_dataset.py:29"]
        GGO["get_gencode_obj<br/>zarr_dataset.py:120"]
    end
    
    RMD --> RM
    IRMD --> RMD
    RM --> RMC
    RM --> ZG
    RD --> NPZ
    IRD --> RD
    RMD --> CS
    IRMD --> GGO
    
    RMD --> PYTORCH["torch.utils.data.Dataset"]
    RD --> PYTORCH
```

Sources: [get_model/dataset/zarr_dataset.py:869-1326]()

### Data Flow Architecture

```mermaid
flowchart TD
    subgraph "Raw Data Storage"
        ZF["Zarr Files<br/>.zarr archives"]
        ZF --> ZG["zarr.open_group()"]
    end
    
    subgraph "RegionMotif Data Loader"
        ZG --> RM["RegionMotif class"]
        RM --> PD["peaks DataFrame"]
        RM --> MD["motif_data array"]
        RM --> AD["atpm array"]
        RM --> ED["expression arrays"]
    end
    
    subgraph "Dataset Sampling"
        PD --> SS["setup() method"]
        SS --> SI["sample_indices list"]
        SI --> GI["__getitem__()"]
    end
    
    subgraph "Data Processing"
        GI --> ND["normalized_data"]
        GI --> TD["target_data"]
        GI --> MD_OUT["mask data"]
    end
    
    subgraph "Output Batch"
        ND --> BATCH["batch dict"]
        TD --> BATCH
        MD_OUT --> BATCH
        BATCH --> CF["collate functions"]
    end
```

Sources: [get_model/dataset/zarr_dataset.py:880-1171]()

## Data Structure and Storage Format

The RegionMotifDataset loads data from Zarr archives with a specific organizational structure that contains motif scans, expression data, and chromatin accessibility measurements.

### Zarr Archive Organization

| Data Type | Path Pattern | Description |
|-----------|--------------|-------------|
| Motif Data | `data` | Main motif scan matrix (peaks × motifs) |
| Peak Names | `peak_names` | Genomic coordinate strings |
| Motif Names | `motif_names` | TF motif identifiers |
| ATAC Data | `atpm/{celltype}` | Accessibility measurements per cell type |
| Expression | `expression_positive/{celltype}` | Positive strand expression |
| Expression | `expression_negative/{celltype}` | Negative strand expression |
| TSS Data | `tss/{celltype}` | Transcription start site indicators |
| Gene Info | `gene_idx_info_*` | Gene metadata arrays |

Sources: [get_model/dataset/zarr_dataset.py:883-959]()

### RegionMotif Data Loading

The `RegionMotif` class handles the loading and preprocessing of data from individual Zarr archives:

```mermaid
graph LR
    subgraph "RegionMotif Initialization"
        CFG["RegionMotifConfig"] --> RM["RegionMotif.__init__()"]
        RM --> ZDS["zarr.open_group()"]
    end
    
    subgraph "Data Arrays"
        ZDS --> DATA["data array<br/>peaks × motifs"]
        ZDS --> PEAKS["peak_names array"]
        ZDS --> MOTIFS["motif_names array"]
    end
    
    subgraph "Cell Type Specific"
        ZDS --> ATPM["atpm/{celltype}"]
        ZDS --> EXPR_POS["expression_positive/{celltype}"]
        ZDS --> EXPR_NEG["expression_negative/{celltype}"]
        ZDS --> TSS_DATA["tss/{celltype}"]
    end
    
    subgraph "Processing"
        DATA --> NORM["normalized_data property"]
        PEAKS --> PDF["peaks DataFrame"]
        ATPM --> FILTER["drop_zero_atpm filtering"]
    end
```

Sources: [get_model/dataset/zarr_dataset.py:880-959]()

## Dataset Initialization and Configuration

RegionMotifDataset supports flexible configuration for different training and inference scenarios through constructor parameters and automatic cell type discovery.

### Constructor Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `zarr_path` | str/list | Required | Path(s) to Zarr archives |
| `celltypes` | str | None | Comma-separated cell types |
| `num_region_per_sample` | int | 1000 | Regions per training sample |
| `sampling_step` | int | 50 | Step size for region sampling |
| `leave_out_chromosomes` | str | None | Chromosomes for validation |
| `leave_out_celltypes` | str | None | Cell types for validation |
| `is_train` | bool | True | Training vs validation mode |
| `quantitative_atac` | bool | False | Use quantitative ATAC signal |
| `drop_zero_atpm` | bool | True | Filter zero accessibility peaks |

Sources: [get_model/dataset/zarr_dataset.py:996-1011]()

### Cell Type Discovery and Filtering

```mermaid
flowchart TD
    subgraph "Cell Type Discovery"
        ZP["zarr_path list"] --> ZR["zarr.open() per path"]
        ZR --> AC["available_celltypes"]
        AC --> REQ["requested celltypes"]
    end
    
    subgraph "Cell Type Filtering"
        REQ --> TRAIN_FILTER["is_train filtering"]
        REQ --> LOC_FILTER["leave_out_celltypes filtering"]
        TRAIN_FILTER --> FC["final celltypes"]
        LOC_FILTER --> FC
    end
    
    subgraph "RegionMotif Loading"
        FC --> LRM["_load_region_motifs()"]
        LRM --> RM_DICT["region_motifs dict"]
    end
```

Sources: [get_model/dataset/zarr_dataset.py:1016-1085]()

## Data Sampling Strategies

The dataset implements different sampling strategies for training and inference, with support for chromosome-based data splitting and gene-centric sampling.

### Training Sample Generation

The `setup()` method generates training samples by sliding windows across chromosomes:

```mermaid
graph TD
    subgraph "Setup Process"
        SETUP["setup() method"] --> LOOP_CT["Loop: celltypes"]
        LOOP_CT --> LOOP_CHR["Loop: chromosomes"]
        LOOP_CHR --> LOOP_WIN["Loop: sliding windows"]
    end
    
    subgraph "Window Sampling"
        LOOP_WIN --> SHIFT["Random shift ± step//2"]
        SHIFT --> BOUNDS["Check bounds & length"]
        BOUNDS --> VALID{"Valid sample?"}
        VALID -->|Yes| ADD["Add to sample_indices"]
        VALID -->|No| SKIP["Skip sample"]
    end
    
    subgraph "Sample Index Structure"
        ADD --> SI["(celltype, start_idx, end_idx)"]
    end
```

Sources: [get_model/dataset/zarr_dataset.py:1087-1115]()

### Inference Sample Generation (Gene-Centric)

`InferenceRegionMotifDataset` uses a gene-centric approach, centering samples on transcription start sites:

```mermaid
flowchart TD
    subgraph "Gene-Centric Setup"
        GENE_LIST["gene_list filter"] --> GENE_LOOP["Loop: genes"]
        GENE_LOOP --> TSS_LOOP["Loop: TSS sites per gene"]
    end
    
    subgraph "TSS-Centered Sampling"
        TSS_LOOP --> CENTER["Center on TSS position"]
        CENTER --> HALF_WIN["± num_region_per_sample//2"]
        HALF_WIN --> GENE_INFO["Store gene metadata"]
    end
    
    subgraph "Enhanced Sample Structure"
        GENE_INFO --> SI_DICT["{celltype, start_idx, end_idx,<br/>gene_name, strand, tss_idx,<br/>tss_peaks, chromosome, peak_coord}"]
    end
```

Sources: [get_model/dataset/zarr_dataset.py:1202-1261]()

## Data Access and Batch Formation

The `__getitem__` method transforms raw zarr data into model-ready tensors with appropriate preprocessing and masking.

### Standard Dataset Item Structure

```mermaid
graph LR
    subgraph "Data Retrieval"
        IDX["index"] --> SI["sample_indices[index]"]
        SI --> RM["region_motifs[celltype]"]
    end
    
    subgraph "Data Processing"
        RM --> NORM["normalized_data[start:end]"]
        RM --> EXPR["expression data[start:end]"]
        RM --> ATAC_DATA["atpm[start:end]"]
    end
    
    subgraph "Feature Construction"
        NORM --> CONCAT["Concatenate motif + ATAC"]
        ATAC_DATA --> CONCAT
        EXPR --> TARGET["Target matrix construction"]
    end
    
    subgraph "Output Dictionary"
        CONCAT --> BATCH_DICT["batch dict"]
        TARGET --> BATCH_DICT
        BATCH_DICT --> RM_KEY["region_motif"]
        BATCH_DICT --> MASK_KEY["mask"]
        BATCH_DICT --> EXP_KEY["exp_label"]
        BATCH_DICT --> META_KEY["metadata keys"]
    end
```

Sources: [get_model/dataset/zarr_dataset.py:1119-1171]()

### Batch Dictionary Schema

| Key | Type | Shape | Description |
|-----|------|-------|-------------|
| `region_motif` | float32 | (regions, features) | Motif scans + ATAC signal |
| `mask` | varies | (regions,) | TSS indicators or random mask |
| `exp_label` | float32 | (regions, 2) | Expression positive/negative |
| `atpm` | float32 | (regions, 1) | ATAC accessibility |
| `chromosome` | str | scalar | Chromosome identifier |
| `peak_coord` | int | (regions, 2) | Start/end coordinates |
| `celltype` | str | scalar | Cell type identifier |

Sources: [get_model/dataset/zarr_dataset.py:1161-1170]()

## Integration with Training Pipeline

The RegionMotifDataset integrates with the broader GET training system through collation functions and data modules.

### Collation Integration

```mermaid
flowchart LR
    subgraph "Dataset Output"
        RMD["RegionMotifDataset"] --> BATCH_LIST["List[batch_dict]"]
    end
    
    subgraph "Collation Processing"
        BATCH_LIST --> COLLATE["collate functions"]
        COLLATE --> TORCH_BATCH["PyTorch tensors"]
    end
    
    subgraph "Training Integration"
        TORCH_BATCH --> DATALOADER["DataLoader"]
        DATALOADER --> MODEL["GET Model"]
    end
```

Sources: [get_model/dataset/collate.py:52-58](), [get_model/dataset/zarr_dataset.py:1161-1171]()

The dataset's batch dictionary format is designed to work seamlessly with the collation functions defined in the data processing pipeline, enabling efficient batching and tensor conversion for model training.

Sources: [get_model/dataset/zarr_dataset.py:869-1326](), [get_model/dataset/collate.py:1-204]()

---
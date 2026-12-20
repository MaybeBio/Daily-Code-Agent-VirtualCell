# Dataset System

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/dataset/collate.py](get_model/dataset/collate.py)
- [get_model/dataset/zarr_dataset.py](get_model/dataset/zarr_dataset.py)

</details>



The Dataset System is responsible for loading, preprocessing, and managing genomic data for the GET (General Expression Transformer) foundation model. This system handles multi-modal genomic datasets including gene expression, chromatin accessibility (ATAC-seq), and transcription factor binding motifs across different cell types and genomic regions.

For information about model architecture components that consume this data, see [Model System](#4). For training pipeline integration, see [Training and Inference](#5).

## Overview

The dataset system provides two main storage approaches: modern Zarr-based datasets for efficient genomic data access, and legacy NPZ-based datasets for backward compatibility. The system supports both region-centric training (random genomic windows) and gene-centric inference (TSS-focused regions) workflows.

```mermaid
graph TB
    subgraph "Data Storage Backends"
        ZS["Zarr Storage<br/>RegionMotifDataset"]
        NS["NPZ Storage<br/>RegionDataset"]
    end
    
    subgraph "Dataset Classes"
        RMD["RegionMotifDataset<br/>Main training dataset"]
        IRMD["InferenceRegionMotifDataset<br/>Gene-centric inference"]
        RD["RegionDataset<br/>Legacy NPZ support"]
        IRD["InferenceRegionDataset<br/>Legacy inference"]
        MPR["MPRADataset<br/>MPRA experiments"]
    end
    
    subgraph "Data Processing"
        RM["RegionMotif<br/>Cell-type data handler"]
        CS["_chromosome_splitter<br/>Train/test splitting"]
        GG["get_gencode_obj<br/>Gene annotation"]
    end
    
    subgraph "Collation Functions"
        BDL["batch_dict_list_to_dict<br/>Basic collation"]
        GRC["get_rev_collate_fn<br/>Main collation"]
        GPC["get_perturb_collate_fn<br/>Perturbation collation"]
        EC["everything_collate<br/>Mixed datasets"]
    end
    
    ZS --> RMD
    ZS --> IRMD
    NS --> RD
    NS --> IRD
    
    RMD --> RM
    IRMD --> RM
    
    RMD --> CS
    IRMD --> CS
    RD --> CS
    IRD --> CS
    
    IRMD --> GG
    IRD --> GG
    
    RMD --> GRC
    IRMD --> GRC
    RD --> GRC
    IRD --> GRC
    MPR --> GRC
    
    style ZS fill:#ffecb3
    style RMD fill:#e1f5fe
    style GRC fill:#f3e5f5
```

**Sources**: [get_model/dataset/zarr_dataset.py:1-1327](), [get_model/dataset/collate.py:1-204]()

## Zarr-Based Datasets

The modern dataset implementation uses Zarr for efficient storage and access of genomic data across multiple cell types and genomic regions.

### RegionMotifDataset

The primary dataset class for training, `RegionMotifDataset` loads data from Zarr archives containing motif binding predictions, chromatin accessibility, and gene expression data.

```mermaid
graph TB
    subgraph "RegionMotifDataset Workflow"
        Init["__init__<br/>zarr_path, celltypes, params"]
        LRM["_load_region_motifs<br/>Create RegionMotif instances"]
        Setup["setup<br/>Generate sample indices"]
        GetItem["__getitem__<br/>Return sample data"]
    end
    
    subgraph "RegionMotif Components"
        CFG["RegionMotifConfig<br/>root, data, celltype"]
        ZG["zarr.open_group<br/>Load zarr data"]
        PD["normalized_data<br/>Motif binding scores"]
        ATPM["atpm<br/>Chromatin accessibility"]
        EXP["expression_positive/negative<br/>Gene expression"]
        TSS["tss<br/>TSS indicators"]
    end
    
    subgraph "Data Processing"
        PP["_process_peaks<br/>Parse genomic coordinates"]
        LCD["_load_celltype_data<br/>Load cell-specific data"]
        CS["_chromosome_splitter<br/>Train/test split"]
    end
    
    Init --> LRM
    LRM --> CFG
    CFG --> ZG
    ZG --> PD
    ZG --> ATPM
    ZG --> EXP
    ZG --> TSS
    
    LRM --> PP
    LRM --> LCD
    LRM --> Setup
    Setup --> CS
    Setup --> GetItem
    
    style Init fill:#e1f5fe
    style ZG fill:#ffecb3
    style Setup fill:#f3e5f5
```

**Key Methods:**

| Method | Purpose | Parameters |
|--------|---------|------------|
| `__init__` | Initialize dataset with Zarr paths and configuration | `zarr_path`, `celltypes`, `num_region_per_sample`, `leave_out_chromosomes` |
| `_load_region_motifs` | Create `RegionMotif` instances for each cell type | Returns `Dict[str, RegionMotif]` |
| `setup` | Generate sample indices for training regions | Uses `sampling_step` and chromosome filtering |
| `__getitem__` | Return formatted sample data | Returns dict with `region_motif`, `mask`, `exp_label`, etc. |

**Sources**: [get_model/dataset/zarr_dataset.py:996-1171](), [get_model/dataset/zarr_dataset.py:880-993](), [get_model/dataset/zarr_dataset.py:870-878]()

### InferenceRegionMotifDataset

Specialized dataset for gene-centric inference, focusing on transcription start sites (TSS) rather than random genomic regions.

```mermaid
graph TB
    subgraph "Gene-Centric Setup"
        GL["gene_list<br/>Target genes for inference"]
        GO["gencode_obj<br/>Gene annotation object"]
        GII["gene_idx_info<br/>Gene index information"]
    end
    
    subgraph "TSS-Focused Sampling"
        GLoop["Gene loop<br/>For each gene in gene_list"]
        TSSLoop["TSS loop<br/>For each TSS of gene"]
        Center["TSS-centered regions<br/>±num_region_per_sample/2"]
        SI["sample_indices<br/>Store gene metadata"]
    end
    
    subgraph "Sample Data"
        GN["gene_name<br/>Target gene identifier"]
        Strand["strand<br/>Gene orientation"]
        TSSP["tss_peaks<br/>All TSS positions"]
        PC["peak_coord<br/>Genomic coordinates"]
        Chrom["chromosome<br/>Chromosome identifier"]
    end
    
    GL --> GLoop
    GO --> GII
    GII --> GLoop
    GLoop --> TSSLoop
    TSSLoop --> Center
    Center --> SI
    SI --> GN
    SI --> Strand
    SI --> TSSP
    SI --> PC
    SI --> Chrom
    
    style GL fill:#e1f5fe
    style Center fill:#f3e5f5
    style SI fill:#ffecb3
```

**Sources**: [get_model/dataset/zarr_dataset.py:1187-1327](), [get_model/dataset/zarr_dataset.py:120-137]()

## Legacy NPZ Datasets

Backward-compatible dataset classes for existing NPZ-format data files.

### RegionDataset

The legacy dataset class loads data from NPZ files with sparse matrix storage for peak data and expression targets.

**Key Features:**
- Sparse matrix handling with `coo_matrix` and `csr_matrix`
- Cell type and chromosome filtering via `_cell_splitter` and `_chromosome_splitter`  
- Expression-ATAC coupling with `EXPRESSION_ATAC_CUTOFF` threshold
- Random region sampling with configurable `sampling_step`

**Sources**: [get_model/dataset/zarr_dataset.py:139-504](), [get_model/dataset/zarr_dataset.py:262-338](), [get_model/dataset/zarr_dataset.py:29-54]()

## Data Collation System

The collation system handles batch assembly, data augmentation, and format conversion for training.

### Main Collation Functions

```mermaid
graph LR
    subgraph "Collation Pipeline"
        BDL["batch_dict_list_to_dict<br/>List[Dict] → Dict[List]"]
        GRC["get_rev_collate_fn<br/>Main collation logic"]
        RC["rev_comp<br/>Reverse complement"]
        Pad["Padding<br/>Max sequence length"]
        Mask["Mask generation<br/>Self-supervised learning"]
    end
    
    subgraph "Data Types"
        ST["sample_track<br/>Signal tracks"]
        SPS["sample_peak_sequence<br/>DNA sequences"]  
        CP["celltype_peaks<br/>Peak coordinates"]
        EL["exp_label<br/>Expression targets"]
        APF["additional_peak_features<br/>ATAC, motifs"]
    end
    
    subgraph "Output Tensors"
        STT["sample_track tensor<br/>Batched signals"]
        SPST["sample_peak_sequence tensor<br/>Batched sequences"]
        MT["mask tensor<br/>Training masks"]
        ELT["exp_label tensor<br/>Expression targets"]
    end
    
    BDL --> GRC
    GRC --> RC
    GRC --> Pad
    GRC --> Mask
    
    ST --> STT
    SPS --> SPST
    CP --> MT
    EL --> ELT
    APF --> ELT
    
    style BDL fill:#e1f5fe
    style GRC fill:#f3e5f5
    style RC fill:#ffecb3
```

**Key Functions:**

| Function | Purpose | Input | Output |
|----------|---------|-------|--------|
| `batch_dict_list_to_dict` | Restructure batch format | `List[Dict]` | `Dict[List]` |
| `get_rev_collate_fn` | Main collation with padding/masking | Raw batch data | Formatted tensors |
| `rev_comp` | Data augmentation | Sequence + signal | Reversed versions |
| `get_perturb_collate_fn` | Perturbation experiments | WT/MUT pairs | Paired batches |

**Sources**: [get_model/dataset/collate.py:52-58](), [get_model/dataset/collate.py:61-185](), [get_model/dataset/collate.py:9-19](), [get_model/dataset/collate.py:188-194]()

## Data Splitting and Configuration

The system provides flexible chromosome-based and cell-type-based data splitting for training and validation.

### Chromosome Splitting

The `_chromosome_splitter` function enables genomic coordinate-based train/test splits to avoid data leakage:

**Parameters:**
- `all_chromosomes`: Available chromosomes in dataset
- `leave_out_chromosomes`: Chromosomes reserved for validation/testing
- `is_train`: Whether generating training or validation data

**Behavior:**
- Training: Uses all chromosomes except `leave_out_chromosomes`
- Validation/Testing: Uses only `leave_out_chromosomes` (if specified)

### Cell Type Filtering

The `_cell_splitter` method in legacy datasets handles cell type inclusion/exclusion based on metadata:

**Features:**
- Expression data filtering (`expression == "True"`)
- Data type selection (fetal, adult, etc.)
- Cell type leave-out for cross-cell-type validation

**Sources**: [get_model/dataset/zarr_dataset.py:29-54](), [get_model/dataset/zarr_dataset.py:262-338]()

## Specialized Datasets

### MPRADataset

Handles Massively Parallel Reporter Assay (MPRA) data for regulatory element testing.

**Key Features:**
- Inherits from `RegionDataset` for base functionality
- MPRA-specific data loading from feather files
- Focus region insertion for reporter elements
- Pre-sampled indices for efficient access

### Data Format Support

The system supports multiple genomic data formats:

| Format | Usage | Classes |
|--------|-------|---------|
| Zarr | Modern genomic archives | `RegionMotifDataset`, `InferenceRegionMotifDataset` |
| NPZ | Legacy sparse matrices | `RegionDataset`, `InferenceRegionDataset` |
| Feather | Gene expression tables | `InferenceRegionDataset`, `MPRADataset` |
| CSV/BED | Peak annotations | All dataset classes |
| HDF5 | Alternative expression storage | Legacy support |

**Sources**: [get_model/dataset/zarr_dataset.py:506-570](), [get_model/dataset/zarr_dataset.py:341-378]()

---
# Preprocessing Pipeline

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.ipynb_checkpoints/data_process-checkpoint.py](.ipynb_checkpoints/data_process-checkpoint.py)
- [.ipynb_checkpoints/scheduler_sc100m-checkpoint.sh](.ipynb_checkpoints/scheduler_sc100m-checkpoint.sh)
- [.ipynb_checkpoints/worker_sc100m-checkpoint.sh](.ipynb_checkpoints/worker_sc100m-checkpoint.sh)
- [__pycache__/data_process.cpython-39.pyc](__pycache__/data_process.cpython-39.pyc)
- [data_process.py](data_process.py)
- [tutorials/process.ipynb](tutorials/process.ipynb)

</details>



The preprocessing pipeline in CellFM transforms raw single-cell RNA sequencing data into the standardized format required for model training and inference. This pipeline handles data loading, gene mapping, normalization, masking, and batching operations. For information about data formats and requirements, see [Data Formats and Requirements](#3.1). For details about gene mapping and reference data, see [Gene Mapping and Reference Data](#3.3).

## Overview and Components

The preprocessing pipeline consists of two main classes that work together to process single-cell data:

```mermaid
graph TB
    subgraph "Raw Data Input"
        A["h5ad/h5 files"]
        B["gene_info.csv"]
        C["HGNC reference data"]
    end
    
    subgraph "SCrna Class"
        D["Data Loading"]
        E["Gene Mapping"]
        F["Initial Filtering"]
        G["CPM Normalization"]
    end
    
    subgraph "Prepare Class"
        H["Sequence Sampling"]
        I["Masking Strategy"]
        J["Padding & Attention"]
        K["Final Normalization"]
    end
    
    subgraph "MindSpore Pipeline"
        L["build_dataset()"]
        M["GeneratorDataset"]
        N["Batched Output"]
    end
    
    A --> D
    B --> E
    C --> E
    D --> E
    E --> F
    F --> G
    G --> H
    H --> I
    I --> J
    J --> K
    K --> L
    L --> M
    M --> N
```

Sources: [data_process.py:105-203](), [tutorials/process.ipynb:95-158]()

## SCrna Class: Data Loading and Initial Processing

The `SCrna` class handles the initial loading and preprocessing of single-cell RNA sequencing data:

| Method | Purpose | Key Operations |
|--------|---------|----------------|
| `__init__` | Initialize data loader | Load files, map genes, filter data |
| `__len__` | Get dataset size | Return number of cells |
| `__getitem__` | Get single cell data | Return expression vector, genes, total counts |

### Data Loading Process

```mermaid
flowchart TD
    A["Raw Data Files"] --> B["SCrna.__init__()"]
    B --> C["File Format Detection"]
    C --> D{"Format Type?"}
    D -->|"h5ad"| E["sc.read_h5ad()"]
    D -->|"h5"| F["sc.read_10x_h5()"]
    E --> G["Load gene_info.csv"]
    F --> G
    G --> H["Create geneset mapping"]
    H --> I["Gene intersection check"]
    I --> J{"Enough genes?"}
    J -->|"No"| K["Raise Exception"]
    J -->|"Yes"| L["CPM Normalization"]
    L --> M["Convert to sparse matrix"]
    M --> N["Apply filters"]
    N --> O["Store processed data"]
```

The `SCrna` class performs several critical preprocessing steps:

1. **Data Loading**: Supports both `.h5ad` and `.h5` file formats [data_process.py:109-112]()
2. **Gene Mapping**: Maps gene names to standardized identifiers using `gene_info.csv` [data_process.py:113-115]()
3. **Quality Control**: Filters genes and cells based on minimum thresholds [data_process.py:125-130]()
4. **Normalization**: Applies CPM (Counts Per Million) normalization [data_process.py:118-122]()

Sources: [data_process.py:105-141](), [tutorials/process.ipynb:195-199]()

## Prepare Class: Advanced Data Preparation

The `Prepare` class implements sophisticated data preparation techniques for training CellFM:

### Masking Strategy

```mermaid
graph TB
    subgraph "Input Data"
        A["Expression Vector"]
        B["Nonzero Genes"]
        C["Zero Genes"]
    end
    
    subgraph "Sampling Process"
        D["sample()"]
        E["Weighted Sampling"]
        F["Cut Long Sequences"]
        G["Sample Zero Genes"]
    end
    
    subgraph "Masking Process"
        H["mask()"]
        I["Random Gene Selection"]
        J["80% Mask / 20% Keep"]
        K["Create Mask Indices"]
    end
    
    subgraph "Output"
        L["Masked Expression"]
        M["Attention Mask"]
        N["Gene Indices"]
    end
    
    A --> D
    B --> D
    C --> D
    D --> E
    E --> F
    F --> G
    G --> H
    H --> I
    I --> J
    J --> K
    K --> L
    K --> M
    K --> N
```

### Key Prepare Class Methods

| Method | Function | Parameters |
|--------|----------|------------|
| `normalize` | Log1p normalization | `data`, `read` (total counts) |
| `sample` | Gene sampling | `data`, `nonz`, `zero` |
| `mask` | Apply masking strategy | `nzdata` |
| `pad_zero` | Sequence padding | `data` |
| `attn_mask` | Attention mask creation | `seq_len` |

The masking strategy implements a sophisticated approach for self-supervised learning:
- **Sampling**: Weighted sampling of nonzero genes based on expression levels [data_process.py:86-99]()
- **Masking**: 20% of genes are masked, with 80% set to zero and 20% kept for prediction [data_process.py:58-72]()
- **Padding**: Sequences are padded to fixed length with attention masks [data_process.py:75-79](), [data_process.py:100-103]()

Sources: [data_process.py:19-104](), [data_process.py:58-72]()

## MindSpore Dataset Pipeline

The `build_dataset` function creates a complete MindSpore dataset pipeline that applies all preprocessing steps:

### Pipeline Architecture

```mermaid
flowchart TD
    A["GeneratorDataset"] --> B["seperate()"]
    B --> C["sample()"]
    C --> D["compress() - data"]
    D --> E["compress() - genes"]
    E --> F["normalize()"]
    F --> G["attn_mask()"]
    G --> H["copy for masking"]
    H --> I["mask()"]
    I --> J["pad_zero() - raw"]
    J --> K["pad_zero() - masked"]
    K --> L["pad_zero() - genes"]
    L --> M["pad_zero() - masks"]
    M --> N["project()"]
    N --> O["batch()"]
    
    subgraph "Output Columns"
        P["raw_nzdata"]
        Q["masked_nzdata"]
        R["nonz_gene"]
        S["mask_gene"]
        T["zero_idx"]
    end
    
    O --> P
    O --> Q
    O --> R
    O --> S
    O --> T
```

The pipeline transforms data through multiple stages:

1. **Separation**: Split data into nonzero and zero components [data_process.py:158-161]()
2. **Sampling**: Sample genes according to expression weights [data_process.py:162-165]()
3. **Compression**: Extract relevant gene expressions and indices [data_process.py:166-173]()
4. **Normalization**: Apply log1p normalization [data_process.py:174-176]()
5. **Masking**: Create masked versions for self-supervised learning [data_process.py:181-188]()
6. **Padding**: Pad all sequences to uniform length [data_process.py:189-192]()
7. **Batching**: Create training batches [data_process.py:198-202]()

Sources: [data_process.py:142-203]()

## Tutorial-Based Processing Examples

The `tutorials/process.ipynb` notebook demonstrates practical preprocessing workflows:

### Cell Annotation Preprocessing

```mermaid
graph LR
    A["Raw AnnData"] --> B["map_gene()"]
    B --> C["train_split()"]
    C --> D["Processed Dataset"]
    
    subgraph "Gene Mapping"
        E["HGNC mapping"]
        F["Alias resolution"]
        G["Previous symbols"]
    end
    
    subgraph "Data Splitting"
        H["Cell type stratification"]
        I["Batch-aware splitting"]
        J["Train/Val/Test sets"]
    end
    
    B --> E
    E --> F
    F --> G
    C --> H
    H --> I
    I --> J
```

Key preprocessing functions from the tutorial:

- **`map_gene()`**: Maps gene symbols to standardized names using HGNC data [tutorials/process.ipynb:104-124]()
- **`train_split()`**: Stratified splitting by cell type and batch [tutorials/process.ipynb:125-157]()
- **`recover()`**: Reverses normalization if data is already processed [tutorials/process.ipynb:96-103]()

### Gene Function Prediction Setup

For gene function prediction tasks, the preprocessing includes:
- Cross-validation fold assignment [tutorials/process.ipynb:385-398]()
- Task-specific data organization for GO term prediction
- Balanced sampling across functional categories

Sources: [tutorials/process.ipynb:95-398]()

## Configuration and Parameters

The preprocessing pipeline accepts several key parameters:

| Parameter | Default | Purpose |
|-----------|---------|---------|
| `pad_len` | Variable | Maximum sequence length |
| `mask_ratio` | 0.2 | Fraction of genes to mask |
| `filt_len` | (200, 2048) | Min/max genes per cell |
| `cut` | `pad_len` | Maximum nonzero genes |
| `zero_len` | Calculated | Number of zero genes to sample |

These parameters control the trade-off between computational efficiency and data completeness in the preprocessing pipeline.

Sources: [data_process.py:20-33](), [data_process.py:106-107]()

---
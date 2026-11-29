# Data Processing

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.ipynb_checkpoints/data_process-checkpoint.py](.ipynb_checkpoints/data_process-checkpoint.py)
- [.ipynb_checkpoints/scheduler_sc100m-checkpoint.sh](.ipynb_checkpoints/scheduler_sc100m-checkpoint.sh)
- [.ipynb_checkpoints/worker_sc100m-checkpoint.sh](.ipynb_checkpoints/worker_sc100m-checkpoint.sh)
- [data_process.py](data_process.py)
- [tutorials/process.ipynb](tutorials/process.ipynb)

</details>



This document provides a comprehensive guide to the data preprocessing pipeline for single-cell RNA sequencing data in CellFM. The preprocessing system transforms raw scRNA-seq data into the format required for training and inference with the CellFM foundation model.

For information about specific data format requirements, see [Data Formats and Requirements](#3.1). For details about the preprocessing pipeline implementation, see [Preprocessing Pipeline](#3.2). For gene mapping and standardization procedures, see [Gene Mapping and Reference Data](#3.3).

## Overview

The CellFM data processing pipeline consists of three main components that work together to transform raw single-cell data into training-ready tensors:

```mermaid
flowchart TD
    A["Raw scRNA-seq Data<br/>(.h5ad, .h5 files)"] --> B["SCrna Class<br/>Initial data loading & filtering"]
    C["Gene Reference Data<br/>(gene_info.csv, HGNC)"] --> B
    
    B --> D["Prepare Class<br/>Masking & preprocessing"]
    
    D --> E["build_dataset Function<br/>MindSpore dataset creation"]
    
    E --> F["Training-Ready Data<br/>(tensors with masks)"]
    
    subgraph "Key Processing Steps"
        G["Gene Mapping & Filtering"]
        H["CPM Normalization"]
        I["Cell/Gene Filtering"]
        J["Masking Strategy"]
        K["Padding & Attention Masks"]
        L["Sequence Sampling"]
    end
    
    B --> G
    B --> H
    B --> I
    D --> J
    D --> K
    D --> L
```

**Sources:** [data_process.py:19-203](), [tutorials/process.ipynb:1-429]()

## Core Data Processing Classes

The data processing system is built around two primary classes that handle different aspects of the preprocessing pipeline:

### SCrna Class Architecture

```mermaid
graph TB
    A["SCrna.__init__()"] --> B["Data Format Detection<br/>(h5ad vs h5)"]
    B --> C["Gene Reference Loading<br/>(gene_info.csv)"]
    C --> D["Gene Intersection<br/>(common genes only)"]
    D --> E["CPM Normalization<br/>(counts per 10k)"]
    E --> F["Cell/Gene Filtering<br/>(optional)"]
    
    G["SCrna.__getitem__()"] --> H["Data Extraction<br/>(sparse to dense)"]
    H --> I["Gene Mapping<br/>(to indices)"]
    I --> J["Return: data, gene, T"]
    
    subgraph "Key Attributes"
        K["self.adata<br/>(filtered AnnData)"]
        L["self.gene<br/>(gene indices)"]
        M["self.data<br/>(expression matrix)"]
        N["self.T<br/>(total counts)"]
    end
```

**Sources:** [data_process.py:105-140]()

### Prepare Class Processing Pipeline

```mermaid
flowchart TD
    A["Raw Expression Vector"] --> B["seperate()<br/>Split zero/nonzero genes"]
    B --> C["sample()<br/>Sample genes by expression"]
    C --> D["compress()<br/>Extract selected genes"]
    D --> E["normalize()<br/>Log1p(CPM) transformation"]
    E --> F["mask()<br/>Apply masking strategy"]
    F --> G["pad_zero()<br/>Pad to fixed length"]
    G --> H["attn_mask()<br/>Generate attention masks"]
    
    subgraph "Masking Strategy"
        I["80% masked tokens"]
        J["20% random tokens"]
        K["mask_ratio=0.2 default"]
    end
    
    subgraph "Key Parameters"
        L["pad_len: sequence length"]
        M["cut: max expressed genes"]
        N["mask_ratio: masking proportion"]
    end
    
    F --> I
    F --> J
    F --> K
```

**Sources:** [data_process.py:19-103]()

## Dataset Construction Pipeline

The `build_dataset` function orchestrates the complete preprocessing pipeline using MindSpore's dataset operations:

| Processing Step | Input Columns | Output Columns | Purpose |
|----------------|---------------|----------------|---------|
| `seperate` | `['data']` | `['data', 'nonz', 'zero']` | Split genes by expression |
| `sample` | `['data', 'nonz', 'zero']` | `['data', 'nonz', 'cuted', 'z_sample', 'seq_len']` | Sample genes and determine sequence length |
| `compress` | `['data', 'nonz']` | `['raw_data', 'raw_nzdata', 'nonz']` | Extract non-zero data |
| `compress` | `['gene', 'nonz']` | `['gene', 'nonz_gene', 'nonz']` | Extract corresponding gene indices |
| `normalize` | `['raw_nzdata', 'T']` | `['raw_nzdata', 'T']` | Apply log1p normalization |
| `mask` | `['nzdata']` | `['masked_nzdata', 'mask_gene']` | Apply masking strategy |
| `pad_zero` | Various | Various | Pad sequences to fixed length |

**Sources:** [data_process.py:142-203]()

## Data Transformation Flow

The complete data transformation process follows this detailed pipeline:

```mermaid
flowchart TB
    subgraph "Input Processing"
        A["Single Cell<br/>(sparse vector)"] --> B["Gene Expression<br/>[0, 0, 5, 0, 12, ...]"]
        B --> C["Total Count T<br/>(sum of expression)"]
    end
    
    subgraph "Gene Selection"
        D["Separate Genes<br/>nonzero vs zero"] --> E["Sample Strategy<br/>weighted by log1p(expr)"]
        E --> F["Cut to max length<br/>(self.cut parameter)"]
        F --> G["Add zero genes<br/>(pad_len - seq_len)"]
    end
    
    subgraph "Normalization"
        H["CPM Transformation<br/>(expr/T * 1e4)"] --> I["Log1p Normalization<br/>log1p(CPM)"]
    end
    
    subgraph "Masking & Padding"
        J["Masking Strategy<br/>80% mask, 20% random"] --> K["Padding to Length<br/>(pad_len tokens)"]
        K --> L["Attention Masks<br/>(valid positions)"]
    end
    
    subgraph "Output Tensors"
        M["raw_nzdata<br/>(original values)"]
        N["masked_nzdata<br/>(with masks)"]
        O["nonz_gene<br/>(gene indices)"]
        P["mask_gene<br/>(mask positions)"]
        Q["zero_idx<br/>(attention mask)"]
    end
    
    A --> D
    C --> H
    D --> H
    H --> J
    J --> M
    J --> N
    J --> O
    J --> P
    J --> Q
```

**Sources:** [data_process.py:35-103](), [data_process.py:158-192]()

## Gene Mapping and Standardization

The preprocessing pipeline includes sophisticated gene mapping to standardize gene names using HGNC (HUGO Gene Nomenclature Committee) data:

```python
# Gene mapping process from tutorial
gene_info = pd.read_csv('../csv/gene_info.csv', header=0, index_col=0)
geneset = gene_info.index
genemap = {j: i+1 for i, j in enumerate(gene_info.index)}

# HGNC alias and previous symbol mapping
hgcn = pd.read_csv('../csv/updated_hgcn.tsv', index_col=1, header=0, sep='\t')
map_dict = {}  # Maps aliases to official symbols
```

**Sources:** [tutorials/process.ipynb:57-78]()

## Practical Usage Examples

### Cell Annotation Preprocessing

The tutorial demonstrates preprocessing for cell annotation tasks with train/test splitting:

```python
# Filter cells and genes
sc.pp.filter_cells(adata, min_genes=1)
sc.pp.filter_genes(adata, min_cells=1)

# Map genes to standard nomenclature
diff = map_gene(adata, geneset, map_dict, key=None)

# Split data for training (stratified by cell type and batch)
train_split(adata, 'cell_type', val_rate=0, test_rate=0.3, 
           seed=0, batch_key='batch')
```

**Sources:** [tutorials/process.ipynb:247-327]()

### Gene Function Prediction Setup

For gene function prediction tasks, the pipeline includes cross-validation setup:

```python
# Create 5-fold cross-validation splits
folds = 5
for i in range(3):  # For each task (t1, t2, t3)
    adata.var[f'train_t{i+1}'] = -1
    # Stratified splitting by gene function labels
    for j in [0, 1]:  # Binary labels
        idx = adata.var[f't{i+1}'] == j
        # Random permutation for fold assignment
```

**Sources:** [tutorials/process.ipynb:385-398]()

### Data Recovery from Normalized Data

The system includes utilities to recover raw counts from normalized data when needed:

```python
def recover(adata):
    """Recover raw counts from log-normalized data"""
    raw = np.expm1(adata.X.A)  # Reverse log1p transformation
    scale = np.ones((raw.shape[0], 1))
    for i in trange(raw.shape[0]):
        scale[i] = raw[i][raw[i] > 0].min()  # Find minimum positive value
    raw = csr(raw / scale)  # Rescale and convert to sparse
    raw.data += 0.499  # Add offset for rounding
    adata.X = raw.astype(int)  # Convert to integer counts
```

**Sources:** [tutorials/process.ipynb:96-103]()

## Configuration and Parameters

### Key Processing Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `pad_len` | Variable | Fixed sequence length after padding |
| `mask_ratio` | 0.2 | Proportion of genes to mask |
| `cut` | `pad_len` | Maximum number of expressed genes |
| `filt_len` | `(200, 2048)` | Min/max genes per cell filter |
| `batch` | Variable | Batch size for dataset creation |

### SCrna Class Parameters

| Parameter | Type | Description |
|-----------|------|-------------|
| `path` | str | Directory containing data files |
| `data` | str | Filename (`.h5ad` or `.h5`) |
| `filt_len` | tuple | `(min_genes, max_genes)` filtering |
| `prep` | bool | Whether to apply additional filtering |

**Sources:** [data_process.py:20-32](), [data_process.py:106-107]()

---
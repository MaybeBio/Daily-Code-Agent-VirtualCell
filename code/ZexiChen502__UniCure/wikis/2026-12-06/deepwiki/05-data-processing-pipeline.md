# Data Processing Pipeline

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.idea/.gitignore](.idea/.gitignore)
- [dataloader.py](dataloader.py)
- [preprocessing.py](preprocessing.py)

</details>



This document describes the overall data processing pipeline in the UniCure system, covering how biological and chemical data flows from raw experimental measurements to model-ready tensors. The pipeline handles multiple dataset types including LINCS, SciPlex, and Tahoe, transforming heterogeneous biological data into consistent multimodal representations.

For specific implementation details of dataset classes, see [Data Loading](#4.2.1). For data preprocessing workflows and embedding generation, see [Data Preprocessing](#4.2.2).

## Pipeline Overview

The UniCure data processing pipeline transforms raw biological experimental data through several key stages to produce model-ready inputs that combine cellular, chemical, and genomic information.

```mermaid
flowchart TD
    subgraph "Raw Data Sources"
        A[Raw_Parquet_Files]
        B[H5AD_Files]
        C[Control_Data]
    end
    
    subgraph "Embedding Generation"
        D[ESM2_Cell_Embeddings]
        E[UniMol_Drug_Embeddings]
        F[UCE_LoRA_Cell_Embeddings]
    end
    
    subgraph "Dataset Classes"
        G[CellDrugDataset]
        H[TahoeCellDrugDataset] 
        I[MultiDrugDataset]
    end
    
    subgraph "Data Loaders"
        J[train_loader]
        K[val_loader]
        L[test_loader]
    end
    
    subgraph "Model Input"
        M["Cell Embeddings (1280 dim)"]
        N["Drug Embeddings (512 dim)"]
        O["Gene Expression Tensors"]
        P["Untreated Control Tensors"]
    end
    
    A --> D
    A --> E
    A --> F
    B --> H
    C --> D
    
    D --> G
    E --> G
    F --> G
    D --> H
    E --> H
    F --> H
    E --> I
    F --> I
    
    G --> J
    G --> K
    G --> L
    H --> J
    H --> K
    H --> L
    I --> J
    I --> K
    I --> L
    
    J --> M
    J --> N
    J --> O
    J --> P
    K --> M
    K --> N
    K --> O
    K --> P
    L --> M
    L --> N
    L --> O
    L --> P
```

Sources: [dataloader.py:1-188](), [preprocessing.py:1-752]()

## Data Flow Architecture

The pipeline processes three distinct data modalities that must be aligned and integrated for multimodal learning:

| Data Type | Source | Embedding Method | Output Dimension |
|-----------|---------|------------------|------------------|
| Cell State | Gene expression profiles | ESM2 + UCE-LoRA | 1280 |
| Chemical | Drug molecular structure | Uni-mol | 512 |
| Genomic | Treated vs untreated expression | Direct tensor | Variable (978-2990 genes) |

### Transformation Stages

```mermaid
flowchart LR
    subgraph "Stage 1: Raw Data Ingestion"
        A1["Parquet Files"]
        A2["H5AD Files"] 
        A3["Metadata CSV"]
    end
    
    subgraph "Stage 2: Embedding Generation"
        B1["sample_cell_sentences()"]
        B2["ESM2 Processing"]
        B3["UniMol Processing"]
    end
    
    subgraph "Stage 3: Dataset Construction"
        C1["CellDrugDataset.__init__()"]
        C2["TahoeCellDrugDataset.__init__()"]
        C3["MultiDrugDataset.__init__()"]
    end
    
    subgraph "Stage 4: Batch Generation"
        D1["DataLoader with collate_fn"]
        D2["Tensor Alignment"]
        D3["Dose Adjustment"]
    end
    
    A1 --> B1
    A2 --> B1
    A3 --> B1
    B1 --> B2
    B1 --> B3
    B2 --> C1
    B3 --> C1
    B2 --> C2
    B3 --> C2
    B2 --> C3
    B3 --> C3
    C1 --> D1
    C2 --> D1
    C3 --> D1
    D1 --> D2
    D2 --> D3
```

Sources: [preprocessing.py:25-111](), [preprocessing.py:181-250](), [dataloader.py:9-11]()

## Dataset Class Hierarchy

The pipeline supports three specialized dataset classes, each optimized for different experimental scenarios:

### Core Dataset Classes

```mermaid
classDiagram
    class CellDrugDataset {
        +cell_embeddings: DataFrame
        +drug_embeddings: DataFrame  
        +data_grouped: GroupBy
        +data_pairs: List
        +scaler: bool
        +__getitem__(idx) Tuple
        +__len__() int
    }
    
    class TahoeCellDrugDataset {
        +data_pairs: List
        +cell_embeddings: DataFrame
        +drug_embeddings: DataFrame
        +cell_untreated_dict: Dict
        +file_data_dict: Dict
        +global_mean: ndarray
        +global_var: ndarray
        +__getitem__(idx) Tuple
        +__len__() int
    }
    
    class MultiDrugDataset {
        +cell_embeddings: DataFrame
        +drug_embeddings: DataFrame
        +data_grouped: GroupBy
        +data_pairs: List
        +get_drug_embedding() ndarray
        +__getitem__(idx) Tuple
        +__len__() int
    }
    
    CellDrugDataset --|> Dataset
    TahoeCellDrugDataset --|> Dataset  
    MultiDrugDataset --|> Dataset
```

Sources: [dataloader.py:13-64](), [dataloader.py:66-131](), [dataloader.py:133-181]()

### Dataset Specializations

| Dataset Class | Use Case | Key Features | Data Format |
|---------------|----------|--------------|-------------|
| `CellDrugDataset` | Single drug perturbations (LINCS, SciPlex3) | Standard cell-drug pairs, dose scaling | `(cell_type, drug_name, dose)` |
| `TahoeCellDrugDataset` | Large-scale single-cell data | Memory-optimized H5AD loading, global normalization | `(cell_type, drug_name, dose, filename)` |
| `MultiDrugDataset` | Drug combination experiments (SciPlex4) | Dual drug embeddings, combination handling | `(cell_type, drug1, dose1, drug2, dose2)` |

## Preprocessing Functions by Dataset

The pipeline includes specialized preprocessing functions for each supported dataset type:

```mermaid
flowchart TD
    subgraph "LINCS Preprocessing"
        A1["lincs_step2_preprocessing()"]
        A2["lincs_benchmark_preprocessing()"] 
        A3["lincs_test_preprocessing()"]
    end
    
    subgraph "SciPlex Preprocessing"
        B1["sciplex3_preprocessing()"]
        B2["sciplex4_preprocessing()"]
        B3["sciplex3_test_preprocessing()"]
        B4["sciplex4_test_preprocessing()"]
    end
    
    subgraph "Tahoe Preprocessing"
        C1["tahoe_preprocessing()"]
        C2["load_h5ad_file()"]
    end
    
    subgraph "Common Functions"
        D1["esm2_preprocessing()"]
        D2["generate_esm2_emb()"]
        D3["process_data_to_df()"]
    end
    
    A1 --> CellDrugDataset
    A2 --> CellDrugDataset
    A3 --> CellDrugDataset
    B1 --> CellDrugDataset
    B2 --> MultiDrugDataset
    B3 --> CellDrugDataset
    B4 --> MultiDrugDataset
    C1 --> TahoeCellDrugDataset
    C2 --> TahoeCellDrugDataset
    
    D1 --> A1
    D1 --> B1
    D1 --> C1
    D2 --> D1
    D3 --> D2
```

Sources: [preprocessing.py:275-321](), [preprocessing.py:472-521](), [preprocessing.py:580-655](), [preprocessing.py:252-273]()

## Data Tensor Structure

Each dataset class produces consistent tensor outputs regardless of the underlying data source:

### Standard Output Format

Every `__getitem__` call returns a tuple with the following structure:

```python
return (
    metadata_tuple,           # Experiment identifiers
    cell_embedding_tensor,    # Shape: (1, 1280) or (n_cells, 1280)
    drug_embedding_tensor,    # Shape: (1, 512) or (1, 1024) for combinations
    treated_expression_tensor,    # Shape: (n_samples, n_genes)
    untreated_expression_tensor   # Shape: (n_samples, n_genes)
)
```

### Dose Scaling Implementation

Drug embeddings incorporate dose information through logarithmic scaling:

```mermaid
flowchart LR
    A["Raw Drug Embedding"] --> B["dose_factor = log10(dose + 1)"]
    B --> C["Scaled Embedding = embedding * dose_factor"]
    C --> D["Final Drug Tensor"]
```

Sources: [dataloader.py:36-38](), [dataloader.py:94-95](), [dataloader.py:145-146]()

## Memory Optimization Strategies

The pipeline implements several memory optimization techniques, particularly for large datasets:

### Tahoe Dataset Optimizations

| Technique | Implementation | Benefit |
|-----------|----------------|---------|
| Sparse Matrix Retention | Keep H5AD data as sparse until final conversion | Reduces memory footprint by ~10x |
| File Preloading | Load all H5AD files into `file_data_dict` at initialization | Eliminates repeated I/O operations |
| Global Normalization | Pre-computed `global_mean` and `global_var` | Consistent normalization without per-batch computation |

### Data Loading Optimizations

```mermaid
flowchart TD
    A["H5AD Files on Disk"] --> B["Parallel Loading with tqdm"]
    B --> C["log1p Transform on Sparse Matrix"]
    C --> D["Store in file_data_dict"]
    D --> E["Runtime: Direct sparse.toarray()"]
    E --> F["Apply Global Normalization"]
    F --> G["Convert to FloatTensor"]
```

Sources: [preprocessing.py:573-577](), [preprocessing.py:617-630](), [dataloader.py:97-120]()

## Error Handling and Validation

The pipeline includes comprehensive validation for data integrity:

### Missing Data Handling

- **Missing Drug Embeddings**: Automatically filtered from `drug_names_list` with logging
- **Missing Cell Embeddings**: Automatically filtered from `cell_types_list` with logging  
- **Gene Mapping**: Handles gene symbol updates and removes unmappable genes

### Data Quality Checks

- **NaN Detection**: Validates weights contain no NaN values before normalization
- **Negative Values**: Ensures all expression values and weights are non-negative
- **Zero Sum Protection**: Prevents division by zero in weight normalization

Sources: [preprocessing.py:291-304](), [preprocessing.py:40-55](), [preprocessing.py:229-234]()

---
# Data Loading

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.idea/.gitignore](.idea/.gitignore)
- [dataloader.py](dataloader.py)

</details>



This document covers the data loading infrastructure in the UniCure system, which provides specialized PyTorch Dataset implementations for handling biological perturbation data across different experimental scenarios. The data loading system transforms raw gene expression data, cell embeddings, and drug embeddings into model-ready tensors for training and inference.

For information about data preprocessing and embedding generation, see [Data Preprocessing](#4.2.2). For details about the training workflows that use these datasets, see [Training Framework](#4.3.1).

## Purpose and Scope

The data loading system provides three main dataset classes that handle different types of perturbation experiments:
- Single drug perturbations (`CellDrugDataset`)
- Large-scale sparse data from Tahoe experiments (`TahoeCellDrugDataset`) 
- Multi-drug combination experiments (`MultiDrugDataset`)

Each dataset class implements the PyTorch `Dataset` interface and handles the specific data format requirements, memory optimization, and normalization strategies needed for its corresponding experimental scenario.

## Dataset Classes Overview

### Class Hierarchy and Relationships

```mermaid
graph TB
    subgraph "PyTorch Framework"
        Dataset["torch.utils.data.Dataset"]
    end
    
    subgraph "UniCure Dataset Classes"
        CellDrugDataset["CellDrugDataset<br/>Single drug perturbations"]
        TahoeCellDrugDataset["TahoeCellDrugDataset<br/>Sparse matrix optimization"]
        MultiDrugDataset["MultiDrugDataset<br/>Multi-drug combinations"]
    end
    
    subgraph "Common Components"
        collate_fn["collate_fn<br/>Batch collation function"]
        DataLoader["torch.utils.data.DataLoader"]
    end
    
    Dataset --> CellDrugDataset
    Dataset --> TahoeCellDrugDataset  
    Dataset --> MultiDrugDataset
    
    CellDrugDataset --> DataLoader
    TahoeCellDrugDataset --> DataLoader
    MultiDrugDataset --> DataLoader
    
    collate_fn --> DataLoader
```

Sources: [dataloader.py:13-181]()

### Dataset Selection by Experiment Type

| Dataset Class | Experiment Type | Key Features | Memory Strategy |
|---------------|----------------|--------------|-----------------|
| `CellDrugDataset` | Single drug perturbations | Standard PyTorch dataset, log1p scaling | In-memory processing |
| `TahoeCellDrugDataset` | Large-scale sparse data | Sparse matrix support, global normalization | Pre-loaded dictionaries |
| `MultiDrugDataset` | Drug combinations | Dual drug embeddings, control handling | Standard memory |

## Data Flow Architecture

### Input Data Processing Pipeline

```mermaid
flowchart LR
    subgraph "Input Data Sources"
        CellEmbed["cell_embeddings<br/>DataFrame"]
        DrugEmbed["drug_embeddings<br/>DataFrame"] 
        DataGrouped["data_grouped<br/>GroupBy object"]
        DataPairs["data_pairs<br/>List of tuples"]
    end
    
    subgraph "Dataset Classes"
        CellDrug["CellDrugDataset<br/>__getitem__()"]
        Tahoe["TahoeCellDrugDataset<br/>__getitem__()"]
        MultiDrug["MultiDrugDataset<br/>__getitem__()"]
    end
    
    subgraph "Output Tensors"
        Metadata["(cell_type, drug_name, dose)"]
        CellTensor["torch.FloatTensor(cell_embed)"]
        DrugTensor["torch.FloatTensor(drug_embed)"]
        TreatedExpr["torch.FloatTensor(gene_exprs_treated)"]
        UntreatedExpr["torch.FloatTensor(gene_exprs_untreated)"]
    end
    
    CellEmbed --> CellDrug
    DrugEmbed --> CellDrug
    DataGrouped --> CellDrug
    DataPairs --> CellDrug
    
    CellEmbed --> Tahoe
    DrugEmbed --> Tahoe
    DataPairs --> Tahoe
    
    CellEmbed --> MultiDrug
    DrugEmbed --> MultiDrug
    DataGrouped --> MultiDrug
    DataPairs --> MultiDrug
    
    CellDrug --> Metadata
    CellDrug --> CellTensor
    CellDrug --> DrugTensor
    CellDrug --> TreatedExpr
    CellDrug --> UntreatedExpr
    
    Tahoe --> Metadata
    Tahoe --> CellTensor
    Tahoe --> DrugTensor
    Tahoe --> TreatedExpr
    Tahoe --> UntreatedExpr
    
    MultiDrug --> Metadata
    MultiDrug --> CellTensor
    MultiDrug --> DrugTensor
    MultiDrug --> TreatedExpr
    MultiDrug --> UntreatedExpr
```

Sources: [dataloader.py:24-63](), [dataloader.py:84-130](), [dataloader.py:151-181]()

## CellDrugDataset Implementation

The `CellDrugDataset` class handles standard single drug perturbation experiments and serves as the base implementation for most training scenarios.

### Core Functionality

**Initialization Parameters:**
- `cell_embeddings`: DataFrame containing cell type representations
- `drug_embeddings`: DataFrame containing drug molecular representations  
- `data_grouped`: Pandas GroupBy object for efficient data access
- `data_pairs`: List of (cell_type, drug_name, drug_dose) tuples
- `scaler`: Boolean flag for applying log1p transformation

**Key Methods:**

The `__getitem__` method [dataloader.py:24-63]() performs the following operations:

1. **Cell Embedding Retrieval**: Extracts cell embeddings and reshapes for consistency
2. **Drug Embedding with Dose Scaling**: Applies logarithmic dose scaling using `np.log10(drug_dose + 1)`
3. **Gene Expression Retrieval**: Fetches both treated and untreated gene expression profiles
4. **Optional Scaling**: Applies log1p transformation when `scaler=True`

```mermaid
flowchart TD
    GetItem["__getitem__(idx)"]
    
    subgraph "Data Retrieval"
        GetPair["Extract (cell_type, drug_name, drug_dose)<br/>from data_pairs[idx]"]
        GetCell["cell_embeddings.loc[cell_type]<br/>Reshape if needed"]
        GetDrug["drug_embeddings.loc[drug_name]<br/>Apply dose scaling"]
        GetTreated["data_grouped.get_group()<br/>Treated expressions"]
        GetUntreated["data_grouped.get_group()<br/>Control expressions"]
    end
    
    subgraph "Processing"
        DoseScale["dose_factor = log10(dose + 1)<br/>drug_embed *= dose_factor"]
        OptionalScale["if scaler: log1p transform"]
    end
    
    subgraph "Output"
        ReturnTuple["Return tuple:<br/>(metadata, cell_tensor, drug_tensor,<br/>treated_tensor, untreated_tensor)"]
    end
    
    GetItem --> GetPair
    GetPair --> GetCell
    GetPair --> GetDrug
    GetPair --> GetTreated
    GetPair --> GetUntreated
    
    GetDrug --> DoseScale
    GetTreated --> OptionalScale
    GetUntreated --> OptionalScale
    
    GetCell --> ReturnTuple
    DoseScale --> ReturnTuple
    OptionalScale --> ReturnTuple
```

Sources: [dataloader.py:24-63]()

## TahoeCellDrugDataset Implementation

The `TahoeCellDrugDataset` is optimized for handling large-scale sparse gene expression data with memory-efficient processing and global normalization capabilities.

### Memory Optimization Features

**Key Optimizations:**
- **Sparse Matrix Support**: Direct handling of sparse matrices through `toarray()` conversion [dataloader.py:99]()
- **Pre-loaded Data Dictionaries**: Uses `file_data_dict` for fast data access [dataloader.py:75]()
- **Global Normalization**: Applies dataset-wide mean and variance normalization [dataloader.py:110-119]()

### Global Standardization Process

The global standardization feature provides consistent normalization across the entire dataset:

```mermaid
flowchart LR
    subgraph "Global Parameters"
        GlobalMean["global_mean<br/>(n_genes,)"]
        GlobalVar["global_var<br/>(n_genes,)"]
        Epsilon["epsilon = 1e-8<br/>Numerical stability"]
    end
    
    subgraph "Normalization Formula"
        Formula["(data - global_mean) /<br/>sqrt(global_var + epsilon)"]
    end
    
    subgraph "Applied To"
        TreatedData["gene_exprs_treated"]
        UntreatedData["gene_exprs_untreated"]
    end
    
    GlobalMean --> Formula
    GlobalVar --> Formula
    Epsilon --> Formula
    
    Formula --> TreatedData
    Formula --> UntreatedData
```

Sources: [dataloader.py:110-119]()

## MultiDrugDataset Implementation

The `MultiDrugDataset` handles combination drug treatments and control conditions with special logic for drug embedding concatenation.

### Drug Combination Logic

The `get_drug_embedding` method [dataloader.py:141-146]() handles different drug scenarios:

**Drug Embedding Strategy:**
- **Control Conditions**: Returns zero vector for 'CTRL' drugs
- **Single Drugs**: Standard embedding with dose scaling
- **Drug Combinations**: Concatenates embeddings of both drugs

### Multi-drug Processing Flow

```mermaid
flowchart TD
    ProcessDrugs["Process drug pair:<br/>(drug1_name, drug1_dose)<br/>(drug2_name, drug2_dose)"]
    
    subgraph "Drug Embedding Logic"
        CheckCtrl1{"drug1_name == 'CTRL'?"}
        CheckCtrl2{"drug2_name == 'CTRL'?"}
        GetEmbed1["get_drug_embedding(drug1)"]
        GetEmbed2["get_drug_embedding(drug2)"]
        ZeroEmbed1["Zero vector for drug1"]
        ZeroEmbed2["Zero vector for drug2"]
    end
    
    subgraph "Combination Strategy"
        BothActive{"Both drugs active?"}
        Concatenate["np.concatenate([drug1_embed, drug2_embed])"]
        SingleDrug["Use non-CTRL embedding"]
    end
    
    ProcessDrugs --> CheckCtrl1
    ProcessDrugs --> CheckCtrl2
    
    CheckCtrl1 -->|No| GetEmbed1
    CheckCtrl1 -->|Yes| ZeroEmbed1
    CheckCtrl2 -->|No| GetEmbed2
    CheckCtrl2 -->|Yes| ZeroEmbed2
    
    GetEmbed1 --> BothActive
    GetEmbed2 --> BothActive
    ZeroEmbed1 --> BothActive
    ZeroEmbed2 --> BothActive
    
    BothActive -->|Yes| Concatenate
    BothActive -->|No| SingleDrug
```

Sources: [dataloader.py:141-164]()

## Data Format and Structure

### Input Data Requirements

Each dataset class expects specific input formats:

| Component | Format | Description |
|-----------|--------|-------------|
| `cell_embeddings` | pandas.DataFrame | Index: cell_type, Columns: embedding dimensions |
| `drug_embeddings` | pandas.DataFrame | Index: drug_name, Columns: embedding dimensions |
| `data_grouped` | pandas.GroupBy | Grouped by (cell_type, drug_name, dose) |
| `data_pairs` | List[Tuple] | Experiment configurations |

### Output Tensor Structure

All dataset classes return a consistent tuple format:
1. **Metadata tuple**: Experiment identifiers (cell_type, drug_name, dose)
2. **Cell embedding tensor**: Shape `(1, cell_embed_dim)`
3. **Drug embedding tensor**: Shape `(1, drug_embed_dim)` or `(1, 2*drug_embed_dim)` for combinations
4. **Treated expression tensor**: Shape `(n_cells, n_genes)`
5. **Untreated expression tensor**: Shape `(n_cells, n_genes)`

### Collation Function

The `collate_fn` function [dataloader.py:9-10]() provides custom batch collation that returns the first item directly, accommodating the specific batching requirements of the UniCure training process.

Sources: [dataloader.py:9-10](), [dataloader.py:58-63](), [dataloader.py:124-130](), [dataloader.py:176-181]()

## Performance Considerations

### Memory Management Strategies

**CellDrugDataset**: Standard in-memory processing suitable for moderate-sized datasets.

**TahoeCellDrugDataset**: Optimized for large-scale data with:
- Sparse matrix handling to reduce memory footprint
- Pre-loaded data dictionaries to minimize I/O operations
- Global normalization parameters computed once and reused

**MultiDrugDataset**: Efficient handling of drug combinations through:
- Conditional embedding computation based on control conditions
- Memory-efficient concatenation only when both drugs are active

### Scaling Considerations

The dose scaling formula `np.log10(drug_dose + 1)` is applied consistently across all dataset classes to:
- Handle zero doses (control conditions)
- Provide logarithmic scaling appropriate for biological dose-response relationships
- Maintain numerical stability

Sources: [dataloader.py:37-38](), [dataloader.py:95](), [dataloader.py:145]()

---
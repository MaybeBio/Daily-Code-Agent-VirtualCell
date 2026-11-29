# Gene Embedding Generation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_gene_emb.py](get_gene_emb.py)

</details>



This document covers the process of extracting gene embeddings from trained CellFM models using the embedding generation pipeline. Gene embeddings are learned representations that capture the biological relationships and functional properties of genes based on their expression patterns across millions of cells.

For information about the core CellFM architecture that generates these embeddings, see [Core Architecture](#2). For details about training CellFM models from scratch, see [Training CellFM](#4).

## Purpose and Scope

The gene embedding generation system allows users to:
- Extract contextual gene embeddings from pre-trained CellFM models
- Process single-cell RNA-seq data through the trained encoder
- Generate embeddings for downstream analysis tasks
- Support both control and perturbed cell conditions
- Handle batch processing for large datasets

## Embedding Generation Workflow

The embedding generation process follows a structured pipeline that transforms raw single-cell expression data into high-dimensional gene embeddings through the trained CellFM encoder.

```mermaid
flowchart TD
    A[Raw_scRNA_Data] --> B["SCrna()"]
    C[Pre_trained_Model] --> D["load_model()"]
    B --> E["small_dataset()"]
    E --> F["build_dataset()"]
    D --> G["Encoder"]
    F --> H["Data_Batch"]
    H --> G
    G --> I["expr_emb"]
    I --> J["get_embedding()"]
    J --> K[Gene_Embeddings_npy]
    
    L[gene_info_csv] --> B
    M[checkpoint_ckpt] --> D
    
    N["process()"] --> F
    O["zero_mask"] --> G
    P["if_pert"] --> G
    Q["pert_id"] --> G
```

Sources: [get_gene_emb.py:1-362]()

## Key Components

### SCrna Class

The `SCrna` class handles data preprocessing and perturbation setup for gene embedding generation. It manages gene mapping, perturbation conditions, and cell pairing logic.

| Component | Purpose | Key Methods |
|-----------|---------|-------------|
| Gene mapping | Maps gene names to standardized IDs | `geneset` dictionary |
| Perturbation handling | Manages perturbation conditions | `get_cellpair()` |
| Data access | Provides indexed access to cell data | `__getitem__()` |

```mermaid
classDiagram
    class SCrna {
        +gene_info: DataFrame
        +geneset: dict
        +pert_name: list
        +cell_pair: dict
        +gene: ndarray
        +pos_map: dict
        +get_cellpair(adata)
        +__getitem__(idx)
        +__len__()
    }
    
    class small_dataset {
        +x: ndarray
        +__getitem__(idx)
        +__len__()
    }
    
    SCrna --> small_dataset : "wraps for"
```

Sources: [get_gene_emb.py:135-221](), [get_gene_emb.py:299-305]()

### Encoder Architecture

The `Encoder` class represents the core neural network component that generates gene embeddings. It consists of gene embeddings, value encoders, retention layers, and perturbation tokens.

| Component | Function | Configuration |
|-----------|----------|---------------|
| `gene_emb` | Learnable gene embeddings | Shape: `[n_genes+padding, enc_dims]` |
| `value_enc` | Encodes expression values | `ValueEncoder(enc_dims)` |
| `encoder` | Stack of retention layers | `RetentionLayer` × `enc_nlayers` |
| `pert_token` | Perturbation embeddings | Shape: `[3, enc_dims]` |

```mermaid
graph TB
    A["expr"] --> B["ValueEncoder"]
    C["gene_indices"] --> D["gene_emb"]
    E["if_pert"] --> F["pert_token"]
    
    B --> G["init_emb"]
    D --> H["gene_emb_selected"]
    F --> I["pert_emb"]
    
    G --> J["expr_emb"]
    H --> J
    I --> J
    
    J --> K["RetentionLayer_0"]
    K --> L["RetentionLayer_1"]
    L --> M["..."]
    M --> N["RetentionLayer_n"]
    N --> O["final_expr_emb"]
```

Sources: [get_gene_emb.py:71-131]()

## Core Functions

### Model Loading

The `load_model()` function initializes the CellFM encoder with pre-trained weights and configures the model for inference.

```python
# Configuration parameters
cfg.enc_dims = 1536      # Embedding dimensions
cfg.enc_nlayers = 40     # Number of retention layers  
cfg.enc_num_heads = 48   # Number of attention heads
```

The function performs these steps:
1. Sets up MindSpore context for GPU inference
2. Loads gene information and creates gene mapping
3. Initializes `Encoder` with configuration parameters
4. Loads pre-trained checkpoint weights
5. Returns configured encoder model

Sources: [get_gene_emb.py:274-296]()

### Dataset Processing

The `build_dataset()` function creates a MindSpore dataset pipeline that handles batching, masking, and data formatting for embedding generation.

| Parameter | Purpose | Default Value |
|-----------|---------|---------------|
| `mask_rate` | Rate of gene masking | `0.2` |
| `shuffle` | Whether to shuffle data | `True` |
| `batch` | Batch size | User-defined |
| `drop` | Drop incomplete batches | `True` |

The pipeline applies these transformations:
1. Creates zero mask for non-expressed genes
2. Projects relevant columns: `ctrl_data`, `pert_data`, `if_pert`, `pert_id`, `zero_mask`
3. Batches data with specified batch size
4. Handles distributed processing if specified

Sources: [get_gene_emb.py:223-270]()

### Embedding Extraction

The `get_embedding()` function processes input expression data through the trained encoder to generate gene embeddings.

```mermaid
sequenceDiagram
    participant Input as "Expression_Data"
    participant Process as "process()"
    participant Encoder as "Encoder"
    participant Output as "Gene_Embeddings"
    
    Input->>Process: "Raw expression matrix"
    Process->>Process: "Create dataset pipeline"
    Process->>Process: "Generate zero_mask, if_pert, pert_id"
    Process->>Encoder: "Processed tensors"
    Encoder->>Encoder: "Forward pass through retention layers"
    Encoder->>Output: "High-dimensional embeddings"
```

Sources: [get_gene_emb.py:324-329](), [get_gene_emb.py:308-321]()

## Configuration Parameters

### Model Configuration

The embedding generation uses specific model parameters that must match the pre-trained checkpoint:

| Parameter | Value | Description |
|-----------|--------|-------------|
| `enc_dims` | 1536 | Embedding dimension size |
| `enc_nlayers` | 40 | Number of retention layers |
| `enc_num_heads` | 48 | Multi-head attention heads |
| `device_target` | 'GPU' | Computation device |
| `mode` | `GRAPH_MODE` | MindSpore execution mode |

### Data Parameters

| Parameter | Purpose | Typical Value |
|-----------|---------|---------------|
| `batch_size` | Processing batch size | 2-32 |
| `mask_rate` | Gene masking rate | 0.0 for embedding |
| `shuffle` | Data shuffling | False for embedding |
| `drop_remainder` | Drop incomplete batches | False for embedding |

Sources: [get_gene_emb.py:281-286](), [get_gene_emb.py:339-350]()

## Example Usage

The script includes a complete example that demonstrates embedding generation for the Norman dataset:

1. **Data Loading**: Loads Norman perturbation dataset and filters control cells
2. **Model Setup**: Initializes encoder with pre-trained weights
3. **Batch Processing**: Processes cells in batches through the encoder
4. **Output Generation**: Concatenates and saves embeddings as numpy array

```python
# Key steps from the example
dataname = 'norman'
adata = sc.read('./dataset/norman-1000.h5ad')
adata_ctrl = adata[adata.obs['condition'] == 'ctrl']

encoder = load_model(device_id, adata)
# ... batch processing loop ...
new_emb = np.concatenate(new_emb, axis=0)
np.save('./dataset/cellFM-norman.npy', new_emb)
```

Sources: [get_gene_emb.py:332-361]()

## Output Format

The gene embeddings are saved as numpy arrays with the following characteristics:

| Dimension | Description | Size |
|-----------|-------------|------|
| Batch | Number of cells processed | Variable |
| Sequence | Number of genes | Determined by dataset |
| Features | Embedding dimensions | 1536 (configurable) |

The output embeddings capture learned representations where each gene's embedding encodes its functional relationships and expression patterns learned from the pre-training data.

Sources: [get_gene_emb.py:359-361]()

---
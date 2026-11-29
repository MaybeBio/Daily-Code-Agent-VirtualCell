# Gene Embeddings

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_gene_emb.py](get_gene_emb.py)

</details>



Gene embeddings in CellFM are learned vector representations that capture the functional and contextual relationships between genes based on their co-expression patterns across millions of single cells. This page explains the concept, architecture, and generation process for gene embeddings extracted from trained CellFM models.

For step-by-step instructions on generating gene embeddings, see [Gene Embedding Generation](#5.1). For information about training the underlying models, see [Training CellFM](#4).

## Overview

Gene embeddings are dense vector representations learned by CellFM's encoder during pre-training on large-scale single-cell RNA sequencing data. These embeddings encode biological relationships between genes and can be used for downstream analyses such as gene function prediction, pathway analysis, and biological discovery.

The embeddings are extracted from the `gene_emb` parameter matrix in CellFM's encoder, which maps each gene to a high-dimensional vector space where functionally related genes cluster together.

## Gene Embedding Architecture

The gene embedding system in CellFM consists of several key components that work together to learn meaningful gene representations:

```mermaid
graph TB
    subgraph "Input Processing"
        A["Gene Expression Data<br/>(sparse matrices)"] --> B["Gene Index Mapping<br/>(gene_info.csv)"]
        B --> C["Gene ID Tensor<br/>(used_gene array)"]
    end
    
    subgraph "Encoder Components"
        D["Gene Embedding Matrix<br/>(gene_emb parameter)"] 
        E["Value Encoder<br/>(ValueEncoder class)"]
        F["Retention Layers<br/>(RetentionLayer stack)"]
        
        C --> D
        A --> E
        D --> G["Combined Embeddings"]
        E --> G
        G --> F
    end
    
    subgraph "Output Generation"
        F --> H["Contextualized Embeddings<br/>(expr_emb tensor)"]
        H --> I["Gene Representations<br/>(extracted vectors)"]
    end
    
    subgraph "Storage & Usage"
        I --> J["Saved Embeddings<br/>(.npy files)"]
        J --> K["Downstream Analysis<br/>(function prediction, etc.)"]
    end
```

**Gene Embedding Generation Pipeline**

Sources: [get_gene_emb.py:71-131](), [get_gene_emb.py:274-296]()

## Encoder Architecture

The `Encoder` class implements the core gene embedding functionality through several key components:

```mermaid
graph LR
    subgraph "Encoder Class Components"
        A["gene_emb<br/>(Parameter Matrix)"] --> B["Gene Lookup<br/>(gather operation)"]
        C["value_enc<br/>(ValueEncoder)"] --> D["Expression Encoding"]
        E["pert_token<br/>(Perturbation Tokens)"] --> F["Perturbation Handling"]
        
        B --> G["Combined Embeddings"]
        D --> G
        F --> G
        
        G --> H["Retention Layers<br/>(encoder stack)"]
        H --> I["Final Embeddings<br/>(expr_emb output)"]
    end
    
    subgraph "Key Parameters"
        J["n_genes: Total gene count"]
        K["enc_dims: Embedding dimension"]
        L["enc_nlayers: Layer depth"]
        M["used_gene: Gene index mapping"]
    end
    
    J --> A
    K --> A
    L --> H
    M --> B
```

**Encoder Architecture Components**

| Component | Purpose | Implementation |
|-----------|---------|----------------|
| `gene_emb` | Core gene embedding matrix | Parameter tensor of shape `[n_genes+padding, enc_dims]` |
| `value_enc` | Expression value encoding | `ValueEncoder` instance for processing expression levels |
| `pert_token` | Perturbation tokens | Special embeddings for gene perturbation states |
| `encoder` | Retention layer stack | List of `RetentionLayer` instances for contextual processing |
| `used_gene` | Gene index mapping | Tensor mapping dataset genes to embedding indices |

Sources: [get_gene_emb.py:71-98](), [get_gene_emb.py:114-131]()

## Embedding Generation Process

The gene embedding extraction follows a structured pipeline that processes single-cell data through the trained encoder:

```mermaid
sequenceDiagram
    participant D as "Dataset (adata)"
    participant L as "load_model()"
    participant E as "Encoder"
    participant P as "process()"
    participant G as "get_embedding()"
    participant S as "Storage"
    
    D->>L: Load scRNA-seq data
    L->>E: Initialize encoder with pre-trained weights
    E->>P: Process expression data into tensors
    P->>G: Generate embeddings via forward pass
    G->>E: Extract expr_emb output
    E->>S: Save embeddings as .npy files
    
    Note over D,S: Batch processing for memory efficiency
```

**Gene Embedding Generation Sequence**

The process involves several key functions:

| Function | Purpose | Input | Output |
|----------|---------|-------|--------|
| `load_model()` | Initialize encoder with pre-trained weights | `gpu_id`, `adata` | Configured `Encoder` instance |
| `process()` | Convert expression data to model tensors | Expression matrix `x` | Model input tensors |
| `get_embedding()` | Extract embeddings via forward pass | Expression data, encoder | Embedding matrix |
| `build_dataset()` | Create MindSpore dataset for batch processing | Data, batch size | `GeneratorDataset` |

Sources: [get_gene_emb.py:274-296](), [get_gene_emb.py:308-329](), [get_gene_emb.py:223-270]()

## Embedding Characteristics

CellFM gene embeddings have specific characteristics that make them suitable for biological analysis:

### Dimensions and Format

```mermaid
graph TB
    subgraph "Embedding Matrix Structure"
        A["Input: Expression Data<br/>[batch_size, num_genes]"] --> B["Gene Embedding Lookup<br/>[batch_size, num_genes, enc_dims]"]
        B --> C["Contextual Processing<br/>(Retention Layers)"]
        C --> D["Output: Gene Embeddings<br/>[batch_size, num_genes, enc_dims]"]
    end
    
    subgraph "Configuration Parameters"
        E["enc_dims: 1536<br/>(embedding dimension)"]
        F["enc_nlayers: 40<br/>(encoder depth)"]
        G["enc_num_heads: 48<br/>(attention heads)"]
    end
    
    E --> B
    F --> C
    G --> C
```

**Embedding Configuration and Output Format**

| Property | Value | Description |
|----------|-------|-------------|
| Embedding Dimension | 1536 | Vector size for each gene representation |
| Model Depth | 40 layers | Number of retention layers for contextual processing |
| Attention Heads | 48 | Multi-head attention configuration |
| Gene Coverage | ~20,000+ | Human genes supported via HGNC mapping |
| Output Format | `.npy` files | NumPy arrays containing embedding matrices |

Sources: [get_gene_emb.py:284-286](), [get_gene_emb.py:358-361]()

## Use Cases and Applications

Gene embeddings extracted from CellFM can be applied to various biological analysis tasks:

```mermaid
graph TB
    subgraph "Gene Embeddings"
        A["CellFM Gene Embeddings<br/>[genes × 1536 dimensions]"]
    end
    
    subgraph "Downstream Applications"
        B["Gene Function Prediction<br/>(GO term classification)"]
        C["Pathway Analysis<br/>(functional enrichment)"]
        D["Gene Clustering<br/>(functional modules)"]
        E["Similarity Analysis<br/>(cosine distance)"]
        F["Transfer Learning<br/>(fine-tuning tasks)"]
    end
    
    A --> B
    A --> C
    A --> D
    A --> E
    A --> F
    
    subgraph "Analysis Methods"
        G["Nearest Neighbor Search"]
        H["Dimensionality Reduction"]
        I["Classification Models"]
        J["Clustering Algorithms"]
    end
    
    B --> I
    C --> I
    D --> J
    E --> G
    F --> I
```

**Gene Embedding Applications**

The extracted embeddings enable several types of biological analysis:

- **Functional Annotation**: Using embeddings as features for gene function prediction models
- **Pathway Discovery**: Identifying co-functional gene modules through embedding clustering
- **Comparative Analysis**: Measuring gene similarity via embedding vector distances
- **Transfer Learning**: Using pre-trained embeddings as initialization for specialized tasks
- **Biological Discovery**: Exploring novel gene relationships through embedding space analysis

Sources: [get_gene_emb.py:332-361]()

---
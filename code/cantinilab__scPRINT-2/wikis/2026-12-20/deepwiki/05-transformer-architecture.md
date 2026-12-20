# Transformer Architecture

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [config/pretrain_large.yml](config/pretrain_large.yml)
- [config/pretrain_medium.yml](config/pretrain_medium.yml)
- [config/pretrain_vlarge.yml](config/pretrain_vlarge.yml)
- [scprint2/model/encoders.py](scprint2/model/encoders.py)
- [scprint2/model/loss.py](scprint2/model/loss.py)
- [scprint2/model/model.py](scprint2/model/model.py)
- [scprint2/model/utils.py](scprint2/model/utils.py)
- [scprint2/tasks/cell_emb.py](scprint2/tasks/cell_emb.py)
- [scprint2/tasks/denoise.py](scprint2/tasks/denoise.py)
- [scprint2/tasks/finetune.py](scprint2/tasks/finetune.py)
- [scprint2/tasks/generate.py](scprint2/tasks/generate.py)
- [scprint2/tasks/grn.py](scprint2/tasks/grn.py)
- [scprint2/tasks/impute.py](scprint2/tasks/impute.py)
- [scprint2/tokenizers/protein_embedder.py](scprint2/tokenizers/protein_embedder.py)
- [scprint2/utils/utils.py](scprint2/utils/utils.py)

</details>



## Purpose and Scope

This document describes the transformer architecture of the scPRINT2 model, focusing on the model's internal structure, attention mechanisms, and data flow from input to output. The architecture consists of specialized encoders for processing gene and expression information, a flexible transformer backbone with multiple attention options, and task-specific decoders.

For information about the loss functions used during training, see [Loss Functions](#3.4). For details about individual encoder implementations, see [Encoders](#3.2). For decoder architectures, see [Decoders](#3.3).

**Sources:** [scprint2/model/model.py:35-636]()

---

## Architecture Overview

The scPRINT2 architecture is a transformer-based model designed to process single-cell RNA-seq data. It takes gene expression profiles as input and produces cell embeddings, expression predictions, and cell type classifications as output.

### System Architecture Diagram

```mermaid
graph TB
    subgraph "Input Data"
        GeneIDs["Gene Position IDs<br/>(batch, seq_len)"]
        Expression["Expression Values<br/>(batch, seq_len)"]
        Depth["Sequencing Depth<br/>(batch, 1)"]
        KNN["KNN Neighbors<br/>(optional, batch, seq_len, k)"]
    end
    
    subgraph "Encoding Layer"
        GeneEnc["GeneEncoder<br/>gene_encoder<br/>d_model dim"]
        ExprEnc["Expression Encoder<br/>expr_encoder<br/>continuous/binned/metacell"]
        PosEnc["PositionalEncoding<br/>pos_encoder<br/>(optional)"]
        ClassEnc["CategoryValueEncoder<br/>class_encoder<br/>for cell embeddings"]
    end
    
    subgraph "Transformer Backbone"
        MainTrans["FlashTransformer<br/>transformer<br/>nlayers × nhead"]
        CellTrans["Cell Transformer<br/>cell_transformer<br/>(optional, cross-attn)"]
    end
    
    subgraph "Output Layer"
        ExprDec["ExprDecoder<br/>expr_decoder<br/>ZINB params: μ, θ, π"]
        ClsDec["ClsDecoder<br/>cls_decoders<br/>multi-class predictions"]
        MVCDec["MVCDecoder<br/>mvc_decoder<br/>(optional)"]
    end
    
    subgraph "Outputs"
        CellEmb["Cell Embeddings<br/>multi-scale: 256→8 dims"]
        ExprPred["Expression Prediction<br/>μ, θ, π tensors"]
        ClassPred["Class Predictions<br/>9 ontology classes"]
    end
    
    GeneIDs --> GeneEnc
    Expression --> ExprEnc
    KNN --> ExprEnc
    
    GeneEnc --> PosEnc
    PosEnc --> MainTrans
    ExprEnc --> MainTrans
    ClassEnc --> MainTrans
    
    MainTrans --> CellTrans
    MainTrans --> ExprDec
    CellTrans --> ClsDec
    MainTrans --> MVCDec
    
    ExprDec --> ExprPred
    ClsDec --> ClassPred
    CellTrans --> CellEmb
    MVCDec --> ExprPred
    
    style MainTrans fill:#f9f,stroke:#333,stroke-width:3px
    style GeneEnc fill:#bbf,stroke:#333,stroke-width:2px
    style ExprEnc fill:#bbf,stroke:#333,stroke-width:2px
```

**Sources:** [scprint2/model/model.py:35-636](), [scprint2/model/model.py:99-262]()

---

## Input Processing Pipeline

### Gene Encoder

The `GeneEncoder` class embeds gene identities into a continuous vector space. It supports two modes:

1. **Standard embedding**: Learnable embedding layer initialized randomly
2. **Pretrained embedding**: Uses protein language model embeddings (ESM2/ESM3) loaded from parquet files

```mermaid
graph LR
    subgraph "Gene Encoding Modes"
        GeneIDs["Gene IDs<br/>(batch, seq_len)"]
        
        StdPath["Standard Mode<br/>nn.Embedding"]
        PrePath["Pretrained Mode<br/>Memory-mapped<br/>ESM2/ESM3"]
        
        Adapter["Optional Adapter<br/>finetune_gene_emb<br/>Linear→ReLU→Linear"]
        
        Output["Gene Embeddings<br/>(batch, seq_len, d_model)"]
    end
    
    GeneIDs --> StdPath
    GeneIDs --> PrePath
    StdPath --> Output
    PrePath --> Adapter
    Adapter --> Output
```

The gene encoder can optionally use memory-mapped embeddings for efficient loading of large pretrained models. When `finetune_gene_emb=True`, adapter layers are added on top of frozen embeddings.

**Key Parameters:**
- `precpt_gene_emb`: Path to pretrained embedding parquet file
- `memmap_gene_emb`: Enable memory-mapping for large files
- `finetune_gene_emb`: Add trainable adapter layers
- `freeze_embeddings`: Freeze base embeddings during training

**Sources:** [scprint2/model/encoders.py:13-126](), [scprint2/model/model.py:368-413]()

---

### Expression Encoder

The expression encoder transforms raw expression values into embeddings. It supports three styles:

#### Continuous Expression Encoder

Uses an MLP to encode continuous expression values:

```mermaid
graph LR
    Expr["Expression<br/>(batch, seq_len)"] --> Unsqueeze["Unsqueeze<br/>(batch, seq_len, 1)"]
    Unsqueeze --> Linear1["Linear(1, d_model)"]
    Linear1 --> LN1["LayerNorm"]
    LN1 --> ReLU1["ReLU"]
    ReLU1 --> Dropout1["Dropout"]
    Dropout1 --> Linear2["Linear(d_model, d_model)"]
    Linear2 --> Output["Output<br/>(batch, seq_len, d_model)"]
```

**Sources:** [scprint2/model/encoders.py:244-297](), [scprint2/model/model.py:425-428]()

#### Binned Expression Encoder

Uses learned embeddings for discretized expression bins:

```mermaid
graph LR
    Expr["Expression<br/>(batch, seq_len)"] --> Bin["Binning Function"]
    Bin --> Indices["Bin Indices<br/>(batch, seq_len)"]
    Indices --> Embedding["nn.Embedding<br/>(n_input_bins, d_model)"]
    Embedding --> Output["Output<br/>(batch, seq_len, d_model)"]
```

**Sources:** [scprint2/model/encoders.py:390-420](), [scprint2/model/model.py:429-432]()

#### Metacell Expression Encoder (EasyExprGNN)

Aggregates information from K-nearest neighbors using a DeepSets-inspired architecture:

```mermaid
graph TB
    subgraph "Self Branch"
        SelfExpr["Self Expression<br/>(batch, seq_len, 1)"]
        SelfMLP["MLP<br/>Linear→LayerNorm→ReLU"]
        SelfOut["Self Features<br/>(batch, seq_len, d/2)"]
    end
    
    subgraph "Neighbor Branch"
        NeighborExpr["Neighbor Expression<br/>(batch, seq_len, k_neighbors)"]
        EdgeInfo["Edge Info<br/>(batch, seq_len, k_neighbors)"]
        Concat1["Concatenate"]
        NeighborMLP["MLP<br/>Linear→LayerNorm→ReLU"]
        Sum["Sum over neighbors"]
        NeighborOut["Neighbor Features<br/>(batch, seq_len, d/2)"]
    end
    
    subgraph "Shared Layers"
        ConcatAll["Concatenate<br/>Self + Neighbor"]
        SharedMLP["Shared MLP<br/>Linear→LayerNorm→ReLU"]
        FinalOut["Output<br/>(batch, seq_len, output_dim)"]
    end
    
    SelfExpr --> SelfMLP --> SelfOut
    NeighborExpr --> Concat1
    EdgeInfo --> Concat1
    Concat1 --> NeighborMLP --> Sum --> NeighborOut
    
    SelfOut --> ConcatAll
    NeighborOut --> ConcatAll
    ConcatAll --> SharedMLP --> FinalOut
```

This architecture processes self and neighbor information separately before combining them, allowing the model to learn from local cell neighborhoods.

**Sources:** [scprint2/model/encoders.py:422-541](), [scprint2/model/model.py:433-444]()

---

### Positional Encoding

The optional `PositionalEncoding` module adds genomic position information using sinusoidal encodings:

```python
# Position encoding formula
pe[pos, 2i] = sin(pos / 10000^(2i/d_model))
pe[pos, 2i+1] = cos(pos / 10000^(2i/d_model))
```

This is stored as a buffer and indexed by gene position during forward pass. Note that this feature is not used in the current version of scPRINT-2 but remains for backward compatibility.

**Sources:** [scprint2/model/encoders.py:128-180](), [scprint2/model/model.py:355-367](), [scprint2/model/model.py:414-422]()

---

## Transformer Backbone

### Main Transformer

The core transformer is implemented using the `FlashTransformer` class from the `simpler_flash` library. It processes concatenated token sequences containing:
- Gene embeddings
- Expression embeddings  
- Cell-level tokens (embeddings for cell types, organism, etc.)
- Optional metacell token

```mermaid
graph TB
    subgraph "Token Sequence Construction"
        CellTokens["Cell Tokens<br/>(len(classes) + 1)"]
        MetacellToken["Metacell Token<br/>(optional)"]
        GeneExpTokens["Gene + Expression<br/>(seq_len tokens)"]
        
        CellTokens --> Concat["Concatenate"]
        MetacellToken --> Concat
        GeneExpTokens --> Concat
        Concat --> Sequence["Full Sequence<br/>(batch, total_tokens, d_model)"]
    end
    
    subgraph "Transformer Layers"
        Sequence --> Layer1["Layer 1<br/>Attention + FFN"]
        Layer1 --> Layer2["Layer 2<br/>Attention + FFN"]
        Layer2 --> Dots["..."]
        Dots --> LayerN["Layer nlayers<br/>Attention + FFN"]
    end
    
    subgraph "Output Features"
        LayerN --> CellFeats["Cell Features<br/>(batch, n_cell_tokens, d_model)"]
        LayerN --> GeneFeats["Gene Features<br/>(batch, seq_len, d_model)"]
    end
```

**Attention Mechanism Options:**

| Attention Type | Description | Use Case |
|---------------|-------------|----------|
| `normal` | Standard PyTorch scaled dot-product | Default, most compatible |
| `legacy-flash` | Flash Attention v2 via simpler-flash | GPU acceleration, large sequences |
| `performer` | Performer linear attention | Memory efficiency, very long sequences |
| `hyper` | Compressed hyperbolic attention | Special geometric constraints |
| `criss-cross` | Criss-cross attention pattern | Structured spatial data |

**Sources:** [scprint2/model/model.py:488-521](), [config/pretrain_large.yml:1-19](), [config/pretrain_medium.yml:1-20]()

---

### Multi-Query Attention (MQA) / Grouped Query Attention (GQA)

The transformer supports efficient attention computation through reduced key-value heads:

```mermaid
graph LR
    subgraph "Standard Multi-Head Attention"
        Input1["Input"] --> Q1["Query Heads<br/>nhead=8"]
        Input1 --> K1["Key Heads<br/>nhead=8"]
        Input1 --> V1["Value Heads<br/>nhead=8"]
    end
    
    subgraph "Multi-Query / Grouped Query Attention"
        Input2["Input"] --> Q2["Query Heads<br/>nhead=8"]
        Input2 --> K2["Key Heads<br/>num_heads_kv=4"]
        Input2 --> V2["Value Heads<br/>num_heads_kv=4"]
        
        K2 -.broadcast.-> K2B["Broadcast to 8"]
        V2 -.broadcast.-> V2B["Broadcast to 8"]
    end
```

This reduces memory and computation costs by sharing key-value pairs across query heads.

**Configuration Examples:**

```yaml
# Medium model (config/pretrain_medium.yml)
nhead: 8
num_heads_kv: 4

# Large model (config/pretrain_large.yml)  
nhead: 20
num_heads_kv: 5

# Very large model (config/pretrain_vlarge.yml)
nhead: 32
num_heads_kv: 8
```

**Sources:** [scprint2/model/model.py:508-521](), [config/pretrain_medium.yml:4-5](), [config/pretrain_large.yml:5-6](), [config/pretrain_vlarge.yml:5-6]()

---

### Cell Transformer (Optional)

When `cell_specific_blocks=True`, a separate transformer processes cell-level representations with cross-attention to gene features:

```mermaid
graph TB
    subgraph "Gene Processing"
        GeneEmb["Gene Embeddings<br/>(batch, seq_len, d_model)"]
        MainTrans["Main Transformer<br/>nlayers layers"]
        GeneFeats["Gene Features<br/>(batch, seq_len, d_model)"]
        
        GeneEmb --> MainTrans --> GeneFeats
    end
    
    subgraph "Cell Processing"
        CellEmb["Cell Embeddings<br/>(batch, n_classes+1, d_model_cell)"]
        CellTrans["Cell Transformer<br/>nlayers_cell layers<br/>with cross-attention"]
        CellFeats["Cell Features<br/>(batch, n_classes+1, d_model_cell)"]
        
        CellEmb --> CellTrans --> CellFeats
    end
    
    GeneFeats -.cross-attention.-> CellTrans
```

The cell transformer has separate dimension (`d_model_cell`), number of layers (`nlayers_cell`), and attention heads (`nhead_cell`) from the main transformer, allowing independent scaling of cell-level and gene-level processing.

**Sources:** [scprint2/model/model.py:522-534](), [config/pretrain_large.yml:11-13](), [config/pretrain_vlarge.yml:9-11]()

---

## Forward Pass Data Flow

### Training Forward Pass

During training, the model performs masked prediction with optional denoising:

```mermaid
graph TB
    Input["Input Batch<br/>gene_pos, expression, depth"]
    
    subgraph "Masking & Noise"
        Input --> Mask["Apply Mask<br/>mask_ratio: 0.15-0.3"]
        Mask --> Noise["Apply Noise<br/>noise: 0.4-0.6"]
    end
    
    subgraph "Encoding"
        Noise --> GeneEnc["Gene Encoding"]
        Noise --> ExprEnc["Expression Encoding"]
        GeneEnc --> Add["Add & Combine"]
        ExprEnc --> Add
    end
    
    subgraph "Transformer Processing"
        Add --> Trans["Transformer Forward"]
        Trans --> Split["Split Output"]
        Split --> GeneOut["Gene Outputs"]
        Split --> CellOut["Cell Outputs"]
    end
    
    subgraph "Decoding & Loss"
        GeneOut --> ExprDec["Expression Decoder"]
        CellOut --> ClsDec["Classification Decoders"]
        
        ExprDec --> ZINBLoss["ZINB Loss"]
        ClsDec --> ClassLoss["Classification Loss"]
        CellOut --> ContrastLoss["Contrastive Loss"]
    end
    
    ZINBLoss --> TotalLoss["Total Loss<br/>weighted sum"]
    ClassLoss --> TotalLoss
    ContrastLoss --> TotalLoss
```

**Sources:** [scprint2/model/model.py:843-1056](), [scprint2/model/loss.py:109-158]()

---

### Inference Forward Pass

During inference, the model generates predictions without masking:

```mermaid
graph TB
    Input["Input Batch<br/>gene_pos, expression, depth"]
    
    subgraph "Encoding"
        Input --> GeneEnc["Gene Encoding"]
        Input --> ExprEnc["Expression Encoding"]
        GeneEnc --> Combine["Combine Embeddings"]
        ExprEnc --> Combine
    end
    
    subgraph "Transformer"
        Combine --> Trans["Transformer"]
        Trans --> GeneFeats["Gene Features"]
        Trans --> CellFeats["Cell Features"]
    end
    
    subgraph "Output Generation"
        GeneFeats --> ExprDec["Expression Decoder"]
        ExprDec --> ZINB["μ, θ, π parameters"]
        
        CellFeats --> Compress["Compressor<br/>(VAE or FSQ)"]
        Compress --> Emb["Cell Embeddings"]
        
        CellFeats --> ClsDec["Classification Decoders"]
        ClsDec --> Classes["Class Predictions<br/>9 ontology types"]
    end
    
    ZINB --> AnnData["AnnData Output"]
    Emb --> AnnData
    Classes --> AnnData
```

**Sources:** [scprint2/model/model.py:1353-1586](), [scprint2/tasks/cell_emb.py:25-351]()

---

## Model Size Variants

scPRINT2 comes in four pre-configured sizes:

### Model Configurations

| Model | Parameters | d_model | nlayers | nhead | num_heads_kv | Strategy |
|-------|-----------|---------|---------|-------|--------------|----------|
| **Small** | ~30M | 256 | 8 | 4 | 2 | DDP |
| **Medium** | 90M | 512 | 16 | 8 | 4 | DDP |
| **Large** | 400M | 1280 | 30 | 20 | 5 | DDP |
| **Very Large** | 1.6B | 2048 | 30 | 32 | 8 | FSDP |

### Cell Transformer Scaling

The cell transformer dimensions scale with the main model:

| Model | d_model_cell | nlayers_cell | nhead_cell |
|-------|--------------|--------------|------------|
| Medium | 256 | 6 | 4 |
| Large | 512 | 6 | 8 |
| Very Large | 512 | 10 | 8 |

### Training Strategy by Size

- **Small/Medium**: Use DDP (Distributed Data Parallel) with full model replication
- **Large**: Use DDP with gradient clipping (clip_val=2)
- **Very Large**: Use FSDP (Fully Sharded Data Parallel) with parameter sharding and gradient checkpointing

**Sources:** [config/pretrain_medium.yml:1-20](), [config/pretrain_large.yml:1-19](), [config/pretrain_vlarge.yml:1-19]()

---

## Attention Pattern Extraction for GRN Inference

The transformer architecture supports extracting attention patterns for gene regulatory network inference:

```mermaid
graph TB
    subgraph "Attention Capture"
        Forward["Forward Pass"]
        Forward --> Layers["Specific Layers<br/>get_attention_layer=[0,1]"]
        Layers --> QK["Extract Q, K, V<br/>per head"]
    end
    
    subgraph "Aggregation Modes"
        QK --> Mode{head_agg}
        Mode -->|"mean_full"| PreComp["Precompute Attention<br/>softmax(Q·K^T)<br/>then average"]
        Mode -->|"mean"| PostComp["Compute Q·K^T<br/>then average<br/>then softmax"]
        Mode -->|"none"| NoAgg["Keep all heads<br/>separate"]
    end
    
    subgraph "Processing"
        PreComp --> Process["Attention Processing<br/>preprocess: softmax/sinkhorn"]
        PostComp --> Process
        NoAgg --> Process
        Process --> Filter["Filtration<br/>thresh/top-k/tmfg"]
    end
    
    Filter --> GRN["Gene Regulatory Network<br/>.varp['GRN']"]
```

The `Attention` class in the model accumulates attention patterns across batches:

**Key Methods:**
- `add_qk()`: Accumulate Q and K vectors for post-hoc attention computation
- `add_attn()`: Accumulate pre-computed attention matrices
- `get()`: Retrieve averaged attention patterns

**Sources:** [scprint2/model/utils.py:513-638](), [scprint2/tasks/grn.py:36-454]()

---

## Advanced Features

### Attention Bias

The model supports optional attention biases loaded from sparse matrices:

```python
# Load attention bias matrix (e.g., gene-gene regulatory priors)
attn_bias = scipy.sparse.load_npz(attn_bias_file)  # shape: (n_genes, n_genes)
```

This bias is added to attention scores before softmax, allowing incorporation of prior biological knowledge.

**Sources:** [scprint2/model/model.py:311](), [scprint2/model/model.py:149-150]()

---

### Gradient Checkpointing

For very large models, gradient checkpointing trades computation for memory:

```yaml
# Very large model configuration
model:
  checkpointing: True  # Enable gradient checkpointing
```

This is automatically handled by the `FlashTransformer` implementation when training billion-parameter models.

**Sources:** [config/pretrain_vlarge.yml:12]()

---

### Drop Path (Stochastic Depth)

The model supports drop path regularization to improve generalization:

```python
# Drop path rate increases linearly from first to last layer
drop_path_rate = 0.1  # 10% drop probability at final layer
```

This randomly drops entire transformer layers during training to prevent overfitting in deep models.

**Sources:** [scprint2/model/model.py:80](), [scprint2/model/model.py:213](), [scprint2/model/model.py:519]()

---

## Summary

The scPRINT2 transformer architecture consists of:

1. **Flexible input encoding** supporting continuous, binned, and graph-based (metacell) expression representations
2. **Efficient transformer backbone** with multiple attention mechanism options and Multi-Query Attention
3. **Optional cell-specific transformer** with cross-attention for enhanced cell representation learning
4. **Multi-scale output generation** producing cell embeddings, expression predictions, and multi-class annotations
5. **Four model sizes** ranging from 90M to 1.6B parameters with appropriate distributed training strategies

The architecture is designed for scalability, efficiency, and adaptability to diverse single-cell analysis tasks.

**Sources:** [scprint2/model/model.py:35-636](), [scprint2/model/encoders.py:1-640](), [config/pretrain_medium.yml:1-20](), [config/pretrain_large.yml:1-19](), [config/pretrain_vlarge.yml:1-19]()

---
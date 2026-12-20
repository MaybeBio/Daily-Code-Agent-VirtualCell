# Encoders

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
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



This document describes the encoder components in scPRINT-2's transformer architecture. Encoders transform raw biological data (gene identities, expression values, genomic positions, cell metadata) into continuous vector representations suitable for the transformer backbone. For information about how these embeddings are decoded into biological predictions, see [Decoders](#3.3). For the overall transformer architecture, see [Transformer Architecture](#3.1).

**Sources:** [scprint2/model/encoders.py:1-669]()

## Purpose and Scope

The encoder layer is responsible for converting heterogeneous biological inputs into a unified embedding space. scPRINT-2 employs multiple specialized encoders that process different data modalities:

- **Gene identities** → Gene Encoder
- **Expression values** → Expression Encoders (continuous/binned/metacell styles)
- **Genomic positions** → Positional Encoder (optional, legacy)
- **Cell metadata** → Categorical Encoders

Each encoder produces fixed-dimensional embeddings that are combined and fed into the transformer layers.

## Encoder System Architecture

```mermaid
graph TB
    subgraph "Input Data"
        GeneIDs["Gene IDs<br/>(token indices)"]
        ExprVals["Expression Values<br/>(counts/TPM)"]
        GeneLocs["Gene Locations<br/>(genomic positions)"]
        CellMeta["Cell Metadata<br/>(categories)"]
        KNN["KNN Neighbors<br/>(for metacell)"]
    end
    
    subgraph "Encoder Layer"
        GeneEnc["GeneEncoder<br/>embeddings or memmap"]
        
        subgraph "Expression Encoders"
            ContEnc["ContinuousValueEncoder<br/>MLP projection"]
            BinEnc["CategoryValueEncoder<br/>learned bins"]
            MetaEnc["EasyExprGNN<br/>DeepSets aggregation"]
        end
        
        PosEnc["PositionalEncoding<br/>sinusoidal (legacy)"]
        CatEnc["CategoryValueEncoder<br/>class tokens"]
    end
    
    subgraph "Combined Embeddings"
        GeneEmb["Gene Embeddings<br/>[batch, seq_len, d_model]"]
        ExprEmb["Expression Embeddings<br/>[batch, seq_len, d_model]"]
        PosEmb["Position Embeddings<br/>(optional)"]
        ClassEmb["Class Embeddings<br/>(optional)"]
    end
    
    subgraph "Transformer Input"
        FinalEmb["Combined Token Embeddings<br/>gene + expr + pos"]
    end
    
    GeneIDs --> GeneEnc
    ExprVals --> ContEnc
    ExprVals --> BinEnc
    ExprVals --> MetaEnc
    KNN --> MetaEnc
    GeneLocs --> PosEnc
    CellMeta --> CatEnc
    
    GeneEnc --> GeneEmb
    ContEnc --> ExprEmb
    BinEnc --> ExprEmb
    MetaEnc --> ExprEmb
    PosEnc --> PosEmb
    CatEnc --> ClassEmb
    
    GeneEmb --> FinalEmb
    ExprEmb --> FinalEmb
    PosEmb --> FinalEmb
    ClassEmb --> FinalEmb
```

**Sources:** [scprint2/model/model.py:353-466](), [scprint2/model/encoders.py:1-669]()

## Gene Encoder

### GeneEncoder Class

The `GeneEncoder` class converts gene token indices into dense vector representations. It supports both standard PyTorch embeddings and memory-mapped embeddings for handling large pretrained weights.

| Parameter | Type | Description |
|-----------|------|-------------|
| `num_embeddings` | int | Vocabulary size (number of genes) |
| `embedding_dim` | int | Output dimension (d_model) |
| `padding_idx` | Optional[int] | Index for padding tokens |
| `weights` | Optional[Tensor] | Pretrained embedding matrix |
| `weights_file` | Optional[str] | Path to parquet file with embeddings |
| `freeze` | bool | Whether to freeze embeddings during training |

**Sources:** [scprint2/model/encoders.py:13-126]()

### Memory-Mapped Embeddings

When `weights_file` is provided, the encoder creates a memory-mapped numpy array instead of loading all embeddings into GPU memory. This is essential for models with large gene vocabularies and high-dimensional protein embeddings from ESM2/ESM3.

```mermaid
graph LR
    subgraph "Standard Mode"
        ParquetStd["Parquet File<br/>~23k genes × 1280 dims"] --> TensorStd["PyTorch Tensor<br/>in GPU memory"]
        TensorStd --> EmbLayerStd["nn.Embedding"]
    end
    
    subgraph "Memory-Mapped Mode"
        ParquetMmap["Parquet File<br/>~23k genes × 1280 dims"] --> MmapFile["Memory-mapped .mmap<br/>on disk"]
        MmapFile --> LazyLoad["Lazy loading<br/>on forward pass"]
        LazyLoad --> GPUCache["Cached on GPU<br/>per batch"]
    end
    
    EmbLayerStd --> Forward["forward(x)"]
    GPUCache --> Forward
```

The memory-mapped approach is enabled when `memmap_gene_emb=True` in model initialization. The encoder creates a `.mmap` file alongside the parquet file on first load, then reuses it in subsequent runs.

**Key Implementation Details:**
- Lines 44-83: Memory map creation and loading logic
- Lines 92-114: Forward pass with lazy loading and caching via `self.loc` and `self.enc`
- Line 58: Embeddings resized to `d_model` using `AdaptiveAvgPool1d`

**Sources:** [scprint2/model/encoders.py:36-123](), [scprint2/model/model.py:368-399]()

### Integration in Model

The gene encoder is initialized in the main model with optional pretrained embeddings:

```mermaid
graph TB
    Init["Model Initialization"] --> CheckFile{"precpt_gene_emb<br/>provided?"}
    CheckFile -->|Yes| LoadParquet["Load parquet file<br/>Filter genes to vocabulary"]
    CheckFile -->|No| CreateRandom["Create random<br/>nn.Embedding"]
    
    LoadParquet --> CheckMemmap{"memmap_gene_emb<br/>= True?"}
    CheckMemmap -->|Yes| MmapEnc["GeneEncoder with<br/>weights_file"]
    CheckMemmap -->|No| StdEnc["GeneEncoder with<br/>weights tensor"]
    
    MmapEnc --> CheckFT{"finetune_gene_emb<br/>= True?"}
    StdEnc --> CheckFT
    CreateRandom --> CheckFT
    
    CheckFT -->|Yes| AddAdapter["Wrap in Sequential<br/>Linear + ReLU + Linear"]
    CheckFT -->|No| Final["self.gene_encoder"]
    AddAdapter --> Final
```

**Sources:** [scprint2/model/model.py:368-413]()

## Expression Encoders

scPRINT-2 supports three expression embedding styles, controlled by the `expr_emb_style` parameter:

| Style | Encoder Class | Use Case |
|-------|---------------|----------|
| `continuous` | `ContinuousValueEncoder` | Standard RNA-seq count data |
| `binned` | `CategoryValueEncoder` | Discretized expression bins |
| `metacell` | `EasyExprGNN` | Aggregated neighbor information |

**Sources:** [scprint2/model/model.py:424-456]()

### Continuous Expression Encoder

The `ContinuousValueEncoder` processes raw expression counts through a multi-layer perceptron with layer normalization and dropout.

**Architecture:**
1. Input: Expression values `[batch, seq_len]`
2. Expand last dimension to `[batch, seq_len, 1]`
3. Pass through `layers` MLPs with LayerNorm, ReLU, Dropout
4. Output: `[batch, seq_len, d_model]`

**Configuration:**
- `layers`: Number of MLP layers (default: 3)
- `dropout`: Dropout rate
- `max_value`: Clipping threshold (default: 100,000)

The encoder applies clamping to handle outlier expression values and optional masking for missing genes.

**Sources:** [scprint2/model/encoders.py:244-297](), [scprint2/model/model.py:426-428]()

### Binned Expression Encoder

For discretized expression data, `CategoryValueEncoder` provides learned embeddings for expression bins. This is specified when `expr_emb_style="binned"` and requires `n_input_bins > 0`.

**Implementation:**
- Uses standard `nn.Embedding` layer
- Maps bin indices to `d_model` dimensional vectors
- Assumes expression values are pre-binned into discrete categories

**Note:** Binned encoding requires `normalization="raw"` (no normalization applied).

**Sources:** [scprint2/model/encoders.py:390-420](), [scprint2/model/model.py:429-432]()

### Metacell Expression Encoder (EasyExprGNN)

The `EasyExprGNN` encoder implements a DeepSets-inspired architecture to aggregate information from k-nearest neighbor cells. This is the primary encoder when `expr_emb_style="metacell"`.

```mermaid
graph TB
    subgraph "Input Processing"
        SelfExpr["Self Expression<br/>[batch, seq_len]"] --> SelfMLP["Self MLP<br/>self_layers"]
        Neighbors["KNN Neighbors<br/>[batch, seq_len, k]"] --> NeighborMLP["Neighbor MLP<br/>neighbors_layers"]
        EdgeInfo["Edge Info<br/>(distances)"] --> NeighborMLP
    end
    
    subgraph "Aggregation"
        SelfMLP --> SelfEmb["Self Embeddings<br/>[batch, seq_len, d/2]"]
        NeighborMLP --> NeighSum["Sum over neighbors<br/>[batch, seq_len, d/2]"]
        SelfEmb --> Concat["Concatenate"]
        NeighSum --> Concat
    end
    
    subgraph "Shared Processing"
        Concat --> Combined["Combined<br/>[batch, seq_len, d]"]
        Combined --> SharedMLP["Shared MLP<br/>shared_layers"]
        SharedMLP --> Output["Output<br/>[batch, seq_len, output_dim]"]
    end
```

**Architecture Components:**

1. **Neighbor Branch** (`neighbors_layers`):
   - Input: `[expr, edge_info]` of shape `[batch, seq_len, k, 2]`
   - Processes each neighbor with shared MLP
   - Sums over neighbor dimension
   - Output: `[batch, seq_len, self_dim/2]`

2. **Self Branch** (`self_layers`):
   - Input: Expression values `[batch, seq_len, 1]`
   - Independent MLP for self-expression
   - Output: `[batch, seq_len, self_dim/2]`

3. **Shared Layers** (`shared_layers`):
   - Concatenates self and neighbor embeddings
   - Further MLP processing
   - Output: `[batch, seq_len, output_dim]`

**Parameters:**

| Parameter | Default | Description |
|-----------|---------|-------------|
| `self_dim` | 64 | Dimension before concatenation |
| `output_dim` | 32 | Final output dimension |
| `self_layers` | 2 | Depth of self MLP |
| `neighbors_layers` | 2 | Depth of neighbor MLP |
| `shared_layers` | 2 | Depth of shared MLP |
| `dropout` | 0.1 | Dropout rate |

**Sources:** [scprint2/model/encoders.py:422-541](), [scprint2/model/model.py:434-439]()

### Expression Encoder Selection

The model selects the appropriate encoder based on configuration:

```mermaid
graph TD
    Start["expr_emb_style"] --> CheckStyle{"Style?"}
    CheckStyle -->|continuous| Cont["ContinuousValueEncoder<br/>expr_d_model, dropout, expr_encoder_layers"]
    CheckStyle -->|binned| Bin["CategoryValueEncoder<br/>n_input_bins, expr_d_model"]
    CheckStyle -->|metacell| Meta["EasyExprGNN<br/>self_dim, output_dim, shared_layers"]
    
    Cont --> Assign["self.expr_encoder"]
    Bin --> Assign
    Meta --> Assign
    
    Bin --> Assert["Assert: n_input_bins > 0<br/>normalization = 'raw'"]
```

**Sources:** [scprint2/model/model.py:424-444]()

## Positional Encoder

The `PositionalEncoding` class provides sinusoidal positional encodings based on genomic locations. This encoder is **legacy** and not used in current scPRINT-2 models.

### Sinusoidal Encoding Formula

For a gene at genomic position `pos` with embedding dimension `d_model`:

- `PE(pos, 2i) = sin(pos / 10000^(2i/d_model))`
- `PE(pos, 2i+1) = cos(pos / 10000^(2i/d_model))`

### Implementation

The encoder pre-computes all positional embeddings and stores them in a buffer. During forward pass, it performs index selection based on gene positions.

**Key Methods:**
- `__init__`: Pre-computes sinusoidal embeddings for all positions
- `forward(gene_pos)`: Looks up embeddings by position indices

**Note:** The docstring explicitly states "not used in the current version of scprint-2" (line 144).

**Sources:** [scprint2/model/encoders.py:128-180](), [scprint2/model/model.py:415-422]()

## Categorical Encoders

### Class Encoder

The model uses `CategoryValueEncoder` to embed cell-level categorical metadata. This encoder creates learnable embeddings for class tokens that are prepended to the gene sequence.

**Initialization:**
```python
self.class_encoder = encoders.CategoryValueEncoder(
    len(self.classes) + 1,  # +1 for base cell embedding
    d_model if not cell_specific_blocks else d_model_cell,
)
```

The `+1` accounts for a base cell embedding token that stores general cell-specific information (depth, time, etc.).

**Sources:** [scprint2/model/model.py:460-463]()

### Metacell Token Encoder

When `use_metacell_token=True`, an additional encoder distinguishes single cells from metacells:

```python
self.metacell_encoder = encoders.CategoryValueEncoder(2, d_model)
```

This creates embeddings for two categories: `0` (single cell) and `1` (metacell).

**Sources:** [scprint2/model/model.py:465-466]()

## Encoder Integration Flow

The following diagram shows how different encoders are combined in the model's forward pass:

```mermaid
graph TB
    subgraph "Input Batch"
        GenePos["gene_pos<br/>[batch, seq_len]"]
        Expression["expression<br/>[batch, seq_len]"]
        Depth["depth<br/>[batch]"]
        KNNCells["knn_cells<br/>[batch, seq_len, k]"]
        KNNInfo["knn_cells_info<br/>[batch, seq_len, k]"]
    end
    
    subgraph "Gene Encoding Path"
        GenePos --> GeneEnc["self.gene_encoder<br/>forward(gene_pos)"]
        GeneEnc --> GeneEmbed["gene_embed<br/>[batch, seq_len, d_model]"]
    end
    
    subgraph "Expression Encoding Path"
        Expression --> ExprCheck{"expr_emb_style?"}
        KNNCells --> ExprCheck
        KNNInfo --> ExprCheck
        
        ExprCheck -->|continuous| ContPath["self.expr_encoder<br/>forward(expression)"]
        ExprCheck -->|binned| BinPath["self.expr_encoder<br/>forward(expression)"]
        ExprCheck -->|metacell| MetaPath["self.expr_encoder<br/>forward(expr, neighbors, info)"]
        
        ContPath --> ExprEmbed["expr_embed<br/>[batch, seq_len, d_model]"]
        BinPath --> ExprEmbed
        MetaPath --> ExprEmbed
    end
    
    subgraph "Position Encoding Path"
        GenePos --> PosCheck{"pos_encoder<br/>exists?"}
        PosCheck -->|Yes| PosEnc["self.pos_encoder<br/>forward(gene_pos)"]
        PosCheck -->|No| NoPosEmbed["No position encoding"]
        PosEnc --> PosEmbed["pos_embed<br/>[batch, seq_len, d_model]"]
    end
    
    subgraph "Combination"
        GeneEmbed --> Add["element-wise addition"]
        ExprEmbed --> Add
        PosEmbed --> Add
        Add --> Combined["src<br/>[batch, seq_len, d_model]"]
    end
    
    subgraph "Class Tokens"
        Depth --> ClassEnc["self.class_encoder<br/>forward(class_indices)"]
        ClassEnc --> ClassEmbed["class_embed<br/>[batch, n_classes+1, d_model]"]
        ClassEmbed --> Prepend["Prepend to src"]
        Combined --> Prepend
    end
    
    Prepend --> TransformerInput["Input to Transformer<br/>[batch, n_classes+1+seq_len, d_model]"]
```

**Key Points:**

1. **Gene and Expression embeddings are added element-wise**, not concatenated
2. **Position embeddings** (when present) are also added to the sum
3. **Class tokens are prepended** to the sequence, not added
4. The final sequence length is `n_class_tokens + seq_len`

**Sources:** [scprint2/model/model.py:353-466](), [scprint2/model/model.py:1327-1412]()

## Encoder Parameter Summary

| Encoder | Key Parameters | Typical Values | Trainable |
|---------|---------------|----------------|-----------|
| GeneEncoder | `num_embeddings`, `embedding_dim` | 23k genes, 256-512 dims | Optional (freeze parameter) |
| ContinuousValueEncoder | `d_model`, `layers`, `dropout` | 256, 3, 0.1 | Yes |
| CategoryValueEncoder | `num_embeddings`, `embedding_dim` | Varies, d_model | Yes |
| EasyExprGNN | `self_dim`, `output_dim`, `shared_layers` | 64, 32, 2 | Yes |
| PositionalEncoding | `d_model`, `gene_pos_enc` | 256, gene positions | No (buffer) |

**Sources:** [scprint2/model/model.py:36-98](), [scprint2/model/encoders.py:1-669]()

## Usage Examples in Code

### Model Initialization with Encoders

The model's `__init__` method in [scprint2/model/model.py:353-466]() demonstrates encoder setup:

1. **Gene encoder** (lines 368-413): Loads pretrained embeddings or creates random
2. **Position encoder** (lines 415-422): Optional sinusoidal encoding
3. **Expression encoder** (lines 424-456): Style-dependent selection
4. **Class encoder** (lines 460-463): For categorical metadata
5. **Metacell encoder** (lines 465-466): Optional metacell token

### Forward Pass Integration

In the model's `_encode` method [scprint2/model/model.py:1327-1412](), encoders are applied:

1. Gene encoding: `gene_emb = self.gene_encoder(gene_pos)` (line ~1350)
2. Expression encoding: Depends on `expr_emb_style` (lines ~1360-1380)
3. Position encoding: `+ self.pos_encoder(gene_pos)` if present (line ~1390)
4. Class encoding: Prepended to sequence (lines ~1400-1410)

**Sources:** [scprint2/model/model.py:1327-1412]()

---
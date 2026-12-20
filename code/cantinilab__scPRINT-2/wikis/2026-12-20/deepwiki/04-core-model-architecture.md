# Core Model Architecture

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Makefile](Makefile)
- [README.md](README.md)
- [docs/index.md](docs/index.md)
- [docs/tokenizers.md](docs/tokenizers.md)
- [mkdocs.yml](mkdocs.yml)
- [scprint2/__init__.py](scprint2/__init__.py)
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
- [tests/test_base.py](tests/test_base.py)

</details>



## Purpose and Scope

This document provides a comprehensive overview of scPRINT2's core model architecture, including its transformer-based design, component organization, and data flow patterns. For detailed information about specific components, see:
- [Transformer Architecture](#3.1) - Attention mechanisms and layer organization
- [Encoders](#3.2) - Input encoding strategies for genes, expression, and metadata
- [Decoders](#3.3) - Output prediction heads for expression and classification
- [Loss Functions](#3.4) - Training objectives and their combinations
- [Model Variants](#3.5) - Different model sizes and configurations

This page focuses on the `scPRINT2` class structure, component relationships, and overall system design rather than implementation details.

## Architecture Overview

scPRINT2 is a transformer-based foundation model implemented as a PyTorch Lightning module. The architecture consists of three main stages: encoding, transformation, and decoding. Input genes and their expression values are encoded into continuous representations, processed through transformer layers, and decoded into various predictions including reconstructed expression, cell type classifications, and embeddings.

The model supports multiple organisms (16 species by default), handles variable-length gene sequences, and provides flexible training objectives through configurable loss components. The architecture is designed to scale from 90M to 1.6B parameters while maintaining modularity for different downstream tasks.

**Key design principles:**
- **Multi-modal encoding**: Separate encoders for gene identity, expression values, and categorical metadata
- **Flexible attention**: Supports standard, flash, performer, and other attention mechanisms
- **Optional specialization**: Cell-specific transformer blocks for enhanced cell embeddings
- **Modular decoding**: Independent prediction heads for different tasks
- **Hierarchical classification**: Ontology-aware classification with label hierarchies

Sources: [scprint2/model/model.py:35-262](), [README.md:16-46](), [docs/index.md:1-42]()

## Component Hierarchy

```mermaid
graph TB
    subgraph "scPRINT2 (LightningModule)"
        subgraph "Input Encoders"
            GeneEnc["GeneEncoder<br/>embedding_dim: d_model<br/>freeze: True/False"]
            PosEnc["PositionalEncoding<br/>(optional)<br/>gene_pos_enc"]
            ExprEnc["Expression Encoders<br/>ContinuousValueEncoder<br/>CategoryValueEncoder<br/>EasyExprGNN"]
            ClassEnc["CategoryValueEncoder<br/>classes + metadata"]
            MetacellEnc["CategoryValueEncoder<br/>(optional)<br/>metacell token"]
        end
        
        subgraph "Transformer Blocks"
            MainTrans["FlashTransformer<br/>nlayers: 1-24<br/>d_model: 64-1024<br/>nhead: 4-16"]
            CellTrans["FlashTransformer<br/>(optional)<br/>cell_specific_blocks"]
        end
        
        subgraph "Output Decoders"
            ExprDec["ExprDecoder<br/>ZINB params: μ, θ, π"]
            ClsDec["ModuleDict[cls_decoders]<br/>cell_type, disease, etc."]
            MVCDec["MVCDecoder<br/>(optional)<br/>MVC loss"]
        end
        
        subgraph "Auxiliary Components"
            Compress["ModuleDict[compressor]<br/>(optional)<br/>VAEDecoder / FSQ"]
            AttnMgr["Attention<br/>attention tracking<br/>for GRN inference"]
        end
    end
    
    GeneEnc --> MainTrans
    PosEnc --> MainTrans
    ExprEnc --> MainTrans
    ClassEnc --> CellTrans
    MetacellEnc --> MainTrans
    
    MainTrans --> ExprDec
    MainTrans --> ClsDec
    MainTrans --> MVCDec
    CellTrans --> ClsDec
    MainTrans --> CellTrans
    
    ClsDec --> Compress
    
    MainTrans -.stores attention.-> AttnMgr
```

Sources: [scprint2/model/model.py:354-638](), [scprint2/model/encoders.py:13-476]()

## Forward Pass Data Flow

```mermaid
graph LR
    subgraph "Input Tensors"
        GP["gene_pos<br/>[batch, seq_len]<br/>gene indices"]
        EX["expression<br/>[batch, seq_len]<br/>count values"]
        DP["depth<br/>[batch]<br/>total counts"]
        KNN["knn_cells<br/>(optional)<br/>[batch, seq_len, k]"]
    end
    
    subgraph "Encoding Stage"
        GP --> GE["gene_encoder<br/>→ [batch, seq_len, d_model]"]
        GP --> PE["pos_encoder<br/>(if enabled)<br/>→ [batch, seq_len, d_model]"]
        EX --> EE["expr_encoder<br/>→ [batch, seq_len, d_model]"]
        KNN --> EE
        
        GE --> SUM1["sum/concat"]
        PE --> SUM1
        EE --> SUM1
        
        META["class tokens<br/>depth, organism"] --> CE["class_encoder<br/>→ [batch, n_classes+1, d_model]"]
        CE --> CAT["concatenate"]
        SUM1 --> CAT
        
        CAT --> TOK["token_embeddings<br/>[batch, seq_len+n_cls+1, d_model]"]
    end
    
    subgraph "Transformation Stage"
        TOK --> TR["transformer<br/>nlayers blocks<br/>self-attention + FFN"]
        TR --> GOut["gene_output<br/>[batch, seq_len, d_model]"]
        TR --> COut["cell_output<br/>[batch, n_cls+1, d_model]"]
        
        COut --> CTR["cell_transformer<br/>(if cell_specific_blocks)<br/>cross-attn to gene_output"]
        CTR --> COut2["cell_emb<br/>[batch, n_cls+1, d_model_cell]"]
    end
    
    subgraph "Decoding Stage"
        GOut --> ED["expr_decoder<br/>→ μ, θ, π"]
        GOut --> MVCD["mvc_decoder<br/>(if enabled)"]
        
        COut2 --> COMP["compressor<br/>(if enabled)<br/>VAE/FSQ"]
        COMP --> CLS["cls_decoders<br/>→ logits per class"]
        
        ED --> Mu["mean [batch, seq_len]"]
        ED --> Theta["dispersion [batch, seq_len]"]
        ED --> Pi["zero_logits [batch, seq_len]"]
        
        CLS --> CTy["cell_type_probs"]
        CLS --> Dis["disease_probs"]
        CLS --> More["other_classes..."]
    end
```

**Processing steps:**
1. **Gene encoding**: `gene_pos` indices → embeddings via `gene_encoder` and optional `pos_encoder`
2. **Expression encoding**: Raw counts → continuous representations via `expr_encoder` (handles masking and normalization)
3. **Metadata encoding**: Cell-level attributes → class token embeddings
4. **Token assembly**: Concatenate gene embeddings + class tokens + optional metacell token
5. **Attention processing**: Main transformer processes all tokens with self-attention
6. **Optional cell refinement**: If `cell_specific_blocks=True`, separate `cell_transformer` refines class tokens with cross-attention to gene tokens
7. **Expression decoding**: Gene tokens → ZINB parameters (μ, θ, π) via `expr_decoder`
8. **Classification decoding**: Cell tokens → classification logits via multiple `cls_decoders`

Sources: [scprint2/model/model.py:785-1028](), [scprint2/model/utils.py:785-890]()

## Model Initialization Parameters

The `scPRINT2` class accepts extensive configuration parameters organized into functional groups:

### Core Architecture Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `genes` | list/dict | required | Gene vocabulary (list) or multi-organism mapping (dict) |
| `organisms` | list[str] | required | Organism ontology term IDs (e.g., "NCBITaxon:9606") |
| `d_model` | int | 256 | Hidden dimension for main transformer |
| `nhead` | int | 4 | Number of attention heads |
| `nlayers` | int | 8 | Number of transformer layers |
| `dropout` | float | 0.1 | Dropout rate throughout model |

### Gene Encoder Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `precpt_gene_emb` | str | None | Path to parquet file with pretrained gene embeddings (e.g., from ESM2) |
| `memmap_gene_emb` | bool | False | Use memory-mapped embeddings for large files |
| `finetune_gene_emb` | bool | False | Add trainable adapter layers on frozen embeddings |
| `freeze_embeddings` | bool | True | Freeze gene embedding weights during training |
| `gene_pos_file` | str | None | Path to gene location file for positional encoding |

### Expression Encoder Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `expr_emb_style` | str | "continuous" | Expression encoding style: "continuous", "binned", "metacell" |
| `n_input_bins` | int | 0 | Number of bins for binned encoding (required if `expr_emb_style="binned"`) |
| `expr_encoder_layers` | int | 3 | Number of MLP layers in continuous encoder |
| `normalization` | str | "sum" | Normalization: "sum", "log", "both", "raw" |

### Attention Mechanism Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `attention` | str | "normal" | Attention type: "normal", "legacy-flash", "performer", "hyper" |
| `num_heads_kv` | int | 4 | Number of key-value heads (for GQA/MQA) |
| `drop_path_rate` | float | 0.0 | Stochastic depth rate |
| `attn_bias` | str | None | Path to sparse attention bias matrix (.npz) |

### Cell-Specific Blocks (Optional)

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `cell_specific_blocks` | bool | False | Use separate transformer for cell embeddings |
| `d_model_cell` | int | 128 | Hidden dimension for cell transformer |
| `nhead_cell` | int | 4 | Attention heads for cell transformer |
| `nlayers_cell` | int | 6 | Layers in cell transformer |
| `num_heads_kv_cell` | int | 4 | KV heads for cell transformer |

### Classification Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `classes` | dict[str, int] | {} | Classification targets: class_name → num_categories |
| `labels_hierarchy` | dict | {} | Hierarchical label structure: class → {parent_idx: [child_idxs]} |
| `label_decoders` | dict | None | Integer → label string mappings |
| `layers_cls` | list[int] | [256, 128] | Hidden layer sizes for classification MLPs |
| `compress_class_dim` | dict | None | Compressed dimensions for VAE/FSQ encoding |
| `pred_embedding` | list[str] | None | Classes to use for embeddings during prediction |

### Decoder Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `zinb` | bool | True | Use ZINB distribution (else MSE loss) |
| `mvc_decoder` | str | None | MVC architecture: "inner product", "concat query", "sum query" |
| `splicing_head` | bool | False | Add separate decoder for spliced/unspliced expression |
| `do_adv_cls` | bool | False | Use adversarial classification for batch removal |

### Training Configuration (Set Before Training)

These attributes should be set after initialization:

| Attribute | Type | Default | Description |
|-----------|------|---------|-------------|
| `noise` | list[float] | [0.6] | Dropout rates for denoising |
| `mask_ratio` | list[float] | [] | Mask ratios for masked prediction |
| `cce_scale` | float | 0.2 | Contrastive cell embedding loss weight |
| `ecs_scale` | float | 0.2 | Elastic cell similarity loss weight |
| `mvc_scale` | float | 1.0 | Multi-view coding loss weight |
| `class_scale` | float | 1.0 | Classification loss weight |
| `lr` | float | 0.0001 | Base learning rate |
| `warmup_duration` | int | 500 | Learning rate warmup steps |

Sources: [scprint2/model/model.py:37-262](), [scprint2/model/model.py:263-306]()

## Key Methods and Their Roles

### Training Methods

```python
# Core training step
def training_step(batch, batch_idx) -> Tensor
```
[scprint2/model/model.py:1045-1235]()

Processes a batch during training:
- Applies noise/masking to expression values
- Computes forward pass through all components
- Calculates combined loss from multiple objectives
- Logs metrics to WandB/TensorBoard

```python
# Forward pass implementation
def forward(gene_pos, expression, depth, ...) -> Dict
```
[scprint2/model/model.py:785-1028]()

Main computation graph:
- Encodes inputs into token embeddings
- Processes through transformer(s)
- Decodes to predictions
- Returns dict with loss components and predictions

### Inference Methods

```python
# Prediction wrapper
def _predict(gene_pos, expression, depth, ...) -> Dict
```
[scprint2/model/model.py:1326-1457]()

Simplified forward pass for inference:
- Disables training-specific augmentations
- Optionally extracts attention patterns
- Generates embeddings and classifications
- Supports depth multiplication for enhanced expression

```python
# Generation mode
def _generate(gene_pos, cell_embs, depth_mult, ...) -> Dict
```
[scprint2/model/model.py:1459-1556]()

Generates expression from cell embeddings:
- Uses precomputed cell embeddings as input
- Decodes to expression parameters
- Supports controlled generation with specific depths

### Model Extension Methods

```python
# Add new organism
def add_organism(organism, genes, emb, locs=None)
```
[scprint2/model/model.py:643-709]()

Extends model vocabulary for new species:
- Appends organism to `organisms` list
- Expands gene encoder with new embeddings
- Updates positional encodings if provided
- Enables transfer learning to unseen species

Sources: [scprint2/model/model.py:643-1556]()

## Expression Encoding Strategies

scPRINT2 supports three distinct expression encoding approaches via the `expr_emb_style` parameter:

### Continuous Encoding

```mermaid
graph LR
    Expr["expression<br/>float values"] --> Norm["normalize<br/>(sum/log/both)"]
    Norm --> MLP["MLP<br/>3 layers<br/>ReLU + Dropout"]
    MLP --> Out["[batch, seq, d_model]"]
    
    Mask["mask<br/>(optional)"] -.masks.-> Out
```

**Use case**: Default mode for most applications. Handles raw count data with flexible normalization.

**Implementation**: `ContinuousValueEncoder` [scprint2/model/encoders.py:244-297]()

### Binned Encoding

```mermaid
graph LR
    Expr["expression<br/>float values"] --> Bin["discretize<br/>into n_input_bins"]
    Bin --> Emb["Embedding<br/>learnable bin vectors"]
    Emb --> Out["[batch, seq, d_model]"]
```

**Use case**: Discrete representation for expression levels, useful when exact count values are less important than relative expression ranges.

**Implementation**: `CategoryValueEncoder` [scprint2/model/encoders.py:476-494]()

### Metacell Encoding

```mermaid
graph LR
    Expr["expression<br/>center cell"] --> Self["self features"]
    KNN["knn_cells<br/>[batch, seq, k]"] --> Neighbors["neighbor features"]
    
    Self --> GNN["DeepSet Aggregation<br/>shared MLP"]
    Neighbors --> GNN
    KNN_Info["knn_cells_info<br/>(optional)"] --> GNN
    
    GNN --> Out["[batch, seq, d_model]"]
```

**Use case**: Incorporates neighborhood information for robust encoding. Best for noisy data or when spatial context matters.

**Implementation**: `EasyExprGNN` [scprint2/model/encoders.py:496-586]()

Sources: [scprint2/model/encoders.py:244-586](), [scprint2/model/model.py:424-455]()

## Attention Mechanism Integration

The `Attention` utility class tracks attention patterns during forward passes for downstream analysis (particularly GRN inference):

```mermaid
graph TB
    subgraph "Attention Manager"
        Init["Attention<br/>n_genes, additional_tokens"]
        
        Init --> Store["storage mode<br/>precomp_attn=False"]
        Init --> Precomp["precomputed mode<br/>precomp_attn=True"]
    end
    
    subgraph "Storage Mode (Default)"
        Trans["transformer blocks"] --> Hook["register_forward_hook"]
        Hook --> AccumQK["accumulate Q, K<br/>per layer/head"]
        AccumQK --> GetQK["get() → [layers, genes, 2, heads, dim]"]
        GetQK --> Aggregate["aggregate in GNInfer<br/>compute attention post-hoc"]
    end
    
    subgraph "Precomputed Mode"
        Trans2["transformer blocks"] --> Hook2["register_forward_hook"]
        Hook2 --> ApplySoft["apply softmax<br/>during forward"]
        ApplySoft --> AccumAttn["accumulate attention<br/>[layers, heads, genes, genes]"]
        AccumAttn --> GetAttn["get() → [genes, genes]<br/>averaged over layers/heads"]
    end
```

**Key attributes:**
- `precomp_attn`: Boolean controlling storage vs precomputed mode
- `gene_dim`: Number of genes in current batch (dynamic)
- `speciesloc`: Starting index for current organism's genes
- `apply_softmax`: Whether to apply softmax in precomputed mode

**Usage pattern:**
```python
# In model initialization
self.attn = utils.Attention(
    len(self.genes),
    additional_tokens=(n_class_tokens + n_metacell_tokens)
)

# Before inference
model.attn.precomp_attn = True  # For full attention matrix
model.attn.gene_dim = n_genes_in_batch

# After inference
attention_matrix = model.attn.get()  # Retrieve tracked attention
```

Sources: [scprint2/model/utils.py:124-269](), [scprint2/tasks/grn.py:238-312]()

## Training vs Inference Modes

The model behavior changes based on several flags and the PyTorch Lightning training state:

### Mode-Specific Behaviors

| Aspect | Training Mode | Inference Mode |
|--------|--------------|----------------|
| **Dropout** | Active (rate = `dropout`) | Disabled via `model.eval()` |
| **Noise** | Applied from `noise` list | None |
| **Masking** | Applied from `mask_ratio` list | None |
| **Depth** | Original from data | Multiplied by `predict_depth_mult` |
| **Attention tracking** | Disabled | Optional via `get_attention_layer` |
| **Expression saving** | Configurable via `save_expr` | Typically enabled |
| **Class embedding** | All classes | Filtered by `pred_embedding` |
| **Loss computation** | All components | None |
| **Gradient** | Computed and accumulated | Disabled via `torch.no_grad()` |

### Switching Modes

```python
# Training setup
model.train()  # Enable dropout, batch norm updates
model.noise = [0.4, 0.6]
model.mask_ratio = [0.15, 0.3]
trainer.fit(model, datamodule)

# Inference setup
model.eval()  # Disable dropout
model.pred_embedding = ["cell_type_ontology_term_id"]
model.predict_depth_mult = 4
model.get_attention_layer = [0, 1]  # For GRN inference
predictions = trainer.predict(model, datamodule)
```

### Task-Specific Mode Settings

The task classes (`Denoiser`, `Embedder`, `GNInfer`) configure the model appropriately:

```python
# Denoiser task
model.pred_log_adata = True  # Save predictions as AnnData
model.save_expr = True  # Store expression predictions
model.doplot = True  # Generate visualization plots

# Embedder task
model.predict_mode = "none"  # Don't generate expression
model.keep_all_labels_pred = True  # Keep all class probabilities

# GNInfer task
model.pred_log_adata = False  # Don't save as AnnData
model.attn.precomp_attn = True  # Compute full attention
```

Sources: [scprint2/model/model.py:1045-1556](), [scprint2/tasks/denoise.py:87-248](), [scprint2/tasks/cell_emb.py:79-164](), [scprint2/tasks/grn.py:120-312]()

## Checkpoint Loading and State Management

The model supports loading from checkpoints with flexible configuration override:

```python
# Load with default checkpoint configuration
model = scPRINT2.load_from_checkpoint(
    'v2-medium.ckpt',
    precpt_gene_emb=None,  # Use embeddings stored in checkpoint
)

# Load with overridden configuration
model = scPRINT2.load_from_checkpoint(
    'v2-medium.ckpt',
    transformer="normal",  # Override attention mechanism
    gene_pos_file=None,  # Disable positional encoding
    d_model=512,  # Change model dimension (risky - sizes must match)
)
```

**Important checkpoint handling:**
- Gene embeddings are stored in checkpoint weights, so `precpt_gene_emb=None` works for loading
- Model architecture parameters (d_model, nlayers, etc.) must match checkpoint unless explicitly overridden with compatible values
- Deprecated parameters are automatically filtered during loading [scprint2/model/model.py:469-485]()
- The model uses PyTorch Lightning's checkpoint system with hyperparameter saving [scprint2/model/model.py:264]()

**State dict components:**
```
checkpoint/
├── state_dict/
│   ├── gene_encoder.embeddings.weight  # Gene embeddings
│   ├── expr_encoder.*                   # Expression encoder weights
│   ├── transformer.blocks.*.{attn,mlp}  # Transformer layers
│   ├── expr_decoder.*                   # Expression decoder
│   └── cls_decoders.*                   # Classification heads
└── hyper_parameters/
    ├── genes                            # Gene vocabulary
    ├── organisms                        # Supported species
    ├── d_model, nlayers, nhead          # Architecture config
    └── classes, labels_hierarchy        # Classification config
```

Sources: [scprint2/model/model.py:35-709](), [tests/test_base.py:48-54](), [README.md:201-209]()

## Summary

The scPRINT2 architecture implements a modular transformer-based system with:

1. **Flexible input encoding**: Three expression encoding strategies, optional positional encoding, and metadata integration
2. **Scalable attention**: Support for standard and efficient attention mechanisms (flash, performer, etc.)
3. **Multi-task decoding**: Separate heads for expression reconstruction, classification, and auxiliary objectives
4. **Extensibility**: Add new organisms, freeze/unfreeze components, and configure loss weights
5. **Task adaptability**: Same model architecture serves denoising, embedding, classification, GRN inference, and generation

The design prioritizes:
- **Modularity**: Components can be enabled/disabled independently
- **Scalability**: Architecture scales from 90M to 1.6B parameters
- **Flexibility**: Supports diverse attention mechanisms and encoding strategies
- **Inspectability**: Attention tracking enables interpretability for gene networks

For implementation details of specific components, refer to the subsection pages [3.1](#3.1) through [3.5](#3.5).

Sources: [scprint2/model/model.py:1-1556](), [README.md:1-573]()

---
# API Reference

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



This page provides complete API documentation for the scPRINT-2 codebase. It documents all public classes, methods, and functions available to users and developers. For high-level usage patterns and tutorials, see [Quick Start Guide](#2.2). For training and fine-tuning workflows, see [Training](#6). For deployment and CLI usage, see [Command-Line Interface](#7.1).

## Overview of API Organization

The scPRINT-2 API is organized into five main categories:

1. **Core Model API**: The `scPRINT2` class and its components (encoders, decoders, transformers)
2. **Task APIs**: Specialized interfaces for denoising, embedding, GRN inference, imputation, fine-tuning, and generation
3. **Loss Functions**: Functions for computing expression reconstruction, classification, and contrastive losses
4. **Utility Functions**: Helper functions for data processing, visualization, and model operations
5. **Tokenizers**: Protein language model embedders for gene representation

```mermaid
graph TB
    subgraph "Core Model API"
        scPRINT2["scPRINT2<br/>scprint2.model.model"]
        GeneEncoder["GeneEncoder<br/>scprint2.model.encoders"]
        ExprEncoder["ContinuousValueEncoder<br/>CategoryValueEncoder<br/>EasyExprGNN"]
        ExprDecoder["ExprDecoder<br/>scprint2.model.decoders"]
        ClsDecoder["ClsDecoder<br/>scprint2.model.decoders"]
    end
    
    subgraph "Task API"
        Denoiser["Denoiser<br/>scprint2.tasks.denoise"]
        Embedder["Embedder<br/>scprint2.tasks.cell_emb"]
        GNInfer["GNInfer<br/>scprint2.tasks.grn"]
        Imputer["Imputer<br/>scprint2.tasks.impute"]
        FinetuneBatchClass["FinetuneBatchClass<br/>scprint2.tasks.finetune"]
        Generate["Generate<br/>scprint2.tasks.generate"]
    end
    
    subgraph "Loss Functions"
        zinb["zinb()<br/>scprint2.model.loss"]
        nb["nb()<br/>scprint2.model.loss"]
        mse["mse()<br/>scprint2.model.loss"]
        contrastive["contrastive_loss()<br/>scprint2.model.loss"]
        hierarchical["hierarchical_classification()<br/>scprint2.model.loss"]
        ecs_loss["ecs()<br/>scprint2.model.loss"]
    end
    
    subgraph "Utilities"
        make_adata["make_adata()<br/>scprint2.model.utils"]
        downsample["downsample_profile()<br/>scprint2.model.utils"]
        WeightedMasker["WeightedMasker<br/>scprint2.model.utils"]
    end
    
    subgraph "Tokenizers"
        ESM2["ESM2<br/>scprint2.tokenizers.protein_embedder"]
    end
    
    scPRINT2 --> GeneEncoder
    scPRINT2 --> ExprEncoder
    scPRINT2 --> ExprDecoder
    scPRINT2 --> ClsDecoder
    
    Denoiser --> scPRINT2
    Embedder --> scPRINT2
    GNInfer --> scPRINT2
    Imputer --> scPRINT2
    FinetuneBatchClass --> scPRINT2
    Generate --> scPRINT2
    
    scPRINT2 --> zinb
    scPRINT2 --> hierarchical
    scPRINT2 --> contrastive
    
    ESM2 -.generates.-> GeneEncoder
```

**Sources**: [scprint2/__init__.py:1-19](), [scprint2/model/model.py:1-50](), [scprint2/tasks/denoise.py:1-30](), [scprint2/tasks/cell_emb.py:1-30]()

---

## Core Model API

### scPRINT2

The main model class that implements the scPRINT-2 transformer architecture for single-cell RNA-seq analysis.

**Class**: `scprint2.scPRINT2`

**Location**: [scprint2/model/model.py:35-262]()

#### Constructor Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `genes` | `list` or `dict` | Required | Gene vocabulary as list or dict mapping organisms to gene lists |
| `organisms` | `list[str]` | Required | List of organism ontology term IDs (e.g., "NCBITaxon:9606") |
| `d_model` | `int` | 256 | Hidden dimension of transformer |
| `nhead` | `int` | 4 | Number of attention heads |
| `nlayers` | `int` | 8 | Number of transformer layers |
| `precpt_gene_emb` | `str` | None | Path to parquet file with pretrained gene embeddings |
| `gene_pos_file` | `str` | None | Path to parquet file with genomic positions |
| `normalization` | `str` | "sum" | Expression normalization: "sum", "log", "both", "raw" |
| `attention` | `str` | "normal" | Attention type: "normal", "legacy-flash", "performer", "hyper" |
| `expr_emb_style` | `str` | "continuous" | Expression embedding: "continuous", "binned", "metacell" |
| `classes` | `dict[str, int]` | None | Classification targets: class_name → num_categories |
| `labels_hierarchy` | `dict` | {} | Hierarchical label structure for ontologies |
| `zinb` | `bool` | True | Use ZINB distribution for expression reconstruction |
| `dropout` | `float` | 0.1 | Dropout rate |
| `lr` | `float` | 0.0001 | Base learning rate |

**Example Usage**:

```python
from scprint2 import scPRINT2

# Initialize model
model = scPRINT2(
    genes=gene_list,
    organisms=["NCBITaxon:9606"],
    d_model=512,
    nlayers=12,
    classes={"cell_type_ontology_term_id": 100},
    precpt_gene_emb="path/to/gene_embeddings.parquet"
)

# Load pretrained checkpoint
model = scPRINT2.load_from_checkpoint(
    "v2-medium.ckpt",
    precpt_gene_emb=None  # embeddings stored in checkpoint
)
```

#### Key Methods

**`forward(gene_pos, expression, depth, **kwargs)`**

Performs a forward pass through the model.

- **Parameters**:
  - `gene_pos` (Tensor): Gene position indices `[batch_size, seq_len]`
  - `expression` (Tensor): Expression values `[batch_size, seq_len]`
  - `depth` (Tensor): Sequencing depth per cell `[batch_size]`
  - `knn_cells` (Tensor, optional): KNN neighbor expressions for metacell style
  - `knn_cells_info` (Tensor, optional): Additional neighbor information
- **Returns**: Dict with keys `"mean"`, `"disp"`, `"zero_logits"` (ZINB parameters), cell embeddings, and predictions

**`add_organism(organism, genes, emb, locs=None)`**

Extends the model to support a new organism.

- **Parameters**:
  - `organism` (str): Organism ontology term ID
  - `genes` (pd.Index): Gene names for new organism
  - `emb` (pd.DataFrame): Gene embeddings with genes as index
  - `locs` (pd.DataFrame, optional): Genomic positions with 'pos' column
- **Location**: [scprint2/model/model.py:643-706]()

**Example**:
```python
model.add_organism(
    organism="NCBITaxon:10090",  # Mouse
    genes=mouse_genes,
    emb=mouse_embeddings_df,
    locs=mouse_locations_df
)
```

#### Training Configuration Attributes

These attributes control training behavior and should be set before calling `trainer.fit()`:

| Attribute | Type | Default | Description |
|-----------|------|---------|-------------|
| `noise` | `list[float]` | [0.6] | Dropout rates for denoising task |
| `mask_ratio` | `list[float]` | [] | Mask ratios for masked prediction |
| `cce_temp` | `float` | 0.3 | Temperature for contrastive loss |
| `cce_scale` | `float` | 0.2 | Weight for contrastive cell embedding loss |
| `ecs_scale` | `float` | 0.2 | Weight for elastic cell similarity loss |
| `mvc_scale` | `float` | 1.0 | Weight for MVC reconstruction loss |
| `class_scale` | `float` | 1.0 | Weight for classification loss |
| `lr_reduce_patience` | `int` | 2 | Epochs before reducing learning rate |
| `warmup_duration` | `int` | 500 | Steps for learning rate warmup |

#### Prediction Configuration Attributes

These attributes control prediction/inference behavior:

| Attribute | Type | Default | Description |
|-----------|------|---------|-------------|
| `predict_mode` | `str` | "none" | "none" or "generate" for expression generation |
| `pred_embedding` | `list[str]` | None | Classes to include in cell embeddings |
| `get_attention_layer` | `list[int]` | None | Layers to extract attention from |
| `predict_depth_mult` | `float` | 3.0 | Multiplier for depth in generation |
| `keep_all_labels_pred` | `bool` | False | Keep all class predictions vs top-1 |

**Sources**: [scprint2/model/model.py:35-642](), [scprint2/model/model.py:707-1500]()

---

### Model Components Architecture

```mermaid
graph TB
    Input["Input Data<br/>genes, expression, depth"]
    
    subgraph "Encoding Layer"
        GeneEnc["GeneEncoder<br/>Embeds gene IDs<br/>d_model dimensions"]
        ExprEnc["Expression Encoder<br/>ContinuousValueEncoder<br/>CategoryValueEncoder<br/>EasyExprGNN"]
        PosEnc["PositionalEncoding<br/>Optional genomic positions"]
        ClassEnc["CategoryValueEncoder<br/>Cell metadata tokens"]
    end
    
    subgraph "Transformer Backbone"
        FlashTrans["FlashTransformer<br/>nlayers blocks<br/>nhead attention heads"]
        CellTrans["Cell Transformer<br/>Optional separate<br/>cross-attention"]
    end
    
    subgraph "Decoding Layer"
        ExprDec["ExprDecoder<br/>Outputs μ, θ, π<br/>for ZINB"]
        ClsDec["ClsDecoder<br/>Classification heads<br/>per ontology class"]
        MVCDec["MVCDecoder<br/>Multi-view coding<br/>Optional"]
        Compress["Compressor<br/>VAE or FSQ<br/>Optional"]
    end
    
    Output["Outputs<br/>predictions, embeddings<br/>classifications"]
    
    Input --> GeneEnc
    Input --> ExprEnc
    Input --> PosEnc
    Input --> ClassEnc
    
    GeneEnc --> FlashTrans
    ExprEnc --> FlashTrans
    PosEnc --> FlashTrans
    ClassEnc --> CellTrans
    
    FlashTrans --> ExprDec
    FlashTrans --> ClsDec
    FlashTrans --> MVCDec
    CellTrans --> ClsDec
    CellTrans --> Compress
    
    ExprDec --> Output
    ClsDec --> Output
    MVCDec --> Output
    Compress --> ClsDec
```

**Sources**: [scprint2/model/model.py:35-642](), [scprint2/model/encoders.py:1-800](), [scprint2/model/decoders.py:1-400]()

---

## Encoder API

### GeneEncoder

Encodes gene identities into continuous vector space using embeddings.

**Class**: `scprint2.model.encoders.GeneEncoder`

**Location**: [scprint2/model/encoders.py:13-126]()

**Parameters**:
- `num_embeddings` (int): Number of genes in vocabulary
- `embedding_dim` (int): Output dimension
- `weights` (Tensor, optional): Pretrained embeddings
- `weights_file` (str, optional): Path to parquet file (uses memory mapping)
- `freeze` (bool): Whether to freeze weights during training

**Methods**:
- `forward(x)`: Embeds gene indices → `[batch_size, seq_len, embedding_dim]`

### PositionalEncoding

Applies sinusoidal positional encoding based on genomic locations.

**Class**: `scprint2.model.encoders.PositionalEncoding`

**Location**: [scprint2/model/encoders.py:128-180]()

**Parameters**:
- `d_model` (int): Embedding dimension
- `gene_pos_enc` (list[int]): Gene positions (chromosomal coordinates)

### ContinuousValueEncoder

Encodes continuous expression values using MLP projection.

**Class**: `scprint2.model.encoders.ContinuousValueEncoder`

**Location**: [scprint2/model/encoders.py:244-297]()

**Parameters**:
- `d_model` (int): Output dimension
- `dropout` (float): Dropout rate
- `layers` (int): Number of MLP layers
- `max_value` (int): Maximum expression value for clamping

**Methods**:
- `forward(x, mask)`: Projects expression values → `[batch_size, seq_len, d_model]`

### CategoryValueEncoder

Encodes categorical values (binned expression or metadata) using learnable embeddings.

**Class**: `scprint2.model.encoders.CategoryValueEncoder`

**Location**: [scprint2/model/encoders.py:396-421]()

**Parameters**:
- `num_embeddings` (int): Number of categories
- `embedding_dim` (int): Output dimension

### EasyExprGNN

Encodes expression using graph neural network over KNN neighbors (metacell style).

**Class**: `scprint2.model.encoders.EasyExprGNN`

**Location**: [scprint2/model/encoders.py:660-800]()

**Parameters**:
- `self_dim` (int): Input dimension for self features
- `output_dim` (int): Output embedding dimension
- `shared_layers` (int): Number of shared GNN layers
- `dropout` (float): Dropout rate

**Methods**:
- `forward(x, neighbors, neighbors_info, mask)`: Aggregates neighbor information

**Sources**: [scprint2/model/encoders.py:1-800]()

---

## Decoder API

### ExprDecoder

Decodes cell embeddings into expression predictions (ZINB parameters).

**Class**: `scprint2.model.decoders.ExprDecoder`

**Location**: [scprint2/model/decoders.py:10-80]()

**Parameters**:
- `d_model` (int): Input dimension
- `dropout` (float): Dropout rate
- `zinb` (bool): Output ZINB parameters (μ, θ, π) vs MSE
- `use_depth` (bool): Condition on sequencing depth

**Output Dictionary**:
- `"mean"`: Mean expression (μ)
- `"disp"`: Dispersion parameter (θ) [if zinb=True]
- `"zero_logits"`: Zero-inflation logits (π) [if zinb=True]

### ClsDecoder

Classification head for predicting cell ontology labels.

**Class**: `scprint2.model.decoders.ClsDecoder`

**Location**: [scprint2/model/decoders.py:83-147]()

**Parameters**:
- `d_model` (int): Input embedding dimension
- `n_cls` (int): Number of output classes
- `layers` (list[int]): Hidden layer sizes
- `dropout` (float): Dropout rate

**Methods**:
- `forward(x)`: Predicts class logits → `[batch_size, n_cls]`

### MVCDecoder

Multi-view coding decoder for contrastive representation learning.

**Class**: `scprint2.model.decoders.MVCDecoder`

**Location**: [scprint2/model/decoders.py:150-270]()

**Architecture Options**:
- `"inner product"`: Dot product between cell and gene embeddings
- `"concat query"`: Concatenate cell embedding with gene queries
- `"sum query"`: Add cell embedding to gene queries

### VAEDecoder

Variational autoencoder for compressing class embeddings.

**Class**: `scprint2.model.decoders.VAEDecoder`

**Location**: [scprint2/model/decoders.py:273-340]()

**Output**:
- Mean and log-variance for reparameterization trick
- Used for continuous compression (≥8 dimensions)

**Sources**: [scprint2/model/decoders.py:1-400]()

---

## Task API

### Denoiser

Denoises scRNA-seq data by predicting high-quality expression from noisy/downsampled input.

**Class**: `scprint2.tasks.denoise.Denoiser`

**Location**: [scprint2/tasks/denoise.py:25-450]()

#### Constructor Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `batch_size` | `int` | 10 | Batch size for processing |
| `num_workers` | `int` | 1 | Workers for data loading |
| `max_len` | `int` | 5000 | Maximum genes to consider |
| `how` | `str` | "most var" | Gene selection: "most var", "random expr", "some" |
| `max_cells` | `int` | 500000 | Maximum cells to process |
| `downsample_expr` | `float` | None | Downsample fraction for benchmarking (0.0-1.0) |
| `predict_depth_mult` | `int` | 4 | Depth multiplier for generation |
| `apply_zero_pred` | `bool` | False | Apply zero-inflation to predictions |
| `use_knn` | `bool` | True | Use KNN for metacell models |

#### Methods

**`__call__(model, adata)`**

Performs denoising on an AnnData object.

**Parameters**:
- `model` (torch.nn.Module): Trained scPRINT2 model
- `adata` (AnnData): Input data with raw counts

**Returns**:
- `metrics` (dict): Benchmark metrics (if `downsample_expr` is set)
  - `"reco2full"`: Spearman correlation between reconstruction and true
  - `"noisy2full"`: Spearman correlation between noisy and true
  - `"mse"`: Mean squared error
- `random_indices` (np.ndarray): Indices of cells used (if subsampled)
- `adata_denoised` (AnnData): Denoised data with layers:
  - `.layers["scprint_mu"]`: Mean expression predictions
  - `.layers["scprint_theta"]`: Dispersion parameters
  - `.layers["scprint_pi"]`: Zero-inflation logits

**Example**:
```python
from scprint2.tasks import Denoiser

denoiser = Denoiser(
    batch_size=16,
    max_len=5000,
    how="most var",
    predict_depth_mult=4
)

metrics, indices, adata_denoised = denoiser(model, adata)
print(f"Improvement: {metrics['reco2full'] - metrics['noisy2full']:.3f}")
```

**Sources**: [scprint2/tasks/denoise.py:25-450]()

---

### Embedder

Generates cell embeddings and predicts cell annotations.

**Class**: `scprint2.tasks.cell_emb.Embedder`

**Location**: [scprint2/tasks/cell_emb.py:25-450]()

#### Constructor Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `batch_size` | `int` | 64 | Batch size for processing |
| `num_workers` | `int` | 8 | Workers for data loading |
| `how` | `str` | "random expr" | Gene selection method |
| `max_len` | `int` | 2000 | Maximum genes per cell |
| `doclass` | `bool` | True | Perform classification |
| `pred_embedding` | `list[str]` | ["all"] | Classes to use for embeddings |
| `doplot` | `bool` | True | Generate UMAP plots |
| `keep_all_labels_pred` | `bool` | False | Keep all predictions vs top-1 |
| `save_every` | `int` | 40000 | Save interval to avoid memory issues |

#### Methods

**`__call__(model, adata)`**

Embeds cells and predicts annotations.

**Returns**:
- `adata_embedded` (AnnData): Data with embeddings and predictions
  - `.obsm["scprint_emb_cell_type_ontology_term_id"]`: Cell type embedding
  - `.obsm["scprint_emb_disease_ontology_term_id"]`: Disease embedding
  - `.obs["pred_cell_type_ontology_term_id"]`: Predicted cell type
  - `.obs["pred_sex_ontology_term_id"]`: Predicted sex
  - Additional predictions for all configured classes
- `metrics` (dict): Classification accuracy when ground truth available

**Example**:
```python
from scprint2.tasks import Embedder

embedder = Embedder(
    batch_size=32,
    max_len=2000,
    doclass=True,
    pred_embedding=["cell_type_ontology_term_id", "disease_ontology_term_id"]
)

adata_emb, metrics = embedder(model, adata)
print(f"Cell type accuracy: {metrics.get('pred_cell_type_ontology_term_id', 'N/A')}")
```

**Sources**: [scprint2/tasks/cell_emb.py:25-450]()

---

### GNInfer

Infers gene regulatory networks from attention patterns.

**Class**: `scprint2.tasks.grn.GNInfer`

**Location**: [scprint2/tasks/grn.py:36-600]()

#### Constructor Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `batch_size` | `int` | 64 | Batch size for processing |
| `num_workers` | `int` | 8 | Workers for data loading |
| `num_genes` | `int` | 3000 | Number of genes to analyze |
| `max_cells` | `int` | 0 | Maximum cells (0=all) |
| `how` | `str` | "random expr" | Gene selection: "most var within/across", "random expr", "most expr", "some" |
| `layer` | `list[int]` | None | Transformer layers to extract attention from |
| `preprocess` | `str` | "softmax" | Attention preprocessing: "softmax", "sinkhorn", "none" |
| `head_agg` | `str` | "mean" | Aggregation: "mean", "mean_full", "sum", "none" |
| `filtration` | `str` | "thresh" | Edge filtering: "thresh", "top-k", "tmfg", "known", "none" |
| `k` | `int` | 10 | Number of top edges (for "top-k") |
| `symmetrize` | `bool` | False | Make adjacency matrix symmetric |

#### Methods

**`__call__(model, adata, cell_type=None)`**

Infers gene regulatory network.

**Parameters**:
- `model`: Trained scPRINT2 model
- `adata`: Input AnnData
- `cell_type` (str, optional): Specific cell type to analyze

**Returns**:
- `adata_grn` (AnnData): Gene-level data with network
  - `.varp["GRN"]`: Adjacency matrix `[n_genes, n_genes]`
  - Rows = target genes, Cols = regulator genes
  - Values = attention-derived edge weights
- `adjacency` (np.ndarray): Filtered adjacency matrix

**Example**:
```python
from scprint2.tasks import GNInfer

grn_inferer = GNInfer(
    num_genes=1000,
    layer=[0, 1],  # Use first two layers
    preprocess="softmax",
    head_agg="mean",
    filtration="top-k",
    k=20  # Keep top 20 edges per gene
)

adata_grn = grn_inferer(model, adata, cell_type="CD4+ T cell")
# adata_grn.varp["GRN"] contains the inferred network
```

**Sources**: [scprint2/tasks/grn.py:36-600]()

---

### Imputer

Imputes missing genes in sparse datasets (e.g., spatial transcriptomics panels).

**Class**: `scprint2.tasks.impute.Imputer`

**Location**: [scprint2/tasks/impute.py:25-250]()

#### Constructor Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `batch_size` | `int` | 10 | Batch size |
| `num_workers` | `int` | 1 | Workers for data loading |
| `method` | `str` | "generative" | Imputation method: "generative" or "masking" |
| `predict_depth_mult` | `int` | 4 | Depth multiplier |
| `genes_to_use` | `list[str]` | None | Genes present in panel |
| `genes_to_impute` | `list[str]` | None | Genes to predict |
| `apply_zero_pred` | `bool` | True | Apply zero-inflation |

#### Methods

**`__call__(model, adata)`**

Imputes missing gene expression.

**Returns**:
- `random_indices` (np.ndarray): Subsampled cell indices
- `adata_imputed` (AnnData): Imputed data
  - Contains predictions for `genes_to_impute`
  - `.layers["scprint_mu"]`, `.layers["scprint_theta"]`, `.layers["scprint_pi"]`

**Example**:
```python
from scprint2.tasks import Imputer

# Impute whole transcriptome from Xenium panel
imputer = Imputer(
    method="generative",
    genes_to_use=xenium_panel_genes,  # ~300 genes
    genes_to_impute=all_genes,  # Full transcriptome
    predict_depth_mult=4
)

indices, adata_imputed = imputer(model, xenium_adata)
```

**Sources**: [scprint2/tasks/impute.py:25-250]()

---

### FinetuneBatchClass

Fine-tunes model for batch correction and cell type classification.

**Class**: `scprint2.tasks.finetune.FinetuneBatchClass`

**Location**: [scprint2/tasks/finetune.py:28-450]()

#### Constructor Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `batch_key` | `str` | "batch" | Column name for batch information |
| `predict_keys` | `list[str]` | ["cell_type_ontology_term_id"] | Classes to predict |
| `max_len` | `int` | 5000 | Maximum genes per cell |
| `learn_batches_on` | `str` | None | Class to learn batch embeddings on (e.g., "organism_ontology_term_id") |
| `do_mmd_on` | `str` | None | Class to apply MMD loss on for batch correction |
| `num_epochs` | `int` | 8 | Number of training epochs |
| `lr` | `float` | 0.0002 | Learning rate |
| `ft_mode` | `str` | "xpressor" | Fine-tuning mode: "xpressor" (freeze most) or "full" |
| `frac_train` | `float` | 0.8 | Training fraction |
| `loss_scalers` | `dict` | {} | Loss weights: expr, class, mmd, kl, or class names |

#### Methods

**`__call__(model, adata=None, train_data=None, val_data=None)`**

Fine-tunes the model.

**Parameters**:
- `model`: scPRINT2 model to fine-tune
- `adata`: Full dataset (will be split if provided)
- `train_data`: Training split (if `adata` not provided)
- `val_data`: Validation split (if `adata` not provided)

**Returns**:
- `model`: Fine-tuned model

**Example**:
```python
from scprint2.tasks import FinetuneBatchClass

finetuner = FinetuneBatchClass(
    batch_key="sample_id",
    predict_keys=["cell_type_ontology_term_id"],
    do_mmd_on="cell_type_ontology_term_id",  # Remove batch effects from cell type embedding
    num_epochs=10,
    lr=0.0001,
    ft_mode="xpressor",  # Only train last layers
    loss_scalers={"mmd": 0.5, "expr": 1.0, "class": 1.0}
)

model_finetuned = finetuner(model, adata)
```

**Sources**: [scprint2/tasks/finetune.py:28-450]()

---

### Generate

Generates synthetic expression profiles from cell embeddings.

**Class**: `scprint2.tasks.generate.Generate`

**Location**: [scprint2/tasks/generate.py:25-137]()

#### Constructor Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `genelist` | `list[str]` | Required | Genes to generate expression for |
| `batch_size` | `int` | 64 | Batch size |
| `embedding_to_use` | `list[str]` | ["all"] | Which embeddings to condition on |

#### Methods

**`__call__(model, adata)`**

Generates expression from embeddings.

**Parameters**:
- `model`: scPRINT2 model
- `adata`: AnnData with cell embeddings in `.obsm` (from Embedder)

**Returns**:
- `pred_adata` (AnnData): Generated expression
  - `.X`: Mean expression
  - `.layers["disp"]`: Dispersion (if ZINB)
  - `.layers["zero_logits"]`: Zero-inflation (if ZINB)

**Example**:
```python
from scprint2.tasks import Generate

generator = Generate(
    genelist=["CD3D", "CD4", "CD8A"],  # Specific genes
    embedding_to_use=["cell_type_ontology_term_id"]
)

adata_generated = generator(model, adata_with_embeddings)
```

**Sources**: [scprint2/tasks/generate.py:25-137]()

---

## Loss Functions API

### Expression Reconstruction Losses

#### zinb()

Zero-inflated negative binomial loss for count data.

**Function**: `scprint2.model.loss.zinb(target, mu, theta, pi, eps=1e-4, mask=False)`

**Location**: [scprint2/model/loss.py:109-158]()

**Parameters**:
- `target` (Tensor): Ground truth counts
- `mu` (Tensor): Mean parameter (positive support)
- `theta` (Tensor): Inverse dispersion (positive support)
- `pi` (Tensor): Zero-inflation logits (real support)
- `mask` (bool): Only compute loss on non-zero entries

**Returns**: Negative log-likelihood (scalar)

#### nb()

Negative binomial loss (without zero-inflation).

**Function**: `scprint2.model.loss.nb(target, mu, theta, eps=1e-4)`

**Location**: [scprint2/model/loss.py:62-90]()

#### mse()

Mean squared error on log-normalized expression.

**Function**: `scprint2.model.loss.mse(input, target, mask=False)`

**Location**: [scprint2/model/loss.py:28-39]()

Applies log2(x+1) transform and total-count normalization before MSE.

---

### Classification Losses

#### hierarchical_classification()

Classification loss with ontology hierarchy constraints.

**Function**: `scprint2.model.loss.hierarchical_classification(pred, cl, labels_hierarchy=None)`

**Location**: [scprint2/model/loss.py:244-310]()

**Parameters**:
- `pred` (Tensor): Predicted logits `[batch_size, num_classes]`
- `cl` (Tensor): True class indices `[batch_size]`
- `labels_hierarchy` (Tensor): Binary matrix `[num_parents, num_classes]` indicating parent-child relationships

**Returns**: Hierarchical cross-entropy loss

Penalizes predictions that violate ontology structure (e.g., predicting specific cell type when parent is incorrect).

---

### Contrastive Losses

#### contrastive_loss()

NT-Xent (InfoNCE) loss for contrastive learning.

**Function**: `scprint2.model.loss.contrastive_loss(x, y, temperature=0.1)`

**Location**: [scprint2/model/loss.py:181-217]()

**Parameters**:
- `x`, `y` (Tensor): Two views of same data `[batch_size, feature_dim]`
- `temperature` (float): Scaling parameter (0.1-0.5 typical)

Assumes `x[i]` and `y[i]` are positive pairs; all others are negatives.

#### ecs()

Elastic cell similarity loss.

**Function**: `scprint2.model.loss.ecs(cell_emb, ecs_threshold=0.5)`

**Location**: [scprint2/model/loss.py:219-242]()

**Parameters**:
- `cell_emb` (Tensor): Cell embeddings `[batch_size, dim]`
- `ecs_threshold` (float): Target similarity threshold

Encourages cell embeddings to maintain similarity around threshold.

---

### Regularization Losses

#### mmd_loss()

Maximum mean discrepancy for domain adaptation.

**Function**: `scprint2.model.loss.mmd_loss(source_features, target_features, kernel_type='rbf')`

**Location**: [scprint2/model/loss.py:313-380]()

Used for batch correction by aligning feature distributions across batches.

**Sources**: [scprint2/model/loss.py:1-500]()

---

## Utility Functions API

### Data Processing Utilities

#### make_adata()

Creates AnnData object from model predictions.

**Function**: `scprint2.model.utils.make_adata(genes, embs, pos, expr_pred, classes, pred, label_decoders, labels_hierarchy, gtclass, doplot)`

**Location**: [scprint2/model/utils.py:28-240]()

**Parameters**:
- `genes` (list): Gene names
- `embs` (dict): Embeddings dict mapping names to tensors
- `expr_pred` (list[Tensor]): Expression predictions [μ, θ, π]
- `classes` (list): Class names
- `pred` (Tensor): Predicted class indices
- `label_decoders` (dict): Mapping from indices to class labels

**Returns**: AnnData with predictions in `.obs` and `.layers`

#### downsample_profile()

Downsamples expression profiles for benchmarking.

**Function**: `scprint2.model.utils.downsample_profile(profile, downsample)`

**Location**: [scprint2/model/utils.py:880-920]()

**Parameters**:
- `profile` (Tensor): Expression counts `[batch_size, n_genes]`
- `downsample` (float): Fraction to keep (0.0-1.0)

Simulates lower sequencing depth by multinomial sampling.

---

### Masking Utilities

#### WeightedMasker

Weighted random masking with TF bias.

**Class**: `scprint2.model.utils.WeightedMasker`

**Location**: [scprint2/model/utils.py:950-1050]()

**Constructor**:
```python
masker = WeightedMasker(genes, tf_weight=0.05)
```

**Methods**:
- `__call__(x, mask_prob)`: Masks expression with TF upweighting

Transcription factors are 20× less likely to be masked (default `tf_weight=0.05`).

---

### Visualization Utilities

Functions for plotting results:

- `plot_correlation()`: Expression correlation plots
- `plot_umap()`: UMAP visualizations with annotations
- `plot_cell_depth_wise_corr_improvement()`: Depth-stratified correlation

**Location**: [scprint2/tasks/denoise.py:300-450]()

**Sources**: [scprint2/model/utils.py:1-1500](), [scprint2/utils/utils.py:1-800]()

---

## Tokenizer API

### ESM2

Protein language model wrapper for generating gene embeddings.

**Class**: `scprint2.tokenizers.protein_embedder.ESM2`

**Location**: [scprint2/tokenizers/protein_embedder.py:13-83]()

#### Constructor Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `config` | `str` | "esm-extract" | ESM command to use |
| `pretrained_model` | `str` | "esm2_t33_650M_UR50D" | Model size/variant |

#### Methods

**`__call__(input_file, output_folder, cache=True)`**

Generates embeddings from FASTA file.

**Parameters**:
- `input_file` (str): Path to FASTA with protein sequences
- `output_folder` (str): Output directory
- `cache` (bool): Use cached results if available

**Returns**: pd.DataFrame with gene embeddings (genes as index)

**Example**:
```python
from scprint2.tokenizers.protein_embedder import ESM2

esm2 = ESM2(pretrained_model="esm2_t33_650M_UR50D")

# Generate embeddings from sequences
embeddings_df = esm2(
    input_file="gene_sequences.fasta",
    output_folder="./esm_output/"
)

# Use with model
model = scPRINT2(
    genes=embeddings_df.index.tolist(),
    precpt_gene_emb="embeddings.parquet",  # Save embeddings_df first
    ...
)
```

**Sources**: [scprint2/tokenizers/protein_embedder.py:13-83]()

---

## Data Types and Structures

### Common Data Structures

#### Gene Position Format

Gene positions are stored in parquet files with structure:

| Column | Type | Description |
|--------|------|-------------|
| index | str | Gene name (ENSEMBL ID or HUGO symbol) |
| `pos` | int | Genomic position (absolute or relative) |

Used by `PositionalEncoding` for genomic context.

#### Gene Embedding Format

Gene embeddings are parquet DataFrames:

| Column | Type | Description |
|--------|------|-------------|
| index | str | Gene name |
| 0, 1, 2, ... | float | Embedding dimensions (e.g., 1280 for ESM2) |

Automatically resized to `d_model` by `GeneEncoder`.

#### Label Hierarchy Format

```python
labels_hierarchy = {
    "cell_type_ontology_term_id": {
        -1: [0, 1, 2],  # Parent -1 (T cell) has children 0,1,2
        -2: [3, 4],     # Parent -2 (B cell) has children 3,4
        0: [5, 6],      # Child 0 (CD4 T) has subchildren 5,6
    }
}
```

Negative indices indicate top-level parents in the ontology tree.

---

## Integration Examples

### Complete Training Pipeline

```python
from lightning.pytorch import Trainer
from scprint2 import scPRINT2
from scdataloader import DataModule

# Setup data
datamodule = DataModule(
    collection_name="my_training_data",
    gene_subset=gene_list,
    clss_to_predict=["cell_type_ontology_term_id"],
    batch_size=32,
    num_workers=8
)
datamodule.setup()

# Initialize model
model = scPRINT2(
    genes=datamodule.genes_dict,
    organisms=datamodule.organisms,
    d_model=512,
    nlayers=12,
    classes=datamodule.labels,
    labels_hierarchy=datamodule.cls_hierarchy
)

# Configure training
model.noise = [0.4, 0.6]
model.mask_ratio = [0.15]
model.class_scale = 1.0

# Train
trainer = Trainer(
    max_epochs=100,
    accelerator="gpu",
    devices=4,
    strategy="ddp"
)
trainer.fit(model, datamodule)
```

### Complete Inference Pipeline

```python
import scanpy as sc
from scprint2 import scPRINT2
from scprint2.tasks import Denoiser, Embedder, GNInfer

# Load data and model
adata = sc.read_h5ad("my_data.h5ad")
model = scPRINT2.load_from_checkpoint("v2-medium.ckpt")

# 1. Denoise
denoiser = Denoiser(batch_size=16, predict_depth_mult=4)
metrics, _, adata_denoised = denoiser(model, adata)

# 2. Embed and classify
embedder = Embedder(batch_size=32, doclass=True)
adata_emb, class_metrics = embedder(model, adata_denoised)

# 3. Infer GRN for specific cell type
grn_inferer = GNInfer(num_genes=1000, layer=[0,1])
adata_grn = grn_inferer(model, adata_emb, cell_type="CD4+ T cell")

# Results
print(f"Denoising improvement: {metrics['reco2full']:.3f}")
print(f"Cell type accuracy: {class_metrics['pred_cell_type_ontology_term_id']:.3f}")
print(f"GRN size: {adata_grn.varp['GRN'].nnz} edges")
```

**Sources**: [tests/test_base.py:1-200](), [README.md:228-246]()

---

## Command-Line Interface

The scPRINT-2 CLI provides high-level interfaces to all tasks. For complete CLI documentation, see [Command-Line Interface](#7.1).

### Key Commands

```bash
# Denoising
scprint2 denoise --adata data.h5ad --ckpt_path model.ckpt --species "NCBITaxon:9606"

# Embedding
scprint2 embed --adata data.h5ad --ckpt_path model.ckpt --output_filename embedded.h5ad

# GRN inference
scprint2 gninfer --adata data.h5ad --ckpt_path model.ckpt --cell_type "T cell"

# Training
scprint2 fit --config config/base_v2.yml --config config/pretrain_large.yml

# Fine-tuning
scprint2 finetune --adata data.h5ad --ckpt_path model.ckpt --batch_key sample_id
```

**Sources**: [README.md:254-283](), [docs/cli.md:1-50]()

---

## Error Handling and Common Issues

### ValueError: Gene Mismatch

```python
# When adding organism or using gene embeddings
ValueError: the gene embeddings file does not match most of the genes
```

**Solution**: Ensure gene names match between data, embeddings, and model. Use ENSEMBL IDs or HUGO symbols consistently.

### CUDA Out of Memory

**Solutions**:
- Reduce `batch_size`
- Reduce `max_len` (number of genes)
- Use `save_every` parameter in tasks to save intermediate results
- For GRN inference, set `precomp_attn=False` and `head_agg="mean"` instead of `"mean_full"`

### Attention Pattern Issues

For hyper attention (`attention="hyper"`), sequence length must be divisible by 128:

```python
# Will be automatically truncated if needed
model.transformer.attn_type == "hyper"  # True
# genes + cell tokens must be multiple of 128
```

**Sources**: [scprint2/model/model.py:350-380](), [scprint2/tasks/grn.py:235-260]()

---

## Type Hints and Conventions

### Common Type Aliases

```python
from typing import Dict, List, Optional, Tuple
from torch import Tensor
from anndata import AnnData

# Gene dictionary: organism → gene list
GeneDict = Dict[str, List[str]]

# Label decoders: class_name → {index → label}
LabelDecoders = Dict[str, Dict[int, str]]

# Hierarchy: class_name → {parent_idx → [child_indices]}
LabelHierarchy = Dict[str, Dict[int, List[int]]]
```

### Tensor Shapes Convention

Throughout the API:
- `[B, L, D]` = `[batch_size, seq_len, d_model]`
- `[B, N]` = `[batch_size, num_classes]`
- `[B]` = `[batch_size]`

**Sources**: [scprint2/model/model.py:1-50]()

---
# Reference

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [HISTORY.md](HISTORY.md)
- [pyproject.toml](pyproject.toml)
- [scprint2/VERSION](scprint2/VERSION)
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
- [uv.lock](uv.lock)

</details>



This section provides technical reference documentation for advanced users and developers working with scPRINT-2. It covers package metadata, API structure, configuration parameters, and project organization.

**Scope of this section:**
- Package version and dependency information
- Core module and class organization
- Task system architecture
- Model component reference
- Configuration parameter structure
- Project directory layout

**For detailed API documentation of individual methods and functions**, see [API Reference](#12.1).  
**For complete configuration parameter listings**, see [Configuration Reference](#12.2).  
**For repository structure and file organization**, see [Project Structure](#12.3).

---

## Package Information

### Version and Metadata

The scPRINT-2 package is distributed via PyPI and managed through modern Python tooling.

**Current Version:** `0.9.8` (as of latest release)

**Package Identifier:** `scprint2`

**Python Support:** `>=3.10, <3.13`

**Installation:**
```bash
pip install scprint2
# or with flash attention support
pip install scprint2[flash]
```

Sources: [pyproject.toml:1-10](), [scprint2/VERSION:1]()

### Core Dependencies

The package relies on several major frameworks and libraries:

| Category | Key Dependencies | Purpose |
|----------|-----------------|---------|
| **Deep Learning** | `torch==2.8.0`, `lightning>=2.4.0`, `pytorch-lightning>=2.5.2` | Model architecture and training |
| **Single-Cell Data** | `lamindb[bionty,jupyter,zarr]==1.6.2`, `scDataLoader>=2.0.7` | Data management and loading |
| **Attention Mechanisms** | `simpler_flash>=1.2.0`, `triton==3.4.0` (optional) | Efficient transformer implementations |
| **Gene Networks** | `GRnnData>=1.3.2`, `BenGRN>=1.3.2` | GRN inference and benchmarking |
| **Protein Embeddings** | `fair-esm>=0.5.0`, `esm==3.1.4` | Pre-trained protein language models |
| **Configuration** | `hydra-core>=1.1.0`, `jsonargparse>=4.0.0` | YAML-based configuration system |
| **Metrics & Analysis** | `scib>=1.1.7`, `scib-metrics>=0.5.1`, `scanpy` (via deps) | Integration quality metrics |

Sources: [pyproject.toml:12-72]()

### CLI Entry Point

The package provides a command-line interface through the `scprint2` command:

```bash
scprint2 fit --config config.yml
scprint2 predict --checkpoint model.ckpt --data data.h5ad
scprint2 denoise --model model.ckpt --input input.h5ad
scprint2 embed --model model.ckpt --input input.h5ad
scprint2 gninfer --model model.ckpt --input input.h5ad
```

The entry point is defined as `scprint2.__main__:main` in [pyproject.toml:101-102]().

---

## Module Organization

### High-Level Package Structure

```mermaid
graph TB
    scprint2["scprint2/"]
    
    scprint2 --> model["model/"]
    scprint2 --> tasks["tasks/"]
    scprint2 --> utils["utils/"]
    scprint2 --> tokenizers["tokenizers/"]
    scprint2 --> datasets["datasets/"]
    scprint2 --> main["__main__.py"]
    
    model --> model_py["model.py<br/>scPRINT2 class"]
    model --> encoders["encoders.py<br/>Gene/Expr encoders"]
    model --> decoders["decoders.py<br/>Expression/Class decoders"]
    model --> loss_py["loss.py<br/>Loss functions"]
    model --> fsq["fsq.py<br/>FSQ compression"]
    model --> model_utils["utils.py<br/>Model utilities"]
    
    tasks --> grn["grn.py<br/>GNInfer class"]
    tasks --> denoise["denoise.py<br/>Denoiser class"]
    tasks --> cell_emb["cell_emb.py<br/>Embedder class"]
    tasks --> impute["impute.py<br/>Imputer class"]
    tasks --> finetune["finetune.py<br/>FinetuneBatchClass"]
    tasks --> generate["generate.py<br/>Generate class"]
    
    utils --> utils_py["utils.py<br/>Helper functions"]
    utils --> sinkhorn["sinkhorn.py<br/>Optimal transport"]
    
    tokenizers --> protein["protein_embedder.py<br/>ESM2 class"]
    
    style model_py fill:#f9f9f9
    style grn fill:#f9f9f9
    style denoise fill:#f9f9f9
    style cell_emb fill:#f9f9f9
```

**Module Purposes:**

Sources: [scprint2/model/model.py:1](), [scprint2/tasks/grn.py:1](), [scprint2/tasks/denoise.py:1](), [scprint2/tasks/cell_emb.py:1]()

---

## Core Classes and Their Relationships

### Main Model Class: `scPRINT2`

The `scPRINT2` class is the central model implementation, inheriting from both PyTorch Lightning and HuggingFace Hub:

```mermaid
graph TB
    scPRINT2["scPRINT2<br/>(L.LightningModule,<br/>PyTorchModelHubMixin)"]
    
    scPRINT2 --> GeneEncoder["gene_encoder<br/>GeneEncoder"]
    scPRINT2 --> ExprEncoder["expr_encoder<br/>ContinuousValueEncoder/<br/>CategoryValueEncoder/<br/>EasyExprGNN"]
    scPRINT2 --> PosEncoder["pos_encoder<br/>PositionalEncoding"]
    scPRINT2 --> Transformer["transformer<br/>FlashTransformer/<br/>Performer"]
    scPRINT2 --> CellTransformer["cell_transformer<br/>FlashTransformer"]
    scPRINT2 --> ExprDecoder["expr_decoder<br/>ExprDecoder"]
    scPRINT2 --> ClsDecoders["cls_decoders<br/>Dict[str, Classifier]"]
    scPRINT2 --> MVCDecoder["mvc_decoder<br/>MVCDecoder"]
    scPRINT2 --> Compressor["compressor<br/>nn.Linear"]
    
    GeneEncoder --> weights["weights<br/>nn.Embedding or memmap"]
    ExprEncoder --> style["expr_emb_style:<br/>continuous/binned/metacell"]
    Transformer --> attn_type["attention:<br/>normal/legacy-flash/<br/>performer/hyper"]
```

**Key Initialization Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `genes` | `list` or `dict` | Required | Gene vocabulary (organism-specific if dict) |
| `organisms` | `list[str]` | Required | Organism ontology term IDs |
| `d_model` | `int` | `256` | Hidden dimension |
| `nhead` | `int` | `4` | Number of attention heads |
| `nlayers` | `int` | `8` | Number of transformer layers |
| `precpt_gene_emb` | `str` | `None` | Path to pretrained gene embeddings (parquet) |
| `attention` | `str` | `"normal"` | Attention mechanism type |
| `expr_emb_style` | `str` | `"continuous"` | Expression embedding approach |
| `classes` | `dict[str, int]` | `None` | Classification targets |
| `zinb` | `bool` | `True` | Use ZINB distribution for reconstruction |

Sources: [scprint2/model/model.py:35-262]()

### Task System Classes

Each task is implemented as a callable class following a consistent pattern:

```mermaid
graph LR
    subgraph "Task Pattern"
        TaskClass["Task Class<br/>__init__(params)"]
        TaskClass --> call["__call__(model, adata)"]
        call --> returns["returns:<br/>AnnData + metrics"]
    end
    
    subgraph "Implemented Tasks"
        Denoiser["Denoiser<br/>Expression enhancement"]
        Embedder["Embedder<br/>Cell embeddings + classification"]
        GNInfer["GNInfer<br/>GRN inference"]
        Imputer["Imputer<br/>Missing value prediction"]
        FinetuneBatchClass["FinetuneBatchClass<br/>Batch correction"]
        Generate["Generate<br/>Expression generation"]
    end
    
    TaskClass -.implements.-> Denoiser
    TaskClass -.implements.-> Embedder
    TaskClass -.implements.-> GNInfer
    TaskClass -.implements.-> Imputer
    TaskClass -.implements.-> FinetuneBatchClass
    TaskClass -.implements.-> Generate
```

**Task Class Signatures:**

| Class | Location | Key Methods | Returns |
|-------|----------|-------------|---------|
| `Denoiser` | `scprint2.tasks.denoise` | `__call__(model, adata)` | `(metrics: dict, indices: np.ndarray, adata: AnnData)` |
| `Embedder` | `scprint2.tasks.cell_emb` | `__call__(model, adata)` | `(adata: AnnData, metrics: dict)` |
| `GNInfer` | `scprint2.tasks.grn` | `__call__(model, adata, cell_type)` | `(adata: AnnData, adjacency: np.ndarray)` |
| `Imputer` | `scprint2.tasks.impute` | `__call__(model, adata)` | `(indices: np.ndarray, adata: AnnData)` |
| `FinetuneBatchClass` | `scprint2.tasks.finetune` | `__call__(model, adata, ...)` | `model: torch.nn.Module` |
| `Generate` | `scprint2.tasks.generate` | `__call__(model, adata)` | `adata: AnnData` |

Sources: [scprint2/tasks/denoise.py:25-86](), [scprint2/tasks/cell_emb.py:25-77](), [scprint2/tasks/grn.py:36-116](), [scprint2/tasks/impute.py:25-70](), [scprint2/tasks/finetune.py:28-83](), [scprint2/tasks/generate.py:25-44]()

---

## Model Component Reference

### Encoder Modules

```mermaid
graph TB
    subgraph "Gene Encoding"
        GeneEncoder["GeneEncoder<br/>(num_embeddings, embedding_dim)"]
        GeneEncoder --> emb_types["Embedding Types"]
        emb_types --> standard["Standard:<br/>nn.Embedding"]
        emb_types --> memmap["Memory-mapped:<br/>numpy.memmap from parquet"]
        emb_types --> finetuned["Fine-tuned:<br/>frozen + adapter layers"]
    end
    
    subgraph "Expression Encoding"
        expr_style["expr_emb_style parameter"]
        expr_style --> ContinuousValueEncoder["ContinuousValueEncoder<br/>MLP on continuous values"]
        expr_style --> CategoryValueEncoder["CategoryValueEncoder<br/>Learned bin embeddings"]
        expr_style --> EasyExprGNN["EasyExprGNN<br/>DeepSet on KNN neighbors"]
    end
    
    subgraph "Position Encoding"
        PositionalEncoding["PositionalEncoding<br/>Sinusoidal from gene locations"]
        DPositionalEncoding["DPositionalEncoding<br/>2D spatial coordinates"]
    end
```

**GeneEncoder Parameters:**

- `num_embeddings`: Total vocabulary size
- `embedding_dim`: Output dimension (typically matches `d_model`)
- `weights_file`: Path to `.parquet` with pre-computed embeddings (enables memory mapping)
- `freeze`: Whether to freeze weights during training
- Memory-mapped mode creates `.mmap` file for efficient access

Sources: [scprint2/model/encoders.py:13-126]()

**Expression Encoder Types:**

| Style | Class | Input | Use Case |
|-------|-------|-------|----------|
| `"continuous"` | `ContinuousValueEncoder` | Raw expression values | Standard scRNA-seq |
| `"binned"` | `CategoryValueEncoder` | Discretized bins | Low-precision data |
| `"metacell"` | `EasyExprGNN` | KNN neighbor expressions | Metacell aggregation |

Sources: [scprint2/model/encoders.py:244-455]()

### Decoder Modules

```mermaid
graph TB
    subgraph "Expression Decoders"
        ExprDecoder["ExprDecoder<br/>(d_model, d_out)"]
        ExprDecoder --> zinb_out["ZINB outputs:<br/>mu, theta, pi"]
        ExprDecoder --> mse_out["MSE output:<br/>mu only"]
    end
    
    subgraph "Classification Decoders"
        Classifier["Classifier<br/>(d_model, n_classes)"]
        Classifier --> layers["MLP layers"]
        layers --> output["Logits/probabilities"]
        
        HierarchicalClassifier["Uses labels_hierarchy<br/>for ontology structure"]
    end
    
    subgraph "MVC Decoder"
        MVCDecoder["MVCDecoder"]
        MVCDecoder --> inner["inner product:<br/>cell · gene"]
        MVCDecoder --> concat["concat query:<br/>cat(cell, gene)"]
        MVCDecoder --> sum["sum query:<br/>cell + gene"]
    end
```

Sources: [scprint2/model/model.py:456-559]()

### Loss Functions

The `scprint2.model.loss` module provides various loss implementations:

| Function | Purpose | Key Parameters | Source |
|----------|---------|----------------|--------|
| `zinb()` | Zero-inflated negative binomial | `target, mu, theta, pi, eps, mask` | [scprint2/model/loss.py:109-158]() |
| `nb()` | Negative binomial | `target, mu, theta, eps` | [scprint2/model/loss.py:62-90]() |
| `mse()` | Mean squared error (log-normalized) | `input, target, mask` | [scprint2/model/loss.py:28-38]() |
| `contrastive_loss()` | NT-Xent (InfoNCE) | `x, y, temperature` | [scprint2/model/loss.py:181-225]() |
| `elastic_cell_similarity()` | ECS loss with threshold | `cell_embs, knn_cells, threshold` | [scprint2/model/loss.py:227-275]() |
| `mmd_loss()` | Maximum mean discrepancy | `x, y, kernel` | [scprint2/model/loss.py:277-323]() |
| `hierarchical_classification_loss()` | Ontology-aware BCE | `pred, target, hierarchy_matrix` | [scprint2/model/loss.py:325-384]() |

Sources: [scprint2/model/loss.py:1-384]()

---

## Data Structures and Formats

### AnnData Structure

scPRINT-2 uses AnnData objects with specific conventions:

```mermaid
graph TB
    AnnData["AnnData Object"]
    
    AnnData --> X["X: Expression matrix<br/>scipy.sparse.csr_matrix"]
    AnnData --> obs["obs: Cell metadata<br/>pandas.DataFrame"]
    AnnData --> var["var: Gene metadata<br/>pandas.DataFrame"]
    AnnData --> obsm["obsm: Cell embeddings<br/>Dict[str, np.ndarray]"]
    AnnData --> varp["varp: Gene networks<br/>Dict[str, np.ndarray]"]
    AnnData --> layers["layers: Alternative matrices<br/>Dict[str, np.ndarray]"]
    
    obsm --> emb_keys["Keys:<br/>scprint_emb_cell_type<br/>scprint_emb_tissue<br/>scprint_emb_other"]
    
    varp --> grn_key["Key: GRN<br/>(gene × gene adjacency)"]
    
    layers --> layer_keys["Keys:<br/>scprint_mu (mean)<br/>scprint_theta (dispersion)<br/>scprint_pi (zero inflation)"]
    
    obs --> req_cols["Required columns:<br/>organism_ontology_term_id"]
    obs --> opt_cols["Optional columns:<br/>cell_type_ontology_term_id<br/>tissue_ontology_term_id<br/>disease_ontology_term_id<br/>+ 6 more ontology classes"]
```

**Output Conventions:**

- **Embeddings**: Stored in `.obsm` with prefix `scprint_emb_` + class name
- **Expression predictions**: Stored in `.layers` as `scprint_mu`, `scprint_theta`, `scprint_pi`
- **Classifications**: Stored in `.obs` with prefix `pred_` + class name
- **Gene networks**: Stored in `.varp['GRN']` as gene × gene adjacency matrix

Sources: [scprint2/model/utils.py:28-283]()

### Gene Vocabulary Format

Gene vocabularies can be organism-specific dictionaries:

```python
# Single organism
genes = ["ENSG00000000001", "ENSG00000000002", ...]

# Multi-organism
genes = {
    "NCBITaxon:9606": ["ENSG00000000001", ...],  # Human
    "NCBITaxon:10090": ["ENSMUSG00000000001", ...],  # Mouse
}
```

Sources: [scprint2/model/model.py:127-128]()

### Configuration File Structure

Hydra-based YAML configuration with hierarchical structure:

```yaml
# Base configuration parameters
model:
  d_model: 256
  nhead: 4
  nlayers: 8
  attention: "normal"
  
data:
  organisms: ["NCBITaxon:9606"]
  max_len: 5000
  
training:
  lr: 0.0001
  batch_size: 16
  num_epochs: 100
  
# Override with +experiment=ablation_01
```

Sources: [scprint2/model/model.py:37-98]()

---

## Utility Functions and Helpers

### Model Utilities

Key utility functions from `scprint2.model.utils`:

| Function | Purpose | Parameters | Returns |
|----------|---------|------------|---------|
| `make_adata()` | Construct AnnData from predictions | `genes, embs, pos, expr_pred, classes, ...` | `AnnData, figure` |
| `downsample_profile()` | Simulate lower sequencing depth | `expr: Tensor, rate: float` | `Tensor` |
| `_init_weights()` | Initialize model weights | `module, n_layer, initializer_range, ...` | `None` |
| `simple_masker()` | Create random gene masks | `genes_pos, mask_ratio, mask_value` | `Tensor, Tensor` |

Sources: [scprint2/model/utils.py:28-427]()

### General Utilities

Key utility functions from `scprint2.utils.utils`:

| Function | Purpose | Source |
|----------|---------|--------|
| `set_seed()` | Set random seed for reproducibility | [scprint2/utils/utils.py:83-91]() |
| `get_free_gpu()` | Find GPU with most free memory | [scprint2/utils/utils.py:134-162]() |
| `fileToList()` / `listToFile()` | File I/O helpers | [scprint2/utils/utils.py:49-80]() |
| `isnotebook()` | Detect Jupyter environment | [scprint2/utils/utils.py:120-131]() |

Sources: [scprint2/utils/utils.py:1-590]()

---

## Protein Embedding Integration

### ESM2 Tokenizer

The `ESM2` class provides a wrapper for Meta's ESM2 protein language model:

```mermaid
graph LR
    FASTA["FASTA file<br/>Gene sequences"]
    FASTA --> ESM2["ESM2 class<br/>config='esm-extract'"]
    ESM2 --> extract["esm-extract command<br/>pretrained_model"]
    extract --> pt_files[".pt files<br/>Per-gene embeddings"]
    pt_files --> read["read_results()"]
    read --> df["pd.DataFrame<br/>genes × embedding_dim"]
    df --> parquet["Save as .parquet<br/>Use with precpt_gene_emb"]
```

**Usage Pattern:**

```python
from scprint2.tokenizers.protein_embedder import ESM2

embedder = ESM2(
    config="esm-extract",
    pretrained_model="esm2_t33_650M_UR50D"
)

# Generate embeddings from FASTA
embeddings_df = embedder(
    input_file="genes.fasta",
    output_folder="/tmp/esm_out/",
    cache=True
)

# Save for model initialization
embeddings_df.to_parquet("gene_embeddings.parquet")

# Use in model
model = scPRINT2(
    genes=gene_list,
    precpt_gene_emb="gene_embeddings.parquet",
    memmap_gene_emb=True,  # For large files
    freeze_embeddings=True
)
```

**Supported Models:**
- `esm2_t33_650M_UR50D` (650M parameters, default)
- `esm2_t36_3B_UR50D` (3B parameters)
- `esm2_t48_15B_UR50D` (15B parameters)

Sources: [scprint2/tokenizers/protein_embedder.py:1-83]()

---

## Training Configuration Attributes

The `scPRINT2` model exposes numerous attributes for training configuration:

### Loss Scaling Parameters

| Attribute | Type | Default | Description |
|-----------|------|---------|-------------|
| `cce_scale` | `float` | `0.2` | Contrastive cell embedding loss weight |
| `ecs_scale` | `float` | `0.2` | Elastic cell similarity loss weight |
| `mvc_scale` | `float` | `1.0` | Multi-view coding loss weight |
| `class_scale` | `float` | `1.0` | Classification loss weight |
| `vae_kl_scale` | `float` | `0.05` | VAE KL divergence weight |
| `adv_class_scale` | `float` | `1.0` | Adversarial classification weight |

Sources: [scprint2/model/model.py:266-303]()

### Training Hyperparameters

| Attribute | Type | Default | Description |
|-----------|------|---------|-------------|
| `lr` | `float` | `0.0001` | Base learning rate |
| `weight_decay` | `float` | `0.01` | Weight decay for optimizer |
| `warmup_duration` | `int` | `500` | Warmup steps |
| `lr_reduce_patience` | `int` | `2` | Epochs before LR reduction |
| `lr_reduce_factor` | `float` | `0.6` | LR reduction factor |
| `optim` | `str` | `"adamW"` | Optimizer type |
| `noise` | `list[float]` | `[0.6]` | Dropout rates for denoising |
| `mask_ratio` | `list[float]` | `[]` | Mask ratios for masked prediction |

Sources: [scprint2/model/model.py:266-303]()

### Prediction Configuration

| Attribute | Type | Default | Description |
|-----------|------|---------|-------------|
| `predict_mode` | `str` | `"none"` | `"none"` or `"generate"` |
| `predict_depth_mult` | `float` | `3.0` | Depth multiplier for generation |
| `pred_embedding` | `list[str]` | `None` | Classes to include in embeddings |
| `get_attention_layer` | `list[int]` | `None` | Layers to extract attention from |
| `pred_log_adata` | `bool` | `True` | Whether to log predictions as AnnData |
| `keep_all_labels_pred` | `bool` | `False` | Keep all class predictions vs top-1 |

Sources: [scprint2/model/model.py:266-307]()

---

## File Format Specifications

### Parquet Files

**Gene Embeddings** (`precpt_gene_emb` parameter):
- **Index**: Gene identifiers (matching model vocabulary)
- **Columns**: Embedding dimensions (will be pooled to `d_model`)
- **Example**: `gene_embeddings.parquet` with shape `(23000, 1280)`

**Gene Positions** (`gene_pos_file` parameter):
- **Index**: Gene identifiers
- **Required column**: `pos` (integer genomic position)
- **Example**: `gene_locations.parquet`

Sources: [scprint2/model/model.py:355-421]()

### NPZ Files

**Attention Bias** (`attn_bias` parameter):
- Sparse matrix in `.npz` format
- Shape: `(n_genes + additional_tokens, n_genes + additional_tokens)`
- Used as additive bias in attention computation
- Example: Gene-gene regulatory priors

Sources: [scprint2/model/model.py:311]()

### H5AD Files

Standard AnnData format with scPRINT-2 conventions as described above.

---

## Version History

Recent version milestones from changelog:

| Version | Date | Key Changes |
|---------|------|-------------|
| 0.9.8 | 2025-12-18 | Current release |
| 0.9.6 | 2025-12-18 | Cleanup pass 3/4 |
| 0.9.2 | 2025-12-17 | Additional cleanup |
| 0.9.1 | 2025-12-17 | Production readiness improvements (1/4) |
| 2.3.5 | 2025-08-05 | Default UMAP generation |
| 2.1.0 | 2025-01-29 | Major feature additions |
| 2.0.0 | 2025-01-09 | Major version release |

Sources: [HISTORY.md:1-50]()

---

## Advanced Configuration Flags

### Backward Compatibility Parameters

The `scPRINT2.__init__()` accepts several deprecated parameters for loading older model versions:

| Parameter | Status | Purpose |
|-----------|--------|---------|
| `gene_pos_enc` | Deprecated | Replaced by `gene_pos_file` |
| `max_cont_len` | Unused | Legacy parameter |
| `residual_in_fp32` | Unused | Legacy parameter |
| `checkpointing` | Unused | Legacy parameter |
| `strict_loading` | Unused | Legacy parameter |
| `use_flash_attn` | Unused | Determined by `attention` parameter |
| `domain_spec_batchnorm` | Unused | Legacy parameter |

These are accepted but ignored to allow loading older checkpoints.

Sources: [scprint2/model/model.py:82-97]()

### Memory Optimization

**Memory-mapped Gene Embeddings:**
- Enable with `memmap_gene_emb=True`
- Creates `.mmap` file alongside parquet
- Reduces memory usage for large vocabularies (~23k genes × 1280 dims)
- Read-only access during forward pass
- Cached per batch for efficiency

Sources: [scprint2/model/encoders.py:38-123]()

---

For detailed API documentation including method signatures and examples, see [API Reference](#12.1).

For complete configuration parameters and their effects, see [Configuration Reference](#12.2).

For repository organization and development setup, see [Project Structure](#12.3).

---
# Overview

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [HISTORY.md](HISTORY.md)
- [Makefile](Makefile)
- [README.md](README.md)
- [docs/index.md](docs/index.md)
- [docs/tokenizers.md](docs/tokenizers.md)
- [mkdocs.yml](mkdocs.yml)
- [pyproject.toml](pyproject.toml)
- [scprint2/VERSION](scprint2/VERSION)
- [scprint2/__init__.py](scprint2/__init__.py)
- [tests/test_base.py](tests/test_base.py)
- [uv.lock](uv.lock)

</details>



**scPRINT-2** is a transformer-based foundation model for single-cell RNA sequencing analysis. This page provides a technical overview of the system architecture, core components, and their relationships within the codebase.

For installation and setup instructions, see [Getting Started](#2). For detailed model architecture, see [Core Model Architecture](#3). For task-specific usage, see [Task System](#5).

## Purpose and Scope

scPRINT-2 processes raw single-cell RNA-seq count data to perform multiple downstream analyses through a unified transformer architecture. The model has been pretrained on 350 million cells from 22,000+ datasets spanning 16 species. This document covers the high-level system organization, key classes, and data flow patterns.

**Sources:** [pyproject.toml:1-11](), [README.md:16-22]()

## System Components Map

The following diagram maps high-level system concepts to their primary code implementations:

```mermaid
graph TB
    subgraph "User Entry Points"
        CLI["CLI: scprint2 command<br/>__main__.py::main()"]
        API["Python API<br/>scPRINT2 class"]
    end
    
    subgraph "Core Model: scprint2/model/"
        Model["scPRINT2<br/>model/model.py::scPRINT2"]
        Encoders["Encoders<br/>model/encoders.py"]
        Decoders["Decoders<br/>model/decoders.py"]
        Losses["Loss Functions<br/>model/losses.py"]
    end
    
    subgraph "Task Layer: scprint2/tasks/"
        Denoiser["Denoiser<br/>tasks/denoise.py::Denoiser"]
        Embedder["Embedder<br/>tasks/cell_emb.py::Embedder"]
        GNInfer["GNInfer<br/>tasks/grn.py::GNInfer"]
        Imputer["Imputer<br/>tasks/impute.py::Imputer"]
        FinetuneBatch["FinetuneBatchClass<br/>tasks/finetune_batch.py"]
    end
    
    subgraph "Data Pipeline"
        DataModule["DataModule<br/>scdataloader package"]
        Preprocessor["Preprocessor<br/>scdataloader package"]
        Collator["Collator<br/>scdataloader package"]
        LaminDB["lamindb<br/>Data versioning & ontologies"]
    end
    
    subgraph "Training Infrastructure"
        Trainer["PyTorch Lightning Trainer"]
        TrainingMode["TrainingMode<br/>trainer.py::TrainingMode"]
        Configs["YAML Configs<br/>config/ directory"]
    end
    
    CLI --> Model
    API --> Model
    
    Model --> Encoders
    Model --> Decoders
    Model --> Losses
    
    Model -.inference.-> Denoiser
    Model -.inference.-> Embedder
    Model -.inference.-> GNInfer
    Model -.inference.-> Imputer
    Model -.finetuning.-> FinetuneBatch
    
    DataModule --> Preprocessor
    DataModule --> Collator
    DataModule --> LaminDB
    
    Trainer --> Model
    Trainer --> DataModule
    TrainingMode -.callback.-> Trainer
    Configs --> Model
    Configs --> Trainer
```

This diagram shows how user-facing interfaces (`scprint2` CLI command, `scPRINT2` class) connect to the core model implementation, which integrates with task-specific inference modules and the data processing pipeline.

**Sources:** [scprint2/__init__.py:6](), [tests/test_base.py:13-16](), [pyproject.toml:102]()

## Core Model Architecture

The `scPRINT2` class in [scprint2/model/model.py]() implements the foundation transformer model. Key architectural characteristics:

| Aspect | Implementation | Range |
|--------|----------------|-------|
| **Architecture** | Transformer with attention mechanisms | Standard, Flash, Hyper |
| **Parameter Scale** | Model variants | 90M - 1.6B parameters |
| **Input** | Raw count matrices | Variable gene count per cell |
| **Output** | ZINB parameters (μ, θ, π), embeddings, classifications | Multi-task outputs |
| **Training** | Self-supervised + supervised | DDP/FSDP distributed |

Model variants are defined through configuration files in `config/` directory:
- `config/pretrain_small.yml` - 90M parameters
- `config/pretrain_medium.yml` - ~300M parameters  
- `config/pretrain_large.yml` - ~900M parameters
- `config/pretrain_vlarge.yml` - 1.6B parameters

**Sources:** [tests/test_base.py:137-153](), [README.md:16-18]()

## Task Execution Pattern

```mermaid
graph LR
    AnnData["AnnData Object<br/>.h5ad file"]
    Prep["Preprocessor<br/>normalize, filter"]
    Task["Task Instance<br/>Denoiser/Embedder/GNInfer"]
    Model["scPRINT2 Model<br/>forward pass"]
    Output["Enhanced AnnData<br/>with predictions"]
    
    AnnData --> Prep
    Prep --> Task
    Task --> Model
    Model --> Task
    Task --> Output
```

All inference tasks follow this pattern:

1. **Input:** AnnData object with `.X` (expression matrix) and `.obs['organism_ontology_term_id']`
2. **Preprocessing:** Gene alignment, normalization via `Preprocessor`
3. **Task Execution:** Task-specific forward pass configuration
4. **Output:** AnnData with added layers/obs/varp depending on task

Example task instantiation from tests:

```python
# From test_base.py:55-67
denoiser = Denoiser(
    max_cells=10,
    batch_size=2,
    downsample_expr=0.7,
    predict_depth_mult=10,
)
metrics, random_indices, adata_denoised = denoiser(
    model=model,
    adata=adata,
)
```

**Sources:** [tests/test_base.py:55-109](), [README.md:224-232]()

## Data Processing Pipeline

```mermaid
graph TB
    subgraph "External Data Sources"
        Census["CellXGene Census<br/>350M+ cells"]
        Ensembl["Ensembl<br/>Gene sequences & locations"]
        Ontologies["Bionty Ontologies<br/>Cell types, organisms, etc."]
    end
    
    subgraph "lamindb Layer"
        Artifacts["Artifacts<br/>.h5ad files"]
        Collections["Collections<br/>Training datasets"]
        GeneVocab["Gene Vocabulary<br/>organism-specific"]
    end
    
    subgraph "Runtime Processing"
        PreprocessorClass["Preprocessor<br/>normalize, filter, align genes"]
        DatasetClass["SimpleAnnDataset<br/>+ KNN neighbors"]
        CollatorClass["Collator<br/>batch, pad, encode"]
    end
    
    subgraph "Model Input"
        Batch["Batched Tensors<br/>gene_pos, expression, depth"]
    end
    
    Census --> Artifacts
    Ensembl --> GeneVocab
    Ontologies --> Collections
    
    Artifacts --> Collections
    Collections --> PreprocessorClass
    GeneVocab --> PreprocessorClass
    
    PreprocessorClass --> DatasetClass
    DatasetClass --> CollatorClass
    CollatorClass --> Batch
```

The data pipeline uses `lamindb` for data versioning and ontology management. The `Preprocessor` class handles gene vocabulary alignment, ensuring input data matches the model's expected gene set.

**Sources:** [tests/test_base.py:33-46](), [README.md:115-170]()

## Training and Fine-tuning

Training scPRINT-2 involves PyTorch Lightning's `Trainer` with custom callbacks:

```python
# From test_base.py:115-136
datamodule = DataModule(
    collection_name="test dataset",
    gene_subset=gene_list,
    hierarchical_clss=[],
    how="most expr",
    max_len=200,
    batch_size=1,
    validation_split=0.1,
    test_split=0.1,
)

trainingmode = TrainingMode(
    noise=[0.1],
    mask_ratio=[],
    warmup_duration=10,
    lr_reduce_patience=10,
)

trainer = Trainer(
    gradient_clip_val=500,
    callbacks=[trainingmode],
    accumulate_grad_batches=1,
)
```

The `TrainingMode` callback manages learning rate scheduling, noise injection, and masking strategies during training.

**Sources:** [tests/test_base.py:115-176](), [scprint2/trainer.py]()

## Model Variants and Scale

scPRINT-2 provides multiple model sizes optimized for different computational budgets:

| Variant | Parameters | d_model | nlayers | nhead | Use Case |
|---------|-----------|---------|---------|-------|----------|
| Small | 90M | 128-256 | 6-8 | 4-8 | Fast inference, testing |
| Medium | ~300M | 512 | 12 | 16 | Balanced performance |
| Large | ~900M | 1024 | 18-24 | 16 | High accuracy |
| VLarge | 1.6B | 1280+ | 24+ | 20+ | Maximum performance |

Model configuration example from test:

```python
# From test_base.py:137-153
model = scPRINT2(
    organisms=datamodule.organisms,
    genes=datamodule.genes_dict,
    d_model=64,
    nhead=1,
    num_heads_kv=1,
    nlayers=1,
    dropout=0,
    transformer="normal",
    precpt_gene_emb=gene_embeddings_path,
    mvc_decoder="inner product",
)
```

**Sources:** [tests/test_base.py:137-153](), [README.md:16-22]()

## Key Dependencies and Integration

scPRINT-2 integrates with several key packages:

```mermaid
graph LR
    scPRINT2["scPRINT2"]
    
    scDataLoader["scDataLoader<br/>Data loading & preprocessing"]
    lamindb["lamindb<br/>Data versioning & ontologies"]
    BenGRN["BenGRN<br/>GRN benchmarking"]
    GRnnData["GRnnData<br/>Gene network utilities"]
    Lightning["PyTorch Lightning<br/>Training framework"]
    
    scPRINT2 --> scDataLoader
    scPRINT2 --> lamindb
    scPRINT2 --> BenGRN
    scPRINT2 --> GRnnData
    scPRINT2 --> Lightning
```

Core dependencies from package manifest:

- **torch**: 2.8.0 - Deep learning framework
- **lightning**: 2.4.0+ - Training infrastructure
- **lamindb**: 1.6.2 - Data lake and ontology management
- **scDataLoader**: 2.0.7+ - Single-cell data loading
- **GRnnData**: 1.3.2+ - Gene network data structures
- **BenGRN**: 1.3.2+ - Gene regulatory network benchmarking

**Sources:** [pyproject.toml:12-72](), [README.md:176-191]()

## Zero-Shot Capabilities

scPRINT-2 supports multiple zero-shot inference tasks through specialized task classes:

| Task | Class | Output | Configuration |
|------|-------|--------|---------------|
| **Denoising** | `Denoiser` | Enhanced expression in `.layers` | `downsample_expr`, `predict_depth_mult` |
| **Embedding** | `Embedder` | Cell embeddings in `.obsm` | `pred_embedding`, `doclass` |
| **Classification** | `Embedder` | Predictions in `.obs` | 9 ontology classes |
| **GRN Inference** | `GNInfer` | Gene networks in `.varp` | `layer`, `preprocess`, `head_agg` |
| **Imputation** | `Imputer` | Missing genes filled | Gene list specification |

Example classification output structure:

```python
# From test_base.py:71-94
cell_embedder = Embedder(
    batch_size=2,
    doclass=True,
    pred_embedding=[
        "cell_type_ontology_term_id",
        "disease_ontology_term_id",
        "self_reported_ethnicity_ontology_term_id",
        "sex_ontology_term_id",
    ],
)
adata_emb, metrics = cell_embedder(model, adata)
# Output: adata_emb.obsm["scprint_emb"], adata_emb.obs["pred_*"]
```

**Sources:** [tests/test_base.py:71-109](), [README.md:23-35]()

## File Organization

Key directories in the codebase:

```
scprint2/
├── model/           # Core model implementation
│   ├── model.py     # scPRINT2 class
│   ├── encoders.py  # Gene, expression encoders
│   ├── decoders.py  # Expression, classification decoders
│   └── losses.py    # ZINB, contrastive, hierarchical losses
├── tasks/           # Task-specific inference
│   ├── denoise.py   # Denoiser class
│   ├── cell_emb.py  # Embedder class
│   ├── grn.py       # GNInfer class
│   └── impute.py    # Imputer class
├── trainer.py       # TrainingMode callback
├── __main__.py      # CLI entry point
└── utils/           # Utility functions

config/              # Model configurations
├── base_v3.yml      # Base configuration
├── pretrain_small.yml
├── pretrain_medium.yml
├── pretrain_large.yml
└── pretrain_vlarge.yml

tests/               # Unit and integration tests
└── test_base.py     # Core functionality tests
```

**Sources:** [scprint2/__init__.py:1-7](), [mkdocs.yml:8-16]()

## Execution Flow Summary

```mermaid
graph TD
    Start["User Input<br/>AnnData or CLI"]
    LoadModel["Load scPRINT2<br/>from checkpoint"]
    PreProcess["Preprocess<br/>gene alignment, normalization"]
    CreateTask["Instantiate Task<br/>Denoiser/Embedder/GNInfer"]
    Execute["Execute Task<br/>model.forward()"]
    PostProcess["Post-process<br/>predictions to AnnData"]
    Output["Return Enhanced<br/>AnnData"]
    
    Start --> LoadModel
    LoadModel --> PreProcess
    PreProcess --> CreateTask
    CreateTask --> Execute
    Execute --> PostProcess
    PostProcess --> Output
```

This flow is implemented consistently across all task types, with task-specific variations in preprocessing and postprocessing steps.

**Sources:** [tests/test_base.py:33-109](), [README.md:224-246]()

---
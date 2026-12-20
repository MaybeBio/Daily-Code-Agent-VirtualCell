# External Tools and Integration

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitmodules](.gitmodules)
- [HISTORY.md](HISTORY.md)
- [pyproject.toml](pyproject.toml)
- [scprint2/VERSION](scprint2/VERSION)
- [uv.lock](uv.lock)

</details>



This document describes the external tools, libraries, and models that scPRINT-2 integrates with or depends on for its functionality. It covers core infrastructure dependencies, benchmarking frameworks, and comparison models used for validation. For detailed information about specific git submodules and comparison studies, see [Git Submodules](#11.1) and [Comparison with Other Models](#11.2).

## Overview

scPRINT-2 is built on a foundation of specialized tools and libraries that provide essential functionality for single-cell analysis. These external integrations fall into several categories:

1. **Core Infrastructure**: PyTorch, Lightning, lamindb for model training and data management
2. **Biological Data**: scDataLoader, ESM protein models, bionty ontologies for data preprocessing
3. **Evaluation Frameworks**: BenGRN for gene network evaluation, scib-metrics for integration quality
4. **Comparison Models**: Git submodules containing alternative foundation models (scGPT, Geneformer, scFoundation)
5. **Experiment Tracking**: Weights & Biases, HuggingFace Hub for model versioning

## Core Dependency Architecture

```mermaid
graph TB
    subgraph "Model Training Stack"
        PyTorch["torch==2.8.0<br/>Core tensor operations"]
        Lightning["lightning>=2.4.0<br/>pytorch-lightning>=2.5.2<br/>Training orchestration"]
        FlashAttn["simpler_flash>=1.2.0<br/>Attention optimization"]
        Triton["triton==3.4.0<br/>GPU kernel optimization"]
    end
    
    subgraph "Data Management"
        LaminDB["lamindb==1.6.2<br/>Data lake & versioning"]
        scDataLoader["scDataLoader>=2.0.7<br/>Data loading & preprocessing"]
        Bionty["bionty>=1.2.1<br/>Ontology management"]
        AnnData["anndata>=0.10.9<br/>Data structures"]
    end
    
    subgraph "Protein Embeddings"
        ESM2["fair-esm>=0.5.0<br/>ESM2 protein encoder"]
        ESM3["esm==3.1.4<br/>ESM3 protein encoder"]
    end
    
    subgraph "Evaluation Tools"
        BenGRN["BenGRN>=1.3.2<br/>GRN benchmarking"]
        GRnnData["GRnnData>=1.3.2<br/>GRN data structures"]
        SCIB["scib>=1.1.7<br/>Integration benchmarks"]
        SCIBMetrics["scib-metrics>=0.5.1<br/>Integration metrics"]
    end
    
    subgraph "Experiment Tracking"
        WandB["wandb>=0.12.0<br/>Experiment logging"]
        HFHub["huggingface_hub>=0.10.0<br/>Model repository"]
    end
    
    subgraph "scPRINT2 Core"
        Model["scPRINT2<br/>Transformer model"]
        Tasks["Task System<br/>Denoising, GNInfer, etc."]
    end
    
    PyTorch --> Lightning
    Lightning --> Model
    FlashAttn --> Model
    Triton -.optional.-> FlashAttn
    
    LaminDB --> scDataLoader
    Bionty --> LaminDB
    scDataLoader --> Model
    AnnData --> scDataLoader
    
    ESM2 --> Model
    ESM3 --> Model
    
    BenGRN --> Tasks
    GRnnData --> BenGRN
    SCIB --> Tasks
    SCIBMetrics --> Tasks
    
    WandB --> Lightning
    HFHub --> Model
    
    Model --> Tasks
```

**Dependency Categories and Roles**

Sources: [pyproject.toml:12-72]()

## Data Management Integration

scPRINT-2 relies heavily on `lamindb` for data versioning and organization, with `scDataLoader` handling runtime data processing.

```mermaid
graph LR
    subgraph "External Data Sources"
        Census["CellXGene Census<br/>350M+ cells"]
        Ensembl["Ensembl FASTA<br/>Gene sequences"]
        BiontyOnt["Bionty Sources<br/>Ontology standards"]
    end
    
    subgraph "lamindb Layer"
        LaminInstance["lamindb instance<br/>Local SQLite or cloud"]
        Artifacts["Artifacts<br/>.h5ad files"]
        Collections["Collections<br/>Data groupings"]
        BiontyTables["Bionty tables<br/>CellType, Tissue, etc."]
    end
    
    subgraph "Runtime Processing"
        Preprocessor["Preprocessor<br/>Normalization, filtering"]
        SimpleDataset["SimpleAnnDataset<br/>PyTorch dataset"]
        Collator["Collator<br/>Batch preparation"]
    end
    
    subgraph "scPRINT2"
        Model["Model forward pass"]
    end
    
    Census --> Artifacts
    Ensembl --> Artifacts
    BiontyOnt --> BiontyTables
    
    Artifacts --> LaminInstance
    Collections --> LaminInstance
    BiontyTables --> LaminInstance
    
    LaminInstance --> Preprocessor
    Preprocessor --> SimpleDataset
    SimpleDataset --> Collator
    Collator --> Model
```

**Integration Details**:
- **lamindb**: Manages data artifacts with version control, tracks lineage, and provides standardized ontology access through bionty
- **scDataLoader**: Provides `Preprocessor` class for normalization and gene vocabulary alignment, `SimpleAnnDataset` for efficient data loading with optional KNN computation
- **anndata**: Standard format for single-cell data, used throughout the pipeline via `.h5ad` files

Sources: [pyproject.toml:19-20]()

## Protein Embedding Models

scPRINT-2 uses pre-trained protein language models from the ESM family to generate gene embeddings from protein sequences.

```mermaid
graph TB
    subgraph "External Models"
        ESM2_Model["fair-esm library<br/>facebook/esm2_t33_650M_UR50D<br/>ESM2 models"]
        ESM3_Model["esm library<br/>esm3-open-small<br/>ESM3 models"]
    end
    
    subgraph "Gene Data"
        EnsemblFASTA["Ensembl FASTA<br/>Protein sequences<br/>~23k genes/species"]
        GeneVocab["Gene vocabulary<br/>load_genes output"]
    end
    
    subgraph "Embedding Generation"
        ESM2Encoder["ESM2 encoder<br/>1280-dim embeddings"]
        ESM3Encoder["ESM3 encoder<br/>1536-dim embeddings"]
        EmbeddingCache["Cached embeddings<br/>lamindb artifacts"]
    end
    
    subgraph "scPRINT2"
        GeneEncoder["GeneEncoder<br/>Projects to model dim"]
        Transformer["Transformer layers"]
    end
    
    EnsemblFASTA --> ESM2Encoder
    EnsemblFASTA --> ESM3Encoder
    GeneVocab --> ESM2Encoder
    GeneVocab --> ESM3Encoder
    
    ESM2_Model --> ESM2Encoder
    ESM3_Model --> ESM3Encoder
    
    ESM2Encoder --> EmbeddingCache
    ESM3Encoder --> EmbeddingCache
    
    EmbeddingCache --> GeneEncoder
    GeneEncoder --> Transformer
```

**Usage Pattern**:
- **Generation Phase**: Protein sequences are encoded once per gene vocabulary using ESM2 (1280-dim) or ESM3 (1536-dim) models
- **Runtime Phase**: Pre-computed embeddings are loaded from lamindb artifacts and projected to model dimensions by `GeneEncoder`
- **Species Support**: Separate embeddings are generated for each species' gene vocabulary (~23k genes per species)

Sources: [pyproject.toml:41-42]()

## Benchmarking Framework Integration

### Gene Regulatory Network Evaluation

scPRINT-2 uses `BenGRN` for comprehensive GRN benchmarking against experimental data.

```mermaid
graph TB
    subgraph "GNInfer Task"
        AttentionExtract["Attention extraction<br/>Specified layers"]
        Preprocessing["Preprocessing<br/>softmax/sinkhorn"]
        HeadAgg["Head aggregation<br/>mean_full/max"]
        Filtration["Filtration<br/>threshold/top-k/tmfg"]
    end
    
    subgraph "BenGRN Framework"
        GRNData["GRnnData<br/>GRN data structures"]
        Benchmarks["Benchmark datasets<br/>ChIP-seq, Perturbation"]
        Metrics["Evaluation metrics<br/>AUROC, AUPRC, EPR"]
    end
    
    subgraph "Ground Truth Sources"
        ChIPSeq["ChIP-seq data<br/>TF binding"]
        PerturbData["Perturbation screens<br/>CRISPRi/CRISPRa"]
        KnownGRNs["Known GRNs<br/>Literature curated"]
    end
    
    AttentionExtract --> Preprocessing
    Preprocessing --> HeadAgg
    HeadAgg --> Filtration
    Filtration --> GRNData
    
    ChIPSeq --> Benchmarks
    PerturbData --> Benchmarks
    KnownGRNs --> Benchmarks
    
    GRNData --> Benchmarks
    Benchmarks --> Metrics
```

**BenGRN Components**:
- **GRnnData**: Data structure for storing and manipulating gene regulatory networks (adjacency matrices, edge lists, TF-target pairs)
- **Benchmark Datasets**: Pre-processed experimental data including ChIP-seq TF binding, perturbation screens, and curated networks
- **Metrics**: AUROC (area under ROC), AUPRC (area under precision-recall), EPR (early precision ratio) for evaluating network predictions

Sources: [pyproject.toml:22-23]()

### Integration Quality Evaluation

scPRINT-2 uses `scib` and `scib-metrics` for evaluating batch correction and data integration quality.

```mermaid
graph TB
    subgraph "scPRINT2 Output"
        Embeddings["Cell embeddings<br/>scprint_emb_*"]
        BatchLabels["Batch metadata<br/>.obs columns"]
        BioLabels["Biological labels<br/>cell_type, tissue"]
    end
    
    subgraph "scib-metrics"
        BatchCorrection["Batch correction metrics<br/>ASW_batch, kBET, iLISI"]
        BioConservation["Bio-conservation metrics<br/>ASW_label, NMI, ARI"]
        Overall["Overall score<br/>Weighted average"]
    end
    
    subgraph "scib Legacy"
        LegacyMetrics["Additional metrics<br/>Graph connectivity"]
        Visualization["UMAP visualization<br/>Batch mixing plots"]
    end
    
    Embeddings --> BatchCorrection
    Embeddings --> BioConservation
    BatchLabels --> BatchCorrection
    BioLabels --> BioConservation
    
    BatchCorrection --> Overall
    BioConservation --> Overall
    
    Embeddings --> LegacyMetrics
    Embeddings --> Visualization
```

**Metric Categories**:
- **Batch Correction**: ASW (average silhouette width on batch), kBET (k-nearest neighbor batch effect test), iLISI (inverse Local Simpson's Index)
- **Bio-Conservation**: ASW on labels, NMI (normalized mutual information), ARI (adjusted Rand index), clustering accuracy
- **Overall Score**: Balanced score combining batch removal and biological signal preservation

Sources: [pyproject.toml:37-38]()

## Experiment Tracking Integration

```mermaid
graph LR
    subgraph "Training Process"
        PLTrainer["PyTorch Lightning<br/>Trainer"]
        Model["scPRINT2 model<br/>Training step"]
        Callbacks["Callbacks<br/>ModelCheckpoint, etc."]
    end
    
    subgraph "Weights & Biases"
        WandbLogger["WandbLogger<br/>Experiment tracking"]
        Runs["Runs<br/>Metrics, configs"]
        Artifacts["Artifacts<br/>Model checkpoints"]
        Sweeps["Sweeps<br/>Hyperparameter search"]
    end
    
    subgraph "HuggingFace Hub"
        ModelRepo["Model repository<br/>Versioned checkpoints"]
        Cards["Model cards<br/>Documentation"]
    end
    
    Model --> PLTrainer
    Callbacks --> PLTrainer
    PLTrainer --> WandbLogger
    
    WandbLogger --> Runs
    WandbLogger --> Artifacts
    WandbLogger --> Sweeps
    
    Callbacks --> ModelRepo
    Model --> ModelRepo
    ModelRepo --> Cards
```

**Tracking Features**:
- **wandb**: Logs training metrics (loss components, accuracy), system metrics (GPU utilization), hyperparameters, and model checkpoints; supports experiment comparison and hyperparameter sweeps
- **huggingface_hub**: Hosts versioned model checkpoints with metadata, enables model sharing and download via `huggingface_hub.hf_hub_download()`

Sources: [pyproject.toml:50,36]()

## Git Submodules for Model Comparison

scPRINT-2 includes five git submodules in the `tools/` directory for benchmarking against alternative approaches. For detailed comparison results, see [Comparison with Other Models](#11.2).

```mermaid
graph TB
    subgraph "Submodule Structure"
        ToolsDir["tools/<br/>Submodule directory"]
        DeepSEM["DeepSEM/<br/>jkobject/DeepSEM"]
        SERGIO["SERGIO/<br/>jkobject/SERGIO"]
        scFoundation["scFoundation/<br/>biomap-research/scFoundation"]
        scGPT["scGPT/<br/>jkobject/scGPT"]
        Geneformer["Geneformer/<br/>ctheodoris/Geneformer"]
    end
    
    subgraph "Usage"
        Benchmarking["Benchmarking scripts<br/>Performance comparison"]
        Simulation["Data simulation<br/>SERGIO synthetic data"]
        Testing["Testing framework<br/>Validation"]
    end
    
    ToolsDir --> DeepSEM
    ToolsDir --> SERGIO
    ToolsDir --> scFoundation
    ToolsDir --> scGPT
    ToolsDir --> Geneformer
    
    DeepSEM --> Benchmarking
    SERGIO --> Simulation
    scFoundation --> Benchmarking
    scGPT --> Benchmarking
    Geneformer --> Benchmarking
    
    SERGIO --> Testing
```

**Submodule Purposes**:
- **DeepSEM**: Alternative approach for single-cell expression modeling
- **SERGIO**: Synthetic single-cell RNA-seq data generator for controlled testing
- **scFoundation**: Foundation model for single-cell analysis from biomap-research
- **scGPT**: GPT-based transformer model for single-cell data
- **Geneformer**: Transformer model pre-trained on ranked gene expression from HuggingFace

Sources: [.gitmodules:1-15]()

## Development Dependencies

For development and testing, additional tools are included as optional dependencies.

| Category | Tools | Purpose |
|----------|-------|---------|
| **Testing** | `pytest>=7.4.3`, `pytest-cov>=4.1.0`, `coverage>=7.3.2` | Unit/integration tests, coverage reporting |
| **Code Quality** | `ruff>=0.6.4` | Linting and formatting |
| **Documentation** | `mkdocs>=1.5.3`, `mkdocstrings>=0.22.0`, `mkdocs-jupyter>=0.2.0` | Wiki generation |
| **Notebook Tools** | `papermill>=2.5.0`, `jupytext>=1.16.0` | Notebook execution and format conversion |
| **Version Control** | `gitchangelog>=3.0.4` | Changelog generation |
| **Visualization** | `datamapplot>=0.4.2`, `celltypist>=0.1.1` | Advanced plotting, cell type annotation |

These dependencies are installed via:
```bash
pip install scprint2[dev]
```

Sources: [pyproject.toml:74-92]()

## Optional Flash Attention

Flash Attention optimization can be optionally installed for faster training:

```bash
pip install scprint2[flash]
```

This installs `triton==3.4.0`, which provides optimized GPU kernels for attention computation. The package `simpler_flash>=1.2.0` is always installed as a core dependency and provides a simplified interface to flash attention implementations.

Sources: [pyproject.toml:94-96]()

## Integration Summary

The following table summarizes key integration points and their role in the scPRINT-2 ecosystem:

| Integration | Type | Primary Use | Configuration |
|-------------|------|-------------|---------------|
| **lamindb** | Data lake | Data versioning, ontology management | Instance initialization required |
| **scDataLoader** | Data processing | Runtime preprocessing, batching | Loaded via lamindb |
| **ESM2/ESM3** | Protein models | Gene embeddings | Pre-computed, cached |
| **BenGRN** | Benchmarking | GRN evaluation | ChIP-seq, perturbation data |
| **scib-metrics** | Benchmarking | Integration quality | Embedding evaluation |
| **wandb** | Experiment tracking | Metrics logging | API key configuration |
| **PyTorch Lightning** | Training framework | Distributed training | YAML config files |
| **Git submodules** | Comparison models | Benchmarking | Cloned with `--recurse-submodules` |

Sources: [pyproject.toml:12-72](), [.gitmodules:1-15]()

---
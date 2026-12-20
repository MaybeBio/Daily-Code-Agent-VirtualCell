# Getting Started

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CONTRIBUTING.md](CONTRIBUTING.md)
- [HISTORY.md](HISTORY.md)
- [MANIFEST.in](MANIFEST.in)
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



This document provides an overview of how to install and begin using scPRINT-2 for single-cell RNA-seq analysis. It covers system requirements, environment setup, and the basic workflow for running your first analysis. For detailed installation instructions, see [Installation](#2.1). For hands-on examples of specific tasks, see [Quick Start Guide](#2.2).

## System Requirements

**scPRINT-2** requires Python 3.10, 3.11, or 3.12 and has been tested on macOS and Linux (Ubuntu 20.04+). The system can run on CPU-only machines but is significantly faster with GPU acceleration. Installation typically takes 2 minutes using `uv` package manager.

**Minimum System Specifications:**
| Component | Requirement | Notes |
|-----------|-------------|-------|
| Python Version | 3.10 - 3.12 | Specified in [pyproject.toml:10]() |
| Operating System | macOS, Linux | Windows via Docker only |
| Memory | 16 GB RAM | More for large datasets |
| GPU | Optional | Recommended for inference; required for training |
| Storage | 5-10 GB | For package and ontology databases |

**Core Dependencies:**
- `torch==2.8.0` - PyTorch deep learning framework
- `lamindb[bionty,jupyter,zarr]==1.6.2` - Data management and biological ontologies
- `scDataLoader>=2.0.7` - Single-cell data loading utilities
- `lightning>=2.4.0` - PyTorch Lightning training framework
- `fair-esm>=0.5.0`, `esm==3.1.4` - Protein language models for gene embeddings

Sources: [pyproject.toml:10-72](), [README.md:86-100]()

## Installation Overview

The installation process involves three main components that must be configured in sequence:

```mermaid
graph TB
    subgraph "1. Environment Setup"
        A["Create Virtual Environment<br/>uv venv --python 3.11"]
        B["Activate Environment<br/>source env/bin/activate"]
        C["Install scprint2<br/>uv pip install scprint2"]
    end
    
    subgraph "2. Data Infrastructure"
        D["Initialize lamindb<br/>lamin init --storage ./testdb"]
        E["Connect to Instance<br/>lamin connect anonymous/testdb"]
        F["Populate Ontologies<br/>scdataloader populate all"]
    end
    
    subgraph "3. Model Assets"
        G["Download Checkpoint<br/>hf download jkobject/scPRINT"]
        H["Load Model<br/>scPRINT2.load_from_checkpoint()"]
    end
    
    A --> B
    B --> C
    C --> D
    D --> E
    E --> F
    F --> G
    G --> H
    
    style A fill:#f9f9f9
    style D fill:#f9f9f9
    style G fill:#f9f9f9
```

**Installation Workflow:**

Sources: [README.md:121-171](), [docs/index.md:110-160]()

## Data Infrastructure: lamindb and Ontologies

**scPRINT-2** relies on `lamindb` for managing biological metadata and ontologies. This infrastructure must be initialized before using the model:

```mermaid
graph LR
    subgraph "lamindb Initialization"
        Init["lamin init<br/>--storage path<br/>--modules bionty"]
        Connect["lamin connect<br/>anonymous/instance"]
    end
    
    subgraph "Ontology Population"
        Populate["populate_my_ontology()"]
        Genes["_adding_scbasecamp_genes()"]
    end
    
    subgraph "Available Ontologies"
        CellTypes["Cell Types<br/>CL ontology"]
        Organisms["Organisms<br/>NCBITaxon"]
        Diseases["Diseases<br/>MONDO"]
        Tissues["Tissues<br/>UBERON"]
        Sex["Sex<br/>PATO"]
        Ethnicity["Ethnicity<br/>HANCESTRO"]
        Assays["Assays<br/>EFO"]
    end
    
    Init --> Connect
    Connect --> Populate
    Populate --> Genes
    
    Genes --> CellTypes
    Genes --> Organisms
    Genes --> Diseases
    Genes --> Tissues
    Genes --> Sex
    Genes --> Ethnicity
    Genes --> Assays
```

**Ontology Setup Commands:**

```bash
# Initialize lamindb
lamin init --storage ./testdb --name test --modules bionty
lamin connect anonymous/testdb

# Populate all ontologies (takes 2-10 minutes)
scdataloader populate all
```

**Python API for Selective Population:**

```python
from scdataloader.utils import populate_my_ontology, _adding_scbasecamp_genes

# Minimal setup for inference
populate_my_ontology(
    organisms=["NCBITaxon:10090", "NCBITaxon:9606"],  # Mouse, Human
    sex=["PATO:0000384", "PATO:0000383"],  # Male, Female
)
_adding_scbasecamp_genes()  # Required for scPRINT-2
```

**Storage Location Considerations:**

The `--storage` path can grow large (5-10 GB) as you use scPRINT-2. Choose a location with adequate space and appropriate filesystem permissions. On HPC clusters, use scratch or project storage rather than home directories.

Sources: [README.md:114-171](), [tests/test_base.py:21-32](), [docs/index.md:103-160]()

## Basic Usage Workflow

Once installation is complete, the typical workflow involves loading a pretrained model, preparing data, and running a task:

```mermaid
graph TB
    subgraph "Model Loading"
        Checkpoint["Download Checkpoint<br/>hf download jkobject/scPRINT<br/>v2-medium.ckpt"]
        LoadModel["scPRINT2.load_from_checkpoint()<br/>precpt_gene_emb=None"]
    end
    
    subgraph "Data Preparation"
        LoadAdata["sc.read_h5ad(filepath)"]
        Preprocess["Preprocessor()<br/>force_preprocess=True"]
        AddOrganism["adata.obs['organism_ontology_term_id']<br/>= 'NCBITaxon:9606'"]
    end
    
    subgraph "Task Execution"
        Task["Select Task:<br/>Denoiser()<br/>Embedder()<br/>GNInfer()<br/>Imputer()"]
        Run["task(model, adata)"]
        Results["Get Results:<br/>metrics<br/>adata with new layers"]
    end
    
    Checkpoint --> LoadModel
    LoadAdata --> AddOrganism
    AddOrganism --> Preprocess
    Preprocess --> Task
    LoadModel --> Task
    Task --> Run
    Run --> Results
```

**Code Example from Tests:**

The [tests/test_base.py:33-68]() demonstrates this pattern:

```python
from scprint2 import scPRINT2
from scprint2.tasks import Denoiser
from scdataloader import Preprocessor
import scanpy as sc

# 1. Load model
model = scPRINT2.load_from_checkpoint(
    'v2-medium.ckpt',
    precpt_gene_emb=None,
    transformer="normal",
)

# 2. Prepare data
adata = sc.read_h5ad('data.h5ad')
adata.obs["organism_ontology_term_id"] = "NCBITaxon:9606"
preprocessor = Preprocessor(do_postp=False, force_preprocess=True)
adata = preprocessor(adata)

# 3. Run task
denoiser = Denoiser(
    max_cells=100,
    batch_size=10,
    downsample_expr=0.7,
)
metrics, indices, adata_denoised = denoiser(model=model, adata=adata)
```

Sources: [tests/test_base.py:33-68](), [README.md:224-246]()

## Command-Line Interface

**scPRINT-2** provides a CLI for common tasks without writing Python code. The entry point is the `scprint2` command, defined in [pyproject.toml:102]():

**Available Commands:**
| Command | Purpose | Example |
|---------|---------|---------|
| `denoise` | Expression denoising | `scprint2 denoise --adata data.h5ad --ckpt_path v2-medium.ckpt` |
| `embed` | Cell embedding & classification | `scprint2 embed --adata data.h5ad --species "NCBITaxon:9606"` |
| `gninfer` | Gene network inference | `scprint2 gninfer --adata data.h5ad --cell_type 'T cell'` |
| `impute` | Missing value imputation | `scprint2 impute --adata data.h5ad --genes gene_list.txt` |
| `fit` | Train/fine-tune model | `scprint2 fit --config config/base_v2.yml` |

**CLI Invocation Pattern:**

```bash
scprint2 <command> [--config config.yml] [--ckpt_path model.ckpt] [task-specific-args]
```

For detailed CLI documentation, see [Command-Line Interface](#7.1).

Sources: [README.md:249-283](), [pyproject.toml:101-102]()

## Model Checkpoints and Variants

Pretrained models are hosted on HuggingFace and can be downloaded using the `hf` command-line tool:

```bash
# Download specific model checkpoint
hf download jkobject/scPRINT v2-medium.ckpt --local-dir .
```

**Available Model Sizes:**

| Model Variant | Parameters | Use Case | Download Name |
|---------------|------------|----------|---------------|
| Small | 90M | Fast inference, testing | `18hebyht-final-small.ckpt` |
| Medium | ~300M | Balanced performance | `v2-medium.ckpt` |
| Large | ~1B | Best performance | `v2-large.ckpt` |
| Very Large | 1.6B | Maximum accuracy | `v2-vlarge.ckpt` |

The model automatically loads gene embeddings from the checkpoint weights, so no separate gene embedding files are needed:

```python
# Gene embeddings are loaded from checkpoint
model = scPRINT2.load_from_checkpoint(
    'v2-medium.ckpt',
    precpt_gene_emb=None,  # None uses checkpoint embeddings
)
```

For information on model architecture differences, see [Model Variants](#3.5).

Sources: [README.md:216-222](), [README.md:473-492](), [docs/index.md:200-207]()

## Data Format Requirements

**scPRINT-2** accepts standard AnnData objects (`.h5ad` files) with minimal requirements:

**Required Fields:**
- `adata.obs['organism_ontology_term_id']` - NCBITaxon ID (e.g., `"NCBITaxon:9606"` for human)
- `adata.var_names` or `adata.var.index` - Gene identifiers as ENSEMBL IDs or HUGO symbols
- `adata.X` - Raw count matrix (not normalized/log-transformed)

**Example Setup:**

```python
import scanpy as sc

adata = sc.read_h5ad('my_data.h5ad')

# Add organism if not present
adata.obs["organism_ontology_term_id"] = "NCBITaxon:9606"  # Human

# Verify gene names are ENSEMBL or HUGO
print(adata.var_names[:5])  # e.g., ['ENSG00000000003', 'ENSG00000000005', ...]

# X should contain raw counts
assert not adata.X.min() < 0, "Data should not be log-transformed"
```

The `Preprocessor` class from `scdataloader` handles gene vocabulary alignment, normalization, and adding missing genes automatically.

Sources: [README.md:361-370](), [tests/test_base.py:39-46]()

## Quick Task Examples

```mermaid
graph TB
    subgraph "Common Tasks"
        Model["Loaded scPRINT2 Model"]
        
        Denoise["Denoiser Task<br/>downsample_expr=0.7<br/>predict_depth_mult=10"]
        Embed["Embedder Task<br/>doclass=True<br/>pred_embedding=['cell_type']"]
        GRN["GNInfer Task<br/>layer=[0,1]<br/>preprocess='softmax'"]
        Impute["Imputer Task<br/>gene_list=['TP53','MYC']"]
    end
    
    subgraph "Outputs"
        DenOut["adata.layers['denoised']<br/>Spearman correlation metrics"]
        EmbOut["adata.obsm['scprint_emb']<br/>adata.obs['pred_cell_type']"]
        GRNOut["adata.varp['GRN']<br/>Gene-gene adjacency matrix"]
        ImpOut["adata.layers['imputed']<br/>mu, theta, pi parameters"]
    end
    
    Model --> Denoise
    Model --> Embed
    Model --> GRN
    Model --> Impute
    
    Denoise --> DenOut
    Embed --> EmbOut
    GRN --> GRNOut
    Impute --> ImpOut
```

**Task Imports and Basic Usage:**

```python
from scprint2.tasks import Denoiser, Embedder, GNInfer, Imputer

# Denoising
denoiser = Denoiser(batch_size=10, downsample_expr=0.7)
metrics, indices, adata_denoised = denoiser(model, adata)

# Embedding and Classification  
embedder = Embedder(doclass=True, pred_embedding=['cell_type_ontology_term_id'])
adata_embedded, metrics = embedder(model, adata)

# Gene Network Inference
grn_inferer = GNInfer(layer=[0,1], preprocess='softmax', num_genes=100)
grn_adata = grn_inferer(model, adata)

# Imputation
imputer = Imputer(gene_list=['TP53', 'MYC', 'BRCA1'])
adata_imputed = imputer(model, adata)
```

For detailed task documentation, see:
- [Denoising](#5.1)
- [Cell Embedding and Classification](#5.2)
- [Gene Regulatory Network Inference](#5.3)
- [Imputation](#5.4)

Sources: [tests/test_base.py:55-109](), [README.md:257-274]()

## Docker Alternative

For containerized deployment, **scPRINT-2** provides Docker images that include all dependencies and pre-initialized ontologies:

```bash
# Pull from Docker Hub
docker pull jkobject/scprint2:1.0.0

# Run with GPU support
docker run --gpus all --rm -it jkobject/scprint2:1.0.0 bash

# Mount data directory
docker run --gpus all -v /path/to/data:/data jkobject/scprint2:1.0.0 \
    scprint2 denoise --adata /data/my_data.h5ad --ckpt_path /models/v2-medium.ckpt
```

The Docker image is built from [Dockerfile]() and includes:
- PyTorch with NVIDIA CUDA support
- Pre-populated lamindb instance with ontologies
- All scPRINT-2 dependencies

For detailed Docker setup, see [Docker Containers](#7.3).

Sources: [README.md:318-324](), [README.md:527-557]()

## Common Issues and Solutions

**Issue: lamindb not initialized**
```
Error: No lamindb instance found
```
Solution: Run `lamin init --storage ./testdb --name test --modules bionty` before using scPRINT-2.

**Issue: Missing ontologies**
```
Warning: Cell type ontology not found
```
Solution: Run `scdataloader populate all` or `populate_my_ontology()` to download ontology databases.

**Issue: Out of memory during inference**
```
RuntimeError: CUDA out of memory
```
Solution: Reduce `batch_size` parameter in task classes (e.g., `Denoiser(batch_size=5)`).

**Issue: Gene names not recognized**
```
Warning: 1000+ genes not found in vocabulary
```
Solution: Ensure `adata.var_names` uses ENSEMBL IDs or HUGO symbols. Use `Preprocessor` to align gene names.

Sources: [README.md:346-450](), [tests/test_base.py]()

## Next Steps

After completing installation and basic setup:

1. **For detailed installation instructions** including troubleshooting and advanced configurations, see [Installation](#2.1)

2. **For hands-on tutorials** with real datasets and step-by-step examples, see [Quick Start Guide](#2.2)

3. **For understanding the model architecture**, explore [Core Model Architecture](#3)

4. **For specific analysis tasks**, refer to the [Task System](#5) documentation

5. **For training or fine-tuning**, see [Training](#6) and [Fine-tuning Strategies](#6.3)

6. **For example Jupyter notebooks**, browse [Examples and Tutorials](#9)

7. **For complete API reference**, consult [API Reference](#12.1)

Sources: [README.md:55-93](), [docs/index.md:8-83]()

---
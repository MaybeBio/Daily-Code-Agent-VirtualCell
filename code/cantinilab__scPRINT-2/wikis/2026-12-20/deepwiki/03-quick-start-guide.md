# Quick Start Guide

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Makefile](Makefile)
- [README.md](README.md)
- [docs/index.md](docs/index.md)
- [docs/tokenizers.md](docs/tokenizers.md)
- [mkdocs.yml](mkdocs.yml)
- [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb](notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb](notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb](notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb](notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb](notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb](notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb](notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb)
- [scprint2/__init__.py](scprint2/__init__.py)
- [tests/test_base.py](tests/test_base.py)

</details>



## Purpose and Scope

This guide provides step-by-step instructions to help you run your first scPRINT-2 analysis. You will learn how to set up the environment, load a pretrained model, prepare your data, and execute basic inference tasks including denoising, embedding, and gene network inference. For detailed information about model architecture, see [Core Model Architecture](#3). For training your own models, see [Training](#6). For deployment in production environments, see [Deployment](#7).

---

## Overview of the Quick Start Workflow

The following diagram shows the typical workflow for getting started with scPRINT-2:

```mermaid
graph TB
    Setup["1. Environment Setup<br/>lamindb initialization<br/>ontology population"]
    Download["2. Download Model<br/>Hugging Face checkpoint<br/>v2-medium.ckpt"]
    LoadModel["3. Load Model<br/>scPRINT2.load_from_checkpoint()"]
    PrepData["4. Prepare Data<br/>Preprocessor<br/>organism_ontology_term_id"]
    ChooseTask{"5. Choose Task"}
    Denoise["Denoiser<br/>Expression enhancement"]
    Embed["Embedder<br/>Cell embeddings + classification"]
    GRN["GNInfer<br/>Gene network inference"]
    Results["6. Analyze Results<br/>.h5ad with predictions"]
    
    Setup --> Download
    Download --> LoadModel
    LoadModel --> PrepData
    PrepData --> ChooseTask
    ChooseTask --> Denoise
    ChooseTask --> Embed
    ChooseTask --> GRN
    Denoise --> Results
    Embed --> Results
    GRN --> Results
```

Sources: [README.md:1-314](), [tests/test_base.py:19-110]()

---

## Step 1: Environment Setup and Prerequisites

### Installation

First, create a virtual environment and install scPRINT-2:

```bash
# Create virtual environment using uv (recommended)
uv venv <env-name> --python 3.11
source <env-name>/bin/activate

# Install scPRINT-2
uv pip install scprint2

# Optional: Install with flash attention for GPU acceleration
# uv pip install scprint2[flash]
```

### Initialize LaminDB

scPRINT-2 requires lamindb for managing biological ontologies and gene vocabularies:

```bash
# Initialize lamindb with a storage location
lamin init --storage ./testdb --name test --modules bionty

# Connect to the database
lamin connect anonymous/testdb
```

**Important**: Choose your storage location carefully as it will store ontology data and can grow large.

### Populate Ontologies

scPRINT-2 uses biological ontologies to define cell types, organisms, diseases, and other metadata:

```python
from scdataloader.utils import populate_my_ontology, _adding_scbasecamp_genes

# Minimum setup for basic inference
populate_my_ontology(
    organisms=["NCBITaxon:10090", "NCBITaxon:9606"],  # Mouse and Human
    sex=["PATO:0000384", "PATO:0000383"],
    celltypes=None,
    ethnicities=None,
    assays=None,
    tissues=None,
    diseases=None,
    dev_stages=None,
)

# Add genes required by scPRINT-2
_adding_scbasecamp_genes()
```

Sources: [README.md:121-174](), [tests/test_base.py:21-32]()

---

## Step 2: Download a Pretrained Model

Download a model checkpoint from Hugging Face. The `v2-medium` model is recommended for most use cases:

```bash
# Using Hugging Face Hub CLI
hf download jkobject/scPRINT v2-medium.ckpt --local-dir .
```

Available model sizes:
- `18hebyht-final-small.ckpt` - 90M parameters (faster, lower memory)
- `v2-medium.ckpt` - ~500M parameters (recommended)
- `v2-large.ckpt` - ~1B parameters (best performance, requires more resources)

Sources: [README.md:216-222]()

---

## Step 3: Load the Model

### Using Python API

```python
from scprint2 import scPRINT2
import torch

# Set precision for faster computation
torch.set_float32_matmul_precision("medium")

# Load model from checkpoint
model = scPRINT2.load_from_checkpoint(
    'v2-medium.ckpt',
    precpt_gene_emb=None,  # Embeddings stored in checkpoint
    gene_pos_file=None,    # Positions stored in checkpoint
)

# Move to GPU if available
model = model.to("cuda" if torch.cuda.is_available() else "cpu")
```

The model is automatically configured with the correct architecture, gene embeddings, and positional encodings from the checkpoint.

Sources: [tests/test_base.py:47-54](), [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:158-162]()

---

## Step 4: Prepare Your Data

### Data Requirements

Your AnnData object must contain:
- Raw count matrix in `.X`
- `organism_ontology_term_id` in `.obs` (e.g., "NCBITaxon:9606" for human)
- Gene identifiers in `.var_names` or `.var.index` as ENSEMBL IDs or gene symbols

### Preprocessing Pipeline

```python
import scanpy as sc
from scdataloader import Preprocessor

# Load your data
adata = sc.read_h5ad("my_data.h5ad")

# Add organism annotation if missing
adata.obs["organism_ontology_term_id"] = "NCBITaxon:9606"  # Human

# Create preprocessor
preprocessor = Preprocessor(
    force_preprocess=True,
    skip_validate=True,
    do_postp=False,  # Set to True if using metacell mode
)

# Preprocess the data
adata = preprocessor(adata)
```

The `Preprocessor` performs:
- Gene name standardization and alignment to scPRINT-2 vocabulary
- Quality control filtering (removes outliers, low-quality cells)
- Addition of missing genes from the model's vocabulary
- Normalization and optional PCA computation

Sources: [tests/test_base.py:42-46](), [README.md:361-370]()

---

## Step 5: Running Basic Tasks

The following diagram shows how tasks interact with the model:

```mermaid
graph LR
    subgraph Input
        AnnData["AnnData<br/>preprocessed data"]
    end
    
    subgraph "scPRINT2 Model"
        Model["scPRINT2<br/>transformer model"]
    end
    
    subgraph Tasks
        Denoiser["Denoiser<br/>downsample_expr=0.7<br/>predict_depth_mult=10"]
        Embedder["Embedder<br/>doclass=True<br/>pred_embedding list"]
        GNInfer["GNInfer<br/>layer=[0,1]<br/>filtration method"]
    end
    
    subgraph Output
        DenoisedAnnData["AnnData with<br/>scprint_mu/theta/pi<br/>layers"]
        EmbedAnnData["AnnData with<br/>scprint_emb_*<br/>obsm + predictions"]
        GRNAnnData["AnnData with<br/>GRN in varp"]
    end
    
    AnnData --> Denoiser
    AnnData --> Embedder
    AnnData --> GNInfer
    
    Denoiser --> Model
    Embedder --> Model
    GNInfer --> Model
    
    Model --> DenoisedAnnData
    Model --> EmbedAnnData
    Model --> GRNAnnData
```

Sources: [README.md:224-309](), [tests/test_base.py:55-109]()

### Task 1: Expression Denoising

Denoising increases the resolution of your scRNA-seq data by predicting the true expression levels from noisy measurements.

#### Python API

```python
from scprint2.tasks import Denoiser

# Create denoiser with configuration
denoiser = Denoiser(
    batch_size=20,
    max_len=5000,           # Maximum genes per forward pass
    max_cells=10_000,       # Maximum cells to process
    num_workers=8,
    downsample_expr=0.7,    # Artificially reduce 70% of counts for benchmarking
    predict_depth_mult=10,  # Predict 10x more depth
    additional_info=True,   # Return metrics
    use_knn=False,          # Set to True for metacell mode
)

# Run denoising
metrics, indices, adata_denoised = denoiser(model, adata)

# Check results
print(f"Correlation improvement: {metrics['reco2full'] - metrics['noisy2full']}")
```

The denoised expression is stored in `adata_denoised.layers['scprint_mu']` (mean parameter of ZINB distribution).

#### Command Line

```bash
scprint2 denoise \
    --adata my_human_anndata.h5ad \
    --ckpt_path v2-medium.ckpt \
    --species "NCBITaxon:9606" \
    --output_filename denoised.h5ad
```

Sources: [tests/test_base.py:55-68](), [README.md:257-261](), [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:303-314]()

### Task 2: Cell Embedding and Classification

Generate low-dimensional embeddings and predict cell metadata including cell type, disease, tissue, and more.

#### Python API

```python
from scprint2.tasks import Embedder

# Create embedder
embedder = Embedder(
    batch_size=20,
    num_workers=8,
    how="random expr",      # Sampling strategy
    max_len=5000,
    doclass=True,           # Enable classification
    pred_embedding=[        # Classes to predict
        "cell_type_ontology_term_id",
        "disease_ontology_term_id",
        "sex_ontology_term_id",
        "assay_ontology_term_id",
    ],
    doplot=True,            # Generate UMAP plots
    keep_all_labels_pred=False,
    use_knn=False,
)

# Run embedding and classification
adata_emb, metrics = embedder(model, adata)

# Access results
# Embeddings at multiple resolutions
# adata_emb.obsm['scprint_emb_256']  # High-dimensional
# adata_emb.obsm['scprint_emb_64']   # Medium
# adata_emb.obsm['scprint_emb_8']    # Low-dimensional

# Predictions with confidence scores
# adata_emb.obs['pred_cell_type_ontology_term_id']  # Top prediction
# adata_emb.obs['pred_cell_type_ontology_term_id_2']  # Second best
# adata_emb.obs['pred_cell_type_ontology_term_id_3']  # Third best
```

#### Command Line

```bash
scprint2 embed \
    --adata my_human_anndata.h5ad \
    --ckpt_path v2-medium.ckpt \
    --species "NCBITaxon:9606" \
    --output_filename embedded.h5ad
```

Sources: [tests/test_base.py:71-94](), [README.md:263-268]()

### Task 3: Gene Regulatory Network Inference

Infer gene regulatory networks from attention patterns within the model.

#### Python API

```python
from scprint2.tasks import GNInfer

# Create GRN inferrer
grn_inferer = GNInfer(
    layer=[0, 1],           # Extract attention from layers 0 and 1
    batch_size=20,
    how="most var within",  # Cell selection strategy
    preprocess="softmax",   # Attention preprocessing: softmax/sinkhorn/none
    head_agg="mean_full",   # How to aggregate attention heads
    filtration="none",      # Edge filtering: none/thresh/top-k/tmfg
    num_genes=1000,         # Number of genes to include
    max_cells=100,
    use_knn=False,
)

# Run GRN inference
adata_grn = grn_inferer(model, adata)

# Access results
# adata_grn.varp['GRN']  # Gene-gene adjacency matrix
```

#### Command Line

```bash
scprint2 gninfer \
    --adata my_human_anndata.h5ad \
    --ckpt_path v2-medium.ckpt \
    --species "NCBITaxon:9606" \
    --cell_type 'T cell' \
    --output_filename grn.h5ad
```

Sources: [tests/test_base.py:96-109](), [README.md:270-274]()

---

## Common Parameter Configurations

The following table summarizes key parameters for each task:

| Task | Key Parameters | Typical Values | Purpose |
|------|----------------|----------------|---------|
| **Denoiser** | `downsample_expr` | 0.1 - 0.9 | Artificial downsampling for benchmarking |
| | `predict_depth_mult` | 1 - 10 | Depth multiplication factor |
| | `max_len` | 1000 - 8000 | Max genes per forward pass |
| **Embedder** | `how` | "random expr", "most var", "most expr" | Gene sampling strategy |
| | `pred_embedding` | List of ontology IDs | Metadata classes to predict |
| | `doclass` | True/False | Enable classification |
| **GNInfer** | `layer` | [0, 1], [0] | Transformer layers for attention |
| | `preprocess` | "softmax", "sinkhorn", "none" | Attention preprocessing |
| | `head_agg` | "mean_full", "max", "mean" | Attention head aggregation |
| | `filtration` | "none", "thresh", "top-k", "tmfg" | Edge filtering method |

Sources: [README.md:224-309](), [scprint2/tasks/denoise.py](), [scprint2/tasks/cell_emb.py](), [scprint2/tasks/grn_inference.py]()

---

## Complete Example Workflow

Here's a complete Python script combining all steps:

```python
import scanpy as sc
import torch
from scprint2 import scPRINT2
from scdataloader import Preprocessor
from scprint2.tasks import Denoiser, Embedder, GNInfer

# Setup
torch.set_float32_matmul_precision("medium")

# Load model
model = scPRINT2.load_from_checkpoint(
    'v2-medium.ckpt',
    precpt_gene_emb=None,
)
model = model.to("cuda")

# Load and preprocess data
adata = sc.read_h5ad("my_data.h5ad")
adata.obs["organism_ontology_term_id"] = "NCBITaxon:9606"

preprocessor = Preprocessor(force_preprocess=True, skip_validate=True)
adata = preprocessor(adata)

# Task 1: Denoise
denoiser = Denoiser(batch_size=20, max_len=5000, downsample_expr=0.7)
metrics, _, adata_denoised = denoiser(model, adata)
adata_denoised.write("denoised.h5ad")

# Task 2: Embed and classify
embedder = Embedder(
    batch_size=20,
    max_len=5000,
    doclass=True,
    pred_embedding=["cell_type_ontology_term_id"],
)
adata_emb, _ = embedder(model, adata)
adata_emb.write("embedded.h5ad")

# Task 3: Infer GRN
grn_inferer = GNInfer(layer=[0, 1], num_genes=500)
adata_grn = grn_inferer(model, adata)
adata_grn.write("grn.h5ad")
```

Sources: [tests/test_base.py:19-200]()

---

## Task Execution Flow Diagram

This diagram shows the internal flow when executing a task:

```mermaid
graph TB
    AnnData["Input AnnData<br/>with organism_ontology_term_id"]
    
    subgraph "Task Initialization"
        TaskClass["Task Class<br/>Denoiser/Embedder/GNInfer"]
        Config["Configuration<br/>batch_size, max_len, etc."]
    end
    
    subgraph "Data Preparation"
        SimpleAnnDataset["SimpleAnnDataset<br/>Gene sampling"]
        Collator["Collator<br/>Batching + padding"]
        DataLoader["DataLoader<br/>num_workers threads"]
    end
    
    subgraph "Model Forward Pass"
        Encoder["Encoders<br/>gene_encoder<br/>expr_encoder"]
        Transformer["Transformer Layers<br/>attention computation"]
        Decoder["Decoders<br/>expr_decoder<br/>cls_decoder"]
    end
    
    subgraph "Post-Processing"
        TaskSpecific["Task-specific logic<br/>ZINB params / embeddings / attention"]
        Aggregate["Aggregate batches"]
    end
    
    OutputAnnData["Output AnnData<br/>with predictions"]
    
    AnnData --> TaskClass
    Config --> TaskClass
    TaskClass --> SimpleAnnDataset
    SimpleAnnDataset --> Collator
    Collator --> DataLoader
    
    DataLoader --> Encoder
    Encoder --> Transformer
    Transformer --> Decoder
    
    Decoder --> TaskSpecific
    TaskSpecific --> Aggregate
    Aggregate --> OutputAnnData
```

Sources: [scprint2/tasks/denoise.py:80-200](), [scprint2/tasks/cell_emb.py:100-300](), [scprint2/tasks/grn_inference.py:50-200]()

---

## Troubleshooting Common Issues

### Issue: "organism_ontology_term_id not found"

**Solution**: Ensure your AnnData has the required organism annotation:
```python
adata.obs["organism_ontology_term_id"] = "NCBITaxon:9606"  # Human
```

### Issue: Gene names not recognized

**Solution**: The `Preprocessor` automatically handles gene name standardization, but ensure your gene names are either ENSEMBL IDs or official gene symbols. Check `adata.uns['unseen_genes']` after preprocessing to see which genes were added.

### Issue: Out of memory errors

**Solution**: Reduce `batch_size` and `max_len` parameters:
```python
denoiser = Denoiser(batch_size=10, max_len=2000)
```

### Issue: Model checkpoint not found

**Solution**: Verify the checkpoint path exists and use absolute paths if needed. Gene embeddings are stored in the checkpoint, so `precpt_gene_emb=None` is correct.

Sources: [README.md:361-370](), [README.md:473-489]()

---

## Next Steps

After completing this quick start:

- **Explore advanced tasks**: See [Task System](#5) for imputation, generation, and fine-tuning capabilities
- **Understand the architecture**: Read [Core Model Architecture](#3) to learn how scPRINT-2 works internally
- **Work with new species**: See [Cross-Species Analysis](#5.7) for adding organisms not in the training set
- **Fine-tune for your data**: Check [Fine-tuning Strategies](#6.3) for customizing scPRINT-2
- **Review example notebooks**: Browse [Examples and Tutorials](#9) for real-world use cases

### Example Notebooks to Try

The repository includes several Jupyter notebooks demonstrating advanced usage:
- Denoising tutorial: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb]()
- Cross-species embedding: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb]()
- Gene network inference: [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb]()
- Xenium spatial data: [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb]()

Sources: [README.md:287-311](), [mkdocs.yml:1-37]()

---

## Command-Line Interface Reference

For users preferring CLI over Python, scPRINT-2 provides the `scprint2` command with subcommands for each task:

```bash
# General syntax
scprint2 <command> [options]

# Available commands
scprint2 fit       # Train model from scratch
scprint2 train     # Alias for fit
scprint2 predict   # Generic prediction
scprint2 test      # Evaluate model
scprint2 denoise   # Expression denoising
scprint2 embed     # Cell embedding + classification
scprint2 gninfer   # Gene network inference
scprint2 impute    # Missing value imputation
scprint2 generate  # Expression generation
scprint2 gene_emb  # Gene embedding extraction
scprint2 finetune  # Fine-tune on custom data

# Get help for any command
scprint2 --help
scprint2 denoise --help
```

Each command accepts dataset paths, checkpoint paths, and task-specific parameters. See [Command-Line Interface](#7.1) for complete documentation.

Sources: [README.md:249-286](), [scprint2/cli.py]()

---
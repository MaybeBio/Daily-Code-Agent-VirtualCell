# Cell Embedding and Classification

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

This document describes the **Embedder** task in scPRINT-2, which generates low-dimensional cell embeddings and performs multi-class ontology-based classification. The Embedder extracts learned representations from the scPRINT2 transformer model and optionally predicts cell annotations across nine biological ontology categories. This task is fundamental for downstream analysis including cell type identification, batch correction, and visualization.

For gene-level embeddings, see [Generative Modeling](#5.6). For gene regulatory networks, see [Gene Regulatory Network Inference](#5.3).

**Sources:** [README.md:23-31](), [README.md:295-300]()

## Overview

The Embedder task serves two primary functions:

1. **Cell Embedding Generation**: Extracts multi-scale vector representations (256, 64, 32, 8 dimensions) from the transformer's hidden states, capturing cellular identity at different levels of granularity
2. **Ontology-Based Classification**: Predicts cell annotations across nine biological categories with confidence scores and hierarchical ontology awareness

The task processes AnnData objects through the trained scPRINT2 model, outputting enriched AnnData with embeddings stored in `.obsm` and predictions stored in `.obs`.

**Sources:** [README.md:23-31](), [tests/test_base.py:71-94]()

## System Architecture

```mermaid
graph TB
    Input["AnnData Input<br/>Raw counts + metadata"]
    
    Embedder["Embedder Task<br/>scprint2.tasks.Embedder"]
    
    subgraph "Configuration"
        Params["Parameters<br/>• batch_size<br/>• max_len<br/>• how (sampling)<br/>• doclass<br/>• pred_embedding<br/>• use_knn"]
    end
    
    subgraph "Model Processing"
        Model["scPRINT2 Model<br/>Forward Pass"]
        Hidden["Transformer<br/>Hidden States"]
        Pool["Pooling Layer<br/>CLS/Mean"]
    end
    
    subgraph "Embedding Generation"
        Multi["Multi-Scale<br/>Projection"]
        Emb256["256-dim"]
        Emb64["64-dim"]
        Emb32["32-dim"]
        Emb8["8-dim"]
    end
    
    subgraph "Classification"
        Decoders["Label Decoders<br/>9 classifiers"]
        Hier["Hierarchical<br/>Constraints"]
        TopK["Top-3 Selection"]
    end
    
    Output["AnnData Output<br/>.obsm['scprint_emb_*']<br/>.obs['pred_*']"]
    
    Input --> Embedder
    Params --> Embedder
    Embedder --> Model
    Model --> Hidden
    Hidden --> Pool
    
    Pool --> Multi
    Multi --> Emb256
    Multi --> Emb64
    Multi --> Emb32
    Multi --> Emb8
    
    Pool --> Decoders
    Decoders --> Hier
    Hier --> TopK
    
    Emb256 --> Output
    Emb64 --> Output
    Emb32 --> Output
    Emb8 --> Output
    TopK --> Output
```

**Sources:** [tests/test_base.py:71-94](), [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:230-250]()

## Embedder Task Interface

The `Embedder` class provides the main interface for cell embedding and classification:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `batch_size` | int | 64 | Number of cells processed per batch |
| `num_workers` | int | 4 | DataLoader worker threads |
| `how` | str | "random expr" | Gene sampling strategy: "random expr", "most var", "most expr" |
| `max_len` | int | 1000 | Maximum number of genes per cell |
| `max_cells` | int | None | Maximum cells to process (None = all) |
| `doclass` | bool | True | Enable classification predictions |
| `pred_embedding` | list | All 9 classes | Specific ontology classes to predict |
| `doplot` | bool | False | Generate UMAP and confusion matrices |
| `keep_all_labels_pred` | bool | False | Keep all prediction probabilities (not just top-3) |
| `use_knn` | bool | False | Use KNN smoothing for metacell models |

**Basic Usage:**

```python
from scprint2.tasks import Embedder

embedder = Embedder(
    batch_size=20,
    max_len=1000,
    doclass=True,
    pred_embedding=[
        "cell_type_ontology_term_id",
        "disease_ontology_term_id",
        "sex_ontology_term_id"
    ]
)

adata_embedded, metrics = embedder(model, adata)
```

**Sources:** [tests/test_base.py:71-87](), [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:230-250]()

## Cell Embedding Generation

```mermaid
graph LR
    subgraph "Input Processing"
        Cells["Cell Expression<br/>Profiles"]
        Sample["Gene Sampling<br/>(how='random expr')"]
        Batch["Batching<br/>(batch_size)"]
    end
    
    subgraph "Model Forward Pass"
        Encode["Gene + Expression<br/>Encoders"]
        Transform["Transformer<br/>Layers"]
        CLS["CLS Token<br/>Representation"]
    end
    
    subgraph "Multi-Scale Projection"
        Base["Base Embedding<br/>(d_model dim)"]
        Proj256["Linear<br/>→ 256-dim"]
        Proj64["Linear<br/>→ 64-dim"]
        Proj32["Linear<br/>→ 32-dim"]
        Proj8["Linear<br/>→ 8-dim"]
    end
    
    subgraph "Output Storage"
        Emb256["scprint_emb_256"]
        Emb64["scprint_emb_64"]
        Emb32["scprint_emb_32"]
        Emb8["scprint_emb_8"]
        Default["scprint_emb<br/>(default: 64-dim)"]
    end
    
    Cells --> Sample
    Sample --> Batch
    Batch --> Encode
    Encode --> Transform
    Transform --> CLS
    
    CLS --> Base
    Base --> Proj256
    Base --> Proj64
    Base --> Proj32
    Base --> Proj8
    
    Proj256 --> Emb256
    Proj64 --> Emb64
    Proj64 --> Default
    Proj32 --> Emb32
    Proj8 --> Emb8
```

### Embedding Scales

The multi-scale embeddings capture cellular identity at different granularities:

- **256-dim**: Highest resolution, preserves maximum biological detail
- **64-dim**: Standard resolution for most analyses (UMAP, clustering)
- **32-dim**: Reduced dimensionality for lightweight applications
- **8-dim**: Compact representation for large-scale comparisons

The default embedding (`scprint_emb`) uses 64 dimensions, balancing information content with computational efficiency.

### Gene Sampling Strategies

The `how` parameter controls which genes are selected for embedding generation:

| Strategy | Description | Use Case |
|----------|-------------|----------|
| `"random expr"` | Random weighted by expression | General-purpose, reduces sampling bias |
| `"most expr"` | Top expressed genes | Focus on highly active pathways |
| `"most var"` | Most variable genes | Emphasize cell-type differences |

**Sources:** [tests/test_base.py:74](), [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:235]()

## Classification System

```mermaid
graph TB
    subgraph "Classification Pipeline"
        Emb["Cell Embedding<br/>from CLS token"]
        
        subgraph "Label Decoders"
            Dec1["cell_type_ontology_term_id<br/>classifier"]
            Dec2["tissue_ontology_term_id<br/>classifier"]
            Dec3["disease_ontology_term_id<br/>classifier"]
            Dec4["assay_ontology_term_id<br/>classifier"]
            Dec5["ethnicity_ontology_term_id<br/>classifier"]
            Dec6["sex_ontology_term_id<br/>classifier"]
            Dec7["organism_ontology_term_id<br/>classifier"]
            Dec8["age_group<br/>classifier"]
            Dec9["cell_culture<br/>classifier"]
        end
        
        Emb --> Dec1
        Emb --> Dec2
        Emb --> Dec3
        Emb --> Dec4
        Emb --> Dec5
        Emb --> Dec6
        Emb --> Dec7
        Emb --> Dec8
        Emb --> Dec9
        
        subgraph "Post-Processing"
            Hier["Hierarchical<br/>Ontology Filtering"]
            Softmax["Softmax<br/>Probabilities"]
            TopK["Select Top-3<br/>Predictions"]
        end
        
        Dec1 --> Hier
        Dec2 --> Hier
        Dec3 --> Hier
        Dec4 --> Hier
        Dec5 --> Hier
        Dec6 --> Hier
        Dec7 --> Hier
        Dec8 --> Softmax
        Dec9 --> Softmax
        
        Hier --> TopK
        Softmax --> TopK
        
        subgraph "Output"
            Pred["pred_*_ontology_term_id"]
            Conv["conv_pred_*<br/>(top-3 with scores)"]
        end
        
        TopK --> Pred
        TopK --> Conv
    end
```

### Ontology Classes

The Embedder predicts across nine biological annotation categories:

| Ontology Class | Description | Example Values |
|----------------|-------------|----------------|
| `cell_type_ontology_term_id` | Cell type (Cell Ontology) | CL:0000236 (B cell) |
| `tissue_ontology_term_id` | Tissue/organ (UBERON) | UBERON:0002048 (lung) |
| `disease_ontology_term_id` | Disease state (MONDO) | MONDO:0004979 (asthma) |
| `assay_ontology_term_id` | Sequencing protocol (EFO) | EFO:0009922 (10x 3' v3) |
| `self_reported_ethnicity_ontology_term_id` | Ethnicity (HANCESTRO) | HANCESTRO:0005 (European) |
| `sex_ontology_term_id` | Biological sex (PATO) | PATO:0000383 (female) |
| `organism_ontology_term_id` | Species (NCBI Taxonomy) | NCBITaxon:9606 (human) |
| `age_group` | Developmental stage | adult, fetal, pediatric |
| `cell_culture` | Culture condition | in vivo, in vitro |

### Hierarchical Filtering

For ontology-based classes (cell type, tissue, disease), predictions respect ontology hierarchies. If a parent term has low probability, child terms are filtered out, ensuring biological consistency.

**Sources:** [README.md:26-31](), [tests/test_base.py:79-82]()

## Output Format

### Embedding Storage in AnnData.obsm

```python
adata.obsm['scprint_emb']           # Default 64-dim embedding
adata.obsm['scprint_emb_256']       # 256-dim embedding
adata.obsm['scprint_emb_64']        # 64-dim embedding
adata.obsm['scprint_emb_32']        # 32-dim embedding
adata.obsm['scprint_emb_8']         # 8-dim embedding

# Per-class embeddings (if pred_embedding specified)
adata.obsm['scprint_emb_cell_type_ontology_term_id']
adata.obsm['scprint_emb_disease_ontology_term_id']
```

### Prediction Storage in AnnData.obs

```python
# Top prediction (highest probability)
adata.obs['pred_cell_type_ontology_term_id']
adata.obs['pred_disease_ontology_term_id']
adata.obs['pred_sex_ontology_term_id']
# ... etc for all 9 classes

# Top-3 predictions with confidence scores
adata.obs['conv_pred_cell_type_ontology_term_id']
# Format: "CL:0000001 (0.85), CL:0000002 (0.10), CL:0000003 (0.03)"
```

### Evaluation Metrics

The `embedder()` call returns metrics for classification performance:

```python
adata_embedded, metrics = embedder(model, adata)

print(metrics)
# {
#     'cell_type_accuracy': 0.87,
#     'disease_accuracy': 0.92,
#     'sex_accuracy': 0.99,
#     ...
# }
```

**Sources:** [tests/test_base.py:87-94]()

## Usage Patterns

### Basic Embedding Generation

```python
from scprint2 import scPRINT2
from scprint2.tasks import Embedder
from scdataloader import Preprocessor

# Load and preprocess data
preprocessor = Preprocessor(do_postp=True)
adata = preprocessor(adata)

# Load model
model = scPRINT2.load_from_checkpoint("model.ckpt")

# Generate embeddings only (no classification)
embedder = Embedder(
    batch_size=64,
    max_len=1000,
    doclass=False
)
adata_emb, _ = embedder(model, adata)

# Use for UMAP
import scanpy as sc
sc.pp.neighbors(adata_emb, use_rep='scprint_emb')
sc.tl.umap(adata_emb)
```

### Classification with Specific Classes

```python
# Predict only specific ontology classes
embedder = Embedder(
    doclass=True,
    pred_embedding=[
        "cell_type_ontology_term_id",
        "disease_ontology_term_id",
        "sex_ontology_term_id"
    ],
    keep_all_labels_pred=False  # Only top-3
)
adata_emb, metrics = embedder(model, adata)

# Access predictions
print(adata_emb.obs['pred_cell_type_ontology_term_id'])
print(adata_emb.obs['conv_pred_cell_type_ontology_term_id'])
```

### High-Depth Smart-Seq2 Data

For Smart-Seq2 or other high-depth protocols with >5000 genes per cell:

```python
embedder = Embedder(
    batch_size=20,          # Smaller batches for memory
    max_len=5000,           # More genes per cell
    how="most var",         # Focus on variable genes
    doclass=True
)
adata_emb, metrics = embedder(model, adata)
```

### Batch Correction with Embeddings

```python
from scib_metrics.benchmark import Benchmarker, BatchCorrection

# Generate embeddings
embedder = Embedder(doclass=False)
adata_emb, _ = embedder(model, adata)

# Evaluate batch correction
bm = Benchmarker(
    adata_emb,
    batch_key='batch',
    label_key='cell_type',
    embedding_obsm_keys=['scprint_emb'],
    bio_conservation_metrics=BatchCorrection(),
)
results = bm.benchmark()
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:230-250](), [notebooks/scPRINT-2-repro-notebooks/cross-species-embedding.ipynb:54-87](), [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb:37-60]()

## Visualization and Evaluation

### Confusion Matrix Display

```python
from scprint2.tasks.cell_emb import display_confusion_matrix

# Generate predictions
adata_emb, metrics = embedder(model, adata)

# Display confusion matrix for cell type predictions
display_confusion_matrix(
    adata_emb,
    true_label='cell_type_ontology_term_id',
    pred_label='pred_cell_type_ontology_term_id'
)
```

### Classification Computation

```python
from scprint2.tasks.cell_emb import compute_classification

# Manually compute classification from embeddings
predictions = compute_classification(
    model=model,
    embeddings=adata_emb.obsm['scprint_emb'],
    class_names=["cell_type_ontology_term_id", "disease_ontology_term_id"]
)
```

### UMAP with Predictions

```python
embedder = Embedder(doclass=True, doplot=True)
adata_emb, metrics = embedder(model, adata)

# Automatically generates UMAP colored by:
# - True labels (if available)
# - Predicted labels
# - Prediction confidence
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:55](), [notebooks/scPRINT-2-repro-notebooks/cross-species-embedding.ipynb:56-63]()

## Performance Considerations

| Aspect | Recommendation | Notes |
|--------|----------------|-------|
| Batch Size | 64 for 10x, 20 for Smart-Seq2 | Memory vs. speed tradeoff |
| Max Length | 1000 for 10x, 4000+ for Smart-Seq2 | Based on genes per cell |
| Workers | 4-8 | CPU-bound preprocessing |
| Gene Sampling | "random expr" for general use | Reduces overrepresentation bias |
| KNN Smoothing | Only for metacell models | Requires `use_knn=True` and neighbors graph |

### Memory Usage

Approximate GPU memory for different configurations:

- 10,000 cells × 1000 genes × batch_size 64: ~8GB
- 10,000 cells × 4000 genes × batch_size 20: ~12GB
- 100,000 cells × 1000 genes × batch_size 64: ~8GB (memory reused across batches)

**Sources:** [tests/test_base.py:71-87](), [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:230-250]()

---
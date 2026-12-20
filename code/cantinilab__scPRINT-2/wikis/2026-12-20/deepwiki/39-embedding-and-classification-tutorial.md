# Embedding and Classification Tutorial

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [figures/nice_umap.ipynb](figures/nice_umap.ipynb)
- [figures/nice_umap_scprint_2.pdf](figures/nice_umap_scprint_2.pdf)
- [figures/niceumap.py](figures/niceumap.py)
- [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb](notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb](notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb](notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb](notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb](notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb](notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb](notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb)

</details>



## Purpose and Scope

This tutorial demonstrates how to use scPRINT-2 to generate cell embeddings and predict cell type annotations from single-cell RNA-seq data. It covers the complete workflow from data loading through model inference to result visualization.

For information about the underlying `Embedder` task architecture, see [Cell Embedding and Classification](#5.2). For other analysis tasks like denoising, see [Denoising Tutorial](#9.1).

## Overview Workflow

The embedding and classification workflow follows these main steps:

```mermaid
graph TB
    LoadData["Load AnnData<br/>(scanpy.read)"]
    Preprocess["Preprocess<br/>(Preprocessor class)"]
    LoadModel["Load Model<br/>(scPRINT2.load_from_checkpoint)"]
    CreateTask["Create Embedder Task<br/>(Embedder class)"]
    RunInference["Run Inference<br/>(embedder(model, adata))"]
    Results["Results in AnnData<br/>(.obsm, .obs)"]
    Visualize["Visualize<br/>(UMAP, confusion matrices)"]
    
    LoadData --> Preprocess
    Preprocess --> LoadModel
    LoadModel --> CreateTask
    CreateTask --> RunInference
    RunInference --> Results
    Results --> Visualize
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:39-60](), [notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb:39-63]()

## Data Preparation

### Loading Expression Data

Data is loaded using scanpy's standard `sc.read()` function, supporting both local files and remote URLs:

[notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:86-94]()

The data must contain raw count matrices. For Smart-seq data with high gene counts (>10,000 genes), preprocessing automatically adjusts parameters.

### Preprocessing Pipeline

The `Preprocessor` class from scdataloader handles normalization, filtering, and quality control:

[notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:213-222]()

Key preprocessing parameters:
- **`force_preprocess=True`**: Always reprocess data
- **`skip_validate=True`**: Skip validation checks for speed
- **`do_postp=True`**: Enable post-processing including PCA for metacell mode

The preprocessor performs these operations:
1. Validates organism ontology IDs
2. Filters low-quality cells using QC metrics
3. Adds missing genes from the model vocabulary
4. Normalizes expression values
5. Computes PCA for downstream neighbor computation

**Preprocessing Output Structure:**

```mermaid
graph LR
    subgraph "Input AnnData"
        RawX["X: Raw counts"]
        RawObs["obs: Metadata"]
        RawVar["var: Gene info"]
    end
    
    subgraph "Preprocessor"
        Filter["Quality filtering"]
        Normalize["Normalization"]
        AddGenes["Add missing genes"]
        PCA["PCA computation"]
    end
    
    subgraph "Output AnnData"
        ProcX["X: Normalized"]
        ProcObs["obs: + QC metrics"]
        ProcVar["var: + gene stats"]
        Layers["layers: 'norm'"]
        ObsmPCA["obsm: 'X_pca'"]
    end
    
    RawX --> Filter
    Filter --> Normalize
    Normalize --> AddGenes
    AddGenes --> PCA
    PCA --> ProcX
    PCA --> Layers
    PCA --> ObsmPCA
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:213-222](), [scdataloader/Preprocessor]()

## Model Loading

### Loading Pretrained Checkpoints

Models are loaded using `scPRINT2.load_from_checkpoint()`:

[notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:238-244](), [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:261-263]()

Key checkpoint parameters:
- **`model_checkpoint_file`**: Path to `.ckpt` file
- **`precpt_gene_emb=None`**: Use checkpoint's gene embeddings
- **`gene_pos_file=None`**: Use checkpoint's positional encodings
- **`attention="normal"`**: Attention mechanism type
- **`transformer="normal"`**: Transformer architecture variant

After loading, move the model to GPU:

```python
model = model.to("cuda")
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:238-263](), [notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb:125-151]()

## Configuring the Embedder Task

### Basic Configuration

The `Embedder` task is initialized with parameters controlling inference behavior:

[notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:299-306]()

**Core Parameters:**

| Parameter | Type | Description | Default |
|-----------|------|-------------|---------|
| `batch_size` | int | Number of cells per batch | 16 |
| `num_workers` | int | DataLoader worker threads | 8 |
| `max_len` | int | Maximum genes per cell | 4000-8000 |
| `max_cells` | int | Maximum cells to process | 100,000 |
| `doclass` | bool | Enable classification | True |
| `pred_embedding` | list[str] | Ontology classes to predict | See below |

### Classification Targets

The `pred_embedding` parameter specifies which ontology classes to predict. scPRINT-2 supports 9 ontology classes:

[notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:299-306]()

Available classification targets:
1. `"cell_type_ontology_term_id"` - Cell type (most common)
2. `"tissue_ontology_term_id"` - Tissue type
3. `"disease_ontology_term_id"` - Disease state
4. `"age_group"` - Age category
5. `"assay_ontology_term_id"` - Assay type
6. `"self_reported_ethnicity_ontology_term_id"` - Ethnicity
7. `"sex_ontology_term_id"` - Biological sex
8. `"organism_ontology_term_id"` - Organism
9. `"cell_culture"` - Culture status

**Embedder Task Architecture:**

```mermaid
graph TB
    subgraph "Input Processing"
        AnnData["AnnData object"]
        Dataset["SimpleAnnDataset"]
        Collator["Collator"]
        DataLoader["DataLoader"]
    end
    
    subgraph "Model Inference"
        scPRINT2["scPRINT2 model"]
        Transformer["Transformer layers"]
        CLSToken["[CLS] token pooling"]
    end
    
    subgraph "Output Generation"
        Embeddings["Multi-scale embeddings<br/>(256, 64, 32, 8 dims)"]
        Classifications["Classification logits<br/>(9 ontology classes)"]
        TopK["Top-3 predictions<br/>per class"]
    end
    
    AnnData --> Dataset
    Dataset --> Collator
    Collator --> DataLoader
    DataLoader --> scPRINT2
    scPRINT2 --> Transformer
    Transformer --> CLSToken
    CLSToken --> Embeddings
    CLSToken --> Classifications
    Classifications --> TopK
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:299-306](), [scprint2/tasks/cell_emb.py]()

## Running Inference

### Execution

Execute the embedder by calling it with the model and preprocessed data:

[notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:323-325]()

The method returns three objects:
- **`adata_emb`**: AnnData with embeddings and classifications
- **`idx`**: Indices of processed cells
- **`nadata`**: Additional metadata (optional)

**Inference Process Flow:**

```mermaid
graph TB
    Start["embedder(model, adata)"]
    CreateDataset["Create SimpleAnnDataset<br/>with KNN neighbors"]
    CreateLoader["Create DataLoader<br/>with Collator"]
    BatchLoop["Iterate over batches"]
    Forward["model.forward_full()"]
    ExtractEmb["Extract embeddings from<br/>specified layers"]
    ExtractClass["Extract classification<br/>logits"]
    Aggregate["Aggregate results"]
    ReturnData["Return AnnData with<br/>results"]
    
    Start --> CreateDataset
    CreateDataset --> CreateLoader
    CreateLoader --> BatchLoop
    BatchLoop --> Forward
    Forward --> ExtractEmb
    Forward --> ExtractClass
    ExtractEmb --> Aggregate
    ExtractClass --> Aggregate
    Aggregate --> BatchLoop
    BatchLoop --> ReturnData
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:323-325](), [scprint2/tasks/cell_emb.py]()

## Understanding Output Structure

### Multi-Scale Embeddings

scPRINT-2 generates embeddings at four different dimensionalities stored in `.obsm`:

[notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:327-340]()

**Embedding Keys in `.obsm`:**

| Key | Dimensions | Use Case |
|-----|-----------|----------|
| `scprint_emb_cell_type_ontology_term_id` | 256 | Highest resolution, detailed clustering |
| `scprint_emb_cell_type_ontology_term_id_64` | 64 | Balanced resolution/speed |
| `scprint_emb_cell_type_ontology_term_id_32` | 32 | Faster computations |
| `scprint_emb_cell_type_ontology_term_id_8` | 8 | Lowest dimensional, quick visualization |

The 256-dimensional embedding is typically used for downstream analysis like UMAP visualization and clustering.

### Classification Predictions

Classification results are stored in `.obs` with two formats:

**1. Ontology IDs (raw predictions):**
[notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:327-340]()

Format: `pred_{ontology_class}` (e.g., `pred_cell_type_ontology_term_id`)

**2. Converted Names (human-readable):**

Format: `conv_pred_{ontology_class}` (e.g., `conv_pred_cell_type_ontology_term_id`)

Example output structure:
```
obs columns:
  - pred_cell_type_ontology_term_id: "CL:0000057|CL:0000127|CL:0000236"
  - conv_pred_cell_type_ontology_term_id: "fibroblast|astrocyte|B cell"
```

Each prediction contains the top 3 predictions separated by `|`, ordered by confidence.

**Output Data Structure:**

```mermaid
graph TB
    subgraph "AnnData.obsm - Embeddings"
        Emb256["scprint_emb_...: 256-dim"]
        Emb64["scprint_emb_..._64: 64-dim"]
        Emb32["scprint_emb_..._32: 32-dim"]
        Emb8["scprint_emb_..._8: 8-dim"]
    end
    
    subgraph "AnnData.obs - Classifications"
        PredID["pred_*_ontology_term_id<br/>(Ontology IDs, pipe-separated)"]
        ConvPred["conv_pred_*_ontology_term_id<br/>(Human names, pipe-separated)"]
    end
    
    subgraph "Example Values"
        ExID["CL:0000057|CL:0000127|CL:0000236"]
        ExName["fibroblast|astrocyte|B cell"]
    end
    
    PredID -.example.-> ExID
    ConvPred -.example.-> ExName
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:327-340](), [scprint2/tasks/cell_emb.py]()

## Analyzing Classification Results

### Extracting Top Predictions

Helper functions extract and parse classification results:

[notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb:18-26]()

**`get_top_labels()`** extracts the highest confidence prediction:
```python
# Returns first prediction from pipe-separated string
top_pred = get_top_labels(adata.obs['conv_pred_cell_type_ontology_term_id'])
```

**`find_coarser_labels()`** maps predictions to broader ontology categories:
```python
# Maps specific cell types to coarser categories
coarse_labels = find_coarser_labels(adata.obs['pred_cell_type_ontology_term_id'])
```

### Computing Accuracy Metrics

The `compute_classification()` function calculates classification accuracy:

[notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:44-75]()

This returns metrics including:
- Top-1 accuracy (exact match)
- Top-3 accuracy (true label in top 3)
- Per-class precision/recall

### Visualizing Confusion Matrices

Use `display_confusion_matrix()` to visualize classification performance:

[notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:44-75]()

**Sources:** [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb:18-26](), [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:44-75](), [scprint2/tasks/cell_emb.py]()

## Visualization with UMAP

### Computing UMAP Embeddings

Generate UMAP coordinates from scPRINT embeddings:

[figures/niceumap.py:32-36]()

The workflow:
1. Compute k-nearest neighbors on embeddings
2. Run Leiden clustering for cell type groups
3. Generate UMAP coordinates
4. Save results back to AnnData

### Full UMAP Pipeline

[figures/niceumap.py:1-45]()

**UMAP Generation Pipeline:**

```mermaid
graph TB
    LoadData["Load AnnData with<br/>embeddings (.obsm)"]
    Neighbors["sc.pp.neighbors()<br/>use_rep='scprint_emb_*'<br/>n_neighbors=15"]
    Leiden["sc.tl.leiden()<br/>resolution=1.0<br/>n_iterations=2"]
    UMAP["sc.tl.umap()<br/>min_dist=0.1<br/>spread=1.4"]
    Store["Store in<br/>.obsm['X_umap']"]
    Plot["Visualization<br/>(scanpy or datamapplot)"]
    
    LoadData --> Neighbors
    Neighbors --> Leiden
    Leiden --> UMAP
    UMAP --> Store
    Store --> Plot
```

**Recommended UMAP parameters:**
- `min_dist=0.1`: Minimum distance between points
- `spread=1.4`: Effective scale of embedded points
- `n_neighbors=15`: Local neighborhood size for manifold learning

**Sources:** [figures/niceumap.py:32-36](), [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:200-250]()

## Advanced Usage

### Gene-Level Embeddings

Extract embeddings for specific gene sets using `GeneEmbeddingExtractor`:

[notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb:185-202]()

Key parameters:
- **`genelist`**: List of gene IDs to extract embeddings for
- **`average=False`**: Return per-gene embeddings rather than averaged
- **`batch_size`**: Inference batch size

This is useful for:
- Analyzing gene regulatory programs
- Identifying cell-type-specific gene modules
- Gene set enrichment analysis

### Cross-Species Analysis

For analyzing data from species not in the training set:

[notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb:58-168]()

The workflow:
1. Load data from unknown species
2. Set `organism_ontology_term_id` appropriately
3. Run embedding/classification normally
4. Use `find_coarser_labels()` to map to broader categories

scPRINT-2 can generalize to unseen species through:
- Learned gene embeddings from protein sequences
- Species-agnostic architectural patterns
- Hierarchical ontology structure

**Cross-Species Workflow:**

```mermaid
graph TB
    UnknownData["Unknown species data<br/>(e.g., Solanum lycopersicum)"]
    SetOrganism["Set organism_ontology_term_id"]
    Preprocess["Preprocess with<br/>species gene vocabulary"]
    Embed["Generate embeddings<br/>(normal workflow)"]
    Classify["Run classification"]
    MapCoarse["find_coarser_labels()<br/>to broader categories"]
    Analyze["Analyze predictions<br/>at coarse level"]
    
    UnknownData --> SetOrganism
    SetOrganism --> Preprocess
    Preprocess --> Embed
    Embed --> Classify
    Classify --> MapCoarse
    MapCoarse --> Analyze
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb:58-168](), [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:1-500]()

## Complete Example Workflow

Here is a minimal complete example combining all steps:

```python
# 1. Load dependencies
import scanpy as sc
from scprint2 import scPRINT2
from scdataloader import Preprocessor
from scprint2.tasks import Embedder

# 2. Load and preprocess data
adata = sc.read("path/to/data.h5ad")
preprocessor = Preprocessor(
    force_preprocess=True,
    skip_validate=True,
    do_postp=True
)
adata = preprocessor(adata)

# 3. Load model
model = scPRINT2.load_from_checkpoint(
    "path/to/checkpoint.ckpt",
    precpt_gene_emb=None
)
model = model.to("cuda")

# 4. Create embedder task
embedder = Embedder(
    batch_size=16,
    num_workers=8,
    max_len=5000,
    doclass=True,
    pred_embedding=["cell_type_ontology_term_id"]
)

# 5. Run inference
adata_result, idx, _ = embedder(model, adata)

# 6. Generate UMAP
sc.pp.neighbors(adata_result, use_rep="scprint_emb_cell_type_ontology_term_id")
sc.tl.leiden(adata_result, resolution=1.0)
sc.tl.umap(adata_result, min_dist=0.1, spread=1.4)

# 7. Visualize
sc.pl.umap(adata_result, color="conv_pred_cell_type_ontology_term_id")
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:1-350](), [figures/niceumap.py:1-45]()

## Performance Considerations

### Batch Size and Memory

- **Small batches (8-16)**: Lower memory, slower inference
- **Large batches (32-64)**: Higher memory, faster inference
- Smart-seq data with 8000+ genes requires smaller batches

### Gene Count Limits

The `max_len` parameter controls how many genes are processed per cell:
- Standard datasets: 4000-5000 genes
- Smart-seq/high-depth: 8000 genes
- Lower values reduce memory and increase speed

### Cell Count Limits

The `max_cells` parameter caps total cells processed:
- Default: 100,000 cells
- Increase for larger datasets
- Process in batches if memory is limited

**Sources:** [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:299-306](), [notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb:100-116]()

## Troubleshooting

### Common Issues

**1. Memory errors during inference:**
- Reduce `batch_size` 
- Reduce `max_len`
- Process dataset in chunks

**2. Poor classification accuracy:**
- Check data quality (QC metrics)
- Verify organism annotation is correct
- Use coarser labels for unseen species
- Ensure sufficient gene coverage

**3. Preprocessing failures:**
- Verify ontology ID format: "NCBITaxon:XXXX"
- Check gene ID format (Ensembl vs symbols)
- Set `skip_validate=True` if ontology checks fail

**4. UMAP visualization issues:**
- Ensure embeddings were generated successfully
- Check embedding dimensionality matches `use_rep`
- Adjust `n_neighbors` parameter (typically 10-30)

**Sources:** [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:1-350](), [scdataloader/Preprocessor]()

---
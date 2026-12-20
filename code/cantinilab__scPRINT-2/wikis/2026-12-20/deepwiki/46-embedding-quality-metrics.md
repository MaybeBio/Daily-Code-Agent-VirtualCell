# Embedding Quality Metrics

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [figures/nice_umap.ipynb](figures/nice_umap.ipynb)
- [figures/nice_umap_scprint_2.pdf](figures/nice_umap_scprint_2.pdf)
- [figures/niceumap.py](figures/niceumap.py)
- [notebooks/additional/add_geneRNIB.ipynb](notebooks/additional/add_geneRNIB.ipynb)

</details>



## Purpose and Scope

This document describes the evaluation metrics used to assess the quality of cell embeddings produced by scPRINT-2. It covers UMAP visualization, clustering analysis, and classification accuracy measurements. For information about gene regulatory network evaluation, see [Gene Network Benchmarks](#10.1). For batch correction assessment, see [Batch Correction Metrics](#10.3). For details on how embeddings are generated, see [Cell Embedding and Classification](#5.2).

## Overview

The `Embedder` task produces multi-scale cell representations that can be evaluated through three complementary approaches: visualization quality, clustering coherence, and classification accuracy. These metrics collectively assess whether the learned embeddings capture meaningful biological structure.

```mermaid
graph TB
    Model["scPRINT2 Model<br/>(Transformer)"]
    Embedder["Embedder Task<br/>doclass: True"]
    
    subgraph "Embedding Outputs"
        Emb256["scprint_emb_* (256d)"]
        Emb64["scprint_emb_* (64d)"]
        Emb32["scprint_emb_* (32d)"]
        Emb8["scprint_emb_* (8d)"]
    end
    
    subgraph "Classification Outputs"
        PredCT["pred_cell_type_ontology_term_id"]
        PredTissue["pred_tissue_ontology_term_id"]
        PredDisease["pred_disease_ontology_term_id"]
        PredOther["pred_age_group, pred_sex, etc."]
    end
    
    subgraph "Quality Metrics"
        UMAP["UMAP Visualization<br/>X_umap in .obsm"]
        Clustering["Leiden Clustering<br/>leiden_* in .obs"]
        Accuracy["Classification Accuracy<br/>Top-k predictions"]
    end
    
    Model --> Embedder
    Embedder --> Emb256
    Embedder --> Emb64
    Embedder --> Emb32
    Embedder --> Emb8
    Embedder --> PredCT
    Embedder --> PredTissue
    Embedder --> PredDisease
    Embedder --> PredOther
    
    Emb256 --> UMAP
    Emb256 --> Clustering
    PredCT --> Accuracy
    PredTissue --> Accuracy
    PredDisease --> Accuracy
    PredOther --> Accuracy
```

Sources: Diagram 1 from high-level architecture, Diagram 4 from task-specific applications

## Embedding Storage Format

Embeddings are stored in the AnnData `.obsm` attribute with systematic naming. The primary embedding used for most downstream analysis is `scprint_emb_cell_type_ontology_term_id`, which represents the 256-dimensional embedding space optimized for cell type classification.

| Layer Name | Dimensionality | Purpose |
|------------|---------------|---------|
| `scprint_emb_cell_type_ontology_term_id` | 256 | Primary embedding for visualization and clustering |
| `scprint_emb_64` | 64 | Intermediate representation |
| `scprint_emb_32` | 32 | Compressed representation |
| `scprint_emb_8` | 8 | Highly compressed for rapid comparison |

Sources: [figures/nice_umap.ipynb:1-112]()

## UMAP Visualization

UMAP (Uniform Manifold Approximation and Projection) provides a 2D visualization of the high-dimensional embedding space. The quality of this visualization indicates how well the model has learned to separate different cell types and states.

### Implementation

The standard workflow uses `scanpy` to compute neighbors on the embedding space and then project to 2D:

```mermaid
graph LR
    Embeddings["Cell Embeddings<br/>scprint_emb_cell_type_ontology_term_id"]
    Neighbors["Neighbor Graph<br/>sc.pp.neighbors()"]
    UMAP["UMAP Projection<br/>sc.tl.umap()"]
    Viz["2D Coordinates<br/>X_umap in .obsm"]
    
    Embeddings --> Neighbors
    Neighbors --> UMAP
    UMAP --> Viz
```

The key parameters used in the reference implementation are:

- `use_rep="scprint_emb_cell_type_ontology_term_id"` - specifies which embedding to use
- `n_neighbors=15` - controls local neighborhood size
- `min_dist=0.1` - minimum distance between points in low-dimensional space
- `spread=1.4` - effective scale of embedded points

Sources: [figures/niceumap.py:32-36]()

### Evaluation Criteria

Visual inspection of UMAP plots assesses:

1. **Separation**: Distinct cell types should form separate clusters
2. **Continuity**: Related cell states should form continuous trajectories
3. **Density**: Similar cells should group together without excessive spread
4. **Structure**: Biological hierarchies (e.g., differentiation paths) should be preserved

Sources: [figures/nice_umap.ipynb:64-186]()

## Clustering Metrics

Clustering analysis quantitatively assesses how well embeddings group similar cells. The Leiden algorithm is used to identify communities in the neighborhood graph.

### Leiden Clustering

```mermaid
graph TB
    NeighborGraph["Neighbor Graph<br/>from embeddings"]
    Leiden["Leiden Algorithm<br/>sc.tl.leiden()"]
    
    subgraph "Resolution Sweeps"
        R05["leiden_0.5<br/>(coarse clusters)"]
        R10["leiden_1.0<br/>(standard)"]
        R20["leiden_2.0<br/>(fine clusters)"]
    end
    
    Metrics["Clustering Metrics<br/>- ARI vs ground truth<br/>- Silhouette score<br/>- Cluster purity"]
    
    NeighborGraph --> Leiden
    Leiden --> R05
    Leiden --> R10
    Leiden --> R20
    R05 --> Metrics
    R10 --> Metrics
    R20 --> Metrics
```

Sources: [figures/niceumap.py:33-35]()

### Key Parameters

The reference implementation uses:
- `resolution=1.0` - controls granularity of clusters
- `flavor="igraph"` - algorithm implementation
- `n_iterations=2` - number of refinement iterations
- `key_added="leiden_1.0"` - storage key in `.obs`

Multiple resolutions can be tested to find the optimal clustering granularity for a given dataset. Lower resolutions produce fewer, larger clusters; higher resolutions produce more, smaller clusters.

### Quality Metrics

Clustering quality is assessed through:

1. **Adjusted Rand Index (ARI)**: Measures agreement with known cell type labels
2. **Silhouette Score**: Measures how well-separated clusters are
3. **Purity**: Fraction of cells in each cluster belonging to dominant cell type
4. **Stability**: Consistency across different resolution parameters

Sources: [figures/niceumap.py:33-35]()

## Classification Accuracy

The `Embedder` task simultaneously produces predictions for nine ontology classes. Classification accuracy directly measures the model's ability to identify cell characteristics.

### Multi-Label Classification Structure

```mermaid
graph TB
    Embeddings["Cell Embeddings"]
    ClassHead["Classification Heads<br/>(9 parallel classifiers)"]
    
    subgraph "Ontology Predictions"
        CT["cell_type_ontology_term_id<br/>Top-3 predictions"]
        Tissue["tissue_ontology_term_id<br/>Top-3 predictions"]
        Disease["disease_ontology_term_id<br/>Top-3 predictions"]
        Age["age_group<br/>Top-3 predictions"]
        Assay["assay_ontology_term_id<br/>Top-3 predictions"]
        Ethnicity["ethnicity_ontology_term_id<br/>Top-3 predictions"]
        Sex["sex_ontology_term_id<br/>Top-3 predictions"]
        Organism["organism_ontology_term_id<br/>Top-3 predictions"]
        Culture["cell_culture<br/>Top-3 predictions"]
    end
    
    Embeddings --> ClassHead
    ClassHead --> CT
    ClassHead --> Tissue
    ClassHead --> Disease
    ClassHead --> Age
    ClassHead --> Assay
    ClassHead --> Ethnicity
    ClassHead --> Sex
    ClassHead --> Organism
    ClassHead --> Culture
```

Sources: Diagram 4 from high-level architecture

### Prediction Storage

Predictions are stored in the `.obs` dataframe with two formats:

| Column Pattern | Example | Description |
|----------------|---------|-------------|
| `pred_*` | `pred_cell_type_ontology_term_id` | Raw prediction scores or top prediction |
| `conv_pred_*` | `conv_pred_cell_type_ontology_term_id` | Human-readable converted labels |

The converted predictions map ontology IDs to readable names for easier interpretation and visualization.

Sources: [figures/nice_umap.ipynb:96-150]()

### Accuracy Metrics

Classification performance is measured through:

1. **Top-1 Accuracy**: Fraction where ground truth matches first prediction
2. **Top-3 Accuracy**: Fraction where ground truth is in top 3 predictions
3. **Per-Class Accuracy**: Performance broken down by cell type, tissue, etc.
4. **Confusion Matrices**: Detailed error patterns between predicted and true labels
5. **Hierarchical Consistency**: Whether predictions respect ontology structure

For hierarchical ontologies (e.g., cell types), predictions at different levels of the hierarchy should be consistent. A cell predicted as "CD4+ T cell" should also be predicted as "T cell" at the parent level.

Sources: [figures/nice_umap.ipynb:96-150]()

## Practical Evaluation Workflow

### Step 1: Generate Embeddings and Predictions

Run the `Embedder` task on a dataset with known cell type annotations:

```python
from scprint2.tasks import Embedder
from scprint2 import scPRINT2

model = scPRINT2.load_from_checkpoint("path/to/checkpoint.ckpt")
embedder = Embedder(model, doclass=True)
adata_embedded = embedder.predict(adata)
```

This populates `adata_embedded.obsm` with embeddings and `adata_embedded.obs` with predictions.

### Step 2: Compute Neighbor Graph

```python
import scanpy as sc

sc.pp.neighbors(
    adata_embedded,
    use_rep="scprint_emb_cell_type_ontology_term_id",
    n_neighbors=15
)
```

Sources: [figures/niceumap.py:32]()

### Step 3: Generate UMAP

```python
sc.tl.umap(adata_embedded, min_dist=0.1, spread=1.4)
```

The 2D coordinates are stored in `adata_embedded.obsm['X_umap']`.

Sources: [figures/niceumap.py:36]()

### Step 4: Perform Clustering

```python
sc.tl.leiden(
    adata_embedded,
    resolution=1.0,
    key_added="leiden_1.0",
    flavor="igraph",
    n_iterations=2
)
```

Cluster assignments are stored in `adata_embedded.obs['leiden_1.0']`.

Sources: [figures/niceumap.py:33-35]()

### Step 5: Calculate Metrics

Compare predictions to ground truth annotations:

```python
from sklearn.metrics import adjusted_rand_score, accuracy_score

# Clustering agreement
ari = adjusted_rand_score(
    adata_embedded.obs['true_cell_type'],
    adata_embedded.obs['leiden_1.0']
)

# Classification accuracy
acc = accuracy_score(
    adata_embedded.obs['true_cell_type'],
    adata_embedded.obs['conv_pred_cell_type_ontology_term_id']
)
```

### Step 6: Visualize Results

Create annotated UMAP plots to visually assess quality:

```python
sc.pl.umap(adata_embedded, color='conv_pred_cell_type_ontology_term_id')
sc.pl.umap(adata_embedded, color='true_cell_type')
sc.pl.umap(adata_embedded, color='leiden_1.0')
```

Sources: [figures/nice_umap.ipynb:189-187]()

## Large-Scale Evaluation

For large datasets that don't fit in memory, concatenation can be performed on disk:

```python
from anndata.experimental import concat_on_disk

concat_on_disk(
    h5ad_files,
    output_path,
    uns_merge="same",
    index_unique="_"
)
```

This allows evaluation on millions of cells by processing predictions in batches and combining results for downstream analysis.

Sources: [figures/niceumap.py:24-29]()

## Quality Indicators Summary

| Metric | Good Quality | Poor Quality |
|--------|--------------|--------------|
| **UMAP** | Clear separation of cell types | Overlapping cell types, no structure |
| **Leiden ARI** | > 0.7 | < 0.5 |
| **Silhouette** | > 0.5 | < 0.3 |
| **Top-1 Accuracy** | > 80% | < 60% |
| **Top-3 Accuracy** | > 95% | < 80% |

These thresholds are approximate and dataset-dependent. Complex datasets with rare cell types or continuous differentiation trajectories may have lower scores even with high-quality embeddings.

## Integration with Other Metrics

Embedding quality metrics should be evaluated alongside:
- **Batch Correction Metrics** ([#10.3](#10.3)): Ensure embeddings integrate data across batches
- **Gene Network Quality** ([#10.1](#10.1)): For tasks requiring gene-level understanding
- **Biological Validation**: Marker gene expression, known differentiation paths

High-quality embeddings should simultaneously achieve good clustering, classification, and batch mixing while preserving biological signal.

Sources: Diagram 3 and Diagram 4 from high-level architecture

---
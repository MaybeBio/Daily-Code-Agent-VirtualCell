# Spatial Transcriptomics Tutorial

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [notebooks/additional/add_geneRNIB.ipynb](notebooks/additional/add_geneRNIB.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb](notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb](notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb](notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb](notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb](notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb](notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb](notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb)

</details>



## Purpose and Scope

This tutorial demonstrates how to apply scPRINT-2 to spatial transcriptomics data, specifically focusing on imputing gene expression in Xenium spatial datasets. The page covers data loading, preprocessing, model inference, and visualization with spatial context including morphology overlays.

For details on the underlying imputation methodology, see [Imputation](#5.4). For general denoising concepts, see [Denoising](#5.1). For data preprocessing steps, see [Preprocessing](#4.2).

## Overview

scPRINT-2 supports spatial transcriptomics analysis through its `Denoiser`/`Imputer` tasks, which can enhance gene expression measurements while preserving spatial structure. The workflow integrates with standard spatial data formats and visualization tools, enabling:

- **Data Loading**: Parse Xenium and other spatial formats using `spatialdata-io`
- **Expression Enhancement**: Impute missing or low-quality expression measurements
- **Spatial Visualization**: Overlay predictions on morphology images
- **Region Analysis**: Analyze specific spatial regions of interest

## Spatial Data Workflow

```mermaid
flowchart TB
    subgraph "Data Acquisition"
        A["10x Genomics Xenium Data<br/>(ZIP archive)"]
        B["Download & Extract<br/>cell_feature_matrix.h5<br/>morphology_focus/*.tif<br/>cells.parquet"]
    end
    
    subgraph "Data Parsing"
        C["spatialdata_io.xenium()<br/>Parse spatial structure"]
        D["SpatialData Object<br/>tables: AnnData<br/>images: DataTree<br/>shapes: GeoDataFrame"]
    end
    
    subgraph "Preprocessing"
        E["Extract AnnData Table<br/>sdata.tables['table']"]
        F["Preprocessor<br/>force_preprocess=True<br/>skip_validate=True"]
        G["Add organism_ontology_term_id<br/>NCBITaxon:9606"]
    end
    
    subgraph "Model Inference"
        H["scPRINT2.load_from_checkpoint()"]
        I["Denoiser Task<br/>max_len=4000<br/>predict_depth_mult=10"]
        J["Imputed Expression<br/>layers: scprint_mu<br/>scprint_theta<br/>scprint_pi"]
    end
    
    subgraph "Visualization"
        K["bounding_box_query()<br/>Crop region of interest"]
        L["spatialdata_plot<br/>Overlay on morphology"]
    end
    
    A --> B --> C --> D
    D --> E --> F --> G
    G --> H --> I --> J
    J --> K --> L
```

**Sources**: [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:1-306]()

## Data Loading and Preparation

### Installing Spatial Dependencies

The notebook demonstrates installing required spatial transcriptomics libraries:

```python
from spatialdata_io import xenium, visium_hd
import spatialdata as sd
import spatialdata_plot
from spatialdata import bounding_box_query
import squidpy as sq
```

**Sources**: [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:84-103]()

### Downloading Xenium Data

Data is downloaded from 10x Genomics and extracted:

| File/Directory | Description |
|----------------|-------------|
| `cell_feature_matrix.h5` | Gene expression counts |
| `morphology_focus/*.tif` | High-resolution tissue images |
| `cells.parquet` | Cell segmentation boundaries |
| `transcripts.parquet` | Single-molecule transcript locations |
| `cell_boundaries.parquet` | Cell boundary coordinates |

**Sources**: [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:170-201]()

### Parsing Spatial Structure

```mermaid
flowchart LR
    A["xenium() Function"] --> B["SpatialData Object"]
    
    B --> C["Images<br/>morphology_focus: DataTree"]
    B --> D["Labels<br/>cell_labels<br/>nucleus_labels"]
    B --> E["Points<br/>transcripts: DataFrame"]
    B --> F["Shapes<br/>cell_boundaries<br/>nucleus_boundaries"]
    B --> G["Tables<br/>table: AnnData"]
    
    G --> H["112,551 cells<br/>5,006 genes"]
```

The `xenium()` function from `spatialdata_io` parses the complete spatial structure:

```python
sdata = xenium(
    path=path_read,
    n_jobs=8,
    cell_boundaries=True,
    nucleus_boundaries=True,
    morphology_focus=True,
    cells_as_circles=True,
)
```

This creates a `SpatialData` object containing:
- **Images**: Multi-scale morphology images
- **Labels**: Cell and nucleus segmentation masks
- **Points**: Individual transcript coordinates
- **Shapes**: Cell and nucleus boundary polygons
- **Tables**: Gene expression matrix as `AnnData`

**Sources**: [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:283-305]()

## Preprocessing Spatial Data

### Extracting Expression Matrix

The expression data is extracted from the `SpatialData` object:

```python
adata = sdata.tables["table"]
adata.obs["organism_ontology_term_id"] = "NCBITaxon:9606"
```

The `organism_ontology_term_id` annotation is required for scPRINT-2 preprocessing.

**Sources**: [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:283-336]()

### Running Preprocessor

```mermaid
flowchart TB
    A["Raw AnnData<br/>112,551 cells × 5,006 genes"] --> B["Preprocessor"]
    
    B --> C["Normalize & Filter<br/>force_preprocess=True<br/>skip_validate=True"]
    C --> D["Add Missing Genes<br/>Expand to full vocabulary"]
    D --> E["QC Filtering<br/>Remove outliers"]
    E --> F["PCA Computation<br/>For KNN if needed"]
    
    F --> G["Processed AnnData<br/>~110k cells × 70,116 genes<br/>layers: 'norm'<br/>obsm: 'X_pca'"]
```

The `Preprocessor` prepares spatial data similarly to bulk scRNA-seq:

```python
preprocessor = Preprocessor(
    force_preprocess=True,
    skip_validate=True,
    do_postp=False,
)
adata = preprocessor(adata)
```

Key preprocessing steps:
1. **Normalization**: Log-normalize expression values
2. **Gene Expansion**: Add missing genes from model vocabulary
3. **Quality Control**: Filter outlier cells
4. **PCA**: Compute principal components for neighborhood graphs

**Sources**: [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:283-336]()

## Imputation Workflow

### Model Loading

Load the pretrained scPRINT-2 model:

```python
model_checkpoint_file = "../models/18hebyht-final-small.ckpt"
model = scPRINT2.load_from_checkpoint(
    model_checkpoint_file, 
    precpt_gene_emb=None, 
    gene_pos_file=None
)
model = model.to("cuda")
```

**Sources**: [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:1-74]()

### Denoiser Configuration for Spatial Data

```mermaid
flowchart TB
    A["Denoiser Task"] --> B["Configuration Parameters"]
    
    B --> C["batch_size: 20<br/>For memory efficiency"]
    B --> D["max_len: 4000<br/>Number of genes to process"]
    B --> E["max_cells: 1,000,000<br/>Process all cells"]
    B --> F["predict_depth_mult: 10<br/>Increase predicted depth 10x"]
    B --> G["downsample_expr: 0.7<br/>Optional: simulate sparsity"]
    B --> H["additional_info: True<br/>Return uncertainty estimates"]
    B --> I["apply_zero_pred: True<br/>Predict zeros explicitly"]
    
    C --> J["Output Layers"]
    D --> J
    E --> J
    F --> J
    G --> J
    H --> J
    I --> J
    
    J --> K["scprint_mu<br/>Mean expression"]
    J --> L["scprint_theta<br/>Dispersion parameter"]
    J --> M["scprint_pi<br/>Zero-inflation probability"]
```

The `Denoiser` task is configured for spatial data:

```python
denoise = Denoiser(
    batch_size=20,
    max_len=4000,
    max_cells=1_000_000,
    num_workers=8,
    predict_depth_mult=10,
    downsample_expr=0.7,
    additional_info=True,
    apply_zero_pred=True,
)
```

**Key parameters for spatial data**:
- `max_len=4000`: Process fewer genes due to typically lower complexity in spatial panels
- `predict_depth_mult=10`: Amplify signal to account for technical noise
- `apply_zero_pred=True`: Explicitly model zero-inflation common in spatial data

**Sources**: [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:1-74]()

### Running Imputation

Execute the denoising/imputation:

```python
results, idx, nadata = denoise(model, adata)
```

**Output structure**:
- `results`: Dictionary with correlation metrics
- `idx`: Indices of processed cells
- `nadata`: AnnData with imputed expression in layers:
  - `.layers['scprint_mu']`: Predicted mean expression
  - `.layers['scprint_theta']`: Negative binomial dispersion
  - `.layers['scprint_pi']`: Zero-inflation probability

**Sources**: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:269-315]()

## Spatial Visualization

### Region Selection

Define regions of interest using bounding boxes:

```python
def crop_region(sdata):
    return bounding_box_query(
        sdata,
        min_coordinate=[30_000, 2500],
        max_coordinate=[40_000, 12700],
        axes=("x", "y"),
        target_coordinate_system="global",
    )

cropped_sdata = crop_region(sdata)
```

The `bounding_box_query()` function from `spatialdata` extracts a spatial subset including:
- Expression data for cells in the region
- Morphology images for the region
- Cell boundaries within the region

**Sources**: [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:309-335]()

### Morphology Overlay

```mermaid
flowchart LR
    A["Cropped SpatialData"] --> B["spatialdata_plot"]
    
    B --> C["Base Layer<br/>morphology_focus image"]
    B --> D["Cell Segmentation<br/>cell_boundaries shapes"]
    B --> E["Expression Overlay<br/>Color by gene expression"]
    
    C --> F["Composite Visualization"]
    D --> F
    E --> F
    
    F --> G["Original Expression"]
    F --> H["Imputed Expression<br/>from layers['scprint_mu']"]
```

Visualize imputed expression overlaid on tissue morphology:

```python
import matplotlib.pyplot as plt

fig, axes = plt.subplots(1, 2, figsize=(20, 10))

# Plot original expression
cropped_sdata.pl.render_shapes(
    elements="cell_boundaries",
    color="gene_of_interest",
    ax=axes[0],
    alpha=0.7,
)
cropped_sdata.pl.render_images(
    elements="morphology_focus",
    ax=axes[0],
    alpha=0.3,
)

# Plot imputed expression
# Update table with imputed values
cropped_sdata.tables["table"].layers["expression"] = imputed_mu
cropped_sdata.pl.render_shapes(
    elements="cell_boundaries",
    color="gene_of_interest",
    ax=axes[1],
    alpha=0.7,
)
cropped_sdata.pl.render_images(
    elements="morphology_focus",
    ax=axes[1],
    alpha=0.3,
)
```

This creates side-by-side comparisons showing:
- Cell boundaries colored by expression level
- Morphology image as semi-transparent background
- Original vs. imputed expression patterns

**Sources**: [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:309-335]()

## Key Classes and Functions

### Primary Classes

| Class | Purpose | Key Parameters |
|-------|---------|----------------|
| `Denoiser` | Expression imputation | `max_len`, `predict_depth_mult`, `downsample_expr` |
| `Preprocessor` | Data preparation | `force_preprocess`, `skip_validate`, `do_postp` |
| `scPRINT2` | Foundation model | Loaded from checkpoint |

### Spatial Data Functions

| Function | Module | Purpose |
|----------|--------|---------|
| `xenium()` | `spatialdata_io` | Parse Xenium data format |
| `bounding_box_query()` | `spatialdata` | Extract spatial regions |
| `render_shapes()` | `spatialdata_plot` | Visualize cell boundaries |
| `render_images()` | `spatialdata_plot` | Visualize morphology |

**Sources**: [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:1-335]()

## Output Interpretation

### Expression Layers

The imputed data contains three output layers following the ZINB (Zero-Inflated Negative Binomial) model:

```mermaid
graph TB
    A["Imputed AnnData"] --> B["layers['scprint_mu']<br/>Mean expression μ"]
    A --> C["layers['scprint_theta']<br/>Dispersion θ"]
    A --> D["layers['scprint_pi']<br/>Zero-inflation π"]
    
    B --> E["Primary expression estimates<br/>Use for downstream analysis"]
    C --> F["Measure of uncertainty<br/>Low θ = high variance"]
    D --> G["Probability of true zero<br/>High π = technical dropout"]
    
    style B fill:#fff
    style C fill:#fff
    style D fill:#fff
```

**Interpretation guide**:
- **`scprint_mu`**: The predicted mean expression level - use this for visualization and analysis
- **`scprint_theta`**: Dispersion parameter - lower values indicate higher uncertainty
- **`scprint_pi`**: Zero-inflation probability - higher values suggest technical dropout rather than biological absence

### Quality Assessment

Compare imputed vs original expression:

```python
# Correlation between noisy and full expression
results = {
    'reco2full': correlation(imputed_mu, true_expression),
    'noisy2full': correlation(observed_counts, true_expression),
    'cell_wise_w_zero': per_cell_correlation(imputed, true),
}
```

Expected improvements:
- Higher correlation with true expression (if ground truth available)
- Reduced sparsity (fewer zeros)
- Preserved spatial patterns
- Enhanced signal-to-noise ratio

**Sources**: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:269-408]()

## Example: Complete Workflow

```python
# 1. Load and parse Xenium data
from spatialdata_io import xenium
import spatialdata as sd

sdata = xenium(
    path="/path/to/xenium/data",
    n_jobs=8,
    cell_boundaries=True,
    morphology_focus=True,
)

# 2. Extract and preprocess expression
from scdataloader import Preprocessor

adata = sdata.tables["table"]
adata.obs["organism_ontology_term_id"] = "NCBITaxon:9606"

preprocessor = Preprocessor(
    force_preprocess=True,
    skip_validate=True,
)
adata = preprocessor(adata)

# 3. Load model and run imputation
from scprint2 import scPRINT2
from scprint2.tasks import Denoiser

model = scPRINT2.load_from_checkpoint("model.ckpt")
model = model.to("cuda")

denoiser = Denoiser(
    batch_size=20,
    max_len=4000,
    predict_depth_mult=10,
)
results, idx, imputed_adata = denoiser(model, adata)

# 4. Visualize results
from spatialdata import bounding_box_query

region = bounding_box_query(
    sdata,
    min_coordinate=[x_min, y_min],
    max_coordinate=[x_max, y_max],
    axes=("x", "y"),
)

# Update spatial data with imputed values
region.tables["table"].layers["imputed"] = imputed_adata.layers["scprint_mu"][idx]

# Plot with morphology overlay
region.pl.render_shapes("cell_boundaries", color="target_gene")
region.pl.render_images("morphology_focus", alpha=0.3)
```

**Sources**: [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:1-335]()

## Technical Considerations

### Memory Management

Spatial datasets can be large. Key strategies:

```mermaid
flowchart TB
    A["Memory Optimization"] --> B["Batch Processing"]
    A --> C["Region Cropping"]
    A --> D["Lazy Loading"]
    
    B --> E["batch_size=20<br/>Process cells in batches"]
    C --> F["bounding_box_query()<br/>Work on spatial subsets"]
    D --> G["SpatialData zarr backend<br/>Load on demand"]
```

- **Batch size**: Adjust `batch_size` parameter based on GPU memory
- **Gene selection**: Use `max_len` to limit genes processed
- **Spatial subsetting**: Crop regions before imputation for large tissues
- **Storage format**: Use zarr-backed storage for very large datasets

### Performance Tuning

| Parameter | Small Dataset | Large Dataset | Effect |
|-----------|---------------|---------------|--------|
| `batch_size` | 64 | 16-20 | Memory usage |
| `num_workers` | 4 | 8-16 | Loading speed |
| `max_len` | 8000 | 4000 | Computation time |
| `predict_depth_mult` | 5 | 10 | Signal amplification |

**Sources**: [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:1-335](), [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:269-315]()

---
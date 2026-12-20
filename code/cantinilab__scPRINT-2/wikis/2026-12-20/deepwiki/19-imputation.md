# Imputation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb](notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb](notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb](notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb](notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb](notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb](notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb](notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb)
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

</details>



## Purpose and Scope

This document describes the **Imputation** task in scPRINT-2, which predicts expression values for genes that were not measured or are missing in single-cell RNA-seq data. The Imputer is particularly useful for spatial transcriptomics technologies (e.g., Xenium, Visium) that measure only a limited panel of genes, allowing prediction of unmeasured genes based on the measured gene context.

For expression enhancement of noisy but complete datasets, see [Denoising](#5.1). For general cell embedding generation, see [Cell Embedding and Classification](#5.2).

---

## Overview

The Imputation task leverages scPRINT-2's learned gene-gene relationships to predict expression values for unmeasured genes. Unlike denoising, which enhances all genes in a dataset, imputation specifically targets genes that are missing or were not profiled, making it essential for:

- **Spatial transcriptomics**: Technologies like Xenium measure only 300-500 genes but scPRINT can predict thousands more
- **Targeted panels**: Filling in unmeasured genes from partial gene panels
- **Cross-platform integration**: Predicting missing genes when integrating datasets with different gene coverage

The imputation process uses a **generative approach** where the model conditions on measured genes to predict the Zero-Inflated Negative Binomial (ZINB) distribution parameters (μ, θ, π) for unmeasured genes.

**Sources**: [scprint2/tasks/impute.py:1-50]()

---

## Architecture and Data Flow

The following diagram shows how the Imputer processes data through the scPRINT-2 model:

```mermaid
graph TB
    subgraph "Input Data"
        AnnData["AnnData<br/>Measured Genes Only"]
        GenesUse["genes_to_use<br/>Context Genes"]
        GenesImpute["genes_to_impute<br/>Target Genes"]
    end
    
    subgraph "Imputer Class"
        ImputerInit["Imputer.__init__()<br/>batch_size, method='generative'<br/>predict_depth_mult=4"]
        ImputerCall["Imputer.__call__(model, adata)"]
    end
    
    subgraph "Data Preparation"
        Preprocessor["Preprocessor<br/>Normalization"]
        Dataset["SimpleAnnDataset<br/>+ KNN if use_knn=True"]
        Collator["Collator<br/>Padding & Encoding"]
    end
    
    subgraph "Model Inference"
        GeneEncoder["Gene Encoder<br/>Embed gene_to_use IDs"]
        ExprEncoder["Expression Encoder<br/>Encode measured expression"]
        Transformer["Transformer<br/>Attention over genes"]
        ExprDecoder["Expression Decoder<br/>Predict μ, θ, π for genes_to_impute"]
    end
    
    subgraph "Output"
        ZINB["ZINB Parameters<br/>layers: 'imputed_mu'<br/>'imputed_theta'<br/>'imputed_pi'"]
        NewAnnData["AnnData<br/>Original + Imputed Genes"]
    end
    
    AnnData --> ImputerCall
    GenesUse --> ImputerInit
    GenesImpute --> ImputerInit
    ImputerCall --> Preprocessor
    Preprocessor --> Dataset
    Dataset --> Collator
    Collator --> GeneEncoder
    Collator --> ExprEncoder
    
    GeneEncoder --> Transformer
    ExprEncoder --> Transformer
    Transformer --> ExprDecoder
    
    ExprDecoder --> ZINB
    ZINB --> NewAnnData
    
    style ImputerCall fill:#f9f9f9
    style ExprDecoder fill:#f9f9f9
    style ZINB fill:#f9f9f9
```

**Sources**: [scprint2/tasks/impute.py:25-80](), [scprint2/tasks/impute.py:127-225]()

---

## The Imputer Class

The `Imputer` class provides the main interface for performing imputation. It is defined in [scprint2/tasks/impute.py:25-80]() with the following key parameters:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `batch_size` | int | 10 | Number of cells processed per batch |
| `num_workers` | int | 1 | Number of parallel data loading workers |
| `max_cells` | int | 500,000 | Maximum cells to process (0 = all) |
| `doplot` | bool | False | Generate diagnostic plots |
| `method` | str | "generative" | Imputation method (currently only "generative") |
| `predict_depth_mult` | int | 4 | Depth multiplier for predicted expression |
| `genes_to_use` | List[str] | None | Context genes for imputation (if None, uses measured genes) |
| `genes_to_impute` | List[str] | None | Target genes to impute (if None, imputes all unmeasured) |
| `save_every` | int | 100,000 | Save intermediate results every N cells |
| `apply_zero_pred` | bool | True | Set predictions to zero where model predicts dropout |
| `use_knn` | bool | True | Use KNN graph for metacell-style models |

### Initialization

```python
from scprint2.tasks import Imputer

# Basic imputation setup
imputer = Imputer(
    batch_size=16,
    num_workers=8,
    genes_to_use=measured_genes,  # Genes available in the data
    genes_to_impute=target_genes,  # Genes to predict
    predict_depth_mult=4
)
```

**Sources**: [scprint2/tasks/impute.py:25-80]()

---

## Imputation Workflow

The imputation process follows these stages:

```mermaid
graph LR
    subgraph "Stage 1: Gene Selection"
        SelectContext["Select Context Genes<br/>genes_to_use"]
        SelectTarget["Select Target Genes<br/>genes_to_impute"]
    end
    
    subgraph "Stage 2: Data Preparation"
        Filter["Filter to Context Genes<br/>adata[:, genes_to_use]"]
        Preprocess["Preprocessor<br/>Normalize, add missing genes"]
        AddKNN["Add KNN Graph<br/>if use_knn=True"]
    end
    
    subgraph "Stage 3: Model Forward Pass"
        Encode["Encode Context<br/>Gene + Expression Embeddings"]
        Attend["Transformer Attention<br/>Gene-gene relationships"]
        Decode["Decode Target Genes<br/>Predict ZINB(μ, θ, π)"]
    end
    
    subgraph "Stage 4: Post-processing"
        Sample["Sample from ZINB<br/>or use mean μ"]
        ZeroPred["Apply Zero Predictions<br/>if apply_zero_pred=True"]
        Concat["Concatenate Results<br/>Measured + Imputed"]
    end
    
    SelectContext --> Filter
    SelectTarget --> Decode
    Filter --> Preprocess
    Preprocess --> AddKNN
    AddKNN --> Encode
    Encode --> Attend
    Attend --> Decode
    Decode --> Sample
    Sample --> ZeroPred
    ZeroPred --> Concat
```

### Key Implementation Details

1. **Context Gene Filtering**: The model receives only `genes_to_use` as input context [scprint2/tasks/impute.py:127-145]()
2. **Target Gene Decoding**: The expression decoder predicts only `genes_to_impute` [scprint2/tasks/impute.py:176-189]()
3. **ZINB Sampling**: By default, uses the mean (μ) of the ZINB distribution; can sample if needed [scprint2/tasks/impute.py:191-202]()
4. **Zero Masking**: When `apply_zero_pred=True`, sets predictions to zero where π (dropout probability) is high [scprint2/tasks/impute.py:204-212]()

**Sources**: [scprint2/tasks/impute.py:127-225]()

---

## Gene Selection Strategies

The Imputer allows flexible specification of which genes to use as context and which to impute:

### Default Behavior

If parameters are not specified:
- **`genes_to_use`**: Uses all genes present in the input AnnData
- **`genes_to_impute`**: Imputes all genes in the model's vocabulary that are NOT in the input data

### Custom Gene Lists

```python
# Example: Xenium spatial data with ~300 measured genes
measured_genes = adata.var_names.tolist()  # e.g., 300 marker genes
all_model_genes = model.genes  # e.g., 70,000 genes in vocabulary

# Impute all unmeasured genes
imputer = Imputer(
    genes_to_use=measured_genes,
    genes_to_impute=[g for g in all_model_genes if g not in measured_genes]
)

# Or impute only specific genes of interest
genes_of_interest = ["GENE1", "GENE2", "GENE3"]
imputer = Imputer(
    genes_to_use=measured_genes,
    genes_to_impute=genes_of_interest
)
```

### Recommendations

| Scenario | `genes_to_use` | `genes_to_impute` | Notes |
|----------|----------------|-------------------|-------|
| Spatial transcriptomics | All measured genes | Specific pathway genes | Focus on biologically relevant targets |
| Panel expansion | Panel genes | Full transcriptome | Expensive but comprehensive |
| Missing data | Available genes | Genes with >80% missing | Target high-missingness genes |

**Sources**: [scprint2/tasks/impute.py:82-120](), [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:1-100]()

---

## Output Format and ZINB Parameters

The Imputer returns an AnnData object with imputed gene expression stored as layers. The model predicts three ZINB distribution parameters for each gene:

```mermaid
graph TB
    subgraph "ZINB Distribution"
        Mu["μ (mu)<br/>Mean Expression<br/>Positive real number"]
        Theta["θ (theta)<br/>Dispersion<br/>Controls variance"]
        Pi["π (pi)<br/>Zero Inflation<br/>Dropout probability"]
    end
    
    subgraph "AnnData Layers"
        MuLayer["adata.layers['imputed_mu']<br/>Mean imputed expression"]
        ThetaLayer["adata.layers['imputed_theta']<br/>Expression variability"]
        PiLayer["adata.layers['imputed_pi']<br/>Dropout probability"]
    end
    
    subgraph "Usage"
        UseCase1["Point Estimate<br/>Use μ directly"]
        UseCase2["Uncertainty<br/>Use θ for confidence"]
        UseCase3["Sampling<br/>Draw from ZINB(μ, θ, π)"]
    end
    
    Mu --> MuLayer
    Theta --> ThetaLayer
    Pi --> PiLayer
    
    MuLayer --> UseCase1
    ThetaLayer --> UseCase2
    PiLayer --> UseCase3
```

### Layer Structure

After imputation, the output AnnData contains:

```python
# Original measured genes in adata.X
print(adata.X.shape)  # (n_cells, n_measured_genes)

# Imputed genes in layers
print(adata.layers["imputed_mu"].shape)      # (n_cells, n_imputed_genes)
print(adata.layers["imputed_theta"].shape)   # (n_cells, n_imputed_genes)
print(adata.layers["imputed_pi"].shape)      # (n_cells, n_imputed_genes)

# Variable names indicate which genes were imputed
print(adata.var_names[:n_measured_genes])   # Original genes
print(adata.var_names[n_measured_genes:])   # Imputed genes
```

### Interpreting ZINB Parameters

| Parameter | Interpretation | Typical Use |
|-----------|----------------|-------------|
| **μ** | Expected expression level | Primary imputed value for downstream analysis |
| **θ** | Inverse dispersion (larger θ = less variable) | Quality control, filter uncertain predictions |
| **π** | Probability gene is truly zero (not just low) | Identify structural zeros vs. technical dropouts |

### Combining Measured and Imputed Data

```python
# Option 1: Use only mean imputed values
imputed_mean = adata.layers["imputed_mu"]
combined = np.concatenate([adata.X.toarray(), imputed_mean], axis=1)

# Option 2: Apply zero masking based on dropout probability
threshold = 0.5
imputed = adata.layers["imputed_mu"].copy()
imputed[adata.layers["imputed_pi"] > threshold] = 0
combined = np.concatenate([adata.X.toarray(), imputed], axis=1)
```

**Sources**: [scprint2/tasks/impute.py:191-225](), [scprint2/model/loss.py:125-185]()

---

## Spatial Transcriptomics Support

The Imputer has special features for spatial transcriptomics data, where only a limited gene panel is measured but spatial coordinates and morphology are available.

### Xenium Imputation Example

Xenium technology measures ~300-500 genes with spatial coordinates. The following diagram shows the workflow:

```mermaid
graph TB
    subgraph "Input: Xenium Data"
        XeniumH5["Xenium Output<br/>cell_feature_matrix.h5"]
        Coords["Spatial Coordinates<br/>cells.parquet"]
        Morph["Morphology Images<br/>morphology_focus.ome.tif"]
        Panel["Gene Panel<br/>~300 genes"]
    end
    
    subgraph "Preprocessing"
        LoadSD["spatialdata_io.xenium()<br/>Load SpatialData object"]
        ExtractAD["Extract AnnData<br/>sdata.tables['table']"]
        Subset["Subset Region<br/>bounding_box_query()"]
    end
    
    subgraph "Imputation"
        SelectGenes["genes_to_use: Panel genes<br/>genes_to_impute: ~5000 genes"]
        RunImputer["imputer(model, adata)"]
    end
    
    subgraph "Visualization"
        OverlayMorph["Overlay on Morphology<br/>spatialdata_plot"]
        UMAP["Dimensionality Reduction<br/>on Measured + Imputed"]
    end
    
    XeniumH5 --> LoadSD
    Coords --> LoadSD
    Morph --> LoadSD
    Panel --> SelectGenes
    
    LoadSD --> ExtractAD
    ExtractAD --> Subset
    Subset --> SelectGenes
    SelectGenes --> RunImputer
    
    RunImputer --> OverlayMorph
    RunImputer --> UMAP
```

### Code Example

```python
# Load Xenium data with spatial information
from spatialdata_io import xenium
import spatialdata as sd

sdata = xenium(
    path="xenium_output/",
    morphology_focus=True,
    cells_as_circles=True
)

# Extract AnnData from spatial object
adata = sdata.tables["table"]

# Setup imputation
from scprint2.tasks import Imputer

measured_genes = adata.var_names.tolist()  # ~300 Xenium panel genes
target_genes = ["CD4", "CD8A", "FOXP3", ...]  # T cell markers not in panel

imputer = Imputer(
    genes_to_use=measured_genes,
    genes_to_impute=target_genes,
    batch_size=16,
    predict_depth_mult=4,
    use_knn=True  # Important for spatial data
)

# Run imputation
imputed_adata, indices, _ = imputer(model, adata)

# Access imputed expression
cd4_expression = imputed_adata[:, "CD4"].layers["imputed_mu"]

# Visualize on spatial coordinates
import squidpy as sq
sq.pl.spatial_scatter(
    imputed_adata,
    color="CD4",
    layer="imputed_mu",
    spatial_key="spatial"
)
```

**Sources**: [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:1-350]()

---

## Usage Examples

### Basic Imputation

```python
import scanpy as sc
from scprint2 import scPRINT2
from scprint2.tasks import Imputer
from scdataloader import Preprocessor

# Load model
model = scPRINT2.load_from_checkpoint("model.ckpt")
model = model.to("cuda")

# Load data (e.g., spatial panel with 300 genes)
adata = sc.read("spatial_data.h5ad")

# Preprocess if needed
preprocessor = Preprocessor(
    force_preprocess=True,
    do_postp=model.expr_emb_style == "metacell"
)
adata = preprocessor(adata)

# Setup imputer
imputer = Imputer(
    batch_size=16,
    num_workers=8,
    predict_depth_mult=4,
    genes_to_use=adata.var_names.tolist(),  # Use all measured genes
    genes_to_impute=None,  # Impute all unmeasured genes
    use_knn=True
)

# Run imputation
imputed_adata, cell_indices, _ = imputer(model, adata)

# Access results
mean_expression = imputed_adata.layers["imputed_mu"]
dropout_prob = imputed_adata.layers["imputed_pi"]
```

### Targeted Gene Imputation

```python
# Impute only specific pathways/genes of interest
from scprint2.tasks import Imputer

# Define genes of interest
immune_genes = ["CD3D", "CD4", "CD8A", "FOXP3", "IL2RA"]
measured_genes = adata.var_names.tolist()

# Check which are missing
to_impute = [g for g in immune_genes if g not in measured_genes]
print(f"Imputing {len(to_impute)} immune markers")

# Targeted imputation
imputer = Imputer(
    genes_to_use=measured_genes,
    genes_to_impute=to_impute,
    batch_size=32,
    apply_zero_pred=True
)

result, indices, _ = imputer(model, adata)

# Extract imputed immune gene expression
immune_expr = result[:, to_impute].layers["imputed_mu"]
```

### Quality Control with Uncertainty

```python
# Use theta (dispersion) to filter uncertain predictions
imputed = result.layers["imputed_mu"]
theta = result.layers["imputed_theta"]
pi = result.layers["imputed_pi"]

# Higher theta = more certain predictions
# Lower pi = less likely to be dropout

# Filter low-confidence predictions
confidence_mask = (theta > 10) & (pi < 0.3)
high_confidence_imputed = imputed.copy()
high_confidence_imputed[~confidence_mask] = 0

# Add to AnnData
result.layers["imputed_high_confidence"] = high_confidence_imputed
```

**Sources**: [scprint2/tasks/impute.py:82-225](), [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:200-350]()

---

## Comparison with Denoising

While both Imputation and Denoising predict gene expression, they serve different purposes:

| Aspect | Imputation (Page 5.4) | Denoising (Page 5.1) |
|--------|----------------------|---------------------|
| **Input** | Partial gene panel | Full transcriptome with noise |
| **Output** | Predicts unmeasured genes | Enhances all genes |
| **Use Case** | Spatial transcriptomics, targeted panels | scRNA-seq, quality enhancement |
| **Gene Selection** | `genes_to_use` (context) + `genes_to_impute` (target) | All genes, with optional `genelist` |
| **Method** | Generative (ZINB prediction) | Reconstruction (dropout-based) |
| **Key Parameter** | `genes_to_impute` | `downsample_expr` |
| **Evaluation** | Cannot compute reconstruction metrics | Computes correlation with ground truth |

### When to Use Each

```mermaid
graph TD
    Start{What is your data?}
    Start --> Spatial[Spatial transcriptomics<br/>Limited gene panel]
    Start --> Full[Full scRNA-seq<br/>All genes measured]
    
    Spatial --> HasMissing{Missing genes<br/>of interest?}
    Full --> Noisy{Data is noisy<br/>or low depth?}
    
    HasMissing -->|Yes| UseImpute[Use Imputer<br/>Fill in missing genes]
    HasMissing -->|No| UseEmbed[Use Embedder<br/>Just get embeddings]
    
    Noisy -->|Yes| UseDenoise[Use Denoiser<br/>Enhance all genes]
    Noisy -->|No| UseEmbed
    
    style UseImpute fill:#f9f9f9
    style UseDenoise fill:#f9f9f9
```

**Sources**: [scprint2/tasks/impute.py:1-50](), [scprint2/tasks/denoise.py:1-50]()

---

## Implementation Details

### Core Inference Loop

The imputation inference loop is implemented in [scprint2/tasks/impute.py:127-225]():

1. **Batch Loading**: Data is loaded in batches using `SimpleAnnDataset` and `Collator`
2. **Model Forward Pass**: The model encodes context genes and predicts target genes
3. **ZINB Decoding**: Expression decoder outputs μ, θ, π parameters
4. **Post-processing**: Apply zero masking if `apply_zero_pred=True`
5. **Accumulation**: Results are accumulated across batches

### Memory Management

For large datasets, the Imputer includes memory management features:

- **`save_every`**: Save intermediate results every N cells to avoid OOM
- **Batch processing**: Processes data in configurable batch sizes
- **Selective imputation**: `genes_to_impute` limits output size

### Differences from Denoiser

Key implementation differences from the Denoiser class:

| Component | Imputer | Denoiser |
|-----------|---------|----------|
| Input filtering | [scprint2/tasks/impute.py:127-145]() | [scprint2/tasks/denoise.py:89-115]() |
| Gene selection | Two separate lists (use/impute) | Single list (all genes) |
| Output layers | `imputed_mu`, `imputed_theta`, `imputed_pi` | `scprint_mu`, `scprint_theta`, `scprint_pi` |
| Evaluation | Not computed (no ground truth) | Correlation metrics computed |
| Downsampling | Not performed | Optional `downsample_expr` |

**Sources**: [scprint2/tasks/impute.py:82-225](), [scprint2/tasks/denoise.py:89-240]()

---

## Performance Considerations

### Computational Cost

Imputation cost depends primarily on:

1. **Number of target genes** (`len(genes_to_impute)`): Linear relationship
2. **Number of cells**: Linear relationship  
3. **Context genes** (`len(genes_to_use)`): Affects attention computation (quadratic in transformer)

### Optimization Tips

```python
# Tip 1: Impute in batches for large datasets
imputer = Imputer(
    max_cells=100_000,  # Process first 100k cells
    save_every=50_000   # Save intermediate results
)

# Tip 2: Target specific genes instead of full transcriptome
imputer = Imputer(
    genes_to_impute=top_variable_genes,  # ~5000 genes
    # Instead of all ~70k genes in vocabulary
)

# Tip 3: Increase batch size if GPU memory allows
imputer = Imputer(
    batch_size=64,  # Larger batches = faster inference
    num_workers=16  # More workers = faster data loading
)
```

### Typical Runtimes

| Dataset Size | Genes to Impute | GPU | Approximate Time |
|--------------|-----------------|-----|------------------|
| 10k cells | 1k genes | A100 40GB | ~2 minutes |
| 50k cells | 5k genes | A100 40GB | ~15 minutes |
| 100k cells | 10k genes | A100 40GB | ~45 minutes |

**Sources**: [scprint2/tasks/impute.py:25-80]()

---

## Related Tasks

- **[Denoising](#5.1)**: For enhancing noisy expression in complete datasets
- **[Cell Embedding](#5.2)**: For generating cell embeddings (often run alongside imputation)
- **[Gene Network Inference](#5.3)**: Uses attention patterns, can benefit from imputed complete transcriptomes
- **[Generative Modeling](#5.6)**: Generates synthetic expression from embeddings, related generative approach

**Sources**: [scprint2/tasks/__init__.py:1-20]()

---
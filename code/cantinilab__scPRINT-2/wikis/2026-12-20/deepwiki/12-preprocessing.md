# Preprocessing

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb](notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb](notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb](notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb](notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb](notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb](notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb](notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb](notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb](notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb](notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb)

</details>



## Purpose and Scope

This document describes the preprocessing pipeline in scPRINT-2, focusing on the `Preprocessor` class and its operations. Preprocessing transforms raw single-cell expression data into model-ready format through normalization, filtering, gene vocabulary alignment, and optional post-processing steps like KNN computation. 

For information about data sources and lamindb integration, see [Data Sources and Management](#4.1). For details on gene embeddings used after preprocessing, see [Gene Embeddings](#4.3).

## Overview

The `Preprocessor` class from the `scdataloader` package serves as the primary interface for preparing AnnData objects for scPRINT-2 model input. It performs several critical operations:

- **Gene vocabulary alignment**: Ensures all genes in the model's vocabulary are present
- **Quality control**: Identifies and flags outlier cells based on mitochondrial content and count distributions
- **Normalization**: Applies library size normalization and log transformation
- **Post-processing**: Optionally computes PCA embeddings and KNN graphs for metacell models

The preprocessor is designed to handle data from multiple organisms and assay types, with configurable validation and processing options.

**Sources**: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:60-83](), [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:346-351]()

## Preprocessing Pipeline Architecture

```mermaid
graph TD
    Input["AnnData Object<br/>Raw Counts"]
    
    subgraph "Preprocessor Configuration"
        Config["Preprocessor Parameters<br/>force_preprocess<br/>skip_validate<br/>is_symbol<br/>do_postp"]
    end
    
    subgraph "Stage 1: Validation"
        CheckRaw["Check Raw Counts<br/>Verify non-negative integers"]
        FilterPrimary["Filter Primary Cells<br/>Remove non-primary if enabled"]
        FilterCells["Filter Cells<br/>Apply cell filters"]
    end
    
    subgraph "Stage 2: Gene Vocabulary"
        CheckOntology["Check Gene Ontology<br/>Identify unknown genes"]
        RemoveDuplicates["Remove Duplicate Genes<br/>Consolidate by ensembl_gene_id"]
        AddMissing["Add Missing Genes<br/>Pad with zeros for vocabulary"]
    end
    
    subgraph "Stage 3: Quality Control"
        ComputeQC["Compute QC Metrics<br/>n_genes_by_counts<br/>total_counts<br/>pct_counts_mt/ribo/hb"]
        DetectOutliers["Detect Outliers<br/>MAD-based thresholds<br/>MT percentage"]
        FlagOutliers["Flag Outlier Cells<br/>adata.obs['outlier']"]
    end
    
    subgraph "Stage 4: Normalization"
        Normalize["Library Size Normalization<br/>Total counts per cell"]
        LogTransform["Log1p Transform<br/>log(x + 1)"]
        StoreNorm["Store in adata.layers['norm']"]
    end
    
    subgraph "Stage 5: Post-processing"
        CheckPostp["Check do_postp Flag"]
        ComputePCA["Compute PCA<br/>Top 50 components"]
        ComputeKNN["Compute KNN Graph<br/>sc.pp.neighbors"]
    end
    
    Output["Preprocessed AnnData<br/>Ready for Model"]
    
    Input --> Config
    Config --> CheckRaw
    CheckRaw --> FilterPrimary
    FilterPrimary --> FilterCells
    
    FilterCells --> CheckOntology
    CheckOntology --> RemoveDuplicates
    RemoveDuplicates --> AddMissing
    
    AddMissing --> ComputeQC
    ComputeQC --> DetectOutliers
    DetectOutliers --> FlagOutliers
    
    FlagOutliers --> Normalize
    Normalize --> LogTransform
    LogTransform --> StoreNorm
    
    StoreNorm --> CheckPostp
    CheckPostp -->|do_postp=True| ComputePCA
    ComputePCA --> ComputeKNN
    CheckPostp -->|do_postp=False| Output
    ComputeKNN --> Output
```

**Diagram: Preprocessing Pipeline Stages**

This diagram shows the complete preprocessing workflow from raw AnnData input to model-ready output, organized into five sequential stages.

**Sources**: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:289-301](), [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:183-211]()

## Configuration Parameters

The `Preprocessor` class accepts several configuration parameters that control its behavior:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `force_preprocess` | bool | False | Force reprocessing even if already preprocessed |
| `skip_validate` | bool | False | Skip validation checks for faster processing |
| `is_symbol` | bool | False | Indicates if gene names are symbols rather than ensembl IDs |
| `do_postp` | bool | False | Perform post-processing (PCA, KNN) for metacell models |
| `drop_non_primary` | bool | True | Remove non-primary data cells |
| `organisms` | list | None | List of organism ontology IDs to restrict processing |

### Common Usage Patterns

```python
# Standard preprocessing for most tasks
preprocessor = Preprocessor(
    force_preprocess=True,
    skip_validate=True,
    is_symbol=False,
    do_postp=False
)

# Preprocessing for metacell-based models
preprocessor = Preprocessor(
    force_preprocess=True,
    skip_validate=True,
    is_symbol=False,
    do_postp=model.expr_emb_style == "metacell"
)

# Preprocessing with gene symbol conversion
preprocessor = Preprocessor(
    force_preprocess=True,
    skip_validate=True,
    is_symbol=True,
    do_postp=False
)
```

**Sources**: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:289-296](), [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:346-351]()

## Gene Vocabulary Alignment

A critical preprocessing step is aligning the dataset's gene vocabulary with the model's expected vocabulary. This ensures all genes the model was trained on are present in the input data.

```mermaid
graph LR
    subgraph "Input Dataset"
        InputGenes["Dataset Genes<br/>~15k-30k genes<br/>Organism-specific"]
    end
    
    subgraph "Gene Ontology Processing"
        CheckOntology["Check Against<br/>lamindb Ontology"]
        IdentifyUnknown["Identify Unknown Genes<br/>Not in ontology"]
        RemoveUnknown["Remove Unknown Genes"]
        CheckDuplicates["Check for Duplicates<br/>By ensembl_gene_id"]
        RemoveDups["Remove Duplicates<br/>Keep first occurrence"]
    end
    
    subgraph "Model Vocabulary"
        ModelVocab["Model Gene Vocabulary<br/>~70k genes (human)<br/>~57k genes (mouse)<br/>load_genes() function"]
    end
    
    subgraph "Padding"
        IdentifyMissing["Identify Missing Genes<br/>In model but not dataset"]
        AddZeros["Add Zero Columns<br/>For missing genes"]
        Reorder["Reorder to Match<br/>Model vocabulary order"]
    end
    
    Output["Aligned Gene Matrix<br/>Full vocabulary<br/>70,116 genes (human)"]
    
    InputGenes --> CheckOntology
    CheckOntology --> IdentifyUnknown
    IdentifyUnknown --> RemoveUnknown
    RemoveUnknown --> CheckDuplicates
    CheckDuplicates --> RemoveDups
    
    RemoveDups --> IdentifyMissing
    ModelVocab --> IdentifyMissing
    IdentifyMissing --> AddZeros
    AddZeros --> Reorder
    Reorder --> Output
```

**Diagram: Gene Vocabulary Alignment Process**

The alignment process ensures compatibility between dataset genes and model vocabulary by removing unknown genes, handling duplicates, and padding with zeros for missing genes.

### Vocabulary Statistics from Notebooks

From preprocessing outputs observed in the notebooks:

- Human datasets typically expand from ~35k-40k input genes to **70,116 genes** after alignment
- Mouse datasets expand to **57,066 genes** after alignment
- The preprocessing typically adds **30k-45k missing genes** as zero-filled columns
- Unknown genes (not in ontology) are removed: typically **0-255 genes**

**Sources**: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:474-490](), [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:183-211]()

## Quality Control and Filtering

The preprocessor performs comprehensive quality control to identify problematic cells:

### QC Metrics Computed

```mermaid
graph TD
    subgraph "Count-Based Metrics"
        NNZ["nnz<br/>Number non-zero genes"]
        NGenes["n_genes_by_counts<br/>Genes with counts"]
        TotalCounts["total_counts<br/>Library size"]
        TopGenes["pct_counts_in_top_20_genes<br/>Concentration metric"]
    end
    
    subgraph "Mitochondrial Metrics"
        MTCounts["total_counts_mt<br/>MT gene expression"]
        MTPercent["pct_counts_mt<br/>% MT expression"]
        MTOutlier["mt_outlier<br/>Boolean flag"]
    end
    
    subgraph "Ribosomal Metrics"
        RiboCounts["total_counts_ribo<br/>Ribosomal expression"]
        RiboPercent["pct_counts_ribo<br/>% Ribosomal"]
    end
    
    subgraph "Hemoglobin Metrics"
        HbCounts["total_counts_hb<br/>Hemoglobin expression"]
        HbPercent["pct_counts_hb<br/>% Hemoglobin"]
    end
    
    subgraph "Outlier Detection"
        MADThreshold["MAD-Based Thresholds<br/>Median ± 5*MAD"]
        DetectOutliers["Detect Outliers<br/>Multiple criteria"]
        FlagCells["adata.obs['outlier']<br/>Boolean column"]
    end
    
    RawData["Raw Expression Matrix"] --> NNZ
    RawData --> NGenes
    RawData --> TotalCounts
    RawData --> TopGenes
    
    RawData --> MTCounts
    MTCounts --> MTPercent
    MTPercent --> MTOutlier
    
    RawData --> RiboCounts
    RawData --> HbCounts
    
    NNZ --> MADThreshold
    TotalCounts --> MADThreshold
    MTPercent --> MADThreshold
    MADThreshold --> DetectOutliers
    MTOutlier --> DetectOutliers
    DetectOutliers --> FlagCells
```

**Diagram: Quality Control Metrics and Outlier Detection**

### Outlier Detection Criteria

The preprocessor uses Median Absolute Deviation (MAD) to detect outliers:

1. **Count outliers**: Cells with `log1p_total_counts` outside median ± 5*MAD
2. **Gene outliers**: Cells with `log1p_n_genes_by_counts` outside median ± 5*MAD  
3. **Mitochondrial outliers**: Cells with high MT percentage (organism-specific thresholds)

### Example QC Output

From notebook preprocessing output:
```
starting QC
Seeing 24011 outliers (46.59% of total dataset):
done
```

The preprocessor flags outliers but **does not remove them by default**, allowing downstream tasks to handle outlier filtering based on specific requirements.

**Sources**: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:354-367](), [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:183-211]()

## Normalization

The preprocessor applies standard single-cell normalization:

### Normalization Steps

1. **Library Size Normalization**: Divide each cell's counts by its total count
2. **Scaling**: Multiply by a scale factor (typically 10,000 or median total counts)
3. **Log Transformation**: Apply `log1p(x)` = `log(x + 1)` transformation
4. **Storage**: Save normalized values in `adata.layers['norm']`

### Normalization Formula

For each cell $i$ and gene $j$:

$$X_{norm}[i,j] = \log(1 + \frac{X_{raw}[i,j]}{\sum_k X_{raw}[i,k]} \times \text{scale\_factor})$$

Where the scale factor ensures normalized counts are on a comparable scale across cells.

### Observed Preprocessing Statistics

From notebook outputs, typical preprocessing produces:

| Dataset | Input Cells | Output Cells | Outliers | Mean Total Counts (pre) |
|---------|-------------|--------------|----------|------------------------|
| Retina | 51,531 | 51,531 | 46.59% | 3,727.89 |
| Glioblastoma | 49,417 | 49,417 | 20.60% | 1,353,725.5 |
| Cross-species | 27,200 | 27,200 | 8.02% | N/A |

**Sources**: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:354-368](), [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:183-211]()

## Post-Processing for Metacell Models

When `do_postp=True`, the preprocessor performs additional computations required for metacell-based expression encoders:

### PCA Computation

```python
# Compute PCA on normalized expression
sc.pp.pca(adata, n_comps=50)
# Stores result in adata.obsm['X_pca']
```

The PCA embedding provides a lower-dimensional representation used for efficient neighbor computation.

### KNN Graph Construction

```python
# Compute KNN graph using PCA representation
sc.pp.neighbors(adata, use_rep='X_pca')
# Stores connectivity in adata.obsp['connectivities']
# Stores distances in adata.obsp['distances']
```

The KNN graph is used by the metacell expression encoder to aggregate information from neighboring cells, as controlled by the model's `expr_emb_style` parameter.

### Usage Example

```python
# Check if model requires post-processing
preprocessor = Preprocessor(
    force_preprocess=True,
    skip_validate=True,
    is_symbol=False,
    do_postp=model.expr_emb_style == "metacell"
)

adata = preprocessor(adata)

# If metacell model, KNN graph is available
if model.expr_emb_style == "metacell":
    sc.pp.neighbors(adata, use_rep="X_pca")
```

**Sources**: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:289-301](), [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:346-351]()

## Integration with Data Loading

The preprocessor integrates seamlessly with the data loading pipeline:

```mermaid
graph LR
    subgraph "Data Acquisition"
        Source["Data Source<br/>CellXGene, lamindb<br/>.h5ad files"]
        Load["sc.read() or<br/>ln.Artifact.load()"]
    end
    
    subgraph "Preprocessing"
        Preprocess["Preprocessor<br/>scdataloader"]
        ValidateOrg["Validate Organism<br/>Check organism_ontology_term_id"]
        AddOrganism["Add Organism if Missing<br/>Default: NCBITaxon:9606"]
    end
    
    subgraph "Dataset Creation"
        SimpleDataset["SimpleAnnDataset<br/>scdataloader"]
        AddKNN["Optional: Add KNN<br/>withknn decorator"]
    end
    
    subgraph "Batching"
        Collator["Collator<br/>Batch and pad"]
        Encode["Encode metadata<br/>Cell type, etc"]
    end
    
    Model["scPRINT2 Model<br/>Forward pass"]
    
    Source --> Load
    Load --> Preprocess
    Preprocess --> ValidateOrg
    ValidateOrg --> AddOrganism
    AddOrganism --> SimpleDataset
    SimpleDataset --> AddKNN
    AddKNN --> Collator
    Collator --> Encode
    Encode --> Model
```

**Diagram: Preprocessing in the Data Pipeline**

### Organism Ontology Handling

The preprocessor expects an `organism_ontology_term_id` column in `adata.obs`:

```python
# Check for organism ID
if "organism_ontology_term_id" not in adata.obs.columns:
    # Default to human if missing
    adata.obs["organism_ontology_term_id"] = "NCBITaxon:9606"
    is_symbol = True  # Assume gene symbols need conversion
```

Common organism IDs:
- **Human**: `NCBITaxon:9606`
- **Mouse**: `NCBITaxon:10090`
- **Cat**: `NCBITaxon:9685`
- **Tiger**: `NCBITaxon:74533`

**Sources**: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:274-297](), [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:444-467]()

## Preprocessing Output Structure

After preprocessing, the AnnData object contains:

### `.obs` (Cell Metadata)

| Column | Description |
|--------|-------------|
| `organism_ontology_term_id` | Organism identifier |
| `nnz` | Number of non-zero genes |
| `n_genes_by_counts` | Genes with counts > 0 |
| `log1p_n_genes_by_counts` | Log-transformed gene count |
| `total_counts` | Library size (UMI count) |
| `log1p_total_counts` | Log-transformed total counts |
| `pct_counts_in_top_20_genes` | Expression concentration |
| `total_counts_mt` | Mitochondrial counts |
| `pct_counts_mt` | Mitochondrial percentage |
| `total_counts_ribo` | Ribosomal counts |
| `pct_counts_ribo` | Ribosomal percentage |
| `total_counts_hb` | Hemoglobin counts |
| `pct_counts_hb` | Hemoglobin percentage |
| `outlier` | Boolean outlier flag |
| `mt_outlier` | Boolean MT outlier flag |

### `.var` (Gene Metadata)

| Column | Description |
|--------|-------------|
| `ensembl_gene_id` | Ensembl gene identifier |
| `symbol` | Gene symbol |
| `organism_id` | Organism ID |
| `mt` | Mitochondrial gene flag |
| `ribo` | Ribosomal gene flag |
| `hb` | Hemoglobin gene flag |
| `n_cells_by_counts` | Cells expressing gene |
| `mean_counts` | Mean expression |
| `pct_dropout_by_counts` | Dropout percentage |

### `.layers`

- `norm`: Normalized log-transformed expression

### `.obsm` (Optional, if `do_postp=True`)

- `X_pca`: PCA embedding (50 components)

### `.obsp` (Optional, if `do_postp=True`)

- `connectivities`: KNN graph connectivity matrix
- `distances`: KNN graph distance matrix

### `.uns`

- `unseen_genes`: List of genes not in original dataset but added during alignment

**Sources**: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:354-368](), [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:183-211]()

## Special Cases and Considerations

### Symbol vs Ensembl ID Handling

When `is_symbol=True`, the preprocessor expects gene names as symbols (e.g., "TP53") rather than Ensembl IDs (e.g., "ENSG00000141510"). This is common for:

- Publicly available datasets without Ensembl annotations
- Legacy datasets with only gene symbols
- Cross-platform data integration

The preprocessor automatically converts symbols to Ensembl IDs using the lamindb gene ontology.

### Multi-Organism Support

The preprocessor handles multiple organisms in a single dataset:

```python
# Concatenate datasets from different organisms
da = sc.concat([cat_data, tiger_data])
da.obs = da.obs.reset_index(drop=True)

# Set all to mouse for cross-species embedding
da.obs["organism_ontology_term_id"] = "NCBITaxon:10090"

preprocessor = Preprocessor(
    is_symbol=True,
    force_preprocess=True,
    skip_validate=True
)
adata = preprocessor(da)
```

This approach is used for cross-species analysis where data from different organisms is mapped to a common reference organism's gene vocabulary.

### Sparse Matrix Compatibility

The preprocessor maintains sparse matrix formats when possible to conserve memory:

```python
# Input is often sparse
import scipy.sparse
da.X = scipy.sparse.csr_matrix(da.X)

# Preprocessor preserves sparsity where appropriate
# Dense operations (normalization, log) are performed efficiently
```

For large datasets with millions of cells, sparse matrix handling is critical for memory efficiency.

**Sources**: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:444-490](), [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:116-129]()

## Performance Characteristics

Based on notebook execution times:

- **Small datasets** (~3-5k cells): < 5 seconds
- **Medium datasets** (~50k cells): 10-30 seconds  
- **Large datasets** (>100k cells): 1-5 minutes

The majority of time is spent on:
1. Gene vocabulary alignment (I/O operations with lamindb)
2. Quality control metric computation
3. Sparse matrix operations during normalization

### Memory Usage

Peak memory usage scales with:
- Number of cells (N)
- Number of genes in model vocabulary (G, typically 60k-70k)
- Approximately: **N × G × 4 bytes** for dense operations
- Much lower for sparse matrices: **N × K × 8 bytes** where K = average non-zero genes per cell

**Sources**: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:354-368](), [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:183-211]()

---
# Denoising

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

This document describes the **Denoiser** task in scPRINT-2, which performs expression denoising and enhancement on single-cell RNA-seq data. Denoising increases the resolution of scRNA-seq profiles by predicting higher-quality gene expression values from noisy or low-coverage measurements. This capability is particularly valuable for datasets with low sequencing depth, high dropout rates, or technical noise.

For related functionality, see:
- Cell embedding generation: [#5.2](#5.2)
- Missing value imputation for spatial data: [#5.4](#5.4)
- Fine-tuning strategies: [#6.3](#6.3)

## Overview

The denoising approach in scPRINT-2 uses a **dropout-based uncertainty estimation** strategy combined with **depth multiplication** to generate enhanced expression profiles. The model is trained to reconstruct full-depth expression from artificially downsampled data, learning to denoise technical noise and biological variance. During inference, the Denoiser can:

1. Downsample input expression data to simulate lower coverage
2. Predict expression at a higher depth than the input
3. Compare reconstruction quality against the original full-depth data
4. Optionally incorporate K-nearest neighbor (KNN) information for context-aware denoising

The key innovation is that scPRINT-2 learns robust representations across various sequencing depths during pre-training, enabling it to "fill in" missing or noisy measurements in a biologically informed manner.

**Sources:** [README.md:25-26](), [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:1-84]()

## Denoiser Task Architecture

```mermaid
graph TB
    subgraph "Input Data"
        AnnData["AnnData Object<br/>Raw counts + metadata"]
        Organism["organism_ontology_term_id"]
    end
    
    subgraph "Preprocessing"
        Preprocessor["Preprocessor<br/>scdataloader.Preprocessor"]
        FilterGenes["Filter and align<br/>to gene vocabulary"]
        Normalize["Optional normalization"]
        KNN["Optional KNN<br/>computation"]
    end
    
    subgraph "Denoiser Task"
        DenoiserClass["Denoiser<br/>scprint2.tasks.Denoiser"]
        Config["Configuration:<br/>- downsample_expr<br/>- predict_depth_mult<br/>- max_len<br/>- batch_size"]
        Downsampling["Downsample<br/>downsample_profile()"]
        Dataset["SimpleAnnDataset<br/>+ Collator"]
        DataLoader["DataLoader<br/>batching"]
    end
    
    subgraph "Model Inference"
        scPRINT["scPRINT2 Model<br/>Forward pass"]
        ExprDecoder["Expression Decoder<br/>ZINB parameters"]
        Output["μ, θ, π<br/>predictions"]
    end
    
    subgraph "Post-processing"
        ApplyZero["apply_zero_pred<br/>Zero masking"]
        Metrics["Compute metrics:<br/>- reco2full<br/>- noisy2full<br/>- cell_wise"]
        OutputAnnData["Denoised AnnData<br/>.layers: mu, theta, pi"]
    end
    
    AnnData --> Preprocessor
    Organism --> Preprocessor
    Preprocessor --> FilterGenes
    FilterGenes --> Normalize
    Normalize --> KNN
    KNN --> DenoiserClass
    
    DenoiserClass --> Config
    Config --> Downsampling
    Downsampling --> Dataset
    Dataset --> DataLoader
    DataLoader --> scPRINT
    
    scPRINT --> ExprDecoder
    ExprDecoder --> Output
    Output --> ApplyZero
    ApplyZero --> Metrics
    Metrics --> OutputAnnData
```

**Diagram: Denoiser Task Architecture and Data Flow**

The `Denoiser` class orchestrates the entire denoising pipeline, from data preparation through model inference to output generation. It wraps the scPRINT2 model with task-specific logic for downsampling, batching, and evaluation.

**Sources:** [tests/test_base.py:55-68](), [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:303-315]()

## Key Components and Code Entities

```mermaid
graph LR
    subgraph "Task Layer"
        Denoiser["Denoiser<br/>scprint2.tasks.Denoiser"]
        DenoiserInit["__init__()<br/>Configure parameters"]
        DenoiserCall["__call__()<br/>Execute denoising"]
    end
    
    subgraph "Data Processing"
        SimpleAnnDataset["SimpleAnnDataset<br/>scdataloader"]
        Collator["Collator<br/>scdataloader"]
        downsample_profile["downsample_profile()<br/>scprint2.model.utils"]
    end
    
    subgraph "Model Components"
        scPRINT2Model["scPRINT2<br/>scprint2.model.model"]
        expr_decoder["expr_decoder<br/>Decoder layer"]
        ZINB["ZINB parameters<br/>mu, theta, pi"]
    end
    
    subgraph "Evaluation"
        spearmanr["spearmanr()<br/>scipy.stats"]
        plot_cell_depth["plot_cell_depth_wise_corr_improvement()<br/>scprint2.tasks.denoise"]
    end
    
    subgraph "Utilities"
        withknn["withknn decorator<br/>Optional KNN support"]
        Preprocessor["Preprocessor<br/>scdataloader"]
    end
    
    DenoiserInit --> downsample_expr["downsample_expr<br/>parameter"]
    DenoiserInit --> predict_depth_mult["predict_depth_mult<br/>parameter"]
    DenoiserInit --> max_len["max_len<br/>parameter"]
    
    DenoiserCall --> downsample_profile
    DenoiserCall --> SimpleAnnDataset
    SimpleAnnDataset --> Collator
    Collator --> scPRINT2Model
    
    scPRINT2Model --> expr_decoder
    expr_decoder --> ZINB
    
    DenoiserCall --> spearmanr
    DenoiserCall --> plot_cell_depth
    
    withknn -.optional.-> DenoiserCall
    Preprocessor -.preprocessing.-> DenoiserCall
```

**Diagram: Code Entities and Their Relationships**

This diagram maps the natural language concepts to specific classes, functions, and parameters in the codebase that implement the denoising functionality.

**Sources:** [tests/test_base.py:55-68](), [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:70-74]()

## Configuration Parameters

The `Denoiser` task accepts the following key parameters:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `downsample_expr` | float | 0.7 | Fraction of counts to keep during downsampling (0.1-0.9). Lower values simulate lower sequencing depth. |
| `predict_depth_mult` | int/float | 10 | Multiplier for predicted depth relative to input. Higher values predict higher-coverage expression. |
| `max_len` | int | 1000-8000 | Maximum number of genes to include per cell. Depends on sequencing depth. |
| `max_cells` | int | 1000000 | Maximum number of cells to process. Set high to process entire dataset. |
| `batch_size` | int | 20 | Number of cells per batch during inference. |
| `num_workers` | int | 8 | Number of workers for data loading. |
| `apply_zero_pred` | bool | True | Whether to apply zero masking to predictions based on input. |
| `additional_info` | bool | False | Whether to return additional metrics and metadata. |
| `use_knn` | bool | False | Whether to incorporate K-nearest neighbor information (requires metacell mode). |

### Parameter Selection Guidelines

- **`downsample_expr`**: Set to 0.7-0.9 for modest denoising, 0.3-0.5 for aggressive denoising of very sparse data, or 1.0 for no artificial downsampling (model still denoises technical noise).
- **`predict_depth_mult`**: Set to 5-10 for most applications. Higher values (>10) can be used when input depth is very low, but may introduce artifacts.
- **`max_len`**: Use 1000-2000 for 10x data (low depth), 4000-6000 for Smart-seq2 (high depth), 8000+ for Smart-seq3 or similar ultra-high-depth protocols.
- **`use_knn`**: Only works with models trained in metacell mode (`expr_emb_style == "metacell"`). Requires pre-computed PCA and neighbors in the AnnData object.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:303-313](), [tests/test_base.py:55-63]()

## Denoising Workflow

```mermaid
sequenceDiagram
    participant User
    participant Denoiser
    participant downsample_profile
    participant Dataset
    participant Model
    participant Decoder
    participant Metrics
    
    User->>Denoiser: denoiser(model, adata)
    Denoiser->>Denoiser: Validate parameters
    
    alt downsample_expr < 1.0
        Denoiser->>downsample_profile: Downsample expression
        downsample_profile-->>Denoiser: Downsampled counts
        Note over Denoiser: Store original as ground truth
    end
    
    Denoiser->>Dataset: Create SimpleAnnDataset
    Dataset->>Dataset: Sample genes (max_len)
    Dataset->>Dataset: Add KNN if use_knn=True
    Dataset-->>Denoiser: Dataset ready
    
    loop For each batch
        Denoiser->>Model: Forward pass
        Model->>Decoder: Generate ZINB parameters
        Decoder-->>Model: μ, θ, π
        Model-->>Denoiser: Predictions
        
        alt apply_zero_pred=True
            Denoiser->>Denoiser: Mask zeros from input
        end
        
        Denoiser->>Denoiser: Accumulate predictions
    end
    
    Denoiser->>Metrics: Compute correlations
    Metrics->>Metrics: reco2full (predicted vs original)
    Metrics->>Metrics: noisy2full (downsampled vs original)
    Metrics->>Metrics: cell_wise correlations
    Metrics-->>Denoiser: Metric dictionary
    
    Denoiser->>Denoiser: Create output AnnData
    Note over Denoiser: .layers['scprint_mu']<br/>.layers['scprint_theta']<br/>.layers['scprint_pi']
    
    Denoiser-->>User: metrics, indices, denoised_adata
```

**Diagram: Denoising Execution Sequence**

This sequence diagram illustrates the step-by-step execution flow when the Denoiser is called, showing how data is downsampled, processed through the model, and evaluated.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:203-315]()

## Downsampling and Prediction Strategy

The denoising process uses a **validate-then-predict** approach:

1. **Downsampling Phase** (if `downsample_expr` < 1.0):
   - The input expression matrix is artificially downsampled using binomial sampling via `downsample_profile()`
   - This simulates lower sequencing depth or higher dropout
   - The original full-depth data is retained as ground truth for evaluation
   - Example: With `downsample_expr=0.7`, each count has a 70% probability of being retained

2. **Prediction Phase**:
   - The model processes the downsampled (or original) data
   - `predict_depth_mult` scales the target sequencing depth
   - The expression decoder outputs ZINB distribution parameters: μ (mean), θ (dispersion), π (zero-inflation)
   - These parameters define a probabilistic model of the denoised expression

3. **Evaluation Phase**:
   - **reco2full**: Spearman correlation between predicted μ and original full-depth expression (primary metric)
   - **noisy2full**: Spearman correlation between downsampled input and original (baseline)
   - **Improvement**: The difference `reco2full - noisy2full` quantifies denoising effectiveness

The key insight is that `reco2full > noisy2full` indicates the model successfully recovered information lost during downsampling, demonstrating true denoising capability rather than simple smoothing.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:70-74](), [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:403-407]()

## Evaluation Metrics

The Denoiser computes several correlation-based metrics to assess denoising quality:

### Global Metrics

| Metric | Description | Interpretation |
|--------|-------------|----------------|
| `reco2full` | Spearman correlation between predicted μ and original expression (across all cells and genes) | Overall reconstruction quality. Higher is better. |
| `noisy2full` | Spearman correlation between downsampled input and original expression | Baseline quality before denoising. |
| `improvement` | `reco2full - noisy2full` | Net benefit of denoising. Positive values indicate successful denoising. |

### Cell-wise Metrics

| Metric | Description | Use Case |
|--------|-------------|----------|
| `cell_wise_w_zero` | Per-cell correlation between predicted and original (including zeros) | Assess denoising quality for individual cells. |
| `cell_wise_to_noisy` | Per-cell correlation between predicted and downsampled | Check if model is overly smoothing. |

### Depth-wise Analysis

The notebook [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:407]() shows a depth-stratified analysis using `plot_cell_depth_wise_corr_improvement()`, which bins cells by their sequencing depth and plots correlation improvement within each bin. This reveals:
- Low-depth cells benefit most from denoising (highest improvement)
- High-depth cells show smaller but still positive improvements
- Validates that the model adapts to varying input quality

**Sources:** [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:403-410](), [tests/test_base.py:68]()

## Usage Examples

### Programmatic Usage

```python
from scprint2 import scPRINT2
from scprint2.tasks import Denoiser
from scdataloader import Preprocessor
import scanpy as sc

# Load and preprocess data
adata = sc.read_h5ad("my_data.h5ad")
adata.obs["organism_ontology_term_id"] = "NCBITaxon:9606"

preprocessor = Preprocessor(
    force_preprocess=True,
    skip_validate=True,
    do_postp=False  # Set to True if using KNN
)
adata = preprocessor(adata)

# Load model
model = scPRINT2.load_from_checkpoint(
    "v2-medium.ckpt",
    precpt_gene_emb=None
)

# Configure denoiser
denoiser = Denoiser(
    batch_size=20,
    max_len=5000,
    max_cells=1_000_000,
    num_workers=8,
    predict_depth_mult=10,
    downsample_expr=0.7,
    additional_info=True,
    apply_zero_pred=True
)

# Run denoising
metrics, random_indices, denoised_adata = denoiser(model, adata)

print(f"Reconstruction quality: {metrics['reco2full']:.3f}")
print(f"Input quality: {metrics['noisy2full']:.3f}")
print(f"Improvement: {metrics['reco2full'] - metrics['noisy2full']:.3f}")
```

**Sources:** [tests/test_base.py:55-68](), [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:303-315]()

### Command-Line Interface

```bash
# Basic denoising
scprint2 denoise \
    --adata my_human_anndata.h5ad \
    --ckpt_path v2-medium.ckpt \
    --species "NCBITaxon:9606" \
    --output_filename denoised.h5ad

# Advanced options (via predict command)
scprint2 predict \
    --config config/denoise.yml \
    --ckpt_path v2-medium.ckpt \
    --adata.path my_data.h5ad \
    --task.downsample_expr 0.5 \
    --task.predict_depth_mult 15 \
    --task.max_len 6000
```

The CLI automatically handles preprocessing, model loading, and output saving. Configuration files can specify all parameters for reproducibility.

**Sources:** [README.md:257-261](), [README.md:303-304]()

## Output Format

The Denoiser returns a tuple of three elements:

1. **`metrics`** (dict): Dictionary containing correlation metrics and optional additional information
   - `reco2full`: Global reconstruction quality
   - `noisy2full`: Global input quality
   - `cell_wise_w_zero`: Per-cell reconstruction correlation
   - `cell_wise_to_noisy`: Per-cell input correlation

2. **`random_indices`** (array): Indices of cells that were processed (useful when max_cells < total cells)

3. **`denoised_adata`** (AnnData): AnnData object with denoised predictions in `.layers`:
   - `scprint_mu`: Predicted mean expression (primary denoised output)
   - `scprint_theta`: Predicted dispersion parameter
   - `scprint_pi`: Predicted zero-inflation probability

### Using Denoised Output

The denoised expression is stored as a **dense matrix** in `.layers['scprint_mu']`. To use it:

```python
# Replace X with denoised expression
adata.X = denoised_adata.layers['scprint_mu']

# Or work with it as a layer
sc.pp.log1p(denoised_adata, layer='scprint_mu')
sc.pp.highly_variable_genes(denoised_adata, layer='scprint_mu')

# Extract for downstream analysis
denoised_expr = denoised_adata.layers['scprint_mu']
```

The ZINB parameters (θ and π) can be used for uncertainty quantification or probabilistic downstream analyses.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:399-410](), [tests/test_base.py:64-68]()

## KNN-Enhanced Denoising

When `use_knn=True`, the Denoiser incorporates information from K-nearest neighbors to provide **context-aware denoising**. This requires:

1. Model trained with `expr_emb_style="metacell"`
2. Pre-computed PCA and neighbors in the AnnData object:
   ```python
   sc.pp.neighbors(adata, use_rep="X_pca")
   ```

The KNN graph provides local context that helps the model distinguish biological variation from technical noise. For example, if a gene is consistently expressed in a cell's neighbors, the model is more likely to predict non-zero expression even if the observed count is zero.

This mode is particularly effective for:
- Ultra-sparse data (e.g., 10x Chromium with <500 UMIs/cell)
- Datasets with high biological heterogeneity
- Spatial transcriptomics data where spatial neighbors provide context

**Sources:** [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:299-302](), [tests/test_base.py:62-63]()

## Performance Characteristics

Based on the test dataset in [tests/test_base.py]() and benchmarking notebooks:

- **Speed**: ~10-50 cells/second (depends on GPU, batch size, max_len)
- **Memory**: Peak GPU memory scales with `batch_size * max_len`
  - 10GB GPU: batch_size=10, max_len=2000
  - 24GB GPU: batch_size=30, max_len=5000
  - 80GB GPU: batch_size=100, max_len=10000
- **Quality**: Typical improvements of 0.1-0.3 in Spearman correlation for downsampled data
- **Assertion**: The test enforces `metrics["reco2full"] - metrics["noisy2full"] > 0` to verify denoising effectiveness

For production use with large datasets (>100k cells), consider processing in chunks by setting `max_cells` to a manageable value and running multiple passes.

**Sources:** [tests/test_base.py:55-68](), [README.md:436-441]()

---

**Sources:** [README.md:25-26](), [tests/test_base.py:55-68](), [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:1-410](), [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb:37-74]()

---
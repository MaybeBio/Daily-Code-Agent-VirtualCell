# Denoising Tutorial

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

This tutorial demonstrates how to use scPRINT-2's denoising capabilities to enhance the quality of single-cell RNA-seq expression data. Denoising increases data resolution by reducing technical noise and predicting more accurate expression values, especially for lowly-expressed genes. This page provides a step-by-step guide to applying the `Denoiser` task, configuring parameters, and evaluating results.

For information about imputation of missing genes (e.g., spatial transcriptomics panels), see the Imputation task documentation ([5.4](#5.4)). For general task system architecture, see Task System ([5](#5)).

Sources: [README.md:25-26](), [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:1-85]()

---

## What is Denoising?

Denoising in scPRINT-2 is a self-supervised task that enhances raw count data by:
1. **Downsampling** the input expression to simulate noisier data
2. **Reconstructing** the original expression using the model
3. **Predicting** at a higher depth to improve signal-to-noise ratio

The model learns to denoise by comparing its reconstruction against the original data, producing expression estimates with reduced technical noise and improved accuracy.

**Key capabilities:**
- Increases resolution of scRNA-seq data
- Reduces dropout effects and technical variability  
- Improves detection of lowly-expressed genes
- Generates ZINB (Zero-Inflated Negative Binomial) parameters: μ (mean), θ (dispersion), π (zero-inflation)

Sources: [README.md:14-16](), [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:1-25]()

---

## Denoising Workflow

```mermaid
graph TB
    subgraph "Input Data"
        RawData["Raw AnnData<br/>Raw counts matrix"]
        Metadata["Cell Metadata<br/>organism_ontology_term_id"]
    end
    
    subgraph "Preprocessing"
        Preprocessor["Preprocessor<br/>scdataloader.Preprocessor"]
        AddGenes["Add Missing Genes<br/>Align to model vocabulary"]
        Normalize["Normalize & Filter<br/>QC, outlier removal"]
        KNN["Compute KNN<br/>Optional for metacell"]
    end
    
    subgraph "Denoiser Configuration"
        DenoiserParams["Denoiser Parameters"]
        DownsampleExpr["downsample_expr<br/>0.1-0.9 (dropout ratio)"]
        PredictDepth["predict_depth_mult<br/>Depth multiplier (e.g., 10x)"]
        MaxLen["max_len<br/>Gene subset size"]
        BatchSize["batch_size<br/>Cells per batch"]
        UseKNN["use_knn<br/>Use metacell features"]
    end
    
    subgraph "Model Inference"
        LoadModel["Load scPRINT2<br/>from checkpoint"]
        Downsample["Downsample Expression<br/>Apply dropout mask"]
        Forward["Model Forward Pass<br/>Transformer inference"]
        Decode["Expression Decoder<br/>ZINB parameters μ, θ, π"]
    end
    
    subgraph "Output & Evaluation"
        DenoisedAdata["Denoised AnnData<br/>.layers['scprint_mu']<br/>.layers['scprint_theta']<br/>.layers['scprint_pi']"]
        Metrics["Correlation Metrics<br/>reco2full, noisy2full<br/>cell_wise correlations"]
        DepthPlots["Depth-wise Analysis<br/>Improvement vs depth"]
    end
    
    RawData --> Preprocessor
    Metadata --> Preprocessor
    Preprocessor --> AddGenes
    AddGenes --> Normalize
    Normalize --> KNN
    
    DenoiserParams --> DownsampleExpr
    DenoiserParams --> PredictDepth
    DenoiserParams --> MaxLen
    DenoiserParams --> BatchSize
    DenoiserParams --> UseKNN
    
    KNN --> Downsample
    LoadModel --> Forward
    DownsampleExpr --> Downsample
    PredictDepth --> Decode
    Downsample --> Forward
    Forward --> Decode
    
    Decode --> DenoisedAdata
    DenoisedAdata --> Metrics
    DenoisedAdata --> DepthPlots
```

**Denoising Pipeline Overview**: Raw data flows through preprocessing (gene alignment, normalization, QC), then the Denoiser applies controlled downsampling before model inference. The output includes ZINB parameters and evaluation metrics comparing reconstructed vs original expression.

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:59-315](), [tests/test_base.py:55-68]()

---

## Prerequisites

Before running the denoising tutorial, ensure you have:

1. **scPRINT-2 installed** with required dependencies:
   ```bash
   uv pip install scprint2
   ```

2. **lamindb initialized** for biological ontologies:
   ```bash
   lamin init --storage ./testdb --name test --modules bionty
   ```

3. **Model checkpoint downloaded** from Hugging Face:
   ```bash
   hf download jkobject/scPRINT v2-medium.ckpt --local-dir .
   ```

4. **Input data requirements**:
   - AnnData object with raw counts
   - `organism_ontology_term_id` in `.obs` (e.g., "NCBITaxon:9606" for human)
   - Gene identifiers as ENSEMBL IDs or HUGO symbols in `.var.index`

Sources: [README.md:121-175](), [README.md:361-370]()

---

## Key Code Entities

| Entity | Type | Location | Purpose |
|--------|------|----------|---------|
| `Denoiser` | Class | `scprint2.tasks` | Main denoising task class |
| `scPRINT2` | Class | `scprint2.model.model` | Foundation model |
| `Preprocessor` | Class | `scdataloader` | Data preprocessing pipeline |
| `downsample_profile` | Function | `scprint2.model.utils` | Applies expression downsampling |
| `plot_cell_depth_wise_corr_improvement` | Function | `scprint2.tasks.denoise` | Visualizes depth-dependent improvements |

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:70-74](), [tests/test_base.py:15]()

---

## Data Preparation

### Loading Data

The denoising tutorial supports any AnnData object with raw counts. Example datasets from the notebook:

```python
import scanpy as sc
from scdataloader import Preprocessor

# Load example dataset
adata = sc.read(
    "retina.h5ad",
    backup_url="https://datasets.cellxgene.cziscience.com/53bd4177-79c6-40c8-b84d-ff300dcf1b5b.h5ad"
)

# Ensure organism metadata exists
if "organism_ontology_term_id" not in adata.obs.columns:
    adata.obs["organism_ontology_term_id"] = "NCBITaxon:9606"  # Human
```

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:242-280]()

### Preprocessing

The `Preprocessor` aligns data to scPRINT-2's gene vocabulary:

```python
preprocessor = Preprocessor(
    force_preprocess=True,
    skip_validate=True,
    is_symbol=False,  # True if using gene symbols instead of ENSEMBL
    do_postp=False,   # True if using metacell mode
)
adata = preprocessor(adata)
```

**Preprocessing steps** [scdataloader/preprocessor.py]():
1. Validates raw counts
2. Removes non-primary cells and duplicates
3. Adds missing genes from model vocabulary (~34k genes added typically)
4. Performs quality control (outlier detection, MT/ribo content)
5. Optionally computes PCA and KNN for metacell features

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:289-297](), [tests/test_base.py:42-46]()

---

## Model Loading

Load a pretrained scPRINT-2 checkpoint:

```python
from scprint2 import scPRINT2

model = scPRINT2.load_from_checkpoint(
    "v2-medium.ckpt",
    precpt_gene_emb=None,  # Gene embeddings stored in checkpoint
    gene_pos_file=None,    # Gene positions stored in checkpoint
)
model = model.to("cuda")  # Move to GPU
```

**Available model sizes**:
- `18hebyht-final-small.ckpt`: ~90M parameters
- `v2-medium.ckpt`: ~400M parameters
- Larger models from scPRINT-1 (up to 1.6B)

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:107-162](), [tests/test_base.py:48-54]()

---

## Denoiser Configuration

```mermaid
graph LR
    subgraph "Core Parameters"
        DownsampleExpr["downsample_expr<br/>float (0.0-1.0)<br/>Controls input noise"]
        PredictDepth["predict_depth_mult<br/>float > 0<br/>Output depth multiplier"]
        MaxLen["max_len<br/>int<br/>Max genes per forward"]
    end
    
    subgraph "Data Parameters"
        MaxCells["max_cells<br/>int<br/>Cells to denoise"]
        BatchSize["batch_size<br/>int<br/>Batch size"]
        NumWorkers["num_workers<br/>int<br/>DataLoader workers"]
    end
    
    subgraph "Advanced Options"
        UseKNN["use_knn<br/>bool<br/>Use metacell features"]
        ApplyZeroPred["apply_zero_pred<br/>bool<br/>Zero masking strategy"]
        AdditionalInfo["additional_info<br/>bool<br/>Return extra metrics"]
    end
    
    DownsampleExpr --> DenoiserInit["Denoiser(...)"]
    PredictDepth --> DenoiserInit
    MaxLen --> DenoiserInit
    MaxCells --> DenoiserInit
    BatchSize --> DenoiserInit
    NumWorkers --> DenoiserInit
    UseKNN --> DenoiserInit
    ApplyZeroPred --> DenoiserInit
    AdditionalInfo --> DenoiserInit
```

**Denoiser Parameter Configuration**: Critical parameters control the noise-reconstruction trade-off and computational resources.

### Key Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `downsample_expr` | float | 0.7 | Dropout rate (0.1-0.9). Higher = more aggressive denoising |
| `predict_depth_mult` | float | 10.0 | Depth multiplier for prediction. Higher = deeper sequencing simulation |
| `max_len` | int | 5000 | Maximum genes per forward pass. Adjust based on sequencing depth |
| `max_cells` | int | 1000000 | Maximum cells to process. Use for large datasets |
| `batch_size` | int | 20 | Cells per batch. Depends on GPU memory |
| `num_workers` | int | 8 | Parallel data loading threads |
| `use_knn` | bool | False | Use KNN for metacell-based expression encoding |
| `apply_zero_pred` | bool | True | Apply zero-prediction masking during inference |
| `additional_info` | bool | True | Return detailed metrics and indices |

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:304-314](), [tests/test_base.py:55-63]()

---

## Running Denoising

### Basic Usage

```python
from scprint2.tasks import Denoiser

# Initialize denoiser
denoise = Denoiser(
    batch_size=20,
    max_len=5000,
    max_cells=1_000_000,
    num_workers=8,
    predict_depth_mult=10,  # Predict 10x deeper sequencing
    downsample_expr=0.7,     # 70% dropout during training
    additional_info=True,
    apply_zero_pred=True,
)

# Run denoising
metrics, random_indices, denoised_adata = denoise(model, adata)
```

### Output Structure

The denoiser returns three components:

1. **`metrics` (dict)**: Evaluation metrics
   ```python
   {
       'reco2full': 0.65,        # Correlation: reconstructed → original
       'noisy2full': 0.30,       # Correlation: downsampled → original
       'cell_wise_w_zero': 0.24, # Cell-wise correlation with zeros
       'cell_wise_to_noisy': 0.18 # Cell-wise: reconstructed → downsampled
   }
   ```

2. **`random_indices` (array)**: Cell indices selected for denoising

3. **`denoised_adata` (AnnData)**: Output with denoised expression
   - `.layers['scprint_mu']`: Predicted mean expression
   - `.layers['scprint_theta']`: Dispersion parameter (ZINB)
   - `.layers['scprint_pi']`: Zero-inflation probability
   - `.obs`: Contains prediction metadata
   - `.obsm['scprint_emb_*']`: Optional embeddings

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:304-316](), [tests/test_base.py:64-68]()

---

## Evaluation Metrics

### Correlation Metrics

```mermaid
graph TB
    subgraph "Expression States"
        Original["Original Expression<br/>X_original<br/>(Ground truth)"]
        Downsampled["Downsampled Expression<br/>X_downsampled<br/>(Noisy input)"]
        Reconstructed["Reconstructed Expression<br/>X_reconstructed<br/>(Model output)"]
    end
    
    subgraph "Correlation Metrics"
        Reco2Full["reco2full<br/>Spearman(X_reconstructed, X_original)<br/>Higher is better"]
        Noisy2Full["noisy2full<br/>Spearman(X_downsampled, X_original)<br/>Baseline performance"]
        Improvement["Denoising Improvement<br/>reco2full - noisy2full<br/>Should be positive"]
    end
    
    Original --> Reco2Full
    Reconstructed --> Reco2Full
    Original --> Noisy2Full
    Downsampled --> Noisy2Full
    Reco2Full --> Improvement
    Noisy2Full --> Improvement
```

**Metric Interpretation**: The model successfully denoises if `reco2full > noisy2full`, indicating the reconstruction is closer to ground truth than the downsampled input.

### Metric Definitions

| Metric | Formula | Interpretation |
|--------|---------|----------------|
| `reco2full` | Spearman(X_reconstructed, X_original) | How well reconstruction matches original |
| `noisy2full` | Spearman(X_downsampled, X_original) | How well noisy input matches original (baseline) |
| `cell_wise_w_zero` | Per-cell Spearman with zeros included | Cell-level reconstruction quality |
| `cell_wise_to_noisy` | Per-cell Spearman(reconstructed, downsampled) | Consistency with input |

**Expected results**:
- `reco2full`: 0.5-0.8 (dataset-dependent)
- `noisy2full`: 0.2-0.5 (depends on downsample_expr)
- Improvement: 0.2-0.4 (positive indicates successful denoising)

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:403-407](), [tests/test_base.py:68]()

---

## Complete Example Workflow

```python
import scanpy as sc
from scprint2 import scPRINT2
from scprint2.tasks import Denoiser
from scdataloader import Preprocessor
import torch

torch.set_float32_matmul_precision("medium")

# Step 1: Load data
adata = sc.read(
    "kidney.h5ad",
    backup_url="https://datasets.cellxgene.cziscience.com/01bc7039-961f-4c24-b407-d535a2a7ba2c.h5ad"
)

# Step 2: Add metadata
if "organism_ontology_term_id" not in adata.obs.columns:
    adata.obs["organism_ontology_term_id"] = "NCBITaxon:9606"

# Step 3: Preprocess
preprocessor = Preprocessor(
    force_preprocess=True,
    skip_validate=True,
    do_postp=False,
)
adata = preprocessor(adata)

# Step 4: Load model
model = scPRINT2.load_from_checkpoint(
    "v2-medium.ckpt",
    precpt_gene_emb=None,
)
model = model.to("cuda")

# Step 5: Configure denoiser
max_len = 5000  # Adjust based on data depth
denoise = Denoiser(
    batch_size=20,
    max_len=max_len,
    max_cells=10_000,  # Process subset for testing
    num_workers=8,
    predict_depth_mult=10,
    downsample_expr=0.7,
    additional_info=True,
    apply_zero_pred=True,
)

# Step 6: Run denoising
metrics, indices, denoised_adata = denoise(model, adata)

# Step 7: Evaluate results
print(f"Reconstruction correlation: {metrics['reco2full']:.3f}")
print(f"Noisy correlation: {metrics['noisy2full']:.3f}")
print(f"Improvement: {metrics['reco2full'] - metrics['noisy2full']:.3f}")

# Step 8: Access denoised expression
denoised_expression = denoised_adata.layers['scprint_mu']
```

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:242-316](), [tests/test_base.py:39-68]()

---

## Command-Line Interface

For quick denoising without coding:

```bash
scprint2 denoise \
    --adata my_human_anndata.h5ad \
    --ckpt_path v2-medium.ckpt \
    --species "NCBITaxon:9606" \
    --output_filename denoised.h5ad \
    --downsample_expr 0.7 \
    --predict_depth_mult 10
```

**CLI Parameters**:
- `--adata`: Input AnnData file path
- `--ckpt_path`: Model checkpoint path
- `--species`: Organism ontology ID
- `--output_filename`: Output file name
- `--downsample_expr`: Dropout rate (default: 0.7)
- `--predict_depth_mult`: Depth multiplier (default: 10)

Sources: [README.md:257-261](), [README.md:282-283]()

---

## Advanced Usage

### Adaptive Gene Selection

For datasets with varying sequencing depths:

```python
# Calculate mean depth
mean_depth = adata.X.sum(1).mean()

# Set max_len based on depth
max_len = 4000 if mean_depth < 10_000 else 8000

denoise = Denoiser(
    max_len=max_len,
    # ... other parameters
)
```

### Metacell-Based Denoising

For metacell expression encoding (requires `expr_emb_style="metacell"`):

```python
# Compute neighbors for metacell aggregation
sc.pp.neighbors(adata, use_rep="X_pca")

# Enable KNN in denoiser
denoise = Denoiser(
    use_knn=True,
    # ... other parameters
)
```

### Batch Processing Large Datasets

Process datasets in chunks:

```python
chunk_size = 50_000
results = []

for i in range(0, adata.n_obs, chunk_size):
    chunk = adata[i:i+chunk_size, :]
    metrics, indices, denoised = denoise(model, chunk)
    results.append(denoised)

# Concatenate results
full_denoised = ad.concat(results)
```

### Depth-Wise Analysis

Visualize improvement across expression depths:

```python
from scprint2.tasks.denoise import plot_cell_depth_wise_corr_improvement

# Requires additional_info=True in Denoiser
plot_cell_depth_wise_corr_improvement(denoised_adata)
```

This generates plots showing correlation improvement stratified by sequencing depth, revealing where denoising is most effective.

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:280-298](), [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:407]()

---

## Troubleshooting

### Common Issues

| Issue | Cause | Solution |
|-------|-------|----------|
| Low `reco2full` score | Poor model-data compatibility | Try different downsample_expr values or use species-specific checkpoint |
| OOM errors | GPU memory exhausted | Reduce batch_size or max_len |
| Negative improvement | Model not denoising | Check data quality, ensure raw counts, verify organism ID |
| Slow processing | CPU bottleneck | Increase num_workers, ensure CUDA availability |

### Parameter Tuning Guidelines

1. **For low-depth data** (< 5,000 genes/cell):
   - Use `downsample_expr=0.5-0.6` (less aggressive)
   - Set `predict_depth_mult=5-10`
   - Use `max_len=3000-4000`

2. **For high-depth data** (> 10,000 genes/cell):
   - Use `downsample_expr=0.7-0.8` (more aggressive)
   - Set `predict_depth_mult=10-20`
   - Use `max_len=6000-8000`

3. **For spatial transcriptomics panels**:
   - See Imputation tutorial ([5.4](#5.4))
   - Use targeted gene lists instead of full denoising

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:280-282](), [tests/test_base.py:55-68]()

---

## Related Tutorials

- **Imputation Tutorial** ([9.5](#9.5)): Impute missing genes in spatial transcriptomics data
- **Embedding and Classification Tutorial** ([9.2](#9.2)): Generate cell embeddings alongside denoising
- **Cross-Species Analysis Tutorial** ([9.4](#9.4)): Denoise data from non-human organisms

For implementation details of the Denoiser class, see the Task System documentation ([5.1](#5.1)).

Sources: [README.md:303-310]()

---
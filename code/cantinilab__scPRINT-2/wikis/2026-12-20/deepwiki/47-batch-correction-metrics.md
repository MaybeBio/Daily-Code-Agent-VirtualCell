# Batch Correction Metrics

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [notebooks/additional/add_geneRNIB.ipynb](notebooks/additional/add_geneRNIB.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb](notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb](notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb](notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb)

</details>



## Purpose and Scope

This page documents the batch correction evaluation framework used in scPRINT-2, which leverages the `scib_metrics` library to quantitatively assess how well the model removes batch effects while preserving biological variation. These metrics are critical for validating the quality of cell embeddings and fine-tuned models produced by scPRINT-2's batch correction capabilities.

For information about the batch correction training process itself, see [Fine-tuning and Batch Correction](#5.5). For embedding quality assessment focused on biological interpretation, see [Embedding Quality Metrics](#10.2). For visualization of benchmark results, see [Results Visualization](#10.4).

## Overview

Batch correction evaluation in scPRINT-2 follows the framework established by the single-cell integration benchmarking (scib) community. The evaluation balances two competing objectives:

1. **Batch Correction**: Removing technical variation between batches (datasets, labs, protocols)
2. **Bio-conservation**: Preserving biological variation between cell types, states, and conditions

The system uses the `scib_metrics` library (version 0.5.6-0.5.7) to compute standardized metrics across both dimensions.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:60-74]()

## Metric Categories

scPRINT-2's batch correction evaluation computes metrics in two primary categories, organized by the `Benchmarker` class from `scib_metrics`:

### Batch Correction Metrics

These metrics assess how well batch effects are removed:

| Metric | Full Name | Range | Optimal | Description |
|--------|-----------|-------|---------|-------------|
| `asw_batch` | Average Silhouette Width (batch) | [-1, 1] | Higher | Measures separation between batches; higher values indicate less batch effect |
| `ilisi` | Integration Local Inverse Simpson's Index | [0, n_batches] | Higher | Quantifies batch mixing in local neighborhoods |
| `kbet` | k-nearest neighbor Batch Effect Test | [0, 1] | Higher | Tests if batches are well-mixed using chi-squared test |
| `graph_connectivity` | Graph Connectivity | [0, 1] | Higher | Measures if cells from same biological group remain connected across batches |

### Bio-conservation Metrics

These metrics assess preservation of biological structure:

| Metric | Full Name | Range | Optimal | Description |
|--------|-----------|-------|---------|-------------|
| `asw_label` | Average Silhouette Width (label) | [-1, 1] | Higher | Measures separation between cell type labels |
| `ari` | Adjusted Rand Index | [0, 1] | Higher | Compares clustering results to ground truth labels |
| `nmi` | Normalized Mutual Information | [0, 1] | Higher | Information-theoretic measure of label agreement |
| `clisi` | Cell-type Local Inverse Simpson's Index | [0, n_celltypes] | Lower | Measures cell type purity in local neighborhoods |
| `isolated_label_asw` | Isolated Label ASW | [-1, 1] | Higher | ASW for rare/isolated cell types |
| `isolated_label_f1` | Isolated Label F1 | [0, 1] | Higher | F1 score for detecting isolated cell types |
| `cell_cycle_conservation` | Cell Cycle Conservation | [0, 1] | Higher | Preservation of cell cycle phase structure |
| `hvg_overlap` | Highly Variable Genes Overlap | [0, 1] | Higher | Consistency of HVG selection across batches |

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:454-848](), [notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb:454-666]()

## Integration with scib_metrics

```mermaid
graph TB
    subgraph "scPRINT-2 Components"
        Model["scPRINT2 Model"]
        Embedder["Embedder Task"]
        FinetuneBatch["FinetuneBatchClass Task"]
    end
    
    subgraph "Data Preparation"
        AnnData["AnnData Object"]
        ObsData["adata.obs<br/>batch_key<br/>label_key"]
        ObsmData["adata.obsm<br/>scprint_emb_*<br/>X_pca"]
    end
    
    subgraph "scib_metrics Framework"
        Benchmarker["Benchmarker"]
        BatchCorrection["BatchCorrection<br/>asw_batch<br/>ilisi<br/>kbet<br/>graph_connectivity"]
        BioConservation["BioConservation<br/>asw_label<br/>ari<br/>nmi<br/>clisi<br/>isolated_label_*<br/>cell_cycle_conservation"]
    end
    
    subgraph "Results"
        MetricDict["Dictionary of Metrics"]
        DataFrame["pandas.DataFrame"]
        Comparison["Comparison with<br/>Harmony, scVI, Scanorama, etc."]
    end
    
    Model --> Embedder
    Model --> FinetuneBatch
    Embedder --> AnnData
    FinetuneBatch --> AnnData
    AnnData --> ObsData
    AnnData --> ObsmData
    
    ObsData --> Benchmarker
    ObsmData --> Benchmarker
    
    Benchmarker --> BatchCorrection
    Benchmarker --> BioConservation
    
    BatchCorrection --> MetricDict
    BioConservation --> MetricDict
    MetricDict --> DataFrame
    DataFrame --> Comparison
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:60-74]()

## Code Integration

### Computing Metrics with Benchmarker

The standard workflow uses the `Benchmarker` class to compute all metrics simultaneously:

```python
from scib_metrics.benchmark import Benchmarker, BioConservation, BatchCorrection

# Initialize benchmarker with data requirements
bm = Benchmarker(
    adata,
    batch_key="batch",           # Column in adata.obs with batch labels
    label_key="cell_type_ontology_term_id",  # Column with cell type labels
    embedding_obsm_keys=["scprint_emb_cell_type_ontology_term_id"],  # Embeddings to evaluate
    bio_conservation_metrics=BioConservation(),
    batch_correction_metrics=BatchCorrection(),
)

# Compute all metrics
results = bm.benchmark()
```

The `Benchmarker` expects an `AnnData` object with:
- `adata.obs[batch_key]`: Batch identifiers (e.g., dataset IDs, lab IDs)
- `adata.obs[label_key]`: Cell type or biological state labels
- `adata.obsm[embedding_key]`: Cell embeddings to evaluate (typically scPRINT embeddings)
- `adata.X` or `adata.layers`: Expression data (for some metrics)

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:60-74]()

### scPRINT-2 Embedding Keys

scPRINT-2 produces multiple embeddings stored in `adata.obsm`, each corresponding to different ontology categories:

```
adata.obsm["scprint_emb_other"]                              # 256-dim general embedding
adata.obsm["scprint_emb_cell_type_ontology_term_id"]        # 64-dim cell type embedding
adata.obsm["scprint_emb_tissue_ontology_term_id"]           # 32-dim tissue embedding
adata.obsm["scprint_emb_disease_ontology_term_id"]          # 32-dim disease embedding
adata.obsm["scprint_emb_age_group"]                          # 8-dim age embedding
adata.obsm["scprint_emb_assay_ontology_term_id"]            # 12-dim assay embedding
adata.obsm["scprint_emb_self_reported_ethnicity_ontology_term_id"]  # 8-dim ethnicity embedding
adata.obsm["scprint_emb_sex_ontology_term_id"]              # 2-dim sex embedding
adata.obsm["scprint_emb_organism_ontology_term_id"]         # 8-dim organism embedding
adata.obsm["scprint_emb_cell_culture"]                       # 2-dim culture embedding
```

For batch correction evaluation, the cell type embedding (`scprint_emb_cell_type_ontology_term_id`) or the general embedding (`scprint_emb_other`) are typically used.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb:127-148]()

## Benchmarking Framework

### OpenProblems Integration

scPRINT-2 participates in the OpenProblems batch integration benchmark, comparing against state-of-the-art methods:

```mermaid
graph LR
    subgraph "Data Sources"
        DKD["cellxgene_census/dkd"]
        GTEX["cellxgene_census/gtex_v9"]
        Hypomap["cellxgene_census/hypomap"]
        ICA["cellxgene_census/immune_cell_atlas"]
        MPA["cellxgene_census/mouse_pancreas_atlas"]
        TS["cellxgene_census/tabula_sapiens"]
    end
    
    subgraph "Competing Methods"
        Harmony["harmony/harmonypy"]
        scVI["scvi/scanvi"]
        Combat["combat"]
        Scanorama["scanorama"]
        BBKNN["bbknn"]
        Liger["liger/pyliger"]
        MNN["batchelor_mnn/mnnpy"]
        ScaleX["scalex"]
        scGPT["scgpt_zeroshot/scgpt_finetuned"]
        Geneformer["geneformer"]
        UCE["uce"]
        Scimilarity["scimilarity"]
        scPRINT["scprint"]
    end
    
    subgraph "Evaluation"
        Metrics["scib_metrics<br/>Benchmarker"]
        Results["Aggregate Scores"]
    end
    
    DKD --> Metrics
    GTEX --> Metrics
    Hypomap --> Metrics
    ICA --> Metrics
    MPA --> Metrics
    TS --> Metrics
    
    Harmony --> Metrics
    scVI --> Metrics
    Combat --> Metrics
    Scanorama --> Metrics
    BBKNN --> Metrics
    Liger --> Metrics
    MNN --> Metrics
    ScaleX --> Metrics
    scGPT --> Metrics
    Geneformer --> Metrics
    UCE --> Metrics
    Scimilarity --> Metrics
    scPRINT --> Metrics
    
    Metrics --> Results
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:166-180](), [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:205-256]()

### Loading OpenProblems Results

The notebooks demonstrate downloading and parsing results from the OpenProblems benchmarking platform:

```python
# Download benchmark results
url = "https://raw.githubusercontent.com/openproblems-bio/website/main/results/batch_integration/data/results.json"
response = requests.get(url)

# Parse into organized structure
res = {}
data_batch = json.load(response.text)
for dataset in data_batch:
    dataset_id = dataset["dataset_id"]
    if dataset_id not in res:
        res[dataset_id] = {}
    res[dataset_id].update({dataset["method_id"]: dataset["metric_values"]})

# Convert to DataFrame for analysis
df = pd.DataFrame(res["cellxgene_census/dkd"])
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:166-213]()

## Typical Workflow

### 1. Generate Embeddings

Use either the `Embedder` task for zero-shot embeddings or `FinetuneBatchClass` for fine-tuned batch correction:

```python
from scprint2 import scPRINT2
from scprint2.tasks import Embedder, FinetuneBatchClass
from scdataloader import Preprocessor

# Load model
model = scPRINT2.load_from_checkpoint("path/to/checkpoint.ckpt")

# Preprocess data
preprocessor = Preprocessor()
adata = preprocessor(adata)

# Option 1: Zero-shot embeddings
embedder = Embedder(
    model=model,
    how="scprint",
    doclass=True,
    pred_embedding=["cell_type_ontology_term_id"],
    max_len=1000,
)
adata = embedder(adata)

# Option 2: Fine-tuned batch correction
finetuner = FinetuneBatchClass(
    model=model,
    batch_key="batch",
    lr=1e-4,
    epochs=10,
)
adata = finetuner.fit_transform(adata)
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:60-74]()

### 2. Prepare AnnData Object

Ensure the AnnData object has required metadata:

```python
# Required columns in adata.obs
assert "batch" in adata.obs.columns
assert "cell_type_ontology_term_id" in adata.obs.columns

# Required embeddings in adata.obsm
assert "scprint_emb_cell_type_ontology_term_id" in adata.obsm.keys()

# Optional: Add comparison embeddings (e.g., PCA)
import scanpy as sc
sc.pp.pca(adata, n_comps=50)  # Creates adata.obsm["X_pca"]
```

### 3. Run Benchmarker

```python
from scib_metrics.benchmark import Benchmarker, BioConservation, BatchCorrection

# Initialize with all available embeddings
bm = Benchmarker(
    adata,
    batch_key="batch",
    label_key="cell_type_ontology_term_id",
    embedding_obsm_keys=[
        "scprint_emb_cell_type_ontology_term_id",
        "X_pca"  # For comparison
    ],
    bio_conservation_metrics=BioConservation(),
    batch_correction_metrics=BatchCorrection(),
)

# Compute metrics
results_df = bm.benchmark()
print(results_df)
```

### 4. Analyze Results

```python
# Extract specific metric for scPRINT embedding
scprint_metrics = results_df["scprint_emb_cell_type_ontology_term_id"]

print(f"ASW (batch): {scprint_metrics['asw_batch']:.4f}")  # Higher is better
print(f"ASW (label): {scprint_metrics['asw_label']:.4f}")  # Higher is better
print(f"iLISI: {scprint_metrics['ilisi']:.4f}")           # Higher is better
print(f"kBET: {scprint_metrics['kbet']:.4f}")             # Higher is better
print(f"ARI: {scprint_metrics['ari']:.4f}")               # Higher is better
print(f"NMI: {scprint_metrics['nmi']:.4f}")               # Higher is better

# Compare with PCA baseline
pca_metrics = results_df["X_pca"]
improvement_batch = scprint_metrics['asw_batch'] - pca_metrics['asw_batch']
improvement_bio = scprint_metrics['asw_label'] - pca_metrics['asw_label']

print(f"Batch correction improvement: {improvement_batch:+.4f}")
print(f"Bio-conservation improvement: {improvement_bio:+.4f}")
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:454-848]()

## Interpreting Results

### Metric Interpretation Guide

```mermaid
graph TB
    subgraph "Ideal Scenario"
        HighBatch["High Batch Correction<br/>asw_batch ≈ 0.9<br/>ilisi ≈ n_batches<br/>kbet ≈ 0.8"]
        HighBio["High Bio-conservation<br/>asw_label ≈ 0.8<br/>ari ≈ 0.8<br/>nmi ≈ 0.8"]
        HighBatch -.-> Ideal["Optimal Integration"]
        HighBio -.-> Ideal
    end
    
    subgraph "Problematic Scenarios"
        LowBatch["Low Batch Correction<br/>asw_batch < 0.5<br/>ilisi < 0.3"]
        LowBio["Low Bio-conservation<br/>asw_label < 0.5<br/>ari < 0.5"]
        
        LowBatch --> Problem1["Batch effects remain<br/>Need more correction"]
        LowBio --> Problem2["Biology mixed<br/>Over-correction"]
    end
    
    subgraph "Trade-off Analysis"
        HighBatchLowBio["High Batch Correction<br/>Low Bio-conservation"]
        LowBatchHighBio["Low Batch Correction<br/>High Bio-conservation"]
        
        HighBatchLowBio --> Overcorrection["Over-correction:<br/>Removed biological signal"]
        LowBatchHighBio --> Undercorrection["Under-correction:<br/>Batch effects persist"]
    end
```

### Typical Value Ranges

Based on OpenProblems benchmarking results:

**Excellent Performance (Top-tier methods like scVI, Harmony, scPRINT):**
- ASW (batch): 0.88 - 0.93
- ASW (label): 0.63 - 0.71
- iLISI: 0.27 - 0.42
- kBET: 0.25 - 0.45
- ARI: 0.76 - 0.83
- NMI: 0.83 - 0.88

**Good Performance:**
- ASW (batch): 0.80 - 0.88
- ASW (label): 0.55 - 0.63
- iLISI: 0.20 - 0.27
- kBET: 0.15 - 0.25
- ARI: 0.68 - 0.76
- NMI: 0.75 - 0.83

**Baseline (No integration):**
- ASW (batch): 0.70 - 0.89 (varies by dataset)
- ASW (label): 0.50 - 0.63
- iLISI: 0.07 - 0.15
- kBET: 0.10 - 0.20
- ARI: 0.60 - 0.70
- NMI: 0.70 - 0.80

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:454-848](), [notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb:454-848]()

## Dataset-Specific Considerations

Different datasets present different challenges for batch correction:

| Dataset | Characteristics | Key Metrics |
|---------|----------------|-------------|
| `cellxgene_census/dkd` | Disease kidney, high biological variation | ASW (label) most critical |
| `cellxgene_census/gtex_v9` | Multi-tissue, moderate batch effects | Balance between batch/bio metrics |
| `cellxgene_census/hypomap` | Brain atlas, subtle cell type differences | cLISI, isolated_label_* important |
| `cellxgene_census/immune_cell_atlas` | Immune cells across studies, strong batch effects | iLISI, kBET critical |
| `cellxgene_census/mouse_pancreas_atlas` | Cross-technology, severe batch effects | ASW (batch), graph_connectivity key |
| `cellxgene_census/tabula_sapiens` | Multi-organ human atlas, large-scale | All metrics important for comprehensive evaluation |

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:166-258]()

## Comparison with Other Methods

### Relative Performance

Based on OpenProblems benchmarking across multiple datasets:

**Tier 1 (Best Overall):**
- scVI/scanVI
- Harmony/harmonypy
- **scPRINT** (comparable to top-tier)

**Tier 2 (Good):**
- Combat
- Scanorama
- Liger/PyLiger

**Tier 3 (Moderate):**
- BBKNN (good batch correction, lower bio-conservation)
- MNN methods
- ScaleX

**Tier 4 (Specialized/Baseline):**
- scGPT (variable performance)
- UCE (baseline)
- No integration (reference)

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:454-848](), [notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb:454-848]()

## Fine-tuning for Improved Batch Correction

The `FinetuneBatchClass` task can be used to improve batch correction performance:

```python
from scprint2.tasks import FinetuneBatchClass

# Fine-tune model on specific dataset
finetuner = FinetuneBatchClass(
    model=model,
    batch_key="batch",
    mode="xpressor",  # or "full"
    lr=1e-4,
    epochs=10,
    do_adv_cls=True,   # Adversarial batch classification
    do_mmd=True,       # Maximum Mean Discrepancy loss
)

# Train on data
adata = finetuner.fit_transform(adata)

# Re-evaluate metrics
bm = Benchmarker(
    adata,
    batch_key="batch",
    label_key="cell_type_ontology_term_id",
    embedding_obsm_keys=["scprint_emb_cell_type_ontology_term_id"],
    bio_conservation_metrics=BioConservation(),
    batch_correction_metrics=BatchCorrection(),
)
results_finetuned = bm.benchmark()
```

Fine-tuning typically improves batch correction metrics (ASW batch, iLISI, kBET) while maintaining bio-conservation metrics (ASW label, ARI, NMI).

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb:60-74]()

## Related Evaluation Frameworks

- **[Gene Network Benchmarks](#10.1)**: For evaluating gene regulatory network inference quality
- **[Embedding Quality Metrics](#10.2)**: For assessing embedding quality through visualization and clustering
- **[Results Visualization](#10.4)**: For plotting and comparing benchmark results
- **[Fine-tuning and Batch Correction](#5.5)**: For the training procedures that generate batch-corrected embeddings

**Sources:** [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:1-848](), [notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb:1-848](), [notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb:1-848]()

---
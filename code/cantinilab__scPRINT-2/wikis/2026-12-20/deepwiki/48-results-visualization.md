# Results Visualization

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [figures/nice_umap.ipynb](figures/nice_umap.ipynb)
- [figures/nice_umap_scprint_2.pdf](figures/nice_umap_scprint_2.pdf)
- [figures/niceumap.py](figures/niceumap.py)
- [figures/plot_results.ipynb](figures/plot_results.ipynb)

</details>



## Purpose and Scope

This document describes the tools and workflows for visualizing benchmark results and model outputs in scPRINT-2. It covers two primary visualization approaches: (1) benchmark metric plotting for comparing scPRINT-2 against baseline methods across standardized tasks, and (2) UMAP-based visualization of cell embeddings and predictions for exploratory analysis.

For details on the underlying benchmark frameworks and metrics, see [Gene Network Benchmarks](#10.1), [Embedding Quality Metrics](#10.2), and [Batch Correction Metrics](#10.3). For practical examples of using these visualizations, see [Examples and Tutorials](#9).

---

## Benchmark Results Plotting

### Overview

The benchmark plotting system retrieves standardized evaluation results from external benchmarking platforms (primarily OpenProblems) and generates comparative visualizations showing scPRINT-2 performance against state-of-the-art baseline methods.

### Workflow Architecture

```mermaid
graph TB
    subgraph "External Data Sources"
        OpenProblems["OpenProblems GitHub<br/>results.json files"]
        LocalMetrics["Local Metrics<br/>Dictionary structures"]
    end
    
    subgraph "Data Loading"
        DownloadBatch["Download Batch Integration<br/>results_batch.json"]
        DownloadLabel["Download Label Projection<br/>results_label.json"]
        LoadLocal["Load scPRINT Metrics<br/>metrics, metrics_v1, metrics_ft"]
    end
    
    subgraph "Data Processing"
        ParseJSON["Parse JSON Results<br/>Extract method_id, metric_values"]
        BuildDataFrames["Build DataFrames<br/>pd.DataFrame construction"]
        AggregateMetrics["Aggregate Metrics<br/>Across datasets"]
    end
    
    subgraph "Visualization Generation"
        SeabornPlots["Seaborn Plots<br/>Barplots, boxplots"]
        MatplotlibFigs["Matplotlib Figures<br/>Custom layouts"]
        ComparisonCharts["Comparison Charts<br/>scPRINT vs baselines"]
    end
    
    OpenProblems --> DownloadBatch
    OpenProblems --> DownloadLabel
    LocalMetrics --> LoadLocal
    
    DownloadBatch --> ParseJSON
    DownloadLabel --> ParseJSON
    LoadLocal --> ParseJSON
    
    ParseJSON --> BuildDataFrames
    BuildDataFrames --> AggregateMetrics
    
    AggregateMetrics --> SeabornPlots
    AggregateMetrics --> MatplotlibFigs
    AggregateMetrics --> ComparisonCharts
```

**Sources:** [figures/plot_results.ipynb:1-60]()

### Data Sources and Format

#### External Benchmark Data

The notebook downloads results from two OpenProblems benchmarking tasks:

- **Batch Integration**: Evaluates methods' ability to integrate datasets from different batches while preserving biological variation
- **Label Projection**: Assesses cell type annotation transfer accuracy

Results are stored in JSON format with structure:
```json
{
  "dataset_id": "cellxgene_census/dataset_name",
  "method_id": "method_name",
  "metric_values": {
    "metric_name": value
  }
}
```

**Sources:** [figures/plot_results.ipynb:44-76]()

#### Local Metrics Storage

scPRINT-2 results are stored in nested dictionary structures with keys representing dataset and classification task combinations:

| Metric Dictionary | Description | Example Keys |
|-------------------|-------------|--------------|
| `metrics` | scPRINT-2 v2 results | `dkd_ref_cls`, `gtex_v9_cls` |
| `metrics_v1` | scPRINT v1 baseline | `hypomap_cls`, `mouse_pancreas_atlas_cls` |
| `metrics_ft` | Fine-tuned model results | `dkd_smooth_cls`, `gtex_v9_clust_cls` |

Each entry contains F1 scores (macro, micro, weighted) and accuracy metrics.

**Sources:** [figures/plot_results.ipynb:926-1186]()

### Benchmark Comparison Pipeline

```mermaid
graph LR
    subgraph "Dataset Selection"
        Datasets["Datasets<br/>dkd, gtex_v9<br/>hypomap<br/>mouse_pancreas_atlas"]
    end
    
    subgraph "Method Collection"
        Baselines["Baseline Methods<br/>scanvi, scvi, harmony<br/>scimilarity, xgboost"]
        scPRINT["scPRINT Variants<br/>v1, v2, finetuned"]
    end
    
    subgraph "Metric Extraction"
        BatchMetrics["Batch Integration Metrics<br/>ASW, iLISI, kBET, ARI"]
        LabelMetrics["Label Projection Metrics<br/>accuracy, f1_macro<br/>f1_micro, f1_weighted"]
    end
    
    subgraph "Aggregation"
        ToPlot["toplot Dictionary<br/>method_id: [metric_values]"]
    end
    
    Datasets --> BatchMetrics
    Datasets --> LabelMetrics
    
    Baselines --> ToPlot
    scPRINT --> ToPlot
    
    BatchMetrics --> ToPlot
    LabelMetrics --> ToPlot
```

**Sources:** [figures/plot_results.ipynb:1194-1240]()

### Visualization Types

#### Comparative Bar Charts

The notebook generates bar charts comparing method performance across multiple datasets. For label projection tasks, it aggregates F1-weighted scores across datasets:

| Method | Mean F1 Score | Datasets Evaluated |
|--------|---------------|-------------------|
| scPRINT-2 | Highest among foundation models | 4-6 datasets |
| scGPT | Baseline comparison | Variable availability |
| Geneformer | Baseline comparison | Limited datasets |
| Traditional methods | scanvi, harmony, etc. | Full coverage |

**Sources:** [figures/plot_results.ipynb:1194-1300]()

#### Performance Tables

The notebook creates DataFrame representations of results, particularly useful for batch integration metrics where multiple evaluation criteria are assessed simultaneously. Example metrics include:

- **Batch Mixing**: `asw_batch`, `ilisi`, `kbet`
- **Bio-conservation**: `asw_label`, `ari`, `nmi`
- **Connectivity**: `graph_connectivity`, `isolated_label_f1`
- **Cell Cycle**: `cell_cycle_conservation`

**Sources:** [figures/plot_results.ipynb:281-917]()

---

## UMAP-Based Visualization

### Overview

The UMAP visualization system processes large-scale prediction outputs from scPRINT-2, generates cell embeddings neighborhoods, and creates two-dimensional projections for visual exploration of learned representations.

### UMAP Generation Pipeline

```mermaid
graph TB
    subgraph "Input Files"
        PredFiles["Prediction H5AD Files<br/>step_0__predict_part_*.h5ad"]
    end
    
    subgraph "Data Concatenation"
        ConcatOnDisk["concat_on_disk()<br/>Merge prediction batches"]
        MergedAdata["Merged AnnData<br/>{name}_predict.h5ad"]
    end
    
    subgraph "Neighborhood Graph"
        Embeddings["Cell Embeddings<br/>scprint_emb_cell_type_ontology_term_id"]
        ScNeighbors["sc.pp.neighbors()<br/>n_neighbors=15"]
        LeidenClust["sc.tl.leiden()<br/>resolution=1.0"]
    end
    
    subgraph "UMAP Computation"
        ScUMAP["sc.tl.umap()<br/>min_dist=0.1, spread=1.4"]
        UMAPCoords["X_umap coordinates<br/>2D projection"]
    end
    
    subgraph "Visualization Output"
        SaveAdata["Write H5AD<br/>with UMAP coordinates"]
        OptionalPlot["Optional: datamapplot<br/>Labeled cell type plot"]
    end
    
    PredFiles --> ConcatOnDisk
    ConcatOnDisk --> MergedAdata
    
    MergedAdata --> Embeddings
    Embeddings --> ScNeighbors
    ScNeighbors --> LeidenClust
    
    LeidenClust --> ScUMAP
    ScUMAP --> UMAPCoords
    
    UMAPCoords --> SaveAdata
    UMAPCoords --> OptionalPlot
```

**Sources:** [figures/niceumap.py:1-45](), [figures/nice_umap.ipynb:1-80]()

### Implementation Details

#### File Discovery and Concatenation

The system processes distributed prediction outputs:

```python
# Pattern matching for prediction files
"step_0__predict_part_*.h5ad"

# Concatenation parameters
concat_on_disk(
    h5ad_files,
    output_path,
    uns_merge="same",      # Merge unstructured annotations
    index_unique="_"        # Append underscore for unique indices
)
```

**Sources:** [figures/niceumap.py:14-29]()

#### Embedding-Based Neighborhood Construction

The workflow uses scPRINT-2 cell embeddings to construct k-nearest neighbor graphs:

| Parameter | Value | Purpose |
|-----------|-------|---------|
| `use_rep` | `"scprint_emb_cell_type_ontology_term_id"` | Use cell type-conditioned embeddings |
| `n_neighbors` | 15 | Balance local/global structure |
| Resolution (Leiden) | 1.0 | Clustering granularity |
| Iterations (Leiden) | 2 | Clustering refinement |

**Sources:** [figures/niceumap.py:32-35]()

#### UMAP Projection Parameters

UMAP hyperparameters are optimized for single-cell data visualization:

| Parameter | Value | Effect |
|-----------|-------|--------|
| `min_dist` | 0.1 | Allows closer point packing |
| `spread` | 1.4 | Moderate spread of embedded points |

These settings balance detail visibility with global structure preservation.

**Sources:** [figures/niceumap.py:36]()

### Visualization Outputs

#### AnnData Structure

The final AnnData object contains:

```
AnnData object with n_obs × n_vars = 16M+ × 0
    obs: Prediction columns (pred_*, conv_pred_*)
    obsm: 
        - scprint_emb_cell_type_ontology_term_id: Cell embeddings
        - X_umap: UMAP coordinates
    uns: leiden_1.0, neighbors, umap metadata
    obsp: connectivities, distances (neighborhood graph)
```

**Sources:** [figures/nice_umap.ipynb:82-113]()

#### Supported Prediction Annotations

The visualization system preserves all prediction columns generated by the Embedder task:

- `pred_cell_type_ontology_term_id`
- `pred_tissue_ontology_term_id`
- `pred_disease_ontology_term_id`
- `pred_age_group`
- `pred_assay_ontology_term_id`
- `pred_self_reported_ethnicity_ontology_term_id`
- `pred_sex_ontology_term_id`
- `pred_organism_ontology_term_id`
- `pred_cell_culture`

Converted predictions (using ontology labels): `conv_pred_*` columns

**Sources:** [figures/nice_umap.ipynb:82-113]()

#### Scale and Performance

The system is designed for large-scale visualizations:

- Successfully processes **16M+ cells** in example notebooks
- Uses efficient disk-based concatenation to manage memory
- Leiden clustering uses `igraph` flavor for performance
- Optional `datamapplot` integration for publication-quality figures

**Sources:** [figures/nice_umap.ipynb:82-113](), [figures/niceumap.py:24-26]()

---

## Integration with Benchmarking Framework

### Cross-Reference with Evaluation Metrics

Results visualizations complement quantitative evaluation by providing:

1. **Batch Integration Assessment**: Visual inspection of mixing quality supplements ASW and iLISI metrics (see [Batch Correction Metrics](#10.3))
2. **Cell Type Clusters**: UMAP projections validate classification accuracy from embedding quality metrics (see [Embedding Quality Metrics](#10.2))
3. **Embedding Structure**: Neighborhood graphs reveal learned biological relationships relevant to GRN inference (see [Gene Network Benchmarks](#10.1))

### Execution Environment

Both visualization workflows can run in different contexts:

| Context | Command | Use Case |
|---------|---------|----------|
| Interactive | Jupyter notebook | Exploratory analysis, parameter tuning |
| HPC | `srun python figures/niceumap.py` | Large-scale batch processing |
| Local | Direct Python execution | Quick iteration on smaller datasets |

**Sources:** [figures/nice_umap.ipynb:48-61]()

---

## Usage Examples

### Generating Benchmark Comparison Plots

```python
# Load external benchmark results
with open("../data/results_batch.json", "r") as f:
    data_batch = json.load(f)
    
# Parse into method-wise structure
res = {}
for dataset in data_batch:
    dataset_id = dataset["dataset_id"]
    res[dataset_id] = {dataset["method_id"]: dataset["metric_values"]}
    
# Create comparative DataFrame
pd.DataFrame(res["cellxgene_census/mouse_pancreas_atlas"]).T
```

**Sources:** [figures/plot_results.ipynb:67-76]()

### Creating UMAP Visualizations

```python
# Read concatenated predictions
adata = sc.read_h5ad(data_directory + name + "_predict.h5ad")

# Compute neighborhood graph from embeddings
sc.pp.neighbors(adata, use_rep="scprint_emb_cell_type_ontology_term_id", n_neighbors=15)

# Generate UMAP projection
sc.tl.umap(adata, min_dist=0.1, spread=1.4)

# Save with visualization coordinates
adata.write(data_directory + name + "_predict.h5ad")
```

**Sources:** [figures/niceumap.py:30-38]()

---

## Related Tools and Dependencies

### Required Packages

- **Plotting**: `matplotlib`, `seaborn` for benchmark charts
- **Single-cell analysis**: `scanpy` for UMAP and clustering
- **Data management**: `anndata`, `pandas` for data structures
- **Optional**: `datamapplot` for enhanced UMAP labeling

### File Organization

```
figures/
├── plot_results.ipynb       # Benchmark plotting notebook
├── nice_umap.ipynb          # Interactive UMAP workflow
└── niceumap.py              # UMAP generation script
```

**Sources:** [figures/plot_results.ipynb:1-17](), [figures/niceumap.py:1-6]()

---
# Scanpy Integration

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [python/examples/consensus_example.py](python/examples/consensus_example.py)
- [python/examples/discussion_mode_example.py](python/examples/discussion_mode_example.py)
- [python/examples/scanpy_integration_example.py](python/examples/scanpy_integration_example.py)

</details>



This document provides a detailed guide on integrating mLLMCelltype with Scanpy, a Python-based single-cell analysis toolkit. It covers how to use mLLMCelltype's cell type annotation capabilities within a Scanpy/AnnData workflow, including preparation of marker genes, running annotations, and visualizing results. For information about integration with Seurat (R), see [Seurat Integration](#5.1).

## Overview of Scanpy Integration

mLLMCelltype seamlessly integrates with Scanpy workflows, enabling automated cell type annotation using large language models (LLMs). The integration follows a standard workflow where clusters are identified using Scanpy's tools, marker genes are extracted, and then passed to mLLMCelltype for annotation.

```mermaid
flowchart TD
    subgraph "Scanpy Workflow"
        A["Read Data (AnnData)"] --> B["Preprocess Data"]
        B --> C["Dimensionality Reduction"]
        C --> D["Clustering (leiden/louvain)"]
        D --> E["Marker Gene Identification (rank_genes_groups)"]
    end

    subgraph "mLLMCelltype Integration"
        E --> F["Extract Top Marker Genes"]
        F --> G["Format as Dictionary for mLLMCelltype"]
        G --> H["annotate_clusters() or interactive_consensus_annotation()"]
        H --> I["Map Annotations Back to AnnData.obs"]
        I --> J["Visualization & Analysis"]
    end
```

Sources: [python/examples/scanpy_integration_example.py:67-97](), [python/examples/scanpy_integration_example.py:133-146](), [python/examples/scanpy_integration_example.py:159-196]()

## Key Integration Points

### 1. Data Preparation

Before using mLLMCelltype, you need to have a processed AnnData object with:
- Identified clusters (typically using Leiden or Louvain algorithms)
- Differential expression analysis to identify marker genes per cluster

```mermaid
graph TD
    subgraph "AnnData Preparation"
        A["adata = sc.datasets.load()"] --> B["Basic Filtering\nsc.pp.filter_cells()\nsc.pp.filter_genes()"]
        B --> C["Normalization & Transformation\nsc.pp.normalize_total()\nsc.pp.log1p()"]
        C --> D["Identify Variable Genes\nsc.pp.highly_variable_genes()"]
        D --> E["Dimensionality Reduction\nsc.tl.pca()\nsc.pp.neighbors()\nsc.tl.umap()"]
        E --> F["Clustering\nsc.tl.leiden()"]
        F --> G["Marker Gene Analysis\nsc.tl.rank_genes_groups()"]
    end

    subgraph "Marker Gene Extraction"
        G --> H["Extract Top N Genes\nfor Each Cluster"]
        H --> I["Format as Dictionary\ncluster_id → gene_list"]
    end

    I --> J["mLLMCelltype Input"]
```

Sources: [python/examples/scanpy_integration_example.py:67-97](), [python/examples/discussion_mode_example.py:69-125]()

### 2. Formatting Marker Genes

mLLMCelltype requires marker genes in a specific dictionary format where keys are cluster IDs and values are lists of marker genes.

```python
# Example marker gene dictionary format
marker_genes = {
    "0": ["MS4A1", "CD79A", "CD79B", "CD74", "HLA-DRA", "HLA-DRB1", "CD37", "CD19"],
    "1": ["CD3D", "CD3E", "CD3G", "CD2", "CD7", "CD27", "TRAC", "TRBC1", "TRBC2"],
    "2": ["NKG7", "GNLY", "GZMB", "GZMA", "KLRD1", "KLRF1", "KLRB1", "KLRC1"]
}
```

Extracting marker genes from Scanpy results:

```python
marker_genes = {}
for i in range(len(adata.obs['leiden'].cat.categories)):
    # Extract top 10 genes for each cluster
    genes = [adata.uns['rank_genes_groups']['names'][str(i)][j] for j in range(10)]
    marker_genes[str(i)] = genes
```

Sources: [python/examples/scanpy_integration_example.py:87-97](), [python/examples/discussion_mode_example.py:112-125]()

### 3. Running Cell Type Annotation

There are two main ways to run annotation:

#### A. Single Model Annotation

```python
annotations = annotate_clusters(
    marker_genes=marker_genes,
    species="human",
    tissue="blood",
    provider="openai",  # or "anthropic", "gemini", etc.
    model="gpt-4o"      # model name depends on provider
)
```

#### B. Consensus Annotation (Multiple Models)

```python
consensus_results = interactive_consensus_annotation(
    marker_genes=marker_genes,
    species="human",
    tissue="blood",
    models=["gpt-4o", "claude-3-5-sonnet-latest", "gemini-1.5-pro"],
    consensus_threshold=0.7,  # Adjust threshold for consensus agreement
    max_discussion_rounds=3   # Maximum rounds of discussion between models
)
```

Sources: [python/examples/scanpy_integration_example.py:133-146](), [python/examples/scanpy_integration_example.py:159-168](), [python/examples/discussion_mode_example.py:160-170]()

### 4. Integrating Results into AnnData

mLLMCelltype's annotation results need to be mapped back to the AnnData object:

#### Single Model Results

```python
# Add annotations to AnnData object
adata.obs['cell_type'] = adata.obs['leiden'].astype(str).map(annotations)
```

#### Consensus Results

```python
# Extract final consensus annotations
final_annotations = consensus_results["consensus"]

# Add consensus annotations to AnnData object
adata.obs['consensus_cell_type'] = adata.obs['leiden'].astype(str).map(final_annotations)

# Add uncertainty metrics
adata.obs['consensus_proportion'] = adata.obs['leiden'].astype(str).map(consensus_results["consensus_proportion"])
adata.obs['entropy'] = adata.obs['leiden'].astype(str).map(consensus_results["entropy"])
```

Sources: [python/examples/scanpy_integration_example.py:142-143](), [python/examples/scanpy_integration_example.py:174-178](), [python/examples/discussion_mode_example.py:176-180]()

## Visualization and Analysis

Scanpy provides built-in visualization functions that can be used to display the mLLMCelltype annotation results.

```mermaid
graph TD
    subgraph "Visualization Options"
        A["adata.obs"] --> B["Cluster Maps\nsc.pl.umap(adata, color='consensus_cell_type')"]
        A --> C["Uncertainty Metrics\nsc.pl.umap(adata, color='consensus_proportion')\nsc.pl.umap(adata, color='entropy')"]
        A --> D["Custom Visualizations\nmatplotlib, seaborn, etc."]
    end

    subgraph "Analysis"
        A --> E["Filter by Uncertainty\nadata[adata.obs.consensus_proportion > 0.7]"]
        A --> F["Export Results\nadata.obs.to_csv()"]
        A --> G["Downstream Analysis\nwith Cell Type Labels"]
    end
```

### Basic Visualization

```python
# Visualize cell type annotations on UMAP
sc.pl.umap(adata, color='consensus_cell_type', legend_loc='on data')

# Visualize uncertainty metrics
sc.pl.umap(adata, color='consensus_proportion')
sc.pl.umap(adata, color='entropy')
```

Sources: [python/examples/scanpy_integration_example.py:181-184](), [python/examples/discussion_mode_example.py:183-186]()

## Complete Integration Workflow

Below is a comprehensive workflow diagram showing how mLLMCelltype integrates with Scanpy from data loading to final visualization.

```mermaid
flowchart TD
    A["Load Data\nadata = sc.datasets.pbmc3k()"] --> B["QC and Filtering\nsc.pp.filter_cells()\nsc.pp.filter_genes()"]
    B --> C["Normalization\nsc.pp.normalize_total()\nsc.pp.log1p()"]
    C --> D["Feature Selection\nsc.pp.highly_variable_genes()"]
    D --> E["Dimensionality Reduction\nsc.tl.pca()\nsc.pp.neighbors()\nsc.tl.umap()"]
    E --> F["Clustering\nsc.tl.leiden()"]
    F --> G["Find Markers\nsc.tl.rank_genes_groups()"]
    
    G --> H["Extract Marker Genes to Dictionary"]
    
    subgraph "mLLMCelltype"
        H --> I1["Single Model\nannotate_clusters()"]
        H --> I2["Multi-Model Consensus\ninteractive_consensus_annotation()"]
        
        I1 --> J1["Annotation Dictionary\n{cluster_id: cell_type}"]
        I2 --> J2["Consensus Dictionary\n{cluster_id: cell_type,\nconsensus_proportion: value,\nentropy: value}"]
    end
    
    J1 --> K1["Add to AnnData\nadata.obs['cell_type'] = adata.obs['leiden'].map(annotations)"]
    J2 --> K2["Add to AnnData\nadata.obs['consensus_cell_type'] = adata.obs['leiden'].map(results['consensus'])"]
    
    K1 --> L["Visualization\nsc.pl.umap(adata, color='cell_type')"]
    K2 --> L
    K2 --> M["Uncertainty Visualization\nsc.pl.umap(adata, color='consensus_proportion')\nsc.pl.umap(adata, color='entropy')"]
    
    L --> N["Export Results\nadata.write()\nadata.obs.to_csv()"]
    M --> N
```

Sources: [python/examples/scanpy_integration_example.py](), [python/examples/discussion_mode_example.py]()

## API Reference

| Function | Description | Key Parameters |
|----------|-------------|----------------|
| `annotate_clusters()` | Annotate clusters using a single LLM | `marker_genes` (dict), `species` (str), `tissue` (str), `provider` (str), `model` (str) |
| `interactive_consensus_annotation()` | Multi-model consensus annotation | `marker_genes` (dict), `species` (str), `tissue` (str), `models` (list), `consensus_threshold` (float), `max_discussion_rounds` (int) |
| `setup_logging()` | Configure logging for mLLMCelltype | `level` (optional, default=INFO) |

Sources: [python/examples/scanpy_integration_example.py:28](), [python/examples/scanpy_integration_example.py:133-146](), [python/examples/scanpy_integration_example.py:159-168]()

## Example Usage

Below is a complete minimal example of mLLMCelltype integration with Scanpy:

```python
import scanpy as sc
from mllmcelltype import annotate_clusters, interactive_consensus_annotation, setup_logging

# Set up logging
setup_logging()

# Load and preprocess data
adata = sc.datasets.pbmc3k()
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
adata = adata[:, adata.var.highly_variable]
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, svd_solver='arpack')
sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=0.5)

# Find marker genes
sc.tl.rank_genes_groups(adata, 'leiden', method='wilcoxon')

# Extract marker genes for each cluster
marker_genes = {}
for i in range(len(adata.obs['leiden'].cat.categories)):
    genes = [adata.uns['rank_genes_groups']['names'][str(i)][j] for j in range(10)]
    marker_genes[str(i)] = genes

# Run consensus annotation
consensus_results = interactive_consensus_annotation(
    marker_genes=marker_genes,
    species="human",
    tissue="blood",
    models=["gpt-4o", "claude-3-5-sonnet-latest"],
    consensus_threshold=0.7,
    max_discussion_rounds=3
)

# Add results to AnnData
adata.obs['cell_type'] = adata.obs['leiden'].astype(str).map(consensus_results["consensus"])
adata.obs['consensus_proportion'] = adata.obs['leiden'].astype(str).map(consensus_results["consensus_proportion"])
adata.obs['entropy'] = adata.obs['leiden'].astype(str).map(consensus_results["entropy"])

# Visualize results
sc.pl.umap(adata, color='cell_type', legend_loc='on data')
sc.pl.umap(adata, color=['consensus_proportion', 'entropy'])
```

Sources: [python/examples/scanpy_integration_example.py](), [python/examples/discussion_mode_example.py]()

## Troubleshooting and Tips

### Common Issues

1. **Missing API Keys**: Ensure API keys for your chosen LLM providers are set in your environment
2. **Memory Issues**: For large datasets, consider downsampling cells or running annotations in batches
3. **Visualization Errors**: If plots don't show, check if you're in a non-interactive environment

### Best Practices

1. **Marker Gene Selection**: Include 10-20 marker genes per cluster for optimal results
2. **Species and Tissue**: Always specify correct species and tissue for context
3. **Model Selection**: Use at least 2 models for consensus annotation
4. **Consensus Threshold**: Start with 0.7 and adjust based on your stringency requirements
5. **Cache Results**: Enable caching for faster re-runs on the same data

Sources: [python/examples/scanpy_integration_example.py:100-128](), [python/examples/scanpy_integration_example.py:159-168]()

---
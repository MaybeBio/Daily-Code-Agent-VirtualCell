# Integration with Analysis Tools

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [R/inst/extdata/Cat_Heart_markers.csv](R/inst/extdata/Cat_Heart_markers.csv)
- [README.md](README.md)
- [README_CN.md](README_CN.md)
- [README_DE.md](README_DE.md)
- [README_ES.md](README_ES.md)
- [README_FR.md](README_FR.md)
- [README_JP.md](README_JP.md)
- [README_KR.md](README_KR.md)
- [assets/mLLMCelltype_logo.png](assets/mLLMCelltype_logo.png)
- [images/mLLMCelltype_visualization.pdf](images/mLLMCelltype_visualization.pdf)
- [images/mLLMCelltype_visualization.png](images/mLLMCelltype_visualization.png)
- [python/examples/consensus_example.py](python/examples/consensus_example.py)
- [python/examples/discussion_mode_example.py](python/examples/discussion_mode_example.py)
- [python/examples/scanpy_integration_example.py](python/examples/scanpy_integration_example.py)

</details>



This page documents how to integrate mLLMCelltype with popular single-cell RNA sequencing analysis tools, specifically Seurat (R) and Scanpy/AnnData (Python). It provides practical workflows and code examples for incorporating LLM-based cell type annotation into existing single-cell analysis pipelines.

## Overview of Integration Approach

mLLMCelltype is designed to seamlessly integrate with standard single-cell RNA-seq analysis workflows. The integration follows a consistent pattern regardless of which analysis tool you use:

1. Perform standard preprocessing and clustering in your analysis tool of choice
2. Extract marker genes for each cluster
3. Pass marker genes to mLLMCelltype for annotation
4. Add annotations and uncertainty metrics back to your analysis object
5. Visualize and interpret results

### Conceptual Integration Workflow

**Diagram: mLLMCelltype Integration Workflow**

```mermaid
flowchart TD
    subgraph "Input Sources"
        Seurat["Seurat Object\n(R)"]
        Scanpy["AnnData Object\n(Python)"]
        CSV["CSV/Dataframe\nof Marker Genes"]
    end
    
    subgraph "Data Preparation"
        Clustering["Perform Clustering"]
        FindMarkers["Find Marker Genes"]
        PrepareInput["Format for mLLMCelltype"]
    end
    
    subgraph "mLLMCelltype Core"
        ConsensusAnnotation["interactive_consensus_annotation()"]
        SingleModelAnnotation["annotate_cell_types()/\nannotate_clusters()"]
    end
    
    subgraph "Results Integration"
        AddAnnotations["Add Cell Type Labels"]
        AddMetrics["Add Uncertainty Metrics\n(Consensus Proportion & Entropy)"]
        CreateViz["Visualize Results"]
    end
    
    Seurat --> Clustering
    Scanpy --> Clustering
    CSV --> PrepareInput
    Clustering --> FindMarkers
    FindMarkers --> PrepareInput
    PrepareInput --> ConsensusAnnotation
    PrepareInput --> SingleModelAnnotation
    ConsensusAnnotation --> AddAnnotations
    SingleModelAnnotation --> AddAnnotations
    AddAnnotations --> AddMetrics
    AddMetrics --> CreateViz
    CreateViz --> |"Return To"| Seurat
    CreateViz --> |"Return To"| Scanpy
```

Sources: [README.md:98-213](), [README.md:217-414](), [python/examples/scanpy_integration_example.py:67-195]()

## Integration with Seurat (R)

Seurat is a widely-used R package for single-cell RNA-seq analysis. mLLMCelltype provides dedicated functions for Seurat integration.

### Key Integration Functions

**Diagram: Seurat Integration Pipeline**

```mermaid
sequenceDiagram
    participant Seurat as "Seurat Object"
    participant FindMarkers as "FindAllMarkers()"
    participant mLLMCelltype as "interactive_consensus_annotation()"
    participant Results as "consensus_results"
    participant Visual as "DimPlot/FeaturePlot"
    
    Seurat->>FindMarkers: Extract marker genes
    FindMarkers->>mLLMCelltype: Pass marker DataFrame
    mLLMCelltype->>Results: Return annotations with metrics
    Results->>Seurat: Map annotations to cell identities
    Results->>Seurat: Add uncertainty metrics to metadata
    Seurat->>Visual: Visualize annotations and metrics
```

Sources: [README.md:217-414]()

### Basic Seurat Integration Workflow

1. **Prepare your Seurat object** with standard preprocessing and clustering
2. **Find marker genes** using Seurat's `FindAllMarkers()` function
3. **Pass markers to mLLMCelltype** using `interactive_consensus_annotation()`
4. **Map results back** to your Seurat object
5. **Visualize the results** using Seurat visualization functions

```r
# Example code structure for Seurat integration
# 1. Find marker genes from your Seurat object
markers <- FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

# 2. Run consensus annotation with multiple LLM models
consensus_results <- interactive_consensus_annotation(
  input = markers,
  tissue_name = "human PBMC",  # provide tissue context
  models = c(
    "claude-3-7-sonnet-20250219",  # Anthropic
    "gpt-4o",                   # OpenAI 
    "gemini-1.5-pro",           # Google
    "qwen-max-2025-01-25"       # Alibaba
  ),
  api_keys = list(
    anthropic = "your-anthropic-key",
    openai = "your-openai-key",
    gemini = "your-google-key",
    qwen = "your-qwen-key"
  ),
  top_gene_count = 10,
  controversy_threshold = 1.0,
  entropy_threshold = 1.0
)

# 3. Add annotations to Seurat object
# Get cell type annotations from consensus_results$final_annotations  
current_clusters <- as.character(Idents(seurat_obj))
cell_types <- as.character(current_clusters)
for (cluster_id in names(consensus_results$final_annotations)) {
  cell_types[cell_types == cluster_id] <- consensus_results$final_annotations[[cluster_id]]
}
seurat_obj$cell_type <- cell_types

# 4. Add uncertainty metrics
# Extract detailed consensus results containing metrics
consensus_details <- consensus_results$initial_results$consensus_results
uncertainty_metrics <- data.frame(
  cluster_id = names(consensus_details),
  consensus_proportion = sapply(consensus_details, function(res) res$consensus_proportion),
  entropy = sapply(consensus_details, function(res) res$entropy)
)
seurat_obj$consensus_proportion <- uncertainty_metrics$consensus_proportion[match(current_clusters, uncertainty_metrics$cluster_id)]
seurat_obj$entropy <- uncertainty_metrics$entropy[match(current_clusters, uncertainty_metrics$cluster_id)]
```

Sources: [README.md:220-320]()

### Enhanced Visualization with SCpubr

For publication-quality visualization, you can use the SCpubr package to generate enhanced plots of your annotations and uncertainty metrics:

```r
library(SCpubr)
library(viridis)  # For color palettes

# Cell type annotations with SCpubr
p1 <- SCpubr::do_DimPlot(sample = seurat_obj,
                  group.by = "cell_type",
                  label = TRUE,
                  legend.position = "bottom",
                  pt.size = 1.0,
                  label.size = 4,
                  label.box = TRUE,
                  repel = TRUE)

# Consensus proportion feature plot with SCpubr
p2 <- SCpubr::do_FeaturePlot(sample = seurat_obj,
                       features = "consensus_proportion",
                       order = TRUE,
                       pt.size = 1.0,
                       enforce_symmetry = FALSE,
                       legend.title = "Consensus",
                       plot.title = "Consensus Proportion",
                       sequential.palette = "YlGnBu",
                       sequential.direction = 1)

# Shannon entropy feature plot with SCpubr
p3 <- SCpubr::do_FeaturePlot(sample = seurat_obj,
                       features = "entropy",
                       order = TRUE,
                       pt.size = 1.0,
                       enforce_symmetry = FALSE,
                       legend.title = "Entropy",
                       plot.title = "Shannon Entropy",
                       sequential.palette = "OrRd",
                       sequential.direction = -1)

# Combine plots
combined_plot <- cowplot::plot_grid(p1, p2, p3, ncol = 3)
```

Sources: [README.md:326-414]()

### Direct CSV Input in R

For cases where you already have a list of marker genes in CSV format and don't want to work directly with Seurat:

```r
# Read CSV file content
markers_file <- "path/to/your/markers.csv"
file_content <- readLines(markers_file)

# Skip header row
data_lines <- file_content[-1]

# Convert data to list format, using numeric indices as keys
marker_genes_list <- list()

# Create marker_genes_list with numeric indices
for(i in 1:length(data_lines)) {
  line <- data_lines[i]
  parts <- strsplit(line, ",", fixed = TRUE)[[1]]
  
  # First part is the cluster name
  cluster_name <- parts[1]
  
  # Use index as key (0-based index, compatible with Seurat)
  cluster_id <- as.character(i - 1)
  
  # Remaining parts are genes
  genes <- parts[-1]
  
  # Filter out NA and empty strings
  genes <- genes[!is.na(genes) & genes != ""]
  
  # Add to marker_genes_list
  marker_genes_list[[cluster_id]] <- list(genes = genes)
}

# Run consensus annotation
consensus_results <- interactive_consensus_annotation(
  input = marker_genes_list,
  tissue_name = "your tissue type",
  models = c("gemini-2.0-flash", "gpt-4o", "claude-3-7-sonnet-20250219"),
  api_keys = api_keys,
  controversy_threshold = 0.6
)
```

Sources: [README.md:417-497]()

## Integration with Scanpy (Python)

Scanpy is a Python package for single-cell analysis that uses AnnData objects. mLLMCelltype provides similar integration capabilities for Scanpy workflows.

### Key Integration Functions

**Diagram: Scanpy Integration Pipeline**

```mermaid
sequenceDiagram
    participant AnnData as "AnnData Object"
    participant RankGenes as "sc.tl.rank_genes_groups()"
    participant Extraction as "Extract marker_genes dict"
    participant mLLMCelltype as "interactive_consensus_annotation()"
    participant Results as "consensus_results"
    participant Visual as "sc.pl.umap()"
    
    AnnData->>AnnData: Preprocessing
    AnnData->>AnnData: Clustering (sc.tl.leiden)
    AnnData->>RankGenes: Find marker genes
    RankGenes->>Extraction: Extract top N genes per cluster
    Extraction->>mLLMCelltype: Pass marker dict
    mLLMCelltype->>Results: Return annotations with metrics
    Results->>AnnData: Map annotations to adata.obs
    Results->>AnnData: Add uncertainty metrics to adata.obs
    AnnData->>Visual: Visualize results
```

Sources: [README.md:98-213](), [python/examples/scanpy_integration_example.py:65-180]()

### Basic Scanpy Integration Workflow

1. **Prepare your AnnData object** with preprocessing and clustering
2. **Find marker genes** using Scanpy's `rank_genes_groups` function
3. **Extract marker genes** into a dictionary format
4. **Pass markers to mLLMCelltype** using `interactive_consensus_annotation()`
5. **Map results back** to your AnnData object
6. **Visualize the results** using Scanpy plotting functions

```python
import scanpy as sc
from mllmcelltype import interactive_consensus_annotation

# Load data and perform preprocessing
adata = sc.read_h5ad('your_data.h5ad')

# Perform clustering if not already done
if 'leiden' not in adata.obs.columns:
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=30)
    sc.tl.leiden(adata, resolution=0.8)

# Run differential expression analysis to get marker genes
sc.tl.rank_genes_groups(adata, 'leiden', method='wilcoxon')

# Extract marker genes for each cluster
marker_genes = {}
for i in range(len(adata.obs['leiden'].cat.categories)):
    # Extract top 10 genes for each cluster
    genes = [adata.uns['rank_genes_groups']['names'][str(i)][j] for j in range(10)]
    marker_genes[str(i)] = genes

# Set API keys for your providers
import os
os.environ["OPENAI_API_KEY"] = "your-openai-api-key"
os.environ["ANTHROPIC_API_KEY"] = "your-anthropic-api-key"
os.environ["GEMINI_API_KEY"] = "your-gemini-api-key"

# Run consensus annotation with multiple models
consensus_results = interactive_consensus_annotation(
    marker_genes=marker_genes,
    species="human",
    tissue="blood",
    models=["gpt-4o", "claude-3-7-sonnet-20250219", "gemini-1.5-pro"],
    consensus_threshold=0.7,
    max_discussion_rounds=3
)

# Access the final consensus annotations from the dictionary
final_annotations = consensus_results["consensus"]

# Add consensus annotations to AnnData object
adata.obs['consensus_cell_type'] = adata.obs['leiden'].astype(str).map(final_annotations)

# Add uncertainty metrics to AnnData object
adata.obs['consensus_proportion'] = adata.obs['leiden'].astype(str).map(consensus_results["consensus_proportion"])
adata.obs['entropy'] = adata.obs['leiden'].astype(str).map(consensus_results["entropy"])

# Visualize results
sc.pl.umap(adata, color='consensus_cell_type', legend_loc='right', frameon=True, 
           title='mLLMCelltype Consensus Annotations')
```

Sources: [README.md:98-188](), [python/examples/scanpy_integration_example.py:65-180]()

### Enhanced Visualization in Python

For more customized and publication-ready visualizations in Python:

```python
import matplotlib.pyplot as plt

# Set figure size and style
plt.rcParams['figure.figsize'] = (10, 8)
plt.rcParams['font.size'] = 12

# Create a more publication-ready UMAP
fig, ax = plt.subplots(1, 1, figsize=(12, 10))
sc.pl.umap(adata, color='consensus_cell_type', legend_loc='on data', 
         frameon=True, title='mLLMCelltype Consensus Annotations',
         palette='tab20', size=50, legend_fontsize=12, 
         legend_fontoutline=2, ax=ax)

# Visualize uncertainty metrics
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 7))
sc.pl.umap(adata, color='consensus_proportion', ax=ax1, title='Consensus Proportion',
         cmap='viridis', vmin=0, vmax=1, size=30)
sc.pl.umap(adata, color='entropy', ax=ax2, title='Annotation Uncertainty (Shannon Entropy)',
         cmap='magma', vmin=0, size=30)
plt.tight_layout()
```

Sources: [README.md:189-213]()

## Advanced Integration Patterns

### Model Comparison in R/Seurat

You can compare annotations from different models by running `annotate_cell_types()` multiple times with different models:

```r
# Define models to test
models_to_test <- c(
  "claude-3-7-sonnet-20250219",  # Anthropic
  "gpt-4o",                      # OpenAI
  "gemini-1.5-pro",              # Google
  "qwen-max-2025-01-25"          # Alibaba
)

# API keys for different providers
api_keys <- list(
  anthropic = "your-anthropic-key",
  openai = "your-openai-key",
  gemini = "your-gemini-key",
  qwen = "your-qwen-key"
)

# Test each model and store results
results <- list()
for (model in models_to_test) {
  provider <- get_provider(model)
  api_key <- api_keys[[provider]]
  
  # Run annotation
  results[[model]] <- annotate_cell_types(
    input = pbmc_markers,
    tissue_name = "human PBMC",
    model = model,
    api_key = api_key,
    top_gene_count = 10
  )
  
  # Add to Seurat object
  column_name <- paste0("cell_type_", gsub("[^a-zA-Z0-9]", "_", model))
  seurat_obj[[column_name]] <- plyr::mapvalues(
    x = as.character(Idents(seurat_obj)),
    from = as.character(0:(length(results[[model]])-1)),
    to = results[[model]]
  )
}

# Create a multi-panel visualization comparing model predictions
plots <- list()
for (model in models_to_test) {
  column_name <- paste0("cell_type_", gsub("[^a-zA-Z0-9]", "_", model))
  plots[[model]] <- DimPlot(seurat_obj, group.by = column_name, label = TRUE) + 
    ggtitle(model) + NoLegend()
}

# Combine plots
CombinePlots(plots, ncol = 2)
```

Sources: [README.md:597-641]()

### Model Comparison in Python/Scanpy

Similarly, you can compare annotations from different models in Python:

```python
from mllmcelltype import annotate_clusters

# Define models to test 
models = ["gpt-4o", "claude-3-7-sonnet-20250219", "gemini-1.5-pro"]

# Run annotation with each model individually and store results
for model in models:
    # Determine provider
    if "gpt" in model:
        provider = "openai"
    elif "claude" in model:
        provider = "anthropic"
    elif "gemini" in model:
        provider = "gemini"
        
    # Run annotation with single model
    annotations = annotate_clusters(
        marker_genes=marker_genes,
        species="human", 
        tissue="blood",
        provider=provider,
        model=model
    )
    
    # Create column name based on model
    column_name = f"cell_type_{model.replace('-','_')}"
    
    # Add to AnnData object
    adata.obs[column_name] = adata.obs['leiden'].astype(str).map(annotations)

# Create multi-panel visualization
sc.settings.figdir = './figures'
for model in models:
    column_name = f"cell_type_{model.replace('-','_')}"
    sc.pl.umap(adata, color=column_name, title=model, 
               save=f"_{model}_annotation.png")
```

Sources: [python/examples/scanpy_integration_example.py:130-153]()

## Integration Architecture

**Diagram: Code Structure for Integration**

```mermaid
graph TD
    subgraph "R Package"
        R_interactive_consensus["interactive_consensus_annotation() <br> Main integration function"]
        R_annotate_cell_types["annotate_cell_types() <br> Single model annotation"]
        R_get_provider["get_provider() <br> Determines API provider"]
        R_process_results["process_results() <br> Handles response processing"]
    end

    subgraph "Python Package"
        P_interactive_consensus["interactive_consensus_annotation() <br> Main integration function"]
        P_annotate_clusters["annotate_clusters() <br> Single model annotation"]
        P_get_provider["get_provider() <br> Determines API provider"]
        P_process_model_response["process_model_response() <br> Handles response processing"]
    end

    subgraph "Analysis Tools"
        Seurat["Seurat FindAllMarkers()"]
        Scanpy["Scanpy rank_genes_groups()"]
    end

    Seurat -->|"Marker gene dataframe"| R_interactive_consensus
    Scanpy -->|"Marker gene dictionary"| P_interactive_consensus
    
    R_interactive_consensus --> R_annotate_cell_types
    R_annotate_cell_types --> R_get_provider
    R_get_provider --> R_process_results
    
    P_interactive_consensus --> P_annotate_clusters
    P_annotate_clusters --> P_get_provider
    P_get_provider --> P_process_model_response
```

Sources: [README.md:98-213](), [README.md:217-414]()

## Best Practices for Integration

### Input Data Considerations

- **Gene symbols**: Ensure genes are represented as gene symbols (e.g., KCNJ8, PDGFRA) not as Ensembl IDs (e.g., ENSG00000176771)
- **Number of marker genes**: 10-20 marker genes per cluster is usually optimal
- **Cluster indices**: mLLMCelltype uses 0-based indices for clusters (compatible with Seurat)

### API Key Management

In R:
```r
api_keys <- list(
  openai = "your-openai-key",
  anthropic = "your-anthropic-key",
  gemini = "your-gemini-key",
  qwen = "your-qwen-key" 
)
```

In Python:
```python
import os
os.environ["OPENAI_API_KEY"] = "your-openai-api-key"
os.environ["ANTHROPIC_API_KEY"] = "your-anthropic-api-key" 
os.environ["GEMINI_API_KEY"] = "your-gemini-api-key"
os.environ["QWEN_API_KEY"] = "your-qwen-api-key"
```

### Tissue and Species Context

Always provide tissue and species context for better accuracy:

In R:
```r
consensus_results <- interactive_consensus_annotation(
  input = markers,
  tissue_name = "human PBMC",  # Tissue context
  # ... other parameters
)
```

In Python:
```python
consensus_results = interactive_consensus_annotation(
    marker_genes=marker_genes,
    species="human",  # Species context
    tissue="blood",   # Tissue context
    # ... other parameters
)
```

Sources: [README.md:98-213](), [README.md:217-414]()

## Troubleshooting Integration Issues

| Issue | Possible Cause | Solution |
|-------|----------------|----------|
| Missing cell type annotations | Incorrect cluster indices | Ensure cluster indices match between extraction and mapping |
| API connection errors | Invalid API keys | Check API key validity and quotas |
| Poor annotation quality | Insufficient marker genes | Provide more or better quality marker genes |
| | Missing tissue context | Add specific tissue and species information |
| Memory issues with large datasets | Too many cells | Use cluster-level annotation rather than cell-level |
| No markers for some clusters | Weak clustering | Adjust clustering resolution or filtering |

Sources: [README.md:349-382](), [README.md:432-460]()

## Summary

mLLMCelltype integrates seamlessly with both Seurat and Scanpy/AnnData workflows to provide high-quality cell type annotations using large language models. The integration process follows a consistent pattern:

1. Extract marker genes from your analysis tool
2. Pass these markers to mLLMCelltype 
3. Return annotations to your analysis object
4. Add uncertainty metrics for quality assessment
5. Visualize and interpret results

By following the patterns described in this document, you can enhance your single-cell RNA-seq analysis with state-of-the-art LLM-based cell type annotation.

---
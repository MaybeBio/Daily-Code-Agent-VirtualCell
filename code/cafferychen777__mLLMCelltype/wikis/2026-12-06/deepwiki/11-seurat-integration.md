# Seurat Integration

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [README_CN.md](README_CN.md)
- [assets/mLLMCelltype_logo.png](assets/mLLMCelltype_logo.png)
- [images/mLLMCelltype_visualization.pdf](images/mLLMCelltype_visualization.pdf)
- [images/mLLMCelltype_visualization.png](images/mLLMCelltype_visualization.png)

</details>



This document provides a technical guide for integrating mLLMCelltype with Seurat for automated cell type annotation in single-cell RNA sequencing analysis workflows. It details the specific data flow between Seurat objects and mLLMCelltype functions, and explains how to incorporate annotation results back into Seurat for visualization and downstream analysis.

## Overview

mLLMCelltype provides seamless integration with Seurat, a popular R framework for single-cell analysis. The integration allows researchers to leverage the clustering capabilities of Seurat and the powerful multi-LLM annotation approach of mLLMCelltype to accurately identify cell types in scRNA-seq data.

Diagram: mLLMCelltype-Seurat Integration Architecture

```mermaid
flowchart TD
    seuratObj["Seurat Object"] --> findMarkers["FindAllMarkers()"]
    findMarkers --> markerDF["markers_dataframe"]
    markerDF --> interactive["interactive_consensus_annotation()"]
    interactive --> results["consensus_results"]
    results --> addAnnotations["Add to Seurat Metadata"]
    addAnnotations --> annotatedSeurat["Annotated Seurat Object"]
    
    subgraph "Seurat Framework"
        seuratObj
        findMarkers
        markerDF
        annotatedSeurat
    end
    
    subgraph "mLLMCelltype Framework"
        interactive
        results
        subgraph "Result Components"
            annotations["final_annotations"]
            metrics["uncertainty_metrics"]
        end
    end
    
    results --> annotations
    results --> metrics
    annotations --> addAnnotations
    metrics --> addAnnotations
```

Sources: [README.md:217-324]()

## Data Exchange Between Systems

The integration between Seurat and mLLMCelltype involves specific data formats and transformations:

Diagram: Data Flow and Transformation

```mermaid
flowchart LR
    findMarkers["FindAllMarkers()"] --> markerDF["marker_dataframe"]
    
    subgraph "Input Processing"
        markerDF --> formatCheck["Check Format"]
        formatCheck -->|"data.frame/tibble"| directInput["Direct Input"]
        formatCheck -->|"other format"| conversionNeeded["Conversion"]
        conversionNeeded --> extractCluster["Extract cluster column"]
        conversionNeeded --> extractGenes["Extract gene columns"]
        extractCluster --> formattedInput["Formatted Input"]
        extractGenes --> formattedInput
    end
    
    formattedInput --> interactive["interactive_consensus_annotation()"]
    interactive --> consensusResults["consensus_results (list)"]
    
    subgraph "Output Processing"
        consensusResults --> finalAnnotations["$final_annotations"]
        consensusResults --> consensusMetrics["$initial_results$consensus_results"]
        finalAnnotations --> addToCellType["pbmc$cell_type"]
        consensusMetrics --> extractMetrics["Extract uncertainty metrics"]
        extractMetrics --> consensusProp["$consensus_proportion"]
        extractMetrics --> entropyVals["$entropy"]
        consensusProp --> addToMetadata["Add to Seurat metadata"]
        entropyVals --> addToMetadata
    end
```

### Input Data Format

When using Seurat's `FindAllMarkers()` output with mLLMCelltype, the following format requirements apply:

| Seurat Component | mLLMCelltype Requirement | Notes |
|------------------|--------------------------|-------|
| `cluster` column | Cluster identifier | Must be 0-based indices |
| Gene names | Marker genes | Should be gene symbols, not Ensembl IDs |
| `avg_log2FC` | Optional but recommended | Used for ranking markers |
| `p_val_adj` | Optional but helpful | Used for filtering significant markers |

### Output Data Structure

The output from mLLMCelltype's `interactive_consensus_annotation()` is a nested list with the following components:

| Component | Description | Integration with Seurat |
|-----------|-------------|-------------------------|
| `$final_annotations` | List mapping cluster IDs to cell types | Added as `$cell_type` column |
| `$initial_results$consensus_results` | List with consensus details | Source for uncertainty metrics |
| `$consensus_proportion` | Agreement level between models | Added as metadata column |
| `$entropy` | Annotation uncertainty measure | Added as metadata column |

Sources: [README.md:293-320]()

## Workflow Steps

### 1. Setting Up Your Seurat Object

First, prepare your Seurat object with standard preprocessing and clustering if not already done:

```r
# Standard Seurat preprocessing
pbmc <- NormalizeData(pbmc)
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
pbmc <- ScaleData(pbmc)
pbmc <- RunPCA(pbmc)
pbmc <- FindNeighbors(pbmc, dims = 1:10)
pbmc <- FindClusters(pbmc, resolution = 0.5)
pbmc <- RunUMAP(pbmc, dims = 1:10)
```

### 2. Finding Marker Genes

Use Seurat's `FindAllMarkers()` function to identify marker genes for each cluster:

```r
# Find marker genes for each cluster
pbmc_markers <- FindAllMarkers(pbmc,
                              only.pos = TRUE,
                              min.pct = 0.25,
                              logfc.threshold = 0.25)
```

Sources: [README.md:237-244]()

### 3. Running mLLMCelltype Annotation

Use the marker genes dataframe as input for mLLMCelltype:

```r
# Set up cache directory to speed up processing
cache_dir <- "./mllmcelltype_cache"
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

# Run consensus annotation with multiple LLM models
consensus_results <- interactive_consensus_annotation(
  input = pbmc_markers,
  tissue_name = "human PBMC",  # provide tissue context
  models = c(
    "claude-3-7-sonnet-20250219",  # Anthropic
    "gpt-4o",                      # OpenAI
    "gemini-1.5-pro",              # Google
    "qwen-max-2025-01-25"          # Alibaba
  ),
  api_keys = list(
    anthropic = "your-anthropic-key",
    openai = "your-openai-key",
    gemini = "your-google-key",
    qwen = "your-qwen-key"
  ),
  top_gene_count = 10,
  controversy_threshold = 1.0,
  entropy_threshold = 1.0,
  cache_dir = cache_dir
)
```

Sources: [README.md:246-288]()

### 4. Adding Annotations to Seurat Object

Add the annotation results back to your Seurat object:

```r
# Extract cell type annotations
cluster_to_celltype_map <- consensus_results$final_annotations

# Create new cell type identifier column
current_clusters <- as.character(Idents(pbmc))
cell_types <- current_clusters
for (cluster_id in names(cluster_to_celltype_map)) {
  cell_types[cell_types == cluster_id] <- cluster_to_celltype_map[[cluster_id]]
}

# Add cell type annotations to Seurat object
pbmc$cell_type <- cell_types

# Add uncertainty metrics
consensus_details <- consensus_results$initial_results$consensus_results
uncertainty_metrics <- data.frame(
  cluster_id = names(consensus_details),
  consensus_proportion = sapply(consensus_details, function(res) res$consensus_proportion),
  entropy = sapply(consensus_details, function(res) res$entropy)
)

pbmc$consensus_proportion <- uncertainty_metrics$consensus_proportion[match(current_clusters, uncertainty_metrics$cluster_id)]
pbmc$entropy <- uncertainty_metrics$entropy[match(current_clusters, uncertainty_metrics$cluster_id)]
```

Sources: [README.md:293-320]()

### 5. Visualizing Results

Visualize your annotations using Seurat's built-in functions or enhanced visualization with SCpubr:

```r
# Basic visualization with Seurat
DimPlot(pbmc, group.by = "cell_type", label = TRUE) +
  ggtitle("mLLMCelltype Annotations")

# Enhanced visualization with SCpubr
if (!requireNamespace("SCpubr", quietly = TRUE)) {
  remotes::install_github("enblacar/SCpubr")
}
library(SCpubr)
library(viridis)  # For color palettes

# Cell type visualizations
p1 <- SCpubr::do_DimPlot(sample = pbmc,
                  group.by = "cell_type",
                  label = TRUE,
                  legend.position = "bottom",
                  pt.size = 1.0,
                  label.size = 4,
                  label.box = TRUE,
                  repel = TRUE,
                  plot.title = "Cell Type")

# Consensus proportion feature plot
p2 <- SCpubr::do_FeaturePlot(sample = pbmc,
                       features = "consensus_proportion",
                       order = TRUE,
                       pt.size = 1.0,
                       enforce_symmetry = FALSE,
                       legend.title = "Consensus",
                       plot.title = "Consensus Proportion",
                       sequential.palette = "YlGnBu")

# Shannon entropy feature plot
p3 <- SCpubr::do_FeaturePlot(sample = pbmc,
                       features = "entropy",
                       order = TRUE,
                       pt.size = 1.0,
                       enforce_symmetry = FALSE,
                       legend.title = "Entropy",
                       plot.title = "Shannon Entropy",
                       sequential.palette = "OrRd")

# Combine plots with equal widths
combined_plot <- cowplot::plot_grid(p1, p2, p3, ncol = 3, rel_widths = c(1.2, 1.2, 1.2))
```

Sources: [README.md:333-414]()

## Alternative Approaches

### Using Single Model Annotation

If you prefer to use a single LLM model instead of the consensus approach:

```r
# Run cell type annotation with a single LLM model
single_model_results <- annotate_cell_types(
  input = pbmc_markers,
  tissue_name = "human PBMC",
  model = "claude-3-7-sonnet-20250219",
  api_key = "your-anthropic-key",
  top_gene_count = 10
)

# Add to Seurat object
pbmc$cell_type <- plyr::mapvalues(
  x = as.character(Idents(pbmc)),
  from = as.character(0:(length(single_model_results)-1)),
  to = single_model_results
)
```

Sources: [README.md:536-593]()

### Comparing Multiple LLM Models

To compare annotations from different models:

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
  pbmc[[column_name]] <- plyr::mapvalues(
    x = as.character(Idents(pbmc)),
    from = as.character(0:(length(results[[model]])-1)),
    to = results[[model]]
  )
}
```

Sources: [README.md:602-639]()

### Using CSV Input Instead of Seurat Object

If you have marker genes in a CSV file rather than a Seurat object:

```r
# Read CSV file content
markers_file <- "path/to/your/markers.csv"
file_content <- readLines(markers_file)

# Skip header row
data_lines <- file_content[-1]

# Convert data to list format, using numeric indices as keys
marker_genes_list <- list()

# First collect all cluster names
for(line in data_lines) {
  parts <- strsplit(line, ",", fixed = TRUE)[[1]]
  # Process each line
}

# Then create marker_genes_list with numeric indices (0-based, compatible with Seurat)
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
consensus_results <- 
  interactive_consensus_annotation(
    input = marker_genes_list,
    tissue_name = "your tissue type",
    models = c("gpt-4o", "claude-3-7-sonnet-20250219"),
    api_keys = list(
      openai = "your-openai-key",
      anthropic = "your-anthropic-key"
    )
  )
```

Sources: [README.md:435-501]()

## Implementation Details

### Cluster ID Handling

mLLMCelltype strictly expects 0-based cluster indices, which is compatible with Seurat's default clustering scheme. Recent updates have added strict validation to ensure correct index handling:

```
# In v1.1.4, strict validation was added for cluster indices
# Error message: "Input validation failed: cluster indices must be 0-based"
```

Sources: [README.md:36-46]()

### Mapping Results to Seurat Metadata

The mapping between mLLMCelltype results and Seurat object metadata follows this pattern:

```
consensus_results$final_annotations[[cluster_id]] → Seurat$cell_type
consensus_results$initial_results$consensus_results[[cluster_id]]$consensus_proportion → Seurat$consensus_proportion
consensus_results$initial_results$consensus_results[[cluster_id]]$entropy → Seurat$entropy
```

## Troubleshooting

### Common Issues

1. **Cluster Indexing Mismatch**:  
   Error: "Input validation failed: cluster indices must be 0-based"  
   Solution: Ensure your Seurat clusters are 0-based (this is typically the default in Seurat). The package now has strict validation for 0-based indices as of v1.1.4.

2. **Marker Gene Format**:  
   Issue: Poor annotation quality  
   Solution: Ensure genes are provided as gene symbols (e.g., KCNJ8, PDGFRA) rather than Ensembl IDs (e.g., ENSG00000176771).

3. **API Key Configuration**:  
   Error: "Failed to authenticate with provider"  
   Solution: Verify API keys are correctly set in the `api_keys` list.

4. **Negative Cluster Indices**:  
   Error related to negative indices (-1)  
   Solution: This was fixed in v1.1.4. Ensure you're using the latest version of the package.

Sources: [README.md:36-46]()

## Example Output Visualization

mLLMCelltype provides publication-ready visualization capabilities when integrated with Seurat, showing cell type annotations alongside uncertainty metrics:

```r
# The visualization will show:
# 1. Left panel: Cell type annotations on UMAP projection
# 2. Middle panel: Consensus proportion (deeper blue = stronger agreement)
# 3. Right panel: Shannon entropy (deeper red = lower uncertainty)
```

For full code examples of creating publication-ready visualizations, refer to the main R usage examples in the README.

Sources: [README.md:644-651]()

---
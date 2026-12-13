

Welcome to CASSIA - a powerful multi-agent LLM framework for automated, accurate, and interpretable single-cell RNA-seq cell type annotation. This guide will help you get started with CASSIA in minutes, whether you're working with Python or R.

CASSIA leverages cutting-edge language models (OpenAI, Anthropic, OpenRouter, and open-source models) to analyze marker gene expression data and provide detailed cell type annotations with quality scores, reasoning explanations, and comprehensive HTML reports.

![CASSIA Logo](https://github.com/ElliotXie/CASSIA/blob/main/docs/finallogo.png?raw=true)

## What Makes CASSIA Unique

| Feature | Description |
|---------|-------------|
| **Reference-free** | No external database required - relies purely on marker gene patterns |
| **Interpretable** | Provides reasoning and marker validation for each annotation |
| **Quality Scores** | Quantifies annotation reliability with 0-100 confidence metrics |
| **Multi-agent Architecture** | Specialized agents for annotation, validation, formatting, scoring, and reporting |
| **Cross-platform** | Supports both Python and R workflows with identical functionality |
| **Flexible Integration** | Works with Seurat (`FindAllMarkers`) and Scanpy (`tl.rank_genes_groups`) output |

## Architecture Overview

CASSIA's multi-agent system orchestrates specialized AI components to deliver accurate cell type annotations:

```mermaid
flowchart TB
    subgraph Input["Input Layer"]
        A[Marker Data<br/>Seurat/Scanpy format]
        B[API Keys<br/>OpenAI/Anthropic/OpenRouter]
    end
    
    subgraph Pipeline["CASSIA Pipeline"]
        C[runCASSIA<br/>Single Cluster]
        D[runCASSIA_batch<br/>Multiple Clusters]
        E[runCASSIA_pipeline<br/>End-to-End Workflow]
    end
    
    subgraph Agents["Multi-Agent System"]
        F[Annotation Agent<br/>Cell type identification]
        G[Validator Agent<br/>Quality validation]
        H[Scoring Agent<br/>Confidence metrics]
        I[Annotation Boost<br/>Iterative deep analysis]
        J[Merging Agent<br/>Hierarchical organization]
    end
    
    subgraph Output["Output Layer"]
        K[Annotation Results<br/>JSON/CSV]
        L[HTML Reports<br/>Interactive dashboards]
        M[Quality Scores<br/>0-100 metrics]
    end
    
    A --> C
    A --> D
    A --> E
    B --> F
    B --> G
    B --> H
    B --> I
    B --> J
    
    C --> F
    C --> G
    C --> H
    D --> F
    D --> G
    D --> H
    E --> F
    E --> G
    E --> H
    E --> I
    E --> J
    
    F --> K
    F --> L
    G --> M
    H --> M
    I --> L
    J --> L
```

Sources: [CASSIA_python/README.md](CASSIA_python/README.md#L1-L20), [CASSIA_python/CASSIA/__init__.py](CASSIA_python/CASSIA/__init__.py#L1-L50)

## Installation

### Python Installation

Install CASSIA directly from PyPI:

```bash
pip install CASSIA
```

For optional RAG (Retrieval-Augmented Generation) functionality:

```bash
pip install CASSIA_rag
```

### R Installation

For R users, install from GitHub:

```r
install.packages("reticulate")
install.packages("devtools")
library(devtools)
devtools::install_github("ElliotXie/CASSIA/CASSIA_R")
```

Sources: [CASSIA_python/README.md](CASSIA_python/README.md#L24-L35), [CASSIA_example/CASSIA_tutorial_final.Rmd](CASSIA_example/CASSIA_tutorial_final.Rmd#L12-L20)

## Setting Up API Keys

CASSIA requires at least one valid API key to function. Supported providers include OpenAI, Anthropic, and OpenRouter.

### Python

```python
import CASSIA

# Set API keys for different providers
CASSIA.set_api_key("your-openai-key", provider="openai")
CASSIA.set_api_key("your-anthropic-key", provider="anthropic")
CASSIA.set_api_key("your-openrouter-key", provider="openrouter")
```

### R

```r
library(CASSIA)

# Set API keys (persist = TRUE saves for future sessions)
setLLMApiKey("your_openai_api_key", provider = "openai", persist = TRUE)
setLLMApiKey("your_anthropic_api_key", provider = "anthropic", persist = TRUE)
setLLMApiKey("your_openrouter_api_key", provider = "openrouter", persist = TRUE)
```

> [!TIP]
> OpenRouter is recommended as the default provider as it offers access to multiple models (OpenAI, Anthropic, Google) with a single API key, often at lower costs. Configure it first before testing other providers.

Sources: [CASSIA_python_tutorial.ipynb](CASSIA_example/CASSIA_python_tutorial.ipynb#L40-L45), [CASSIA_tutorial_final.Rmd](CASSIA_example/CASSIA_tutorial_final.Rmd#L33-L38)

## Your First Annotation

Let's start with a simple single-cluster annotation to understand the workflow.

### Loading Example Data

CASSIA includes built-in example marker datasets for testing:

**Python:**
```python
# Load processed marker data (ready to use)
processed_markers = CASSIA.loadmarker(marker_type="processed")

# Load unprocessed marker data (Seurat FindAllMarkers format)
unprocessed_markers = CASSIA.loadmarker(marker_type="unprocessed")

# List available marker types
print(CASSIA.list_available_markers())
# Output: ['processed', 'unprocessed', 'subcluster_results']
```

**R:**
```r
library(CASSIA)

# Load example markers
markers_processed <- loadExampleMarkers(processed = TRUE)
markers_unprocessed <- loadExampleMarkers(processed = FALSE)

# Preview the data
head(markers_processed)
```

Sources: [CASSIA_python_tutorial.ipynb](CASSIA_example/CASSIA_python_tutorial.ipynb#L46-L54), [CASSIA_R/R/data.R](CASSIA_R/R/data.R#L1-L40)

### Single Cluster Annotation

Annotate a single cell cluster using the `runCASSIA` function:

**Python:**
```python
# Prepare marker list for a single cluster
cluster_name = "plasma cell"
n_genes = 30

# Get markers from processed data
import pandas as pd
marker_df = pd.read_csv("path/to/processed.csv")
cluster_row = marker_df[marker_df['Broad.cell.type'] == cluster_name]
marker_list = cluster_row['Top.Markers'].values[0].split(',')[:n_genes]

# Run annotation
result, conversation_history, _ = CASSIA.runCASSIA(
    model="google/gemini-2.5-flash",
    temperature=0.3,
    marker_list=marker_list,
    tissue="large intestine",
    species="human",
    provider="openrouter",
    validator_involvement="v1"
)

print(f"Main cell type: {result['main_cell_type']}")
print(f"Sub cell types: {result['sub_cell_types']}")
```

**R:**
```r
# Run single annotation
result <- CASSIA::runCASSIA(
  model = "google/gemini-2.5-flash",
  temperature = 0.3,
  marker_list = marker_df,
  tissue = "large intestine",
  species = "human",
  provider = "openrouter",
  validator_involvement = "v1"
)

print(paste("Main cell type:", result$main_cell_type))
print(paste("Sub cell types:", paste(result$sub_cell_types, collapse = ", ")))
```

Sources: [Test/01_single_annotation/test_single_annotation.py](Test/01_single_annotation/test_single_annotation.py#L60-L90), [Test/01_single_annotation/test_single_annotation.R](Test/01_single_annotation/test_single_annotation.R#L50-L75)

## Batch Annotation

For multiple clusters, use the batch processing function:

### Python Batch Processing

```python
# Run batch annotation on all clusters
CASSIA.runCASSIA_batch(
    marker = unprocessed_markers,
    output_name = "intestine_analysis",
    model = "google/gemini-2.5-flash",
    tissue = "large intestine",
    species = "human",
    max_workers = 6,  # Parallel processing of 6 clusters
    n_genes = 50,
    provider = "openrouter"
)
```

### R Batch Processing

```r
# Run batch annotation
CASSIA::runCASSIA_batch(
  marker = markers_unprocessed,
  output_name = "intestine_analysis",
  model = "google/gemini-2.5-flash",
  tissue = "large intestine",
  species = "human",
  max_workers = 6,
  n_genes = 50,
  provider = "openrouter"
)
```

Sources: [CASSIA_python_tutorial.ipynb](CASSIA_example/CASSIA_python_tutorial.ipynb#L85-L100), [CASSIA_python/CASSIA/__init__.py](CASSIA_python/CASSIA/__init__.py#L30-L35)

## End-to-End Pipeline

For a complete automated workflow including annotation, scoring, boost analysis, and report generation, use the pipeline function:

### Quick Pipeline Example

```python
# Run complete CASSIA pipeline
CASSIA.runCASSIA_pipeline(
    output_file_name = "FastAnalysisResults",
    tissue = "large intestine",
    species = "human",
    marker = unprocessed_markers,
    max_workers = 6,
    overall_provider = "openrouter",
    score_threshold = 75
)
```

### Advanced Pipeline Configuration

```python
# Full pipeline with custom model settings
CASSIA.runCASSIA_pipeline(
    output_file_name = "DetailedAnalysisResults",
    tissue = "large intestine",
    species = "human",
    marker = unprocessed_markers,
    max_workers = 6,
    
    # Annotation settings
    annotation_model = "openai/gpt-4o-2024-11-20",
    annotation_provider = "openrouter",
    
    # Scoring settings
    score_model = "anthropic/claude-3.5-sonnet",
    score_provider = "openrouter",
    score_threshold = 75,
    
    # Annotation boost for deep analysis
    annotationboost_model = "anthropic/claude-3.5-sonnet",
    annotationboost_provider = "openrouter",
    
    # Additional options
    validator_involvement = "v1",
    merge_annotations = True,
    ranking_method = "avg_log2FC",
    report_style = "per_iteration"
)
```

Sources: [CASSIA_python/README.md](CASSIA_python/README.md#L40-L55), [CASSIA_python/CASSIA/pipeline/pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L30-L120)

## Parameter Reference

### Core Functions Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `model` | str | Required | LLM model name (e.g., "google/gemini-2.5-flash") |
| `provider` | str | "openrouter" | API provider: "openai", "anthropic", or "openrouter" |
| `temperature` | float | 0.3 | Response randomness (0.0-1.0, lower = more deterministic) |
| `marker_list` | list/df | Required | Marker gene list or DataFrame |
| `tissue` | str | Required | Tissue type (e.g., "large intestine") |
| `species` | str | Required | Species (e.g., "human", "mouse") |
| `max_workers` | int | 4 | Number of parallel workers for batch processing |
| `n_genes` | int | 30 | Number of top marker genes to use |
| `validator_involvement` | str | "v1" | Validator version: "v0" (strict), "v1" (moderate), "v2" (lenient) |

### Pipeline-Specific Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `overall_provider` | str | "openrouter" | Default provider for all pipeline stages |
| `annotation_model` | str | Provider default | Override model for annotation stage |
| `score_model` | str | Provider default | Override model for scoring stage |
| `score_threshold` | float | 75 | Minimum quality score (0-100) |
| `merge_annotations` | bool | True | Whether to merge hierarchical annotations |
| `ranking_method` | str | "avg_log2FC" | Gene ranking method |
| `auto_convert_ids` | bool | True | Auto-convert Ensembl/Entrez IDs to symbols |

Sources: [CASSIA_python/CASSIA/pipeline/pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L40-L100)

## Understanding the Workflow

```mermaid
flowchart LR
    A[Start] --> B[Install CASSIA<br/>pip install CASSIA]
    B --> C[Configure API Keys<br/>set_api_key]
    C --> D[Prepare Marker Data<br/>Seurat/Scanpy format]
    D --> E{Choose Analysis Type}
    
    E --> F[Single Cluster<br/>runCASSIA]
    E --> G[Batch Processing<br/>runCASSIA_batch]
    E --> H[Full Pipeline<br/>runCASSIA_pipeline]
    
    F --> I[Review Results<br/>JSON + HTML Report]
    G --> I
    H --> I
    
    I --> J[Explore Quality Scores<br/>0-100 confidence]
    J --> K[Validate Annotations<br/>Marker patterns]
    K --> L[Iterate if Needed<br/>Adjust parameters]
    L --> E
    
    I --> M[Success<br/>Export for downstream analysis]
```

## Project Structure

```
CASSIA/
├── CASSIA_python/              # Python package
│   ├── CASSIA/
│   │   ├── core/              # Core utilities (LLM, validation, markers)
│   │   ├── agents/            # Multi-agent modules
│   │   │   ├── annotation_boost/
│   │   │   ├── merging/
│   │   │   ├── reference_agent/
│   │   │   ├── subclustering/
│   │   │   └── uncertainty/
│   │   ├── engine/            # Main analysis functions
│   │   ├── evaluation/        # Scoring and comparison
│   │   ├── reports/           # HTML report generation
│   │   └── data/              # Example marker datasets
│   └── setup.py
│
├── CASSIA_R/                   # R package
│   ├── R/                     # R function exports
│   └── inst/                  # Installation files
│
├── CASSIA_example/             # Tutorial notebooks
│   ├── CASSIA_python_tutorial.ipynb
│   └── CASSIA_tutorial_final.Rmd
│
├── Test/                       # Comprehensive test suite
│   ├── config/                # Test configurations
│   ├── shared/                # Shared utilities
│   ├── data/                  # Test datasets
│   └── 01-22/                 # Individual test modules
│
└── docs/                       # Documentation
    └── CASSIA_Tutorial_Web/
```

Sources: [README.md](docs/README.md), [Test/README.md](Test/README.md#L30-L60)

## Example: Complete Workflow

Here's a complete example showing how to process a dataset from start to finish:

```python
# Step 1: Setup
import CASSIA
CASSIA.set_api_key("your-key", provider="openrouter")

# Step 2: Load your marker data
# Assuming you have Seurat FindAllMarkers output
import pandas as pd
my_markers = pd.read_csv("my_seurat_markers.csv")

# Step 3: Run the complete pipeline
CASSIA.runCASSIA_pipeline(
    output_file_name = "MyDataset_Analysis",
    tissue = "lung",
    species = "mouse",
    marker = my_markers,
    max_workers = 8,
    overall_provider = "openrouter",
    score_threshold = 70,
    ranking_method = "avg_log2FC",
    report_style = "per_iteration"
)

# Step 4: Results are saved automatically:
# - MyDataset_Analysis/ (output directory)
#   ├── annotation_results.csv
#   ├── quality_scores.csv
#   ├── merged_annotations.csv
#   └── reports/
#       ├── index.html
#       ├── cluster_1.html
#       ├── cluster_2.html
#       └── ...
```

Sources: [CASSIA_python_tutorial.ipynb](CASSIA_example/CASSIA_python_tutorial.ipynb#L1-L150)

> [!TIP]
> The pipeline automatically creates organized output directories with timestamped folders, making it easy to track different analysis runs and compare results. Check the generated HTML report for detailed reasoning, marker validation, and quality metrics for each cluster.

## Troubleshooting

### Common Issues

**Problem**: `API key not found` error
- **Solution**: Ensure you've set at least one API key using `set_api_key()` before running any analysis

**Problem**: Marker data format incorrect
- **Solution**: Your marker data should have columns like `gene`, `avg_log2FC`, `pct.1`, `pct.2` (Seurat format) or `Broad.cell.type`, `Top.Markers` (processed format)

**Problem**: Module import errors
- **Solution**: For R users, ensure `reticulate` is properly configured with a Python environment that has CASSIA installed

**Problem**: Slow processing
- **Solution**: Reduce `max_workers` or use faster models like `google/gemini-2.5-flash` for initial testing

### Getting Help

- GitHub Issues: [github.com/ElliotXie/CASSIA/issues](https://github.com/ElliotXie/CASSIA/issues)
- Web Interface: [cassia.bio](https://www.cassia.bio/)
- Documentation: [docs.cassia.bio](https://docs.cassia.bio/en/vignette/python/introduction)

Sources: [CASSIA_python/README.md](CASSIA_python/README.md#L60-L66), [Test/README.md](Test/README.md#L180-L199)

## Next Steps

Now that you've completed the Quick Start, explore these advanced topics:

- **[Installing CASSIA (R and Python)](3-installing-cassia-r-and-python)** - Detailed installation guides and environment configuration
- **[Setting Up API Keys and Providers](4-setting-up-api-keys-and-providers)** - Comprehensive API key management and provider setup
- **[runCASSIA_batch: Parallel Cluster Annotation](10-runcassia_batch-parallel-cluster-annotation)** - Deep dive into batch processing capabilities
- **[Quality Scoring with Confidence Metrics](15-quality-scoring-with-confidence-metrics)** - Understanding and interpreting quality scores
- **[runCASSIA_pipeline: End-to-End Automated Workflow](11-runcassia_pipeline-end-to-end-automated-workflow)** - Complete pipeline configuration and customization

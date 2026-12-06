# R Functions and API

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [R/DESCRIPTION](R/DESCRIPTION)
- [R/NAMESPACE](R/NAMESPACE)
- [R/NEWS.md](R/NEWS.md)
- [R/R/cell_type_annotation.R](R/R/cell_type_annotation.R)
- [R/R/check_consensus.R](R/R/check_consensus.R)
- [R/R/compare_model_predictions.R](R/R/compare_model_predictions.R)
- [R/R/consensus_annotation.R](R/R/consensus_annotation.R)
- [R/R/facilitate_cluster_discussion.R](R/R/facilitate_cluster_discussion.R)
- [R/R/get_provider.R](R/R/get_provider.R)
- [R/R/print_consensus_summary.R](R/R/print_consensus_summary.R)
- [R/R/prompt_templates.R](R/R/prompt_templates.R)
- [R/man/annotate_cell_types.Rd](R/man/annotate_cell_types.Rd)

</details>



This documentation covers the R implementation of mLLMCelltype, focusing on its key functions, workflows, and API structure. The R Functions and API provide a comprehensive interface for performing cell type annotation using large language models (LLMs) in R, with seamless integration into Seurat workflows. For information about the Python implementation, see [Python Functions and API](#4.1).

## Core API Structure

The mLLMCelltype R package provides several key functions that serve as the main entry points for users:

```mermaid
graph TD
    User([User]) --> |Uses| R_API
    
    subgraph R_API["Public R API"]
        direction LR
        AnnotateTypes["annotate_cell_types()"]
        ConsensusAnnotation["interactive_consensus_annotation()"]
        CompareModels["compare_model_predictions()"]
        GetProvider["get_provider()"]
        RegisterCustom["register_custom_model()/provider()"]
        GetAPIKey["get_api_key()"]
    end
    
    subgraph Internal["Internal Components"]
        direction LR
        Templates["Prompt Templates"]
        Providers["Provider Functions"]
        Consensus["Consensus Building"]
        Logging["DiscussionLogger"]
        Caching["CacheManager"]
    end
    
    R_API --> Internal
    Internal --> |Makes API calls| LLMs
    
    subgraph LLMs["LLM Providers"]
        direction LR
        OpenAI
        Anthropic
        Google["Google Gemini"]
        DeepSeek
        Qwen
        Stepfun
        Zhipu
        MiniMax
        Grok["X.AI Grok"]
        OpenRouter
    end
    
    OpenRouter --> |Provides access to| Multiple["Multiple LLM APIs"]
```

Sources: [R/R/cell_type_annotation.R:1-246](), [R/R/consensus_annotation.R:1-784](), [R/R/compare_model_predictions.R:1-363](), [R/R/get_provider.R:1-128]()

## Primary Functions

The R package provides three main user-facing functions to perform cell type annotation:

1. **Single-Model Annotation**: `annotate_cell_types()` - Performs annotation using a single LLM model
2. **Multi-Model Consensus**: `interactive_consensus_annotation()` - Uses multiple LLMs to reach consensus through structured deliberation
3. **Model Comparison**: `compare_model_predictions()` - Compares annotations from multiple models without full deliberation

### annotate_cell_types()

The `annotate_cell_types()` function is the primary entry point for simple cell type annotation using a single LLM.

```
annotate_cell_types(
  input,
  tissue_name = NULL,
  model = 'gpt-4o',
  api_key = NA,
  top_gene_count = 10,
  debug = FALSE
)
```

**Parameters:**

| Parameter | Description |
|-----------|-------------|
| `input` | Marker genes for clusters, either from Seurat's FindAllMarkers() or a custom list |
| `tissue_name` | Tissue type or cell source |
| `model` | LLM model to use (e.g., 'gpt-4o', 'claude-3-opus') |
| `api_key` | API key for the model provider |
| `top_gene_count` | Number of top marker genes to use per cluster |
| `debug` | Enable debug information |

**Returns:** A character vector of cell type annotations, one per cluster

Sources: [R/R/cell_type_annotation.R:9-246](), [R/man/annotate_cell_types.Rd:1-202]()

### interactive_consensus_annotation()

This function implements a multi-LLM consensus approach where multiple models collaborate to determine cell types, resolving disagreements through structured deliberation.

```
interactive_consensus_annotation(
  input,
  tissue_name = NULL,
  models = c("claude-3-7-sonnet-20250219", "claude-3-5-sonnet-latest", 
             "claude-3-5-haiku-latest", "gemini-2.0-flash", "gemini-1.5-pro", 
             "qwen-max-2025-01-25", "gpt-4o", "grok-3-latest"),
  api_keys,
  top_gene_count = 10,
  controversy_threshold = 0.7,
  entropy_threshold = 1.0,
  max_discussion_rounds = 3,
  consensus_check_model = NULL,
  log_dir = "logs",
  cache_dir = "consensus_cache",
  use_cache = TRUE
)
```

**Parameters:**

| Parameter | Description |
|-----------|-------------|
| `input` | Marker genes, same formats as `annotate_cell_types()` |
| `tissue_name` | Tissue type or cell source |
| `models` | Vector of model names to participate in the consensus |
| `api_keys` | Named list of API keys for different providers |
| `top_gene_count` | Number of top marker genes to use per cluster |
| `controversy_threshold` | Threshold for consensus proportion (0.0-1.0) |
| `entropy_threshold` | Shannon entropy threshold for considering consensus |
| `max_discussion_rounds` | Maximum number of discussion rounds for controversial clusters |
| `consensus_check_model` | Model to use for checking consensus |
| `log_dir` | Directory for storing discussion logs |
| `cache_dir` | Directory for storing cached results |
| `use_cache` | Whether to use cached results |

**Returns:** A list containing consensus results, logs, and final annotations

Sources: [R/R/consensus_annotation.R:1-784]()

### compare_model_predictions()

This function runs predictions from multiple models and compares them without performing the full structured deliberation.

```
compare_model_predictions(
  input, 
  tissue_name, 
  models = c("claude-3-7-sonnet-20250219", "claude-3-5-sonnet-latest",
             "claude-3-5-haiku-latest", "deepseek-reasoner",
             "deepseek-chat", "gemini-2.0-flash", "gemini-1.5-pro",
             "qwen-max-2025-01-25", "gpt-4o", "o1", "grok-3-latest"),
  api_keys,
  top_gene_count = 10,
  consensus_threshold = 0.5
)
```

**Parameters:**

| Parameter | Description |
|-----------|-------------|
| `input` | Marker genes, same formats as other functions |
| `tissue_name` | Tissue type or cell source |
| `models` | Vector of model names to compare |
| `api_keys` | Named list of API keys |
| `top_gene_count` | Number of top marker genes to use |
| `consensus_threshold` | Minimum proportion for consensus |

**Returns:** A list containing individual predictions, standardized predictions, and consensus metrics

Sources: [R/R/compare_model_predictions.R:1-363]()

## Annotation Workflow

The single-model annotation workflow using `annotate_cell_types()` follows this process:

```mermaid
sequenceDiagram
    participant User
    participant annotate_cell_types
    participant create_annotation_prompt
    participant get_provider
    participant process_provider
    participant LLM as "External LLM API"

    User->>annotate_cell_types: input, tissue_name, model, api_key
    annotate_cell_types->>get_provider: Determine provider from model
    get_provider-->>annotate_cell_types: Return provider (e.g., "openai")
    
    annotate_cell_types->>create_annotation_prompt: Generate prompt
    Note right of create_annotation_prompt: Formats marker genes into structured prompt
    create_annotation_prompt-->>annotate_cell_types: Return prompt
    
    alt api_key is NA
        annotate_cell_types-->>User: Return prompt only (no API call)
    else api_key is provided
        annotate_cell_types->>process_provider: Send to correct provider function
        Note right of process_provider: provider-specific function (e.g., process_openai)
        process_provider->>LLM: API request
        LLM-->>process_provider: API response
        process_provider-->>annotate_cell_types: Processed response
        annotate_cell_types-->>User: Return cell type annotations
    end
```

Sources: [R/R/cell_type_annotation.R:181-246](), [R/R/prompt_templates.R:12-140]()

## Consensus Annotation Workflow

The multi-model consensus workflow using `interactive_consensus_annotation()` is more complex:

```mermaid
sequenceDiagram
    participant User
    participant interactive_consensus_annotation as "interactive_consensus_annotation"
    participant get_initial_predictions
    participant identify_controversial
    participant process_controversial
    participant facilitate_discussion
    participant check_consensus
    participant LLMs as "Multiple LLMs"

    User->>interactive_consensus_annotation: input, models, api_keys
    
    Note right of interactive_consensus_annotation: Phase 1: Initial Predictions
    interactive_consensus_annotation->>get_initial_predictions: Get predictions from all models
    get_initial_predictions->>LLMs: Multiple API requests
    LLMs-->>get_initial_predictions: Multiple API responses
    get_initial_predictions-->>interactive_consensus_annotation: Return predictions
    
    Note right of interactive_consensus_annotation: Phase 2: Identify Controversial Clusters
    interactive_consensus_annotation->>identify_controversial: Identify clusters with low agreement
    identify_controversial->>check_consensus: Check consensus for each cluster
    check_consensus-->>identify_controversial: Return consensus metrics
    identify_controversial-->>interactive_consensus_annotation: Return controversial clusters
    
    Note right of interactive_consensus_annotation: Phase 3: Structured Deliberation
    interactive_consensus_annotation->>process_controversial: Process controversial clusters
    process_controversial->>facilitate_discussion: Facilitate discussion for each cluster
    
    loop Up to max_discussion_rounds
        facilitate_discussion->>LLMs: Discussion round
        LLMs-->>facilitate_discussion: Model responses
        facilitate_discussion->>check_consensus: Check consensus
        check_consensus-->>facilitate_discussion: Return consensus status
        alt Consensus reached
            facilitate_discussion-->>process_controversial: Return final annotation
        end
    end
    
    process_controversial-->>interactive_consensus_annotation: Return resolution results
    interactive_consensus_annotation-->>User: Return consensus annotations
```

Sources: [R/R/consensus_annotation.R:70-783](), [R/R/facilitate_cluster_discussion.R:1-246](), [R/R/check_consensus.R:1-326]()

## Model Selection and Provider Integration

The R API supports a wide range of LLM providers and models. The provider integration system determines which provider to use based on the model name:

```mermaid
graph TD
    subgraph Model_Selection["Model Selection System"]
        annotate_cell_types --> |Model name| get_provider
        interactive_consensus_annotation --> |Model names| get_provider
        get_provider --> |Provider name| Provider_Functions
        Register["register_custom_model / register_custom_provider"] --> |Extends available models| get_provider
    end
    
    subgraph Provider_Functions["Provider-Specific Functions"]
        process_openai -->|OpenAI models| OpenAI_API["OpenAI API"]
        process_anthropic -->|Claude models| Anthropic_API["Anthropic API"]
        process_gemini -->|Gemini models| Google_API["Google API"]
        process_deepseek -->|DeepSeek models| DeepSeek_API["DeepSeek API"]
        process_qwen -->|Qwen models| Qwen_API["Qwen API"]
        process_stepfun -->|Stepfun models| Stepfun_API["Stepfun API"]
        process_zhipu -->|GLM models| Zhipu_API["Zhipu API"]
        process_minimax -->|MiniMax models| MiniMax_API["MiniMax API"]
        process_grok -->|Grok models| Grok_API["X.AI Grok API"]
        process_openrouter -->|Any provider/model| OpenRouter_API["OpenRouter API"]
    end
    
    get_api_key --> |API key for provider| Provider_Functions
```

Sources: [R/R/get_provider.R:1-128](), [R/R/cell_type_annotation.R:229-239]()

### Supported Models

The package currently supports the following LLM providers and models:

| Provider | Models |
|----------|--------|
| OpenAI | 'gpt-4o', 'gpt-4o-mini', 'gpt-4.1', 'gpt-4.1-mini', 'gpt-4.1-nano', 'gpt-4-turbo', 'gpt-3.5-turbo', 'o1', 'o1-mini', 'o1-preview', 'o1-pro' |
| Anthropic | 'claude-3-7-sonnet-20250219', 'claude-3-5-sonnet-latest', 'claude-3-5-haiku-latest', 'claude-3-opus' |
| Google | 'gemini-2.5-pro', 'gemini-2.0-flash', 'gemini-2.0-flash-exp', 'gemini-1.5-pro', 'gemini-1.5-flash' |
| DeepSeek | 'deepseek-chat', 'deepseek-reasoner' |
| Qwen | 'qwen-max-2025-01-25' |
| Stepfun | 'step-2-mini', 'step-2-16k', 'step-1-8k' |
| Zhipu | 'glm-4-plus', 'glm-3-turbo' |
| MiniMax | 'minimax-text-01' |
| X.AI | 'grok-3', 'grok-3-latest', 'grok-3-fast', 'grok-3-fast-latest', 'grok-3-mini', 'grok-3-mini-latest', 'grok-3-mini-fast', 'grok-3-mini-fast-latest' |
| OpenRouter | Provides access to models from multiple providers through a single API with format 'provider/model-name' |

Sources: [R/R/get_provider.R:33-61](), [R/R/consensus_annotation.R:23-39]()

## Input Types and Format Requirements

The API functions accept two main types of input:

### 1. Seurat FindAllMarkers() Results

```R
# Must contain 'cluster', 'gene', and 'avg_log2FC' columns
# The function will select the top genes based on avg_log2FC
```

### 2. Custom List of Marker Genes

The list can be in one of these formats:

```R
# Named with cluster IDs (must start from 0, not 1)
list("0" = list(genes = c("CD3D", "CD3E")), 
     "1" = list(genes = c("CD19", "MS4A1")))

# Named with cell type names
list(t_cells = list(genes = c("CD3D", "CD3E")), 
     b_cells = list(genes = c("CD19", "MS4A1")))

# Unnamed list
list(list(genes = c("CD3D", "CD3E")), 
     list(genes = c("CD19", "MS4A1")))
```

**Important Note**: Cluster indices must always start from 0, not 1, to maintain consistency with Seurat's 0-based indexing.

Sources: [R/R/consensus_annotation.R:11-21](), [R/R/prompt_templates.R:12-94]()

## API Key Management

The API provides flexible options for managing API keys:

1. **Direct specification**:
```R
api_key = "sk-..."  # For OpenAI
api_key = "sk-ant-..."  # For Anthropic
```

2. **Environment variables**:
```R
Sys.setenv(OPENAI_API_KEY = "sk-...")
Sys.setenv(ANTHROPIC_API_KEY = "sk-ant-...")
api_key = Sys.getenv("OPENAI_API_KEY")
```

3. **Named list for multiple models**:
```R
api_keys = list(
  "openai" = Sys.getenv("OPENAI_API_KEY"),
  "anthropic" = Sys.getenv("ANTHROPIC_API_KEY"),
  "claude-3-opus" = "sk-ant-specific-key-for-opus"
)
```

The system first attempts to find the API key using the provider name. If not found, it then tries using the model name directly.

Sources: [R/R/consensus_annotation.R:40-54](), [R/man/annotate_cell_types.Rd:57-92]()

## Caching and Logging

The API includes built-in caching and logging systems to improve performance and provide detailed information about the annotation process:

```mermaid
graph TD
    subgraph Caching["Caching System"]
        CacheManager["CacheManager Class"] --> |"generate_key()"| CacheKey["Cache Key Generation"]
        CacheManager --> |"save_to_cache()"| CacheStorage["Cache Storage"]
        CacheManager --> |"load_from_cache()"| CacheRetrieval["Cache Retrieval"]
        CacheManager --> |"has_cache()"| CacheCheck["Cache Existence Check"]
    end
    
    subgraph Logging["Logging System"]
        DiscussionLogger["DiscussionLogger Class"] --> |"log_entry()"| GeneralLogging["General Logging"]
        DiscussionLogger --> |"log_prediction()"| PredictionLogging["Model Prediction Logging"]
        DiscussionLogger --> |"log_consensus_check()"| ConsensusLogging["Consensus Check Logging"]
        DiscussionLogger --> |"start/end_cluster_discussion()"| DiscussionLogging["Discussion Session Management"]
    end
    
    interactive_consensus_annotation --> |Uses| Caching
    interactive_consensus_annotation --> |Uses| Logging
    process_controversial_clusters --> |Uses| Caching
    facilitate_cluster_discussion --> |Uses| Logging
```

Sources: [R/R/consensus_annotation.R:343-401](), [R/R/consensus_annotation.R:714-726]()

## Basic Usage Example

```R
library(mLLMCelltype)
library(Seurat)

# 1. Get marker genes from Seurat
pbmc <- readRDS("pbmc_seurat_object.rds")
markers <- FindAllMarkers(pbmc, only.pos = TRUE, min.pct = 0.25)

# 2. Single-model annotation
Sys.setenv(OPENAI_API_KEY = "your-api-key")
annotations <- annotate_cell_types(
  input = markers,
  tissue_name = "human PBMC",
  model = "gpt-4o",
  api_key = Sys.getenv("OPENAI_API_KEY"),
  top_gene_count = 15
)

# 3. Apply annotations to Seurat object
names(annotations) <- levels(pbmc)
pbmc <- RenameIdents(pbmc, annotations)
```

## Multi-Model Consensus Example

```R
library(mLLMCelltype)
library(Seurat)

# 1. Get marker genes from Seurat
pbmc <- readRDS("pbmc_seurat_object.rds")
markers <- FindAllMarkers(pbmc, only.pos = TRUE, min.pct = 0.25)

# 2. Set up API keys
api_keys <- list(
  "openai" = Sys.getenv("OPENAI_API_KEY"),
  "anthropic" = Sys.getenv("ANTHROPIC_API_KEY"),
  "gemini" = Sys.getenv("GEMINI_API_KEY"),
  "qwen" = Sys.getenv("QWEN_API_KEY")
)

# 3. Multi-model consensus annotation
consensus_results <- interactive_consensus_annotation(
  input = markers,
  tissue_name = "human PBMC",
  models = c("claude-3-5-sonnet-latest", "gpt-4o", "gemini-1.5-pro", "qwen-max-2025-01-25"),
  api_keys = api_keys,
  top_gene_count = 15,
  controversy_threshold = 0.7,
  max_discussion_rounds = 3
)

# 4. Extract final annotations
annotations <- consensus_results$final_annotations

# 5. Apply annotations to Seurat object
new_ids <- unlist(annotations)
names(new_ids) <- levels(pbmc)
pbmc <- RenameIdents(pbmc, new_ids)
```

## Summary

The mLLMCelltype R API provides a robust framework for cell type annotation using LLMs with:

1. Single-model annotation via `annotate_cell_types()`
2. Multi-model consensus annotation via `interactive_consensus_annotation()`
3. Model comparison via `compare_model_predictions()`
4. Support for numerous LLM providers and models
5. Built-in caching and logging systems
6. Seamless integration with Seurat workflows

These functions enable researchers to leverage the power of large language models for accurate and reliable cell type annotation in single-cell RNA sequencing data analysis.

---
# R Implementation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [R/DESCRIPTION](R/DESCRIPTION)
- [R/NEWS.md](R/NEWS.md)
- [R/R/cell_type_annotation.R](R/R/cell_type_annotation.R)
- [R/R/consensus_annotation.R](R/R/consensus_annotation.R)
- [R/R/prompt_templates.R](R/R/prompt_templates.R)
- [R/man/annotate_cell_types.Rd](R/man/annotate_cell_types.Rd)

</details>



This page provides an overview of the R implementation of mLLMCelltype, a package for cell type annotation using large language models. This document focuses on the architecture, main components, and workflows specific to the R version of mLLMCelltype. For information about the Python implementation, see [Python Implementation](#4).

## Overview of the R Package

The mLLMCelltype R package provides a comprehensive framework for automated cell type annotation using large language models (LLMs). It features both single-model annotation capabilities and a sophisticated multi-model consensus approach where multiple LLMs collaborate to determine cell types through a structured discussion process.

The package is designed to integrate seamlessly with Seurat, a popular R package for single-cell analysis, while also supporting custom input formats.

Sources: [R/DESCRIPTION:10-14]()

## Architecture

The R implementation follows a modular architecture with clear separation of concerns between different components. The package is built around two primary workflows:

1. **Single-model annotation**: Using one LLM for straightforward cell type annotation
2. **Multi-model consensus annotation**: Leveraging multiple LLMs with a deliberation process

### R Package Architecture Diagram

```mermaid
flowchart TD
    subgraph "User Input"
        SeuratData["Seurat FindAllMarkers()"]
        CustomList["Custom Gene Lists"]
    end

    subgraph "mLLMCelltype R Package"
        direction TB
        
        subgraph "Core Functions"
            AnnotateCellTypes["annotate_cell_types()"]
            InteractiveConsensus["interactive_consensus_annotation()"]
        end
        
        subgraph "Helper Components"
            PromptTemplates["Prompt Templates"]
            ProviderFunctions["Provider Functions"]
            ConsensusHelpers["Consensus Helpers"]
            CacheManager["Cache Manager"]
            Logger["Discussion Logger"]
        end
        
        subgraph "Provider Integration"
            ProcessOpenAI["process_openai()"]
            ProcessAnthropic["process_anthropic()"]
            ProcessGemini["process_gemini()"]
            ProcessDeepSeek["process_deepseek()"]
            ProcessQwen["process_qwen()"]
            ProcessOthers["Other Providers..."]
            ProcessOpenRouter["process_openrouter()"]
        end
    end
    
    subgraph "External API Services"
        OpenAI["OpenAI API"]
        Anthropic["Anthropic API"]
        Google["Google API"]
        OpenRouter["OpenRouter API"]
        OtherAPIs["Other APIs..."]
    end
    
    SeuratData --> AnnotateCellTypes
    CustomList --> AnnotateCellTypes
    SeuratData --> InteractiveConsensus
    CustomList --> InteractiveConsensus
    
    AnnotateCellTypes --> PromptTemplates
    InteractiveConsensus --> PromptTemplates
    InteractiveConsensus --> ConsensusHelpers
    InteractiveConsensus --> CacheManager
    InteractiveConsensus --> Logger
    
    AnnotateCellTypes --> ProviderFunctions
    ProviderFunctions --> ProcessOpenAI
    ProviderFunctions --> ProcessAnthropic
    ProviderFunctions --> ProcessGemini
    ProviderFunctions --> ProcessDeepSeek
    ProviderFunctions --> ProcessQwen
    ProviderFunctions --> ProcessOthers
    ProviderFunctions --> ProcessOpenRouter
    
    ProcessOpenAI --> OpenAI
    ProcessAnthropic --> Anthropic
    ProcessGemini --> Google
    ProcessOpenRouter --> OpenRouter
    ProcessOthers --> OtherAPIs
    OpenRouter --> OpenAI
    OpenRouter --> Anthropic
    OpenRouter --> Google
```

Sources: [R/R/consensus_annotation.R:1-64](), [R/R/cell_type_annotation.R:1-246]()

## Key Components

### 1. Core Functions

The R implementation offers two primary functions for cell type annotation:

1. **`annotate_cell_types()`** - A single-model approach that sends marker genes to one LLM provider and returns annotations
   - Simple workflow for basic annotation needs
   - Supports all major LLM providers
   - Takes either Seurat FindAllMarkers() output or custom gene lists

2. **`interactive_consensus_annotation()`** - A multi-model consensus approach
   - Obtains initial predictions from multiple LLMs
   - Identifies controversial clusters with low agreement
   - Facilitates a structured discussion between models to resolve controversies
   - Produces final annotations with uncertainty metrics

Sources: [R/R/cell_type_annotation.R:9-181](), [R/R/consensus_annotation.R:1-64]()

### 2. Prompt Templates

The package includes specialized prompt templates for different stages of the annotation process:

```mermaid
flowchart TD
    subgraph "Prompt Template Functions"
        CreateAnnotationPrompt["create_annotation_prompt()"]
        CreateConsensusCheckPrompt["create_consensus_check_prompt()"]
        CreateInitialDiscussionPrompt["create_initial_discussion_prompt()"]
        CreateDiscussionPrompt["create_discussion_prompt()"]
        CreateStandardizationPrompt["create_standardization_prompt()"]
    end
    
    subgraph "Usage Contexts"
        BasicAnnotation["Basic Cell Type Annotation"]
        ConsensusChecking["Consensus Checking"]
        InitialDiscussion["Initial Round Discussion"]
        FurtherDiscussion["Further Discussion Rounds"]
        NameStandardization["Cell Type Name Standardization"]
    end
    
    CreateAnnotationPrompt --> BasicAnnotation
    CreateConsensusCheckPrompt --> ConsensusChecking
    CreateInitialDiscussionPrompt --> InitialDiscussion
    CreateDiscussionPrompt --> FurtherDiscussion
    CreateStandardizationPrompt --> NameStandardization
```

Sources: [R/R/prompt_templates.R:1-364]()

### 3. Provider Integration

The R implementation supports multiple LLM providers through a unified interface. Each provider has a dedicated processing function:

- `process_openai()` - For OpenAI models (GPT-4o, etc.)
- `process_anthropic()` - For Anthropic models (Claude-3 series)
- `process_gemini()` - For Google's Gemini models
- `process_deepseek()` - For DeepSeek models
- `process_qwen()` - For Alibaba's Qwen models
- `process_stepfun()` - For Stepfun models
- `process_zhipu()` - For Zhipu models
- `process_minimax()` - For MiniMax models
- `process_grok()` - For X.AI Grok models
- `process_openrouter()` - For accessing multiple providers through OpenRouter

The system determines the appropriate provider based on the model name using the `get_provider()` function.

Sources: [R/R/cell_type_annotation.R:229-239]()

### 4. Caching and Logging

The R implementation includes:

- A cache manager to store and retrieve results, reducing redundant API calls
- A discussion logger to record the structured discussion process

These components are particularly important for the consensus annotation process, which may involve multiple API calls.

Sources: [R/R/consensus_annotation.R:375-401](), [R/R/consensus_annotation.R:712-724]()

## Consensus Annotation Workflow

The interactive consensus annotation process is a key feature of the R implementation. The workflow is illustrated below:

### Consensus Building Process Diagram

```mermaid
sequenceDiagram
    participant User
    participant InteractiveConsensus as interactive_consensus_annotation()
    participant GetInitial as get_initial_predictions()
    participant IdentifyControversial as identify_controversial_clusters()
    participant ProcessControversial as process_controversial_clusters()
    participant CombineResults as combine_results()
    participant LLMs as LLM Providers

    User->>InteractiveConsensus: input, models, api_keys
    InteractiveConsensus->>GetInitial: Get predictions from all models
    GetInitial->>LLMs: Request cell type annotations
    LLMs-->>GetInitial: Individual model predictions
    GetInitial-->>InteractiveConsensus: individual_predictions

    InteractiveConsensus->>IdentifyControversial: Analyze consensus
    IdentifyControversial->>LLMs: Check consensus (optional)
    LLMs-->>IdentifyControversial: Consensus analysis
    IdentifyControversial-->>InteractiveConsensus: controversial_clusters

    InteractiveConsensus->>ProcessControversial: process controversial clusters
    
    loop For each controversial cluster
        ProcessControversial->>LLMs: facilitate_cluster_discussion()
        LLMs-->>ProcessControversial: Structured discussions
    end
    
    ProcessControversial-->>InteractiveConsensus: discussion_results
    
    InteractiveConsensus->>CombineResults: combine all results
    CombineResults-->>InteractiveConsensus: final_results
    
    InteractiveConsensus-->>User: annotations with uncertainty metrics
```

Sources: [R/R/consensus_annotation.R:67-129](), [R/R/consensus_annotation.R:130-298](), [R/R/consensus_annotation.R:329-464](), [R/R/consensus_annotation.R:494-604](), [R/R/consensus_annotation.R:674-783]()

## Input and Output Formats

The R implementation accepts two main input formats:

1. **Seurat FindAllMarkers() output**: A data frame containing differential gene expression results with 'cluster', 'gene', and 'avg_log2FC' columns.

2. **Custom gene lists**: A list where each element has a 'genes' field containing marker genes for a cluster. This can be in various formats:
   - Named with cluster IDs: `list("0" = list(genes = c(...)), "1" = list(genes = c(...)))`
   - Named with cell type names: `list(t_cells = list(genes = c(...)), b_cells = list(genes = c(...)))`
   - Unnamed list: `list(list(genes = c(...)), list(genes = c(...)))`

The output format depends on the function used:

- **`annotate_cell_types()`**: Returns a character vector of cell type annotations, one per cluster
- **`interactive_consensus_annotation()`**: Returns a list containing:
  - `initial_results`: Individual model predictions and consensus analysis
  - `final_annotations`: The final cell type annotations for each cluster
  - `controversial_clusters`: IDs of clusters that required discussion
  - `discussion_logs`: Detailed logs of the discussion process
  - `session_id`: A unique identifier for the annotation session

Sources: [R/R/cell_type_annotation.R:18-29](), [R/R/consensus_annotation.R:593-603]()

## Integration with Seurat

The R implementation is designed to integrate seamlessly with Seurat, a popular R package for single-cell analysis. The most common workflow is:

1. Process single-cell data with Seurat
2. Use Seurat's `FindAllMarkers()` to identify marker genes for each cluster
3. Pass the marker genes to mLLMCelltype for cell type annotation
4. Add the annotations back to the Seurat object

```mermaid
flowchart LR
    subgraph "Seurat Workflow"
        CreateSeuratObject["CreateSeuratObject()"]
        Preprocessing["Preprocessing Steps"]
        RunPCA["RunPCA()"]
        FindNeighbors["FindNeighbors()"]
        FindClusters["FindClusters()"]
        FindAllMarkers["FindAllMarkers()"]
    end
    
    subgraph "mLLMCelltype Workflow"
        AnnotateCellTypes["annotate_cell_types() or interactive_consensus_annotation()"]
        ProcessResults["Process Results"]
    end
    
    subgraph "Integration"
        AddMetadata["AddMetaData() to Seurat object"]
        Visualization["Visualization with labeled clusters"]
    end
    
    CreateSeuratObject --> Preprocessing
    Preprocessing --> RunPCA
    RunPCA --> FindNeighbors
    FindNeighbors --> FindClusters
    FindClusters --> FindAllMarkers
    
    FindAllMarkers --> AnnotateCellTypes
    AnnotateCellTypes --> ProcessResults
    
    ProcessResults --> AddMetadata
    AddMetadata --> Visualization
```

Sources: [R/man/annotate_cell_types.Rd:125-137](), [R/man/annotate_cell_types.Rd:143-149]()

## Version History and Compatibility

The mLLMCelltype R package has evolved through several versions, with the current version being 1.1.5. Key developments include:

- Initial release with support for basic LLM-based annotation
- Addition of interactive consensus annotation functionality
- Support for a growing list of LLM providers
- Improvements to the consensus building algorithm
- Bug fixes for cluster index handling

Current version requires:
- R
- Several R packages: dplyr, httr, jsonlite, R6, digest, magrittr
- Optional dependencies for full functionality: Seurat, testthat, mockery, dotenv

Sources: [R/NEWS.md:1-55](), [R/DESCRIPTION:19-35]()

## Common Usage Examples

Here's a typical example of using the R implementation with Seurat:

1. Set up API keys as environment variables (best practice for security):
```r
Sys.setenv(OPENAI_API_KEY = "your-openai-api-key")
Sys.setenv(ANTHROPIC_API_KEY = "your-anthropic-api-key")
```

2. Find marker genes with Seurat:
```r
all.markers <- FindAllMarkers(
  object = seurat_object,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
```

3. For single-model annotation:
```r
annotations <- annotate_cell_types(
  input = all.markers,
  tissue_name = "human PBMC",
  model = "gpt-4o",
  api_key = Sys.getenv("OPENAI_API_KEY"),
  top_gene_count = 15
)
```

4. For consensus annotation with multiple models:
```r
consensus_results <- interactive_consensus_annotation(
  input = all.markers,
  tissue_name = "human PBMC",
  models = c("claude-3-5-sonnet-latest", "gpt-4o", "gemini-1.5-pro"),
  api_keys = list(
    "openai" = Sys.getenv("OPENAI_API_KEY"),
    "anthropic" = Sys.getenv("ANTHROPIC_API_KEY"),
    "gemini" = Sys.getenv("GOOGLE_API_KEY")
  ),
  top_gene_count = 15
)
```

5. Add annotations back to Seurat object:
```r
seurat_object <- AddMetaData(
  object = seurat_object,
  metadata = consensus_results$final_annotations,
  col.name = "cell_type"
)
```

Sources: [R/man/annotate_cell_types.Rd:112-194]()

---
# Architecture

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [R/DESCRIPTION](R/DESCRIPTION)
- [R/NEWS.md](R/NEWS.md)
- [R/R/consensus_annotation.R](R/R/consensus_annotation.R)
- [R/R/prompt_templates.R](R/R/prompt_templates.R)
- [README.md](README.md)
- [README_CN.md](README_CN.md)
- [assets/mLLMCelltype_logo.png](assets/mLLMCelltype_logo.png)
- [images/mLLMCelltype_visualization.pdf](images/mLLMCelltype_visualization.pdf)
- [images/mLLMCelltype_visualization.png](images/mLLMCelltype_visualization.png)
- [python/mllmcelltype/consensus.py](python/mllmcelltype/consensus.py)
- [python/mllmcelltype/functions.py](python/mllmcelltype/functions.py)
- [python/mllmcelltype/providers/openrouter.py](python/mllmcelltype/providers/openrouter.py)

</details>



This document describes the overall architecture of the mLLMCelltype system, focusing on the core components and how they interact to deliver cell type annotations for single-cell RNA sequencing data. It covers the multi-LLM consensus approach, provider integration, and the high-level workflow. For detailed documentation on the consensus mechanism itself, see [Consensus Mechanism](#2.1), and for provider integration specifics, see [Provider Integration](#2.2).

## System Overview

mLLMCelltype employs an architecture that leverages multiple Large Language Models (LLMs) to achieve accurate cell type annotations through a consensus approach. The system is implemented in both R and Python, providing flexible integration options for different single-cell analysis workflows.

```mermaid
graph TB
    subgraph "Language Implementations"
        R["R Implementation"]
        Python["Python Implementation"]
    end

    subgraph "Core Architecture"
        ConsensusEngine["Consensus Engine"]
        ProviderIntegration["Provider Integration System"]
        PromptSystem["Prompt Template System"]
        UncertaintyMetrics["Uncertainty Quantification"]
    end

    subgraph "LLM Providers"
        OpenAI["OpenAI"]
        Anthropic["Anthropic Claude"]
        Google["Google Gemini"]
        DeepSeek["DeepSeek"]
        Qwen["Alibaba Qwen"]
        Zhipu["Zhipu GLM"]
        MiniMax["MiniMax"]
        Stepfun["Stepfun"]
        XAI["X.AI Grok"]
        OpenRouter["OpenRouter"]
    end

    R --> ConsensusEngine
    Python --> ConsensusEngine
    ConsensusEngine --> ProviderIntegration
    ConsensusEngine --> PromptSystem
    ConsensusEngine --> UncertaintyMetrics
    
    ProviderIntegration --> OpenAI
    ProviderIntegration --> Anthropic
    ProviderIntegration --> Google
    ProviderIntegration --> DeepSeek
    ProviderIntegration --> Qwen
    ProviderIntegration --> Zhipu
    ProviderIntegration --> MiniMax
    ProviderIntegration --> Stepfun
    ProviderIntegration --> XAI
    ProviderIntegration --> OpenRouter
    
    OpenRouter -.-> OpenAI
    OpenRouter -.-> Anthropic
    OpenRouter -.-> Google
```

Sources:
- [README.md:9-33]()
- [R/DESCRIPTION:10-14]()
- [README_CN.md:9-27]()

## Multi-LLM Consensus Architecture

The defining feature of mLLMCelltype is its use of multiple LLMs working together to reach a consensus on cell type annotations. This approach significantly improves annotation accuracy through collective intelligence.

```mermaid
flowchart TB
    Input["Marker Genes Input"] --> R_Interface["interactive_consensus_annotation()"]
    Input --> Py_Interface["interactive_consensus_annotation()"]
    
    subgraph "Initial Prediction Phase"
        R_Interface --> InitialPredictions["get_initial_predictions()"]
        Py_Interface --> Py_Initial["annotate_clusters()"]
        
        InitialPredictions --> LLM_Models{{"Multiple LLM Models"}}
        Py_Initial --> LLM_Models
        
        LLM_Models --> ModelPredictions["Individual Model Predictions"]
    end
    
    subgraph "Consensus Analysis Phase"
        ModelPredictions --> IdentifyControversial["identify_controversial_clusters()"]
        IdentifyControversial --> ConsensusCheck["check_consensus()"]
        
        ConsensusCheck --> |"Consensus Reached"| FinalAnnotations["Final Annotations"]
        ConsensusCheck --> |"Controversy Detected"| ControversialClusters["Controversial Clusters"]
    end
    
    subgraph "Deliberation Phase"
        ControversialClusters --> StructuredDiscussion["facilitate_cluster_discussion()"]
        StructuredDiscussion --> Round1["Round 1: Share Initial Reasoning"]
        Round1 --> Round2["Round 2: Evaluate Evidence"]
        Round2 --> RoundN["Additional Rounds if Needed"]
        
        RoundN --> ReachedConsensus["Revised Consensus"]
        ReachedConsensus --> FinalAnnotations
    end
    
    FinalAnnotations --> UncertaintyMetrics["Uncertainty Metrics\n(Consensus Proportion & Shannon Entropy)"]
    FinalAnnotations --> Results["Annotated Cell Types"]
```

Sources:
- [R/R/consensus_annotation.R:1-66]()
- [R/R/consensus_annotation.R:84-129]()
- [R/R/consensus_annotation.R:140-298]()
- [R/R/consensus_annotation.R:346-464]()
- [python/mllmcelltype/consensus.py:20-253]()

### Consensus Building Process

The consensus building process follows these key steps:

1. **Initial Prediction**: Each configured LLM independently predicts cell types based on marker genes
2. **Consensus Analysis**: The system checks for agreement among models using both exact matching and semantic similarity
3. **Controversy Detection**: Clusters with low agreement are identified using consensus proportion and entropy metrics
4. **Structured Deliberation**: For controversial clusters, a multi-round discussion process is initiated
5. **Final Resolution**: The system produces final annotations with uncertainty metrics

The deliberation process employs a Toulmin argumentation model, where each model must provide:

- **Claim**: The predicted cell type
- **Grounds/Data**: Marker gene evidence
- **Warrant**: Logical connection between evidence and claim
- **Backing**: Additional support for reasoning
- **Qualifier**: Degree of certainty
- **Rebuttal**: Addressing counter-arguments

Sources:
- [R/R/prompt_templates.R:195-246]()
- [R/R/prompt_templates.R:255-335]()
- [python/mllmcelltype/consensus.py:255-369]()
- [README.md:23-26]()

### Uncertainty Quantification

mLLMCelltype quantifies uncertainty in annotations using two primary metrics:

1. **Consensus Proportion**: The proportion of models supporting the majority prediction
2. **Shannon Entropy**: A measure of uncertainty based on the distribution of predictions

These metrics are calculated in `check_consensus` functions and used for:
- Identifying controversial clusters needing further deliberation
- Providing confidence measures for the final annotations
- Helping researchers identify ambiguous cell populations requiring expert review

Sources:
- [R/R/consensus_annotation.R:140-298]()
- [R/R/prompt_templates.R:148-184]()
- [python/mllmcelltype/consensus.py:20-216]()
- [README.md:25]()

## Provider Integration System

mLLMCelltype integrates with multiple LLM providers through a flexible provider system that abstracts away the differences between APIs.

```mermaid
flowchart TB
    Interfaces["R/Python Interfaces"] --> GetProvider["get_provider()"]
    Interfaces --> GetAPIKey["get_api_key()/load_api_key()"]
    
    GetProvider --> ProviderDetermination["Determine provider based on model name"]
    GetAPIKey --> APIKeyLoading["Load API key from parameters or environment"]
    
    ProviderDetermination --> ProcessProvider["Provider-specific processing functions"]
    APIKeyLoading --> ProcessProvider
    
    subgraph "Provider Functions"
        ProcessProvider --> OpenAI["process_openai()"]
        ProcessProvider --> Anthropic["process_anthropic()"]
        ProcessProvider --> Gemini["process_gemini()"]
        ProcessProvider --> DeepSeek["process_deepseek()"]
        ProcessProvider --> Qwen["process_qwen()"]
        ProcessProvider --> Zhipu["process_zhipu()"]
        ProcessProvider --> MiniMax["process_minimax()"]
        ProcessProvider --> Stepfun["process_stepfun()"]
        ProcessProvider --> Grok["process_grok()"]
        ProcessProvider --> OpenRouter["process_openrouter()"]
    end
    
    OpenAI --> OpenAI_API["OpenAI API"]
    Anthropic --> Anthropic_API["Anthropic API"]
    Gemini --> Gemini_API["Google API"]
    DeepSeek --> DeepSeek_API["DeepSeek API"]
    Qwen --> Qwen_API["Qwen API"]
    Zhipu --> Zhipu_API["Zhipu API"]
    MiniMax --> MiniMax_API["MiniMax API"]
    Stepfun --> Stepfun_API["Stepfun API"]
    Grok --> Grok_API["X.AI API"]
    OpenRouter --> OpenRouter_API["OpenRouter API"]
    
    OpenRouter_API -.-> OpenAI_API
    OpenRouter_API -.-> Anthropic_API
    OpenRouter_API -.-> Gemini_API
```

This provider system handles:
- Model name resolution to determine the correct provider
- API key management
- Request formatting and response parsing
- Error handling and retries
- Caching of results

OpenRouter serves as a special provider that can access multiple LLM services through a single API, with model names in the format 'provider/model-name' (e.g., 'openai/gpt-4o', 'anthropic/claude-3-opus').

Sources:
- [python/mllmcelltype/functions.py:66-165]()
- [python/mllmcelltype/functions.py:257-411]()
- [python/mllmcelltype/providers/openrouter.py:11-128]()
- [README.md:80-92]()

## Implementations in R and Python

mLLMCelltype is implemented in both R and Python, with parallel architecture and functionality.

```mermaid
graph TB
    subgraph "R Implementation"
        R_Interface["interactive_consensus_annotation()"]
        R_Annotation["annotate_cell_types()"]
        R_Providers["Provider Functions"]
        R_Consensus["Consensus Building"]
        R_PromptTemplates["Prompt Templates"]
        R_Cache["Cache Management"]
        R_Logger["Logging System"]
        
        R_Interface --> R_Annotation
        R_Interface --> R_Consensus
        R_Annotation --> R_Providers
        R_Annotation --> R_PromptTemplates
        R_Interface --> R_Cache
        R_Interface --> R_Logger
    end
    
    subgraph "Python Implementation"
        Py_Interface["interactive_consensus_annotation()"]
        Py_Annotation["annotate_clusters()"]
        Py_Providers["Provider Functions"]
        Py_Consensus["Consensus Building"]
        Py_PromptTemplates["Prompt Templates"]
        Py_Cache["Cache Utilities"]
        Py_Logger["Logging System"]
        
        Py_Interface --> Py_Annotation
        Py_Interface --> Py_Consensus
        Py_Annotation --> Py_Providers
        Py_Annotation --> Py_PromptTemplates
        Py_Interface --> Py_Cache
        Py_Interface --> Py_Logger
    end
    
    R_Interface --- |"Parallel Functionality"| Py_Interface
    R_Annotation --- |"Parallel Functionality"| Py_Annotation
    R_Providers --- |"Parallel Functionality"| Py_Providers
    R_Consensus --- |"Parallel Functionality"| Py_Consensus
    R_PromptTemplates --- |"Parallel Functionality"| Py_PromptTemplates
```

While the implementations share a common architecture and functionality, each is designed to integrate with the ecosystem of its respective language:

- **R Implementation**: Designed to work with Seurat and other R-based single-cell analysis tools
- **Python Implementation**: Designed to work with Scanpy/AnnData and other Python-based tools

Both implementations offer:
- The same core annotation capabilities
- Support for the same LLM providers
- Equivalent consensus building mechanisms
- Similar caching and logging systems

Sources:
- [R/R/consensus_annotation.R:1-66]()
- [R/R/prompt_templates.R:1-66]()
- [python/mllmcelltype/functions.py:257-411]()
- [python/mllmcelltype/consensus.py:20-216]()
- [README.md:55-64]()

## Prompt Template System

The prompt template system is a critical component that transforms marker gene data into effective prompts for LLMs.

```mermaid
flowchart TB
    Input["Input Data\n(Marker Genes)"] --> DataPrep["Data Preparation"]
    
    DataPrep --> |"Seurat Results"| FormatDF["Format DataFrame"]
    DataPrep --> |"Gene List"| FormatList["Format Gene List"]
    DataPrep --> |"Dictionary/Map"| FormatDict["Format Dictionary"]
    
    FormatDF --> NormalizeIndexing["Normalize to 0-based Indexing"]
    FormatList --> NormalizeIndexing
    FormatDict --> NormalizeIndexing
    
    NormalizeIndexing --> TemplateSelection["Select Appropriate Template"]
    
    subgraph "Prompt Templates"
        TemplateSelection --> AnnotationPrompt["create_annotation_prompt()"]
        TemplateSelection --> ConsensusCheckPrompt["create_consensus_check_prompt()"]
        TemplateSelection --> InitialDiscussionPrompt["create_initial_discussion_prompt()"]
        TemplateSelection --> DiscussionPrompt["create_discussion_prompt()"]
        TemplateSelection --> StandardizationPrompt["create_standardization_prompt()"]
    end
    
    AnnotationPrompt --> FormattedPrompt["Formatted Prompt"]
    ConsensusCheckPrompt --> FormattedPrompt
    InitialDiscussionPrompt --> FormattedPrompt
    DiscussionPrompt --> FormattedPrompt
    StandardizationPrompt --> FormattedPrompt
    
    FormattedPrompt --> LLM_API["LLM API Request"]
```

Key prompt types include:

1. **Annotation Prompt**: Basic prompt for cell type annotation
2. **Consensus Check Prompt**: Prompts LLM to analyze agreement between models
3. **Initial Discussion Prompt**: First round of deliberation for controversial clusters
4. **Discussion Prompt**: Subsequent rounds of deliberation
5. **Standardization Prompt**: For standardizing cell type nomenclature

The prompt system handles:
- Converting various input formats (Seurat results, gene lists, etc.) to consistent prompts
- Ensuring proper cluster indexing (0-based indexing for compatibility)
- Applying appropriate instructions based on context
- Structuring deliberation using the Toulmin argumentation model

Sources:
- [R/R/prompt_templates.R:1-66]()
- [R/R/prompt_templates.R:148-184]()
- [R/R/prompt_templates.R:195-246]()
- [R/R/prompt_templates.R:255-335]()
- [python/mllmcelltype/consensus.py:217-253]()

## Workflow Pipeline

The end-to-end workflow for cell type annotation using mLLMCelltype is illustrated below:

```mermaid
flowchart TB
    InputData["Marker Genes Data"] --> Interface["interactive_consensus_annotation()"]
    
    Interface --> InitialPhase["Initial Prediction Phase"]
    InitialPhase --> |"get_initial_predictions()"| ModelPredictions["Individual Model Predictions"]
    
    ModelPredictions --> ConsensusPhase["Consensus Analysis Phase"]
    ConsensusPhase --> |"identify_controversial_clusters()"| ClusterAnalysis["Cluster-by-Cluster Analysis"]
    
    ClusterAnalysis --> |"Non-Controversial"| DirectAnnotations["Direct Annotations"]
    ClusterAnalysis --> |"Controversial"| DeliberationPhase["Deliberation Phase"]
    
    DeliberationPhase --> |"process_controversial_clusters()"| RoundedDiscussion["Multi-Round Discussion"]
    RoundedDiscussion --> ResolvedAnnotations["Resolved Annotations"]
    
    DirectAnnotations --> FinalResults["Final Results"]
    ResolvedAnnotations --> FinalResults
    
    FinalResults --> |"combine_results()"| FinalAnnotations["Final Annotations"]
    FinalResults --> UncertaintyMetrics["Uncertainty Metrics"]
    
    FinalAnnotations --> Integration["Integration with Analysis Tools"]
    UncertaintyMetrics --> Integration
    
    Integration --> Visualization["Visualization & Analysis"]
```

The workflow includes these key steps:

1. **Input Processing**: Convert marker genes data from various formats into a standardized structure
2. **Provider Selection**: Configure which LLM models to use for annotation
3. **Initial Annotation**: Each model independently annotates all clusters
4. **Consensus Analysis**: Calculate agreement metrics for each cluster
5. **Controversy Detection**: Identify clusters where models disagree
6. **Deliberation Process**: For controversial clusters, models engage in structured discussion
7. **Result Integration**: Combine results from all phases into final annotations with uncertainty metrics
8. **Analysis Integration**: Incorporate results into Seurat or Scanpy workflows for visualization and further analysis

Sources:
- [R/R/consensus_annotation.R:84-129]()
- [R/R/consensus_annotation.R:140-298]()
- [R/R/consensus_annotation.R:346-464]()
- [R/R/consensus_annotation.R:494-527]()
- [python/mllmcelltype/consensus.py:217-369]()
- [README.md:94-213]()

## Caching and Error Handling

mLLMCelltype includes robust caching and error handling to improve performance and reliability:

### Caching System

- Implements caching for LLM API responses to avoid redundant API calls
- Cache keys generated based on prompts, models, and provider information
- Configurable cache directory for persistent storage
- Cache management for clearing and updating cached results

### Error Handling

- Robust retry mechanisms for transient API failures
- Fallback mechanisms when primary models/providers fail
- Comprehensive logging of errors and warnings
- Graceful handling of model-specific issues

Sources:
- [R/R/consensus_annotation.R:374-401]()
- [python/mllmcelltype/functions.py:339-396]()
- [python/mllmcelltype/providers/openrouter.py:83-125]()

## Integration with Analysis Ecosystems

mLLMCelltype is designed to integrate seamlessly with popular single-cell analysis ecosystems:

### R/Seurat Integration

- Works directly with Seurat `FindAllMarkers()` output
- Adds annotation results as metadata columns to Seurat objects
- Supports visualization of annotations and uncertainty metrics
- Can be incorporated into standard Seurat workflows

### Python/Scanpy Integration

- Works with Scanpy/AnnData objects
- Adds annotations to observation metadata (`adata.obs`)
- Compatible with Scanpy visualization functions
- Can be used in standard Scanpy preprocessing and analysis pipelines

Both implementations share a common conceptual model but are adapted to the specific conventions and data structures of their respective ecosystems.

Sources:
- [README.md:216-213]()
- [README.md:96-213]()
- [README_CN.md:406-522]()

---
# Python Implementation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.github/workflows/publish.yml](.github/workflows/publish.yml)
- [python/CHANGELOG.md](python/CHANGELOG.md)
- [python/README.md](python/README.md)
- [python/mllmcelltype/__init__.py](python/mllmcelltype/__init__.py)
- [python/mllmcelltype/utils.py](python/mllmcelltype/utils.py)
- [python/requirements.txt](python/requirements.txt)
- [python/setup.py](python/setup.py)

</details>



This page documents the Python implementation of mLLMCelltype, a comprehensive framework for automated cell type annotation in single-cell RNA sequencing data through an iterative multi-LLM consensus approach. For information about the parallel R implementation, see [R Implementation](#3).

## 1. Overview

The Python implementation of mLLMCelltype is designed to integrate seamlessly with the scverse ecosystem, particularly with AnnData objects and Scanpy workflows. It provides a complete set of tools for annotating cell clusters using both single LLM models and a multi-model consensus approach. The package is built with a modular architecture that supports multiple LLM providers and includes advanced features such as intelligent caching, structured deliberation, and uncertainty quantification.

```mermaid
graph TD
    subgraph "Python Implementation Components"
        Interface["mllmcelltype Package Interface"]
        Annotation["Annotation System"]
        Consensus["Consensus System"]
        Providers["Provider Integration"]
        Utils["Utilities"]
        Cache["Caching System"]
    end
    
    Interface --> Annotation
    Interface --> Consensus
    Interface --> Utils
    
    Annotation --> Providers
    Consensus --> Providers
    Annotation --> Utils
    Consensus --> Utils
    Utils --> Cache
    
    Providers --> |"API Requests"| LLMServices["LLM Services APIs"]
    
    subgraph "Integration"
        Interface <--> |"seamless\nintegration"| ScanpyAnnData["Scanpy/AnnData"]
    end
    
    User([User/Researcher]) --> Interface
    User --> ScanpyAnnData
```

Sources: [python/mllmcelltype/__init__.py:1-87](), [python/README.md:1-25]()

## 2. Package Structure

The Python implementation is organized as the `mllmcelltype` package with several key modules that handle different aspects of the annotation process. The package follows a modular design that separates concerns and enables extensibility.

### 2.1 Core Components

The Python implementation exposes the following core components through its public API:

| Component | Description | Key Functions |
|-----------|-------------|---------------|
| Annotation System | Handles direct interaction with LLMs for cell type annotation | `annotate_clusters`, `batch_annotate_clusters` |
| Consensus System | Implements multi-LLM consensus approach | `interactive_consensus_annotation`, `process_controversial_clusters` |
| Provider Integration | Connects to various LLM services | `get_provider`, provider-specific functions |
| Utilities | Provides supporting functionality | `load_api_key`, caching functions, formatting functions |
| Comparison Tools | Enables comparison between different LLM predictions | `compare_model_predictions`, `create_comparison_table` |

Sources: [python/mllmcelltype/__init__.py:1-87](), [python/README.md:19-52]()

### 2.2 Dependencies

The Python implementation requires several dependencies:

```
pandas>=1.0.0
numpy>=1.19.0
requests>=2.25.0
python-dotenv>=0.19.0
jsonschema>=4.0.0
```

Additionally, provider-specific dependencies are organized as extras:

```
[openai]     : openai>=1.0.0
[anthropic]  : anthropic>=0.5.0
[gemini]     : google-genai>=1.0.0
[all]        : All provider dependencies + visualization tools
```

Sources: [python/setup.py:15-67](), [python/requirements.txt:1-10]()

## 3. Annotation System

The annotation system is responsible for sending marker gene information to LLMs and processing their responses to determine cell types.

### 3.1 Main Annotation Flow

```mermaid
sequenceDiagram
    participant User as "User"
    participant AnnotateFunc as "annotate_clusters()"
    participant PromptCreator as "create_prompt()"
    participant Cache as "Caching System"
    participant Provider as "get_provider()"
    participant LLM as "LLM Service"
    participant Parser as "format_results()"
    
    User->>AnnotateFunc: marker_genes, species, provider, model
    AnnotateFunc->>PromptCreator: Create appropriate prompt
    PromptCreator-->>AnnotateFunc: Formatted prompt
    
    AnnotateFunc->>Cache: Check for cached response
    
    alt Response in cache
        Cache-->>AnnotateFunc: Return cached results
    else No cached response
        AnnotateFunc->>Provider: Get appropriate provider function
        Provider-->>AnnotateFunc: Provider function
        AnnotateFunc->>LLM: Send prompt via provider
        LLM-->>AnnotateFunc: Raw LLM response
        AnnotateFunc->>Cache: Store response
    end
    
    AnnotateFunc->>Parser: Parse raw response
    Parser-->>AnnotateFunc: Structured annotation dict
    AnnotateFunc-->>User: Return cell type annotations
```

The `annotate_clusters` function is the main entry point for single-model annotation:

1. It accepts marker genes (as DataFrame or dictionary), species information, and LLM provider details
2. Creates an appropriate prompt for the LLM
3. Checks if a response is already cached for this prompt
4. If not cached, routes the request to the appropriate LLM provider
5. Parses the LLM's response into a structured dictionary
6. Returns a mapping of cluster IDs to cell type annotations

Sources: [python/README.md:76-102](), [python/mllmcelltype/__init__.py:3-3]()

### 3.2 Provider Integration

The Python implementation supports a wide range of LLM providers through a flexible provider integration system. The `get_provider` function determines the appropriate provider for a given model name and returns the corresponding provider function.

```mermaid
flowchart TD
    AnnotateCluster["annotate_clusters()"] --> |"calls"| GetProvider["get_provider()"]
    
    GetProvider --> |"returns provider function for"| ProviderFunctions["Provider-specific Functions"]
    
    subgraph "Provider Functions"
        ProcessOpenAI["process_openai()"]
        ProcessAnthropic["process_anthropic()"]
        ProcessGemini["process_gemini()"]
        ProcessQwen["process_qwen()"]
        ProcessDeepSeek["process_deepseek()"]
        ProcessStepfun["process_stepfun()"]
        ProcessZhipu["process_zhipu()"]
        ProcessMinimax["process_minimax()"]
        ProcessGrok["process_grok()"]
        ProcessOpenRouter["process_openrouter()"]
    end
    
    ProviderFunctions --> |"authenticates with"| APIKeys["API Keys"]
    LoadAPIKey["load_api_key()"] --> |"retrieves"| APIKeys
    
    ProviderFunctions --> |"sends requests to"| LLMServices["External LLM APIs"]
    
    subgraph "LLM Services"
        OpenAI["OpenAI API"]
        Anthropic["Anthropic API"]
        Google["Google Gemini API"]
        Qwen["Alibaba Qwen API"]
        DeepSeek["DeepSeek API"]
        Stepfun["Stepfun API"]
        Zhipu["Zhipu API"] 
        Minimax["Minimax API"]
        Grok["X.AI Grok API"]
        OpenRouter["OpenRouter API"]
    end
    
    ProcessOpenAI --> OpenAI
    ProcessAnthropic --> Anthropic
    ProcessGemini --> Google
    ProcessQwen --> Qwen
    ProcessDeepSeek --> DeepSeek
    ProcessStepfun --> Stepfun
    ProcessZhipu --> Zhipu
    ProcessMinimax --> Minimax
    ProcessGrok --> Grok
    ProcessOpenRouter --> OpenRouter
    
    OpenRouter --> |"proxies requests to"| OpenAI
    OpenRouter --> |"proxies requests to"| Anthropic
    OpenRouter --> |"proxies requests to"| Google
```

Supported providers include:
- OpenAI (GPT-4o, etc.)
- Anthropic (Claude models)
- Google (Gemini models)
- Alibaba (Qwen models)
- DeepSeek
- StepFun
- Zhipu AI (GLM models)
- MiniMax
- X.AI (Grok)
- OpenRouter (a unified API for accessing multiple models)

Sources: [python/README.md:22-34](), [python/mllmcelltype/__init__.py:18-21](), [python/mllmcelltype/utils.py:29-39]()

### 3.3 API Authentication

The Python implementation supports several methods for API authentication:

1. **Environment Variables** (recommended):
   ```python
   import os
   os.environ["OPENAI_API_KEY"] = "your-openai-api-key"
   ```

2. **Direct Parameter**:
   ```python
   annotations = annotate_clusters(
       marker_genes=marker_genes_df,
       species='human',
       provider='openai',
       api_key='your-openai-api-key'
   )
   ```

3. **Configuration File**:
   ```python
   from mllmcelltype import load_api_key
   load_api_key(provider='openai', path='.env')
   ```

The `load_api_key` function searches for API keys in:
1. Environment variables
2. Local `.env` file
3. Parent directory `.env` files

Sources: [python/README.md:106-143](), [python/mllmcelltype/utils.py:18-92]()

## 4. Consensus System

The consensus system is at the core of mLLMCelltype's innovation, implementing a multi-model deliberative framework that harnesses the complementary strengths of diverse LLMs to overcome single-model limitations.

### 4.1 Iterative Consensus Approach

```mermaid
flowchart TD
    Start["interactive_consensus_annotation()"] --> |"Input: marker genes,\nspecies, models"| GetInitialPredictions["Get initial predictions from\nmultiple models"]
    
    GetInitialPredictions --> CheckConsensus["check_consensus()"]
    
    CheckConsensus --> |"identify controversial\nclusters"| ControversialCheck{"Any controversial\nclusters?"}
    
    ControversialCheck --> |"No"| FinishConsensus["Return consensus annotations"]
    
    ControversialCheck --> |"Yes"| ProcessControversial["process_controversial_clusters()"]
    
    ProcessControversial --> |"For each\ncontroversial cluster"| FacilitateDiscussion["facilitate_cluster_discussion()"]
    
    FacilitateDiscussion --> |"Round 1"| InitialReasoning["Models share initial reasoning"]
    InitialReasoning --> |"Round 2+"| EvaluateEvidence["Models evaluate evidence"]
    EvaluateEvidence --> |"Final round"| SummarizeDiscussion["summarize_discussion()"]
    
    SummarizeDiscussion --> CheckConsensusAgain["Check consensus again"]
    
    CheckConsensusAgain --> |"Consensus reached"| UpdateResults["Update consensus annotations"]
    CheckConsensusAgain --> |"Still controversial,\nmax rounds reached"| BestEffort["Select best prediction"]
    
    UpdateResults --> FinishConsensus
    BestEffort --> FinishConsensus
    
    FinishConsensus --> |"Return with uncertainty\nmetrics"| End["Result Dictionary"]
```

The `interactive_consensus_annotation` function is the main entry point for multi-model consensus annotation and works as follows:

1. Collects initial predictions from multiple models
2. Identifies clusters with disagreement between models
3. Facilitates structured deliberation for controversial clusters
   - Round 1: Models share initial reasoning
   - Round 2+: Models evaluate evidence and refine annotations
4. Reaches consensus or selects best prediction if max rounds reached
5. Returns final annotations with uncertainty metrics (consensus proportion and Shannon entropy)

Sources: [python/README.md:146-286](), [python/mllmcelltype/__init__.py:9-16]()

### 4.2 Uncertainty Quantification

A key feature of the consensus system is its ability to quantify uncertainty in cell type annotations. The system provides two uncertainty metrics:

1. **Consensus Proportion (CP)**: The fraction of models that agree on the most common annotation
   - Range: 0.0 to 1.0
   - Higher values indicate stronger agreement
   - CP = 1.0 means complete agreement among all models

2. **Shannon Entropy (H)**: Measures the distribution of different annotations
   - Range: 0.0 to log₂(number of models)
   - Lower values indicate higher certainty
   - H = 0.0 means complete agreement (all models predict the same annotation)

These metrics are calculated in the `find_agreement` function and returned as part of the result dictionary.

Sources: [python/mllmcelltype/utils.py:505-580](), [python/README.md:41-43]()

## 5. Caching System

To reduce API costs and improve performance, the Python implementation includes an intelligent caching system for LLM responses.

### 5.1 Cache Architecture

```mermaid
flowchart LR
    AnnotationFunc["Annotation Function"] --> |"creates key with"| CreateCacheKey["create_cache_key()"]
    
    CreateCacheKey --> |"check if in cache"| CheckCache["validate_cache()"]
    
    CheckCache --> |"if valid"| LoadFromCache["load_from_cache()"]
    CheckCache --> |"if invalid\nor not found"| QueryLLM["Query LLM API"]
    
    QueryLLM --> |"store result"| SaveToCache["save_to_cache()"]
    
    LoadFromCache --> |"return cached result"| Result["Result"]
    SaveToCache --> |"return fresh result"| Result
    
    subgraph "Cache Directory Structure"
        CacheDir["~/.llmcelltype/cache/"]
        JsonFile1["[cache_key_1].json"]
        JsonFile2["[cache_key_2].json"]
        JsonFile3["[cache_key_n].json"]
    end
    
    SaveToCache --> CacheDir
    LoadFromCache --> CacheDir
    CacheDir --> JsonFile1
    CacheDir --> JsonFile2
    CacheDir --> JsonFile3
```

The caching system works as follows:
1. Creates a deterministic cache key from the prompt, model, and provider
2. Checks if the response is already cached
3. If cached, returns the cached response
4. If not cached, queries the LLM API and caches the response
5. Cache entries can be managed (viewed, cleared) with utility functions

Cache files are stored in `~/.llmcelltype/cache/` by default, with each entry saved as a JSON file with metadata including version and timestamp.

Sources: [python/mllmcelltype/utils.py:95-207](), [python/mllmcelltype/utils.py:583-806](), [python/mllmcelltype/__init__.py:32-42]()

## 6. Integration with Single-Cell Analysis Tools

The Python implementation is designed to integrate seamlessly with the scverse ecosystem, particularly with AnnData objects and Scanpy workflows.

### 6.1 Scanpy/AnnData Integration

```mermaid
sequenceDiagram
    participant User as "User"
    participant Scanpy as "Scanpy"
    participant mLLM as "mLLMCelltype"
    participant LLMs as "LLM Services"
    
    User->>Scanpy: Load data
    User->>Scanpy: Preprocessing (filter, normalize, etc.)
    User->>Scanpy: Clustering (leiden, louvain)
    User->>Scanpy: Extract marker genes
    
    Scanpy-->>User: marker_genes dictionary
    
    User->>mLLM: annotate_clusters(marker_genes)
    mLLM->>LLMs: Send prompts
    LLMs-->>mLLM: Return annotations
    mLLM-->>User: cell type annotations
    
    User->>Scanpy: Add annotations to AnnData object
    User->>Scanpy: Visualize results (UMAP, t-SNE)
```

Example workflow:
1. Load data and perform standard Scanpy preprocessing
2. Cluster cells using Leiden or Louvain algorithm
3. Extract marker genes for each cluster
4. Use mLLMCelltype to annotate clusters
5. Add annotations back to AnnData object
6. Visualize results with Scanpy plotting functions

For consensus annotation, additional uncertainty metrics can be added to the AnnData object:
```python
# Add consensus annotations and uncertainty metrics to AnnData object
adata.obs['consensus_cell_type'] = adata.obs['leiden'].astype(str).map(consensus_results["consensus"])
adata.obs['consensus_proportion'] = adata.obs['leiden'].astype(str).map(consensus_results["consensus_proportion"])
adata.obs['entropy'] = adata.obs['leiden'].astype(str).map(consensus_results["entropy"])
```

Sources: [python/README.md:480-542]()

## 7. Development and Distribution

### 7.1 Package Distribution

The Python implementation is distributed as a PyPI package that can be installed with pip:

```bash
pip install mllmcelltype
```

The package is built and published to PyPI using GitHub Actions whenever a new release is created.

```mermaid
flowchart TD
    Release["GitHub Release"] --> |"triggers"| Workflow["publish.yml workflow"]
    
    Workflow --> Setup["Set up Python"]
    Setup --> BuildPackage["Build package"]
    BuildPackage --> CheckDistribution["Check distribution"]
    CheckDistribution --> PublishToPyPI["Publish to PyPI"]
    
    User([User]) --> |"pip install mllmcelltype"| PyPI[("PyPI Repository")]
    
    PublishToPyPI --> PyPI
```

Sources: [.github/workflows/publish.yml:1-32](), [python/setup.py:15-67]()

### 7.2 Version History

The Python implementation follows semantic versioning:

| Version | Release Date | Key Changes |
|---------|--------------|------------|
| 0.1.0   | 2025-04-01   | Initial release with support for multiple LLM providers |
| 0.1.1   | 2025-04-22   | Added OpenRouter support for accessing multiple providers |
| 1.1.0   | Current      | Current stable version |

Sources: [python/CHANGELOG.md:1-41](), [python/README.md:1-3]()

## 8. Summary

The Python implementation of mLLMCelltype provides a comprehensive framework for cell type annotation using multiple LLMs. Key features include:

1. Support for multiple LLM providers through a unified API
2. Multi-model consensus annotation with structured deliberation
3. Uncertainty quantification through consensus proportion and entropy metrics
4. Seamless integration with Scanpy/AnnData workflows
5. Intelligent caching to reduce API costs and improve performance

The package is designed to be both user-friendly for simple use cases and flexible for advanced scenarios, making it a powerful tool for researchers working with single-cell RNA sequencing data.

Sources: [python/README.md:6-52]()

---
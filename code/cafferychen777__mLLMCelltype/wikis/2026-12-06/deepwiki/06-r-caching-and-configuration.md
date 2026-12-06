# R Caching and Configuration

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [R/R/cache_manager.R](R/R/cache_manager.R)
- [R/R/get_model_response.R](R/R/get_model_response.R)
- [R/R/process_gemini.R](R/R/process_gemini.R)
- [R/R/process_grok.R](R/R/process_grok.R)
- [R/man/create_standardization_prompt.Rd](R/man/create_standardization_prompt.Rd)
- [R/man/process_grok.Rd](R/man/process_grok.Rd)

</details>



This document describes the caching mechanism and configuration options in the R implementation of mLLMCelltype. The caching system allows for efficient reuse of previous analysis results, while configuration options enable control over model selection, API keys, and logging. For information about the core R functions, see [R Functions and API](#3.1).

## 1. Cache Management System

The R implementation includes a robust caching system implemented through the `CacheManager` R6 class. This system stores and retrieves results from previous LLM queries to improve performance and reduce API costs.

```mermaid
flowchart TD
    subgraph "CacheManagerClass"
        direction TB
        CM["CacheManager"]
        Init["initialize()"]
        GenKey["generate_key()"]
        Save["save_to_cache()"]
        Load["load_from_cache()"]
        CheckCache["has_cache()"]
        Stats["get_cache_stats()"]
        Clear["clear_cache()"]
        Validate["validate_cache()"]
        
        CM --> Init
        CM --> GenKey
        CM --> Save
        CM --> Load
        CM --> CheckCache
        CM --> Stats
        CM --> Clear
        CM --> Validate
    end
    
    DataInput["Input Data\n(Marker Genes/Clusters)"] --> GenKey
    Models["Model Selection\n(e.g. 'gpt-4', 'claude-3')"] --> GenKey
    
    GenKey --> |"Creates unique key"| CacheKey["Cache Key"]
    CacheKey --> CheckCache
    
    CheckCache --> |"Cache exists"| Load
    CheckCache --> |"No cache"| ProcessLLM["Process with LLMs"]
    
    ProcessLLM --> |"Store results"| Save
    
    Load --> Results["Annotation Results"]
    Save --> Results
    
    Clear --> |"Removes"| CacheFiles["Cache Files (.rds)"]
    Stats --> |"Reports on"| CacheFiles
    
    CheckCache --> |"Validate if exists"| Validate
```

**Diagram: CacheManager Class Structure and Workflow**

Sources: [R/R/cache_manager.R:1-217]()

### 1.1. Cache Initialization and Structure

The cache directory defaults to "consensus_cache" but can be customized during initialization. All cached results are stored as .rds files with keys generated based on input data, selected models, and cluster IDs.

```mermaid
flowchart LR
    subgraph "Cache Directory Structure"
        CacheDir["consensus_cache/"] --> File1["hash1_models_cluster_v1.0.rds"]
        CacheDir --> File2["hash2_models_cluster_v1.0.rds"]
        CacheDir --> FileN["..."]
    end
    
    File1 --> Content1["Cache Content\n- annotation\n- discussion_log"]
    
    subgraph "Hash Generation"
        Input["Input Data"] --> |"digest()"| InputHash["Input Hash"]
        Models["Model List"] --> |"sort() + paste()"| ModelString["Model String"]
        ClusterID["Cluster ID"] --> ClusterString["Cluster String"]
        
        InputHash --> |"combine"| CacheKey["Cache Key"]
        ModelString --> |"combine"| CacheKey
        ClusterString --> |"combine"| CacheKey
        Version["Cache Version (1.0)"] --> |"append"| CacheKey
    end
```

**Diagram: Cache Structure and Key Generation**

Sources: [R/R/cache_manager.R:17-84]()

The cache key generation is based on:
- For list input: hashed and sorted gene names
- For data frame input: hashed and sorted gene names for a specific cluster
- Model names (sorted alphabetically)
- Cluster ID
- Cache version (currently "1.0")

### 1.2. Cache Operations

The `CacheManager` provides several methods to interact with the cache:

| Method | Purpose | Key Parameters |
|--------|---------|----------------|
| `initialize()` | Creates cache directory | `cache_dir` |
| `generate_key()` | Creates unique key for caching | `input`, `models`, `cluster_id` |
| `save_to_cache()` | Saves results to cache | `key`, `data` |
| `load_from_cache()` | Retrieves cached results | `key` |
| `has_cache()` | Checks if cache exists | `key` |
| `get_cache_stats()` | Returns cache statistics | - |
| `clear_cache()` | Deletes all cache files | `confirm` |
| `validate_cache()` | Verifies cache integrity | `key` |

Sources: [R/R/cache_manager.R:16-215]()

### 1.3. Cache Integration with Annotation Workflow

The caching system is integrated into the annotation workflow to avoid redundant API calls to LLM providers.

```mermaid
flowchart TD
    Start["interactive_consensus_annotation()"] --> CheckCache["Check Cache"]
    CheckCache --> |"Cache exists"| LoadCache["Load from Cache"]
    CheckCache --> |"No cache"| ProcessCluster["Process Cluster with LLMs"]
    
    ProcessCluster --> SaveCache["Save to Cache"]
    SaveCache --> Results["Return Results"]
    LoadCache --> Results
    
    subgraph "Cache Key Components"
        Markers["Marker Genes"]
        Models["Selected Models"]
        ClusterID["Cluster ID"]
    end
    
    Markers --> CheckCache
    Models --> CheckCache
    ClusterID --> CheckCache
```

**Diagram: Cache Integration in Annotation Workflow**

Sources: [R/R/cache_manager.R:115-132]()

## 2. Logging System

The R implementation includes a logging system to record API requests, responses, and other important events. This is particularly useful for debugging and auditing.

```mermaid
flowchart LR
    subgraph "Model API Processing"
        GetResponse["get_model_response()"]
        ProcessGemini["process_gemini()"]
        ProcessGrok["process_grok()"]
        OtherProviders["Other Providers..."]
    end
    
    GetResponse --> |"calls"| ProcessGemini
    GetResponse --> |"calls"| ProcessGrok
    GetResponse --> |"calls"| OtherProviders
    
    subgraph "Logging Points"
        LogRequest["Log API Request"]
        LogPrompt["Log Prompt Content"]
        LogResponse["Log API Response"]
        LogError["Log Errors"]
        LogCompletion["Log Completion"]
    end
    
    ProcessGemini --> LogRequest
    ProcessGemini --> LogPrompt
    ProcessGemini --> LogResponse
    ProcessGemini --> LogError
    ProcessGemini --> LogCompletion
    
    ProcessGrok --> LogRequest
    ProcessGrok --> LogPrompt
    ProcessGrok --> LogResponse
    ProcessGrok --> LogError
    ProcessGrok --> LogCompletion
    
    LogRequest --> |"write_log()"| LogSystem["Logging System"]
    LogPrompt --> |"write_log()"| LogSystem
    LogResponse --> |"write_log()"| LogSystem
    LogError --> |"write_log()"| LogSystem
    LogCompletion --> |"write_log()"| LogSystem
```

**Diagram: Logging System and Integration Points**

Sources: [R/R/get_model_response.R:1-31](), [R/R/process_gemini.R:1-120](), [R/R/process_grok.R:1-125]()

The logging system captures:
- API request details (excluding API keys)
- Prompt content
- Response content
- Errors and warnings
- Processing steps and completion status

## 3. Provider Configuration

The R implementation supports multiple LLM providers through a provider configuration system. Each model is associated with a specific provider, and API requests are routed accordingly.

```mermaid
flowchart TD
    GetModelResponse["get_model_response()"] --> GetProvider["get_provider()"]
    GetProvider --> |"Determine provider"| ProviderRouting
    
    subgraph "ProviderRouting"
        CustomCheck["Check if custom provider"]
        BuiltIn["Route to built-in provider"]
        
        CustomCheck --> |"Is custom"| ProcessCustom["process_custom()"]
        CustomCheck --> |"Not custom"| BuiltIn
        
        BuiltIn --> |"openai"| ProcessOpenAI["process_openai()"]
        BuiltIn --> |"anthropic"| ProcessAnthropic["process_anthropic()"]
        BuiltIn --> |"gemini"| ProcessGemini["process_gemini()"]
        BuiltIn --> |"deepseek"| ProcessDeepSeek["process_deepseek()"]
        BuiltIn --> |"qwen"| ProcessQwen["process_qwen()"]
        BuiltIn --> |"stepfun"| ProcessStepfun["process_stepfun()"]
        BuiltIn --> |"zhipu"| ProcessZhipu["process_zhipu()"]
        BuiltIn --> |"minimax"| ProcessMinimax["process_minimax()"]
        BuiltIn --> |"grok"| ProcessGrok["process_grok()"]
        BuiltIn --> |"openrouter"| ProcessOpenRouter["process_openrouter()"]
    end
    
    GetModelResponse --> |"Pass API key"| APIKey["get_api_key()"]
    APIKey --> |"Load API key"| ProviderRouting
```

**Diagram: Provider Configuration and Routing**

Sources: [R/R/get_model_response.R:1-31]()

### 3.1. API Key Configuration

API keys for LLM providers can be configured in several ways:

1. Passed directly to functions
2. Set as environment variables (recommended)
3. Loaded from configuration files

The system follows this priority order when looking for API keys:
1. Directly provided key
2. Environment variable
3. Configuration file

### 3.2. Provider-Specific Processing

Each provider has a dedicated processing function that handles the specific API requirements and response formats. For example, the Google Gemini processor handles authentication, request formatting, and response parsing:

```mermaid
flowchart TD
    ProcessGemini["process_gemini()"] --> LogStart["Log Start"]
    LogStart --> PrepareURL["Prepare API URL"]
    PrepareURL --> ProcessInput["Process Input"]
    ProcessInput --> PrepareBody["Prepare Request Body"]
    PrepareBody --> SendRequest["Send API Request"]
    SendRequest --> CheckErrors["Check for Errors"]
    CheckErrors --> |"Error"| LogError["Log Error"]
    CheckErrors --> |"Success"| ParseResponse["Parse Response"]
    ParseResponse --> ExtractResult["Extract Result"]
    ExtractResult --> ReturnResponse["Return Response"]
    
    subgraph "Response Processing"
        CheckStructure["Check Response Structure"]
        ExtractText["Extract Text Content"]
        ProcessChunks["Process Multiple Chunks"]
        
        CheckStructure --> ExtractText
        ExtractText --> ProcessChunks
    end
    
    ParseResponse --> CheckStructure
```

**Diagram: Provider-Specific Processing Flow (Gemini Example)**

Sources: [R/R/process_gemini.R:1-120]()

The system includes similar processing functions for all supported providers, each handling the unique requirements of that provider's API.

## 4. Configuration Options and Best Practices

### 4.1. Cache Configuration

| Configuration | Description | Default | Recommendation |
|---------------|-------------|---------|----------------|
| `cache_dir` | Directory for storing cache files | "consensus_cache" | Use project-specific directories in production |
| `cache_version` | Version tag for cache compatibility | "1.0" | Don't modify unless implementing breaking changes |
| `clear_cache` | Whether to force clearing cache | FALSE | Use with caution in production environments |

Sources: [R/R/cache_manager.R:11-14](), [R/R/cache_manager.R:158-180]()

### 4.2. Logging Best Practices

- Logs automatically capture API interactions excluding sensitive information
- For debugging complex issues, examine logs for:
  - API request formatting
  - Response structures
  - Error messages
  - Processing steps

### 4.3. Provider Configuration Best Practices

- Store API keys in environment variables rather than hardcoding
- For production deployments, set environment variables in a secure manner
- When using multiple providers, ensure all required API keys are configured
- Consider using OpenRouter as a fallback for multi-provider setups

## Summary

The R implementation of mLLMCelltype includes comprehensive caching, logging, and configuration systems that help optimize performance, debug issues, and customize the behavior of the package. The CacheManager provides efficient storage and retrieval of annotation results, while the logging system captures detailed information about API interactions for debugging purposes. Provider configuration allows flexible integration with multiple LLM services.

---
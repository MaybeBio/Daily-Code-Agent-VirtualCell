# Python Functions and API

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [python/mllmcelltype/annotate.py](python/mllmcelltype/annotate.py)
- [python/mllmcelltype/compare.py](python/mllmcelltype/compare.py)
- [python/mllmcelltype/consensus.py](python/mllmcelltype/consensus.py)
- [python/mllmcelltype/functions.py](python/mllmcelltype/functions.py)
- [python/mllmcelltype/logger.py](python/mllmcelltype/logger.py)
- [python/mllmcelltype/prompts.py](python/mllmcelltype/prompts.py)
- [python/mllmcelltype/providers/openrouter.py](python/mllmcelltype/providers/openrouter.py)

</details>



This page documents the key Python functions and API interfaces in the mLLMCelltype library. It covers the core annotation functions, multi-model consensus building, provider integration, and utility functions available in the Python implementation. For information about the R implementation, see [R Functions and API](#3.1). For information about Python prompt templates specifically, see [Python Prompt Templates and Utilities](#4.2).

## Overview of the Python API

The Python implementation of mLLMCelltype provides a set of functions for annotating cell clusters in single-cell RNA sequencing data using Large Language Models (LLMs). The API is designed to be flexible, supporting multiple LLM providers and offering both single cluster annotation and consensus-based annotation across multiple models.

```mermaid
flowchart TD
    subgraph "Python API Entry Points"
        annotate_clusters["annotate_clusters()"]
        batch_annotate["batch_annotate_clusters()"]
        get_model_response["get_model_response()"]
        interactive_consensus["interactive_consensus_annotation()"]
    end

    subgraph "Provider Integration"
        get_provider["get_provider()"]
        provider_functions["Provider-specific functions"]
        openrouter["process_openrouter()"]
    end

    subgraph "Prompt Generation"
        create_prompt["create_prompt()"]
        create_batch_prompt["create_batch_prompt()"]
        create_discussion_prompt["create_discussion_prompt()"]
    end

    subgraph "Consensus Building"
        check_consensus["check_consensus()"]
        process_controversial["process_controversial_clusters()"]
    end

    annotate_clusters --> get_provider
    annotate_clusters --> create_prompt
    batch_annotate --> create_batch_prompt
    interactive_consensus --> check_consensus
    interactive_consensus --> process_controversial

    get_provider --> provider_functions
    provider_functions --> openrouter

    check_consensus --> create_discussion_prompt
    process_controversial --> create_discussion_prompt
```

Sources: [python/mllmcelltype/annotate.py:48-154](), [python/mllmcelltype/functions.py:66-165](), [python/mllmcelltype/consensus.py:20-216]()

## Core Annotation Functions

The Python API provides several main functions for cell type annotation using LLMs:

### annotate_clusters()

This is the primary function for annotating cell clusters with an LLM:

```mermaid
flowchart TD
    Start["annotate_clusters()"] --> Setup["Setup logging"]
    Setup --> Parse["Parse marker genes"]
    Parse --> LoadKey["Load API key if not provided"]
    LoadKey --> CreatePrompt["Create prompt"]
    CreatePrompt --> CheckCache["Check cache for existing results"]
    
    CheckCache -- "Cache hit" --> FormatResults["Format cached results"]
    CheckCache -- "Cache miss" --> GetProvider["Get provider function"]
    GetProvider --> ProcessRequest["Call provider function"]
    ProcessRequest --> SaveCache["Save to cache"]
    SaveCache --> FormatResults
    
    FormatResults --> Return["Return annotations"]
```

Sources: [python/mllmcelltype/annotate.py:48-154]()

**Function Signature:**
```python
def annotate_clusters(
    marker_genes: Union[dict[str, list[str]], pd.DataFrame],
    species: str,
    provider: str = "openai",
    model: Optional[str] = None,
    api_key: Optional[str] = None,
    tissue: Optional[str] = None,
    additional_context: Optional[str] = None,
    prompt_template: Optional[str] = None,
    use_cache: bool = True,
    cache_dir: Optional[str] = None,
    log_dir: Optional[str] = None,
    log_level: str = "INFO",
) -> dict[str, str]
```

| Parameter | Type | Description |
|------------|------|-------------|
| marker_genes | dict or DataFrame | Dictionary mapping cluster IDs to marker genes lists, or DataFrame with 'cluster' and 'gene' columns |
| species | str | Species name (e.g., 'human', 'mouse') |
| provider | str | LLM provider name (default: 'openai') |
| model | str, optional | Model name (defaults to provider's default model) |
| api_key | str, optional | API key for the provider |
| tissue | str, optional | Tissue name for additional context |
| additional_context | str, optional | Additional context to include in the prompt |
| prompt_template | str, optional | Custom prompt template |
| use_cache | bool | Whether to use cached results (default: True) |
| cache_dir | str, optional | Directory for cache files |
| log_dir | str, optional | Directory for log files |
| log_level | str | Logging level (default: 'INFO') |

**Returns:**
- Dictionary mapping cluster IDs to cell type annotations

Sources: [python/mllmcelltype/annotate.py:48-154]()

### batch_annotate_clusters()

This function allows batch annotation of multiple sets of clusters:

```mermaid
flowchart TD
    Start["batch_annotate_clusters()"] --> Setup["Setup logging"]
    Setup --> Parse["Parse marker genes list"]
    Parse --> LoadKey["Load API key if not provided"]
    LoadKey --> CreatePrompt["Create batch prompt"]
    CreatePrompt --> CheckCache["Check cache for existing results"]
    
    CheckCache -- "Cache hit" --> FormatResults["Format cached results"]
    CheckCache -- "Cache miss" --> GetProvider["Get provider function"]
    GetProvider --> ProcessRequest["Call provider function"]
    ProcessRequest --> SaveCache["Save to cache"]
    SaveCache --> ParseResults["Parse batch results"]
    ParseResults --> FormatResults
    
    FormatResults --> Return["Return list of annotations"]
```

Sources: [python/mllmcelltype/annotate.py:156-407]()

**Function Signature:**
```python
def batch_annotate_clusters(
    marker_genes_list: list[Union[dict[str, list[str]], pd.DataFrame]],
    species: str,
    provider: str = "openai",
    model: Optional[str] = None,
    api_key: Optional[str] = None,
    tissue: Optional[Union[str, list[str]]] = None,
    additional_context: Optional[str] = None,
    prompt_template: Optional[str] = None,
    use_cache: bool = True,
    cache_dir: Optional[str] = None,
    log_dir: Optional[str] = None,
    log_level: str = "INFO",
) -> list[dict[str, str]]
```

Similar parameters to `annotate_clusters()` but accepts a list of marker genes dictionaries or DataFrames and returns a list of dictionaries mapping cluster IDs to annotations.

Sources: [python/mllmcelltype/annotate.py:156-407]()

### get_model_response()

A more general function to get a raw response from an LLM:

**Function Signature:**
```python
def get_model_response(
    prompt: str,
    provider: str,
    model: Optional[str] = None,
    api_key: Optional[str] = None,
    use_cache: bool = True,
    cache_dir: Optional[str] = None,
) -> str
```

This function is useful for getting a direct response from an LLM without the specific cell type annotation formatting. It's used internally by other functions and can be used for custom prompts.

Sources: [python/mllmcelltype/annotate.py:436-529]()

### Legacy Function: annotate_cell_types()

The `functions.py` module contains a legacy function `annotate_cell_types()` that was the original implementation. While still supported, new code should use `annotate_clusters()` instead:

```python
def annotate_cell_types(
    input_data: Union[pd.DataFrame, list[str], dict[str, list[str]]],
    tissue_name: str = None,
    model: str = "gpt-4o",
    api_key: str = None,
    top_gene_number: int = 10,
    use_cache: bool = True,
    format_json: bool = False,
) -> LLMResponse
```

Sources: [python/mllmcelltype/functions.py:257-410]()

## Provider Integration

The Python implementation supports multiple LLM providers through a flexible provider system:

```mermaid
classDiagram
    class annotate_clusters {
        +marker_genes
        +species
        +provider
        +model
        +api_key
        +process_request()
    }
    
    class get_provider {
        +model: string
        +determine_provider()
    }
    
    class PROVIDER_FUNCTIONS {
        +openai: function
        +anthropic: function
        +deepseek: function
        +gemini: function
        +qwen: function
        +stepfun: function
        +zhipu: function
        +minimax: function
        +grok: function
        +openrouter: function
    }
    
    class process_openrouter {
        +prompt: string
        +model: string
        +api_key: string
        +process_request()
    }
    
    annotate_clusters --> get_provider: Gets provider for model
    get_provider --> PROVIDER_FUNCTIONS: Returns provider name
    annotate_clusters --> PROVIDER_FUNCTIONS: Gets provider function
    PROVIDER_FUNCTIONS --> process_openrouter: For OpenRouter models
```

Sources: [python/mllmcelltype/annotate.py:34-45](), [python/mllmcelltype/functions.py:66-165](), [python/mllmcelltype/providers/openrouter.py:11-128]()

### Supported Models

The library supports a wide range of LLM models from different providers:

| Provider | Supported Models | Default Model |
|----------|------------------|---------------|
| OpenAI | gpt-4o, gpt-4-turbo, gpt-4.1, o1, o1-mini, o1-pro, o4-mini | gpt-4.1 |
| Anthropic | claude-3-7-sonnet-20250219, claude-3-5-sonnet-latest, claude-3-5-haiku-latest, claude-3-opus | claude-3-7-sonnet-20250219 |
| DeepSeek | deepseek-chat, deepseek-reasoner | deepseek-chat |
| Gemini | gemini-2.0-flash, gemini-2.0-flash-001, gemini-1.5-pro, gemini-1.5-flash | gemini-2.5-pro-preview-03-25 |
| Qwen | qwen-max-2025-01-25, qwen-plus | qwen-max-2025-01-25 |
| StepFun | step-2-16k, step-2-mini, step-1-8k | step-2-16k |
| Zhipu | glm-4-plus, glm-3-turbo | glm-4 |
| MiniMax | minimax-text-01 | MiniMax-Text-01 |
| Grok | grok-3-latest, grok-3 | grok-3-beta |
| OpenRouter | Any model in provider/model format | openai/gpt-4.1 |

Sources: [python/mllmcelltype/functions.py:16-53](), [python/mllmcelltype/annotate.py:410-433]()

### Provider Detection

The `get_provider()` function automatically determines the appropriate provider based on the model name:

```python
def get_provider(model: str) -> str:
    # Special case for OpenRouter models which may contain '/' in the model name
    if isinstance(model, str) and "/" in model:
        return "openrouter"
        
    # Check model name against supported models for each provider
    # Fall back to extracting provider from model name
    # ...
```

Sources: [python/mllmcelltype/functions.py:66-165]()

### OpenRouter Integration

OpenRouter is a special provider that can access multiple LLM services through a single API. It's particularly useful for accessing models from different providers with a single API key:

```python
def process_openrouter(prompt: str, model: str, api_key: str) -> list[str]:
    # Process request using OpenRouter API
    # Model format should be 'provider/model' (e.g., 'openai/gpt-4o')
    # ...
```

Sources: [python/mllmcelltype/providers/openrouter.py:11-128]()

## Multi-LLM Consensus Building

One of the most powerful features of mLLMCelltype is its ability to build consensus across multiple LLMs:

```mermaid
flowchart TD
    Start["check_consensus()"] --> CheckLLM["check_consensus_with_llm()"]
    CheckLLM --> Consensus["Calculate consensus metrics"]
    Consensus --> FindControversial["Identify controversial clusters"]
    FindControversial --> Return["Return consensus and metrics"]
    
    ProcessStart["process_controversial_clusters()"] --> ExtractInfo["Extract marker genes for cluster"]
    ExtractInfo --> RoundLoop["For each discussion round"]
    RoundLoop --> CreatePrompt["Create discussion prompt"]
    CreatePrompt --> GetResponse["Get LLM response"]
    GetResponse --> CheckConsensus["Check if consensus reached"]
    CheckConsensus -- "No consensus" --> NextRound["Move to next round"]
    NextRound --> RoundLoop
    CheckConsensus -- "Consensus reached" --> FinalDecision["Extract final cell type"]
    FinalDecision --> ReturnResults["Return resolved annotations"]
```

Sources: [python/mllmcelltype/consensus.py:20-216](), [python/mllmcelltype/consensus.py:217-253](), [python/mllmcelltype/consensus.py:255-618]()

### check_consensus()

This function examines predictions from multiple models to identify areas of agreement and controversy:

```python
def check_consensus(
    predictions: dict[str, dict[str, str]],
    consensus_threshold: float = 0.6,
    entropy_threshold: float = 1.0,
    api_keys: Optional[dict[str, str]] = None,
) -> tuple[dict[str, str], dict[str, float], dict[str, float], list[str]]
```

**Returns:**
- Tuple containing:
  1. Dictionary of consensus annotations
  2. Dictionary of consensus proportion scores
  3. Dictionary of entropy scores
  4. List of controversial cluster IDs

Sources: [python/mllmcelltype/consensus.py:217-253]()

### process_controversial_clusters()

This function facilitates a discussion between models to resolve controversial clusters:

```python
def process_controversial_clusters(
    marker_genes: dict[str, list[str]],
    controversial_clusters: list[str],
    model_predictions: dict[str, dict[str, str]],
    species: str,
    tissue: Optional[str] = None,
    provider: str = "openai",
    model: Optional[str] = None,
    api_key: Optional[str] = None,
    max_discussion_rounds: int = 3,
    consensus_threshold: float = 0.7,
    entropy_threshold: float = 1.0,
    use_cache: bool = True,
    cache_dir: Optional[str] = None,
) -> tuple[dict[str, str], dict[str, list[str]], dict[str, float], dict[str, float]]
```

**Returns:**
- Tuple containing:
  1. Dictionary of resolved annotations
  2. Dictionary of discussion history
  3. Dictionary of updated consensus proportions
  4. Dictionary of updated entropy scores

Sources: [python/mllmcelltype/consensus.py:255-618]()

## Prompt Generation

The Python implementation includes a sophisticated prompt generation system that creates different types of prompts for various use cases:

```mermaid
flowchart TD
    subgraph "Prompt Generation Functions"
        create_prompt["create_prompt()"]
        create_batch_prompt["create_batch_prompt()"]
        create_discussion_prompt["create_discussion_prompt()"]
        create_consensus_check_prompt["create_consensus_check_prompt()"]
        create_discussion_consensus_check_prompt["create_discussion_consensus_check_prompt()"]
    end

    subgraph "Templates"
        DEFAULT_PROMPT_TEMPLATE["DEFAULT_PROMPT_TEMPLATE"]
        DEFAULT_BATCH_PROMPT_TEMPLATE["DEFAULT_BATCH_PROMPT_TEMPLATE"]
        DEFAULT_DISCUSSION_TEMPLATE["DEFAULT_DISCUSSION_TEMPLATE"]
        DEFAULT_CONSENSUS_CHECK_TEMPLATE["DEFAULT_CONSENSUS_CHECK_TEMPLATE"]
        DEFAULT_JSON_PROMPT_TEMPLATE["DEFAULT_JSON_PROMPT_TEMPLATE"]
    end

    create_prompt --> DEFAULT_PROMPT_TEMPLATE
    create_batch_prompt --> DEFAULT_BATCH_PROMPT_TEMPLATE
    create_discussion_prompt --> DEFAULT_DISCUSSION_TEMPLATE
    create_discussion_consensus_check_prompt --> DEFAULT_DISCUSSION_CONSENSUS_CHECK_TEMPLATE
```

Sources: [python/mllmcelltype/prompts.py:10-25](), [python/mllmcelltype/prompts.py:42-58](), [python/mllmcelltype/prompts.py:160-197](), [python/mllmcelltype/prompts.py:248-310](), [python/mllmcelltype/prompts.py:365-430](), [python/mllmcelltype/prompts.py:515-586]()

### create_prompt()

Creates a prompt for cell type annotation:

```python
def create_prompt(
    marker_genes: dict[str, list[str]],
    species: str,
    tissue: Optional[str] = None,
    additional_context: Optional[str] = None,
    prompt_template: Optional[str] = None,
) -> str
```

Sources: [python/mllmcelltype/prompts.py:248-310]()

### create_batch_prompt()

Creates a batch prompt for annotating multiple sets of clusters:

```python
def create_batch_prompt(
    marker_genes_list: list[dict[str, list[str]]],
    species: str,
    tissue: Optional[str] = None,
    additional_context: Optional[str] = None,
    prompt_template: Optional[str] = None,
) -> str
```

Sources: [python/mllmcelltype/prompts.py:365-430]()

### create_discussion_prompt()

Creates a prompt for facilitating a discussion about a controversial cluster:

```python
def create_discussion_prompt(
    cluster_id: str,
    marker_genes: list[str],
    model_votes: dict[str, str],
    species: str,
    tissue: Optional[str] = None,
    previous_discussion: Optional[str] = None,
    prompt_template: Optional[str] = None,
) -> str
```

Sources: [python/mllmcelltype/prompts.py:515-586]()

## Utility Functions

### Logging

The Python implementation includes a logging system to track operation progress and errors:

```python
def setup_logging(log_dir: Optional[str] = None, log_level: str = "INFO") -> None:
    # Setup logging configuration
    # ...

def write_log(message: str, level: str = "INFO") -> None:
    # Write a message to the log
    # ...
```

Sources: [python/mllmcelltype/logger.py:24-71]()

### Comparing Model Predictions

The library provides functions for comparing annotations from different models:

```python
def compare_model_predictions(
    model_predictions: dict[str, dict[str, str]], display_plot: bool = True
) -> tuple[pd.DataFrame, dict[str, Any]]
```

This function calculates agreement scores between models and can generate visualizations of the agreement matrix.

```python
def analyze_confusion_patterns(
    model_predictions: dict[str, dict[str, str]],
) -> dict[str, Any]
```

This function analyzes patterns in disagreements between models to identify common confusion cases.

Sources: [python/mllmcelltype/compare.py:18-161](), [python/mllmcelltype/compare.py:206-297]()

## API Architecture and Control Flow

The following diagram illustrates the overall flow and architecture of the Python API:

```mermaid
flowchart TD
    Start["User Code"] --> |"Input: marker genes, species"| AnnotateClusters["annotate_clusters()"]
    Start --> |"Input: multiple datasets"| BatchAnnotate["batch_annotate_clusters()"]
    Start --> |"Input: multiple models, consensus"| InteractiveConsensus["interactive_consensus_annotation()"]
    
    AnnotateClusters --> GetProvider["get_provider()"]
    BatchAnnotate --> GetProvider
    
    GetProvider --> |"Provider: openai"| ProcessOpenAI["process_openai()"]
    GetProvider --> |"Provider: anthropic"| ProcessAnthropic["process_anthropic()"]
    GetProvider --> |"Provider: openrouter"| ProcessOpenRouter["process_openrouter()"]
    GetProvider --> |"Other providers"| OtherProviders["Other provider functions"]
    
    InteractiveConsensus --> |"For each model"| AnnotateClusters
    InteractiveConsensus --> CheckConsensus["check_consensus()"]
    CheckConsensus --> |"If controversial clusters"| ProcessControversial["process_controversial_clusters()"]
    
    subgraph "Results"
        Annotations["Cell type annotations"]
        ConsensusMetrics["Consensus metrics"]
        DiscussionHistory["Discussion history"]
    end
    
    AnnotateClusters --> Annotations
    BatchAnnotate --> Annotations
    ProcessControversial --> ConsensusMetrics
    ProcessControversial --> DiscussionHistory
    InteractiveConsensus --> Annotations
    InteractiveConsensus --> ConsensusMetrics
    InteractiveConsensus --> DiscussionHistory
```

Sources: [python/mllmcelltype/annotate.py:48-154](), [python/mllmcelltype/annotate.py:156-407](), [python/mllmcelltype/consensus.py:20-216](), [python/mllmcelltype/consensus.py:255-618]()

## Summary

The Python API of mLLMCelltype provides a comprehensive set of functions for cell type annotation using various LLMs. The key features include:

1. Support for multiple LLM providers through a flexible provider system
2. Single cluster annotation and batch annotation capabilities
3. Multi-LLM consensus building with structured deliberation
4. Sophisticated prompt generation for different use cases
5. Utilities for logging, caching, and comparing model predictions

For detailed examples of how to use these functions in practical workflows, see [Scanpy Integration](#5.2).

Sources: [python/mllmcelltype/annotate.py](), [python/mllmcelltype/functions.py](), [python/mllmcelltype/consensus.py](), [python/mllmcelltype/prompts.py]()

---
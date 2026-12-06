# Python Prompt Templates and Utilities

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [python/tests/conftest.py](python/tests/conftest.py)
- [python/tests/test_annotate.py](python/tests/test_annotate.py)
- [python/tests/test_consensus.py](python/tests/test_consensus.py)
- [python/tests/test_core.py](python/tests/test_core.py)
- [python/tests/test_direct.py](python/tests/test_direct.py)
- [python/tests/test_prompts.py](python/tests/test_prompts.py)

</details>



## Purpose and Scope

This document details the prompt template system and utility functions in the Python implementation of mLLMCelltype. These components play a crucial role in constructing appropriate prompts for large language models (LLMs) and processing their responses for cell type annotation. The templates facilitate different annotation scenarios, including basic annotation, batch processing, and consensus building.

For information about the Python API and main functions, see [Python Functions and API](#4.1).

Sources: [python/tests/test_prompts.py:1-138]()

## Prompt Template System

The prompt template system is a collection of specialized functions that generate formatted prompts for interaction with LLMs. Each template is designed for a specific phase in the cell type annotation workflow.

```mermaid
flowchart TD
    subgraph "Prompt Template System"
        direction TB
        createPrompt["create_prompt()"]
        createBatchPrompt["create_batch_prompt()"]
        createJsonPrompt["create_json_prompt()"]
        createDiscussionPrompt["create_discussion_prompt()"]
        createConsensusCheckPrompt["create_consensus_check_prompt()"]
    end

    subgraph "Annotation Process"
        direction TB
        singleAnnotation["Single Cluster Annotation"]
        batchAnnotation["Batch Annotation"]
        jsonFormatAnnotation["Structured JSON Response"]
        controversialDiscussion["Controversial Cluster Discussion"]
        consensusCheck["Consensus Verification"]
    end

    markerGenes["Marker Genes"] --> createPrompt
    markerGenesList["List of Marker Gene Sets"] --> createBatchPrompt
    markerGenes --> createJsonPrompt
    
    clusterID["Cluster ID"] --> createDiscussionPrompt
    specificMarkers["Specific Marker Genes"] --> createDiscussionPrompt
    modelVotes["Model Votes"] --> createDiscussionPrompt
    
    annotations["Annotations List"] --> createConsensusCheckPrompt
    
    createPrompt --> singleAnnotation
    createBatchPrompt --> batchAnnotation
    createJsonPrompt --> jsonFormatAnnotation
    createDiscussionPrompt --> controversialDiscussion
    createConsensusCheckPrompt --> consensusCheck
```

Sources: [python/tests/test_prompts.py:10-15](), [python/tests/test_prompts.py:28-133]()

### Core Prompt Templates

#### Basic Annotation Prompt

The `create_prompt` function generates a basic prompt for annotating cell clusters based on marker genes.

```
create_prompt(marker_genes, species, tissue, additional_context=None, prompt_template=None)
```

This function takes a dictionary of marker genes (where keys are cluster IDs and values are lists of marker genes), species, tissue information, and optional additional context or custom template.

Sources: [python/tests/test_prompts.py:28-41](), [python/tests/test_prompts.py:42-52](), [python/tests/test_prompts.py:54-67]()

#### Batch Annotation Prompt

The `create_batch_prompt` function constructs a prompt for batch annotation of multiple datasets.

```
create_batch_prompt(marker_genes_list, species, tissue)
```

This function takes a list of marker gene dictionaries, where each dictionary represents a separate dataset or analysis set.

Sources: [python/tests/test_prompts.py:69-86]()

#### JSON Format Prompt

The `create_json_prompt` function creates a prompt that instructs the LLM to return results in JSON format.

```
create_json_prompt(marker_genes, species, tissue)
```

This variation explicitly asks the LLM to structure its response as JSON, facilitating easier parsing of results.

Sources: [python/tests/test_prompts.py:87-99]()

#### Discussion Prompt

The `create_discussion_prompt` function generates a prompt for resolving controversial clusters through LLM discussion.

```
create_discussion_prompt(cluster_id, marker_genes, model_votes, species, tissue)
```

This function creates a prompt for the deliberation process, presenting the conflicting annotations from different models and asking the LLM to evaluate the evidence.

Sources: [python/tests/test_prompts.py:100-122]()

#### Consensus Check Prompt

The `create_consensus_check_prompt` function generates a prompt to determine if a consensus exists among multiple annotations.

```
create_consensus_check_prompt(annotations)
```

This function takes a list of annotations and creates a prompt asking the LLM to determine if these annotations represent the same cell type (consensus) or different cell types.

Sources: [python/tests/test_prompts.py:123-133]()

### Template Customization

The prompt system allows for template customization through optional parameters. For example, `create_prompt` accepts a custom `prompt_template` parameter that can replace the default template.

```python
custom_template = """Custom template for {species} cells from {tissue}.
Marker genes: {markers}"""

prompt = create_prompt(
    marker_genes=marker_genes,
    species="human",
    tissue="blood",
    prompt_template=custom_template
)
```

Sources: [python/tests/test_prompts.py:54-67]()

## Utility Functions

mLLMCelltype includes several utility functions that support the prompt system and process LLM responses.

```mermaid
flowchart TD
    subgraph "Input Processing"
        direction TB
        markerGenesDF["Marker Genes DataFrame"] --> parseMarkerGenes["parse_marker_genes()"]
        parseMarkerGenes --> markerGenesDict["Marker Genes Dictionary"]
    end
    
    subgraph "Response Processing"
        direction TB
        llmResponse["LLM Raw Response"] --> formatResults["format_results()"]
        formatResults --> structuredResponse["Structured Response Dictionary"]
        structuredResponse --> cleanAnnotation["clean_annotation()"]
        cleanAnnotation --> finalAnnotation["Final Cleaned Annotation"]
    end
    
    subgraph "Caching System"
        direction TB
        prompt["Prompt"] --> createCacheKey["create_cache_key()"]
        model["Model"] --> createCacheKey
        provider["Provider"] --> createCacheKey
        createCacheKey --> cacheKey["Cache Key"]
        
        cacheKey --> loadFromCache["load_from_cache()"]
        loadFromCache --> cachedResults["Cached Results"]
        
        results["LLM Results"] --> saveToCache["save_to_cache()"]
        cacheKey --> saveToCache
        saveToCache --> cacheStorage["Cache Storage"]
    end
    
    markerGenesDict --> |Used in| promptSystem["Prompt Template System"]
    promptSystem --> llmResponse
    cachedResults --> |If exists| structuredResponse
    finalAnnotation --> consensusSystem["Consensus Building System"]
```

Sources: [python/tests/test_direct.py:15-22](), [python/tests/test_core.py:17-25]()

### Marker Gene Parsing

The `parse_marker_genes` function converts marker gene data from a DataFrame to a dictionary format suitable for the prompt templates.

```
parse_marker_genes(marker_genes_df)
```

This function expects a DataFrame with at least two columns: `cluster` and `gene`. It returns a dictionary where keys are cluster IDs and values are lists of marker genes for each cluster.

Sources: [python/tests/test_direct.py:47-66](), [python/tests/test_core.py:29-64]()

### Result Formatting

Two key functions handle the formatting of LLM responses:

1. `format_results` - Converts the raw text output from LLMs into a structured dictionary mapping cluster IDs to cell type annotations.

```
format_results(results, clusters)
```

2. `clean_annotation` - Standardizes cell type annotations by removing common prefixes, quotation marks, and other artifacts.

```
clean_annotation(annotation)
```

Sources: [python/tests/test_direct.py:119-148](), [python/tests/test_core.py:136-206]()

### Caching System

The caching system provides efficient reuse of LLM results:

1. `create_cache_key` - Generates a unique key based on the prompt, model, and provider.

```
create_cache_key(prompt, model, provider)
```

2. `save_to_cache` - Stores LLM results in the cache.

```
save_to_cache(cache_key, results, cache_dir=None)
```

3. `load_from_cache` - Retrieves cached results if they exist.

```
load_from_cache(cache_key, cache_dir=None)
```

Sources: [python/tests/test_direct.py:77-116](), [python/tests/test_core.py:93-134]()

## Integration with the Annotation System

The prompt templates and utility functions are tightly integrated with the annotation system, particularly in the consensus-building process.

```mermaid
flowchart TD
    subgraph "Annotation Process"
        direction TB
        annotateMain["annotate_clusters()"]
        batchAnnotate["batch_annotate_clusters()"]
        getResponse["get_model_response()"]
    end
    
    subgraph "Consensus Building"
        direction TB
        interactiveConsensus["interactive_consensus_annotation()"]
        checkConsensus["check_consensus()"]
        checkConsensusLLM["check_consensus_with_llm()"]
        processControversial["process_controversial_clusters()"]
    end
    
    subgraph "Prompt Templates"
        direction TB
        createPrompt["create_prompt()"]
        createBatchPrompt["create_batch_prompt()"]
        createJsonPrompt["create_json_prompt()"]
        createDiscussionPrompt["create_discussion_prompt()"]
        createConsensusCheckPrompt["create_consensus_check_prompt()"]
    end
    
    subgraph "Utilities"
        direction TB
        parseMarkerGenes["parse_marker_genes()"]
        formatResults["format_results()"]
        cleanAnnotation["clean_annotation()"]
        cacheSystem["Caching System"]
    end
    
    markerGenes["Marker Genes"] --> parseMarkerGenes
    parseMarkerGenes --> annotateMain
    
    annotateMain --> createPrompt
    batchAnnotate --> createBatchPrompt
    
    createPrompt --> getResponse
    createBatchPrompt --> getResponse
    
    getResponse --> formatResults
    formatResults --> |Annotation Results| interactiveConsensus
    
    interactiveConsensus --> checkConsensus
    checkConsensus --> checkConsensusLLM
    checkConsensusLLM --> createConsensusCheckPrompt
    
    interactiveConsensus --> |If controversial| processControversial
    processControversial --> createDiscussionPrompt
    
    cacheSystem --> getResponse
```

Sources: [python/tests/test_consensus.py:12-16](), [python/tests/test_annotate.py:13-17]()

### Key Integration Points

1. The `annotate_clusters` function uses `create_prompt` to generate the initial prompts for LLMs.
2. The `interactive_consensus_annotation` function coordinates the consensus-building process, using various prompt templates:
   - `create_consensus_check_prompt` for checking whether annotations represent the same cell type
   - `create_discussion_prompt` for facilitating deliberation on controversial clusters
3. The caching system is used throughout to avoid redundant LLM queries, improving efficiency and reducing costs.

Sources: [python/tests/test_consensus.py:47-80](), [python/tests/test_annotate.py:34-79]()

## Summary

The Python prompt templates and utilities form the backbone of the mLLMCelltype Python implementation, facilitating effective communication with LLMs and processing their responses. The template system provides specialized prompts for different annotation scenarios, while the utility functions handle data preparation, response processing, and caching. These components work together to enable the multi-LLM consensus approach that is central to mLLMCelltype's cell type annotation capabilities.

---
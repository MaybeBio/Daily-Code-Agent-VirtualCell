# Reasoning Parameter

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/fast-mode.md)
- [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx](docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx)
- [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx](docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx)
- [docs/cassia_javascript/cassia-web/package.json](docs/cassia_javascript/cassia-web/package.json)
- [docs/cassia_javascript/cassia-web/pnpm-lock.yaml](docs/cassia_javascript/cassia-web/pnpm-lock.yaml)

</details>



## Overview

The reasoning parameter enables extended thinking capabilities in supported Large Language Models (LLMs), allowing them to spend more computational effort on complex cell type annotation tasks. This feature is particularly useful for ambiguous or challenging clusters that benefit from deeper analysis. The reasoning parameter is currently supported exclusively for GPT-5 series models accessed through OpenRouter.

For general model configuration and provider setup, see [Model Settings System](#9.2). For API key management, see [API Key Management](#9.3).

---

## Purpose and Functionality

The reasoning parameter controls how much "thinking time" an LLM dedicates to a task before generating a response. When enabled, models with reasoning capabilities perform internal chain-of-thought processing to:

- **Analyze marker gene patterns more thoroughly**: Consider multiple hypotheses about cell identity
- **Weigh conflicting evidence**: Balance contradictory marker expression patterns
- **Explore alternative interpretations**: Evaluate multiple cell type candidates before committing
- **Generate more confident predictions**: Reduce uncertainty through deeper analysis

This extended reasoning comes at the cost of increased API latency and higher token consumption, making it suitable for quality-critical annotations rather than rapid preliminary analysis.

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:114](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:58-62]()

---

## Supported Models

### Model Compatibility

Reasoning capabilities are model-specific and provider-dependent. As of the current implementation, reasoning is supported for:

| Model Family | Model Identifier | Provider | Reasoning Support |
|--------------|------------------|----------|-------------------|
| GPT-5.1 | `openai/gpt-5.1` | OpenRouter | ✅ Yes |
| GPT-5 series | `openai/gpt-5-*` | OpenRouter | ✅ Yes |
| Claude | `anthropic/claude-*` | OpenRouter/Direct | ❌ No |
| Gemini | `google/gemini-*` | OpenRouter | ❌ No |
| Custom models | Various | Custom endpoint | ❌ No |

The reasoning parameter is **silently ignored** for models that do not support it, allowing the same configuration to work across different model selections without errors.

### Model Detection

The system automatically detects reasoning support through the `modelSupportsReasoning()` function, which checks both the provider and model identifier to determine compatibility. The web UI dynamically shows or hides the reasoning configuration based on the selected model.

**Sources:** [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:12](), [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:410-437]()

---

## Configuration Options

### Reasoning Effort Levels

The reasoning parameter accepts three discrete levels, each representing a different trade-off between analysis depth and computational cost:

| Level | Parameter Value | Description | Use Case |
|-------|-----------------|-------------|----------|
| **None** | `None` / `NULL` / `null` | No extended reasoning (standard mode) | Default operation, fastest response |
| **Low** | `"low"` | Minimal extended thinking | Quick verification of straightforward annotations |
| **Medium** | `"medium"` | Moderate reasoning depth | Balanced approach for most complex clusters |
| **High** | `"high"` | Maximum reasoning effort | Challenging or ambiguous cell populations |

### Default Behavior

When no reasoning parameter is specified, models operate in standard mode without extended thinking. This ensures backward compatibility and predictable performance for existing workflows.

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:114](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/batch-processing.md:114]()

---

## System Architecture

### Reasoning Parameter Flow

```mermaid
flowchart TD
    UserInput["User Configuration<br/>(Python/R/Web)"]
    
    subgraph PythonAPI["Python API"]
        BatchFunc["runCASSIA_batch()<br/>reasoning parameter"]
        PipelineFunc["runCASSIA_pipeline()<br/>stage-specific reasoning"]
        SingleFunc["runCASSIA()<br/>reasoning parameter"]
    end
    
    subgraph RAPI["R API"]
        RBatchFunc["runCASSIA_batch()<br/>reasoning parameter"]
        RPipelineFunc["runCASSIA_pipeline()<br/>stage-specific reasoning"]
    end
    
    subgraph WebUI["Web Interface"]
        ApiKeyInput["ApiKeyInput.tsx<br/>reasoning field"]
        AgentModelSelector["AgentModelSelector.tsx<br/>ReasoningEffort selector"]
        ConfigStore["useConfigStore<br/>reasoning state"]
    end
    
    ModelPresets["model-presets.ts<br/>modelSupportsReasoning()<br/>getDefaultReasoningEffort()"]
    
    LLMUtils["llm_utils.py<br/>call_llm() function"]
    
    subgraph Providers["LLM Providers"]
        OpenRouter["OpenRouter API<br/>GPT-5 models"]
        DirectAPI["Direct OpenAI API<br/>(not supported)"]
    end
    
    UserInput --> PythonAPI
    UserInput --> RAPI
    UserInput --> WebUI
    
    BatchFunc --> LLMUtils
    PipelineFunc --> LLMUtils
    SingleFunc --> LLMUtils
    RBatchFunc --> LLMUtils
    RPipelineFunc --> LLMUtils
    
    AgentModelSelector --> ModelPresets
    AgentModelSelector --> ConfigStore
    ConfigStore --> LLMUtils
    
    LLMUtils --> OpenRouter
    LLMUtils --> DirectAPI
    
    ModelPresets -.validates.-> LLMUtils
```

**Diagram: Reasoning parameter configuration and flow through CASSIA's architecture**

**Sources:** [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:115](), [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:12](), [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:162-170]()

---

## Usage Across Interfaces

### Python Package

In Python, the reasoning parameter is available in batch processing and pipeline functions:

#### Batch Processing

```python
import CASSIA

# Simple batch with reasoning
CASSIA.runCASSIA_batch(
    marker=markers,
    output_name="my_annotation",
    model="openai/gpt-5.1",
    tissue="brain",
    species="human",
    provider="openrouter",
    reasoning="medium"  # Enable medium reasoning effort
)
```

#### Pipeline Mode (Stage-Specific Configuration)

The pipeline function allows fine-grained control with both global and stage-specific reasoning parameters:

```python
# Global reasoning for all stages
CASSIA.runCASSIA_pipeline(
    output_file_name="my_pipeline",
    tissue="brain",
    species="human",
    marker=markers,
    overall_reasoning="medium"  # Applied to all stages
)

# Override reasoning for specific stages
CASSIA.runCASSIA_pipeline(
    output_file_name="my_pipeline",
    tissue="brain",
    species="human",
    marker=markers,
    overall_reasoning="low",           # Default for all stages
    annotation_reasoning="medium",     # Higher effort for annotation
    score_reasoning=None,              # Disable for scoring
    annotationboost_reasoning="high",  # Maximum effort for boost
    merge_reasoning="low"              # Low effort for merging
)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:114](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:58-62]()

---

### R Package

The R interface provides identical functionality with R-style `NULL` defaults:

#### Batch Processing

```R
# Simple batch with reasoning
runCASSIA_batch(
    marker = markers,
    output_name = "my_annotation",
    model = "openai/gpt-5.1",
    tissue = "brain",
    species = "human",
    provider = "openrouter",
    reasoning = "medium"  # Enable medium reasoning effort
)
```

#### Pipeline Mode

```R
# Stage-specific reasoning configuration
runCASSIA_pipeline(
    output_file_name = "my_pipeline",
    tissue = "brain",
    species = "human",
    marker = markers,
    overall_reasoning = "low",
    annotation_reasoning = "medium",
    score_reasoning = NULL,
    annotationboost_reasoning = "high",
    merge_reasoning = "low"
)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:110](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:58-62]()

---

### Web Application

The web interface provides a visual reasoning configuration through the `AgentModelSelector` component:

#### UI Components

```mermaid
graph TB
    subgraph AgentModelSelector["AgentModelSelector Component"]
        ProviderSelect["Provider Selection<br/>(openrouter/openai/anthropic/custom)"]
        ModelSelect["Model Dropdown<br/>Select from available models"]
        ReasoningCheck["modelSupportsReasoning()<br/>Check if reasoning available"]
        ReasoningSelector["Reasoning Effort Selector<br/>Brain icon + dropdown"]
    end
    
    subgraph ReasoningOptions["Reasoning Options"]
        NoneOption["None<br/>Standard operation"]
        LowOption["Low<br/>Quick verification"]
        MediumOption["Medium<br/>Balanced analysis"]
        HighOption["High<br/>Maximum effort"]
    end
    
    subgraph ConfigStore["Configuration Store"]
        ReasoningState["reasoningEffort state"]
        PipelineConfig["Per-stage reasoning config"]
    end
    
    ProviderSelect --> ModelSelect
    ModelSelect --> ReasoningCheck
    
    ReasoningCheck -->|Supported| ReasoningSelector
    ReasoningCheck -->|Not supported| Hidden["Hidden<br/>(not displayed)"]
    
    ReasoningSelector --> NoneOption
    ReasoningSelector --> LowOption
    ReasoningSelector --> MediumOption
    ReasoningSelector --> HighOption
    
    NoneOption --> ReasoningState
    LowOption --> ReasoningState
    MediumOption --> ReasoningState
    HighOption --> ReasoningState
    
    ReasoningState --> PipelineConfig
```

**Diagram: Web UI reasoning configuration flow**

The reasoning selector appears only when a compatible model is selected. The UI shows:

- **Brain icon**: Visual indicator for reasoning configuration
- **Dropdown menu**: Select from available reasoning levels
- **Descriptions**: Each option includes a brief explanation
- **Auto-defaults**: New model selection triggers default reasoning setting

**Sources:** [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:410-437](), [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:162-170]()

---

## Pipeline Stage Configuration

### Multi-Stage Reasoning Strategy

The pipeline mode supports differentiated reasoning across four distinct analysis stages:

```mermaid
graph LR
    subgraph Pipeline["CASSIA Pipeline Stages"]
        Annotation["1. Annotation<br/>annotation_reasoning"]
        Scoring["2. Quality Scoring<br/>score_reasoning"]
        Boost["3. Annotation Boost<br/>annotationboost_reasoning"]
        Merging["4. Merging<br/>merge_reasoning"]
    end
    
    Overall["overall_reasoning<br/>(global default)"]
    
    Overall -.default.-> Annotation
    Overall -.default.-> Scoring
    Overall -.default.-> Boost
    Overall -.default.-> Merging
    
    StageOverride["Stage-specific<br/>parameter"]
    
    StageOverride -->|overrides| Annotation
    StageOverride -->|overrides| Scoring
    StageOverride -->|overrides| Boost
    StageOverride -->|overrides| Merging
```

**Diagram: Pipeline reasoning configuration hierarchy**

### Configuration Hierarchy

1. **Global default** (`overall_reasoning`): Applied to all stages if no stage-specific parameter is provided
2. **Stage-specific override**: Explicit stage parameter takes precedence over global setting
3. **Model compatibility**: Reasoning is applied only if the model for that stage supports it

### Recommended Stage Configurations

| Stage | Recommended Level | Rationale |
|-------|-------------------|-----------|
| **Annotation** | `"medium"` to `"high"` | Most critical stage; benefits most from extended thinking |
| **Scoring** | `"low"` to `"medium"` | Quality assessment requires some reasoning but is less complex |
| **Annotation Boost** | `"high"` | Iterative refinement benefits from maximum analytical depth |
| **Merging** | `"low"` to `None` | Hierarchical grouping is relatively straightforward |

**Example configuration for quality-critical analysis:**

```python
CASSIA.runCASSIA_pipeline(
    output_file_name="high_quality_annotation",
    tissue="brain",
    species="human",
    marker=markers,
    overall_reasoning="low",            # Conservative default
    annotation_reasoning="high",        # Maximum effort on initial annotation
    annotationboost_reasoning="high",   # Maximum effort on refinement
    score_reasoning="medium",           # Moderate effort on scoring
    merge_reasoning=None                # Standard mode for merging
)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:58-62](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/fast-mode.md:58-62]()

---

## When to Use Reasoning

### Use Case Recommendations

```mermaid
graph TD
    Start["Analysis Scenario"]
    
    IsComplex{"Complex or<br/>ambiguous clusters?"}
    IsTimeSensitive{"Time-sensitive<br/>analysis?"}
    HasGPT5{"Using GPT-5<br/>via OpenRouter?"}
    HasBudget{"Budget allows<br/>higher costs?"}
    
    UseNone["Use reasoning = None<br/>(Standard mode)"]
    UseLow["Use reasoning = 'low'<br/>(Quick verification)"]
    UseMedium["Use reasoning = 'medium'<br/>(Balanced approach)"]
    UseHigh["Use reasoning = 'high'<br/>(Maximum quality)"]
    
    Start --> IsComplex
    
    IsComplex -->|No| UseNone
    IsComplex -->|Yes| HasGPT5
    
    HasGPT5 -->|No| UseNone
    HasGPT5 -->|Yes| IsTimeSensitive
    
    IsTimeSensitive -->|Yes| HasBudget
    IsTimeSensitive -->|No| HasBudget
    
    HasBudget -->|No| UseLow
    HasBudget -->|Yes| IsTimeSensitive
    
    IsTimeSensitive -->|Yes, budget ok| UseMedium
    IsTimeSensitive -->|No, budget ok| UseHigh
```

**Diagram: Decision tree for reasoning parameter selection**

### Specific Scenarios

#### ✅ Enable Reasoning When:

- **Mixed cell populations**: Clusters showing markers from multiple cell types
- **Rare cell types**: Uncommon populations with limited reference data
- **Novel tissue contexts**: Organs or conditions with sparse literature
- **Conflicting markers**: Expression patterns that contradict typical cell type definitions
- **Publication-quality results**: Final analyses requiring maximum confidence
- **Failed initial annotations**: Clusters that scored poorly in initial attempts

#### ❌ Skip Reasoning When:

- **Preliminary exploration**: Initial dataset overview and quality assessment
- **Well-defined clusters**: Clear marker patterns matching known cell types
- **Time-critical analysis**: Rapid turnaround required
- **Budget constraints**: API costs are a primary concern
- **Batch processing large datasets**: Many clusters to annotate simultaneously
- **Using non-GPT-5 models**: Reasoning not supported by selected model

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:110-119]()

---

## Performance Considerations

### Trade-offs and Cost Analysis

| Aspect | Standard Mode | Low Reasoning | Medium Reasoning | High Reasoning |
|--------|---------------|---------------|------------------|----------------|
| **Response Time** | ~5-15 seconds | ~10-25 seconds | ~20-45 seconds | ~40-90 seconds |
| **Token Consumption** | Baseline | +20-40% | +50-100% | +100-200% |
| **Annotation Quality** | Good | Better | Very Good | Best |
| **Cost per Cluster** | $ | $$ | $$$ | $$$$ |
| **Recommended Use** | Most clusters | Quick checks | Complex cases | Critical annotations |

### Optimization Strategies

#### Hybrid Approach

Combine standard and reasoning modes for cost-effective high-quality results:

```python
# Step 1: Initial annotation without reasoning (fast and cheap)
CASSIA.runCASSIA_batch(
    marker=markers,
    output_name="initial_annotation",
    model="openai/gpt-5.1",
    provider="openrouter",
    reasoning=None  # Standard mode
)

# Step 2: Score the results to identify problematic clusters
CASSIA.runCASSIA_score_batch(
    summary_file="initial_annotation_summary.csv",
    output_name="scored_annotation"
)

# Step 3: Re-annotate low-scoring clusters with high reasoning
low_score_clusters = identify_low_scores("scored_annotation_scored.csv", threshold=75)

CASSIA.runCASSIA_annotationboost(
    cluster_name=low_score_clusters[0],
    marker_genes=get_markers_for_cluster(markers, low_score_clusters[0]),
    model="openai/gpt-5.1",
    provider="openrouter",
    reasoning="high"  # Maximum effort for problematic cases
)
```

#### Pipeline Optimization

Use the pipeline's stage-specific configuration to target reasoning where it matters most:

```python
CASSIA.runCASSIA_pipeline(
    output_file_name="optimized_pipeline",
    tissue="brain",
    species="human",
    marker=markers,
    # Conservative defaults
    overall_reasoning="low",
    # High reasoning only for critical stages
    annotation_reasoning="medium",
    annotationboost_reasoning="high",
    # Standard mode for less critical stages
    score_reasoning=None,
    merge_reasoning=None
)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:97-102](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/fast-mode.md:97-102]()

---

## Implementation Details

### Code Entity Mapping

| Component | File Path | Key Entities |
|-----------|-----------|--------------|
| **Type Definition** | `lib/config/model-presets.ts` | `ReasoningEffort` type |
| **Model Detection** | `lib/config/model-presets.ts` | `modelSupportsReasoning()` function |
| **Default Settings** | `lib/config/model-presets.ts` | `getDefaultReasoningEffort()` function |
| **UI Component** | `components/AgentModelSelector.tsx` | `reasoningEffort` prop, reasoning selector UI |
| **API Key Config** | `components/ApiKeyInput.tsx` | Reasoning field display |
| **Python API** | Python package functions | `reasoning` parameter in batch/pipeline functions |
| **R API** | R package functions | `reasoning` parameter in batch/pipeline functions |

### Parameter Processing Flow

```mermaid
sequenceDiagram
    participant User
    participant Interface as UI/API
    participant Validator as Model Validator
    participant LLMUtils as llm_utils.py
    participant Provider as OpenRouter API
    
    User->>Interface: Set reasoning = "medium"
    Interface->>Validator: Check modelSupportsReasoning(provider, model)
    
    alt Model supports reasoning
        Validator-->>Interface: True
        Interface->>LLMUtils: Call with reasoning parameter
        LLMUtils->>Provider: API request with reasoning_effort
        Provider-->>LLMUtils: Extended thinking response
        LLMUtils-->>Interface: Annotation result
    else Model does not support reasoning
        Validator-->>Interface: False
        Interface->>LLMUtils: Call without reasoning parameter
        Note over LLMUtils: Reasoning parameter silently ignored
        LLMUtils->>Provider: Standard API request
        Provider-->>LLMUtils: Standard response
        LLMUtils-->>Interface: Annotation result
    end
    
    Interface-->>User: Display results
```

**Diagram: Reasoning parameter validation and processing sequence**

**Sources:** [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:162-170](), [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:410-437]()

---

## Troubleshooting

### Common Issues

| Issue | Symptom | Solution |
|-------|---------|----------|
| **Reasoning ignored** | No performance difference when enabling reasoning | Verify using GPT-5 model via OpenRouter provider |
| **Increased latency** | Very slow response times with reasoning enabled | Expected behavior; reduce reasoning level or disable |
| **Higher costs** | API bills significantly increased | Reasoning increases token usage; use selectively |
| **UI not showing reasoning** | Reasoning selector not visible in web interface | Reasoning only appears for compatible models; switch to GPT-5 |
| **Parameter mismatch** | Different behavior between interfaces | Ensure consistent model and provider selection across interfaces |

### Validation

To verify reasoning is being applied:

1. **Check model compatibility**: Ensure using `openai/gpt-5.1` or similar GPT-5 model
2. **Verify provider**: Confirm `provider="openrouter"` (reasoning not supported via direct OpenAI API)
3. **Monitor response times**: Reasoning-enabled requests should take noticeably longer
4. **Review conversation logs**: Examine `_conversations.json` for extended reasoning traces
5. **Compare results**: Test same cluster with and without reasoning to observe quality differences

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:114](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:110]()

---
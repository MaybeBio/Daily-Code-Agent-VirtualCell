

The Agent class serves as the foundational abstraction layer for all LLM interactions in CASSIA, providing a unified interface that abstracts away provider-specific complexities while maintaining stateful conversation histories across multiple parallel analysis workflows. This architecture enables sophisticated multi-agent orchestration where specialized agents collaborate through structured dialogue patterns to produce validated cell type annotations.

## Agent Class Architecture

The Agent class implements a provider-agnostic wrapper around the `call_llm` function, maintaining conversation history per unique conversation identifier and supporting advanced features like reasoning tokens for compatible models.

```python
def __init__(
    self,
    system: str = "",
    model: str = None,
    temperature: float = 0.7,
    provider: str = "openrouter",
    reasoning: Optional[Dict[str, Any]] = None,
    api_key: Optional[str] = None,
    base_url: Optional[str] = None
)
```

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L25-L34)

The constructor initializes an agent with core parameters including system prompt, model specification, temperature settings, provider configuration, reasoning capability, authentication credentials, and optional custom endpoint base URL. The `reasoning` parameter enables control over how much the model "thinks" before responding, supporting effort levels of "high", "medium", or "low" for compatible reasoning models from OpenAI, Anthropic, and OpenRouter.

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L18-L42), [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L117-L136)

### Conversation State Management

The Agent maintains conversation histories through a dictionary structure keyed by conversation identifiers:

```python
self.chat_histories: Dict[str, list] = {}
```

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L43)

This design enables **parallel independent conversations** within a single agent instance, where `other_agent_id` serves as the conversation identifier. Each conversation history maintains a list of message dictionaries with standard OpenAI-compatible format including role and content fields.

### Agent Invocation Protocol

The `__call__` method implements the core interaction pattern:

```python
def __call__(self, message: str, other_agent_id: str) -> str:
```

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L44-L89)

The invocation follows this sequence:
1. Initialize conversation history if it doesn't exist, inserting the system prompt if provided
2. Append the user message to the conversation history
3. Determine effective provider (using base_url for custom endpoints)
4. Call `call_llm` with the full conversation history via the `additional_params` mechanism
5. Append the assistant's response to the conversation history
6. Return the response text

> [!TIP]
> The conversation history is passed to `call_llm` through the `additional_params` dictionary with the key "messages", which overrides the default single-message behavior and enables full context retention across turns. This is critical for maintaining validation feedback and iteration context.

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L44-L89), [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L174-L185)

## Multi-Agent Workflow Orchestration

CASSIA implements a **three-agent collaborative workflow** where specialized agents communicate through structured conversations managed by the Agent class. The workflow orchestrates final annotation, validation, and formatting phases with iterative refinement capabilities.

### Agent Roles and Responsibilities

| Agent | System Prompt Version | Primary Function | Conversation ID |
|-------|----------------------|------------------|-----------------|
| Final Annotation Agent | v1/v2 | Generate cell type annotations from marker data | "user" |
| Coupling Validator Agent | v0/v1/v2 | Validate annotations against biological context | "final_annotation" |
| Formatting Agent | tissue_blind/non_tissue_blind/failed | Convert validated annotations to structured JSON | "user" |

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L196-L341)

### Core Analysis Workflow

The `_run_analysis_logic` function implements the orchestration pattern:

```mermaid
flowchart TD
    A[Start Analysis] --> B[Construct Initial Prompt]
    B --> C{Validation Passed?}
    C -->|No, Iteration < 3| D[Run Final Annotation]
    D --> E[Run Coupling Validation]
    E --> F{VALIDATION PASSED?}
    F -->|Yes| G[Set Formatting System]
    F -->|No| C
    C -->|Yes or Max Iterations| H[Determine Formatting System]
    H --> I[Format Results]
    I --> J[Extract JSON]
    J --> K[Return Structured Output]
    
    D --> D1[conversation: 'user']
    D1 --> D2[Max 5 iterations<br/>until 'FINAL ANNOTATION COMPLETED']
    
    E --> E1[conversation: 'final_annotation']
    E1 --> E2[Marker list + Additional info]
    
    I --> I1[conversation: 'user']
    I1 --> I2[Last 2 annotation messages]
```

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L361-L425)

The workflow executes with these characteristics:
- Maximum of 3 validation attempts (outer iteration)
- Maximum of 5 annotation iterations per attempt (inner iteration)
- Conversation history accumulates across all agent interactions
- Formatting system adapts based on validation success and tissue context

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L361-L425)

### Final Annotation Agent

The `final_annotation` function manages conversation with the annotation agent:

```python
def final_annotation(agent, prompt, max_iterations=5):
```

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L122-L145)

This function implements a **completion-based protocol** where the agent iterates until it outputs the phrase "FINAL ANNOTATION COMPLETED" or reaches the maximum iteration limit. Each iteration passes the previous response back as the new prompt, creating a self-referential conversation that allows the agent to refine its output progressively.

### Coupling Validation Agent

The coupling validation agent operates as a **critical reviewer** in the workflow:

```python
def coupling_validation(agent, annotation_result, onboarding_data):
```

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L148-L190)

This function:
- Extracts marker list from onboarding data with robust handling of multiple formats
- Constructs a validation message including the annotation result, marker list, and additional context
- Uses conversation ID "final_annotation" to maintain validation-specific history
- Returns validation output that should contain "VALIDATION PASSED" for successful validation

The agent validates biological plausibility by cross-referencing the annotation against the provided marker genes and additional contextual information.

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L148-L190)

### Formatting Agent

The formatting agent provides the final **structured output transformation**:

```python
def format_results(agent, final_annotations):
```

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L189-L194)

This function:
- Concatenates the last two annotation messages from the final annotation conversation
- Passes the combined text to the formatting agent
- Returns raw text that should contain extractable JSON
- Uses conversation ID "user" for the formatting-specific conversation

The system prompt for the formatting agent dynamically adapts based on workflow outcome:
- `formatting_system_tissue_blind` - for successful annotations without tissue bias
- `formatting_system_non_tissue_blind` - for successful annotations with tissue context
- `formatting_system_failed` - for annotations that failed validation after maximum iterations

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L299-L341)

## Conversation History Tracking

The workflow maintains a **comprehensive conversation history** through accumulation:

```python
full_conversation_history = []
```

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L369)

The history accumulates tuples of `(agent_name, message)` from all interactions:
1. All messages from `final_annotation` (each as "Final Annotation Agent")
2. Each validation result from `coupling_validation` (as "Coupling Validator")
3. Final formatting result (as "Formatting Agent")

This complete history serves multiple purposes:
- Debugging and error analysis
- Report generation with conversation context
- Audit trails for annotation decisions
- Iteration tracking for quality assessment

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L361-L425)

## Integration with call_llm

The Agent class integrates seamlessly with the unified `call_llm` interface through the `additional_params` mechanism:

```python
result = call_llm(
    prompt=message,
    provider=effective_provider,
    model=self.model,
    temperature=self.temperature,
    system_prompt=self.system,
    reasoning=self.reasoning,
    api_key=self.api_key,
    additional_params={"messages": self.chat_histories[other_agent_id]}
)
```

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L64-L89), [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L174-L185)

The `call_llm` function handles conversation history through this parameter, overriding the default single-message behavior and passing the full message array directly to the provider's API. This enables:
- Multi-turn conversations with context retention
- System prompt injection at the appropriate position
- Consistent handling across all providers (OpenAI, Anthropic, OpenRouter, custom endpoints)

## Advanced Agent Modules

Beyond the core three-agent workflow, CASSIA provides specialized agent modules for advanced scenarios.

### Reference Agent

The Reference Agent implements a **two-step ReAct workflow** for intelligent context retrieval:

```python
class ReferenceAgent:
    def get_reference_for_markers(
        self,
        markers: List[str],
        tissue: Optional[str] = None,
        species: Optional[str] = None,
        depth: str = 'auto',
        max_content_length: Optional[int] = 8000,
        skip_llm: bool = False
    ) -> Dict:
```

Sources: [reference_agent.py](CASSIA_python/CASSIA/agents/reference_agent/reference_agent.py#L35-L88)

This agent:
- Uses LLM to assess annotation complexity and decide if reference documents are needed
- Selects specific references from a curated knowledge base
- Retrieves and formats reference content for prompt injection
- Supports "auto", "full", and "none" depth modes

### AnnotationBoost Agent

The AnnotationBoost module implements **iterative deep analysis** with conversation summarization:

```python
def iterative_marker_analysis(
    major_cluster_info: str,
    marker: Union[pd.DataFrame, Any],
    comma_separated_genes: str,
    annotation_history: str,
    num_iterations: int = 2,
    provider: str = "openrouter",
    model: Optional[str] = None,
    additional_task: Optional[str] = None,
    temperature: float = 0,
    search_strategy: str = "breadth",
    reasoning: Optional[str] = None
) -> Tuple[str, List[Dict[str, str]]]:
```

Sources: [annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py#L895-L908)

The module provides:
- Conversation history summarization to manage context length
- Breadth-first or depth-first search strategies
- Per-iteration and comprehensive HTML reporting
- Gene statistics extraction and visualization badges
- Support for additional analysis tasks (e.g., cancer detection)

## Configuration and Customization

### Provider Configuration

The Agent class supports multiple LLM providers through the `provider` parameter:

| Provider | Default Model | Reasoning Support | API Key Environment Variable |
|----------|---------------|-------------------|------------------------------|
| openai | gpt-4o | Yes (GPT-5 series, o-series) | OPENAI_API_KEY |
| anthropic | claude-3-5-sonnet-latest | Yes (Claude Opus 4.5) | ANTHROPIC_API_KEY |
| openrouter | google/gemini-2.5-flash | Yes (varies by model) | OPENROUTER_API_KEY |
| custom (base_url) | N/A | Depends on endpoint | CUSTOMIZED_API_KEY |

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L25-L34), [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L138-L146)

### Custom Endpoints

For local LLMs or custom OpenAI-compatible APIs:

```python
agent = Agent(
    system="Your system prompt",
    model="your-model-name",
    provider="http://localhost:11434/v1",  # Ollama example
    base_url="http://localhost:11434/v1",  # Required for custom endpoints
    api_key="optional-key"
)
```

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L33), [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L200-L250)

### Reasoning Configuration

For models supporting reasoning tokens:

```python
agent = Agent(
    system="Your system prompt",
    model="gpt-5-pro",
    reasoning={"effort": "high"}  # "high", "medium", or "low"
)
```

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L31), [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L117-L136)

## Error Handling and Validation

The Agent system integrates with CASSIA's validation infrastructure:

- **Authentication error tracking** across parallel workers enables fail-fast behavior
- **Formatted output validation** ensures JSON extraction succeeds before returning results
- **Retry mechanisms** in batch operations handle transient failures
- **API validation** before starting batch operations prevents wasted computation

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L448-L493), [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L207-L209)

## Next Steps

For comprehensive understanding of CASSIA's architecture:

- Explore [Multi-Agent System Architecture](6-multi-agent-system-architecture) for the broader system design
- Review [The Coupling Validator Pattern](7-the-coupling-validator-pattern) for validation workflow details
- Study [call_llm: Unified LLM Interface](14-call_llm-unified-llm-interface) for provider-specific implementation
- Configure providers with [Setting Up API Keys and Providers](4-setting-up-api-keys-and-providers)
- Optimize model selection with [Model Selection and Cost Optimization](24-model-selection-and-cost-optimization)

For advanced agent workflows:
- Dive into [AnnotationBoost: Iterative Deep Analysis](19-annotationboost-iterative-deep-analysis)
- Learn about [Reference Agent Integration](20-reference-agent-integration)
- Understand [Quality Scoring with Confidence Metrics](15-quality-scoring-with-confidence-metrics)


The `call_llm` function serves as the foundational abstraction layer for all LLM interactions in CASSIA, providing a unified interface that abstracts provider-specific complexities into a single, consistent API. This function is the communication backbone for the entire multi-agent system, enabling seamless switching between OpenAI, Anthropic, OpenRouter, and custom OpenAI-compatible endpoints without requiring changes to agent logic or workflow code.

By implementing provider-specific routing with common error handling and model resolution, `call_llm` eliminates the need for multiple vendor-specific SDK calls throughout the codebase. All agents in CASSIA's architecture ultimately depend on this function for LLM communication, making it a critical component for reliability, maintainability, and extensibility.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L86-L424), [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L18-L23)

## Architectural Design

The `call_llm` function employs a provider-branching architecture with common pre-processing and error handling layers. When called, it first resolves model names using the ModelSettings subsystem, prepares message payloads with optional system prompts, and then routes to provider-specific API implementations. Each provider branch handles unique API quirks (such as Anthropic's separate system parameter or OpenAI's max_completion_tokens for reasoning models), while a centralized error handler provides actionable troubleshooting guidance.

The architecture supports three critical advanced features: reasoning token configuration for models with extended thinking capabilities, conversation history management through the additional_params.messages field, and automatic localhost detection for local LLM deployments that bypass API key requirements. This design enables the Agent class to maintain stateful conversations while keeping the calling interface simple and provider-agnostic.

```mermaid
flowchart TD
    A[call_llm invocation] --> B[Model Resolution via resolve_model_name]
    B --> C{Provider Detection}
    C -->|openai| D[OpenAI Branch]
    C -->|anthropic| E[Anthropic Branch]
    C -->|openrouter| F[OpenRouter Branch]
    C -->|http/https| G[Custom/OpenAI-compatible Branch]
    
    D --> H{Reasoning Enabled?}
    H -->|Yes| I[Responses API with reasoning]
    H -->|No| J[Chat Completions API]
    
    E --> K{Reasoning Enabled?}
    K -->|Yes| L[Beta API with effort]
    K -->|No| M[Messages API]
    
    F --> N[HTTP POST to OpenRouter]
    G --> O[OpenAI Client with custom base_url]
    
    I --> P[Response Extraction]
    J --> P
    L --> P
    M --> P
    N --> P
    O --> P
    
    P --> Q[Error Handling via _handle_api_error]
    Q --> R[Return text response]
    
    subgraph Pre-Processing
        B --> B1[Check environment variables]
        B1 --> B2[Default model assignment]
        B2 --> B3[Message format preparation]
    end
    
    B3 -.-> C
```

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L86-L424), [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L443-L474)

## Provider Support Matrix

CASSIA's `call_llm` function supports four categories of LLM providers, each with unique capabilities and configuration requirements. The provider parameter determines which API client is instantiated and which response parsing logic is applied, while maintaining a consistent return type (string) across all implementations.

| Provider | Parameter Value | Default Model | Reasoning Support | API Client |
|----------|----------------|---------------|-------------------|------------|
| OpenAI | `"openai"` | `gpt-4o` | Yes (Responses API) | `openai.OpenAI` |
| Anthropic | `"anthropic"` | `claude-3-5-sonnet-latest` | Yes (beta API) | `anthropic.Anthropic` |
| OpenRouter | `"openrouter"` | `google/gemini-2.5-flash` | Yes (effort param) | `requests` |
| Custom/Local | Full URL | User-specified | Varies | `openai.OpenAI` with `base_url` |

### OpenAI Implementation

The OpenAI branch supports both standard Chat Completions API and the newer Responses API for models with reasoning capabilities. It automatically detects GPT-5 and o-series models (o1, o3, o4) and switches from `max_tokens` to `max_completion_tokens` as required by these models. When reasoning is specified, it converts standard message formats to the Responses API format, translating the "system" role to "developer" and using the `input` parameter instead of `messages`.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L145-L195)

### Anthropic Implementation

Anthropic's implementation uses the standard Messages API with special handling for system prompts (separate parameter rather than message role) and reasoning tokens through the beta API. When reasoning is enabled with an effort parameter, it calls `client.beta.messages.create` with the appropriate beta flag and output configuration. The response parsing extracts text content from the content blocks, handling both object and dictionary formats for robustness.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L260-L340)

### OpenRouter Implementation

OpenRouter uses direct HTTP requests to the `/api/v1/chat/completions` endpoint, providing flexibility for accessing models from multiple providers. This implementation automatically defaults reasoning to "medium" effort for GPT-5 series models if not explicitly set, following best practices for these reasoning-intensive models. It also handles the max_completion_tokens distinction for reasoning models similar to the OpenAI branch.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L342-L398)

### Custom and Local LLM Support

The custom provider branch accepts any HTTP/HTTPS URL as the provider parameter, treating it as an OpenAI-compatible endpoint. This enables support for local LLM deployments like Ollama (http://localhost:11434/v1) and LM Studio without requiring an API key. The implementation intelligently detects localhost URLs and bypasses API key validation for these endpoints, while remote custom URLs still require authentication via the `CUSTOMIZED_API_KEY` environment variable or explicit parameter.

> [!TIP]
> When using local LLMs, ensure your endpoint is fully OpenAI-compatible and supports the chat completions format. Common local LLM servers like Ollama, LM Studio, and vLLM provide this compatibility layer automatically.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L197-L260), [test_local_llm.py](Test/20_local_llm/test_local_llm.py#L78-L95)

## Function Signature and Parameters

```python
def call_llm(
    prompt: str,
    provider: str = "openai",
    model: str = None,
    api_key: Optional[str] = None,
    temperature: float = 0.7,
    max_tokens: int = 4096,
    system_prompt: Optional[str] = None,
    additional_params: Optional[Dict[str, Any]] = None,
    reasoning: Optional[Dict[str, Any]] = None
) -> str:
```

The function parameters provide comprehensive control over LLM interactions while maintaining sensible defaults for common use cases. The prompt parameter contains the user message, while provider and model determine which specific LLM instance is called. Temperature and max_tokens control generation behavior, with temperature defaulting to 0.7 for balanced creativity and precision. The system_prompt parameter enables context setting for models that support separate system instructions.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L86-L119)

### Advanced Parameters

The `additional_params` parameter serves as an extension point for provider-specific features and conversation management. One critical use case is passing a complete conversation history via the `messages` key, which overrides the single prompt behavior and enables multi-turn conversations:

```python
# Multi-turn conversation with history
conversation_history = [
    {"role": "system", "content": "You are a biology expert."},
    {"role": "user", "content": "What markers define T cells?"},
    {"role": "assistant", "content": "CD3, CD4, CD8, and TCR genes."},
    {"role": "user", "content": "And for B cells?"}
]

response = call_llm(
    prompt="",  # Ignored when messages provided
    provider="openai",
    model="gpt-4o",
    additional_params={"messages": conversation_history}
)
```

The `reasoning` parameter enables extended thinking capabilities for models that support it (OpenAI's GPT-5 series, Anthropic's Claude Opus 4.5, and compatible OpenRouter models). It accepts a dictionary with an "effort" key set to "high", "medium", or "low", controlling how much computational resources the model allocates to reasoning before generating a response.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L109-L119), [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L156-L173)

## Model Name Resolution

Before making API calls, `call_llm` integrates with the ModelSettings subsystem to resolve model names through a four-tier priority system: tier shortcuts, provider-specific aliases, global aliases, and pass-through for exact names. This enables users to reference models using intuitive shorthand (like "fast", "best", "gpt", or "claude") while the system automatically maps to specific model identifiers.

```python
from CASSIA import call_llm

# Using tier shortcuts
call_llm(prompt="...", model="fast", provider="openai")      # Resolves to gemini-2.5-flash
call_llm(prompt="...", model="balanced", provider="anthropic")  # Resolves to claude-sonnet-4-5
call_llm(prompt="...", model="best", provider="openai")      # Resolves to gpt-5.1

# Using fuzzy aliases
call_llm(prompt="...", model="gpt", provider="openai")       # Resolves to gpt-5.1
call_llm(prompt="...", model="claude", provider="anthropic") # Resolves to claude-sonnet-4.5

# Exact model names (no resolution)
call_llm(prompt="...", model="gpt-4o", provider="openai")    # Uses gpt-4o directly
```

The resolution happens automatically when a model parameter is provided, with warnings issued if resolution fails and the original name is used as a fallback. This system is configured through `model_settings.json` but includes comprehensive fallback settings that ensure functionality even without external configuration files.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L120-L138), [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L166-L236)

## Error Handling and Diagnostics

The `_handle_api_error` function provides actionable error messages for common API failures, translating cryptic error codes into specific troubleshooting guidance. This function catches authentication errors (401), rate limits (429), timeouts, model not found errors (404), quota issues, and context length exceeded errors, providing specific remediation steps for each.

```python
# Example error handling flow
try:
    response = call_llm(
        prompt="Analyze these markers...",
        model="nonexistent-model",
        provider="openai"
    )
except Exception as e:
    # Error handler automatically logs:
    # "Model 'nonexistent-model' not found for openai.
    #  Run CASSIA.print_available_models('openai') to see available models.
    #  Or try a common model like 'gpt-4o' or 'claude-sonnet-4-5'."
    pass
```

Error messages include suggestions for using `CASSIA.print_available_models()` to discover valid model names, checking API key configuration, reducing concurrent requests for rate limits, or adjusting context window parameters for input size issues. This guidance significantly reduces debugging time when encountering API problems.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L23-L84)

## Usage Examples

### Basic Single Prompt Call

```python
from CASSIA import call_llm

# Simple prompt with default model
response = call_llm(
    prompt="What are the key marker genes for CD4+ T cells?",
    provider="openai"
)
print(response)
```

### Advanced Configuration with Reasoning

```python
# High-effort reasoning for complex analysis
response = call_llm(
    prompt="Analyze the hierarchical relationships between these 20 cell types...",
    provider="openai",
    model="gpt-5.1",
    temperature=0.3,
    max_tokens=8192,
    system_prompt="You are an expert immunologist with deep knowledge of single-cell analysis.",
    reasoning={"effort": "high"}
)
```

### Local LLM Integration

```python
# Using local Ollama instance (no API key required)
response = call_llm(
    prompt="Summarize this cluster's marker profile...",
    provider="http://localhost:11434/v1",
    model="llama2:7b",
    temperature=0.5,
    max_tokens=2048
)
```

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L86-L424), [test_local_llm.py](Test/20_local_llm/test_local_llm.py#L97-L120)

## Integration with Agent System

The Agent class in `main_function_code.py` uses `call_llm` as its communication layer, demonstrating how the unified interface enables provider-agnostic agent implementation. Agents initialize with provider, model, and reasoning parameters, then delegate all LLM communication to `call_llm`, allowing the same agent logic to work with any supported provider.

```python
class Agent:
    def __init__(
        self,
        system: str = "",
        model: str = None,
        temperature: float = 0.7,
        provider: str = "openrouter",
        reasoning: Optional[Dict[str, Any]] = None,
        api_key: Optional[str] = None,
        base_url: Optional[str] = None
    ):
        # Initialize agent with LLM configuration
        # ...
    
    def __call__(self, message: str, other_agent_id: str) -> str:
        # Delegate to call_llm for actual communication
        return call_llm(
            prompt=message,
            provider=self.provider,
            model=self.model,
            temperature=self.temperature,
            system_prompt=self.system,
            api_key=self.api_key,
            additional_params={"messages": self.history}
        )
```

This design pattern ensures that adding new providers requires only modifications to `call_llm`, not changes to agent logic or workflow orchestration code. The reasoning parameter is passed through unchanged, enabling agents to leverage extended thinking capabilities when available.

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L18-L50), [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L44-L50)

## Next Steps

For comprehensive understanding of how `call_llm` integrates with CASSIA's architecture, explore the following related documentation:

- [Agent Class and Conversation Management](13-agent-class-and-conversation-management) - Learn how agents use `call_llm` for multi-turn conversations
- [Model Selection and Cost Optimization](24-model-selection-and-cost-optimization) - Understand model selection strategies and cost implications
- [Reasoning Token Configuration for Advanced Models](27-reasoning-token-configuration-for-advanced-models) - Deep dive into reasoning capabilities and effort parameter tuning
- [Custom OpenAI-Compatible API Providers](26-custom-openai-compatible-api-providers) - Configure and deploy custom LLM endpoints
- [Multi-Agent System Architecture](6-multi-agent-system-architecture) - See how `call_llm` fits into the broader agent orchestration system

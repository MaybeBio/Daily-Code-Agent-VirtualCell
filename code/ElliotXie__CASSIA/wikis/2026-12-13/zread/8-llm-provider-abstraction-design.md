

CASSIA implements a unified abstraction layer that standardizes interactions across multiple LLM providers, enabling seamless provider switching while maintaining consistent behavior across different API implementations. This design centralizes provider-specific logic, manages model configurations, and provides intelligent defaults that optimize cost and performance for single-cell annotation workflows.

## Core Abstraction Architecture

The abstraction layer centers around a single entry point `call_llm()` that normalizes API interactions across OpenAI, Anthropic, OpenRouter, and custom OpenAI-compatible endpoints. This function handles provider-specific nuances transparently, including different authentication mechanisms, API surface variations, message format requirements, and model-specific parameter handling.

The unified interface processes requests through a consistent five-stage pipeline: model name resolution → API key retrieval → message format normalization → provider-specific API invocation → response extraction. Each stage abstracts away provider differences, allowing higher-level CASSIA components to invoke LLMs without awareness of underlying provider specifics. When `call_llm()` receives a request, it first resolves the model name using the alias system, then selects the appropriate client based on the provider parameter, normalizes the message format to match the provider's requirements, handles reasoning token configuration for advanced models, and extracts the response text in a provider-agnostic manner. The implementation supports conversation history management through the `additional_params['messages']` parameter, enabling multi-turn dialogues essential for complex annotation tasks.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L86-L120)

```mermaid
flowchart TD
    A[call_llm Request] --> B{Provider Detection}
    B -->|openai| C[OpenAI Client]
    B -->|anthropic| D[Anthropic Client]
    B -->|openrouter| E[OpenRouter HTTP]
    B -->|http URL| F[Custom OpenAI-Compatible]
    
    C --> G[Model Name Resolution]
    D --> G
    E --> G
    F --> G
    
    G --> H[API Key Retrieval]
    H --> I[Message Format Normalization]
    I --> J[Reasoning Config]
    J --> K[API Invocation]
    K --> L[Response Extraction]
    
    subgraph Provider-Specific Logic
        C
        D
        E
        F
    end
    
    subgraph Cross-Provider Services
        G
        H
        I
        L
    end
```

## Provider-Specific Implementations

### OpenAI Integration

The OpenAI implementation demonstrates the abstraction layer's ability to handle model-specific API variations. Standard models use the Chat Completions API with the `max_tokens` parameter, while GPT-5 series and o-series models require `max_completion_tokens` instead. The implementation automatically detects these models by checking for "gpt-5", "gpt5", "o1", "o3", or "o4" in the model name string and adjusts the parameter accordingly. When reasoning configuration is specified, the function uses the Responses API with the `reasoning` parameter instead of the standard Chat Completions endpoint, enabling advanced reasoning capabilities in GPT-5 models.

The OpenAI client is instantiated with `openai.OpenAI(api_key=api_key)` and the API key is automatically retrieved from the `OPENAI_API_KEY` environment variable if not explicitly provided. Message handling supports conversation history through `additional_params`, with proper merging of system prompts into the message array. The response extraction retrieves `response.choices[0].message.content` for standard Chat Completions calls or `response.output_text` for Responses API calls.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L200-L220), [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L390-L410)

### Anthropic Integration

Anthropic's implementation highlights API-specific adaptations required by the abstraction layer. Unlike OpenAI, Anthropic separates system prompts from user messages using a dedicated `system` parameter rather than including them in the message array. The implementation filters out any "system" role messages from the history and assigns them to the system parameter instead. Anthropic's beta API for reasoning-enabled models (Claude Opus 4.5) uses a different endpoint structure with `betas=["effort-2025-11-24"]` and an `output_config` dictionary containing the `effort` parameter.

The Anthropic client is created with `anthropic.Anthropic(api_key=api_key)` and the API key is sourced from the `ANTHROPIC_API_KEY` environment variable. The message creation process constructs a dictionary with `model`, `max_tokens`, `temperature`, and `messages` keys, conditionally adding the `system` parameter and any additional parameters from `additional_params` while preventing model override. Response extraction handles both standard API returns and beta API responses by checking for `content` attributes and text content blocks.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L260-L320)

### OpenRouter Integration

OpenRouter implements a direct HTTP request pattern rather than using a dedicated SDK client, demonstrating the abstraction layer's flexibility. The implementation constructs POST requests to `https://openrouter.ai/api/v1/chat/completions` with authorization headers using the `OPENROUTER_API_KEY`. This approach provides maximum compatibility with OpenRouter's multi-provider routing capabilities. The implementation includes an intelligent auto-default feature for GPT-5 series models, automatically setting reasoning to "medium" effort if not explicitly specified, ensuring optimal performance without requiring manual configuration.

Message handling follows the same pattern as custom providers, with proper merging of conversation history from `additional_params`. The token parameter selection logic mirrors OpenAI's approach, using `max_completion_tokens` for reasoning models and `max_tokens` otherwise. Response extraction parses the JSON response and retrieves `choices[0]["message"]["content"]`, handling potential network errors with the centralized `_handle_api_error` function.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L360-L410)

### Custom OpenAI-Compatible Providers

The abstraction layer supports any HTTP-based OpenAI-compatible endpoint by detecting URLs in the provider parameter. This enables integration with local LLMs (e.g., Ollama running on localhost), self-hosted models, or commercial providers like DeepSeek. The implementation treats any provider string starting with "http" as a custom endpoint, creating an OpenAI client with the specified `base_url`. For localhost connections, the API key becomes optional, using "ollama" as a placeholder for local deployments that don't require authentication. For non-local endpoints, the implementation requires a `CUSTOMIZED_API_KEY` environment variable.

Message history handling prioritizes `additional_params['messages']` when available, ensuring conversation continuity across multi-turn interactions. The system prompt is intelligently merged only if not already present in the message history, preventing duplication. This flexible design enables seamless switching between different OpenAI-compatible implementations without code changes, supporting both development and production deployment scenarios.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L230-L260), [test_customized_provider.py](Test/14_customized_provider/test_customized_provider.py#L50-L80)

## Model Settings and Alias System

### Tier-Based Model Selection

CASSIA implements a tier-based model selection system that abstracts model complexity into three categories: "best" for maximum accuracy, "balanced" for optimal cost-performance ratio, and "fast" for quick iterations. These tiers map to provider-specific models through the `model_settings.json` configuration file, enabling consistent behavior across providers. For example, the "best" tier maps to `gpt-5.1` for OpenAI, `claude-opus-4-5` for Anthropic, and `anthropic/claude-sonnet-4.5` for OpenRouter, while "fast" maps to `gpt-5-mini`, `claude-haiku-4-5`, and `google/gemini-2.5-flash` respectively.

The tier system is particularly valuable for pipeline automation, where different stages can use different models based on their computational requirements. The `get_pipeline_defaults()` function returns a dictionary mapping pipeline stages (annotation, score, merge, annotationboost) to their default models, enabling automatic model selection based on the task complexity and cost considerations. This design allows users to optimize their workflows by selecting appropriate tiers without needing to know specific model names.

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L73-L110), [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L8-L20)

### Alias Resolution Mechanism

The alias system provides multiple resolution pathways, creating a flexible model name resolution hierarchy. When a model name is provided, the system checks provider-specific aliases first, allowing providers to define their own shorthand (e.g., "gpt" → "gpt-5.1" for OpenAI, "claude" → "claude-sonnet-4-5" for Anthropic). If no provider-specific match is found, the system checks global aliases that work across providers (e.g., "sonnet", "opus", "haiku"). If neither alias category matches, the system uses the model name directly, assuming it's an exact model specification.

The `resolve_model_name()` function implements this resolution logic with verbose output that informs users when alias resolution occurs, printing messages like "Note: Resolved 'gpt' to 'gpt-5.1' for openai" to provide transparency. This design enables users to use intuitive model names while maintaining the ability to specify exact model names when needed. The alias system includes extensive mappings for common variations, handling cases like "gpt4", "gpt-4", "4o", and "gpt4o" all resolving to the same target model.

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L138-L200), [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L22-L90)

> [!TIP]
> The alias resolution system is not a simple string replacement but a priority-based lookup that provides clear feedback when resolution occurs. This prevents silent mismatches while enabling convenient shorthand usage. Always check the console output to see which actual model is being used after resolution.

### Agent-Specific Defaults

The abstraction layer extends model configuration to agent-specific settings, enabling fine-grained control over different CASSIA agents. Each agent (annotation, scoring, merging, subclustering, subclustering_n, annotation_boost, uncertainty) can have different default models and temperatures optimized for their specific tasks. For example, the annotation agent typically uses a high-capability model with temperature=0 for deterministic outputs, while annotation_boost may use a slightly higher temperature (0.1) to encourage more exploratory analysis.

The `get_agent_default()` function retrieves these settings from the configuration, returning a dictionary with both model and temperature parameters. This design enables intelligent default selection throughout the CASSIA pipeline, with the annotation agent using `gpt-5.1` at temperature=0, the merging agent using `gpt-5-mini` at temperature=0 for cost efficiency, and the annotation_boost agent using the same model with temperature=0.1 to enable more nuanced reasoning. These defaults balance accuracy, cost, and performance for each agent's specific requirements.

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L337-L375), [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L95-L145)

## API Key Management and Validation

### Environment Variable Integration

API key management follows a consistent pattern across all providers, with automatic retrieval from environment variables when keys are not explicitly provided. The abstraction layer maps each provider to a specific environment variable: `OPENAI_API_KEY` for OpenAI, `ANTHROPIC_API_KEY` for Anthropic, `OPENROUTER_API_KEY` for OpenRouter, and `CUSTOMIZED_API_KEY` for custom providers. This design enables secure key management without requiring keys to be hardcoded in source code or configuration files.

When a call to `call_llm()` is made without an explicit API key, the implementation checks the corresponding environment variable and raises a descriptive error if not found. The error message includes guidance on how to set the key, such as "API key not provided and OPENAI_API_KEY not found in environment," enabling quick resolution of configuration issues. This approach integrates seamlessly with standard development practices and deployment pipelines.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L130-L145)

### Intelligent Validation Caching

The `api_validation.py` module implements a cost-effective API key validation system that minimizes redundant API calls through hash-based caching. Each unique API key is validated only once per session, with the hash of the key serving as the cache key. This thread-safe caching system prevents repeated validations during batch operations, reducing validation costs to approximately $0.000001 per test. The cache stores validation results including success status, timestamp, and the model used for validation, enabling comprehensive tracking of validation history.

Validation uses the cheapest available models for each provider to minimize costs: `gpt-5-nano` for OpenAI, `claude-3-haiku-20240307` for Anthropic, and `google/gemma-7b-it:free` for OpenRouter. The `validate_api_keys()` function accepts optional provider and API key parameters, enabling validation of specific providers or all configured providers simultaneously. The `force_revalidate` parameter bypasses the cache when needed, ensuring fresh validation results when troubleshooting authentication issues.

Sources: [api_validation.py](CASSIA_python/CASSIA/core/api_validation.py#L28-L50), [api_validation.py](CASSIA_python/CASSIA/core/api_validation.py#L115-L160)

### Error Classification and Actionable Messages

The validation system categorizes API errors into actionable categories with specific guidance for resolution. Authentication errors (401, unauthorized, invalid API key) prompt users to check and update their API keys. Rate limit errors (429, rate limit) advise waiting and retrying. Timeout errors suggest network troubleshooting. Quota and balance errors direct users to check account status. Model not found errors (404) indicate potential model availability issues or misconfiguration. This intelligent error classification transforms cryptic API errors into actionable steps, reducing troubleshooting time.

The error handling extends throughout the abstraction layer via the `_handle_api_error()` function, which logs detailed error information including provider, model, and error details. This function ensures consistent error reporting across all provider implementations, maintaining the abstraction layer's promise of provider-independent behavior even in error scenarios. The comprehensive error messages enable users to quickly identify and resolve issues without needing provider-specific knowledge.

Sources: [api_validation.py](CASSIA_python/CASSIA/core/api_validation.py#L160-L210), [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L23-L50)

## R Integration Layer

### Reticulate Bridge Architecture

The R implementation leverages the Python abstraction layer through reticulate, creating a seamless bridge between R and Python functionality. The `.get_py_model_settings()` function intelligently locates the Python CASSIA module by checking multiple locations: the package namespace, parent frames for interactive development, global environment, and direct import from the package's Python directory. This multi-stage discovery process ensures the integration works across different usage scenarios including package installation, development mode, and interactive sessions.

R functions wrap the Python abstraction layer with type conversion between Python and R data structures. For example, `resolve_model_name()` in R calls the Python function and converts the resulting Python tuple to an R list with named elements 'model' and 'provider'. This design enables R users to access all Python functionality without needing to understand Python data structures or directly interact with reticulate, maintaining R idioms while leveraging the Python implementation's capabilities.

Sources: [model_settings.R](CASSIA_R/R/model_settings.R#L1-L40), [annotator.R](CASSIA_R/R/annotator.R#L1-L30)

### Cross-Platform Model Configuration

The model settings JSON file serves as the single source of truth for both Python and R implementations, ensuring consistency across languages. Located at `CASSIA/data/model_settings.json` within the Python package, this file is version-controlled with the package and included in installations. The R implementation accesses this file through the Python module, avoiding duplication and ensuring that both languages always use identical model configurations. The `ModelSettings` class in Python implements a fallback mechanism that uses built-in configurations if the JSON file is not found, ensuring graceful degradation in development or edge cases.

This unified configuration approach enables updates to model settings to be distributed through package updates, automatically reaching all users regardless of their preferred programming language. The configuration includes tier mappings, aliases, pipeline defaults, and agent-specific settings, providing comprehensive control over model selection across the entire CASSIA system. The JSON structure is human-readable and easily editable for custom configurations, supporting both standard and specialized use cases.

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L42-L75), [README_model_settings.md](CASSIA_python/CASSIA/data/README_model_settings.md#L1-L20)

## Configuration and Customization

### Model Settings File Structure

The `model_settings.json` file provides comprehensive configuration through a hierarchical structure that organizes settings into logical sections. The root-level `providers` object maps provider names to tier configurations, enabling tier-based model selection. The `aliases` object contains two subsections: `provider_specific` aliases that work within a single provider context, and `global` aliases that work across all providers. The `pipeline_defaults` section maps pipeline stages to default models for each provider, and the `agent_defaults` section provides fine-grained model and temperature settings for individual agents.

This structure enables multiple customization strategies: users can modify tier mappings to change which models are considered "best", "balanced", or "fast" for each provider; they can add new aliases for frequently used models; they can adjust pipeline defaults to optimize specific workflows; and they can fine-tune agent defaults for specialized use cases. The configuration file is versioned with a version number and last_updated timestamp, enabling tracking of configuration changes across releases.

Sources: [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L1-L35)

### Custom Provider Implementation

The abstraction layer's design enables seamless integration of custom OpenAI-compatible API providers without requiring code modifications. Users simply provide the HTTP endpoint as the provider parameter and specify the appropriate model name. For local deployments like Ollama, no API key is required for localhost connections, with the implementation automatically detecting localhost URLs and providing a placeholder key. For remote custom providers, users set the `CUSTOMIZED_API_KEY` environment variable with their authentication credentials.

This flexibility extends to any provider that implements the OpenAI Chat Completions API format, including commercial providers (e.g., DeepSeek at `https://api.deepseek.com`), self-hosted deployments, and custom inference servers. The test suite includes comprehensive custom provider testing examples demonstrating how to configure and validate these integrations. The abstraction layer handles all provider-specific differences transparently, enabling users to switch providers by changing a single parameter.

Sources: [test_customized_provider.py](Test/14_customized_provider/test_customized_provider.py#L30-L70), [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L230-L260)

### Fallback Configuration System

The abstraction layer implements a robust fallback system that ensures functionality even when configuration files are unavailable. The `ModelSettings` class attempts to load settings from multiple file locations: the package data directory, the same directory as `model_settings.py`, parent directories for development, and the project root. If none of these locations contain a valid configuration file, the class falls back to built-in default settings defined in `_get_fallback_settings()` and `_get_fallback_aliases()` methods.

This fallback approach ensures that CASSIA remains functional in edge cases such as corrupted configuration files, missing files in development environments, or incomplete installations. The fallback settings include provider-tier mappings, comprehensive alias definitions, pipeline defaults, and agent-specific configurations, mirroring the structure of the JSON file. This design philosophy prioritizes robustness and usability, ensuring that users can always access core functionality regardless of configuration state.

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L65-L130)

## Advanced Features

### Reasoning Token Configuration

The abstraction layer supports reasoning token configuration for models with advanced reasoning capabilities, including OpenAI's GPT-5 series and Anthropic's Claude Opus 4.5. The `reasoning` parameter accepts a dictionary with an `effort` key set to "high", "medium", or "low", controlling the depth of reasoning before generating responses. For OpenAI, this uses the Responses API with the `reasoning` parameter, while Anthropic uses the beta API with `betas=["effort-2025-11-24"]` and `output_config={"effort": effort}`.

The implementation intelligently auto-defaults reasoning to "medium" for GPT-5 series models when not explicitly specified, ensuring users benefit from reasoning capabilities without requiring manual configuration. This feature is particularly valuable for complex annotation tasks requiring multi-step reasoning, such as identifying rare cell types or reconciling conflicting marker gene signals. The reasoning configuration is seamlessly integrated into the standard call_llm interface, requiring no special handling from higher-level CASSIA components.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L95-L120), [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L370-L390)

### Conversation History Management

The abstraction layer supports multi-turn conversations through intelligent conversation history management. The `additional_params['messages']` parameter enables passing complete conversation histories, with the implementation properly merging new prompts with existing history. Each provider implementation handles conversation history appropriately based on its API requirements, with OpenAI and OpenRouter accepting the full message array directly, and Anthropic requiring separation of system prompts into a dedicated parameter.

This conversation history support enables advanced agent patterns such as iterative refinement, self-correction, and multi-step reasoning. The `call_llm()` function ensures that system prompts are only added once, even when conversation history already contains system messages, preventing duplication and maintaining message sequence integrity. This design enables complex agent workflows to maintain context across multiple interactions, improving annotation quality for challenging cell types.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L145-L175)

> [!TIP]
> When using conversation history with Anthropic, always ensure system prompts are in the `system` parameter rather than in the messages array. The abstraction layer handles this automatically when you use the `system_prompt` parameter, but manual message construction requires attention to this provider-specific requirement.

### Thread-Safe Operation

The abstraction layer ensures thread-safe operation across all components, enabling concurrent execution in parallel batch processing scenarios. The API validation cache uses a threading lock (`_cache_lock`) to synchronize access to the validation cache, preventing race conditions when multiple threads attempt to validate the same API key simultaneously. The ModelSettings class uses a similar lock pattern for the global singleton instance initialization, ensuring that only one instance is created even when accessed from multiple threads.

This thread-safe design enables CASSIA to leverage parallel processing for batch annotation workflows, with multiple threads or processes simultaneously calling different providers or models without interference. The abstraction layer's stateless design (aside from caching) further supports concurrent operation, as each `call_llm()` invocation is independent and doesn't modify shared state beyond the validation cache, which is properly synchronized.

Sources: [api_validation.py](CASSIA_python/CASSIA/core/api_validation.py#L44-L55), [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L428-L440)

## Provider Comparison and Selection

| Feature | OpenAI | Anthropic | OpenRouter | Custom |
|---------|--------|-----------|------------|--------|
| API Model | SDK Client | SDK Client | HTTP Request | SDK Client (OpenAI-compatible) |
| Auth | OPENAI_API_KEY | ANTHROPIC_API_KEY | OPENROUTER_API_KEY | CUSTOMIZED_API_KEY |
| Reasoning | Responses API | Beta API | Auto-default for GPT-5 | Depends on implementation |
| System Prompt | Messages array | Dedicated parameter | Messages array | Depends on implementation |
| Token Parameter | max_tokens / max_completion_tokens | max_tokens | max_tokens / max_completion_tokens | Depends on implementation |
| Best Model | gpt-5.1 | claude-opus-4-5 | anthropic/claude-sonnet-4.5 | User-defined |
| Fast Model | gpt-5-mini | claude-haiku-4-5 | google/gemini-2.5-flash | User-defined |

This comparison highlights the trade-offs between different providers, enabling informed selection based on cost, performance, and feature requirements. The abstraction layer's unified interface masks these differences at the code level, allowing providers to be swapped by changing a single parameter while maintaining consistent behavior across the application.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L86-L200), [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L8-L20)

## Next Steps

Having understood the LLM Provider Abstraction Design, explore these related topics to deepen your knowledge of CASSIA's architecture:

- **[The Coupling Validator Pattern](7-the-coupling-validator-pattern)**: Learn how CASSIA uses LLMs for validation and quality control
- **[Grounding Strategies for Reducing Hallucinations](9-grounding-strategies-for-reducing-hallucinations)**: Understand how provider selection impacts annotation accuracy
- **[Model Selection and Cost Optimization](24-model-selection-and-cost-optimization)**: Get detailed guidance on choosing optimal models for different scenarios
- **[Custom OpenAI-Compatible API Providers](26-custom-openai-compatible-api-providers)**: Learn practical implementation details for custom integrations
- **[Reasoning Token Configuration for Advanced Models](27-reasoning-token-configuration-for-advanced-models)**: Explore advanced reasoning capabilities in depth
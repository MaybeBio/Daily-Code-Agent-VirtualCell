# Provider Integration

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [R/NAMESPACE](R/NAMESPACE)
- [R/R/compare_model_predictions.R](R/R/compare_model_predictions.R)
- [R/R/get_provider.R](R/R/get_provider.R)
- [python/mllmcelltype/providers/__init__.py](python/mllmcelltype/providers/__init__.py)
- [python/mllmcelltype/providers/anthropic.py](python/mllmcelltype/providers/anthropic.py)
- [python/mllmcelltype/providers/deepseek.py](python/mllmcelltype/providers/deepseek.py)
- [python/mllmcelltype/providers/gemini.py](python/mllmcelltype/providers/gemini.py)
- [python/mllmcelltype/providers/grok.py](python/mllmcelltype/providers/grok.py)
- [python/mllmcelltype/providers/minimax.py](python/mllmcelltype/providers/minimax.py)
- [python/mllmcelltype/providers/openai.py](python/mllmcelltype/providers/openai.py)
- [python/mllmcelltype/providers/qwen.py](python/mllmcelltype/providers/qwen.py)
- [python/mllmcelltype/providers/zhipu.py](python/mllmcelltype/providers/zhipu.py)

</details>



This page documents the Provider Integration system in mLLMCelltype, which enables the software to communicate with various Large Language Model (LLM) providers. The system handles provider selection, API authentication, request formatting, and response processing to deliver consistent cell type annotations regardless of which underlying LLM service is used.

For information about the consensus mechanism that utilizes these providers, see [Consensus Mechanism](#2.1).

## Overview

The Provider Integration system is a core component of mLLMCelltype that abstracts away the differences between various LLM APIs, providing a unified interface for the annotation functionality. It supports multiple commercial and open-source LLM providers, allowing users to leverage different models based on their needs, availability, and cost considerations.

```mermaid
flowchart TD
    User["User Requests\nCell Type Annotation"]
    
    subgraph CoreSystem["mLLMCelltype Core"]
        AnnotationFunction["annotate_cell_types (R)\nannotate_clusters (Python)"]
        GetProvider["get_provider()"]
        GetAPIKey["get_api_key()"]
        ProviderFunctions["Provider-Specific Functions"]
    end
    
    subgraph ProviderAPIs["LLM Provider APIs"]
        OpenAI["OpenAI API"]
        Anthropic["Anthropic API"]
        Google["Google Gemini API"]
        DeepSeek["DeepSeek API"]
        Qwen["Alibaba Qwen API"]
        Zhipu["Zhipu GLM API"]
        MiniMax["MiniMax API"]
        XAI["X.AI Grok API"]
        Stepfun["Stepfun API"]
        OpenRouter["OpenRouter API"]
    end
    
    User --> AnnotationFunction
    AnnotationFunction --> GetProvider
    AnnotationFunction --> GetAPIKey
    GetProvider --> ProviderFunctions
    GetAPIKey --> ProviderFunctions
    
    ProviderFunctions --> |"process_openai()"| OpenAI
    ProviderFunctions --> |"process_anthropic()"| Anthropic
    ProviderFunctions --> |"process_gemini()"| Google
    ProviderFunctions --> |"process_deepseek()"| DeepSeek
    ProviderFunctions --> |"process_qwen()"| Qwen
    ProviderFunctions --> |"process_zhipu()"| Zhipu
    ProviderFunctions --> |"process_minimax()"| MiniMax
    ProviderFunctions --> |"process_grok()"| XAI
    ProviderFunctions --> |"process_stepfun()"| Stepfun
    ProviderFunctions --> |"process_openrouter()"| OpenRouter
    
    OpenRouter --> OpenAI
    OpenRouter --> Anthropic
    OpenRouter --> Google
```

Sources:
- [R/R/get_provider.R:34-128]()
- [python/mllmcelltype/providers/__init__.py:1-26]()

## Provider Selection System

The Provider Integration system uses a model-to-provider mapping to determine which API should handle a request. This mapping is implemented in the `get_provider` function, which takes a model name as input and returns the appropriate provider name.

```mermaid
flowchart TD
    ModelName["Model Name\n(e.g., 'gpt-4o', 'claude-3-opus')"]
    
    subgraph GetProviderFlow["get_provider() Function"]
        CheckCustom["Check for Custom\nRegistered Models"]
        CheckBuiltin["Check Built-in\nProvider Lists"]
        ModelNotFound["Model Not Found\nSuggest Similar Models"]
    end
    
    subgraph ModelLists["Model-Provider Mappings"]
        OpenAIModels["OpenAI Models\n(gpt-4o, o1, etc.)"]
        AnthropicModels["Anthropic Models\n(claude-3-7-sonnet, etc.)"]
        GeminiModels["Google Models\n(gemini-2.5-pro, etc.)"]
        DeepSeekModels["DeepSeek Models"]
        QwenModels["Qwen Models"]
        StepfunModels["Stepfun Models"]
        ZhipuModels["Zhipu Models"]
        MinimaxModels["MiniMax Models"]
        GrokModels["Grok Models"]
        OpenRouterModels["OpenRouter Models\n(provider/model format)"]
    end
    
    ModelName --> GetProviderFlow
    CheckCustom --> |"Yes"| ReturnCustom["Return Custom\nProvider"]
    CheckCustom --> |"No"| CheckBuiltin
    CheckBuiltin --> |"Found"| ReturnProvider["Return Built-in\nProvider Name"]
    CheckBuiltin --> |"Not Found"| ModelNotFound
    ModelNotFound --> Error["Error with\nModel Suggestions"]
    
    CheckBuiltin --> ModelLists
    
    ReturnProvider --> |"'openai'"| ProcessOpenAI["process_openai()"]
    ReturnProvider --> |"'anthropic'"| ProcessAnthropic["process_anthropic()"]
    ReturnProvider --> |"'gemini'"| ProcessGemini["process_gemini()"]
    ReturnProvider --> |"'deepseek'"| ProcessDeepSeek["process_deepseek()"]
    ReturnProvider --> |"'qwen'"| ProcessQwen["process_qwen()"]
    ReturnProvider --> |"'stepfun'"| ProcessStepfun["process_stepfun()"]
    ReturnProvider --> |"'zhipu'"| ProcessZhipu["process_zhipu()"]
    ReturnProvider --> |"'minimax'"| ProcessMinimax["process_minimax()"]
    ReturnProvider --> |"'grok'"| ProcessGrok["process_grok()"]
    ReturnProvider --> |"'openrouter'"| ProcessOpenRouter["process_openrouter()"]
```

Sources:
- [R/R/get_provider.R:34-128]()

## Supported Providers and Models

mLLMCelltype supports a wide range of LLM providers and models. The system maintains lists of supported models for each provider, and can suggest similar models if a user requests an unsupported model.

| Provider | Sample Models | Description |
|----------|---------------|-------------|
| OpenAI | `gpt-4o`, `gpt-4o-mini`, `o1`, `o1-mini` | OpenAI's GPT models, including the latest o1 series |
| Anthropic | `claude-3-7-sonnet-20250219`, `claude-3-5-sonnet-latest`, `claude-3-opus` | Anthropic's Claude models with version mapping |
| Google | `gemini-2.5-pro`, `gemini-2.0-flash`, `gemini-1.5-pro` | Google's Gemini models |
| DeepSeek | `deepseek-chat`, `deepseek-reasoner` | DeepSeek language models |
| Qwen | `qwen-max-2025-01-25` | Alibaba's Qwen models |
| Stepfun | `step-2-mini`, `step-2-16k`, `step-1-8k` | Stepfun models |
| Zhipu | `glm-4-plus`, `glm-3-turbo` | Zhipu's GLM models |
| MiniMax | `minimax-text-01` | MiniMax models |
| X.AI | `grok-3`, `grok-3-mini` | X.AI's Grok models |
| OpenRouter | Various (`openai/gpt-4o`, `anthropic/claude-3-opus`, etc.) | Meta-provider that routes to other providers |

The system also supports custom model registration, allowing users to extend the provider integration with their own models.

Sources:
- [R/R/get_provider.R:34-128]()
- [R/R/compare_model_predictions.R:4-62]()

## Provider API Implementation

Each provider module follows a similar pattern, with specific adaptations for the provider's API requirements. These modules handle authentication, request formatting, response parsing, and error handling.

```mermaid
flowchart TD
    Input["Input:\nPrompt, Model, API Key"]
    
    subgraph ProviderModule["Provider Module (e.g., process_anthropic)"]
        Validate["Validate Inputs"]
        FormatRequest["Format Request for\nProvider API"]
        MakeRequest["Make API Request"]
        HandleResponse["Parse Response"]
        HandleError["Handle Errors\n& Retries"]
    end
    
    Output["Output:\nList of Cell Type Predictions"]
    
    Input --> ProviderModule
    Validate --> |"Valid"| FormatRequest
    Validate --> |"Invalid"| RaiseError["Raise Error"]
    FormatRequest --> MakeRequest
    MakeRequest --> |"Success"| HandleResponse
    MakeRequest --> |"Error"| HandleError
    HandleError --> |"Retry"| MakeRequest
    HandleError --> |"Max Retries\nExceeded"| FallbackOrError["Fallback or Error"]
    HandleResponse --> CleanResponse["Clean Response\n(strip commas, etc.)"]
    CleanResponse --> Output
    FallbackOrError --> Output
```

Common features across provider modules:

1. **Input Validation**: Check that required parameters (prompt, model, API key) are provided
2. **Model Name Mapping**: Map common model aliases to actual model identifiers
3. **Request Formatting**: Format the request according to the provider's API specifications
4. **Error Handling**: Implement retries for recoverable errors (e.g., rate limiting)
5. **Response Parsing**: Extract and clean the cell type predictions from the API response
6. **Logging**: Log request details, responses, and errors for debugging

Sources:
- [python/mllmcelltype/providers/anthropic.py:11-210]()
- [python/mllmcelltype/providers/openai.py:11-114]()
- [python/mllmcelltype/providers/gemini.py:11-68]()

### Example: Anthropic Provider Implementation

The Anthropic provider module demonstrates many common patterns used across providers, including model version mapping, fallback mechanisms, and robust error handling.

Key features:

- **Model Version Mapping**: Maps shorthand model names to their full versions (lines 32-54)
- **SDK and Direct API Fallback**: Attempts to use the Anthropic Python SDK first, then falls back to direct API calls if the SDK fails (lines 60-113)
- **Retry Logic**: Implements exponential backoff for rate limiting and transient errors (lines 143-205)
- **Response Validation**: Ensures the response has the expected number of lines for the input clusters (lines 85-98)

Sources:
- [python/mllmcelltype/providers/anthropic.py:11-210]()

## OpenRouter Integration

OpenRouter is a special provider that can route requests to various LLM services through a single API. It uses a `provider/model-name` format to specify which model to use.

```mermaid
flowchart TD
    OpenRouterRequest["OpenRouter Request\n(model: 'openai/gpt-4o')"]
    
    subgraph OpenRouterSystem["OpenRouter Integration"]
        ParseModelString["Parse Model String\n(Extract Provider & Model)"]
        FormatRequest["Format Request for\nOpenRouter API"]
        MakeRequest["Make API Request\nto OpenRouter"]
    end
    
    subgraph TargetProviders["Target Providers"]
        OpenAI["OpenAI API"]
        Anthropic["Anthropic API"]
        Meta["Meta API\n(Llama)"]
        Google["Google API"]
        Mistral["Mistral API"]
        Others["Other Providers"]
    end
    
    OpenRouterRequest --> OpenRouterSystem
    MakeRequest --> OpenRouterAPI["OpenRouter API"]
    OpenRouterAPI --> TargetProviders
    
    OpenRouterAPI --> |"Route to\nappropriate provider"| TargetProviders
    TargetProviders --> Response["Model Response"]
    Response --> ParseResponse["Parse Response\nBack to mLLMCelltype"]
```

OpenRouter supports models from various providers, including:
- OpenAI models (`openai/gpt-4o`, `openai/gpt-4o-mini`)
- Anthropic models (`anthropic/claude-3-7-sonnet-20250219`, `anthropic/claude-3-opus`)
- Meta models (`meta-llama/llama-3-70b-instruct`)
- Google models (`google/gemini-2.5-pro-preview-03-25`)
- Mistral models (`mistralai/mistral-large`)
- Other providers (`microsoft/mai-ds-r1`, `perplexity/sonar-small-chat`)

Sources:
- [R/R/get_provider.R:46-60]()
- [R/R/compare_model_predictions.R:19-27]()

## API Key Management

The system provides functions for retrieving API keys for different providers. API keys can be specified in two ways:

1. **By provider name**: `api_keys = list("openai" = "sk-...", "anthropic" = "sk-ant-...")`
2. **By model name**: `api_keys = list("gpt-4o" = "sk-...", "claude-3-opus" = "sk-ant-...")`

The system first tries to find the API key using the provider name. If not found, it then tries using the model name.

```mermaid
flowchart TD
    Model["Model Name"]
    APIKeys["API Keys List"]
    
    subgraph GetAPIKey["get_api_key() Function"]
        GetProvider["get_provider(model)"]
        LookupByProvider["Lookup Key by\nProvider Name"]
        LookupByModel["Lookup Key by\nModel Name"]
        CheckEnv["Check Environment\nVariables"]
    end
    
    Model --> GetAPIKey
    APIKeys --> GetAPIKey
    
    GetProvider --> |"Provider Name"| LookupByProvider
    LookupByProvider --> |"Found"| ReturnKey["Return API Key"]
    LookupByProvider --> |"Not Found"| LookupByModel
    LookupByModel --> |"Found"| ReturnKey
    LookupByModel --> |"Not Found"| CheckEnv
    CheckEnv --> |"Found"| ReturnKey
    CheckEnv --> |"Not Found"| ReturnNull["Return NULL"]
    
    ReturnKey --> ProviderFunction["Provider Function\n(process_openai, etc.)"]
```

The API key management system provides flexibility while maintaining security by allowing users to store keys in environment variables or pass them directly to functions.

Sources:
- [R/R/compare_model_predictions.R:27-40]()
- [R/R/compare_model_predictions.R:96-102]()

## Error Handling and Retries

All provider modules implement robust error handling and retry mechanisms to deal with common API issues:

1. **Rate Limiting**: If a provider returns a 429 (Too Many Requests) status, the system will wait and retry with exponential backoff
2. **Transient Errors**: Other temporary errors are also retried with backoff
3. **Permanent Errors**: After maximum retries, the system will either raise an error or return a fallback response
4. **Response Validation**: The system checks that responses have the expected number of lines and format

The typical retry pattern uses a maximum of 3 attempts with exponential backoff (2, 4, 8 seconds) between retries.

Example retry logic (simplified):

```python
max_retries = 3
retry_delay = 2

for attempt in range(max_retries):
    try:
        response = make_api_request()
        if response.status_code == 200:
            return process_response(response)
        
        # Handle rate limiting
        if response.status_code == 429 and attempt < max_retries - 1:
            wait_time = retry_delay * (2**attempt)
            time.sleep(wait_time)
            continue
            
        # Other errors
        response.raise_for_status()
            
    except Exception as e:
        if attempt < max_retries - 1:
            wait_time = retry_delay * (2**attempt)
            time.sleep(wait_time)
        else:
            # Final attempt failed
            raise or return fallback
```

Sources:
- [python/mllmcelltype/providers/anthropic.py:143-205]()
- [python/mllmcelltype/providers/minimax.py:79-149]()
- [python/mllmcelltype/providers/grok.py:45-89]()

## Adding a New Provider

To add support for a new LLM provider, you need to:

1. Create a new provider module in the `python/mllmcelltype/providers/` directory
2. Implement a `process_<provider>` function that follows the standard pattern
3. Update the provider lists in `get_provider.R`
4. Add the new provider to the imports in `__init__.py`

Each provider module should:
- Accept parameters: `prompt`, `model`, `api_key` (and any provider-specific parameters)
- Return a list of cell type predictions (one per cluster)
- Handle errors and implement appropriate retry logic
- Log key events and errors using the `write_log` function

Sources:
- [python/mllmcelltype/providers/__init__.py:15-26]()
- [python/mllmcelltype/providers/anthropic.py:11-210]()

## Multi-Provider Comparison

The `compare_model_predictions` function allows users to run the same annotation task through multiple providers and compare their results. This is useful for evaluating the reliability of different models and for building consensus annotations.

Key features:
- Run annotation using multiple models from different providers
- Standardize cell type names across different provider outputs
- Calculate consensus and agreement statistics
- Visualize results and model agreement

Sources:
- [R/R/compare_model_predictions.R:61-238]()

---

This page documents the Provider Integration system in mLLMCelltype, which forms a critical part of the architecture by enabling communication with various LLM services. The system's design provides flexibility, robustness, and extensibility, allowing users to leverage a wide range of language models for cell type annotation.

---
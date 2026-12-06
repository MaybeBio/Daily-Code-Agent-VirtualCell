# Model and Provider Support

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [R/NAMESPACE](R/NAMESPACE)
- [R/R/compare_model_predictions.R](R/R/compare_model_predictions.R)
- [R/R/get_provider.R](R/R/get_provider.R)
- [README.md](README.md)
- [README_CN.md](README_CN.md)
- [assets/mLLMCelltype_logo.png](assets/mLLMCelltype_logo.png)
- [images/mLLMCelltype_visualization.pdf](images/mLLMCelltype_visualization.pdf)
- [images/mLLMCelltype_visualization.png](images/mLLMCelltype_visualization.png)
- [python/mllmcelltype/providers/__init__.py](python/mllmcelltype/providers/__init__.py)
- [python/mllmcelltype/providers/grok.py](python/mllmcelltype/providers/grok.py)

</details>



This page documents all supported Large Language Model (LLM) providers and models in mLLMCelltype, including how to configure and use them in both R and Python implementations. For information about how these models participate in the consensus annotation process, see [Consensus Mechanism](#2.1).

## Provider Integration Architecture

mLLMCelltype abstracts the interaction with various LLM providers through a consistent interface, allowing users to easily switch between different models from various providers without changing their code.

```mermaid
graph TD
    subgraph "User Code"
        AnnotationFunctions["annotate_cell_types()/annotate_clusters()"]
        ConsensusFunction["interactive_consensus_annotation()"]
    end

    subgraph "Provider Management"
        GetProvider["get_provider()"]
        GetAPIKey["get_api_key()"]
    end

    subgraph "Provider-Specific Processing"
        ProcessOpenAI["process_openai()"]
        ProcessAnthropic["process_anthropic()"]
        ProcessGoogle["process_gemini()"]
        ProcessDeepSeek["process_deepseek()"]
        ProcessQwen["process_qwen()"]
        ProcessStepfun["process_stepfun()"]
        ProcessZhipu["process_zhipu()"]
        ProcessMinimax["process_minimax()"]
        ProcessGrok["process_grok()"]
        ProcessOpenRouter["process_openrouter()"]
    end

    subgraph "External LLM Services"
        OpenAI["OpenAI API"]
        Anthropic["Anthropic API"]
        Google["Google API"]
        DeepSeek["DeepSeek API"]
        Qwen["Qwen API"]
        Stepfun["Stepfun API"]
        Zhipu["Zhipu API"]
        Minimax["Minimax API"]
        Grok["X.AI Grok API"]
        OpenRouter["OpenRouter API"]
    end

    AnnotationFunctions --> GetProvider
    ConsensusFunction --> GetProvider
    AnnotationFunctions --> GetAPIKey
    ConsensusFunction --> GetAPIKey
    
    GetProvider --> ProcessOpenAI
    GetProvider --> ProcessAnthropic
    GetProvider --> ProcessGoogle
    GetProvider --> ProcessDeepSeek
    GetProvider --> ProcessQwen
    GetProvider --> ProcessStepfun
    GetProvider --> ProcessZhipu
    GetProvider --> ProcessMinimax
    GetProvider --> ProcessGrok
    GetProvider --> ProcessOpenRouter
    
    ProcessOpenAI --> OpenAI
    ProcessAnthropic --> Anthropic
    ProcessGoogle --> Google
    ProcessDeepSeek --> DeepSeek
    ProcessQwen --> Qwen
    ProcessStepfun --> Stepfun
    ProcessZhipu --> Zhipu
    ProcessMinimax --> Minimax
    ProcessGrok --> Grok
    ProcessOpenRouter --> OpenRouter
    
    OpenRouter -.-> OpenAI
    OpenRouter -.-> Anthropic
    OpenRouter -.-> Google
```

Sources: [R/R/get_provider.R:1-128](), [python/mllmcelltype/providers/__init__.py:1-27](), [python/mllmcelltype/providers/grok.py:1-90]()

## Supported Models and Providers

mLLMCelltype supports a wide range of LLM providers and models. The following table lists all supported providers and their models:

| Provider | Supported Models | API Key Variable | Notes |
|----------|------------------|------------------|-------|
| OpenAI | gpt-4o, gpt-4o-mini, gpt-4.1, gpt-4.1-mini, gpt-4.1-nano, gpt-4-turbo, gpt-3.5-turbo, o1, o1-mini, o1-preview, o1-pro | OPENAI_API_KEY | Most widely tested models |
| Anthropic | claude-3-7-sonnet-20250219, claude-3-5-sonnet-latest, claude-3-5-haiku-latest, claude-3-opus | ANTHROPIC_API_KEY | High-quality reasoning |
| Google | gemini-2.5-pro, gemini-2.0-flash, gemini-2.0-flash-exp, gemini-1.5-pro, gemini-1.5-flash | GEMINI_API_KEY | Good performance-to-cost ratio |
| DeepSeek | deepseek-chat, deepseek-reasoner | DEEPSEEK_API_KEY | Accessible in China |
| Alibaba | qwen-max-2025-01-25 | QWEN_API_KEY | Accessible in China |
| Stepfun | step-2-mini, step-2-16k, step-1-8k | STEPFUN_API_KEY | Accessible in China |
| Zhipu | glm-4-plus, glm-3-turbo | ZHIPU_API_KEY | Accessible in China |
| MiniMax | minimax-text-01 | MINIMAX_API_KEY | Accessible in China |
| X.AI | grok-3, grok-3-latest, grok-3-fast, grok-3-fast-latest, grok-3-mini, grok-3-mini-latest, grok-3-mini-fast, grok-3-mini-fast-latest | GROK_API_KEY | Added in v1.1.3 |
| OpenRouter | Various models from multiple providers using format: 'provider/model-name' (e.g., 'openai/gpt-4o', 'anthropic/claude-3-opus') | OPENROUTER_API_KEY | Unified access to multiple providers |

Sources: [README.md:80-92](), [R/R/get_provider.R:12-31]()

## Provider Determination System

The provider determination system maps model names to their corresponding providers using the `get_provider()` function. This function is central to how mLLMCelltype routes requests to the appropriate LLM service.

```mermaid
flowchart TD
    Start["Model Name Input"] --> CustomCheck{"Check Custom Models Registry"}
    CustomCheck -- "Found" --> ReturnCustom["Return Custom Provider"]
    CustomCheck -- "Not Found" --> BuiltInCheck{"Check Built-in Provider Lists"}
    
    subgraph "Built-in Provider Lists"
        OpenAIList["OpenAI Models"]
        AnthropicList["Anthropic Models"]
        GoogleList["Google Models"]
        DeepSeekList["DeepSeek Models"]
        QwenList["Qwen Models"]
        StepfunList["Stepfun Models"]
        ZhipuList["Zhipu Models"]
        MinimaxList["Minimax Models"]
        GrokList["X.AI Grok Models"]
        OpenRouterList["OpenRouter Models"]
    end
    
    BuiltInCheck --> OpenAIList
    BuiltInCheck --> AnthropicList
    BuiltInCheck --> GoogleList
    BuiltInCheck --> DeepSeekList
    BuiltInCheck --> QwenList
    BuiltInCheck --> StepfunList
    BuiltInCheck --> ZhipuList
    BuiltInCheck --> MinimaxList
    BuiltInCheck --> GrokList
    BuiltInCheck --> OpenRouterList
    
    OpenAIList -- "Found" --> ReturnOpenAI["Return 'openai'"]
    AnthropicList -- "Found" --> ReturnAnthropic["Return 'anthropic'"]
    GoogleList -- "Found" --> ReturnGoogle["Return 'gemini'"]
    DeepSeekList -- "Found" --> ReturnDeepSeek["Return 'deepseek'"]
    QwenList -- "Found" --> ReturnQwen["Return 'qwen'"]
    StepfunList -- "Found" --> ReturnStepfun["Return 'stepfun'"]
    ZhipuList -- "Found" --> ReturnZhipu["Return 'zhipu'"]
    MinimaxList -- "Found" --> ReturnMinimax["Return 'minimax'"]
    GrokList -- "Found" --> ReturnGrok["Return 'grok'"]
    OpenRouterList -- "Found" --> ReturnOpenRouter["Return 'openrouter'"]
    
    BuiltInCheck -- "Not Found" --> SuggestSimilar["Find Similar Models"]
    SuggestSimilar --> Error["Raise Error with Suggestions"]
```

The `get_provider()` function is implemented in both R and Python and follows these steps:

1. First checks if the model name is registered as a custom model 
2. Then checks if the model name matches any of the built-in provider lists
3. If no match is found, it suggests similar models based on string similarity
4. Finally, it raises an error with suggestions if the model is not supported

Sources: [R/R/get_provider.R:33-128]()

## API Key Management

mLLMCelltype provides multiple ways to manage API keys for different providers. The system tries to retrieve API keys in the following order:

```mermaid
flowchart TD
    Start["API Key Request"] --> DirectKey{"Direct API Key\nProvided?"}
    DirectKey -- "Yes" --> UseDirectKey["Use Direct API Key"]
    DirectKey -- "No" --> NamedList{"Named List\nProvided?"}
    
    NamedList -- "Yes" --> CheckProviderInList{"Provider Name\nin List?"}
    NamedList -- "No" --> EnvVar["Check Environment\nVariables"]
    
    CheckProviderInList -- "Yes" --> UseProviderKey["Use Provider Key\nfrom List"]
    CheckProviderInList -- "No" --> CheckModelInList{"Model Name\nin List?"}
    
    CheckModelInList -- "Yes" --> UseModelKey["Use Model Key\nfrom List"]
    CheckModelInList -- "No" --> EnvVar
    
    EnvVar -- "Found" --> UseEnvVar["Use Environment\nVariable"]
    EnvVar -- "Not Found" --> Error["Error: API Key\nNot Found"]
    
    UseDirectKey --> Success["Return API Key"]
    UseProviderKey --> Success
    UseModelKey --> Success
    UseEnvVar --> Success
```

### API Key Configuration Options

1. **Direct Provision**: Directly pass the API key to `annotate_cell_types()` or `interactive_consensus_annotation()`
   ```r
   # R example
   annotate_cell_types(..., api_key = "your-api-key")
   ```
   ```python
   # Python example
   annotate_clusters(..., api_key = "your-api-key")
   ```

2. **Named List** (R) or **Dictionary** (Python): Provide a named list/dict of API keys
   ```r
   # R example
   api_keys <- list(
     openai = "your-openai-key",
     anthropic = "your-anthropic-key"
   )
   interactive_consensus_annotation(..., api_keys = api_keys)
   ```
   ```python
   # Python example
   api_keys = {
     "openai": "your-openai-key",
     "anthropic": "your-anthropic-key"
   }
   interactive_consensus_annotation(..., api_keys = api_keys)
   ```

3. **Environment Variables**: Set environment variables before running your code
   ```r
   # R example
   Sys.setenv(OPENAI_API_KEY = "your-openai-key")
   Sys.setenv(ANTHROPIC_API_KEY = "your-anthropic-key")
   ```
   ```python
   # Python example
   import os
   os.environ["OPENAI_API_KEY"] = "your-openai-key"
   os.environ["ANTHROPIC_API_KEY"] = "your-anthropic-key"
   ```

Sources: [README.md:105-117](), [README.md:146-157](), [README.md:250-264]()

## Provider-Specific Processing

Each provider has a dedicated processing function that handles the specific requirements of that provider's API. These functions follow a common pattern but accommodate provider-specific details.

The example below shows the general structure of a provider processing function, using the Grok implementation as a reference:

```mermaid
flowchart TD
    Start["Input: prompt, model, api_key"] --> ValidateKey["Validate API Key"]
    ValidateKey -- "Valid" --> PrepareRequest["Prepare API Request"]
    ValidateKey -- "Invalid" --> Error["Raise Error: Invalid API Key"]
    
    PrepareRequest --> FormatBody["Format Request Body"]
    FormatBody --> SetHeaders["Set Headers with API Key"]
    
    SetHeaders --> RetryLoop["Retry Loop (max attempts)"]
    RetryLoop --> SendRequest["Send API Request"]
    
    SendRequest -- "HTTP 200 (Success)" --> ParseResponse["Parse Response"]
    SendRequest -- "HTTP 429 (Rate Limited)" --> ExponentialBackoff["Exponential Backoff"]
    SendRequest -- "Other Error" --> HandleError["Handle Error"]
    
    ExponentialBackoff --> RetryLoop
    HandleError -- "Retries Left" --> RetryLoop
    HandleError -- "Max Retries" --> FinalError["Raise Final Error"]
    
    ParseResponse --> ProcessLines["Process Response Lines"]
    ProcessLines --> CleanOutput["Clean Output Format"]
    CleanOutput --> ReturnResults["Return Results"]
```

Each provider's processing function implements:

1. API key validation
2. Request preparation with provider-specific parameters
3. Error handling with backoff and retry logic
4. Response parsing according to the provider's output format
5. Logging of API interactions for debugging

Sources: [python/mllmcelltype/providers/grok.py:11-89]()

## OpenRouter Integration

OpenRouter provides a unified interface to access multiple LLM providers through a single API key. mLLMCelltype supports OpenRouter with a special format for model names: `'provider/model-name'`.

```mermaid
flowchart LR
    User["User Code"] --> OpenRouterProcessor["process_openrouter()"]
    
    OpenRouterProcessor --> OpenRouterAPI["OpenRouter API"]
    
    OpenRouterAPI --> OpenAI["OpenAI API"]
    OpenRouterAPI --> Anthropic["Anthropic API"]
    OpenRouterAPI --> Google["Google API"]
    OpenRouterAPI --> Meta["Meta API"]
    OpenRouterAPI --> Mistral["Mistral API"]
    OpenRouterAPI --> Others["Other Providers"]
```

To use OpenRouter:

1. Get an API key from [OpenRouter](https://openrouter.ai/keys)
2. Specify models in the format `'provider/model-name'`
3. Provide your OpenRouter API key

```r
# R example
models <- c(
  "openai/gpt-4o",
  "anthropic/claude-3-opus",
  "meta-llama/llama-3-70b-instruct"
)

results <- interactive_consensus_annotation(
  input = marker_genes,
  tissue_name = "human PBMC",
  models = models,
  api_keys = list(openrouter = "your-openrouter-key")
)
```

```python
# Python example
models = [
  "openai/gpt-4o",
  "anthropic/claude-3-opus",
  "meta-llama/llama-3-70b-instruct"
]

results = interactive_consensus_annotation(
  marker_genes=marker_genes,
  species="human",
  tissue="PBMC",
  models=models,
  api_keys={"openrouter": "your-openrouter-key"}
)
```

Sources: [README.md:90-92](), [README.md:146-187]()

## Model Selection Recommendations

When selecting models for your analysis, consider the following factors:

1. **Performance**: Models like GPT-4o, Claude-3.7-Sonnet, and Gemini-2.0-Pro generally provide the highest quality annotations.

2. **Cost**: Larger models cost more. Consider using a mix of large and smaller models:
   - High-end: GPT-4o, Claude-3-Opus
   - Mid-range: Claude-3.5-Sonnet, Gemini-1.5-Pro
   - Cost-effective: Gemini-2.0-Flash, Qwen-Max

3. **Speed**: Smaller models like Claude-3.5-Haiku and Gemini-2.0-Flash are faster.

4. **Regional Availability**: Some models are more accessible in certain regions:
   - China-accessible: DeepSeek, Qwen, Zhipu, MiniMax, Stepfun
   - Global: OpenAI, Anthropic, Google

5. **Diversity**: For consensus annotation, include models from different providers to maximize diversity of reasoning approaches.

Recommended consensus model combinations:

| Resource Constraint | Recommended Model Combination |
|---------------------|-------------------------------|
| No constraints | `c("gpt-4o", "claude-3-7-sonnet-20250219", "gemini-2.0-pro", "qwen-max-2025-01-25")` |
| Balanced | `c("gpt-4o", "claude-3-5-sonnet-latest", "gemini-2.0-flash")` |
| Cost-optimized | `c("claude-3-5-haiku-latest", "gemini-2.0-flash", "deepseek-chat")` |
| China region | `c("deepseek-chat", "qwen-max-2025-01-25", "glm-4-plus")` |

For single-model analysis, Claude-3.7-Sonnet, GPT-4o, and Gemini-2.0-Pro generally provide the best individual results.

Sources: [README.md:261-267](), [README_CN.md:98-187]()

## Regional Considerations

Users in certain regions (particularly China) may face access restrictions to some LLM providers. mLLMCelltype provides several solutions:

### Directly Accessible Models in China

The following models can be accessed directly within China without special network configuration:

- **DeepSeek**: DeepSeek-V3, DeepSeek-R1
- **Alibaba Qwen**: Qwen2.5-Max
- **Zhipu AI**: GLM-4-Plus, GLM-3-Turbo
- **MiniMax**: MiniMax-Text-01
- **Stepfun**: Step-2-16K, Step-2-Mini, Step-1-8K

### Models Requiring Network Configuration

These models may require special network configuration in China:

- **OpenAI**: GPT-4o, GPT-4.1
- **Anthropic**: Claude-3.7-Sonnet, Claude-3.5-Haiku
- **Google**: Gemini-2.0-Pro, Gemini-1.5-Flash
- **X.AI**: Grok-3, Grok-3-Mini

### Recommended Solutions

1. **Use directly accessible models**:
   ```python
   models = ["deepseek-chat", "qwen-max-2025-01-25", "glm-4-plus"]
   ```

2. **Use OpenRouter as a unified access point**:
   ```python
   models = [
     "openai/gpt-4o",            # Access OpenAI through OpenRouter
     "anthropic/claude-3-opus",  # Access Anthropic through OpenRouter
     "deepseek/deepseek-chat"    # Access DeepSeek through OpenRouter
   ]
   ```

3. **Use Azure OpenAI services**:
   ```python
   # Set Azure OpenAI credentials
   os.environ["AZURE_OPENAI_API_KEY"] = "your-azure-openai-key"
   os.environ["AZURE_OPENAI_ENDPOINT"] = "https://your-resource.openai.azure.com/"
   
   # Use Azure-specific model prefix
   results = annotate_clusters(
     marker_genes=marker_genes,
     species="human",
     tissue="blood",
     model="azure-gpt-4o"  # Note the 'azure-' prefix
   )
   ```

4. **Network Proxy Configuration**:
   ```python
   # Set HTTP proxy environment variables
   import os
   os.environ["HTTP_PROXY"] = "http://proxy-server:port"
   os.environ["HTTPS_PROXY"] = "http://proxy-server:port"
   ```

Sources: [README_CN.md:74-96](), [README_CN.md:98-191](), [README_CN.md:192-238](), [README_CN.md:239-304]()

## Comparing Different Models

mLLMCelltype provides a `compare_model_predictions()` function in R that allows you to directly compare annotations from multiple models:

```r
# Define models to test
models_to_test <- c(
  "claude-3-7-sonnet-20250219",  # Anthropic
  "gpt-4o",                      # OpenAI
  "gemini-1.5-pro",              # Google
  "qwen-max-2025-01-25"          # Alibaba
)

# API keys for different providers
api_keys <- list(
  anthropic = "your-anthropic-key",
  openai = "your-openai-key",
  gemini = "your-gemini-key",
  qwen = "your-qwen-key"
)

# Compare models
results <- compare_model_predictions(
  input = pbmc_markers,
  tissue_name = "human PBMC",
  models = models_to_test,
  api_keys = api_keys
)
```

The function returns:
- Individual predictions from each model
- Standardized cell type names to ensure consistency
- Comparison matrix showing agreement between models
- Consensus predictions and uncertainty metrics
- Summary statistics on model agreement

This is useful for:
- Evaluating which models perform best for your data
- Understanding uncertainty in cell type annotations
- Selecting optimal models for consensus annotation

Sources: [R/R/compare_model_predictions.R:1-238](), [R/R/compare_model_predictions.R:240-362]()

## Future Enhancements

The mLLMCelltype team is actively working on improving model support with upcoming features:

1. **Custom base_url support**: This will allow users to connect to alternative API endpoints, particularly useful for users in China.

2. **Expanded model support**: New models are regularly added as they become available from providers.

3. **Improved regional accessibility**: Additional configurations to improve accessibility in regions with network restrictions.

4. **Enhanced error handling**: More robust retry and fallback strategies for API failures.

Sources: [README_CN.md:242-276]()
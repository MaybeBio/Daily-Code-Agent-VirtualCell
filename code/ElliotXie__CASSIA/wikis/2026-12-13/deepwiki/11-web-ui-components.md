# Web UI Components

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/layout.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/layout.tsx)
- [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx](docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx)
- [docs/cassia_javascript/cassia-web/app/agents/merging/page.tsx](docs/cassia_javascript/cassia-web/app/agents/merging/page.tsx)
- [docs/cassia_javascript/cassia-web/app/agents/scoring/page.tsx](docs/cassia_javascript/cassia-web/app/agents/scoring/page.tsx)
- [docs/cassia_javascript/cassia-web/app/batch/page.tsx](docs/cassia_javascript/cassia-web/app/batch/page.tsx)
- [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx](docs/cassia_javascript/cassia-web/app/pipeline/page.tsx)
- [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx](docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx)
- [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx](docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx)
- [docs/cassia_javascript/cassia-web/components/auth/AuthProvider.tsx](docs/cassia_javascript/cassia-web/components/auth/AuthProvider.tsx)
- [docs/cassia_javascript/cassia-web/components/dashboard/UserDashboard.tsx](docs/cassia_javascript/cassia-web/components/dashboard/UserDashboard.tsx)
- [docs/cassia_javascript/cassia-web/lib/supabase/types.ts](docs/cassia_javascript/cassia-web/lib/supabase/types.ts)
- [docs/cassia_javascript/cassia-web/lib/utils/storage-cleanup.ts](docs/cassia_javascript/cassia-web/lib/utils/storage-cleanup.ts)
- [docs/cassia_javascript/cassia-web/package.json](docs/cassia_javascript/cassia-web/package.json)
- [docs/cassia_javascript/cassia-web/pnpm-lock.yaml](docs/cassia_javascript/cassia-web/pnpm-lock.yaml)

</details>



This document describes the reusable React components that make up the CASSIA web application user interface. These components provide consistent functionality across different pages including the Pipeline, Batch Processing, and individual Agent pages.

For information about the overall web application architecture and Next.js structure, see [Web Application Architecture](#6.1). For user-facing workflows and how to use the web interface, see [Web User Workflows](#6.3).

## Component Architecture

The CASSIA web application is built with a modular component architecture where reusable UI components integrate with Zustand stores for state management. Components are designed to be composable and can be used across multiple pages while maintaining consistent behavior.

```mermaid
graph TB
    subgraph "Page Level"
        Pipeline["app/pipeline/page.tsx"]
        Batch["app/batch/page.tsx"]
        AnnotationBoost["app/agents/annotation-boost/page.tsx"]
        Scoring["app/agents/scoring/page.tsx"]
        Merging["app/agents/merging/page.tsx"]
    end
    
    subgraph "Shared Components"
        ApiKeyInput["components/ApiKeyInput.tsx<br/>Provider & key management"]
        AgentModelSelector["components/AgentModelSelector.tsx<br/>Model selection & presets"]
        FileUpload["components/FileUpload.tsx<br/>CSV/file upload"]
        ProgressTracker["components/ProgressTracker.tsx<br/>Progress display"]
        ResultsViewer["components/ResultsViewer.tsx<br/>Results display"]
        ErrorBoundary["components/ErrorBoundary.tsx<br/>Error handling"]
    end
    
    subgraph "Authentication Components"
        AuthProvider["components/auth/AuthProvider.tsx<br/>Auth initialization"]
        UserDashboard["components/dashboard/UserDashboard.tsx<br/>User profile & keys"]
        ApiKeyManager["components/dashboard/ApiKeyManager.tsx<br/>Stored key management"]
    end
    
    subgraph "State Management"
        useApiKeyStore["lib/stores/api-key-store.ts<br/>API keys & provider config"]
        useConfigStore["lib/stores/config-store.ts<br/>Analysis configuration"]
        useAnalysisStore["lib/stores/analysis-store.ts<br/>Analysis state & results"]
        useAuthStore["lib/stores/auth-store.ts<br/>User authentication"]
    end
    
    Pipeline --> ApiKeyInput
    Pipeline --> FileUpload
    Pipeline --> ProgressTracker
    Pipeline --> ResultsViewer
    
    Batch --> ApiKeyInput
    Batch --> FileUpload
    Batch --> AgentModelSelector
    
    AnnotationBoost --> AgentModelSelector
    AnnotationBoost --> ProgressTracker
    
    Scoring --> AgentModelSelector
    Merging --> AgentModelSelector
    
    ApiKeyInput --> useApiKeyStore
    ApiKeyInput --> useAuthStore
    AgentModelSelector --> useApiKeyStore
    FileUpload --> useAnalysisStore
    ProgressTracker --> useAnalysisStore
    ResultsViewer --> useAnalysisStore
    
    AuthProvider --> useAuthStore
    UserDashboard --> useAuthStore
    ApiKeyManager --> useApiKeyStore
```

**Sources:** [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:1-567](), [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:1-424](), [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:1-484](), [docs/cassia_javascript/cassia-web/app/batch/page.tsx:1-562]()

## ApiKeyInput Component

The `ApiKeyInput` component provides comprehensive API key management with support for multiple providers, validation, and secure storage integration.

### Component Structure

| Feature | Implementation | Location |
|---------|---------------|----------|
| Provider Selection | Button grid with 4 providers | [ApiKeyInput.tsx:310-329]() |
| Custom Provider Presets | Dropdown with 7 preset configurations | [ApiKeyInput.tsx:332-406]() |
| Key Input | Password field with show/hide toggle | [ApiKeyInput.tsx:485-516]() |
| Validation | Format checking and API testing | [ApiKeyInput.tsx:199-230]() |
| Storage Integration | Load from Supabase, save to localStorage | [ApiKeyInput.tsx:232-254]() |

### Provider Configuration

The component supports four main provider types defined in the `PROVIDERS` constant:

```mermaid
graph LR
    ApiKeyInput["ApiKeyInput Component"]
    
    subgraph "Provider Types"
        OpenRouter["openrouter<br/>Multi-model gateway"]
        OpenAI["openai<br/>Direct API"]
        Anthropic["anthropic<br/>Direct API"]
        Custom["custom<br/>OpenAI-compatible"]
    end
    
    subgraph "Custom Presets"
        DeepSeek["deepseek<br/>api.deepseek.com"]
        Qwen["qwen<br/>dashscope-intl.aliyuncs.com"]
        Kimi["kimi<br/>api.moonshot.cn"]
        SiliconFlow["siliconflow<br/>api.siliconflow.cn"]
        MiniMax["minimax<br/>api.minimax.io"]
        ZhipuAI["zhipuai<br/>open.bigmodel.cn"]
        Manual["manual<br/>User-defined URL"]
    end
    
    ApiKeyInput --> OpenRouter
    ApiKeyInput --> OpenAI
    ApiKeyInput --> Anthropic
    ApiKeyInput --> Custom
    
    Custom --> DeepSeek
    Custom --> Qwen
    Custom --> Kimi
    Custom --> SiliconFlow
    Custom --> MiniMax
    Custom --> ZhipuAI
    Custom --> Manual
```

**Provider Configuration Details:**

The `CUSTOM_PROVIDER_PRESETS` object defines preset configurations for popular Chinese and international LLM providers. Each preset includes:

- `name`: Display name
- `baseUrl`: API endpoint URL
- `models`: Array of supported model names
- `helpUrl`: Documentation link for obtaining API keys

**Sources:** [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:14-58](), [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:60-90]()

### API Key Validation and Testing

The component implements two levels of validation:

**Format Validation** (`validateApiKey` function):
- Pattern matching for known providers
- OpenRouter: `/^sk-or-v1-[a-f0-9]{64}$/i`
- Anthropic: `/^sk-ant-api03-[a-zA-Z0-9_-]+$/`
- OpenAI: `/^sk-[a-zA-Z0-9]{48,}$/`
- Custom: No pattern (accepts any key)

**API Testing** (`handleTestApiKey` function):
- Calls `testApiKey()` from `llm_utils.ts`
- Makes actual API request to verify key validity
- Displays success/error status with visual feedback

**Sources:** [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:199-230](), [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:256-291]()

### State Management Integration

```mermaid
graph TD
    ApiKeyInput["ApiKeyInput Component"]
    
    subgraph "Store Hooks"
        useApiKeyStore_hook["useApiKeyStore()"]
        useConfigStore_hook["useConfigStore()"]
        useAuthStore_hook["useAuthStore()"]
    end
    
    subgraph "Store Actions"
        setApiKey["setApiKey(value, provider)"]
        setProvider["setProvider(newProvider)"]
        setCustomProviderKey["setCustomProviderKey(preset, value)"]
        setCustomProviderBaseUrl["setCustomProviderBaseUrl(preset, url)"]
        getApiKey["getApiKey(provider)"]
        loadApiKeys["loadApiKeys()"]
        setPipelineModel["setPipelineModel(agent, provider, model)"]
    end
    
    subgraph "Authentication"
        isAuthenticated["isAuthenticated"]
        user["user"]
        loadFromSupabase["Load from Supabase"]
    end
    
    ApiKeyInput --> useApiKeyStore_hook
    ApiKeyInput --> useConfigStore_hook
    ApiKeyInput --> useAuthStore_hook
    
    useApiKeyStore_hook --> setApiKey
    useApiKeyStore_hook --> setProvider
    useApiKeyStore_hook --> setCustomProviderKey
    useApiKeyStore_hook --> setCustomProviderBaseUrl
    useApiKeyStore_hook --> getApiKey
    useApiKeyStore_hook --> loadApiKeys
    
    useConfigStore_hook --> setPipelineModel
    
    useAuthStore_hook --> isAuthenticated
    useAuthStore_hook --> user
    
    isAuthenticated --> loadFromSupabase
```

The component synchronizes with three Zustand stores:

1. **useApiKeyStore**: Manages API keys, provider selection, and custom provider configurations
2. **useConfigStore**: Syncs pipeline model configuration for non-OpenRouter providers
3. **useAuthStore**: Checks authentication status for cloud storage features

**Sources:** [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:106-128](), [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:140-148]()

### Custom Provider Base URL Management

For custom providers, the component manages base URLs separately for each preset:

| Preset | Base URL | Models |
|--------|----------|--------|
| DeepSeek | `https://api.deepseek.com` | `deepseek-chat`, `deepseek-reasoner` |
| Qwen | `https://dashscope-intl.aliyuncs.com/compatible-mode/v1` | `qwen-max`, `qwen-plus`, `qwen-turbo` |
| Kimi | `https://api.moonshot.cn/v1` | `kimi-k2-turbo-preview` |
| SiliconFlow | `https://api.siliconflow.cn/v1` | `deepseek-ai/DeepSeek-V3.2` |
| MiniMax | `https://api.minimax.io/v1` | `MiniMax-M2` |
| Zhipu AI | `https://open.bigmodel.cn/api/paas/v4` | `glm-4.6` |

The `handlePresetChange` function updates both the base URL and model when a preset is selected.

**Sources:** [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:167-179](), [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:380-404]()

## AgentModelSelector Component

The `AgentModelSelector` component provides model selection with provider presets, performance indicators, and reasoning effort configuration. It's used on agent-specific pages where users can customize the model independently from global settings.

### Component Features

```mermaid
graph TB
    AgentModelSelector["AgentModelSelector Component"]
    
    subgraph "Provider Selection"
        ProviderButtons["Provider Button Grid<br/>openrouter, openai, anthropic, custom"]
    end
    
    subgraph "Preset System"
        PerformancePreset["Performance Preset<br/>High quality models"]
        BalancedPreset["Balanced Preset<br/>Speed + cost optimized"]
    end
    
    subgraph "Model Selection"
        ModelDropdown["Model Dropdown<br/>Provider-specific models"]
        CustomModelInput["Custom Model Input<br/>Free-form model name"]
    end
    
    subgraph "Advanced Features"
        ReasoningEffort["Reasoning Effort Selector<br/>low/medium/high/none"]
        PerformanceBadges["Performance Badges<br/>quality/speed/cost"]
    end
    
    subgraph "Custom Provider Config"
        PresetDropdown["Preset Dropdown<br/>7 provider presets"]
        BaseUrlInput["Base URL Input<br/>Custom endpoint"]
        PresetModels["Preset Model Buttons<br/>Quick selection"]
    end
    
    AgentModelSelector --> ProviderButtons
    AgentModelSelector --> PerformancePreset
    AgentModelSelector --> BalancedPreset
    AgentModelSelector --> ModelDropdown
    AgentModelSelector --> ReasoningEffort
    
    ProviderButtons --> PresetDropdown
    PresetDropdown --> BaseUrlInput
    PresetDropdown --> PresetModels
    
    ModelDropdown --> PerformanceBadges
```

**Sources:** [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:1-424]()

### Model Configuration from Settings

The component generates model options dynamically from `model_settings.json`:

```mermaid
graph LR
    ModelSettingsJSON["public/examples/model_settings.json"]
    
    subgraph "generateModelOptions()"
        ParseProviders["Parse providers object"]
        ExtractModels["Extract models per provider"]
        MapCostTiers["Map cost_tier to performance/speed/cost"]
    end
    
    subgraph "ModelOption Interface"
        id["id: string"]
        name["name: string"]
        provider["provider: string"]
        performance["performance: high/medium/low"]
        speed["speed: fast/medium/slow"]
        cost["cost: low/medium/high"]
    end
    
    ModelSettingsJSON --> ParseProviders
    ParseProviders --> ExtractModels
    ExtractModels --> MapCostTiers
    MapCostTiers --> id
    MapCostTiers --> name
    MapCostTiers --> provider
    MapCostTiers --> performance
    MapCostTiers --> speed
    MapCostTiers --> cost
```

The `generateModelOptions()` function creates a structured list of models with performance characteristics derived from the cost tier:

- **high cost_tier** → high performance, medium speed, high cost
- **medium cost_tier** → medium performance, medium speed, medium cost
- **low/very_low cost_tier** → low performance, fast speed, low cost

**Sources:** [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:24-46]()

### Provider-Specific Presets

The `getPresets()` function returns different preset configurations for each provider:

| Provider | Performance Preset | Balanced Preset |
|----------|-------------------|-----------------|
| OpenRouter | `anthropic/claude-sonnet-4.5` | `google/gemini-2.5-flash` |
| OpenAI | `gpt-5.1` | `gpt-4o` |
| Anthropic | `claude-sonnet-4.5` | `claude-haiku-4.5` |
| Custom | `deepseek-chat` | `deepseek-chat` |

Users can click preset buttons to quickly configure recommended models for their use case.

**Sources:** [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:100-123]()

### Reasoning Effort Configuration

For models that support reasoning modes (GPT-5 series), the component displays a reasoning effort selector:

```mermaid
graph TD
    ModelSelection["Model Selected"]
    CheckSupport["modelSupportsReasoning(provider, model)"]
    
    subgraph "Reasoning Options"
        Low["low - Basic reasoning"]
        Medium["medium - Moderate reasoning"]
        High["high - Extended reasoning"]
        None["none - Standard mode"]
    end
    
    subgraph "Provider Support"
        OpenAI_GPT5["openai + gpt-5.1"]
        OpenRouter_GPT5["openrouter + openai/gpt-5.1"]
    end
    
    ModelSelection --> CheckSupport
    CheckSupport --> OpenAI_GPT5
    CheckSupport --> OpenRouter_GPT5
    
    OpenAI_GPT5 --> Low
    OpenAI_GPT5 --> Medium
    OpenAI_GPT5 --> High
    OpenAI_GPT5 --> None
```

The reasoning effort selector is conditionally rendered when:
1. `onReasoningEffortChange` prop is provided
2. `modelSupportsReasoning(provider, model)` returns true

**Sources:** [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:410-424](), [docs/cassia_javascript/cassia-web/lib/config/model-presets.ts]() (referenced)

### Auto-Configuration on Model Change

The component implements intelligent auto-configuration:

```mermaid
sequenceDiagram
    participant User
    participant Component as AgentModelSelector
    participant Store as useApiKeyStore
    
    User->>Component: Changes model
    Component->>Component: handleModelChange(newModel)
    Component->>Store: onModelChange(newModel)
    Component->>Component: getDefaultReasoningEffort(provider, newModel)
    Component->>Store: onReasoningEffortChange(defaultEffort)
    
    User->>Component: Changes provider
    Component->>Component: useEffect [provider]
    Component->>Component: Get available models for provider
    Component->>Component: Select first available model
    Component->>Component: Set default reasoning effort
```

**Sources:** [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:163-170](), [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:179-205]()

## FileUpload Component

The `FileUpload` component handles CSV and Excel file uploads with validation, parsing, and preview functionality. Though not shown in the provided files, it's referenced extensively across multiple pages.

### Component Usage Pattern

```mermaid
graph LR
    User["User"]
    FileUpload["FileUpload Component"]
    
    subgraph "File Handling"
        DropZone["react-dropzone<br/>Drag & drop interface"]
        Parser["File Parser<br/>CSV/Excel"]
        Validator["Format Validator<br/>Check columns"]
    end
    
    subgraph "Store Integration"
        useAnalysisStore["useAnalysisStore"]
        setUploadedFile["setUploadedFile(file)"]
        setFileData["setFileData(parsedData)"]
        setFileMetadata["setFileMetadata(metadata)"]
    end
    
    User --> FileUpload
    FileUpload --> DropZone
    DropZone --> Parser
    Parser --> Validator
    Validator --> useAnalysisStore
    useAnalysisStore --> setUploadedFile
    useAnalysisStore --> setFileData
    useAnalysisStore --> setFileMetadata
```

Based on usage patterns in pipeline and batch pages, the component accepts:
- CSV files (`.csv`)
- Excel files (`.xlsx`, `.xls`)
- Validates for required columns (cluster, gene, etc.)
- Extracts metadata (row count, cluster count, gene count)

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:180-189](), [docs/cassia_javascript/cassia-web/app/batch/page.tsx:60-70]()

## ProgressTracker Component

The `ProgressTracker` component displays real-time progress updates during analysis execution. It integrates with `useAnalysisStore` to show progress percentage, current step, and console logs.

### Progress Display Architecture

```mermaid
graph TB
    ProgressTracker["ProgressTracker Component"]
    
    subgraph "Store State"
        isRunning["isRunning: boolean"]
        progress["progress: number (0-100)"]
        currentStep["currentStep: string"]
        logs["logs: string[]"]
    end
    
    subgraph "Visual Elements"
        ProgressBar["Progress Bar<br/>Visual percentage"]
        StepText["Current Step Text<br/>e.g., 'Running analysis...'"]
        LogViewer["Log Viewer<br/>Scrollable console output"]
    end
    
    subgraph "Store Actions"
        updateProgress["updateProgress(percent, step)"]
        addLog["addLog(message)"]
    end
    
    ProgressTracker --> isRunning
    ProgressTracker --> progress
    ProgressTracker --> currentStep
    ProgressTracker --> logs
    
    isRunning --> ProgressBar
    progress --> ProgressBar
    currentStep --> StepText
    logs --> LogViewer
```

The component receives updates through store actions called during analysis:

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:12](), [docs/cassia_javascript/cassia-web/app/batch/page.tsx:14]()

### Progress Update Pattern

Analysis functions call `updateProgress()` and `addLog()` at key stages:

| Stage | Progress % | Step Description |
|-------|-----------|------------------|
| Initialization | 5 | "Preparing batch analysis..." |
| File Processing | 10 | "Processing uploaded file..." |
| CASSIA Loading | 15 | "CASSIA modules loaded" |
| Analysis Start | 20-25 | "Starting batch analysis..." |
| In Progress | 25-95 | Per-cluster progress |
| Finalization | 95-100 | "Analysis complete, preparing results..." |

**Sources:** [docs/cassia_javascript/cassia-web/app/batch/page.tsx:118-199]()

## ResultsViewer Component

The `ResultsViewer` component displays analysis results with summary statistics, download options, and interactive report viewing. Though implementation details aren't in the provided files, usage patterns show its interface.

### Results Display Structure

```mermaid
graph TB
    ResultsViewer["ResultsViewer Component"]
    
    subgraph "Results Data"
        clusters["clusters: number"]
        avgScore["avgScore: number"]
        totalFiles["totalFiles: number"]
        lowScoreClusters["lowScoreClusters: number"]
        downloadUrls["downloadUrls: object"]
        finalResults["finalResults: object"]
    end
    
    subgraph "Display Elements"
        SummaryCards["Summary Stat Cards"]
        DownloadButtons["Download Buttons"]
        ReportModal["Interactive Report Modal"]
    end
    
    subgraph "Download Files"
        FullCSV["Full Results CSV"]
        SummaryCSV["Summary CSV"]
        HTMLReport["HTML Report"]
        ConversationJSON["Conversation JSON"]
    end
    
    ResultsViewer --> clusters
    ResultsViewer --> avgScore
    ResultsViewer --> totalFiles
    ResultsViewer --> lowScoreClusters
    ResultsViewer --> downloadUrls
    ResultsViewer --> finalResults
    
    clusters --> SummaryCards
    avgScore --> SummaryCards
    lowScoreClusters --> SummaryCards
    
    downloadUrls --> DownloadButtons
    DownloadButtons --> FullCSV
    DownloadButtons --> SummaryCSV
    DownloadButtons --> HTMLReport
    DownloadButtons --> ConversationJSON
    
    finalResults --> ReportModal
```

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:13](), [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:356-367]()

## Authentication Components

Authentication components manage user sessions and stored API keys through Supabase integration.

### AuthProvider Component

The `AuthProvider` wraps the application to initialize authentication state on load:

```mermaid
graph LR
    App["Next.js App Root"]
    AuthProvider["AuthProvider Component"]
    
    subgraph "Initialization"
        cleanupOldStorage["cleanupOldStorage()<br/>Remove v1 storage"]
        initialize["useAuthStore.initialize()<br/>Check session"]
    end
    
    subgraph "State Management"
        useAuthStore["useAuthStore"]
        user["user: User | null"]
        isAuthenticated["isAuthenticated: boolean"]
        profile["profile: Profile | null"]
    end
    
    App --> AuthProvider
    AuthProvider --> cleanupOldStorage
    cleanupOldStorage --> initialize
    initialize --> useAuthStore
    useAuthStore --> user
    useAuthStore --> isAuthenticated
    useAuthStore --> profile
```

The `AuthProvider` performs two critical tasks:
1. **Storage Cleanup**: Removes old localStorage format to prevent migration issues
2. **Auth Initialization**: Loads current user session from Supabase

**Sources:** [docs/cassia_javascript/cassia-web/components/auth/AuthProvider.tsx:1-30](), [docs/cassia_javascript/cassia-web/lib/utils/storage-cleanup.ts:1-116]()

### UserDashboard Component

The `UserDashboard` displays user profile information and API key management:

| Section | Component | Description |
|---------|-----------|-------------|
| Header | Profile info | Display name and email |
| Stats | Member since card | Account creation date |
| API Keys | `ApiKeyManager` | Manage stored keys in Supabase |

**Sources:** [docs/cassia_javascript/cassia-web/components/dashboard/UserDashboard.tsx:1-50]()

### Storage Cleanup Utilities

The storage cleanup system prevents conflicts between old and new storage formats:

```mermaid
graph TD
    Startup["Application Startup"]
    
    subgraph "Cleanup Functions"
        cleanupOldStorage["cleanupOldStorage()"]
        forceCleanStorage["forceCleanStorage()"]
        checkStorageHealth["checkStorageHealth()"]
    end
    
    subgraph "Version Detection"
        CheckV1["Check for version: 1"]
        CheckV2["Check for version: 2"]
        DetectCorrupted["Detect corrupted data"]
    end
    
    subgraph "Actions"
        RemoveOld["Remove old format keys"]
        RemoveAll["Remove all CASSIA keys"]
        GenerateReport["Generate health report"]
    end
    
    Startup --> cleanupOldStorage
    cleanupOldStorage --> CheckV1
    CheckV1 --> RemoveOld
    
    forceCleanStorage --> RemoveAll
    checkStorageHealth --> CheckV2
    checkStorageHealth --> DetectCorrupted
    checkStorageHealth --> GenerateReport
```

Functions:
- `cleanupOldStorage()`: Automatically removes version 1 storage on startup
- `forceCleanStorage()`: Manual cleanup of all CASSIA localStorage
- `checkStorageHealth()`: Diagnostic tool to detect conflicts

**Sources:** [docs/cassia_javascript/cassia-web/lib/utils/storage-cleanup.ts:5-116]()

## Component Composition Patterns

CASSIA web pages compose components in consistent patterns to provide uniform user experience across different analysis modes.

### Standard Page Layout

```mermaid
graph TB
    Page["Page Component<br/>(pipeline/batch/agent)"]
    
    subgraph "Header Section"
        BackButton["Back to Home Button"]
        PageTitle["Page Title & Description"]
        HelpButton["Help/Contact Button"]
    end
    
    subgraph "Main Layout Grid"
        ConfigPanel["Configuration Panel<br/>(lg:col-span-2)"]
        StatusPanel["Status Panel<br/>(lg:col-span-1)"]
    end
    
    subgraph "Configuration Components"
        ApiKeyInput_comp["ApiKeyInput"]
        ModelSelector["AgentModelSelector<br/>(optional)"]
        FileUpload_comp["FileUpload"]
        AnalysisConfig["Analysis Settings"]
        StartButton["Start Analysis Button"]
    end
    
    subgraph "Status Components"
        ProgressTracker_comp["ProgressTracker"]
        ResultsViewer_comp["ResultsViewer"]
        InfoCard["Quick Info Card"]
    end
    
    Page --> BackButton
    Page --> PageTitle
    Page --> HelpButton
    Page --> ConfigPanel
    Page --> StatusPanel
    
    ConfigPanel --> ApiKeyInput_comp
    ConfigPanel --> ModelSelector
    ConfigPanel --> FileUpload_comp
    ConfigPanel --> AnalysisConfig
    ConfigPanel --> StartButton
    
    StatusPanel --> ProgressTracker_comp
    StatusPanel --> ResultsViewer_comp
    StatusPanel --> InfoCard
```

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:126-433](), [docs/cassia_javascript/cassia-web/app/batch/page.tsx:203-432]()

### Modal and Dialog Pattern

Interactive modals are lazy-loaded to reduce initial bundle size:

```typescript
// Lazy-load components with dynamic imports
const ContactDialog = dynamic(
  () => import('@/components/ContactDialog').then(mod => mod.ContactDialog),
  { ssr: false }
)

const ReportViewerModal = dynamic(
  () => import('@/components/reports').then(mod => mod.ReportViewerModal),
  { ssr: false }
)
```

Modal state is managed with local component state:

```typescript
const [showContactModal, setShowContactModal] = useState(false)
const [showReportModal, setShowReportModal] = useState(false)
```

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:20-24](), [docs/cassia_javascript/cassia-web/app/batch/page.tsx:24-25]()

### Error Boundary Wrapping

Critical components are wrapped in `ErrorBoundary` to prevent cascade failures:

```typescript
<ErrorBoundary>
  <FileUpload />
</ErrorBoundary>

<ErrorBoundary>
  <ResultsDownloader
    finalResults={results.finalResults}
    isVisible={!isRunning && results.finalResults}
  />
</ErrorBoundary>
```

This ensures that errors in file upload or results download don't crash the entire page.

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:185-187](), [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:361-367]()

## Store Integration Patterns

Components interact with Zustand stores through custom hooks with consistent patterns for reading state and calling actions.

### State Access Pattern

```mermaid
graph LR
    Component["React Component"]
    
    subgraph "Store Hooks"
        useApiKeyStore_access["useApiKeyStore(state => state.prop)"]
        useConfigStore_access["useConfigStore()"]
        useAnalysisStore_access["useAnalysisStore()"]
    end
    
    subgraph "Destructured State"
        ReadOnlyState["const { prop1, prop2 } = useStore()"]
        Actions["const { action1, action2 } = useStore()"]
    end
    
    Component --> useApiKeyStore_access
    Component --> useConfigStore_access
    Component --> useAnalysisStore_access
    
    useApiKeyStore_access --> ReadOnlyState
    useConfigStore_access --> Actions
```

**Recommended Pattern:**

```typescript
// Access specific state properties with selector
const provider = useApiKeyStore((state) => state.provider)
const model = useApiKeyStore((state) => state.model)

// Or destructure multiple properties
const {
  provider,
  model,
  setProvider,
  setModel,
  getApiKey
} = useApiKeyStore()
```

**Sources:** [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:106-128](), [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:31-44]()

### Action Call Pattern

Store actions are called directly from event handlers:

```typescript
// Single action call
const handleProviderChange = (newProvider: Provider) => {
  setProvider(newProvider)
  // Additional logic...
}

// Multiple synchronized actions
const handleStartAnalysis = async () => {
  startAnalysis()
  updateProgress(5, 'Preparing...')
  addLog('Starting analysis')
  // Execute analysis...
}
```

**Sources:** [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:150-164](), [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:65-123]()

## Component Dependencies

The web UI components rely on several key libraries:

| Library | Version | Purpose | Usage Location |
|---------|---------|---------|----------------|
| `next` | 15.3.6 | React framework | All pages and components |
| `react` | 19.2.1 | UI library | All components |
| `lucide-react` | 0.525.0 | Icon components | Throughout UI |
| `@radix-ui/*` | Various | Accessible UI primitives | Card, Select, Input, Dialog |
| `zustand` | 5.0.9 | State management | Store hooks |
| `react-dropzone` | 14.3.8 | File upload | FileUpload component |
| `papaparse` | 5.5.3 | CSV parsing | File processing |
| `@supabase/supabase-js` | 2.87.0 | Authentication & storage | Auth components |

**Sources:** [docs/cassia_javascript/cassia-web/package.json:11-48]()

---
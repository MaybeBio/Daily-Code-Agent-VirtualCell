# Web Application

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.claude/settings.local.json](.claude/settings.local.json)
- [docs/CASSIA-Benchmark/app/apple-icon.png](docs/CASSIA-Benchmark/app/apple-icon.png)
- [docs/CASSIA-Benchmark/app/favicon.ico](docs/CASSIA-Benchmark/app/favicon.ico)
- [docs/CASSIA-Benchmark/app/icon.png](docs/CASSIA-Benchmark/app/icon.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/[locale]/page.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/[locale]/page.tsx)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/apple-icon.png](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/apple-icon.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/favicon.ico](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/favicon.ico)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/icon.png](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/icon.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/layout.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/layout.tsx)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/components/sidebar.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/components/sidebar.tsx)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.png](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.svg](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.svg)
- [docs/README.md](docs/README.md)
- [docs/README_CN.md](docs/README_CN.md)
- [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx](docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx)
- [docs/cassia_javascript/cassia-web/app/agents/merging/page.tsx](docs/cassia_javascript/cassia-web/app/agents/merging/page.tsx)
- [docs/cassia_javascript/cassia-web/app/agents/scoring/page.tsx](docs/cassia_javascript/cassia-web/app/agents/scoring/page.tsx)
- [docs/cassia_javascript/cassia-web/app/apple-icon.png](docs/cassia_javascript/cassia-web/app/apple-icon.png)
- [docs/cassia_javascript/cassia-web/app/batch/page.tsx](docs/cassia_javascript/cassia-web/app/batch/page.tsx)
- [docs/cassia_javascript/cassia-web/app/favicon.ico](docs/cassia_javascript/cassia-web/app/favicon.ico)
- [docs/cassia_javascript/cassia-web/app/icon.png](docs/cassia_javascript/cassia-web/app/icon.png)
- [docs/cassia_javascript/cassia-web/app/page.tsx](docs/cassia_javascript/cassia-web/app/page.tsx)
- [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx](docs/cassia_javascript/cassia-web/app/pipeline/page.tsx)
- [docs/cassia_javascript/cassia-web/components/ProgressTracker.tsx](docs/cassia_javascript/cassia-web/components/ProgressTracker.tsx)
- [docs/cassia_javascript/cassia-web/components/auth/AuthProvider.tsx](docs/cassia_javascript/cassia-web/components/auth/AuthProvider.tsx)
- [docs/cassia_javascript/cassia-web/components/dashboard/UserDashboard.tsx](docs/cassia_javascript/cassia-web/components/dashboard/UserDashboard.tsx)
- [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts](docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts)
- [docs/cassia_javascript/cassia-web/lib/supabase/types.ts](docs/cassia_javascript/cassia-web/lib/supabase/types.ts)
- [docs/cassia_javascript/cassia-web/lib/utils/storage-cleanup.ts](docs/cassia_javascript/cassia-web/lib/utils/storage-cleanup.ts)
- [docs/cassia_javascript/cassia-web/public/images/cassia-icon.png](docs/cassia_javascript/cassia-web/public/images/cassia-icon.png)
- [docs/finallogo.png](docs/finallogo.png)

</details>



The CASSIA web application at [cassia.bio](https://cassia.bio) provides a browser-based interface for cell type annotation without requiring Python or R installation. This document covers the Next.js web application architecture, components, state management, and integration with the Python analysis core. For installation of the Python or R packages, see [#2](). For details on the analysis workflows implemented in the web UI, see [#7]().

## Architecture Overview

The web application is built with Next.js 14, using the App Router architecture with server-side rendering and client-side interactivity. The application directly imports and executes Python analysis functions in the browser, providing the same functionality as the Python package.

```mermaid
graph TB
    subgraph "Frontend Layer"
        HomePage["app/page.tsx<br/>Homepage"]
        PipelinePage["app/pipeline/page.tsx<br/>Pipeline Page"]
        BatchPage["app/batch/page.tsx<br/>Batch Page"]
        BoostPage["app/agents/annotation-boost/page.tsx<br/>Annotation Boost"]
        ScoringPage["app/agents/scoring/page.tsx<br/>Scoring Agent"]
        MergingPage["app/agents/merging/page.tsx<br/>Merging Agent"]
    end
    
    subgraph "Component Layer"
        FileUpload["FileUpload<br/>File processing"]
        ApiKeyInput["ApiKeyInput<br/>API key management"]
        ProgressTracker["ProgressTracker<br/>Progress display"]
        ResultsViewer["ResultsViewer<br/>Results display"]
        AgentModelSelector["AgentModelSelector<br/>Model selection"]
        ModelSelectionMatrix["ModelSelectionMatrix<br/>Multi-agent config"]
    end
    
    subgraph "State Management (Zustand)"
        ApiKeyStore["useApiKeyStore<br/>API keys & provider"]
        ConfigStore["useConfigStore<br/>Analysis config"]
        AnalysisStore["useAnalysisStore<br/>Files & results"]
        AuthStore["useAuthStore<br/>Authentication"]
    end
    
    subgraph "Analysis Layer"
        RunBatch["runCASSIABatch<br/>lib/cassia/runCASSIA_batch.js"]
        RunPipeline["runCASSIAPipeline<br/>lib/cassia/runCASSIA_pipeline"]
        AnnotationBoost["iterativeMarkerAnalysis<br/>lib/cassia/annotationBoost"]
        Scoring["scoreAnnotationBatch<br/>lib/cassia/scoring"]
        Merging["mergeAnnotations<br/>lib/cassia/mergingAnnotation"]
        LLMUtils["call_llm<br/>lib/cassia/llm_utils"]
    end
    
    subgraph "External Services"
        Supabase["Supabase<br/>Auth + Storage"]
        LLMProviders["LLM APIs<br/>OpenRouter/OpenAI/Anthropic"]
    end
    
    HomePage --> FileUpload
    PipelinePage --> FileUpload
    PipelinePage --> ModelSelectionMatrix
    BatchPage --> FileUpload
    BoostPage --> AgentModelSelector
    
    FileUpload --> AnalysisStore
    ApiKeyInput --> ApiKeyStore
    
    PipelinePage --> RunPipeline
    BatchPage --> RunBatch
    BoostPage --> AnnotationBoost
    ScoringPage --> Scoring
    MergingPage --> Merging
    
    RunPipeline --> LLMUtils
    RunBatch --> LLMUtils
    AnnotationBoost --> LLMUtils
    Scoring --> LLMUtils
    Merging --> LLMUtils
    
    LLMUtils --> LLMProviders
    ApiKeyInput --> Supabase
    AuthStore --> Supabase
```

**Sources:** [docs/cassia_javascript/cassia-web/app/page.tsx:1-780](), [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:1-485](), [docs/cassia_javascript/cassia-web/app/batch/page.tsx:1-700]()

## Technology Stack

| Layer | Technology | Purpose |
|-------|-----------|---------|
| **Framework** | Next.js 14 (App Router) | Server-side rendering, routing, API routes |
| **UI Library** | React 18 | Component-based UI |
| **Language** | TypeScript | Type-safe development |
| **Styling** | Tailwind CSS + shadcn/ui | Modern, responsive UI components |
| **State Management** | Zustand | Lightweight state management |
| **Auth & Database** | Supabase | User authentication, API key storage |
| **File Processing** | react-dropzone, papaparse | CSV upload and parsing |
| **Analytics** | Vercel Analytics | Performance monitoring |

**Sources:** [docs/cassia_javascript/cassia-web/app/page.tsx:1-10](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/layout.tsx:1-41]()

## Application Pages and Routes

```mermaid
graph LR
    Root["/"] --> Pipeline["/pipeline"]
    Root --> Batch["/batch"]
    Root --> Agents["/agents/*"]
    
    Agents --> BoostAgent["/agents/annotation-boost"]
    Agents --> ScoringAgent["/agents/scoring"]
    Agents --> MergingAgent["/agents/merging"]
    
    Pipeline --> PipelineConfig["Pipeline Configuration"]
    Pipeline --> PipelineRun["Run Analysis"]
    Pipeline --> PipelineResults["View Results"]
    
    Batch --> BatchConfig["Batch Configuration"]
    Batch --> BatchRun["Run Analysis"]
    Batch --> BatchResults["View Results"]
    
    BoostAgent --> BoostConv["Upload Conversation History"]
    BoostAgent --> BoostMarkers["Upload Marker Data"]
    BoostAgent --> BoostRun["Run Iterative Analysis"]
```

**Sources:** [docs/cassia_javascript/cassia-web/app/page.tsx:519-678]()

### Homepage (`/`)

The homepage provides an overview of CASSIA and quick access to main analysis modes.

**Key Features:**
- API key configuration modal with provider selection
- Quick Start Guide with 4-step workflow
- Three main analysis cards:
  - **CASSIA Pipeline**: Full automated workflow (annotation, scoring, boost, merging)
  - **CASSIA Batch**: Parallel cluster processing
  - **Optional Agents**: Individual agent access
- Example data download links
- Documentation and resource links
- User authentication via `AuthButton` component

**Key Components:**
- `ApiKeyInput`: Manages API keys for OpenRouter, OpenAI, Anthropic, or custom providers [docs/cassia_javascript/cassia-web/app/page.tsx:80-514]()
- Model preset dropdowns for custom providers (DeepSeek, Qwen, Kimi, etc.) [docs/cassia_javascript/cassia-web/app/page.tsx:24-67]()
- `LoadApiKeysButton`: Loads stored API keys from Supabase for authenticated users [docs/cassia_javascript/cassia-web/app/page.tsx:274-292]()

**Sources:** [docs/cassia_javascript/cassia-web/app/page.tsx:1-780]()

### Pipeline Page (`/pipeline`)

Implements the complete CASSIA pipeline with annotation, quality scoring, optional boost, and merging.

```mermaid
stateDiagram-v2
    [*] --> Configure: User arrives
    Configure --> UploadFile: Set API key & config
    UploadFile --> SelectModels: File uploaded
    SelectModels --> StartAnalysis: All models configured
    StartAnalysis --> RunningBatch: handleStartAnalysis()
    RunningBatch --> RunningScore: Batch complete
    RunningScore --> CheckScores: Scores calculated
    CheckScores --> RunningBoost: score < threshold
    CheckScores --> RunningMerge: score >= threshold
    RunningBoost --> RunningMerge: Boost complete
    RunningMerge --> Complete: Merging complete (optional)
    Complete --> [*]: Download results
```

**Configuration Options:**
- `outputName`: Analysis output name
- `tissue`: Tissue type (e.g., "large_intestine")
- `species`: Species (e.g., "human")
- `scoreThreshold`: Minimum score to skip boost (default: 75)
- `maxWorkers`: Parallel workers (1-8)
- `mergeAnnotations`: Enable hierarchical grouping
- `boostIterations`: Max iterations for boost agent
- `boostSearchStrategy`: "breadth" or "depth" search

**Model Configuration:**
The pipeline allows separate model selection for each agent via `ModelSelectionMatrix`:
- Annotation Agent model
- Scoring Agent model
- Annotation Boost Agent model

**Analysis Flow:**
1. Import `runCASSIAPipeline` dynamically [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:72]()
2. Configure pipeline with user settings [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:75-90]()
3. Execute pipeline with progress callbacks [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:115]()
4. Display results via `ResultsViewer` [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:357]()

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:1-485]()

### Batch Page (`/batch`)

Processes multiple clusters in parallel with configurable ranking methods.

**Batch-Specific Configuration:**
- `nGenes`: Number of top genes to use (default: 50)
- `maxRetries`: Retry attempts for failed requests (default: 1)
- `rankingMethod`: Gene ranking method ("avg_log2FC", "pct.1", etc.)
- `validatorInvolvement`: Validation strictness ("v0" strict, "v1" moderate)
- `formatType`: Input format detection ("auto", "seurat", "scanpy", "simplified")

**Quick Model Selection:**
Two preset modes for OpenRouter users:
- **Performance Mode**: Claude Sonnet 4.5 (high quality, medium speed, high cost)
- **Balanced Mode**: Gemini 2.5 Flash (medium quality, fast speed, low cost)

**Analysis Execution:**
```javascript
const results = await runCASSIABatch({
    marker: fileData,
    apiKey,
    outputName,
    nGenes,
    model,
    temperature: 0,
    tissue,
    species,
    maxWorkers,
    provider,
    customBaseUrl,
    maxRetries,
    rankingMethod,
    validatorInvolvement,
    formatType,
    reasoningEffort,
    onLog: addLog
})
```

**Output Files:**
- Full CSV with all annotations and conversation history
- Summary CSV with key fields only
- Interactive HTML report (via `ResultsViewer`)

**Sources:** [docs/cassia_javascript/cassia-web/app/batch/page.tsx:1-700](), [docs/cassia_javascript/cassia-web/app/batch/page.tsx:73-80](), [docs/cassia_javascript/cassia-web/app/batch/page.tsx:167-171]()

### Annotation Boost Agent (`/agents/annotation-boost`)

Performs iterative refinement on low-quality annotations using conversation history.

**Required Inputs:**
1. **Conversation History CSV**: Previous CASSIA results with annotations
2. **Marker Data CSV**: Cluster marker genes from FindAllMarkers

**Configuration:**
- `majorClusterInfo`: Context about the tissue/sample (e.g., "Human PBMC")
- `numIterations`: Maximum iterations (default: 3)
- `searchStrategy`: "breadth" (explore alternatives) or "depth" (refine current hypothesis)
- `selectedCluster`: Specific cluster to analyze from conversation history
- `selectedClusterColumn`: Column name containing cluster identifiers (default: "True Cell Type")

**Workflow:**
1. Upload conversation history and marker data [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx:137-178]()
2. Select cluster from dropdown (auto-populated from CSV) [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx:201-223]()
3. History auto-extracts for selected cluster [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx:232-237]()
4. Run iterative analysis with `iterativeMarkerAnalysis` [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx:424-437]()
5. Generate summary report with `generateSummaryReport` [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx:442-450]()

**Example Data Loading:**
Built-in example loads `cassia_analysis_full.csv` and `batch_raw_seurat_example.csv` [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx:240-303]()

**Sources:** [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx:1-1200]()

### Scoring Agent (`/agents/scoring`)

Evaluates annotation quality on a 0-100 scale.

**Input:** CASSIA results CSV with annotations and conversation history

**Configuration:**
- `maxWorkers`: Parallel processing threads (default: 4)
- `maxRetries`: Retry attempts (default: 1)

**Scoring Process:**
```javascript
const result = await scoreAnnotationBatch({
    csvData,
    apiKey,
    maxWorkers,
    model,
    provider,
    maxRetries,
    reasoningEffort,
    onProgress: (progressData) => {
        setProgress(progressData);
    }
});
```

**Output:** Original CSV with added `score` column (0-100) and scoring reasoning

**Progress Tracking:**
Real-time progress updates via callback showing completed/total clusters and percentage [docs/cassia_javascript/cassia-web/app/agents/scoring/page.tsx:190-192]()

**Sources:** [docs/cassia_javascript/cassia-web/app/agents/scoring/page.tsx:1-600]()

### Merging Agent (`/agents/merging`)

Groups similar cell type annotations into hierarchical categories.

**Input:** CASSIA results CSV (not raw marker data)

**Required CSV Columns:**
- "True Cell Type"
- "Predicted Main Cell Type"
- "Predicted Sub Cell Types"

**Configuration:**
- `detailLevel`: Grouping granularity
  - "broad": General categories (e.g., "T cells")
  - "detailed": Intermediate specificity (e.g., "CD4+ T cells")
  - "very_detailed": High specificity (e.g., "Naive CD4+ T cells")
- `processAllLevels`: Process all three levels in parallel
- `batchSize`: Clusters per batch (1-50, default: 20)
- `additionalContext`: Extra information for merging decisions

**Merging Functions:**
- `mergeAnnotations`: Single detail level [docs/cassia_javascript/cassia-web/app/agents/merging/page.tsx:251-262]()
- `mergeAnnotationsAll`: All three levels in parallel [docs/cassia_javascript/cassia-web/app/agents/merging/page.tsx:239-248]()

**Output:** Original CSV with added merged grouping columns

**Sources:** [docs/cassia_javascript/cassia-web/app/agents/merging/page.tsx:1-650]()

## State Management Architecture

The application uses Zustand for lightweight, performant state management with four main stores:

```mermaid
graph TB
    subgraph "useApiKeyStore"
        APIKeys["apiKeys: Record<Provider, string>"]
        APIProvider["provider: Provider"]
        APIModel["model: string"]
        APICustomBase["customBaseUrl: string"]
        APIReasoning["reasoningEffort: ReasoningEffort"]
        APIGetKey["getApiKey(): string"]
        APISetKey["setApiKey(key, provider)"]
        APILoadKeys["loadApiKeys(): Promise<void>"]
    end
    
    subgraph "useConfigStore"
        ConfigPipelineModels["pipelineModels: PipelineModels"]
        ConfigOutput["outputName: string"]
        ConfigTissue["tissue: string"]
        ConfigSpecies["species: string"]
        ConfigThreshold["scoreThreshold: number"]
        ConfigWorkers["maxWorkers: number"]
        ConfigMerge["mergeAnnotations: boolean"]
        ConfigSetAnalysis["setAnalysisConfig(config)"]
    end
    
    subgraph "useAnalysisStore"
        AnalysisFile["uploadedFile: File | null"]
        AnalysisData["fileData: any[]"]
        AnalysisMetadata["fileMetadata: FileMetadata"]
        AnalysisRunning["isRunning: boolean"]
        AnalysisProgress["progress: number"]
        AnalysisResults["results: AnalysisResults"]
        AnalysisLogs["logs: string[]"]
        AnalysisStartAnalysis["startAnalysis()"]
        AnalysisUpdateProgress["updateProgress(progress, step)"]
        AnalysisAddLog["addLog(message)"]
        AnalysisSetResults["setResults(results)"]
    end
    
    subgraph "useAuthStore"
        AuthUser["user: User | null"]
        AuthProfile["profile: Profile | null"]
        AuthSession["session: Session | null"]
        AuthIsAuth["isAuthenticated: boolean"]
        AuthSignIn["signIn()"]
        AuthSignOut["signOut()"]
        AuthLoadProfile["loadProfile()"]
    end
    
    Pages["Pages (Pipeline, Batch, Agents)"] --> APIKeys
    Pages --> ConfigOutput
    Pages --> AnalysisFile
    Pages --> AuthUser
    
    APILoadKeys --> Supabase["Supabase Database"]
    AuthSignIn --> Supabase
```

**Sources:** [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:1-500]()

### `useApiKeyStore`

Manages API keys, provider selection, and model configuration with persistence to localStorage and Supabase.

**Key State:**
- `apiKeys`: Map of provider to API key (`openrouter`, `openai`, `anthropic`, `custom`)
- `provider`: Currently selected provider
- `model`: Currently selected model
- `customBaseUrl`: Base URL for custom providers (DeepSeek, Qwen, etc.)
- `reasoningEffort`: Extended thinking parameter for GPT-5 models
- `selectedCustomPreset`: Active preset for custom provider (deepseek, qwen, kimi, etc.)

**Key Methods:**
- `getApiKey(provider?)`: Get API key for provider (defaults to current)
- `setApiKey(key, provider)`: Save API key to localStorage and Supabase
- `loadApiKeys()`: Load stored keys from Supabase for authenticated users
- `testApiKey(provider, key)`: Validate API key by making test request

**Persistence:**
State is persisted to localStorage with key `'cassia-api-key-store'` using Zustand's persist middleware. For authenticated users, API keys are also stored in Supabase `user_api_keys` table.

**Sources:** [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:1-500]()

### `useConfigStore`

Stores analysis configuration parameters.

**Key State:**
- `pipelineModels`: Model configuration for each pipeline agent
  - `annotation`: {model, temperature, reasoningEffort}
  - `scoring`: {model, temperature, reasoningEffort}
  - `annotationBoost`: {model, temperature, reasoningEffort}
- `outputName`: Analysis output filename
- `tissue`: Tissue type
- `species`: Species
- `scoreThreshold`: Minimum score before triggering boost
- `maxWorkers`: Parallel processing threads
- `mergeAnnotations`: Enable annotation merging
- `boostIterations`: Max boost iterations
- `boostSearchStrategy`: "breadth" or "depth"

**Key Methods:**
- `setAnalysisConfig(config)`: Update configuration parameters
- `setPipelineModel(agent, config)`: Set model for specific agent

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:31-43]()

### `useAnalysisStore`

Manages file uploads, analysis state, and results.

**Key State:**
- `uploadedFile`: Uploaded File object
- `fileData`: Parsed CSV data as array of objects
- `fileMetadata`: File statistics (row count, cluster count, gene count)
- `isRunning`: Whether analysis is currently running
- `progress`: Current progress (0-100)
- `currentStep`: Description of current analysis step
- `logs`: Array of log messages
- `results`: Final analysis results with download URLs

**Key Methods:**
- `startAnalysis()`: Initialize analysis state
- `updateProgress(progress, step)`: Update progress bar
- `addLog(message)`: Add log message
- `setResults(results)`: Store final results
- `reset()`: Clear all state

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:48-70]()

### `useAuthStore`

Manages user authentication via Supabase.

**Key State:**
- `user`: Current Supabase user object
- `profile`: User profile data from `profiles` table
- `session`: Current authentication session
- `isAuthenticated`: Boolean authentication status

**Key Methods:**
- `signIn()`: Redirect to Supabase OAuth flow
- `signOut()`: Clear session and sign out
- `loadProfile()`: Fetch user profile from database
- `initialize()`: Check for existing session on mount

**Sources:** [docs/cassia_javascript/cassia-web/app/page.tsx:11]()

## Reusable Components

### `FileUpload`

Handles CSV/XLSX file upload with drag-and-drop support.

**Features:**
- Drag-and-drop zone using `react-dropzone`
- File format detection (Seurat, Scanpy, simplified)
- CSV parsing with `papaparse`
- XLSX parsing with `xlsx` library
- File metadata extraction (row count, cluster count, gene count)
- Example data loading from `/examples/` directory

**File Format Detection Logic:**
```javascript
if (hasColumns(["gene", "cluster", "avg_log2FC", "p_val_adj"])) {
    format = "seurat"
} else if (hasColumns(["names", "scores", "pvals_adj"])) {
    format = "scanpy"
} else if (hasColumns(["cluster", "marker"])) {
    format = "simplified"
}
```

**State Updates:**
Parsed data is stored in `useAnalysisStore`:
- `setUploadedFile(file)`
- `setFileData(parsedData)`
- `setFileMetadata({rowCount, clusterCount, geneCount})`

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:180-189]()

### `ApiKeyInput`

Manages API key input with provider selection and testing.

**Supported Providers:**
- OpenRouter (multi-model gateway)
- OpenAI (gpt-5.1, gpt-4o, etc.)
- Anthropic (claude-sonnet-4.5, etc.)
- Custom (DeepSeek, Qwen, Kimi, SiliconFlow, MiniMax, Zhipu AI)

**Features:**
- Password-masked input field
- Provider selection dropdown
- Test API key functionality
- Load API keys from Supabase for authenticated users
- Save API keys to localStorage and Supabase
- Custom provider presets with pre-configured base URLs

**Custom Provider Presets:**
```typescript
const CUSTOM_PROVIDER_PRESETS = {
  deepseek: {
    name: 'DeepSeek',
    baseUrl: 'https://api.deepseek.com',
    models: ['deepseek-chat', 'deepseek-reasoner']
  },
  qwen: {
    name: 'Qwen (Alibaba)',
    baseUrl: 'https://dashscope-intl.aliyuncs.com/compatible-mode/v1',
    models: ['qwen-max', 'qwen-plus', 'qwen-turbo']
  },
  // ... more presets
}
```

**Sources:** [docs/cassia_javascript/cassia-web/app/page.tsx:24-67](), [docs/cassia_javascript/cassia-web/app/page.tsx:135-245]()

### `AgentModelSelector`

Unified model selection component for individual agent pages.

**Configuration Options:**
- Provider selection (openrouter, openai, anthropic, custom)
- Model dropdown (filtered by provider)
- Custom base URL input (for custom providers)
- Reasoning effort selection (low, medium, high for GPT-5 models)
- Temperature slider (for fine-tuning)

**Auto-Configuration:**
- Automatically loads default model for selected provider from `model_settings.json`
- Shows reasoning effort options only for compatible models (GPT-5 series)
- Validates custom provider configuration

**Sources:** [docs/cassia_javascript/cassia-web/app/agents/merging/page.tsx:445-456]()

### `ProgressTracker`

Displays real-time analysis progress with step descriptions.

**Display Elements:**
- Progress bar (0-100%)
- Current step description
- Elapsed time
- Log messages (scrollable)
- Cluster completion count (for batch analysis)

**Progress Updates:**
Receives updates via `useAnalysisStore.updateProgress(progress, step)` from analysis functions:
```javascript
updateProgress(25, 'Running CASSIA analysis...')
updateProgress(50, 'Quality scoring in progress...')
updateProgress(75, 'Running annotation boost...')
updateProgress(100, 'Analysis complete!')
```

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:354]()

### `ResultsViewer`

Displays analysis results with download options.

**Information Display:**
- Total clusters analyzed
- Average quality score
- Number of low-score clusters
- Total files generated

**Download Options:**
- Full CSV with all data
- Summary CSV with key fields
- Conversation history JSON
- Interactive HTML report

**Results Structure:**
```typescript
interface AnalysisResults {
  clusters: number
  avgScore: number
  totalFiles: number
  lowScoreClusters: number
  downloadUrls: {
    fullCsv: string
    summaryCsv: string
    conversationJson: string
    htmlReport: string
  }
  finalResults: any // Raw results data
}
```

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:357]()

### `ModelSelectionMatrix`

Multi-agent model configuration for pipeline mode.

**Configuration Matrix:**
Allows independent model selection for each pipeline agent:

| Agent | Purpose | Default Model |
|-------|---------|---------------|
| Annotation | Primary cell type identification | `anthropic/claude-sonnet-4.5` |
| Scoring | Quality evaluation | `openai/gpt-5.1` |
| Annotation Boost | Iterative refinement | `anthropic/claude-sonnet-4.5` |

**Features:**
- Per-agent model selection
- Temperature configuration per agent
- Reasoning effort per agent (for compatible models)
- Provider locking (OpenAI/Anthropic-only mode)
- Model tier indicators (performance/balanced/fast)

**State Management:**
Configuration stored in `useConfigStore.pipelineModels`:
```javascript
{
  annotation: { model, temperature, reasoningEffort },
  scoring: { model, temperature, reasoningEffort },
  annotationBoost: { model, temperature, reasoningEffort }
}
```

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:172-177]()

## Python Core Integration

The web application directly imports and executes Python analysis functions in the browser, providing identical functionality to the Python package.

```mermaid
graph LR
    subgraph "Browser Environment"
        WebPage["Next.js Page<br/>(pipeline/batch/agents)"]
        DynamicImport["Dynamic Import"]
        PythonFuncs["Python Functions<br/>(transpiled to JS)"]
        LLMUtils["llm_utils.js<br/>call_llm()"]
    end
    
    subgraph "Analysis Functions"
        RunBatch["runCASSIABatch"]
        RunPipeline["runCASSIAPipeline"]
        IterativeAnalysis["iterativeMarkerAnalysis"]
        ScoreBatch["scoreAnnotationBatch"]
        MergeAnns["mergeAnnotations"]
    end
    
    subgraph "LLM Providers"
        OpenRouter["OpenRouter API"]
        OpenAI["OpenAI API"]
        Anthropic["Anthropic API"]
        Custom["Custom APIs"]
    end
    
    WebPage --> DynamicImport
    DynamicImport --> PythonFuncs
    
    PythonFuncs --> RunBatch
    PythonFuncs --> RunPipeline
    PythonFuncs --> IterativeAnalysis
    PythonFuncs --> ScoreBatch
    PythonFuncs --> MergeAnns
    
    RunBatch --> LLMUtils
    RunPipeline --> LLMUtils
    IterativeAnalysis --> LLMUtils
    ScoreBatch --> LLMUtils
    MergeAnns --> LLMUtils
    
    LLMUtils --> OpenRouter
    LLMUtils --> OpenAI
    LLMUtils --> Anthropic
    LLMUtils --> Custom
```

### Dynamic Import Pattern

Analysis functions are imported dynamically to reduce initial bundle size and enable code splitting:

```javascript
// Pipeline page
const { runCASSIAPipeline } = await import('@/lib/cassia/runCASSIA_pipeline')

// Batch page
const { runCASSIABatch } = await import('@/lib/cassia/runCASSIA_batch.js')

// Annotation Boost page
import { iterativeMarkerAnalysis, generateSummaryReport } from '@/lib/cassia/annotationBoost'
```

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:72](), [docs/cassia_javascript/cassia-web/app/batch/page.tsx:125](), [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx:7]()

### Analysis Function Execution

All analysis functions follow a consistent callback pattern for progress tracking and logging:

```javascript
const config = {
  marker: fileData,
  apiKey,
  outputName,
  tissue,
  species,
  model,
  provider,
  customBaseUrl,
  maxWorkers,
  // Callbacks
  onProgress: (progressData) => {
    updateProgress(progressData.progress, progressData.step)
  },
  onLog: (message) => {
    addLog(message)
  },
  onComplete: (finalResults) => {
    setResults(finalResults)
  },
  onError: (error) => {
    console.error('Analysis error:', error)
    addLog(`❌ Error: ${error.message}`)
  }
}

const results = await runCASSIAPipeline(config)
```

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:75-112]()

### LLM API Integration

The `llm_utils.js` module handles all LLM API calls with provider-specific formatting:

**Provider Routing:**
```javascript
function call_llm(provider, model, messages, apiKey, config) {
  if (provider === 'openai' || provider.includes('api.openai.com')) {
    return callOpenAI(model, messages, apiKey, config)
  } else if (provider === 'anthropic' || provider.includes('anthropic.com')) {
    return callAnthropic(model, messages, apiKey, config)
  } else if (provider === 'openrouter' || provider.includes('openrouter.ai')) {
    return callOpenRouter(model, messages, apiKey, config)
  } else {
    // Custom provider with OpenAI-compatible API
    return callCustomProvider(provider, model, messages, apiKey, config)
  }
}
```

**Reasoning Effort Support:**
For GPT-5 models, the reasoning parameter enables extended thinking:
```javascript
if (reasoningEffort && model.includes('gpt-5')) {
  requestBody.reasoning_effort = reasoningEffort // 'low', 'medium', 'high'
}
```

**Sources:** [docs/cassia_javascript/cassia-web/app/page.tsx:183-223]()

## User Authentication and Data Persistence

### Supabase Integration

The application uses Supabase for user authentication and persistent storage of API keys.

**Database Schema:**
```sql
-- profiles table
CREATE TABLE profiles (
  id UUID PRIMARY KEY REFERENCES auth.users,
  email TEXT,
  full_name TEXT,
  avatar_url TEXT,
  created_at TIMESTAMP,
  updated_at TIMESTAMP
)

-- user_api_keys table
CREATE TABLE user_api_keys (
  id UUID PRIMARY KEY,
  user_id UUID REFERENCES auth.users,
  provider TEXT NOT NULL,
  api_key_encrypted TEXT NOT NULL,
  created_at TIMESTAMP,
  updated_at TIMESTAMP
)
```

**Sources:** [docs/cassia_javascript/cassia-web/lib/supabase/types.ts:1-50]()

### Authentication Flow

```mermaid
sequenceDiagram
    participant User
    participant AuthButton
    participant Supabase
    participant AuthStore
    participant ApiKeyStore
    
    User->>AuthButton: Click "Sign In"
    AuthButton->>Supabase: Redirect to OAuth
    Supabase->>User: Show provider selection
    User->>Supabase: Authenticate
    Supabase->>AuthStore: Store session
    AuthStore->>AuthStore: loadProfile()
    User->>ApiKeyStore: Click "Load API Keys"
    ApiKeyStore->>Supabase: Query user_api_keys
    Supabase->>ApiKeyStore: Return encrypted keys
    ApiKeyStore->>ApiKeyStore: Decrypt & store
    ApiKeyStore->>User: Keys loaded
```

**Sign In Implementation:**
```typescript
async function signIn() {
  const { data, error } = await supabase.auth.signInWithOAuth({
    provider: 'google',
    options: {
      redirectTo: `${window.location.origin}/auth/callback`
    }
  })
}
```

**Load API Keys:**
```typescript
async function loadApiKeys() {
  const { data: keys, error } = await supabase
    .from('user_api_keys')
    .select('*')
    .eq('user_id', user.id)
  
  for (const key of keys) {
    apiKeys[key.provider] = decrypt(key.api_key_encrypted)
  }
}
```

**Sources:** [docs/cassia_javascript/cassia-web/app/page.tsx:274-292](), [docs/cassia_javascript/cassia-web/components/dashboard/UserDashboard.tsx:1-50]()

### User Dashboard

Authenticated users can access a dashboard to manage stored API keys:

**Dashboard Features:**
- View all stored API keys by provider
- Add/update/delete API keys
- Test API key validity
- View account creation date
- Manage profile settings

**Component:** `UserDashboard` with embedded `ApiKeyManager` [docs/cassia_javascript/cassia-web/components/dashboard/UserDashboard.tsx:1-50]()

**Sources:** [docs/cassia_javascript/cassia-web/components/dashboard/UserDashboard.tsx:1-50]()

## File Processing and Validation

### CSV Parsing

The application supports three marker gene formats with automatic detection:

**Format Detection Logic:**
```javascript
function detectFormat(data) {
  const firstRow = data[0]
  const columns = Object.keys(firstRow)
  
  // Seurat format
  if (columns.includes('avg_log2FC') && columns.includes('p_val_adj')) {
    return 'seurat'
  }
  
  // Scanpy format
  if (columns.includes('names') && columns.includes('scores')) {
    return 'scanpy'
  }
  
  // Simplified format
  if (columns.includes('cluster') && columns.includes('marker')) {
    return 'simplified'
  }
  
  return 'unknown'
}
```

**CSV Parser Configuration:**
```javascript
Papa.parse(file, {
  header: true,
  skipEmptyLines: true,
  dynamicTyping: true, // Auto-convert numbers
  complete: (result) => {
    setCsvData(result.data)
  },
  error: (err) => {
    setError(`CSV parsing error: ${err.message}`)
  }
})
```

**Sources:** [docs/cassia_javascript/cassia-web/app/agents/scoring/page.tsx:63-84]()

### XLSX Support

Excel files are converted to CSV format using the `xlsx` library:

```javascript
import * as XLSX from 'xlsx'

function parseXLSX(file) {
  const workbook = XLSX.read(await file.arrayBuffer(), { type: 'array' })
  const sheetName = workbook.SheetNames[0]
  const worksheet = workbook.Sheets[sheetName]
  const jsonData = XLSX.utils.sheet_to_json(worksheet)
  return jsonData
}
```

### File Metadata Extraction

After parsing, the application extracts metadata for display:

```javascript
const metadata = {
  rowCount: data.length,
  clusterCount: new Set(data.map(row => row.cluster)).size,
  geneCount: new Set(data.map(row => row.gene || row.marker)).size,
  columns: Object.keys(data[0])
}
```

**Sources:** [docs/cassia_javascript/cassia-web/app/batch/page.tsx:115-175]()

## Error Handling and Validation

### Input Validation

All analysis pages validate required inputs before allowing execution:

```javascript
const canStartAnalysis = uploadedFile && fileData && apiKey && tissue && species

if (!canStartAnalysis) {
  return (
    <div className="text-sm text-muted-foreground space-y-1">
      <p>Please complete the following to start analysis:</p>
      <ul className="list-disc list-inside space-y-1">
        {!apiKey && <li>Set API key</li>}
        {!uploadedFile && <li>Upload marker data file</li>}
        {!tissue && <li>Enter tissue type</li>}
        {!species && <li>Enter species</li>}
      </ul>
    </div>
  )
}
```

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:337-347]()

### API Key Testing

Before running analysis, users can test their API keys:

```javascript
async function testApiKey() {
  setIsTestingApi(true)
  setTestResult(null)
  
  try {
    const result = await testApiKeyFn(provider, apiKey, customBaseUrl, model)
    
    if (result.success) {
      setTestResult('success')
      setTestMessage('API key is valid and working!')
    } else {
      setTestResult('error')
      setTestMessage(`API test failed: ${result.error}`)
    }
  } catch (error) {
    setTestResult('error')
    setTestMessage(`Connection failed: ${error.message}`)
  } finally {
    setIsTestingApi(false)
  }
}
```

**Test Request:**
The test makes a minimal API call to verify authentication:
```javascript
const testBody = {
  model: testModel,
  messages: [{ role: 'user', content: 'Hello' }],
  max_tokens: 5
}
```

**Sources:** [docs/cassia_javascript/cassia-web/app/page.tsx:135-245]()

### Analysis Error Handling

Analysis functions implement comprehensive error handling with user-friendly messages:

```javascript
try {
  const results = await runCASSIABatch(config)
  setResults(results)
  addLog('🎉 Analysis completed successfully!')
} catch (error) {
  console.error('Batch analysis error:', error)
  addLog(`❌ Error: ${error.message}`)
  updateProgress(0, 'Analysis failed')
  
  // Provide specific guidance based on error type
  if (error.message.includes('API key')) {
    addLog('💡 Tip: Check your API key and provider settings')
  } else if (error.message.includes('rate limit')) {
    addLog('💡 Tip: Reduce max_workers to avoid rate limits')
  }
}
```

**Sources:** [docs/cassia_javascript/cassia-web/app/batch/page.tsx:195-199]()

## Performance Optimization

### Code Splitting

Large components and analysis functions are lazy-loaded to reduce initial bundle size:

```javascript
// Lazy-load heavy components
const ContactDialog = dynamic(() => 
  import('@/components/ContactDialog').then(mod => mod.ContactDialog), 
  { ssr: false }
)

const ModelSelectionMatrix = dynamic(() => 
  import('@/components/ModelSelectionMatrix').then(mod => mod.ModelSelectionMatrix), 
  { ssr: false }
)

const ReportViewerModal = dynamic(() => 
  import('@/components/reports').then(mod => mod.ReportViewerModal), 
  { ssr: false }
)
```

**Sources:** [docs/cassia_javascript/cassia-web/app/page.tsx:20-24](), [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:20-24]()

### Model Settings Preloading

Model configuration is preloaded to avoid blocking user interactions:

```javascript
// Preload model settings on mount
useEffect(() => {
  loadModelSettings().then(setModelSettings).catch(console.error)
}, [])

// Use cached settings if available
const [modelSettings, setModelSettings] = useState<ModelSettings | null>(
  getCachedSettings()
)
```

**Sources:** [docs/cassia_javascript/cassia-web/app/page.tsx:103-105]()

### State Persistence

User preferences are persisted to localStorage to avoid re-configuration:

```javascript
// Zustand persist middleware
persist(
  (set, get) => ({
    // State and actions
  }),
  {
    name: 'cassia-api-key-store',
    storage: createJSONStorage(() => localStorage)
  }
)
```

**Persisted State:**
- API keys (encrypted in browser storage)
- Provider selection
- Model preferences
- Custom base URLs
- Analysis configuration

**Sources:** [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:1-100]()

## Analytics and Monitoring

The application includes Vercel Analytics for performance monitoring:

```typescript
import { Analytics } from "@vercel/analytics/next"

export default function RootLayout({ children }) {
  return (
    <html suppressHydrationWarning>
      <body>
        {children}
        <Analytics />
      </body>
    </html>
  )
}
```

**Tracked Metrics:**
- Page load times
- User interactions
- Analysis completion rates
- Error rates
- Geographic distribution

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/layout.tsx:1-41]()

---

**Related Pages:**
- For Python package implementation details, see [#4]()
- For R package and reticulate bridge, see [#5]()
- For web application architecture details, see [#6.1]()
- For UI component details, see [#6.2]()
- For user workflow guides, see [#6.3]()

---
# Web Application Architecture

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Test/156_input_validation/test_ensembl_markers.csv](Test/156_input_validation/test_ensembl_markers.csv)
- [Test/156_input_validation/test_entrez_markers.csv](Test/156_input_validation/test_entrez_markers.csv)
- [Test/156_input_validation/test_symbol_markers.csv](Test/156_input_validation/test_symbol_markers.csv)
- [docs/CASSIA-Benchmark/app/apple-icon.png](docs/CASSIA-Benchmark/app/apple-icon.png)
- [docs/CASSIA-Benchmark/app/favicon.ico](docs/CASSIA-Benchmark/app/favicon.ico)
- [docs/CASSIA-Benchmark/app/icon.png](docs/CASSIA-Benchmark/app/icon.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/apple-icon.png](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/apple-icon.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/favicon.ico](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/favicon.ico)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/icon.png](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/icon.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/layout.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/layout.tsx)
- [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx](docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx)
- [docs/cassia_javascript/cassia-web/app/agents/merging/page.tsx](docs/cassia_javascript/cassia-web/app/agents/merging/page.tsx)
- [docs/cassia_javascript/cassia-web/app/agents/scoring/page.tsx](docs/cassia_javascript/cassia-web/app/agents/scoring/page.tsx)
- [docs/cassia_javascript/cassia-web/app/apple-icon.png](docs/cassia_javascript/cassia-web/app/apple-icon.png)
- [docs/cassia_javascript/cassia-web/app/batch/page.tsx](docs/cassia_javascript/cassia-web/app/batch/page.tsx)
- [docs/cassia_javascript/cassia-web/app/favicon.ico](docs/cassia_javascript/cassia-web/app/favicon.ico)
- [docs/cassia_javascript/cassia-web/app/icon.png](docs/cassia_javascript/cassia-web/app/icon.png)
- [docs/cassia_javascript/cassia-web/app/layout.tsx](docs/cassia_javascript/cassia-web/app/layout.tsx)
- [docs/cassia_javascript/cassia-web/app/page.tsx](docs/cassia_javascript/cassia-web/app/page.tsx)
- [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx](docs/cassia_javascript/cassia-web/app/pipeline/page.tsx)
- [docs/cassia_javascript/cassia-web/components/auth/AuthProvider.tsx](docs/cassia_javascript/cassia-web/components/auth/AuthProvider.tsx)
- [docs/cassia_javascript/cassia-web/components/dashboard/UserDashboard.tsx](docs/cassia_javascript/cassia-web/components/dashboard/UserDashboard.tsx)
- [docs/cassia_javascript/cassia-web/lib/supabase/types.ts](docs/cassia_javascript/cassia-web/lib/supabase/types.ts)
- [docs/cassia_javascript/cassia-web/lib/utils/model-settings.ts](docs/cassia_javascript/cassia-web/lib/utils/model-settings.ts)
- [docs/cassia_javascript/cassia-web/lib/utils/storage-cleanup.ts](docs/cassia_javascript/cassia-web/lib/utils/storage-cleanup.ts)
- [docs/cassia_javascript/cassia-web/public/images/cassia-icon.png](docs/cassia_javascript/cassia-web/public/images/cassia-icon.png)

</details>



## Purpose and Scope

This document describes the technical architecture of the CASSIA web application, a Next.js-based browser interface for running single-cell RNA-seq analysis. It covers the frontend component structure, state management, Python core integration, authentication, and data flow patterns.

For information about the Python core that the web app executes, see [Python Package Structure](#4.1). For user-facing workflows and features, see [Web User Workflows](#6.3). For individual UI component details, see [Web UI Components](#6.2).

## High-Level Architecture Overview

The CASSIA web application is a modern full-stack Next.js application that provides a browser-based interface to the Python analysis core. It follows a three-tier architecture with clear separation between presentation, business logic, and data persistence.

```mermaid
graph TB
    subgraph "Client Tier - Browser"
        Pages["Next.js Pages<br/>(page.tsx files)"]
        Components["React Components<br/>(FileUpload, ApiKeyInput, etc.)"]
        Stores["Zustand Stores<br/>(useApiKeyStore, useAuthStore, etc.)"]
    end
    
    subgraph "Application Tier - Next.js Server"
        APIRoutes["API Routes<br/>(/api/*)"]
        ServerActions["Server Actions<br/>(Dynamic imports)"]
        PythonCore["Python Core Modules<br/>(lib/cassia/*)"]
    end
    
    subgraph "Data Tier - External Services"
        Supabase["Supabase<br/>(Auth + Storage)"]
        LLMProviders["LLM Providers<br/>(OpenRouter/OpenAI/Anthropic)"]
        Analytics["Vercel Analytics<br/>(Performance monitoring)"]
    end
    
    Pages --> Components
    Components --> Stores
    Pages --> ServerActions
    ServerActions --> PythonCore
    Stores --> Supabase
    PythonCore --> LLMProviders
    Pages --> Analytics
    
    APIRoutes --> Supabase
    APIRoutes --> PythonCore
```

**Sources:** [docs/cassia_javascript/cassia-web/app/layout.tsx:1-60](), [docs/cassia_javascript/cassia-web/app/page.tsx:1-100]()

## Technology Stack

The web application is built with modern web technologies chosen for performance, developer experience, and compatibility with the Python analysis core.

| Layer | Technology | Purpose |
|-------|-----------|---------|
| **Framework** | Next.js 14+ (App Router) | Server-side rendering, routing, API routes |
| **UI Library** | React 18+ | Component-based UI |
| **Language** | TypeScript | Type-safe development |
| **State Management** | Zustand | Lightweight global state |
| **Styling** | Tailwind CSS + shadcn/ui | Utility-first CSS + component library |
| **Python Integration** | Dynamic imports | Server-side Python execution |
| **Authentication** | Supabase Auth | User authentication & session management |
| **Database** | Supabase (PostgreSQL) | User profiles, API keys storage |
| **Analytics** | Vercel Analytics | Performance monitoring |
| **File Parsing** | PapaParse | Client-side CSV parsing |
| **Deployment** | Vercel | Serverless deployment |

**Sources:** [docs/cassia_javascript/cassia-web/app/layout.tsx:1-60](), [docs/cassia_javascript/cassia-web/app/page.tsx:1-100]()

## Application Structure and Routing

The web application follows Next.js App Router conventions with file-based routing. Each `page.tsx` file represents a route in the application.

```mermaid
graph LR
    Root["/"]
    Pipeline["/pipeline"]
    Batch["/batch"]
    AnnotationBoost["/agents/annotation-boost"]
    Scoring["/agents/scoring"]
    Merging["/agents/merging"]
    
    Root --> Pipeline
    Root --> Batch
    Root --> AnnotationBoost
    Root --> Scoring
    Root --> Merging
    
    Root -.implements.-> PageHomepage["app/page.tsx"]
    Pipeline -.implements.-> PagePipeline["app/pipeline/page.tsx"]
    Batch -.implements.-> PageBatch["app/batch/page.tsx"]
    AnnotationBoost -.implements.-> PageBoost["app/agents/annotation-boost/page.tsx"]
    Scoring -.implements.-> PageScoring["app/agents/scoring/page.tsx"]
    Merging -.implements.-> PageMerging["app/agents/merging/page.tsx"]
```

### Directory Structure

```
cassia-web/
├── app/                          # Next.js App Router pages
│   ├── layout.tsx               # Root layout with Analytics
│   ├── page.tsx                 # Homepage with navigation
│   ├── pipeline/
│   │   └── page.tsx            # Pipeline analysis mode
│   ├── batch/
│   │   └── page.tsx            # Batch processing mode
│   └── agents/
│       ├── annotation-boost/
│       │   └── page.tsx        # Annotation boost agent
│       ├── scoring/
│       │   └── page.tsx        # Scoring agent
│       └── merging/
│           └── page.tsx        # Merging agent
├── components/                  # Reusable React components
│   ├── ui/                     # shadcn/ui components
│   ├── auth/                   # Authentication components
│   ├── dashboard/              # Dashboard components
│   ├── FileUpload.tsx
│   ├── ApiKeyInput.tsx
│   ├── ProgressTracker.tsx
│   └── ResultsViewer.tsx
├── lib/                        # Utilities and core logic
│   ├── cassia/                # Python CASSIA modules (ported to JS/TS)
│   ├── stores/                # Zustand state stores
│   ├── supabase/              # Supabase client and types
│   └── utils/                 # Utility functions
└── public/                     # Static assets
```

**Sources:** [docs/cassia_javascript/cassia-web/app/page.tsx:1-50](), [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:1-50](), [docs/cassia_javascript/cassia-web/app/batch/page.tsx:1-50]()

## Component Architecture

The web application uses a layered component architecture with clear separation of concerns. Components are organized by function and reusability.

```mermaid
graph TB
    subgraph "Page Components (Routes)"
        HomePage["HomePage<br/>(app/page.tsx)"]
        PipelinePage["PipelinePage<br/>(app/pipeline/page.tsx)"]
        BatchPage["BatchPage<br/>(app/batch/page.tsx)"]
        AgentPages["Agent Pages<br/>(app/agents/*/page.tsx)"]
    end
    
    subgraph "Layout Components"
        RootLayout["RootLayout<br/>(app/layout.tsx)"]
        Header["Header<br/>(inline in pages)"]
        Footer["Footer<br/>(inline in pages)"]
    end
    
    subgraph "Feature Components"
        FileUpload["FileUpload<br/>(components/FileUpload.tsx)"]
        ApiKeyInput["ApiKeyInput<br/>(components/ApiKeyInput.tsx)"]
        ProgressTracker["ProgressTracker<br/>(components/ProgressTracker.tsx)"]
        ResultsViewer["ResultsViewer<br/>(components/ResultsViewer.tsx)"]
        AgentModelSelector["AgentModelSelector<br/>(components/AgentModelSelector.tsx)"]
    end
    
    subgraph "Auth Components"
        AuthButton["AuthButton<br/>(components/auth/AuthButton.tsx)"]
        AuthProvider["AuthProvider<br/>(components/auth/AuthProvider.tsx)"]
        LoadApiKeysButton["LoadApiKeysButton<br/>(components/LoadApiKeysButton.tsx)"]
    end
    
    subgraph "Dashboard Components"
        UserDashboard["UserDashboard<br/>(components/dashboard/UserDashboard.tsx)"]
        ApiKeyManager["ApiKeyManager<br/>(components/dashboard/ApiKeyManager.tsx)"]
    end
    
    subgraph "UI Primitives (shadcn/ui)"
        Button["Button"]
        Card["Card"]
        Input["Input"]
        Select["Select"]
    end
    
    RootLayout --> HomePage
    RootLayout --> PipelinePage
    RootLayout --> BatchPage
    RootLayout --> AgentPages
    
    PipelinePage --> FileUpload
    PipelinePage --> ApiKeyInput
    PipelinePage --> ProgressTracker
    PipelinePage --> ResultsViewer
    
    BatchPage --> FileUpload
    BatchPage --> ApiKeyInput
    BatchPage --> ProgressTracker
    
    AgentPages --> AgentModelSelector
    AgentPages --> ApiKeyInput
    
    HomePage --> AuthButton
    HomePage --> LoadApiKeysButton
    HomePage --> UserDashboard
    
    AuthButton --> AuthProvider
    UserDashboard --> ApiKeyManager
    
    FileUpload --> Button
    ApiKeyInput --> Input
    ResultsViewer --> Card
```

### Key Component Responsibilities

| Component | File | Responsibility |
|-----------|------|----------------|
| `FileUpload` | `components/FileUpload.tsx` | Handles CSV/XLSX file uploads, parsing, and validation |
| `ApiKeyInput` | `components/ApiKeyInput.tsx` | Provider/model selection and API key configuration |
| `ProgressTracker` | `components/ProgressTracker.tsx` | Real-time progress display during analysis |
| `ResultsViewer` | `components/ResultsViewer.tsx` | Display analysis results and download links |
| `AgentModelSelector` | `components/AgentModelSelector.tsx` | Model selection for individual agent pages |
| `AuthButton` | `components/auth/AuthButton.tsx` | Sign in/sign out button with user menu |
| `UserDashboard` | `components/dashboard/UserDashboard.tsx` | User account management interface |
| `ApiKeyManager` | `components/dashboard/ApiKeyManager.tsx` | CRUD operations for stored API keys |

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:1-500](), [docs/cassia_javascript/cassia-web/app/batch/page.tsx:1-500](), [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx:1-500]()

## State Management with Zustand

The application uses Zustand for lightweight, performant global state management. State is organized into domain-specific stores that can be accessed from any component.

```mermaid
graph TB
    subgraph "Zustand Stores"
        ApiKeyStore["useApiKeyStore<br/>(lib/stores/api-key-store.ts)"]
        AuthStore["useAuthStore<br/>(lib/stores/auth-store.ts)"]
        ConfigStore["useConfigStore<br/>(lib/stores/config-store.ts)"]
        AnalysisStore["useAnalysisStore<br/>(lib/stores/analysis-store.ts)"]
    end
    
    subgraph "Store Contents"
        ApiKeyData["• apiKeys: Record<Provider, string><br/>• provider: Provider<br/>• model: string<br/>• customBaseUrl: string<br/>• reasoningEffort: ReasoningEffort"]
        
        AuthData["• user: User | null<br/>• profile: Profile | null<br/>• session: Session | null<br/>• isAuthenticated: boolean"]
        
        ConfigData["• outputName: string<br/>• tissue: string<br/>• species: string<br/>• maxWorkers: number<br/>• scoreThreshold: number<br/>• pipelineModels: ModelConfig"]
        
        AnalysisData["• uploadedFile: File | null<br/>• fileData: any[]<br/>• isRunning: boolean<br/>• progress: number<br/>• logs: string[]<br/>• results: any"]
    end
    
    ApiKeyStore --> ApiKeyData
    AuthStore --> AuthData
    ConfigStore --> ConfigData
    AnalysisStore --> AnalysisData
    
    Components["React Components"] --> ApiKeyStore
    Components --> AuthStore
    Components --> ConfigStore
    Components --> AnalysisStore
    
    ApiKeyStore --> Supabase["Supabase Storage"]
    AuthStore --> Supabase
```

### Store Responsibilities

| Store | Purpose | Key State | Persistence |
|-------|---------|-----------|-------------|
| `useApiKeyStore` | API key and model configuration | API keys per provider, current provider, model, custom base URL | LocalStorage + Supabase |
| `useAuthStore` | Authentication state | User, profile, session, authentication status | Supabase session |
| `useConfigStore` | Analysis configuration | Output name, tissue, species, model configs | LocalStorage |
| `useAnalysisStore` | Analysis execution state | File data, progress, logs, results | Memory only |

### Store Access Pattern

```typescript
// In any component
const { apiKey, provider, setApiKey } = useApiKeyStore()
const { user, isAuthenticated } = useAuthStore()
const { tissue, species, setAnalysisConfig } = useConfigStore()
const { isRunning, progress, addLog } = useAnalysisStore()
```

**Sources:** [docs/cassia_javascript/cassia-web/app/page.tsx:10-50](), [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:15-70](), [docs/cassia_javascript/cassia-web/app/batch/page.tsx:15-75]()

## Python Core Integration

The web application integrates with the Python CASSIA analysis core through dynamic imports at runtime. This allows the browser-based interface to execute the same analysis logic as the Python and R packages.

```mermaid
graph TB
    subgraph "Web Frontend"
        UserAction["User Clicks 'Start Analysis'"]
        PageComponent["Page Component<br/>(e.g., pipeline/page.tsx)"]
        StateUpdate["Update Analysis State<br/>(useAnalysisStore)"]
    end
    
    subgraph "Next.js Server Runtime"
        DynamicImport["Dynamic Import<br/>await import('@/lib/cassia/...')"]
        PythonModule["Python Module (Transpiled)<br/>(lib/cassia/runCASSIA_pipeline.js)"]
        CoreFunctions["Core Functions<br/>• runCASSIAPipeline()<br/>• runCASSIABatch()<br/>• iterativeMarkerAnalysis()"]
    end
    
    subgraph "Analysis Execution"
        LLMCall["call_llm()<br/>(lib/cassia/llm_utils.js)"]
        AgentLogic["Agent Logic<br/>• Annotation<br/>• Validation<br/>• Scoring<br/>• Boost"]
        ProviderAPI["LLM Provider API<br/>(OpenRouter/OpenAI/etc.)"]
    end
    
    subgraph "Results Processing"
        ResultGen["Generate Results<br/>• CSV data<br/>• HTML reports<br/>• JSON conversations"]
        StateReturn["Return to Frontend<br/>(setResults)"]
    end
    
    UserAction --> PageComponent
    PageComponent --> StateUpdate
    PageComponent --> DynamicImport
    DynamicImport --> PythonModule
    PythonModule --> CoreFunctions
    CoreFunctions --> LLMCall
    CoreFunctions --> AgentLogic
    LLMCall --> ProviderAPI
    AgentLogic --> LLMCall
    CoreFunctions --> ResultGen
    ResultGen --> StateReturn
    StateReturn --> PageComponent
```

### Integration Points

The web application dynamically imports Python modules that have been transpiled to JavaScript/TypeScript:

**Pipeline Analysis:**
```typescript
// app/pipeline/page.tsx:72-115
const { runCASSIAPipeline } = await import('@/lib/cassia/runCASSIA_pipeline')
const results = await runCASSIAPipeline(pipelineConfig)
```

**Batch Processing:**
```typescript
// app/batch/page.tsx:125-200
const { runCASSIABatch } = await import('@/lib/cassia/runCASSIA_batch.js')
const results = await runCASSIABatch(config)
```

**Annotation Boost:**
```typescript
// app/agents/annotation-boost/page.tsx:424-450
const { iterativeMarkerAnalysis, generateSummaryReport } = 
  await import('@/lib/cassia/annotationBoost')
const results = await iterativeMarkerAnalysis(...)
```

**Scoring:**
```typescript
// app/agents/scoring/page.tsx:167-200
const { scoreAnnotationBatch } = await import('@/lib/cassia/scoring')
const result = await scoreAnnotationBatch(...)
```

**Merging:**
```typescript
// app/agents/merging/page.tsx:232-272
const { mergeAnnotations, mergeAnnotationsAll } = 
  await import('@/lib/cassia/mergingAnnotation')
const result = await mergeAnnotations(...)
```

### Callback Pattern for Progress Updates

Analysis functions accept callback functions to report progress back to the UI:

```typescript
const results = await runCASSIAPipeline({
  // ... configuration ...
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
    addLog(`❌ Error: ${error.message}`)
  }
})
```

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:65-125](), [docs/cassia_javascript/cassia-web/app/batch/page.tsx:112-200](), [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx:375-457]()

## Authentication and Data Persistence

The web application uses Supabase for authentication and persistent storage of user data and API keys.

```mermaid
graph TB
    subgraph "Client Components"
        AuthButton["AuthButton<br/>(components/auth/AuthButton.tsx)"]
        LoadApiKeysButton["LoadApiKeysButton<br/>(components/LoadApiKeysButton.tsx)"]
        UserDashboard["UserDashboard<br/>(components/dashboard/UserDashboard.tsx)"]
        ApiKeyManager["ApiKeyManager<br/>(components/dashboard/ApiKeyManager.tsx)"]
    end
    
    subgraph "Zustand Stores"
        AuthStore["useAuthStore"]
        ApiKeyStore["useApiKeyStore"]
    end
    
    subgraph "Supabase Client"
        SupabaseAuth["Supabase Auth<br/>(lib/supabase/client.ts)"]
    end
    
    subgraph "Supabase Database"
        ProfilesTable["profiles table<br/>• id: uuid<br/>• email: string<br/>• full_name: string<br/>• created_at: timestamp"]
        
        ApiKeysTable["api_keys table<br/>• id: uuid<br/>• user_id: uuid<br/>• provider: string<br/>• encrypted_key: string<br/>• custom_base_url: string<br/>• created_at: timestamp"]
    end
    
    AuthButton --> AuthStore
    AuthStore --> SupabaseAuth
    SupabaseAuth --> ProfilesTable
    
    LoadApiKeysButton --> ApiKeyStore
    ApiKeyStore --> SupabaseAuth
    SupabaseAuth --> ApiKeysTable
    
    UserDashboard --> AuthStore
    UserDashboard --> ApiKeyManager
    ApiKeyManager --> ApiKeyStore
```

### Authentication Flow

1. **Sign In/Sign Up:**
   - User clicks "Sign In" button in header
   - `AuthButton` component triggers Supabase Auth flow
   - Supabase sends magic link email
   - User confirms email
   - Session stored in `useAuthStore`

2. **Session Management:**
   - `AuthProvider` component wraps the app
   - Automatically restores session on page load
   - Updates `useAuthStore` with user data

3. **API Key Storage:**
   - User configures API keys on dashboard
   - Keys encrypted and stored in Supabase
   - Can be loaded on any device after sign-in
   - Falls back to LocalStorage if not authenticated

### Database Schema

The application uses the following Supabase tables:

| Table | Columns | Purpose |
|-------|---------|---------|
| `profiles` | `id`, `email`, `full_name`, `avatar_url`, `created_at`, `updated_at` | User profile information |
| `api_keys` | `id`, `user_id`, `provider`, `encrypted_key`, `custom_base_url`, `is_primary`, `created_at`, `updated_at` | Stored API keys per user |

**Sources:** [docs/cassia_javascript/cassia-web/lib/supabase/types.ts:1-120](), [docs/cassia_javascript/cassia-web/components/dashboard/UserDashboard.tsx:1-50](), [docs/cassia_javascript/cassia-web/app/page.tsx:10-100]()

## User Workflow: Pipeline Analysis

This diagram shows the complete flow for running a pipeline analysis, mapping user actions to code execution.

```mermaid
sequenceDiagram
    participant User
    participant HomePage as "HomePage<br/>(app/page.tsx)"
    participant PipelinePage as "PipelinePage<br/>(app/pipeline/page.tsx)"
    participant ApiKeyInput as "ApiKeyInput<br/>(components/ApiKeyInput.tsx)"
    participant FileUpload as "FileUpload<br/>(components/FileUpload.tsx)"
    participant ApiKeyStore as "useApiKeyStore"
    participant ConfigStore as "useConfigStore"
    participant AnalysisStore as "useAnalysisStore"
    participant PythonCore as "runCASSIAPipeline<br/>(lib/cassia/runCASSIA_pipeline.js)"
    participant LLM as "LLM Provider API"
    
    User->>HomePage: Navigate to homepage
    HomePage->>User: Display navigation options
    User->>HomePage: Click "Run CASSIA Pipeline"
    HomePage->>PipelinePage: Navigate to /pipeline
    
    PipelinePage->>ApiKeyStore: Load API key state
    PipelinePage->>ConfigStore: Load configuration
    PipelinePage->>User: Render pipeline page
    
    User->>ApiKeyInput: Configure API key
    ApiKeyInput->>ApiKeyStore: setApiKey(key, provider)
    ApiKeyStore->>ApiKeyInput: Confirm saved
    
    User->>FileUpload: Upload marker data CSV
    FileUpload->>AnalysisStore: setUploadedFile(file, data)
    AnalysisStore->>FileUpload: Confirm uploaded
    
    User->>PipelinePage: Configure tissue/species
    PipelinePage->>ConfigStore: setAnalysisConfig({tissue, species})
    
    User->>PipelinePage: Click "Start Pipeline Analysis"
    PipelinePage->>AnalysisStore: startAnalysis()
    PipelinePage->>PythonCore: await runCASSIAPipeline(config)
    
    loop For each cluster
        PythonCore->>LLM: call_llm(annotationPrompt)
        LLM->>PythonCore: Return annotation
        PythonCore->>LLM: call_llm(validationPrompt)
        LLM->>PythonCore: Return validation
        PythonCore->>LLM: call_llm(scoringPrompt)
        LLM->>PythonCore: Return score
        PythonCore->>AnalysisStore: onProgress(progressData)
        AnalysisStore->>PipelinePage: Update progress bar
    end
    
    PythonCore->>PythonCore: Generate reports
    PythonCore->>PipelinePage: Return results
    PipelinePage->>AnalysisStore: setResults(results)
    AnalysisStore->>PipelinePage: Update state
    PipelinePage->>User: Display results + download links
    
    User->>PipelinePage: Click "Download CSV"
    PipelinePage->>User: Trigger file download
```

**Sources:** [docs/cassia_javascript/cassia-web/app/page.tsx:1-800](), [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:1-500]()

## Page-Specific Architectures

### Homepage Architecture

The homepage serves as the main entry point and navigation hub.

**Key Features:**
- API key configuration modal
- Navigation to analysis modes (Pipeline, Batch, Agents)
- Quick start guide
- Documentation links
- User authentication status
- Dashboard access for authenticated users

**State Dependencies:**
- `useApiKeyStore` - Global API key state
- `useAuthStore` - User authentication status
- `useConfigStore` - Model preferences

**Dynamic Components:**
- `ContactDialog` - Lazy loaded contact form
- `UserDashboard` - Lazy loaded user settings

**Sources:** [docs/cassia_javascript/cassia-web/app/page.tsx:1-1200]()

### Pipeline Page Architecture

The pipeline page orchestrates the complete CASSIA analysis workflow.

**Analysis Flow:**
1. File upload and parsing
2. Model selection (annotation, scoring, boost)
3. Configuration (tissue, species, thresholds)
4. Pipeline execution with progress tracking
5. Results display and download

**Key Components:**
- `ApiKeyInput` - Provider/model configuration
- `ModelSelectionMatrix` - Per-agent model selection (lazy loaded)
- `FileUpload` - CSV/XLSX file handling
- `ProgressTracker` - Real-time progress display
- `ResultsViewer` - Results summary
- `ResultsDownloader` - File download management (lazy loaded)

**Python Integration:**
- Imports `runCASSIAPipeline` from `lib/cassia/runCASSIA_pipeline.js`
- Executes: Annotation → Validation → Scoring → Boost (if needed) → Merging (optional)

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:1-500]()

### Batch Page Architecture

The batch page provides parallel processing for large datasets.

**Key Differences from Pipeline:**
- Simpler model selection (single model for all agents)
- Performance vs Balanced mode shortcuts
- No automatic boost or merging
- Parallel execution with `max_workers` configuration

**Additional Configuration:**
- `nGenes` - Number of marker genes per cluster
- `rankingMethod` - Gene ranking strategy
- `validatorInvolvement` - Validation strictness

**Python Integration:**
- Imports `runCASSIABatch` from `lib/cassia/runCASSIA_batch.js`
- Parallel execution across clusters

**Sources:** [docs/cassia_javascript/cassia-web/app/batch/page.tsx:1-700]()

### Agent Pages Architecture

Individual agent pages provide focused interfaces for specialized analysis tasks.

**Annotation Boost Page:**
- Requires conversation history CSV + marker data CSV
- Cluster selection from conversation history
- Iterative analysis with breadth/depth strategies
- Real-time console output display

**Scoring Page:**
- Batch scoring of existing annotations
- Quality evaluation with 0-100 scale
- Parallel processing with progress tracking

**Merging Page:**
- Groups similar cell types hierarchically
- Three detail levels: broad, detailed, very_detailed
- Option to process all levels in parallel

**Common Pattern:**
All agent pages share:
- `AgentModelSelector` component for model configuration
- API key management with test/load functionality
- File upload with validation
- Progress tracking
- Results download

**Sources:** [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx:1-700](), [docs/cassia_javascript/cassia-web/app/agents/scoring/page.tsx:1-500](), [docs/cassia_javascript/cassia-web/app/agents/merging/page.tsx:1-650]()

## Error Handling and Resilience

The application implements multiple layers of error handling:

| Layer | Strategy | Implementation |
|-------|----------|----------------|
| **Component Level** | Error boundaries | `ErrorBoundary` component wraps critical sections |
| **State Level** | Try-catch blocks | Store actions wrapped in error handlers |
| **API Level** | Retry logic | Python core includes exponential backoff |
| **User Level** | Error messages | Toast notifications and inline error displays |

**Sources:** [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx:14-25]()

## Performance Optimizations

The application employs several performance optimization techniques:

1. **Code Splitting:**
   - Dynamic imports for heavy components (`ContactDialog`, `UserDashboard`, `ReportViewerModal`)
   - Lazy loading of Python modules (only imported when needed)

2. **State Optimization:**
   - Zustand's selector pattern prevents unnecessary re-renders
   - Memoization of expensive computations

3. **File Processing:**
   - Client-side CSV parsing (reduces server load)
   - Streaming file reads for large files

4. **Caching:**
   - Model settings cached after first load
   - API keys persisted in LocalStorage + Supabase

5. **Analytics:**
   - Vercel Analytics for performance monitoring
   - Speed Insights for Core Web Vitals tracking

**Sources:** [docs/cassia_javascript/cassia-web/app/layout.tsx:1-60](), [docs/cassia_javascript/cassia-web/app/page.tsx:19-22]()

---
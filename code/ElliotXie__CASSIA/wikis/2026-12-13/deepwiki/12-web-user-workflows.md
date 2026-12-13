# Web User Workflows

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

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
- [docs/cassia_javascript/cassia-web/app/page.tsx](docs/cassia_javascript/cassia-web/app/page.tsx)
- [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx](docs/cassia_javascript/cassia-web/app/pipeline/page.tsx)
- [docs/cassia_javascript/cassia-web/components/auth/AuthProvider.tsx](docs/cassia_javascript/cassia-web/components/auth/AuthProvider.tsx)
- [docs/cassia_javascript/cassia-web/components/dashboard/UserDashboard.tsx](docs/cassia_javascript/cassia-web/components/dashboard/UserDashboard.tsx)
- [docs/cassia_javascript/cassia-web/lib/supabase/types.ts](docs/cassia_javascript/cassia-web/lib/supabase/types.ts)
- [docs/cassia_javascript/cassia-web/lib/utils/storage-cleanup.ts](docs/cassia_javascript/cassia-web/lib/utils/storage-cleanup.ts)
- [docs/cassia_javascript/cassia-web/public/images/cassia-icon.png](docs/cassia_javascript/cassia-web/public/images/cassia-icon.png)

</details>



## Purpose and Scope

This document provides step-by-step guides for using the CASSIA web interface at cassia.bio. It covers the complete user journey from initial setup through running analyses and using specialized agents. For technical implementation details of the web application, see [Web Application Architecture](#6.1). For information about specific UI components, see [Web UI Components](#6.2).

This page is organized by workflow type: initial configuration, the two primary analysis modes (Pipeline and Batch), and optional agent pages for specialized tasks.

---

## Initial Setup Workflow

All analysis workflows begin with API key configuration. The homepage provides a centralized entry point for setting up authentication.

### API Key Configuration

```mermaid
flowchart TD
    Start["User visits cassia.bio"] --> CheckKey{"API Key<br/>configured?"}
    CheckKey -->|No| ClickConfig["Click 'Configure API Key'<br/>button in header"]
    CheckKey -->|Yes| Navigate["Navigate to analysis mode"]
    
    ClickConfig --> Modal["API Key Modal Opens"]
    Modal --> SelectProvider["Select Provider:<br/>OpenRouter, OpenAI,<br/>Anthropic, or Custom"]
    
    SelectProvider --> EnterKey["Enter API Key"]
    EnterKey --> SelectModel["Select Model<br/>(auto-populated list)"]
    
    SelectModel --> OptionalTest["Optional: Test API Key"]
    OptionalTest --> TestCall["Makes test LLM call"]
    TestCall --> TestResult{"Test<br/>successful?"}
    
    TestResult -->|Yes| ShowSuccess["Green checkmark:<br/>'API key is valid'"]
    TestResult -->|No| ShowError["Red X: Error message"]
    
    ShowSuccess --> SaveKey["Click 'Save' button"]
    ShowError --> EnterKey
    
    SaveKey --> StoreLocal["Stores in localStorage<br/>via useApiKeyStore"]
    StoreLocal --> OptionalSupabase{"User<br/>authenticated?"}
    
    OptionalSupabase -->|Yes| SaveCloud["Optionally save to<br/>Supabase for sync"]
    OptionalSupabase -->|No| Navigate
    SaveCloud --> Navigate
```

**Sources:** [app/page.tsx:79-515]()

The API key configuration modal is accessible from every page via the header. The modal includes:

| Feature | Location | Purpose |
|---------|----------|---------|
| Provider Selection | Radio buttons | Choose between OpenRouter, OpenAI, Anthropic, or custom endpoints |
| Model Dropdown | Select input | Auto-populated based on provider from `model_settings.json` |
| API Key Input | Password field | Masked input for security |
| Test Button | Action button | Validates key with test API call |
| Custom Provider Presets | Dropdown (custom only) | Pre-configured endpoints for DeepSeek, Qwen, Kimi, SiliconFlow, MiniMax, Zhipu AI |

**Sources:** [app/page.tsx:23-77](), [app/page.tsx:135-245]()

### User Dashboard (Optional)

Authenticated users can access a dashboard to manage saved API keys:

```mermaid
flowchart LR
    Login["User signs in<br/>via AuthButton"] --> Dashboard["Click 'Dashboard'<br/>button in header"]
    Dashboard --> Modal["UserDashboard modal"]
    Modal --> View["View saved API keys"]
    View --> LoadKeys["Click 'Load from Account'"]
    LoadKeys --> Fetch["Fetches from Supabase<br/>user_settings table"]
    Fetch --> Populate["Auto-populates API key<br/>fields across pages"]
```

**Sources:** [app/page.tsx:330-340](), [components/dashboard/UserDashboard.tsx:1-50]()

---

## Pipeline Workflow

The Pipeline page (`/pipeline`) provides a complete end-to-end analysis with automatic quality scoring, boost analysis for low-scoring clusters, and optional merging.

### Pipeline Page Flow

```mermaid
stateDiagram-v2
    [*] --> APIConfig: Load /pipeline
    APIConfig --> FileUpload: API key configured
    FileUpload --> AnalysisConfig: File uploaded
    AnalysisConfig --> ModelMatrix: Basic config set
    ModelMatrix --> StartAnalysis: Agent models selected
    
    state StartAnalysis {
        [*] --> ValidateInputs
        ValidateInputs --> RunPipeline: All required fields present
        RunPipeline --> [*]
    }
    
    StartAnalysis --> RunningAnalysis
    
    state RunningAnalysis {
        [*] --> Annotation
        Annotation --> Validation
        Validation --> Formatting
        Formatting --> Scoring
        Scoring --> CheckScores
        CheckScores --> Boost: Low scores
        CheckScores --> Merging: High scores
        Boost --> Merging
        Merging --> GenerateReports
        GenerateReports --> [*]
    }
    
    RunningAnalysis --> ResultsView
    ResultsView --> DownloadFiles
    DownloadFiles --> [*]
```

**Sources:** [app/pipeline/page.tsx:26-124]()

### Step-by-Step Pipeline Execution

**Step 1: API Configuration**

The `ApiKeyInput` component is displayed at the top of the page. Users must complete this before proceeding.

**Sources:** [app/pipeline/page.tsx:170]()

**Step 2: Model Selection Matrix**

For OpenRouter, OpenAI, and Anthropic providers, a `ModelSelectionMatrix` allows per-agent model configuration:

```mermaid
graph TB
    Matrix["ModelSelectionMatrix Component"]
    Matrix --> Ann["Annotation Agent<br/>Row with model dropdown"]
    Matrix --> Score["Scoring Agent<br/>Row with model dropdown"]
    Matrix --> Boost["Annotation Boost Agent<br/>Row with model dropdown"]
    
    Ann --> AnnTemp["Temperature: 0"]
    Score --> ScoreTemp["Temperature: 0"]
    Boost --> BoostTemp["Temperature: 0"]
    
    AnnTemp --> Store["Stores in useConfigStore<br/>pipelineModels state"]
    ScoreTemp --> Store
    BoostTemp --> Store
```

**Sources:** [app/pipeline/page.tsx:172-177]()

**Step 3: File Upload**

The `FileUpload` component accepts:
- CSV or XLSX files
- Seurat `FindAllMarkers` format
- Scanpy `rank_genes_groups` format
- Simplified two-column format

Upon upload, the component:
1. Parses the file using `papaparse` or `xlsx`
2. Validates required columns
3. Extracts metadata (row count, cluster count, gene count)
4. Stores data in `useAnalysisStore`

**Sources:** [app/pipeline/page.tsx:180-189]()

**Step 4: Analysis Configuration**

Required fields:

| Field | Type | Purpose |
|-------|------|---------|
| Output Name | Text input | Prefix for result files |
| Tissue Type | Text input | Biological context (e.g., "large_intestine") |
| Species | Text input | Organism (e.g., "human") |

**Sources:** [app/pipeline/page.tsx:197-221]()

Advanced options (collapsible):

| Field | Default | Range | Purpose |
|-------|---------|-------|---------|
| Score Threshold | 75 | 0-100 | Triggers boost for clusters below this score |
| Max Workers | 4 | 1-8 | Parallel processing threads |
| Merge Annotations | false | boolean | Enable hierarchical grouping |
| Max Retries | 1 | 1-5 | API call retry attempts |
| Boost Iterations | 5 | 1-10 | Max iterations for boost analysis |
| Boost Search Strategy | breadth | breadth/depth | Gene exploration strategy |

**Sources:** [app/pipeline/page.tsx:237-315]()

**Step 5: Start Analysis**

Clicking "Start Pipeline Analysis" triggers `handleStartAnalysis`:

```mermaid
sequenceDiagram
    participant User
    participant Button as Start Button
    participant Handler as handleStartAnalysis
    participant Orchestrator as runCASSIAPipeline
    participant Store as useAnalysisStore
    
    User->>Button: Click
    Button->>Handler: Validate inputs
    Handler->>Store: startAnalysis()
    Handler->>Orchestrator: Dynamic import
    Orchestrator->>Store: updateProgress(5, "Preparing...")
    Orchestrator->>Orchestrator: Run annotation
    Orchestrator->>Store: updateProgress(40, "Annotating...")
    Orchestrator->>Orchestrator: Run scoring
    Orchestrator->>Store: updateProgress(60, "Scoring...")
    Orchestrator->>Orchestrator: Conditional boost
    Orchestrator->>Store: updateProgress(80, "Boosting...")
    Orchestrator->>Orchestrator: Optional merging
    Orchestrator->>Store: updateProgress(95, "Merging...")
    Orchestrator->>Handler: Return results
    Handler->>Store: setResults()
    Store->>User: Display ResultsViewer
```

**Sources:** [app/pipeline/page.tsx:65-123]()

**Step 6: Monitor Progress**

The `ProgressTracker` component displays real-time status:
- Progress bar (0-100%)
- Current step description
- Log messages with timestamps
- Scrollable console output

**Sources:** [app/pipeline/page.tsx:354]()

**Step 7: Download Results**

The `ResultsDownloader` component provides:
- Summary CSV download button
- Full results CSV download button
- Conversation JSON download button
- Interactive HTML report viewer (optional)

**Sources:** [app/pipeline/page.tsx:360-367]()

---

## Batch Processing Workflow

The Batch page (`/batch`) focuses on parallel processing of multiple clusters with a single model configuration.

### Batch vs Pipeline Comparison

| Feature | Batch | Pipeline |
|---------|-------|----------|
| Model Selection | Single model for all | Per-agent models |
| Quality Scoring | Optional | Automatic |
| Annotation Boost | Manual (separate page) | Automatic if score < threshold |
| Merging | Manual (separate page) | Optional in pipeline |
| Use Case | Quick annotation | Complete analysis |

### Batch Page Flow

```mermaid
flowchart TD
    Start["Navigate to /batch"] --> APIConfig["Configure API Key"]
    APIConfig --> QuickMode{"Using<br/>OpenRouter?"}
    
    QuickMode -->|Yes| ModeSelect["Select Quick Mode:<br/>Performance or Balanced"]
    QuickMode -->|No| ModelDropdown["Select model from dropdown"]
    
    ModeSelect --> Performance["Performance Mode:<br/>claude-sonnet-4.5"]
    ModeSelect --> Balanced["Balanced Mode:<br/>gemini-2.5-flash"]
    
    Performance --> FileUp["Upload marker file"]
    Balanced --> FileUp
    ModelDropdown --> FileUp
    
    FileUp --> BasicConfig["Set tissue, species,<br/>output name"]
    BasicConfig --> AdvancedOpt["Optional: Advanced options"]
    
    AdvancedOpt --> RankMethod["Ranking Method:<br/>avg_log2FC, p_val, etc."]
    AdvancedOpt --> NumGenes["Number of Genes: 50"]
    AdvancedOpt --> Validator["Validator: v1 (moderate)"]
    
    RankMethod --> StartBatch["Click 'Start Batch Analysis'"]
    NumGenes --> StartBatch
    Validator --> StartBatch
    
    StartBatch --> Execute["runCASSIABatch execution"]
    Execute --> Progress["Real-time progress tracking"]
    Progress --> Results["ResultsViewer display"]
    Results --> Download["Download CSV files"]
```

**Sources:** [app/batch/page.tsx:27-200]()

### Quick Model Selection (OpenRouter Only)

The Batch page features a visual quick selection for common use cases:

**Performance Mode:**
- Pre-selects: `anthropic/claude-sonnet-4.5`
- Badges: "high quality", "medium speed", "$high cost"
- Use case: Complex or critical analyses

**Balanced Mode:**
- Pre-selects: `google/gemini-2.5-flash`
- Badges: "medium quality", "fast speed", "$low cost"
- Use case: Routine processing or large datasets

**Sources:** [app/batch/page.tsx:266-376]()

### Batch Configuration Options

| Category | Field | Default | Options |
|----------|-------|---------|---------|
| Model | Model Selection | gemini-2.5-flash | Provider-specific list |
| Model | Reasoning Effort | null | low/medium/high (GPT-5 only) |
| Processing | Max Workers | 4 | 1-8 |
| Processing | Max Retries | 1 | 1-5 |
| Data | Number of Genes | 50 | Integer |
| Data | Ranking Method | avg_log2FC | avg_log2FC, p_val, pct.1, pct.2 |
| Validation | Validator Involvement | v1 | v0 (strict), v1 (moderate) |
| Format | Format Type | auto | auto, seurat, scanpy, simple |

**Sources:** [app/batch/page.tsx:74-79](), [app/batch/page.tsx:433-600]()

### Batch Execution Details

When "Start Batch Analysis" is clicked:

1. **Validation**: Checks for API key, uploaded file, tissue, and species
2. **Import**: Dynamic import of `runCASSIABatch` function
3. **Configuration**: Assembles config object with all parameters
4. **Execution**: Runs annotation with parallel processing
5. **Progress**: Updates every cluster completion
6. **Results**: Returns CSV data in memory for download

**Sources:** [app/batch/page.tsx:112-200]()

---

## Optional Agent Workflows

After running Pipeline or Batch analysis, users can apply specialized agents to enhance results.

### Annotation Boost Agent Workflow

**Page**: `/agents/annotation-boost`

**Purpose**: Iterative refinement of annotations through marker gene analysis

```mermaid
flowchart TD
    Start["Navigate to<br/>/agents/annotation-boost"] --> TwoInputs["Two Required Inputs"]
    
    TwoInputs --> ConvFile["Conversation History:<br/>CSV from Pipeline/Batch"]
    TwoInputs --> MarkerFile["Marker Genes:<br/>Raw marker CSV"]
    
    ConvFile --> SelectCluster["Select cluster<br/>from dropdown"]
    MarkerFile --> AutoFilter["Auto-filters to<br/>selected cluster"]
    
    SelectCluster --> ExtractHist["Auto-extracts history<br/>from conversation CSV"]
    
    ExtractHist --> Config["Configure Analysis"]
    AutoFilter --> Config
    
    Config --> Iterations["Number of Iterations: 3"]
    Config --> Strategy["Search Strategy:<br/>breadth or depth"]
    Config --> Context["Major Cluster Info:<br/>e.g., 'Human PBMC'"]
    
    Iterations --> StartBoost["Click 'Run Analysis'"]
    Strategy --> StartBoost
    Context --> StartBoost
    
    StartBoost --> Exec["iterativeMarkerAnalysis"]
    Exec --> Loop["Iterative loop:<br/>hypothesis → check genes<br/>→ analyze → refine"]
    Loop --> Report["generateSummaryReport"]
    Report --> ViewHTML["View HTML report<br/>in browser"]
    ViewHTML --> Download["Download report"]
```

**Sources:** [app/agents/annotation-boost/page.tsx:18-457]()

**Key Features:**

1. **Conversation History Source**:
   - CSV Upload: Select from dropdown of available clusters
   - Manual Entry: Paste text directly

2. **Automatic History Extraction**:
   - Parses CSV on upload
   - Detects available clusters via `getAvailableClusters`
   - Extracts conversation via `extractConversationForCluster`

**Sources:** [app/agents/annotation-boost/page.tsx:202-237]()

3. **Search Strategies**:
   - **Breadth**: Explores many gene combinations broadly
   - **Depth**: Deep analysis of fewer gene sets

4. **Example Data**: "Load Example Data" button pre-fills with sample files

**Sources:** [app/agents/annotation-boost/page.tsx:240-303]()

### Scoring Agent Workflow

**Page**: `/agents/scoring`

**Purpose**: Evaluate quality of existing annotations

```mermaid
flowchart TD
    Start["Navigate to<br/>/agents/scoring"] --> Upload["Upload CASSIA<br/>results CSV"]
    Upload --> ParseCSV["Parse with parseCSV<br/>utility"]
    
    ParseCSV --> Validate{"Has required<br/>columns?"}
    Validate -->|No| Error["Error: Missing columns"]
    Validate -->|Yes| Config["Configure Scoring"]
    
    Config --> Workers["Max Workers: 4"]
    Config --> Retries["Max Retries: 1"]
    Config --> Model["Select Model"]
    
    Workers --> Start["Click 'Run Scoring'"]
    Retries --> Start
    Model --> Start
    
    Start --> Exec["scoreAnnotationBatch"]
    Exec --> Parallel["Parallel processing<br/>with max_workers"]
    Parallel --> Progress["Progress updates<br/>per cluster"]
    Progress --> Results["Display scores<br/>in table"]
    Results --> Download["Download scored CSV"]
```

**Sources:** [app/agents/scoring/page.tsx:16-202]()

**Required CSV Columns:**
- "True Cell Type" (or cluster identifier)
- "Predicted Main Cell Type"
- "Predicted Sub Cell Types"
- "Marker List"
- "Conversation History"

**Output:**
- Original columns plus "Score" (0-100)
- "Score Reasoning" (explanation from LLM)

**Sources:** [app/agents/scoring/page.tsx:63-102]()

### Merging Agent Workflow

**Page**: `/agents/merging`

**Purpose**: Group annotations into hierarchical categories

```mermaid
flowchart TD
    Start["Navigate to<br/>/agents/merging"] --> Upload["Upload CASSIA<br/>results CSV"]
    Upload --> Config["Configure Merging"]
    
    Config --> DetailLevel["Detail Level"]
    Config --> ProcessAll["Process All Levels?"]
    Config --> Context["Additional Context"]
    
    DetailLevel --> Broad["Broad:<br/>General categories"]
    DetailLevel --> Detailed["Detailed:<br/>Intermediate specificity"]
    DetailLevel --> VeryDetailed["Very Detailed:<br/>High specificity"]
    
    ProcessAll -->|Yes| AllLevels["Run all 3 levels<br/>in parallel"]
    ProcessAll -->|No| SingleLevel["Run selected level"]
    
    AllLevels --> Exec["mergeAnnotationsAll"]
    SingleLevel --> ExecSingle["mergeAnnotations"]
    
    Exec --> Batch["Process in batches<br/>of 20 clusters"]
    ExecSingle --> Batch
    
    Batch --> Results["Add columns:<br/>Merged_Grouping_1/2/3"]
    Results --> Preview["Preview table"]
    Preview --> Download["Download merged CSV"]
```

**Sources:** [app/agents/merging/page.tsx:23-272]()

**Detail Level Examples:**

| Level | Example Input | Example Output |
|-------|---------------|----------------|
| Broad | "CD4+ T cell", "CD8+ T cell", "NK cell" | "Lymphocytes" |
| Detailed | "Naive CD4+ T cell", "Memory CD4+ T cell" | "CD4+ T cells" |
| Very Detailed | "Naive CD4+ T cell", "Central memory CD4+ T cell" | "CD4+ T cell subsets" |

**Process All Levels**: When enabled, runs three parallel merging operations and adds three columns to output.

**Sources:** [app/agents/merging/page.tsx:237-272]()

---

## Cross-Workflow Features

### Example Data Loading

Most analysis pages include an example data loader:

```mermaid
flowchart LR
    Button["'Load Example Data'<br/>button"] --> Fetch["Fetch from /examples/<br/>directory"]
    Fetch --> Parse["Parse CSV/XLSX"]
    Parse --> Populate["Auto-populate<br/>form fields"]
    Populate --> Ready["Ready to analyze"]
```

**Example files:**
- `/examples/batch_raw_seurat_example.csv` - Seurat marker format
- `/examples/cassia_analysis_full.csv` - Complete CASSIA results

**Sources:** [app/batch/page.tsx:294-301](), [app/agents/annotation-boost/page.tsx:240-303](), [app/agents/merging/page.tsx:121-150]()

### Progress Tracking

All analysis pages use the `ProgressTracker` component:

**Features:**
- Percentage-based progress bar
- Current step description
- Timestamped log messages
- Scrollable console output
- Auto-scroll to latest message
- Copy log button

**Sources:** [app/pipeline/page.tsx:354](), [app/batch/page.tsx:580-586]()

### Results Viewing

Results are displayed through `ResultsViewer`:

**Summary Cards:**
- Total clusters analyzed
- Average quality score
- Number of files generated
- Low-score clusters count

**Interactive Elements:**
- Expandable cluster details
- Conversation history tooltips
- Marker gene lists

**Sources:** [app/pipeline/page.tsx:357]()

### File Download Workflow

All pages follow a consistent download pattern:

```mermaid
sequenceDiagram
    participant User
    participant Component as ResultsDownloader/Button
    participant Memory as In-Memory Data
    participant Browser as Browser Download
    
    User->>Component: Click download button
    Component->>Memory: Access stored CSV/JSON
    Memory->>Component: Return data string
    Component->>Component: Create Blob
    Component->>Component: Create object URL
    Component->>Browser: Trigger download
    Browser->>User: Save file dialog
    Component->>Component: Revoke object URL
```

**File Types:**
- `_summary.csv` - Condensed results
- `_full.csv` - Complete results
- `_conversations.json` - Chat history
- `_report.html` - Interactive report

**Sources:** [app/pipeline/page.tsx:360-367](), [app/agents/merging/page.tsx:274-287]()

---

## Navigation Flow

The complete navigation structure:

```mermaid
graph TB
    Home["Homepage<br/>/"]
    
    Home --> Pipeline["Pipeline<br/>/pipeline"]
    Home --> Batch["Batch<br/>/batch"]
    Home --> Agents["Optional Agents"]
    
    Agents --> Boost["Annotation Boost<br/>/agents/annotation-boost"]
    Agents --> Scoring["Scoring<br/>/agents/scoring"]
    Agents --> Merging["Merging<br/>/agents/merging"]
    
    Pipeline --> Results1["Results"]
    Batch --> Results2["Results"]
    
    Results1 --> Boost
    Results1 --> Scoring
    Results1 --> Merging
    
    Results2 --> Boost
    Results2 --> Scoring
    Results2 --> Merging
    
    Boost --> Download1["Download HTML"]
    Scoring --> Download2["Download CSV"]
    Merging --> Download3["Download CSV"]
    
    Home -.-> Docs["Documentation<br/>docs.cassia.bio"]
    Home -.-> GitHub["GitHub<br/>github.com/ElliotXie/CASSIA"]
```

**Sources:** [app/page.tsx:519-678]()

All pages include:
- **Back Button**: Returns to homepage
- **Help Button**: Opens contact modal
- **API Key Indicator**: Shows configuration status in header
- **Dashboard Button**: For authenticated users

**Sources:** [app/pipeline/page.tsx:128-163](), [app/batch/page.tsx:205-240](), [app/agents/annotation-boost/page.tsx:474-504]()

---
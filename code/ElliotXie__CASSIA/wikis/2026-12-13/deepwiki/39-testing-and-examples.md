# Testing and Examples

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.claude/settings.local.json](.claude/settings.local.json)
- [CASSIA_python/CASSIA/CASSIA_python_tutorial.py](CASSIA_python/CASSIA/CASSIA_python_tutorial.py)
- [Test/156_input_validation/test_ensembl_markers.csv](Test/156_input_validation/test_ensembl_markers.csv)
- [Test/156_input_validation/test_entrez_markers.csv](Test/156_input_validation/test_entrez_markers.csv)
- [Test/156_input_validation/test_symbol_markers.csv](Test/156_input_validation/test_symbol_markers.csv)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/[locale]/page.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/[locale]/page.tsx)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/components/sidebar.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/components/sidebar.tsx)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.png](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.svg](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.svg)
- [docs/README.md](docs/README.md)
- [docs/README_CN.md](docs/README_CN.md)
- [docs/cassia_javascript/cassia-web/app/layout.tsx](docs/cassia_javascript/cassia-web/app/layout.tsx)
- [docs/cassia_javascript/cassia-web/components/ProgressTracker.tsx](docs/cassia_javascript/cassia-web/components/ProgressTracker.tsx)
- [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts](docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts)
- [docs/cassia_javascript/cassia-web/lib/utils/model-settings.ts](docs/cassia_javascript/cassia-web/lib/utils/model-settings.ts)
- [docs/finallogo.png](docs/finallogo.png)

</details>



This document covers CASSIA's testing framework, example datasets, and tutorial scripts. These resources help users learn the system, verify installations, and develop new workflows. For information about using CASSIA in production workflows, see [Analysis Workflows](#7). For details on input data formats, see [Input Data Formats](#10.1).

## Purpose and Scope

CASSIA provides a comprehensive testing and learning framework consisting of:

- **Built-in Example Datasets**: Pre-processed marker gene data for immediate testing
- **Tutorial Script**: A comprehensive walkthrough demonstrating all analysis modes
- **Input Validation Tests**: Examples showing supported gene ID formats
- **Output Organization**: Structured test result storage by provider type

This system serves both as a learning tool for new users and a validation framework for developers extending CASSIA.

---

## Example Dataset System

### Dataset Loading Functions

CASSIA includes built-in example datasets that can be loaded programmatically without external files.

**Python API:**

```python
# Load processed marker data (ready for analysis)
processed_markers = loadmarker(processed=True)

# Load unprocessed marker data (Seurat FindAllMarkers output)
unprocessed_markers = loadmarker(processed=False)

# Alternative function name
markers = loadExampleMarkers(processed=False)

# List available marker files
available = list_available_markers()
```

**R API:**

```r
# Load processed markers
markers_processed <- loadExampleMarkers(processed = TRUE)

# Load unprocessed markers (direct Seurat output)
markers_unprocessed <- loadExampleMarkers(processed = FALSE)

# List available datasets
available_markers <- list_available_markers()
```

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:81-108](), [docs/README.md:113-120]()

### Dataset Contents

The example datasets contain marker genes from human large intestine tissue with six cell populations:

| Cluster | Cell Type | Purpose |
|---------|-----------|---------|
| monocyte | Immune cells | Tests immune cell annotation |
| plasma cells | Antibody-producing cells | Tests differentiated B cell identification |
| cd8-positive, alpha-beta t cell | Cytotoxic T cells | Tests T cell subtype distinction |
| transit amplifying cell of large intestine | Proliferating epithelial | Tests tissue-specific cell identification |
| intestinal enteroendocrine cell | Hormone-secreting | Tests rare cell type detection |
| intestinal crypt stem cell | Stem cells | Tests progenitor cell annotation |

The datasets exist in two formats:

1. **Processed Format**: Standardized CSV with required columns ready for analysis
2. **Unprocessed Format**: Raw Seurat `FindAllMarkers()` output demonstrating real-world input

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:7-17]()

### Data Storage Structure

```mermaid
graph TB
    DataDir["inst/python/CASSIA/data/"]
    
    Processed["processed.csv<br/>Standardized format"]
    Unprocessed["unprocessed.csv<br/>Seurat output"]
    Subcluster["subcluster_results.csv<br/>Sub-population data"]
    
    LoadFunc["load_marker_data()<br/>line 81-108"]
    
    ColumnCheck["Column Compatibility<br/>Handler"]
    AltNames["Alternative Column Names:<br/>logFC → avg_log2FC<br/>log2FoldChange → avg_log2FC"]
    
    DataDir --> Processed
    DataDir --> Unprocessed
    DataDir --> Subcluster
    
    LoadFunc --> DataDir
    LoadFunc --> ColumnCheck
    ColumnCheck --> AltNames
    
    Processed --> RequiredCols["Required Columns:<br/>avg_log2FC<br/>pct.1, pct.2<br/>p_val, p_val_adj"]
```

**Title**: Example Dataset Loading Architecture

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:81-108]()

---

## Tutorial Script Framework

### Script Overview

The main tutorial script `CASSIA_python_tutorial.py` demonstrates all CASSIA features through modular functions. Each function represents a different analysis workflow that can be run independently or combined.

```mermaid
graph TB
    Tutorial["CASSIA_python_tutorial.py"]
    
    Config["Configuration Section<br/>lines 63-78"]
    LoadData["load_marker_data()<br/>lines 81-108"]
    OutputPath["get_output_path()<br/>lines 116-151"]
    
    Pipeline["run_full_pipeline()<br/>lines 154-185"]
    Batch["run_batch_analysis()<br/>lines 188-207"]
    Merge["run_merge()<br/>lines 210-247"]
    Score["run_quality_scoring()<br/>lines 284-302"]
    Report["generate_report()<br/>lines 305-318"]
    Uncertainty["run_uncertainty_quantification()<br/>lines 321-366"]
    UncertaintySingle["run_single_cluster_uncertainty()<br/>lines 369-536"]
    AnnotBoost["run_annotation_boost()<br/>lines 539-701"]
    CellComp["run_celltype_comparison()<br/>lines 704-730"]
    Subcluster["run_subclustering()<br/>lines 733-745"]
    
    Tutorial --> Config
    Tutorial --> LoadData
    Tutorial --> OutputPath
    
    Tutorial --> Pipeline
    Tutorial --> Batch
    Tutorial --> Merge
    Tutorial --> Score
    Tutorial --> Report
    Tutorial --> Uncertainty
    Tutorial --> UncertaintySingle
    Tutorial --> AnnotBoost
    Tutorial --> CellComp
    Tutorial --> Subcluster
    
    Pipeline -.uses.-> Batch
    Pipeline -.uses.-> Score
    Pipeline -.uses.-> AnnotBoost
    Pipeline -.uses.-> Merge
    
    Score -.requires.-> Batch
    Report -.requires.-> Score
    AnnotBoost -.requires.-> Batch
```

**Title**: Tutorial Script Function Organization

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1-900]()

### Configuration System

The tutorial script supports multiple provider configurations, including custom API endpoints:

```python
# Standard provider configuration
model_name = "google/gemini-2.5-flash-preview"
provider = "openrouter"
tissue = "large intestine"
species = "human"

# Custom provider example (DeepSeek)
# model_name = "deepseek-chat"
# provider = "https://api.deepseek.com"
# api_key = "sk-..."
```

The configuration section allows easy switching between providers for testing different models and API endpoints.

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:63-78]()

### Output Organization System

```mermaid
graph LR
    GetPath["get_output_path()"]
    
    ResultType["result_type:<br/>batch_analysis<br/>scoring<br/>uncertainty<br/>annotation_boost<br/>merging<br/>subclustering<br/>reports"]
    
    ProviderType["provider_type:<br/>normal_api<br/>custom_api"]
    
    BaseDir["test_results/"]
    APIDir["normal_api/ or custom_api/"]
    ResultDir["result_type/"]
    
    GetPath --> ResultType
    GetPath --> ProviderType
    
    ProviderType --> BaseDir
    BaseDir --> APIDir
    APIDir --> ResultDir
    
    ResultDir --> Files["Output Files"]
```

**Title**: Test Output Organization Structure

The `get_output_path()` function organizes test results hierarchically:

1. **Base Directory**: `test_results/`
2. **Provider Type**: Automatically detected from provider URL
   - `normal_api/`: For OpenRouter, OpenAI, Anthropic
   - `custom_api/`: For custom endpoints (DeepSeek, local LLMs)
3. **Result Category**: By analysis type
4. **Filename**: User-specified or generated

This organization allows comparing results across different providers and analysis modes.

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:116-151]()

---

## Tutorial Workflow Demonstrations

### Full Pipeline Mode

The `run_full_pipeline()` function demonstrates the complete CASSIA pipeline in a single call:

```mermaid
flowchart TD
    Start["run_full_pipeline()<br/>line 154"]
    
    Call["runCASSIA_pipeline()"]
    
    Params["Parameters:<br/>max_workers=6<br/>score_threshold=97<br/>merge_annotations=True"]
    
    Stage1["Stage 1:<br/>Batch Annotation"]
    Stage2["Stage 2:<br/>Quality Scoring"]
    Stage3["Stage 3:<br/>Annotation Boost<br/>(if score < 97)"]
    Stage4["Stage 4:<br/>Hierarchical Merging"]
    
    Output["Output:<br/>FastAnalysisResults_*.csv"]
    
    Start --> Call
    Call --> Params
    Params --> Stage1
    Stage1 --> Stage2
    Stage2 --> Stage3
    Stage3 --> Stage4
    Stage4 --> Output
```

**Title**: Full Pipeline Demonstration Flow

This mode is ideal for users who want a complete analysis without manual intervention between stages.

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:154-185]()

### Modular Workflow Example

The tutorial also demonstrates building workflows step-by-step:

```python
# Step 1: Batch annotation
batch_results = run_batch_analysis(unprocessed_markers)

# Step 2: Quality scoring
scored_results = run_quality_scoring(batch_results + "_summary.csv")

# Step 3: Generate report
generate_report(scored_results)

# Step 4: Boost low-scoring clusters
run_annotation_boost(
    marker_data=unprocessed_markers,
    full_csv=scored_results,
    cluster_name="monocyte"
)

# Step 5: Merge annotations
run_merge(scored_results, detail_level="broad")
```

This modular approach allows users to:
- Inspect intermediate results
- Selectively run stages on specific clusters
- Customize parameters between stages

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:188-281]()

### Uncertainty Quantification Demonstrations

The tutorial includes two uncertainty quantification modes:

**Batch Mode**: Runs multiple iterations on all clusters

```mermaid
graph TB
    BatchUQ["run_uncertainty_quantification()<br/>line 321"]
    
    BatchN["runCASSIA_batch_n_times()<br/>n=4 iterations"]
    Similarity["runCASSIA_similarity_score_batch()"]
    
    Files["Output Files:<br/>*_Uncertainty_1_summary.csv<br/>*_Uncertainty_2_summary.csv<br/>*_Uncertainty_3_summary.csv<br/>*_Uncertainty_4_summary.csv"]
    
    Scores["intestine_uncertainty_<br/>similarity_scores.csv"]
    
    BatchUQ --> BatchN
    BatchN --> Files
    Files --> Similarity
    Similarity --> Scores
```

**Title**: Batch Uncertainty Quantification Flow

**Single Cluster Mode**: Focused analysis on one cluster

```mermaid
graph TB
    SingleUQ["run_single_cluster_uncertainty()<br/>line 369"]
    
    Filter["Filter markers for<br/>specific cluster"]
    Extract["Extract top 50<br/>marker genes"]
    Run["runCASSIA_n_times_<br/>similarity_score()"]
    
    Results["Results:<br/>general_celltype_llm<br/>sub_celltype_llm<br/>similarity_score<br/>consensus_types"]
    
    Save["Save JSON results"]
    
    SingleUQ --> Filter
    Filter --> Extract
    Extract --> Run
    Run --> Results
    Results --> Save
```

**Title**: Single Cluster Uncertainty Quantification Flow

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:321-536]()

### Annotation Boost Configuration

The `run_annotation_boost()` function demonstrates advanced annotation refinement with multiple configuration options:

```python
run_annotation_boost(
    marker_data=unprocessed_markers,
    full_csv=scored_results,
    cluster_name="monocyte",
    provider_test=None,  # Use global provider or override
    debug_mode=False,  # Enable gene extraction diagnostics
    conversation_history_mode="final",  # "full", "final", or "none"
    search_strategy="breadth",  # "breadth" or "depth"
    report_style="per_iteration"  # "per_iteration" or "total_summary"
)
```

**Search Strategy Behavior**:
- `"breadth"`: Tests multiple hypotheses simultaneously (default for standard providers)
- `"depth"`: Tests one hypothesis at a time (automatic for custom providers)

**Conversation History Modes**:
- `"full"`: Include all conversation rounds in report
- `"final"`: Only show final result
- `"none"`: Minimal output

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:539-701]()

---

## Input Validation Test Files

### Gene ID Format Tests

CASSIA includes test files demonstrating support for different gene identifier formats:

```mermaid
graph TB
    TestDir["Test/156_input_validation/"]
    
    Symbol["test_symbol_markers.csv<br/>Gene Symbols:<br/>CD3D, CD3E, CD4, etc."]
    Ensembl["test_ensembl_markers.csv<br/>Ensembl IDs:<br/>ENSG00000167286, etc."]
    Entrez["test_entrez_markers.csv<br/>Entrez IDs:<br/>915, 916, 920, etc."]
    
    Converter["auto_convert_ids=True<br/>gene_id_converter.py"]
    
    StandardFormat["Standardized Output:<br/>Gene symbols"]
    
    TestDir --> Symbol
    TestDir --> Ensembl
    TestDir --> Entrez
    
    Ensembl --> Converter
    Entrez --> Converter
    Converter --> StandardFormat
    Symbol --> StandardFormat
```

**Title**: Gene ID Format Validation System

### Test File Structure

All three test files share the same structure with identical statistical values, differing only in gene identifiers:

| Column | Description | Example Values |
|--------|-------------|----------------|
| gene | Gene identifier | CD3D / ENSG00000167286 / 915 |
| cluster | Cell type label | "T cells", "B cells", "NK cells" |
| p_val | P-value | 0.00001 - 0.00008 |
| avg_log2FC | Log2 fold change | 1.5 - 3.5 |
| pct.1 | % in cluster | 0.60 - 0.95 |
| pct.2 | % in other cells | 0.05 - 0.22 |
| p_val_adj | Adjusted p-value | 0.0001 - 0.0008 |

**Cell Types in Test Data**:
- T cells (CD3D, CD3E, CD4, CD8A, IL7R)
- B cells (CD19, MS4A1, CD79A, CD79B, CD22)
- NK cells (NCAM1, KLRK1, NKG7, GNLY, PRF1)
- Monocytes (CD14, CD68, LYZ, S100A8, IL6)
- Dendritic cells (HLA-DRA, HLA-DRB1, CD1C, FCER1A, CLEC10A)

This standardization allows testing automatic gene ID conversion while maintaining consistent biological meaning across formats.

Sources: [Test/156_input_validation/test_symbol_markers.csv:1-27](), [Test/156_input_validation/test_ensembl_markers.csv:1-27](), [Test/156_input_validation/test_entrez_markers.csv:1-27]()

---

## Web Application Testing Interface

### Interactive Example System

The web application provides browser-based testing without code:

```mermaid
graph TB
    WebUI["Web Interface<br/>cassia.bio"]
    
    Homepage["Homepage<br/>app/page.tsx"]
    Pipeline["Pipeline Page"]
    Batch["Batch Page"]
    Agents["Agent Pages"]
    
    Examples["Example Files"]
    Upload["File Upload"]
    
    ApiConfig["API Configuration<br/>api-key-store-simple.ts"]
    ModelSelect["Model Selection<br/>model-settings.ts"]
    Progress["Progress Tracking<br/>ProgressTracker.tsx"]
    
    Analysis["Server-side Analysis<br/>Dynamic Python import"]
    
    WebUI --> Homepage
    WebUI --> Pipeline
    WebUI --> Batch
    WebUI --> Agents
    
    Pipeline --> Examples
    Pipeline --> Upload
    Batch --> Examples
    Batch --> Upload
    
    Pipeline --> ApiConfig
    Pipeline --> ModelSelect
    Pipeline --> Progress
    
    ApiConfig --> Analysis
    ModelSelect --> Analysis
    Upload --> Analysis
    Analysis --> Progress
```

**Title**: Web Application Testing Architecture

The web interface allows testing CASSIA features without Python or R installation, using the same core analysis functions through server-side execution.

Sources: [docs/cassia_javascript/cassia-web/app/layout.tsx:1-61](), [docs/cassia_javascript/cassia-web/components/ProgressTracker.tsx:1-118](), [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:1-455]()

### Progress Tracking Components

The `ProgressTracker` component provides real-time feedback during web-based analysis:

**Features**:
- **Progress Bar**: Visual indication of completion (0-100%)
- **Current Step**: Text description of active stage
- **Console Logs**: Real-time output streaming
- **Download Links**: Automatic generation when complete
- **Auto-scroll**: Logs automatically scroll to latest entry

**State Management**:
- `isRunning`: Boolean indicating active analysis
- `progress`: Numeric percentage (0-100)
- `currentStep`: String describing current operation
- `logs`: Array of log messages
- `downloadLinks`: Array of result file URLs

Sources: [docs/cassia_javascript/cassia-web/components/ProgressTracker.tsx:1-118]()

---

## Documentation Resources

### Tutorial Site Navigation

The documentation site provides structured learning paths:

```mermaid
graph LR
    Sidebar["Sidebar Navigation<br/>sidebar.tsx"]
    
    Docs["Documentation Tab"]
    Vignettes["Vignettes Tab"]
    
    GettingStarted["Getting Started<br/>Introduction<br/>Setting Up CASSIA"]
    BasicWorkflow["Basic Workflow<br/>Batch Processing<br/>Quality Scoring<br/>Single Cluster<br/>Fast Mode"]
    AdvancedWorkflow["Advanced Workflow<br/>Optional Agents<br/>Uncertainty<br/>Annotation Boost<br/>Subclustering"]
    
    IntroVignette["Vignette: Introduction"]
    MarkerVignette["Vignette: Marker Analysis<br/>Basic Annotation<br/>Extended Analysis"]
    SeuratVignette["Vignette: Seurat Integration<br/>Clustering & Annotation"]
    
    Sidebar --> Docs
    Sidebar --> Vignettes
    
    Docs --> GettingStarted
    Docs --> BasicWorkflow
    Docs --> AdvancedWorkflow
    
    Vignettes --> IntroVignette
    Vignettes --> MarkerVignette
    Vignettes --> SeuratVignette
```

**Title**: Documentation Site Structure

The sidebar supports:
- **Programming Language Switching**: Sync R ↔ Python documentation
- **Locale Switching**: English ↔ Chinese
- **Full-text Search**: Across all documentation
- **Comment System**: User feedback and questions

Sources: [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/components/sidebar.tsx:1-287]()

### Example Data Access in Documentation

The documentation homepage highlights example data availability:

**In README**:
```r
# Load example data
markers_unprocessed <- loadExampleMarkers(processed = FALSE)
markers_processed <- loadExampleMarkers(processed = TRUE)
```

**In Chinese README**:
```r
# 加载示例数据
markers_unprocessed <- loadExampleMarkers(processed = FALSE)  # Seurat findallmarkers 输出文件
markers_processed <- loadExampleMarkers(processed = TRUE)     # 处理后格式
```

Both versions emphasize the two-format system for accommodating different user needs.

Sources: [docs/README.md:113-120](), [docs/README_CN.md:106-113]()

---

## Running the Tutorial

### Basic Execution

To run the complete tutorial:

```bash
# Navigate to Python package directory
cd CASSIA_python/CASSIA

# Run tutorial with default settings
python CASSIA_python_tutorial.py
```

The script will execute all demonstration functions in sequence, creating organized output directories.

### Selective Testing

To test specific features, modify the script's main execution block or import individual functions:

```python
from CASSIA_python_tutorial import (
    load_marker_data,
    run_batch_analysis,
    run_quality_scoring
)

# Load data
processed, unprocessed, subcluster = load_marker_data()

# Run only batch analysis and scoring
batch_result = run_batch_analysis(unprocessed)
scored_result = run_quality_scoring(batch_result + "_summary.csv")
```

### Custom Provider Testing

To test with a custom provider:

1. Modify configuration section:
```python
model_name = "deepseek-chat"
provider = "https://api.deepseek.com"
# Set API key via environment or setLLMApiKey()
```

2. Note automatic behavior adjustments:
   - Search strategy automatically switches to `"depth"` for custom providers
   - Output organized under `test_results/custom_api/`

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:63-78](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:539-563]()

---

## Summary

CASSIA's testing and example framework provides:

1. **Built-in Datasets**: No external files needed to start testing
2. **Comprehensive Tutorial**: All features demonstrated with working code
3. **Modular Design**: Test individual components or complete workflows
4. **Provider Flexibility**: Easy switching between API providers
5. **Organized Output**: Automatic result organization by provider and type
6. **Input Validation**: Test files for all gene ID formats
7. **Web Interface**: Browser-based testing option
8. **Documentation Integration**: Structured learning paths with examples

This framework serves both as an educational resource for new users and a validation system for ensuring consistent behavior across different deployment modes and provider configurations.

---
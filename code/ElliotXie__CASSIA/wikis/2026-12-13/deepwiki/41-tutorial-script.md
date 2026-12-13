# Tutorial Script

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_python/CASSIA/CASSIA_python_tutorial.py](CASSIA_python/CASSIA/CASSIA_python_tutorial.py)

</details>



## Purpose and Scope

The Tutorial Script (`CASSIA_python_tutorial.py`) is a comprehensive testing and demonstration framework for the CASSIA package. It provides a command-line interface for executing all major CASSIA workflows, comparing different configurations, and validating functionality across multiple LLM providers. This script serves as both a learning tool for new users and a testing framework for developers.

For general analysis workflows without the tutorial/testing framework, see [Analysis Workflows](#7). For documentation on individual functions used by this script, see [Python API Reference](#4.2).

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1-17]()

## Script Architecture

The tutorial script is organized into modular workflow functions, each demonstrating a specific CASSIA capability. All functions share common configuration variables and use an organized output directory structure to separate results by provider type and analysis category.

### High-Level Organization

```mermaid
graph TB
    CLI["Command Line Interface<br/>argparse + main()"]
    Config["Global Configuration<br/>• model_name<br/>• provider<br/>• tissue/species<br/>• output_name"]
    DataLoad["Data Loading<br/>load_marker_data()"]
    
    subgraph "Core Workflow Functions"
        Pipeline["run_full_pipeline()"]
        Batch["run_batch_analysis()"]
        Score["run_quality_scoring()"]
        Boost["run_annotation_boost()"]
        Uncertainty["run_uncertainty_quantification()"]
        Subcluster["run_subclustering()"]
        Merge["run_merge() / run_merge_all()"]
    end
    
    subgraph "Testing Functions"
        TestPipeline["test_full_pipeline_providers()"]
        TestBoost["test_annotation_boost_providers()"]
        TestValidators["test_validator_involvement()"]
        TestImage["test_llm_image_processing()"]
        TestModelSettings["test_model_settings()"]
        CompareStrategies["compare_search_strategies()"]
    end
    
    subgraph "Utility Functions"
        OutputPath["get_output_path()"]
        APISetup["setup_api_keys()"]
        Report["generate_report()"]
    end
    
    CLI --> Config
    CLI --> DataLoad
    CLI --> Pipeline
    CLI --> Batch
    CLI --> Score
    CLI --> Boost
    CLI --> Uncertainty
    CLI --> Subcluster
    CLI --> Merge
    CLI --> TestPipeline
    CLI --> TestBoost
    CLI --> TestValidators
    CLI --> TestImage
    CLI --> TestModelSettings
    CLI --> CompareStrategies
    
    Config -.used by.-> Pipeline
    Config -.used by.-> Batch
    DataLoad -.provides data to.-> Pipeline
    
    OutputPath -.organizes results for.-> Batch
    OutputPath -.organizes results for.-> Score
    APISetup -.configures.-> Config
    
    Batch --> Score
    Score --> Report
    Batch --> Boost
```

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:19-152](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1839-2065]()

## Global Configuration

The script uses global configuration variables that can be overridden via command-line arguments. These variables control the LLM provider, model selection, and analysis context.

| Variable | Default Value | Purpose |
|----------|---------------|---------|
| `model_name` | `"google/gemini-2.5-flash-preview"` | Default LLM model |
| `provider` | `"openrouter"` | API provider (openrouter, openai, anthropic, or custom URL) |
| `tissue` | `"large intestine"` | Tissue context for annotation |
| `species` | `"human"` | Species context for annotation |
| `output_name` | `"intestine_detailed"` | Base name for output files |
| `script_dir` | Auto-detected | Directory containing the script |

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:63-78](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:2077-2082]()

## Data Loading System

### Built-in Example Datasets

The script includes three example datasets demonstrating different data formats and use cases:

```mermaid
graph LR
    LoadFunc["load_marker_data()"]
    
    subgraph "Example Datasets"
        Processed["processed.csv<br/>Pre-filtered markers"]
        Unprocessed["unprocessed.csv<br/>Raw Seurat output"]
        Subcluster["subcluster_results.csv<br/>Sub-population data"]
    end
    
    LoadFunc --> Processed
    LoadFunc --> Unprocessed
    LoadFunc --> Subcluster
    
    LoadFunc --> ColumnNorm["Column Normalization<br/>• Handle avg_log2FC variants<br/>• Add missing columns<br/>• Remove Unnamed: 0"]
    
    ColumnNorm --> Output["Returns:<br/>(processed, unprocessed, subcluster)"]
```

The `load_marker_data()` function automatically handles column name variations and ensures required columns exist:

- Looks for `avg_log2FC` or alternatives: `logFC`, `log2FC`, `Log2_fold_change`, `log2FoldChange`
- Adds default values for missing required columns: `pct.1`, `pct.2`, `p_val`, `p_val_adj`
- Removes redundant `Unnamed: 0` columns

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:81-108](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:111-113]()

## Output Organization

The `get_output_path()` function creates an organized directory structure separating results by provider type and analysis category.

### Directory Structure

```
test_results/
├── normal_api/              # Standard providers (openai, anthropic, openrouter)
│   ├── batch_analysis/
│   ├── scoring/
│   ├── annotation_boost/
│   ├── uncertainty/
│   ├── subclustering/
│   ├── merging/
│   ├── reports/
│   └── validator_test/
└── custom_api/              # Custom providers (deepseek, qwen, etc.)
    ├── batch_analysis/
    ├── scoring/
    └── ...
```

**Function Signature:**
```python
get_output_path(result_type, provider_type=None, filename=None)
```

**Parameters:**
- `result_type`: Category of result (`'batch_analysis'`, `'scoring'`, `'annotation_boost'`, `'uncertainty'`, `'subclustering'`, `'merging'`, `'reports'`, `'validator_test'`)
- `provider_type`: `None` (auto-detect), `'custom'`, or `'normal'`
- `filename`: Optional filename to append to path

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:115-151]()

## Core Workflow Functions

### Full Pipeline Analysis

The `run_full_pipeline()` function demonstrates the complete CASSIA pipeline in a single call, using `runCASSIA_pipeline()`:

```mermaid
sequenceDiagram
    participant Script as run_full_pipeline()
    participant Pipeline as runCASSIA_pipeline()
    participant Agents as Multi-Agent System
    
    Script->>Pipeline: Configure with:<br/>• marker_path<br/>• models/providers<br/>• score_threshold<br/>• merge_annotations=True
    
    Pipeline->>Agents: Stage 1: Annotation
    Agents-->>Pipeline: Initial annotations
    
    Pipeline->>Agents: Stage 2: Quality Scoring
    Agents-->>Pipeline: Quality scores
    
    Pipeline->>Pipeline: Check: score >= threshold?
    
    alt Score < Threshold
        Pipeline->>Agents: Stage 3: Annotation Boost
        Agents-->>Pipeline: Refined annotations
    end
    
    Pipeline->>Agents: Stage 4: Merging (if enabled)
    Agents-->>Pipeline: Hierarchical groups
    
    Pipeline-->>Script: FastAnalysisResults files
```

**Key Configuration:**
- Uses 6 parallel workers (matching dataset cluster count)
- Score threshold set to 97 for high-quality annotations
- Merging enabled for hierarchical grouping
- All agents use the same model/provider by default

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:154-185]()

### Batch Analysis

The `run_batch_analysis()` function runs parallel annotation across multiple clusters without scoring or boost:

```python
runCASSIA_batch(
    marker=marker_data,
    output_name=output_path,
    model=model_name,
    tissue=tissue,
    species=species,
    max_workers=6,
    n_genes=50,
    provider=provider
)
```

**Output Files:**
- `{output_name}_full.csv`: Complete results with all details
- `{output_name}_summary.csv`: Condensed summary table
- `{output_name}_conversations.json`: LLM conversation history

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:188-207]()

### Quality Scoring

The `run_quality_scoring()` function evaluates annotation quality on a 0-100 scale:

| Score Range | Quality Level | Action |
|-------------|---------------|--------|
| 90-100 | Excellent | Accept as-is |
| 76-89 | Good | Minor refinement optional |
| < 75 | Needs improvement | Run annotation boost |

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:284-302]()

### Annotation Boost

The `run_annotation_boost()` function demonstrates iterative refinement for low-scoring annotations:

```mermaid
graph TD
    Start["run_annotation_boost()"]
    
    Start --> ValidateCSV["Validate CSV file exists"]
    Start --> CheckCluster["Verify cluster name in CSV"]
    
    ValidateCSV --> Config["Configure:<br/>• conversation_history_mode<br/>• search_strategy<br/>• report_style"]
    CheckCluster --> Config
    
    Config --> CallBoost["runCASSIA_annotationboost()"]
    
    CallBoost --> Iterate["Iterative Analysis<br/>(up to 5 iterations)"]
    
    Iterate --> Generate["Generate Reports:<br/>• Formatted HTML<br/>• Raw conversation<br/>• Summary"]
    
    Generate --> Output["Return result dict:<br/>• status<br/>• execution_time<br/>• report paths"]
```

**Key Parameters:**
- `conversation_history_mode`: `"final"` (default), `"full"`, or `"none"`
- `search_strategy`: `"breadth"` (test multiple hypotheses) or `"depth"` (focused analysis)
- `report_style`: `"per_iteration"` (detailed) or `"total_summary"` (gene-focused)

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:539-701]()

### Annotation Merging

Two merging functions provide different levels of granularity:

```python
# Single level merging
run_merge(input_csv, detail_level="broad")  # or "detailed", "very_detailed"

# All three levels in parallel
run_merge_all(input_csv)
```

Both functions use the official `merge_annotations` implementation from `merging_annotation.py` with custom provider support.

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:210-281]()

### Uncertainty Quantification

The script provides two uncertainty functions:

#### Batch Uncertainty
Runs multiple iterations across all clusters:

```python
run_uncertainty_quantification(marker_data, provider_test=None)
```

- Executes `runCASSIA_batch_n_times()` for multiple iterations (n=4)
- Calculates similarity scores with `runCASSIA_similarity_score_batch()`
- Uses conservative parallel settings (batch_max_workers=3) for API rate limits

#### Single Cluster Uncertainty
Focused analysis on one cluster:

```python
run_single_cluster_uncertainty(
    marker_data, 
    cluster_name="monocyte",
    provider_test=None,
    n_iterations=5
)
```

Returns consensus analysis with:
- `general_celltype_llm`: Main cell type
- `sub_celltype_llm`: Sub-type classification
- `similarity_score`: Consistency metric
- `consensus_types`: Most frequent predictions

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:321-366](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:369-536]()

## Testing and Comparison Functions

The script includes comprehensive testing functions for validating functionality across different configurations.

### Provider Testing Matrix

```mermaid
graph TB
    subgraph "Test Functions"
        TestPipeline["test_full_pipeline_providers()"]
        TestBoost["test_annotation_boost_providers()"]
        TestValidators["test_validator_involvement()"]
        TestImage["test_llm_image_processing()"]
        TestModelSettings["test_model_settings()"]
    end
    
    subgraph "Tested Providers"
        OpenAI["OpenAI<br/>gpt-4o"]
        Anthropic["Anthropic<br/>claude-3.5-sonnet"]
        OpenRouter["OpenRouter<br/>claude/gemini"]
        Custom["Custom APIs<br/>DeepSeek, Qwen"]
    end
    
    TestPipeline -.tests.-> OpenAI
    TestPipeline -.tests.-> Anthropic
    TestPipeline -.tests.-> OpenRouter
    
    TestBoost -.tests.-> OpenAI
    TestBoost -.tests.-> Anthropic
    TestBoost -.tests.-> OpenRouter
    TestBoost -.tests.-> Custom
    
    TestValidators -.tests.-> OpenAI
    TestValidators -.tests.-> Anthropic
    TestValidators -.tests.-> Custom
    
    TestImage -.tests.-> OpenAI
    TestImage -.tests.-> Anthropic
    TestImage -.tests.-> OpenRouter
```

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:916-1031](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1108-1161]()

### Validator Comparison

The `test_validator_involvement()` function compares strict (v0) vs moderate (v1) validation:

| Validator | Behavior | Use Case |
|-----------|----------|----------|
| `v0` (strict) | More detailed feedback, thorough validation | Complex/ambiguous annotations |
| `v1` (moderate) | Streamlined validation, faster processing | Standard annotations |

The function runs batch analysis with both validators and compares:
- Execution time
- Average iterations required
- Success rate
- Output file sizes

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1210-1332](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1335-1424]()

### Search Strategy Comparison

The `compare_search_strategies()` function demonstrates breadth-first vs depth-first annotation boost:

```mermaid
graph LR
    subgraph "Breadth-First Strategy"
        B1["Test Hypothesis 1"]
        B2["Test Hypothesis 2"]
        B3["Test Hypothesis 3"]
        B1 --> BNext["Next Iteration"]
        B2 --> BNext
        B3 --> BNext
    end
    
    subgraph "Depth-First Strategy"
        D1["Test Hypothesis 1"]
        D1 --> D1Deep["Investigate deeper"]
        D1Deep --> D1Result["Resolve before moving on"]
        D1Result --> D2["Test Hypothesis 2"]
    end
```

**Breadth-First:**
- Tests up to 3 hypotheses per iteration
- Explores multiple possibilities quickly
- Good for initial screening
- Original CASSIA behavior

**Depth-First:**
- Focuses on one hypothesis at a time
- Goes deeper before trying alternatives
- Better for complex cell types
- Reduces hypothesis overload
- Automatically used for custom providers

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1034-1105]()

## Command-Line Interface

The script uses `argparse` for command-line control. All workflows are accessed through the `--step` parameter.

### Available Steps

| Step | Function | Description |
|------|----------|-------------|
| `all` | `run_full_pipeline()` | Complete pipeline with scoring, boost, and merging |
| `batch` | `run_batch_analysis()` | Batch annotation only |
| `merge` | `run_merge()` | Merge annotations at one detail level |
| `merge_all` | `run_merge_all()` | Merge at all three levels |
| `score` | `run_quality_scoring()` | Score existing annotations |
| `report` | `generate_report()` | Generate HTML report from scored CSV |
| `uncertainty` | `run_uncertainty_quantification()` | Batch uncertainty analysis |
| `single_cluster_uncertainty` | `run_single_cluster_uncertainty()` | Single cluster uncertainty |
| `boost` | `run_annotation_boost()` | Iterative refinement |
| `boost_task` | `run_annotation_boost_with_task()` | Boost with additional task |
| `compare` | `run_celltype_comparison()` | Multi-model cell type comparison |
| `symphony` | `run_symphony_agent()` | Advanced multi-round comparison |
| `subcluster` | `run_subclustering()` | Subcluster analysis |
| `subclustering_uncertainty` | `run_subclustering_with_uncertainty()` | Subcluster with uncertainty |
| `test_pipeline` | `test_full_pipeline_providers()` | Test pipeline with all providers |
| `test_boost` | `test_annotation_boost_providers()` | Test boost with all providers |
| `test_validators` | `test_validator_involvement()` | Compare v0 vs v1 validators |
| `test_single_validators` | `test_single_annotation_validators()` | Single annotation validator test |
| `test_image` | `test_llm_image_processing()` | Test LLM image processing |
| `test_model_settings` | `test_model_settings()` | Test model settings system |
| `compare_strategies` | `compare_search_strategies()` | Compare breadth vs depth search |
| `debug_genes` | Gene diagnostics | Debug gene extraction |

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1841-1864](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1918-2065]()

### Command-Line Parameters

```mermaid
graph TD
    MainParser["argparse.ArgumentParser"]
    
    MainParser --> Step["--step<br/>Which workflow to run"]
    MainParser --> InputCSV["--input_csv<br/>Input file path"]
    MainParser --> Cluster["--cluster<br/>Cluster name"]
    MainParser --> Provider["--provider<br/>API provider"]
    MainParser --> TestProvider["--test_provider<br/>Provider for testing"]
    MainParser --> APIKey["--api_key<br/>Custom API key"]
    MainParser --> HistoryMode["--history_mode<br/>Conversation history mode"]
    MainParser --> SearchStrategy["--search_strategy<br/>breadth or depth"]
    MainParser --> ReportStyle["--report_style<br/>per_iteration or total_summary"]
    MainParser --> Iterations["--iterations<br/>Number of iterations"]
    MainParser --> MajorCluster["--major_cluster<br/>For subclustering"]
    MainParser --> Task["--task<br/>Additional task description"]
    MainParser --> TestGenes["--test_genes<br/>Genes for debugging"]
    
    Step -.controls.-> Function["main() dispatches to<br/>appropriate function"]
```

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1841-1868]()

## Usage Examples

The script includes extensive usage documentation in comments at the end of the file.

### Basic Analysis Examples

```bash
# Complete pipeline
python CASSIA_python_tutorial.py --step all

# Batch analysis only
python CASSIA_python_tutorial.py --step batch

# Score existing results
python CASSIA_python_tutorial.py --step score --input_csv path/to/results.csv

# Generate report
python CASSIA_python_tutorial.py --step report --input_csv path/to/scored.csv
```

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:2092-2101]()

### Provider-Specific Examples

```bash
# Using OpenAI
python CASSIA_python_tutorial.py --step batch --provider openai

# Using Anthropic
python CASSIA_python_tutorial.py --step batch --provider anthropic

# Using custom provider (DeepSeek)
python CASSIA_python_tutorial.py --step batch \
    --provider https://api.deepseek.com \
    --api_key YOUR_API_KEY
```

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:2111-2121]()

### Annotation Boost Examples

```bash
# Basic boost with default settings
python CASSIA_python_tutorial.py --step boost \
    --input_csv results.csv \
    --cluster monocyte

# Depth-first search strategy
python CASSIA_python_tutorial.py --step boost \
    --search_strategy depth \
    --report_style total_summary

# Boost with additional task
python CASSIA_python_tutorial.py --step boost_task \
    --cluster "cd8-positive, alpha-beta t cell" \
    --task "check if this cell shows exhaustion markers"
```

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:2123-2143]()

### Testing and Comparison Examples

```bash
# Test all providers for annotation boost
python CASSIA_python_tutorial.py --step test_boost --cluster monocyte

# Compare search strategies
python CASSIA_python_tutorial.py --step compare_strategies --cluster monocyte

# Test validator levels
python CASSIA_python_tutorial.py --step test_validators --provider openai

# Test image processing
python CASSIA_python_tutorial.py --step test_image
```

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:2161-2193]()

### Complex Workflow Examples

```bash
# Complete workflow with custom provider
python CASSIA_python_tutorial.py --step batch \
    --provider https://api.deepseek.com --api_key YOUR_KEY
python CASSIA_python_tutorial.py --step score \
    --provider https://api.deepseek.com --api_key YOUR_KEY \
    --input_csv ./test_results/custom_api/batch_analysis/results_full.csv
python CASSIA_python_tutorial.py --step boost \
    --provider https://api.deepseek.com --api_key YOUR_KEY \
    --input_csv ./test_results/custom_api/batch_analysis/results_full.csv \
    --cluster monocyte
```

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:2311-2314]()

## Specialized Testing Functions

### Model Settings Testing

The `test_model_settings()` function validates the model configuration system:

```python
from model_settings import (
    resolve_model_name,
    get_recommended_model,
    print_available_models
)
```

**Tests performed:**
1. Basic model resolution with tier shortcuts (`best`, `balanced`, `fast`, `recommended`)
2. Provider-specific recommendations
3. Error handling (provider required)
4. Exact model name passthrough
5. Available models listing

**Output:** Comprehensive test results saved to `test_results/model_settings_test/`

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1617-1836]()

### Image Processing Testing

The `test_llm_image_processing()` function validates vision-enabled LLM calls:

```mermaid
sequenceDiagram
    participant Script as test_llm_image_processing()
    participant Module as llm_image module
    participant Providers as LLM Providers
    
    Script->>Module: Import functions
    
    loop For each provider
        Script->>Module: call_llm_analyze_image()
        Module->>Providers: Basic analysis request
        Providers-->>Module: Analysis result
        Module-->>Script: Response
        
        Script->>Module: call_llm_with_image()
        Module->>Providers: Custom prompt + image
        Providers-->>Module: Custom result
        Module-->>Script: Response
        
        Script->>Module: call_llm_extract_text_from_image()
        Module->>Providers: OCR request
        Providers-->>Module: Extracted text
        Module-->>Script: Response
    end
    
    Script->>Script: Save results CSV
```

**Tested Functionality:**
- Basic image analysis
- Custom prompts with images
- OCR text extraction
- Multiple image support
- Error handling per provider

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1427-1615]()

### Cell Type Comparison

The `run_celltype_comparison()` and `run_symphony_agent()` functions demonstrate advanced multi-model comparison:

**Cell Type Comparison:**
- Uses contradictory marker sets to trigger discussion
- Tests ambiguous cell types (Naive B cell, Plasma cell, Plasmablast)
- Multi-round discussion mode
- Budget vs quality model presets

**Symphony Agent:**
- Advanced multi-model, multi-round framework
- Ideal for resolving subtle cell type differences
- Generates both CSV and HTML comparison reports
- Configurable discussion rounds

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:704-730](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:2333-2382]()

## API Key Management

The `setup_api_keys()` function provides interactive API key configuration:

```python
def setup_api_keys():
    """Setup API keys for various providers from environment variables."""
```

**Key Features:**
1. Checks for existing environment variables:
   - `OPENAI_API_KEY`
   - `ANTHROPIC_API_KEY`
   - `OPENROUTER_API_KEY`
2. Prompts for missing keys interactively
3. Sets keys in both environment and CASSIA configuration
4. Skippable for providers not being used

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1163-1207]()

## Debugging and Diagnostics

### Gene Extraction Diagnostics

The `debug_genes` step provides detailed diagnostics for gene extraction:

```bash
python CASSIA_python_tutorial.py --step debug_genes \
    --test_genes "CD133,CD9,ChAT,DCLK1" \
    --cluster monocyte
```

**Diagnostic Steps:**
1. Parses test conversation with gene requests
2. Validates gene availability in marker data
3. Tests extraction patterns
4. Identifies missing genes
5. Runs boost with debug mode enabled

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1969-2010]()

## Integration with CASSIA Core

The tutorial script imports and uses core CASSIA functionality:

```mermaid
graph TD
    Tutorial["CASSIA_python_tutorial.py"]
    
    subgraph "Core Imports"
        Tools["tools_function.py"]
        Main["main_function_code.py"]
        UQ["Uncertainty_quantification.py"]
        Sub["subclustering.py"]
        Boost["annotation_boost.py"]
        LLM["llm_utils.py"]
        Merge["merging_annotation.py"]
    end
    
    Tutorial --> Tools
    Tutorial --> Main
    Tutorial --> UQ
    Tutorial --> Sub
    Tutorial --> Boost
    Tutorial --> LLM
    Tutorial --> Merge
    
    Tools -.provides.-> Batch["runCASSIA_batch"]
    Main -.provides.-> Single["runCASSIA"]
    UQ -.provides.-> NTimes["runCASSIA_n_times"]
    Sub -.provides.-> SubFunc["runCASSIA_subclusters"]
    Boost -.provides.-> BoostFunc["runCASSIA_annotationboost"]
    LLM -.provides.-> Call["call_llm"]
    Merge -.provides.-> MergeFunc["merge_annotations"]
```

The script uses both relative and absolute imports to handle different execution contexts:

```python
try:
    from .tools_function import *
except ImportError:
    from tools_function import *
```

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:26-61]()

## Best Practices for Using the Tutorial

1. **Start Simple:** Begin with `--step batch` to understand basic annotation
2. **Test Providers:** Use `--step test_boost` to compare provider performance
3. **Custom Providers:** Always specify `--api_key` when using custom base URLs
4. **Debugging:** Use `--step debug_genes` when gene extraction issues occur
5. **Output Organization:** Results automatically organized by provider type
6. **Iterative Refinement:** Use `--step boost` on low-scoring clusters
7. **Search Strategy:** Custom providers automatically use depth-first search
8. **Documentation:** Extensive usage examples included in script comments

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:2088-2243]()

---
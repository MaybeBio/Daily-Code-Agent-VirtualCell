# Error Handling and Retry Logic

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/NAMESPACE](CASSIA_R/NAMESPACE)
- [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R)
- [CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py](CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_R/inst/python/CASSIA/engine/tools_function.py](CASSIA_R/inst/python/CASSIA/engine/tools_function.py)
- [CASSIA_R/inst/python/__pycache__/annotation_boost.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/annotation_boost.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/llm_utils.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/llm_utils.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/main_function_code.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/main_function_code.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/merging_annotation_code.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/merging_annotation_code.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc)
- [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_python/CASSIA/agents/subclustering/subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_python/CASSIA/core/model_settings.py](CASSIA_python/CASSIA/core/model_settings.py)
- [CASSIA_python/CASSIA/engine/tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py)

</details>



## Purpose and Scope

This document describes CASSIA's comprehensive error handling and retry mechanisms across all deployment modes (Python, R, Web). It covers setup-time validation, runtime error detection, batch processing failure management, and automatic retry strategies. The system employs a fail-fast philosophy for configuration errors while gracefully handling transient failures during analysis.

For information about input validation rules and requirements, see [Configuration and Parameters](#12). For parallel processing architecture details, see [Parallel Processing](#14.1).

---

## Error Handling Architecture

CASSIA implements a multi-layered error handling strategy that varies by context and deployment mode:

```mermaid
graph TB
    subgraph "Error Detection Layers"
        Setup["Setup/Installation Errors<br/>(Python environment, dependencies)"]
        Validation["Input Validation Errors<br/>(Parameters, data formats)"]
        Auth["Authentication Errors<br/>(API keys, provider access)"]
        Runtime["Runtime Errors<br/>(LLM failures, parsing errors)"]
        Batch["Batch Processing Errors<br/>(Partial failures)"]
    end
    
    subgraph "Error Handling Strategies"
        FailFast["Fail-Fast<br/>Immediate termination with<br/>diagnostic message"]
        Retry["Retry with Backoff<br/>Exponential delay between attempts"]
        Fallback["Graceful Fallback<br/>Use default/alternative method"]
        PartialSuccess["Partial Success<br/>Continue with warnings"]
    end
    
    subgraph "User Communication"
        Diagnostic["Diagnostic Messages<br/>Platform-specific instructions"]
        Progress["Progress Updates<br/>Track success/failure"]
        Summary["Error Summary<br/>Aggregate failure reports"]
    end
    
    Setup --> FailFast
    Setup --> Retry
    Validation --> FailFast
    Auth --> FailFast
    Runtime --> Retry
    Runtime --> Fallback
    Batch --> PartialSuccess
    
    FailFast --> Diagnostic
    Retry --> Progress
    Fallback --> Progress
    PartialSuccess --> Summary
    
    style Setup fill:#fff
    style Validation fill:#fff
    style Auth fill:#fff
    style Runtime fill:#fff
    style Batch fill:#fff
```

**Sources:** [CASSIA_R/R/annotator.R:1-896](), [CASSIA_python/CASSIA/engine/tools_function.py:1-500]()

---

## Setup Error Handling (R Package)

### Pre-Flight Checks and Diagnostics

The R package performs extensive validation before attempting to initialize the Python environment. This fail-fast approach prevents cryptic errors during analysis by detecting configuration issues early.

```mermaid
stateDiagram-v2
    [*] --> CheckPython: Package Load
    
    CheckPython --> CheckVersion: Python found
    CheckPython --> PythonNotFound: Python missing
    
    CheckVersion --> CheckEnvManagers: Version >= 3.8
    CheckVersion --> VersionTooOld: Version < 3.8
    
    CheckEnvManagers --> TrySetup: Managers available
    CheckEnvManagers --> NoEnvManager: No virtualenv/conda
    
    TrySetup --> SetupSuccess: Environment created
    TrySetup --> RetrySetup: Setup failed
    
    RetrySetup --> SetupSuccess: Retry succeeded
    RetrySetup --> SetupFailed: All attempts failed
    
    PythonNotFound --> ErrorMessage: Display platform-specific<br/>installation instructions
    VersionTooOld --> ErrorMessage
    NoEnvManager --> ErrorMessage
    SetupFailed --> ErrorMessage
    
    SetupSuccess --> [*]: Package ready
    ErrorMessage --> [*]: Graceful load with warnings
```

**Key Functions:**

| Function | Purpose | Failure Mode |
|----------|---------|--------------|
| `.check_python_available()` | Detects Python in PATH | Returns `available: FALSE` with error details |
| `.check_python_version()` | Validates Python >= 3.8 | Returns `ok: FALSE` with version info |
| `.check_env_managers_available()` | Checks virtualenv/conda | Returns `any_available: FALSE` |
| `.require_python()` | Runtime Python check | Stops execution with diagnostic message |

**Sources:** [CASSIA_R/R/annotator.R:22-91](), [CASSIA_R/R/annotator.R:143-159](), [CASSIA_R/R/annotator.R:785-896]()

### Platform-Specific Error Messages

CASSIA detects the operating system and provides tailored troubleshooting instructions. Each error template includes:

1. **PROBLEM**: What went wrong
2. **WHY THIS MATTERS**: Impact on functionality  
3. **HOW TO FIX**: Step-by-step platform-specific instructions

```mermaid
graph LR
    Error["Error Detected"] --> GetPlatform[".get_platform_info()"]
    GetPlatform --> Windows["Windows Detection"]
    GetPlatform --> Mac["macOS Detection"]
    GetPlatform --> Linux["Linux Detection"]
    
    Windows --> WinTemplate["Windows Instructions<br/>- Use Python installer<br/>- Check 'Add to PATH'<br/>- Run as Administrator"]
    Mac --> MacTemplate["macOS Instructions<br/>- Use Homebrew<br/>- Or download installer<br/>- Terminal commands"]
    Linux --> LinuxTemplate["Linux Instructions<br/>- apt/yum commands<br/>- Package manager specific<br/>- sudo requirements"]
    
    WinTemplate --> Display[".show_setup_error()"]
    MacTemplate --> Display
    LinuxTemplate --> Display
    
    Display --> User["Formatted message<br/>to user console"]
```

**Error Template Structure:**

```r
.error_messages <- list(
  python_not_found = list(
    what = "Python is not installed or not found in your system PATH.",
    why = "CASSIA requires Python 3.8+ to run its cell annotation engine.",
    fix_windows = c(...),
    fix_mac = c(...),
    fix_linux = c(...)
  ),
  # Additional error types...
)
```

**Sources:** [CASSIA_R/R/annotator.R:162-314](), [CASSIA_R/R/annotator.R:316-366]()

### Setup Retry Logic

The package attempts automatic recovery when environment setup fails during initial load:

```mermaid
sequenceDiagram
    participant Load as .onLoad()
    participant Try as Try Environment Setup
    participant Setup as setup_cassia_env()
    participant Import as Import CASSIA Package
    
    Load->>Try: Initial setup attempt
    
    alt Setup Succeeds
        Try->>Import: py_cassia <<- import_from_path()
        Import-->>Load: Success
    else Setup Fails
        Try->>Setup: Call setup_cassia_env()
        
        alt Retry Succeeds
            Setup->>Import: Environment created
            Import-->>Load: Success after retry
        else Retry Fails
            Setup-->>Load: Store error, continue load
            Note over Load: Package loads with warnings<br/>Functions will fail with helpful errors
        end
    end
```

The retry mechanism uses a two-stage approach:

1. **Initial attempt** during `.onLoad()` - tries to import bundled Python package
2. **Automatic retry** via `setup_cassia_env()` - creates environment from scratch

**Sources:** [CASSIA_R/R/annotator.R:387-490](), [CASSIA_R/R/annotator.R:1004-1058]()

---

## Input Validation (Fail-Fast)

### Validation Functions

All major analysis functions validate inputs before making API calls. This prevents wasted API usage and provides immediate feedback.

```mermaid
graph TD
    UserCall["runCASSIA() / runCASSIA_batch()"] --> ValidateFunc["validate_runCASSIA_inputs() /<br/>validate_runCASSIA_batch_inputs()"]
    
    ValidateFunc --> CheckN["Check n parameter<br/>(for uncertainty quantification)"]
    ValidateFunc --> CheckMarkers["Check marker_list/<br/>marker DataFrame"]
    ValidateFunc --> CheckParams["Check temperature,<br/>tissue, species"]
    
    CheckN --> NInvalid{"n < 1 or<br/>n > 50?"}
    CheckMarkers --> MarkersInvalid{"Empty or<br/>invalid format?"}
    CheckParams --> ParamsInvalid{"Invalid<br/>values?"}
    
    NInvalid -->|Yes| Raise["raise CASSIAValidationError<br/>with specific guidance"]
    MarkersInvalid -->|Yes| Raise
    ParamsInvalid -->|Yes| Raise
    
    NInvalid -->|No| Pass["Validation passed"]
    MarkersInvalid -->|No| Pass
    ParamsInvalid -->|No| Pass
    
    Pass --> Analysis["Proceed with analysis"]
    Raise --> User["User sees actionable<br/>error message"]
```

**Validation Rules:**

| Parameter | Validation | Error Message |
|-----------|-----------|---------------|
| `n` (iterations) | `1 <= n <= 50` | "n must be between 1 and 50 for runCASSIA_n_times" |
| `marker_list` | Non-empty list/string | "marker_list cannot be empty" |
| `temperature` | `0 <= temp <= 2` | "Temperature must be between 0 and 2" |
| `provider` | Valid provider or URL | "Unknown provider: {provider}" |
| `model` | Non-empty string | "Model name cannot be empty" |

**Sources:** [CASSIA_python/CASSIA/core/validation.py]() (referenced but not shown), [CASSIA_python/CASSIA/engine/tools_function.py:62-87]()

### CASSIAValidationError Exception

Custom exception class provides structured error information:

```python
class CASSIAValidationError(Exception):
    """Raised when input validation fails before analysis"""
    pass
```

This allows calling code to distinguish validation failures from runtime errors and handle them appropriately.

**Sources:** [CASSIA_python/CASSIA/core/exceptions.py]() (referenced)

---

## Batch Processing Error Handling

### Parallel Execution with Partial Failures

Batch operations use `ThreadPoolExecutor` to process multiple clusters in parallel. The system tracks both successes and failures, continuing execution even when some tasks fail.

```mermaid
graph TB
    Start["runCASSIA_batch()<br/>runCASSIA_n_subcluster()"] --> Executor["ThreadPoolExecutor<br/>(max_workers threads)"]
    
    Executor --> Submit["Submit all tasks<br/>as futures"]
    
    Submit --> Wait["as_completed()<br/>Wait for results"]
    
    Wait --> CheckFuture{"Future<br/>result?"}
    
    CheckFuture -->|Success| RecordSuccess["Append to result_files<br/>Print success message"]
    CheckFuture -->|Exception| RecordFailure["Append to failed_iterations<br/>with error message"]
    
    RecordSuccess --> MoreTasks{"More<br/>tasks?"}
    RecordFailure --> MoreTasks
    
    MoreTasks -->|Yes| Wait
    MoreTasks -->|No| Evaluate["Evaluate overall status"]
    
    Evaluate --> AllFailed{"All tasks<br/>failed?"}
    Evaluate --> SomeFailed{"Some tasks<br/>failed?"}
    
    AllFailed -->|Yes| RaiseError["raise RuntimeError<br/>with sample error"]
    SomeFailed -->|Yes| WarnPartial["Print warning with<br/>failure summary"]
    
    AllFailed -->|No| Success["Return results"]
    SomeFailed -->|No| Success
```

**Error Aggregation Pattern:**

```python
failed_iterations = []

with ThreadPoolExecutor(max_workers=max_workers) as executor:
    futures = {executor.submit(run_single_analysis, i): i for i in range(n)}
    result_files = []
    
    for future in as_completed(futures):
        i = futures[future]
        try:
            result_file = future.result()
            result_files.append(result_file)
        except Exception as exc:
            failed_iterations.append((i+1, str(exc)))

# Total failure check
if len(result_files) == 0 and len(failed_iterations) > 0:
    raise RuntimeError(f"All {n} iterations failed")

# Partial failure warning
if failed_iterations:
    print(f"Warning: {len(failed_iterations)} of {n} iterations failed")
```

**Sources:** [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:415-447](), [CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py:415-447]()

### BatchProgressTracker

Thread-safe progress tracking for concurrent operations:

```mermaid
classDiagram
    class BatchProgressTracker {
        +int total_clusters
        +int completed
        +int failed
        +set active_clusters
        +Lock lock
        +start(cluster_id)
        +complete(cluster_id, success)
        +update_progress()
        +get_summary()
    }
    
    class ThreadPoolExecutor {
        +submit(fn, args)
        +as_completed(futures)
    }
    
    class Worker {
        +cluster_id
        +run_analysis()
        +report_result()
    }
    
    ThreadPoolExecutor --> Worker : creates
    Worker --> BatchProgressTracker : start()
    Worker --> BatchProgressTracker : complete()
    BatchProgressTracker --> Console : Print progress bar
```

The tracker provides real-time feedback without flooding the console:

- **Thread-safe updates**: Uses locks to prevent race conditions
- **Active cluster tracking**: Shows which clusters are currently processing
- **Progress bar**: Visual indication of completion percentage
- **Clean output**: Single-line updates using `\r` carriage return

**Sources:** [CASSIA_python/CASSIA/core/progress_tracker.py]() (referenced), [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:123-173]()

---

## Graceful Fallbacks and Recovery

### LLM Summarization Fallback

When conversation history summarization fails, the system falls back to truncated text:

```python
def summarize_conversation_history(full_history, provider, model, temperature):
    try:
        summary = call_llm(prompt=summarization_prompt, ...)
        return summary.strip()
    except Exception as e:
        print(f"Warning: Failed to summarize: {e}")
        print("Falling back to truncated original text...")
        if len(full_history) > 2000:
            return full_history[:2000] + "...\n[Text truncated due to failure]"
        return full_history
```

This ensures annotation boost can continue even if summarization LLM calls fail.

**Sources:** [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:88-94](), [CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py:88-94]()

### Gene ID Conversion Error Handling

The `get_marker_info()` function handles missing genes gracefully:

```mermaid
graph TD
    FilterMarker["filter_marker(gene_list)"] --> ConvertIDs["convert_gene_ids()<br/>or convert_dataframe_gene_ids()"]
    
    ConvertIDs --> TryConvert{"Gene conversion<br/>succeeds?"}
    
    TryConvert -->|Success| UseConverted["Use converted gene symbols"]
    TryConvert -->|KeyError| PrintWarning["print warning<br/>Use original marker dataframe"]
    
    UseConverted --> CheckRows["Check marker_df rows"]
    PrintWarning --> CheckRows
    
    CheckRows --> HasRows{"marker_df.shape[0] > 0?"}
    
    HasRows -->|Yes| SwapColumns["Safely swap Result ID<br/>and marker columns"]
    HasRows -->|No| SkipSwap["print warning<br/>Skip column swap"]
    
    SwapColumns --> Continue["Continue processing"]
    SkipSwap --> Continue
```

Error handling prevents cascade failures:

```python
try:
    marker_df = get_top_markers(marker, n_genes=n_genes)
except KeyError as e:
    print(f"Warning: {e}. Using original marker dataframe.")
    marker_df = marker.copy()

try:
    # Perform column swapping
    if marker_df.shape[0] > 0:
        # Safe operations...
except Exception as e:
    print(f"Warning: Error during column swap: {e}. Continuing without swapping.")
```

**Sources:** [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:378-408](), [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:473-600]()

### XML Parsing Failure Recovery

The subclustering agent handles LLM output parsing failures by saving raw output for debugging:

```python
def write_results_to_csv(results, output_name):
    # Try to parse XML format
    cluster_matches = re.findall(pattern, results_str, re.DOTALL)
    
    if rows:
        df = pd.DataFrame(rows, columns=[...])
        df.to_csv(output_name, index=False)
        return df
    
    # If parsing fails, save raw output
    raw_output_file = f"{output_name}.txt"
    with open(raw_output_file, "w") as f:
        f.write(results_str)
    
    raise RuntimeError(
        f"SUBCLUSTERING FAILED - Could not parse LLM results\n"
        f"Raw output saved to: {raw_output_file}\n"
        f"Expected XML format: <cluster id=\"1\">...</cluster>"
    )
```

This preserves evidence for debugging while still reporting the failure clearly.

**Sources:** [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:242-254](), [CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py:242-254]()

---

## Error Communication Patterns

### Diagnostic Message Structure

CASSIA uses a consistent format for actionable error messages:

```
============================================================
  CASSIA Error: [Error Type]
============================================================

PROBLEM: [What went wrong]

WHY THIS MATTERS: [Impact on functionality]

QUICK FIX:
  1. [Step one]
  2. [Step two]
  3. [Step three]

NEED HELP? Visit: https://github.com/ElliotXie/CASSIA
============================================================
```

**Message Formatting Functions:**

| Function | Purpose |
|----------|---------|
| `.show_setup_error()` | Platform-specific setup instructions |
| `.show_python_not_found_message()` | Python installation guide |
| `.show_python_version_message()` | Python upgrade instructions |
| `.show_no_env_manager_message()` | Environment manager setup |
| `.show_setup_failed_message()` | Troubleshooting failed setup |

**Sources:** [CASSIA_R/R/annotator.R:531-779]()

### Progress and Status Updates

Different verbosity levels for different contexts:

```mermaid
graph LR
    SingleRun["Single runCASSIA()"] --> Verbose1["Detailed output<br/>- Model used<br/>- Validation steps<br/>- Final annotation"]
    
    BatchRun["runCASSIA_batch()"] --> Verbose2["Progress tracking<br/>- Completed/Total<br/>- Active clusters<br/>- Failures count"]
    
    UncertaintyQuant["runCASSIA_n_times()"] --> Verbose3["Minimal per-iteration<br/>Aggregate summary<br/>- Total time<br/>- Success rate"]
    
    BatchRun --> VerboseOff{"verbose=False?"}
    VerboseOff -->|Yes| Silent["Suppress individual<br/>cluster messages"]
    VerboseOff -->|No| Normal["Show all progress"]
```

**Verbosity Control:**

- **Single analysis**: Full conversation history and reasoning
- **Batch processing**: Progress bar with summary statistics
- **High-parallelism (uncertainty quantification)**: Top-level progress only with `verbose=False` to individual batch calls

**Sources:** [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:163-164](), [CASSIA_python/CASSIA/engine/tools_function.py:250-350]()

---

## Reference Agent Error Handling

The optional reference retrieval system degrades gracefully when unavailable or when errors occur:

```python
# Check if reference agent is available
if ReferenceAgent is None:
    if use_reference:
        logger.warning("Reference agent not available. Running without reference.")
    reference_info["reason"] = "Reference agent not available"
    return _run_core_analysis(...)

# Use reference if requested
if use_reference:
    try:
        ref_result = ref_agent.get_reference_for_markers(...)
        if ref_result.get("should_use_reference"):
            reference_content = format_reference_for_prompt(ref_result["content"])
            combined_info = additional_info + "\n\n" + reference_content
        else:
            reference_info["reason"] = "Reference not needed"
    except Exception as e:
        logger.warning(f"Reference retrieval failed: {e}. Continuing without reference.")
        reference_info["reason"] = f"Reference retrieval failed: {str(e)}"
```

This ensures analysis can proceed even when:
- Reference agent is not installed
- PubMed API is unavailable  
- LLM complexity assessment fails
- Reference formatting errors occur

**Sources:** [CASSIA_python/CASSIA/engine/tools_function.py:200-250]() (approximate, based on pattern)

---

## Summary: Error Handling Philosophy

| Layer | Strategy | Rationale |
|-------|----------|-----------|
| **Setup** | Fail-fast with detailed instructions | Prevent confusing runtime errors |
| **Validation** | Fail-fast before API calls | Save API costs, provide immediate feedback |
| **LLM Calls** | Graceful degradation | Transient failures shouldn't abort entire batch |
| **Batch Processing** | Partial success tolerated | Get results for successful clusters |
| **Parsing** | Save raw output on failure | Preserve debugging information |
| **Optional Features** | Fallback to core functionality | Reference agent, summarization can fail safely |

The system distinguishes between:

- **Configuration errors** (user must fix) → Fail-fast with instructions
- **Transient errors** (temporary network/API issues) → Retry or continue
- **Partial failures** (some items in batch fail) → Complete with warnings
- **Optional feature failures** (reference, summarization) → Degrade gracefully

**Sources:** [CASSIA_R/R/annotator.R:1-1100](), [CASSIA_python/CASSIA/engine/tools_function.py:1-600](), [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:415-467](), [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:27-94]()

---
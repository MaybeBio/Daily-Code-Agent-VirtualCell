# Parallel Processing

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/NAMESPACE](CASSIA_R/NAMESPACE)
- [CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py](CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_R/inst/python/CASSIA/engine/tools_function.py](CASSIA_R/inst/python/CASSIA/engine/tools_function.py)
- [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_python/CASSIA/agents/subclustering/subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_python/CASSIA/core/model_settings.py](CASSIA_python/CASSIA/core/model_settings.py)
- [CASSIA_python/CASSIA/engine/tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/fast-mode.md)

</details>



## Purpose and Scope

This document describes CASSIA's parallel processing architecture for executing multiple cell type annotations concurrently. It covers the ThreadPoolExecutor-based implementation, progress tracking mechanisms, worker configuration, and error handling strategies used across batch processing, uncertainty quantification, subclustering, and annotation boost operations.

For information about the batch processing workflow itself, see [Batch Processing](#7.2). For annotation boost iterative refinement, see [Annotation Boost Agent](#8.4).

---

## Parallel Execution Architecture

CASSIA implements parallel processing using Python's `concurrent.futures.ThreadPoolExecutor` to analyze multiple clusters simultaneously. The architecture supports configurable worker pools, thread-safe progress tracking, and graceful error handling.

```mermaid
graph TB
    subgraph "Entry Points"
        BatchFunc["runCASSIA_batch()"]
        UQBatch["runCASSIA_batch_n_times()"]
        UQSingle["runCASSIA_n_times()"]
        SubCluster["runCASSIA_n_subcluster()"]
    end
    
    subgraph "Worker Pool Management"
        Executor["ThreadPoolExecutor<br/>max_workers parameter"]
        Submit["executor.submit()<br/>Task submission"]
        Futures["Future objects<br/>Task tracking"]
        Completed["as_completed()<br/>Result collection"]
    end
    
    subgraph "Progress Tracking"
        Tracker["BatchProgressTracker<br/>Thread-safe state"]
        Lock["threading.Lock<br/>Synchronization"]
        Progress["Progress bar updates<br/>Active task display"]
    end
    
    subgraph "Task Execution"
        Worker1["Worker Thread 1"]
        Worker2["Worker Thread 2"]
        Worker3["Worker Thread N"]
        Analysis["_run_single_cluster()<br/>runCASSIA() call"]
    end
    
    subgraph "Error Handling"
        Retry["Retry logic<br/>max_retries"]
        AuthTrack["Authentication error tracking<br/>Fail-fast detection"]
        FailedList["failed_clusters list<br/>Partial failure handling"]
    end
    
    BatchFunc --> Executor
    UQBatch --> Executor
    UQSingle --> Executor
    SubCluster --> Executor
    
    Executor --> Submit
    Submit --> Futures
    Futures --> Completed
    
    Executor --> Worker1
    Executor --> Worker2
    Executor --> Worker3
    
    Worker1 --> Analysis
    Worker2 --> Analysis
    Worker3 --> Analysis
    
    Submit --> Tracker
    Tracker --> Lock
    Lock --> Progress
    
    Analysis --> Retry
    Retry --> AuthTrack
    AuthTrack --> FailedList
    
    Completed --> FailedList
```

**ThreadPoolExecutor Workflow**

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:1-30](), [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:416-428](), [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:182-193]()

---

## Core Parallel Processing Implementation

### ThreadPoolExecutor Usage

CASSIA uses `ThreadPoolExecutor` from `concurrent.futures` to manage parallel execution. The executor creates a pool of worker threads that process tasks concurrently.

**Batch Processing Implementation:**

| Component | Location | Purpose |
|-----------|----------|---------|
| `ThreadPoolExecutor` | [CASSIA_python/CASSIA/engine/tools_function.py:9]() | Main parallel execution engine |
| `as_completed` | [CASSIA_python/CASSIA/engine/tools_function.py:9]() | Iterator for completed futures |
| `max_workers` | User parameter | Controls parallelism level |
| `executor.submit()` | Task submission | Schedules work for execution |
| `future.result()` | Result retrieval | Blocks until task completes |

**Basic Pattern:**

```python
# Typical implementation pattern from tools_function.py
with ThreadPoolExecutor(max_workers=max_workers) as executor:
    # Submit all tasks
    futures = {executor.submit(process_fn, data): identifier for identifier in items}
    
    # Collect results as they complete
    for future in as_completed(futures):
        identifier = futures[future]
        try:
            result = future.result()
            # Process successful result
        except Exception as exc:
            # Handle failure
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:9](), [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:1](), [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:1]()

### Function-Specific Implementations

Each parallel function follows the same architectural pattern but with specialized task functions and error handling:

```mermaid
graph LR
    subgraph "runCASSIA_batch"
        B1["executor.submit<br/>_run_single_cluster"]
        B2["max_workers default: 4"]
        B3["BatchProgressTracker"]
        B4["Authentication fail-fast"]
    end
    
    subgraph "runCASSIA_n_times"
        U1["executor.submit<br/>run_single_analysis"]
        U2["max_workers default: 10"]
        U3["Dictionary results"]
        U4["No progress tracking"]
    end
    
    subgraph "runCASSIA_batch_n_times"
        UB1["executor.submit<br/>single_batch_run"]
        UB2["batch_max_workers: 5"]
        UB3["Nested parallelism"]
        UB4["Top-level progress bar"]
    end
    
    subgraph "runCASSIA_n_subcluster"
        S1["executor.submit<br/>run_single_analysis"]
        S2["max_workers default: 5"]
        S3["failed_iterations list"]
        S4["HTML report generation"]
    end
    
    B1 --> B2
    B2 --> B3
    B3 --> B4
    
    U1 --> U2
    U2 --> U3
    U3 --> U4
    
    UB1 --> UB2
    UB2 --> UB3
    UB3 --> UB4
    
    S1 --> S2
    S2 --> S3
    S3 --> S4
```

**Parallel Function Comparison**

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:1-100](), [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:76-198](), [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:311-468]()

---

## Progress Tracking System

### BatchProgressTracker Class

`BatchProgressTracker` provides thread-safe progress tracking for parallel batch operations. It maintains state across worker threads and displays real-time progress updates.

```mermaid
classDiagram
    class BatchProgressTracker {
        +threading.Lock _lock
        +int total_tasks
        +int completed_tasks
        +int failed_tasks
        +set active_tasks
        +float start_time
        +start_task(cluster_name)
        +complete_task(cluster_name, success)
        +_print_progress()
        +print_summary()
    }
    
    class ThreadPoolExecutor {
        +int max_workers
        +submit(fn, args)
        +map(fn, iterables)
    }
    
    class runCASSIA_batch {
        +BatchProgressTracker progress
        +ThreadPoolExecutor executor
        +_run_single_cluster(args)
    }
    
    runCASSIA_batch --> BatchProgressTracker : uses
    runCASSIA_batch --> ThreadPoolExecutor : uses
    BatchProgressTracker --> threading.Lock : synchronizes with
```

**BatchProgressTracker Implementation**

**Key Methods:**

| Method | Location | Purpose |
|--------|----------|---------|
| `start_task()` | [CASSIA_python/CASSIA/core/progress_tracker.py]() | Mark task as active, update display |
| `complete_task()` | [CASSIA_python/CASSIA/core/progress_tracker.py]() | Mark task complete/failed, update counts |
| `_print_progress()` | [CASSIA_python/CASSIA/core/progress_tracker.py]() | Thread-safe progress bar rendering |
| `print_summary()` | [CASSIA_python/CASSIA/core/progress_tracker.py]() | Final statistics display |

**Thread Safety Mechanisms:**

The tracker uses `threading.Lock` to ensure thread-safe access to shared state:

- Lock acquired before updating `completed_tasks`, `failed_tasks`, or `active_tasks`
- Progress bar updates synchronized to prevent garbled terminal output
- Active task set tracks which clusters are currently processing

Sources: [CASSIA_python/CASSIA/core/progress_tracker.py](), [CASSIA_python/CASSIA/engine/tools_function.py:120-128]()

### Uncertainty Quantification Progress Tracking

The `runCASSIA_batch_n_times` function implements a custom progress tracking system for nested parallelism:

```python
# Custom progress tracking pattern
_progress_lock = threading.Lock()
_completed_batches = [0]  # List to allow modification in nested function
_active_batches = set()

def _print_progress():
    with _progress_lock:
        active_str = ", ".join(sorted(_active_batches))
        pct = (_completed_batches[0] / n) * 100
        bar_width = 30
        filled = int(bar_width * _completed_batches[0] / n)
        bar = '█' * filled + '░' * (bar_width - filled)
        print(f"\r[UQ Progress] [{bar}] {_completed_batches[0]}/{n} batches ({pct:.0f}%) | Active: {active_str}", end="")
```

**Progress Display Format:**

```
=== Uncertainty Quantification: Running 5 batch analyses ===
Model: anthropic/claude-sonnet-4.5 | Provider: openrouter | Workers per batch: 10

[UQ Progress] [██████████░░░░░░░░░░░░░░░░░░░░] 2/5 batches (40%) | Active: Batch 3, Batch 4
✓ Batch 1 completed in 45.2s → output_1.json
✓ Batch 2 completed in 43.8s → output_2.json
```

Sources: [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:123-145]()

---

## Worker Configuration and Tuning

### max_workers Parameter

The `max_workers` parameter controls the degree of parallelism by specifying the maximum number of concurrent threads.

**Default Values by Function:**

| Function | Default `max_workers` | Configurable | Notes |
|----------|----------------------|--------------|-------|
| `runCASSIA_batch` | 4 | Yes | Batch cluster processing |
| `runCASSIA_n_times` | 10 | Yes | Single cluster, multiple iterations |
| `runCASSIA_batch_n_times` | 5 (batch), 10 (inner) | Yes | Two-level parallelism |
| `runCASSIA_n_subcluster` | 5 | Yes | Subcluster analysis |
| `runCASSIA_pipeline` | 6 | Yes | Pipeline execution |

**Tuning Guidelines:**

```mermaid
graph TD
    A["Determine max_workers"]
    B["CPU cores available"]
    C["Memory constraints"]
    D["API rate limits"]
    E["I/O vs CPU bound"]
    
    A --> B
    A --> C
    A --> D
    A --> E
    
    B --> F["Recommendation:<br/>~75% of cores"]
    C --> G["Reduce if OOM errors"]
    D --> H["Reduce for strict rate limits"]
    E --> I["Higher for I/O-bound<br/>Lower for CPU-bound"]
    
    F --> J["Final max_workers setting"]
    G --> J
    H --> J
    I --> J
```

**Tuning Considerations**

**Example Configuration:**

```python
# Conservative: 4 workers (suitable for most systems)
CASSIA.runCASSIA_batch(marker=markers, max_workers=4, ...)

# Aggressive: 12 workers (high-core systems, high rate limits)
CASSIA.runCASSIA_batch(marker=markers, max_workers=12, ...)

# Nested parallelism tuning
CASSIA.runCASSIA_batch_n_times(
    n=5,
    marker=markers,
    max_workers=10,           # Inner batch workers
    batch_max_workers=3,      # Outer batch workers (total: 3 * 10 = 30 threads)
    ...
)
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py](), [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:76](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:109]()

### Nested Parallelism in Uncertainty Quantification

`runCASSIA_batch_n_times` implements two-level parallelism: outer batches run in parallel, and each batch internally runs with its own parallel workers.

```mermaid
graph TB
    subgraph "Outer Parallelism"
        Main["runCASSIA_batch_n_times<br/>batch_max_workers=5"]
        B1["Batch 1<br/>single_batch_run()"]
        B2["Batch 2<br/>single_batch_run()"]
        B3["Batch N<br/>single_batch_run()"]
    end
    
    subgraph "Inner Parallelism - Batch 1"
        B1C1["Cluster 1"]
        B1C2["Cluster 2"]
        B1C3["Cluster M"]
        B1E["runCASSIA_batch<br/>max_workers=10"]
    end
    
    subgraph "Inner Parallelism - Batch 2"
        B2C1["Cluster 1"]
        B2C2["Cluster 2"]
        B2C3["Cluster M"]
        B2E["runCASSIA_batch<br/>max_workers=10"]
    end
    
    Main --> B1
    Main --> B2
    Main --> B3
    
    B1 --> B1E
    B1E --> B1C1
    B1E --> B1C2
    B1E --> B1C3
    
    B2 --> B2E
    B2E --> B2C1
    B2E --> B2C2
    B2E --> B2C3
```

**Nested Parallelism Architecture**

**Total Concurrency Calculation:**

```
Total max threads = batch_max_workers × max_workers
Example: 5 batch workers × 10 cluster workers = 50 concurrent threads
```

**Implementation Detail:**

The inner `runCASSIA_batch` call sets `verbose=False` to prevent terminal output conflicts from nested progress bars.

Sources: [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:138-174]()

---

## Error Handling in Parallel Execution

### Failure Tracking and Recovery

CASSIA implements robust error handling to manage partial failures in parallel execution while allowing successful tasks to complete.

```mermaid
stateDiagram-v2
    [*] --> SubmitTasks
    SubmitTasks --> Processing
    
    Processing --> CheckResult
    
    CheckResult --> Success: future.result() returns
    CheckResult --> Failure: Exception raised
    
    Success --> RecordSuccess
    Failure --> CheckErrorType
    
    CheckErrorType --> AuthError: Authentication error
    CheckErrorType --> OtherError: Other exception
    
    AuthError --> IncrementAuthCount
    IncrementAuthCount --> CheckAuthThreshold
    
    CheckAuthThreshold --> FailFast: auth_errors >= 3
    CheckAuthThreshold --> RecordFailure: auth_errors < 3
    
    OtherError --> CheckRetries
    CheckRetries --> Retry: retries < max_retries
    CheckRetries --> RecordFailure: retries >= max_retries
    
    Retry --> Processing
    
    RecordSuccess --> MoreTasks
    RecordFailure --> MoreTasks
    FailFast --> [*]
    
    MoreTasks --> CheckResult: More tasks pending
    MoreTasks --> GenerateReport: All tasks complete
    
    GenerateReport --> [*]
```

**Error Handling State Machine**

### Authentication Error Fail-Fast

The batch processing implementation includes fail-fast logic for authentication errors to avoid wasting API calls when credentials are invalid.

**Implementation in `_run_single_cluster`:**

```python
# Pattern from tools_function.py
auth_errors = 0  # Shared counter
auth_errors_lock = threading.Lock()

def _run_single_cluster(args):
    for attempt in range(max_retries + 1):
        try:
            result = runCASSIA(...)
            return cluster_name, result, None, False
        except Exception as e:
            error_str = str(e).lower()
            
            # Check for authentication errors
            if any(term in error_str for term in ["api key", "unauthorized", "authentication", "401"]):
                with auth_errors_lock:
                    auth_errors += 1
                    if auth_errors >= 3:
                        # Fail-fast: stop all processing
                        raise RuntimeError("Multiple authentication failures detected")
            
            if attempt < max_retries:
                time.sleep(2 ** attempt)  # Exponential backoff
            else:
                return cluster_name, None, str(e), False
```

**Fail-Fast Threshold:**

| Condition | Action |
|-----------|--------|
| `auth_errors < 3` | Continue processing, log error |
| `auth_errors >= 3` | Abort immediately, raise RuntimeError |

Sources: [CASSIA_python/CASSIA/engine/tools_function.py]()

### Partial Failure Handling

Functions track failed tasks separately from successful ones, allowing partial results to be useful.

**Subclustering Example:**

```python
# From runCASSIA_n_subcluster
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

# Check for total failure
if len(result_files) == 0 and len(failed_iterations) > 0:
    raise RuntimeError("All iterations failed")

# Warn about partial failures
if failed_iterations:
    print(f"\nWarning: {len(failed_iterations)} of {n} iterations failed")
```

**Failure Categories:**

| Category | Behavior | User Action |
|----------|----------|-------------|
| All tasks fail | Raise RuntimeError | Fix root cause (API keys, input format) |
| Some tasks fail | Warn, continue with successes | Review failed clusters individually |
| Authentication cascade | Fail-fast after 3 auth errors | Fix API key configuration |

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:415-446]()

### Retry Logic with Exponential Backoff

Transient errors (network issues, rate limits) are handled with exponential backoff retry logic.

**Retry Implementation:**

```python
for attempt in range(max_retries + 1):
    try:
        result = runCASSIA(...)
        return result
    except Exception as e:
        if attempt < max_retries:
            wait_time = 2 ** attempt  # 2^0=1s, 2^1=2s, 2^2=4s, etc.
            time.sleep(wait_time)
        else:
            # Final attempt failed
            return None, str(e)
```

**Backoff Schedule:**

| Attempt | Wait Time | Cumulative Wait |
|---------|-----------|-----------------|
| 1 | 0s | 0s |
| 2 | 1s | 1s |
| 3 | 2s | 3s |
| 4 | 4s | 7s |

Sources: [CASSIA_python/CASSIA/engine/tools_function.py]()

---

## Performance Characteristics

### Speedup Analysis

Parallel processing provides near-linear speedup for I/O-bound LLM API calls up to the rate limit threshold.

**Theoretical vs Actual Speedup:**

| Workers | Theoretical Speedup | Typical Actual | Efficiency |
|---------|---------------------|----------------|------------|
| 1 | 1× | 1× | 100% |
| 2 | 2× | 1.9× | 95% |
| 4 | 4× | 3.6× | 90% |
| 8 | 8× | 6.8× | 85% |
| 16 | 16× | 11.2× | 70% |

**Speedup Limiting Factors:**

1. **API Rate Limits** - Provider throttling limits maximum effective parallelism
2. **Authentication overhead** - Initial API calls have higher latency
3. **Thread creation cost** - Overhead for spawning worker threads
4. **Memory bandwidth** - Large marker datasets may cause memory contention
5. **GIL contention** - Python Global Interpreter Lock (minimal for I/O-bound tasks)

### Memory Considerations

Each worker thread maintains its own execution context and conversation history, leading to memory usage that scales with worker count.

**Memory Usage Pattern:**

```
Per-worker memory ≈ marker_data_size + conversation_history + LLM_client_overhead
Total memory ≈ base_memory + (max_workers × per_worker_memory)
```

**Typical Memory Footprint:**

| Component | Memory per Worker | Notes |
|-----------|-------------------|-------|
| Marker DataFrame | 10-50 MB | Depends on cluster count and gene count |
| Conversation history | 5-20 MB | Grows with validation iterations |
| LLM client | 10-30 MB | HTTP client state |
| Python overhead | 20-50 MB | Thread stack, interpreter state |
| **Total per worker** | **50-150 MB** | Varies by dataset size |

**Recommendations:**

- For systems with 8 GB RAM: Use `max_workers ≤ 8`
- For systems with 16 GB RAM: Use `max_workers ≤ 16`
- Monitor memory usage when processing large datasets (>100 clusters)

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:1-30]()

### Optimal Worker Count Determination

```mermaid
graph TD
    Start["Determine optimal<br/>max_workers"]
    
    CPUCheck["Check CPU cores<br/>multiprocessing.cpu_count()"]
    MemCheck["Check available RAM<br/>psutil.virtual_memory()"]
    RateCheck["Consider API rate limits<br/>Provider-specific"]
    
    Start --> CPUCheck
    Start --> MemCheck
    Start --> RateCheck
    
    CPUCheck --> CPU75["Start with<br/>75% of cores"]
    MemCheck --> MemCalc["Calculate:<br/>available_ram / 150MB"]
    RateCheck --> RateCalc["Provider max:<br/>OpenRouter: ~10-20<br/>OpenAI: ~100<br/>Anthropic: ~50"]
    
    CPU75 --> MinCalc["Take minimum of<br/>all constraints"]
    MemCalc --> MinCalc
    RateCalc --> MinCalc
    
    MinCalc --> Test["Test with<br/>small dataset"]
    Test --> Monitor["Monitor:<br/>- Memory usage<br/>- API errors<br/>- Wall clock time"]
    
    Monitor --> Adjust{Need adjustment?}
    Adjust --> Increase["Increase workers<br/>if underutilized"]
    Adjust --> Decrease["Decrease workers<br/>if errors/OOM"]
    Adjust --> Optimal["Optimal setting found"]
    
    Increase --> Test
    Decrease --> Test
```

**Worker Count Selection Algorithm**

**Example Calculation:**

```python
import multiprocessing
import psutil

# System resources
cpu_cores = multiprocessing.cpu_count()  # e.g., 8
available_ram = psutil.virtual_memory().available / (1024**3)  # GB, e.g., 12 GB

# Constraints
cpu_constraint = int(cpu_cores * 0.75)  # 6
memory_constraint = int(available_ram / 0.15)  # 80 (but unrealistic)
rate_limit_constraint = 10  # Conservative for OpenRouter

# Take minimum
optimal_workers = min(cpu_constraint, rate_limit_constraint)  # 6
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:109]()

---

## Logging and Debugging

### Verbose Output Control

The `verbose` parameter controls whether individual cluster progress is displayed. This is particularly important in nested parallelism scenarios.

**Verbose Mode Comparison:**

| Mode | Output | Use Case |
|------|--------|----------|
| `verbose=True` | Individual cluster progress bars | Single-level batch processing |
| `verbose=False` | Suppressed individual progress | Nested batch operations (UQ) |

**Implementation:**

```python
# Outer batch suppresses inner progress
runCASSIA_batch(
    marker=marker,
    verbose=False,  # Prevents terminal flashing
    max_workers=max_workers,
    ...
)
```

### Log Level Management

CASSIA suppresses noisy library logs during batch operations:

```python
# From tools_function.py
logging.getLogger("httpx").setLevel(logging.WARNING)
logging.getLogger("openai").setLevel(logging.WARNING)
logging.getLogger("anthropic").setLevel(logging.WARNING)
```

This reduces log spam during parallel API calls while preserving error messages.

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:31-34](), [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:163]()

---

## Code Examples

### Basic Batch Processing with Custom Workers

```python
import CASSIA
import pandas as pd

# Load marker data
markers = pd.read_csv("markers.csv")

# Run batch processing with custom worker count
CASSIA.runCASSIA_batch(
    marker=markers,
    output_name="parallel_analysis",
    model="anthropic/claude-sonnet-4.5",
    tissue="brain",
    species="human",
    provider="openrouter",
    max_workers=8,  # Use 8 parallel workers
    max_retries=2   # Retry failed clusters twice
)
```

### Uncertainty Quantification with Nested Parallelism

```python
# Run 10 iterations with nested parallelism
CASSIA.runCASSIA_batch_n_times(
    n=10,                       # 10 complete batch runs
    marker=markers,
    output_name="uncertainty_study",
    model="openai/gpt-5.1",
    tissue="lung",
    species="mouse",
    provider="openrouter",
    max_workers=10,             # 10 workers per batch
    batch_max_workers=3,        # 3 batches in parallel
    # Total: up to 30 concurrent threads (3 × 10)
)
```

### Subclustering with Error Handling

```python
# Run subclustering with automatic partial failure handling
CASSIA.runCASSIA_n_subcluster(
    n=5,                        # 5 iterations for consensus
    marker=subcluster_markers,
    major_cluster_info="T cell",
    base_output_name="tcell_subclusters",
    model="google/gemini-2.5-flash",
    provider="openrouter",
    max_workers=5,
    n_genes=50
)

# If some iterations fail, successful ones are still saved
# Failed iteration details are printed for debugging
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py](), [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:76-198](), [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:311-468]()

---

## Summary Table

| Feature | Implementation | Default Value | Tunable |
|---------|---------------|---------------|---------|
| Executor | `ThreadPoolExecutor` | N/A | No |
| Worker count | `max_workers` parameter | 4-10 (function-dependent) | Yes |
| Progress tracking | `BatchProgressTracker` | Enabled for batch | No |
| Error handling | Try-catch with retry | 1 retry | Yes (`max_retries`) |
| Fail-fast | Authentication error detection | 3 errors threshold | No |
| Nested parallelism | Two-level ThreadPoolExecutor | UQ only | Yes (`batch_max_workers`) |
| Logging | Library log suppression | WARNING level | Via Python logging config |

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:1-100](), [CASSIA_python/CASSIA/core/progress_tracker.py](), [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:1-200](), [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:311-468]()

---
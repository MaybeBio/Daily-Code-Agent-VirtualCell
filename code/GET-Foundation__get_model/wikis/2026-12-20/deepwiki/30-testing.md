# Testing

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
- [MANIFEST.in](MANIFEST.in)
- [get_model/config/__init__.py](get_model/config/__init__.py)
- [get_model/task.py](get_model/task.py)
- [pyproject.toml](pyproject.toml)

</details>



This document covers the test infrastructure, testing datasets, and validation procedures used in the GET model codebase. The testing system encompasses both traditional unit testing for code components and specialized validation workflows for model performance evaluation.

For information about development environment setup, see [Environment Setup](#8.1). For training and inference workflows, see [Training and Inference](#5).

## Test Infrastructure

The GET model repository uses `pytest` as the primary testing framework with comprehensive configuration for coverage reporting and test execution management.

### Pytest Configuration

The testing infrastructure is configured through `pyproject.toml` with specific settings for import handling and test discovery:

```mermaid
graph TB
    subgraph "Test Configuration"
        PT["pytest"]
        PC["pytest-cov"]
        PM["pytest-mock"]
        PA["pytest-asyncio"]
    end
    
    subgraph "Test Execution"
        TP["testpaths: ./tests"]
        IM["import-mode: importlib"]
        SM["strict-markers"]
        DM["doctest-modules"]
    end
    
    subgraph "Coverage Reporting"
        CD["coverage data_file"]
        CX["coverage XML output"]
        CS["coverage source tracking"]
    end
    
    PT --> TP
    PC --> CD
    PC --> CX
    PC --> CS
    
    TP --> IM
    TP --> SM
    TP --> DM
```

**Test Framework Components**

The testing dependencies are defined in the development requirements:

| Component | Purpose | Version Requirement |
|-----------|---------|-------------------|
| `pytest` | Core testing framework | `>=7.0.0` |
| `pytest-cov` | Coverage reporting | `>=4.0.0` |
| `pytest-mock` | Mocking utilities | `>=3.10.0` |
| `pytest-asyncio` | Async test support | `>=0.21.0` |

**Sources:** [pyproject.toml:46-50](), [pyproject.toml:106-117]()

### Coverage Configuration

The coverage system tracks code execution during tests with specific exclusions for test files and conditional code blocks:

```mermaid
flowchart LR
    subgraph "Coverage Tracking"
        CF["coverage run"]
        SP["source_pkgs: gcell"]
        OM["omit: tests/*"]
    end
    
    subgraph "Report Generation"
        CX["XML output"]
        CR["coverage report"]
        EA["exclude_also patterns"]
    end
    
    subgraph "Exclusions"
        MN["__main__ blocks"]
        TC["TYPE_CHECKING blocks"]
        NB["numba.njit decorators"]
    end
    
    CF --> SP
    CF --> OM
    SP --> CX
    OM --> CR
    CR --> EA
    EA --> MN
    EA --> TC
    EA --> NB
```

**Sources:** [pyproject.toml:119-135]()

## Testing Dataset Management

The repository maintains separate test datasets and excludes large data files from version control to manage repository size and test execution efficiency.

### Test Data Organization

```mermaid
graph TD
    subgraph "Excluded Test Data"
        TH["test/hail*"]
        TD["test/data"]
        TN["test/*.npy"]
        TR["test/*results*.csv"]
        TA["test/abc"]
    end
    
    subgraph "Benchmark Data"
        BT["benchmark/test.zarr"]
        BM["benchmark/"]
    end
    
    subgraph "Tutorial Test Data"
        TZ["tutorials/*.zarr"]
        TY["tutorials/*.yaml"] 
        TC["tutorials/*.csv"]
        TB["tutorials/*.bed"]
    end
    
    TH --> BT
    TD --> BT
    TN --> BT
    TR --> BT
    TA --> BT
    
    BT --> TZ
    BM --> TY
    TZ --> TC
    TY --> TB
```

**Test Data Categories**

The `.gitignore` configuration reveals several categories of test data:

| Data Type | Pattern | Purpose |
|-----------|---------|---------|
| Hail data | `test/hail*` | Genomics data processing tests |
| NumPy arrays | `test/*.npy` | Numerical computation test data |
| Results CSV | `test/*results*.csv` | Model output validation data |
| ABC data | `test/abc` | Activity-by-Contact test datasets |
| Benchmark data | `benchmark/test.zarr` | Performance testing datasets |

**Sources:** [.gitignore:21-25](), [.gitignore:33](), [.gitignore:52]()

## Model Validation Procedures

The testing system includes specialized validation procedures for model performance evaluation through task-specific testing frameworks.

### Task-Based Validation

The `BaseTask` and `MutationTask` classes provide structured validation workflows for model testing:

```mermaid
classDiagram
    class BaseTask {
        +cfg: BaseTaskConfig
        +gencode: Gencode
        +metadata: DataFrame
        +load_metadata()
        +predict()
        +plot()
    }
    
    class MutationTask {
        +mutations: DataFrame
        +wt_predictions: List
        +mut_predictions: List
        +load_mutation_file()
        +wt_dataloader(lm)
        +mut_dataloader(lm)
        +predict(lm)
    }
    
    class BaseTaskConfig {
        +model: str
        +metadata: str
    }
    
    class MutationTaskConfig {
        +mutation_file: str
    }
    
    BaseTask <|-- MutationTask
    BaseTask --> BaseTaskConfig
    MutationTask --> MutationTaskConfig
```

**Validation Workflow Components**

The mutation task validation follows a structured prediction comparison workflow:

1. **Wild-type Prediction**: Generate predictions for unmodified sequences
2. **Mutant Prediction**: Generate predictions for sequences with introduced mutations
3. **Comparison Analysis**: Evaluate prediction differences to validate model behavior

**Sources:** [get_model/task.py:29-41](), [get_model/task.py:46-89]()

### Inference Dataset Testing

The validation system uses specialized datasets for testing model inference capabilities:

```mermaid
flowchart TD
    subgraph "Test Data Loading"
        ID["InferenceDataset"]
        DC["dataset_config"]
        GC["gencode_obj"]
        MF["mutation_file"]
    end
    
    subgraph "DataLoader Configuration"
        DL["DataLoader"]
        BS["batch_size: 1"]
        CF["get_rev_collate_fn"]
    end
    
    subgraph "Prediction Pipeline"
        WT["wt_dataloader()"]
        MT["mut_dataloader()"]
        PR["predict()"]
    end
    
    ID --> DC
    ID --> GC
    ID --> MF
    
    DC --> DL
    GC --> DL
    MF --> DL
    
    DL --> BS
    DL --> CF
    
    BS --> WT
    CF --> MT
    WT --> PR
    MT --> PR
```

**Sources:** [get_model/task.py:55-69](), [get_model/task.py:71-86]()

## Test Execution Environment

The testing system integrates with the broader development workflow through configuration management and build system integration.

### Hatch Integration

The `pyproject.toml` configuration includes Hatch environment scripts for test execution:

```mermaid
graph LR
    subgraph "Hatch Scripts"
        TE["test = pytest {args:tests}"]
        TC["test-cov = pytest --cov {args:tests}"]
        DS["docs = sphinx-build"]
    end
    
    subgraph "Test Execution"
        PT["pytest runner"]
        AG["argument passing"]
        CV["coverage reporting"]
    end
    
    TE --> PT
    TC --> PT
    TC --> CV
    PT --> AG
```

**Filter Warnings Configuration**

The test configuration includes specific warning filters to manage test output:

| Warning Type | Action | Pattern |
|--------------|--------|---------|
| FutureWarning | Error | "The specified parameters" |
| UserWarning | Ignore | "FigureCanvasAgg is non-interactive" |

**Sources:** [pyproject.toml:95-98](), [pyproject.toml:114-117]()

### Package Testing Scope

The coverage configuration specifically targets the `gcell` package for source tracking, indicating integration testing between GET model components and the `gcell` dependency:

```mermaid
graph TB
    subgraph "Coverage Scope"
        SP["source_pkgs: gcell"]
        OM["omit: tests/*"]
        OP["output: test-data/coverage.xml"]
    end
    
    subgraph "Source Tracking"
        ST["source paths"]
        SP1["current directory"]
        SP2["site-packages"]
    end
    
    SP --> ST
    OM --> ST
    ST --> SP1
    ST --> SP2
```

**Sources:** [pyproject.toml:119-128]()
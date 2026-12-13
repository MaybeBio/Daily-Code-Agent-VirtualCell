# R-Python Bridge Architecture

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R)
- [CASSIA_R/inst/python/__pycache__/annotation_boost.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/annotation_boost.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/llm_utils.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/llm_utils.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/main_function_code.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/main_function_code.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/merging_annotation_code.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/merging_annotation_code.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc)

</details>



## Purpose and Scope

This document explains the technical architecture of the R-Python bridge that enables the CASSIA R package to execute Python-based cell type annotation logic. It covers the reticulate-based integration mechanism, environment management strategies, package initialization flow, and error handling patterns. For usage of specific R functions, see [R API Reference](#5.2). For Seurat-specific integration patterns, see [Seurat Integration](#5.2).

---

## Overview

The CASSIA R package provides a thin wrapper around the Python implementation, allowing R users to access the full annotation pipeline without leaving their R environment. The bridge is implemented using the `reticulate` package and bundles the complete Python codebase within the R package structure at `inst/python/CASSIA/`.

**Key Design Principles:**

1. **Zero-Copy Integration**: The Python code is bundled as-is, not transpiled or duplicated
2. **Automatic Environment Management**: Python dependencies are isolated in virtualenv or conda environments
3. **Graceful Degradation**: Package loads even if Python setup fails, with actionable error messages
4. **Platform Awareness**: Error messages and setup instructions adapt to Windows/macOS/Linux

---

## Package Structure and Python Code Location

```mermaid
graph TB
    subgraph "R Package Structure"
        R_annotator["R/annotator.R<br/>Main bridge logic"]
        R_functions["R/main.R, R/pipeline.R, etc.<br/>User-facing R functions"]
        DESCRIPTION["DESCRIPTION<br/>Package metadata"]
    end
    
    subgraph "Bundled Python Package"
        inst_python["inst/python/CASSIA/<br/>Complete Python codebase"]
        init_py["inst/python/CASSIA/__init__.py<br/>Exports all functions"]
        tools["inst/python/CASSIA/tools_function.py"]
        main_code["inst/python/CASSIA/main_function_code.py"]
        agents["inst/python/CASSIA/agents/*<br/>Agent implementations"]
        core["inst/python/CASSIA/core/*<br/>Utilities and settings"]
    end
    
    subgraph "Python Environment"
        venv["~/.virtualenvs/cassia_env<br/>OR<br/>conda envs/cassia_env"]
        deps["Installed packages:<br/>openai, pandas, numpy,<br/>anthropic, etc."]
    end
    
    R_annotator -->|"imports via<br/>reticulate"| inst_python
    R_functions -->|"call functions on"| py_cassia["py_cassia object<br/>(Python module)"]
    py_cassia -->|"references"| inst_python
    inst_python -->|"uses packages from"| venv
    venv -->|"contains"| deps
```

**Sources:** [CASSIA_R/R/annotator.R:1-1573]()

The Python code resides at `inst/python/CASSIA/` within the R package. When the package is installed, this directory is available via `system.file("python", package = "CASSIA")`. The `__init__.py` file exports all public functions, making them accessible as `py_cassia$function_name()` in R.

---

## Package Initialization Flow

```mermaid
stateDiagram-v2
    [*] --> library_CASSIA: User calls library(CASSIA)
    
    library_CASSIA --> onLoad: R triggers .onLoad()
    
    onLoad --> cran_check: Check if R CMD check
    cran_check --> skip_setup: YES
    cran_check --> python_check: NO
    
    skip_setup --> [*]: Package loads without Python
    
    python_check --> check_python_available: .check_python_available()
    
    check_python_available --> python_not_found: Python not in PATH
    check_python_available --> version_check: Python found
    
    python_not_found --> store_error: Store "python_not_found" status
    store_error --> onAttach
    
    version_check --> check_python_version: .check_python_version("3.8")
    check_python_version --> version_too_old: < 3.8
    check_python_version --> env_check: >= 3.8
    
    version_too_old --> store_version_error: Store "python_version" status
    store_version_error --> onAttach
    
    env_check --> check_env_exists: .check_env_exists(env_name)
    
    check_env_exists --> env_found: virtualenv or conda env exists
    check_env_exists --> check_managers: No env found
    
    check_managers --> manager_check: .check_env_managers_available()
    manager_check --> no_manager: Neither virtualenv nor conda
    manager_check --> setup_env: At least one available
    
    no_manager --> store_no_manager: Store "no_env_manager" status
    store_no_manager --> onAttach
    
    setup_env --> setup_cassia_env: Call setup_cassia_env()
    setup_cassia_env --> import_try: Environment created
    setup_env --> setup_failed: Setup error
    
    env_found --> use_env: reticulate::use_virtualenv()<br/>or use_condaenv()
    use_env --> import_try
    
    import_try --> import_python: reticulate::import_from_path("CASSIA", ...)
    import_python --> import_success: Success
    import_python --> import_error: Error
    
    import_success --> store_success: .cassia_load_status$success = TRUE
    store_success --> onAttach
    
    import_error --> retry_setup: Try setup_cassia_env() again
    retry_setup --> import_retry: Attempt import again
    import_retry --> retry_success: Success
    import_retry --> retry_failed: Failed
    
    retry_success --> store_success
    retry_failed --> store_setup_failed: Store "setup_failed" status
    store_setup_failed --> onAttach
    
    setup_failed --> store_setup_failed
    
    onAttach --> display_message: Display startup message based on status
    display_message --> [*]: Package ready
```

**Sources:** [CASSIA_R/R/annotator.R:387-529]()

The `.onLoad()` function performs a multi-stage initialization:

1. **CRAN Check Detection** [annotator.R:397-399](): Skips Python setup during R CMD check to comply with CRAN policies
2. **Python Availability** [annotator.R:406-411](): Verifies Python is installed and in PATH
3. **Version Validation** [annotator.R:414-418](): Ensures Python >= 3.8
4. **Environment Discovery** [annotator.R:432-459](): Checks for existing virtualenv or conda environments
5. **Environment Creation** [annotator.R:444-445](): Creates new environment if none exists
6. **Python Import** [annotator.R:465](): Imports the CASSIA Python package via reticulate

The `.onAttach()` function [annotator.R:492-529]() then displays appropriate messages based on the initialization status stored in `.cassia_load_status`.

---

## Environment Setup Strategy

```mermaid
graph TB
    start["setup_cassia_env() called"]
    
    start --> get_name[".get_env_name()<br/>Determine environment name"]
    get_name --> detect_version[".detect_python_version()<br/>Auto-detect or use specified"]
    
    detect_version --> method_check{"method parameter"}
    
    method_check -->|"auto"| check_existing["Check if env exists"]
    method_check -->|"virtualenv"| try_virtualenv
    method_check -->|"conda"| try_conda
    
    check_existing --> exists_virtual{"Exists in<br/>virtualenv?"}
    check_existing --> exists_conda{"Exists in<br/>conda?"}
    
    exists_virtual -->|YES| use_virtual[".try_virtualenv_setup()"]
    exists_conda -->|YES| use_conda[".try_conda_setup()"]
    exists_virtual -->|NO| create_new
    exists_conda -->|NO| create_new
    
    create_new["Try to create new env"] --> try_virtualenv[".try_virtualenv_setup()"]
    
    try_virtualenv --> virtual_success{"Success?"}
    virtual_success -->|YES| set_options_virtual["Set options:<br/>CASSIA.env_name<br/>CASSIA.env_method"]
    virtual_success -->|NO| fallback_conda["Fallback to conda"]
    
    fallback_conda --> try_conda[".try_conda_setup()"]
    
    try_conda --> conda_success{"Success?"}
    conda_success -->|YES| set_options_conda["Set options:<br/>CASSIA.env_name<br/>CASSIA.env_method<br/>CASSIA.conda_env"]
    conda_success -->|NO| failure["Stop with error"]
    
    use_virtual --> set_options_virtual
    use_conda --> set_options_conda
    
    set_options_virtual --> done["Environment ready"]
    set_options_conda --> done
    
    failure --> done
```

**Sources:** [CASSIA_R/R/annotator.R:990-1057](), [annotator.R:899-927](), [annotator.R:930-957]()

The `setup_cassia_env()` function implements a flexible environment management strategy:

**Auto Mode (default):**
1. Checks for existing virtualenv with the specified name
2. If not found, checks for conda environment
3. If neither exists, attempts to create virtualenv first (preferred)
4. Falls back to conda if virtualenv creation fails

**Manual Mode:**
- `method = "virtualenv"`: Forces virtualenv creation/use
- `method = "conda"`: Forces conda environment creation/use

**Helper Functions:**
- `.try_virtualenv_setup()` [annotator.R:899-927](): Creates/activates virtualenv, installs packages
- `.try_conda_setup()` [annotator.R:930-957](): Creates/activates conda env, installs packages
- `.check_env_exists()` [annotator.R:974-988](): Queries both virtualenv and conda for existing environments

Environment information is stored in R options:
- `CASSIA.env_name`: Environment name
- `CASSIA.env_method`: Either "virtualenv" or "conda"
- `CASSIA.conda_env`: (Legacy) Conda environment name

---

## Python Function Invocation

```mermaid
sequenceDiagram
    participant User as R User Session
    participant RFunc as R Function<br/>(e.g., runCASSIA_batch)
    participant Guard as .require_python()
    participant PyObj as py_cassia object
    participant PyCode as Python Code<br/>(inst/python/CASSIA/*)
    participant LLM as LLM APIs
    
    User->>RFunc: runCASSIA_batch(marker, ...)
    RFunc->>Guard: .require_python("runCASSIA_batch")
    
    alt py_cassia is NULL
        Guard->>Guard: Check Python availability
        Guard->>Guard: Generate detailed error message
        Guard-->>User: Stop with actionable error
    else py_cassia is loaded
        Guard-->>RFunc: Python ready
    end
    
    RFunc->>RFunc: Validate R-side parameters
    RFunc->>RFunc: Convert data.frame to format<br/>Python expects
    
    RFunc->>PyObj: py_cassia$runCASSIA_batch(<br/>  marker=py_marker,<br/>  model="gpt-4o",<br/>  ...)<br/>
    
    Note over PyObj,PyCode: reticulate converts<br/>R objects to Python
    
    PyObj->>PyCode: Call tools_function.py:<br/>runCASSIA_batch(...)
    
    PyCode->>PyCode: Process markers
    PyCode->>PyCode: Create parallel executor
    
    loop For each cluster
        PyCode->>PyCode: Call runCASSIA()
        PyCode->>LLM: API request (annotation)
        LLM-->>PyCode: Response
        PyCode->>PyCode: Validation loop
        PyCode->>LLM: API request (validation)
        LLM-->>PyCode: Response
    end
    
    PyCode->>PyCode: Generate reports (CSV, HTML)
    PyCode-->>PyObj: Return results dict
    
    Note over PyObj,RFunc: reticulate converts<br/>Python objects to R
    
    PyObj-->>RFunc: results (R list)
    RFunc->>RFunc: Optional: add_cassia_to_seurat()
    RFunc-->>User: Return results
```

**Sources:** [CASSIA_R/R/annotator.R:786-896](), [CASSIA_R/inst/python/tools_function.py:1-1573]()

When an R function calls into Python:

1. **Guard Check** [annotator.R:787-896](): `.require_python()` verifies `py_cassia` is not NULL
2. **Parameter Conversion**: R data structures are automatically converted by reticulate:
   - `data.frame` → `pandas.DataFrame`
   - `list` → `dict`
   - `character` → `str`
3. **Python Execution**: Function executes in the Python environment
4. **Result Conversion**: Python return values convert back to R:
   - `dict` → `list`
   - `pandas.DataFrame` → `data.frame`
   - `str` → `character`

The `py_cassia` object provides access to all functions exported in `inst/python/CASSIA/__init__.py`.

---

## Error Handling and User Feedback

The R package implements a sophisticated error handling system with platform-specific guidance:

```mermaid
graph TB
    error_detect["Error Detected"]
    
    error_detect --> error_type{Error Type}
    
    error_type -->|python_not_found| show_not_found[".show_python_not_found_message()"]
    error_type -->|python_version| show_version[".show_python_version_message()"]
    error_type -->|no_env_manager| show_no_manager[".show_no_env_manager_message()"]
    error_type -->|setup_failed| show_failed[".show_setup_failed_message()"]
    
    show_not_found --> platform_check{Platform?}
    show_version --> platform_check
    show_no_manager --> platform_check
    show_failed --> platform_check
    
    platform_check -->|Windows| windows_instructions["- Download Python installer<br/>- CHECK 'Add to PATH'<br/>- pip install virtualenv<br/>- Run as Administrator if needed"]
    platform_check -->|macOS| mac_instructions["- brew install python@3.10<br/>- pip3 install virtualenv<br/>- OR download from python.org"]
    platform_check -->|Linux| linux_instructions["- apt install python3 python3-venv<br/>- OR yum install python3<br/>- pip3 install virtualenv"]
    
    windows_instructions --> display_message["Display formatted message"]
    mac_instructions --> display_message
    linux_instructions --> display_message
    
    display_message --> next_steps["Provide specific next steps:<br/>- Restart R/RStudio<br/>- library(CASSIA)<br/>- setup_cassia_env()"]
```

**Sources:** [CASSIA_R/R/annotator.R:161-366](), [annotator.R:531-779]()

### Error Message System

The package uses template-based error messages with platform detection:

**Error Templates** [annotator.R:162-314](): Defined in `.error_messages` list:
- `python_not_found`: Python not in PATH
- `python_version`: Python < 3.8
- `no_env_manager`: Neither virtualenv nor conda available
- `env_setup_failed`: Environment creation failed
- `package_install_failed`: Dependency installation failed

**Platform Detection** [annotator.R:12-20](): `.get_platform_info()` returns:
- `os`: "windows" or "unix"
- `is_windows`, `is_mac`, `is_linux`: Boolean flags
- `system`: System name from `Sys.info()`

**Message Display** [annotator.R:317-366](): `.show_setup_error()` formats messages with:
- Problem description
- Why it matters
- Platform-specific fix instructions
- Bordered formatting for visibility

### Runtime Error Guard

The `.require_python()` function [annotator.R:786-896]() is called at the start of every user-facing R function:

```r
.require_python <- function(func_name = NULL) {
  if (is.null(py_cassia)) {
    # Determine specific issue
    py_check <- .check_python_available()
    # Build actionable error message
    # Display with platform-specific instructions
    stop(paste(lines, collapse = "\n"), call. = FALSE)
  }
  invisible(TRUE)
}
```

This ensures users get immediate, actionable feedback rather than cryptic reticulate errors.

---

## Diagnostic Functions

```mermaid
graph LR
    subgraph "Python Detection"
        check_available[".check_python_available()"]
        check_version[".check_python_version()"]
        detect_version[".detect_python_version()"]
    end
    
    subgraph "Environment Detection"
        check_env_exists[".check_env_exists()"]
        check_managers[".check_env_managers_available()"]
    end
    
    subgraph "Platform Info"
        get_platform[".get_platform_info()"]
    end
    
    check_available --> try_discover["Try py_discover_config()"]
    check_available --> try_which["Try Sys.which('python')"]
    check_available --> try_python3["Try Sys.which('python3')"]
    
    check_version --> check_available
    check_version --> compare["Compare major.minor >= 3.8"]
    
    detect_version --> check_available
    detect_version --> find_highest["Find highest available version"]
    
    check_env_exists --> list_virtualenv["reticulate::virtualenv_list()"]
    check_env_exists --> list_conda["reticulate::conda_list()"]
    
    check_managers --> try_virtualenv_check["Try virtualenv operations"]
    check_managers --> try_conda_check["Try conda_binary()"]
    
    get_platform --> platform_os[".Platform$OS.type"]
    get_platform --> sysinfo["Sys.info()['sysname']"]
```

**Sources:** [CASSIA_R/R/annotator.R:22-159]()

The R package includes several diagnostic functions used during initialization:

### `.check_python_available()` [annotator.R:23-68]()

Attempts multiple methods to locate Python:
1. `reticulate::py_discover_config()` (non-initializing discovery)
2. `Sys.which("python")` with version parsing
3. `Sys.which("python3")` with version parsing

Returns list with `available`, `path`, `version`, and optional `error` fields.

### `.check_python_version()` [annotator.R:71-91]()

Validates Python version meets minimum requirement (3.8):
- Calls `.check_python_available()` first
- Parses version string to numeric major.minor
- Compares against required version

### `.detect_python_version()` [annotator.R:94-140]()

Intelligently selects Python version for environment creation:
- Honors user-specified version if provided
- Discovers all available Python versions
- Selects highest available version >= 3.8
- Falls back to "3.8" if none found

### `.check_env_managers_available()` [annotator.R:143-159]()

Tests if environment managers are functional:
- `virtualenv`: Attempts to list virtualenvs
- `conda`: Checks if `conda_binary()` returns valid path

Returns boolean flags indicating availability.

---

## Python Package Import Mechanism

The actual Python import happens at a single point:

```r
# File: CASSIA_R/R/annotator.R:465
py_cassia <<- reticulate::import_from_path(
  "CASSIA", 
  path = system.file("python", package = "CASSIA")
)
```

**Key aspects:**

1. **import_from_path**: Uses reticulate's path-based import (not sys.path modification)
2. **system.file()**: Resolves to installed package location (e.g., `/usr/local/lib/R/site-library/CASSIA/python`)
3. **Package-level assignment**: `<<-` assigns to package namespace, making `py_cassia` available to all R functions
4. **Lazy module**: Python code is not executed until functions are called

The `py_cassia` object has class `python.builtin.module` and provides attribute-based access to all functions:
- `py_cassia$runCASSIA(...)`
- `py_cassia$runCASSIA_batch(...)`
- `py_cassia$runCASSIA_pipeline(...)`
- etc.

**Sources:** [CASSIA_R/R/annotator.R:465](), [annotator.R:1-6]()

---

## Function Mapping Table

| R Function | Python Function | Source File | Purpose |
|------------|-----------------|-------------|---------|
| `runCASSIA()` | `runCASSIA()` | [tools_function.py:67-186]() | Single cluster annotation |
| `runCASSIA_batch()` | `runCASSIA_batch()` | [tools_function.py:188-447]() | Batch processing |
| `runCASSIA_pipeline()` | `runCASSIA_pipeline()` | (imported separately) | Full pipeline with scoring/boost |
| `runCASSIA_score_batch()` | `runCASSIA_score_batch()` | (imported separately) | Quality scoring |
| `merge_annotations()` | `merge_annotations()` | [merging_annotation_code.py]() | Hierarchical merging |
| `setLLMApiKey()` | `set_api_key()` | [tools_function.py:41-65]() | API key management |
| `setup_cassia_env()` | N/A | [annotator.R:990-1057]() | R-only environment setup |
| `.require_python()` | N/A | [annotator.R:786-896]() | R-only guard function |

**Sources:** [CASSIA_R/R/annotator.R:1-1573](), [CASSIA_R/inst/python/tools_function.py:1-1573]()

The R functions are thin wrappers that:
1. Call `.require_python()` to ensure Python is ready
2. Perform R-side data conversions if needed
3. Call the corresponding Python function via `py_cassia$function_name()`
4. Return results (automatically converted by reticulate)

---

## Dependency Management

The Python dependencies are specified in two places:

1. **R Package Setup** [annotator.R:1005]():
```r
pip_packages = c("openai", "pandas", "numpy", "requests", 
                 "anthropic", "matplotlib", "seaborn", "mygene")
```

2. **Python Package Imports** [tools_function.py:1-60]():
```python
import pandas as pd
import json, re, csv, os, sys
import openai
import anthropic
import requests
import numpy as np
import matplotlib, seaborn
```

When `setup_cassia_env()` is called:
- **Virtualenv**: Uses `reticulate::virtualenv_install(envname, packages)`
- **Conda**: Uses `reticulate::py_install(packages, pip = TRUE)`

Both methods install packages via pip within the isolated environment.

**Sources:** [CASSIA_R/R/annotator.R:1000-1007](), [CASSIA_R/inst/python/tools_function.py:1-25]()

---

## CRAN Compliance

The package implements several strategies to comply with CRAN policies:

### Skip Setup During Check [annotator.R:397-400]()

```r
if (.is_cran_check()) {
  .cassia_load_status$message <- "cran_check"
  return(invisible(NULL))
}
```

The `.is_cran_check()` function [annotator.R:376-385]() detects R CMD check environment by checking:
- `Sys.getenv("NOT_CRAN")` != "true"
- `Sys.getenv("_R_CHECK_PACKAGE_NAME_")` is set
- `Sys.getenv("R_TESTS")` is set
- `Sys.getenv("R_CMD")` == "true"

### No Fatal Errors on Load

Even if Python setup fails, the package loads successfully. Errors are stored in `.cassia_load_status` and displayed as messages (not errors) in `.onAttach()`. Actual function calls will fail with informative error messages via `.require_python()`.

### No Network Access During Check

Environment setup (which requires internet to download packages) is skipped during R CMD check. Users must call `setup_cassia_env()` manually after installation.

**Sources:** [CASSIA_R/R/annotator.R:376-400](), [annotator.R:492-529]()

---

## Cross-Platform Considerations

### File Path Handling

The package uses `system.file("python", package = "CASSIA")` which automatically handles Windows vs Unix path separators. No manual path manipulation is needed.

### Python Executable Names

The diagnostic functions check multiple Python executable names:
- Windows: `python.exe`
- Unix: `python`, `python3`

### Environment Locations

- **Virtualenv**: Typically `~/.virtualenvs/cassia_env` (cross-platform)
- **Conda**: Managed by conda (varies by installation)

### Recommended Approach by Platform

| Platform | Recommended Method | Rationale |
|----------|-------------------|-----------|
| Windows | Virtualenv | More reliable on Windows, no conda needed |
| macOS | Virtualenv | Works well with Homebrew Python |
| Linux | Either | Both work equally well |
| HPC | Conda | Often pre-installed on compute clusters |

**Sources:** [CASSIA_R/R/annotator.R:12-20](), [annotator.R:899-957]()

---
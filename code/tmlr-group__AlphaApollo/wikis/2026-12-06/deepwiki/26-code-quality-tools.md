# Code Quality Tools

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.pre-commit-config.yaml](.pre-commit-config.yaml)

</details>



## Purpose and Scope

This document describes the code quality tools configured for the AlphaApollo codebase, specifically the pre-commit hooks that enforce consistent code formatting and linting standards. These tools run automatically during development to maintain code quality across the project.

For information about the broader development environment setup including gitignore patterns and artifact management, see [Development Environment](#8.1). For documentation build configuration, see [Documentation Build](#8.3).

## Overview

AlphaApollo uses automated code quality enforcement through pre-commit hooks. The system is built around a single, modern tool: **Ruff**, which provides both linting and formatting capabilities. This configuration ensures all code contributions meet consistent quality standards before being committed to the repository.

**Sources:** [.pre-commit-config.yaml:1-9]()

## Pre-commit Hook Configuration

The code quality system is configured through the `.pre-commit-config.yaml` file located at the repository root. This configuration file defines which hooks run automatically when developers attempt to commit code changes.

### Hook Architecture

```mermaid
graph TB
    DEV["Developer commits code"]
    PRECOMMIT["Pre-commit framework"]
    RUFF_REPO["Ruff repository<br/>astral-sh/ruff-pre-commit<br/>v0.11.4"]
    
    subgraph "Ruff Hooks"
        RUFF_LINT["ruff hook<br/>Linting"]
        RUFF_FMT["ruff-format hook<br/>Formatting"]
    end
    
    subgraph "Ruff Lint Configuration"
        LINT_ARGS["Arguments:<br/>--fix<br/>--show-fixes<br/>--output-format=full"]
        LINT_EXCLUDE["Exclusions:<br/>*.ipynb files"]
    end
    
    COMMIT_SUCCESS["Commit succeeds"]
    COMMIT_FAIL["Commit blocked<br/>Code modified<br/>Review changes"]
    
    DEV --> PRECOMMIT
    PRECOMMIT --> RUFF_REPO
    RUFF_REPO --> RUFF_LINT
    RUFF_REPO --> RUFF_FMT
    
    RUFF_LINT --> LINT_ARGS
    RUFF_LINT --> LINT_EXCLUDE
    
    RUFF_LINT --> |"Issues found"| COMMIT_FAIL
    RUFF_LINT --> |"No issues"| RUFF_FMT
    RUFF_FMT --> |"Formatting changes"| COMMIT_FAIL
    RUFF_FMT --> |"Already formatted"| COMMIT_SUCCESS
    
    COMMIT_FAIL -.-> |"Developer reviews<br/>and commits again"| DEV
```

**Sources:** [.pre-commit-config.yaml:1-9]()

### Repository Configuration

The pre-commit system references the official Ruff repository:

| Configuration Item | Value |
|-------------------|-------|
| Repository URL | `https://github.com/astral-sh/ruff-pre-commit` |
| Version (rev) | `v0.11.4` |
| Hooks Defined | `ruff`, `ruff-format` |

**Sources:** [.pre-commit-config.yaml:2-3]()

## Ruff Linter

The first hook in the pre-commit configuration runs the Ruff linter, which performs static analysis to detect code quality issues, style violations, and potential bugs.

### Linter Configuration

```mermaid
graph LR
    subgraph "Ruff Linter Hook"
        HOOK_ID["id: ruff"]
    end
    
    subgraph "Command-line Arguments"
        FIX["--fix<br/>Auto-fix issues<br/>when possible"]
        SHOW["--show-fixes<br/>Display what<br/>was fixed"]
        FORMAT["--output-format=full<br/>Detailed output"]
    end
    
    subgraph "File Filtering"
        EXCLUDE["exclude: ^.*\\.ipynb$<br/>Skip Jupyter notebooks"]
    end
    
    subgraph "Processed Files"
        PY_FILES["Python files<br/>(.py)"]
        OTHER_FILES["Other text files"]
    end
    
    HOOK_ID --> FIX
    HOOK_ID --> SHOW
    HOOK_ID --> FORMAT
    HOOK_ID --> EXCLUDE
    
    EXCLUDE --> |"Process"| PY_FILES
    EXCLUDE --> |"Process"| OTHER_FILES
    EXCLUDE -.-> |"Skip"| IPYNB["Jupyter notebooks<br/>(.ipynb)"]
```

**Sources:** [.pre-commit-config.yaml:5-7]()

### Linter Arguments

The `ruff` hook is configured with three command-line arguments:

| Argument | Purpose |
|----------|---------|
| `--fix` | Automatically fixes violations when possible, modifying files in place |
| `--show-fixes` | Displays a list of all fixes that were applied to help developers understand what changed |
| `--output-format=full` | Produces detailed output including file paths, line numbers, rule codes, and violation descriptions |

These arguments ensure that:
1. Common issues are automatically corrected
2. Developers can see what was changed and why
3. Detailed diagnostics are available when issues cannot be auto-fixed

**Sources:** [.pre-commit-config.yaml:6]()

### File Exclusions

The linter excludes Jupyter notebook files (`.ipynb`) from checking using the regular expression pattern `^.*\.(ipynb)$`. This exclusion is necessary because:
- Jupyter notebooks have a JSON-based format that isn't standard Python
- Notebook cells may contain exploratory code that doesn't meet production standards
- Ruff's Python parsing may not handle notebook-specific constructs correctly

Python files (`.py`) and other text files in the repository are processed normally.

**Sources:** [.pre-commit-config.yaml:7]()

## Ruff Formatter

The second hook runs Ruff's code formatter, which enforces consistent code style by automatically reformatting Python files.

### Formatter Behavior

```mermaid
graph TD
    FILES["Python source files"]
    FORMATTER["ruff-format hook"]
    
    subgraph "Format Checks"
        CHECK_INDENT["Indentation<br/>(4 spaces)"]
        CHECK_QUOTES["Quote style"]
        CHECK_LINES["Line length"]
        CHECK_IMPORTS["Import ordering"]
        CHECK_SPACING["Whitespace"]
    end
    
    subgraph "Output"
        UNCHANGED["File already formatted<br/>No changes"]
        MODIFIED["File reformatted<br/>Changes made"]
    end
    
    FILES --> FORMATTER
    
    FORMATTER --> CHECK_INDENT
    FORMATTER --> CHECK_QUOTES
    FORMATTER --> CHECK_LINES
    FORMATTER --> CHECK_IMPORTS
    FORMATTER --> CHECK_SPACING
    
    CHECK_INDENT --> UNCHANGED
    CHECK_INDENT --> MODIFIED
    CHECK_QUOTES --> UNCHANGED
    CHECK_QUOTES --> MODIFIED
    CHECK_LINES --> UNCHANGED
    CHECK_LINES --> MODIFIED
    CHECK_IMPORTS --> UNCHANGED
    CHECK_IMPORTS --> MODIFIED
    CHECK_SPACING --> UNCHANGED
    CHECK_SPACING --> MODIFIED
```

**Sources:** [.pre-commit-config.yaml:8]()

### Formatter Configuration

The `ruff-format` hook runs without additional arguments, using Ruff's default formatting rules. Unlike the linter, the formatter:
- Has no explicit exclusions (inherits from the repository-level configuration if any)
- Does not take command-line arguments in this configuration
- Always reformats files to match Ruff's opinionated style

The formatter ensures consistent:
- Indentation (typically 4 spaces for Python)
- Quote style (single vs. double quotes)
- Line length limits
- Import statement ordering
- Whitespace around operators and after commas

**Sources:** [.pre-commit-config.yaml:8]()

## Development Workflow Integration

The pre-commit hooks integrate into the standard Git workflow:

### Commit Process

| Stage | Action | Result |
|-------|--------|--------|
| **1. Developer commits** | `git commit` | Triggers pre-commit hooks |
| **2. Ruff linter runs** | Checks code quality | Fixes auto-fixable issues |
| **3. Ruff formatter runs** | Checks code style | Reformats files if needed |
| **4a. All checks pass** | Commit proceeds | Code is committed to Git |
| **4b. Changes made** | Commit blocked | Developer reviews auto-fixes |
| **5. Developer re-commits** | `git add` + `git commit` | Process repeats |

### Installation

To enable these hooks, developers must install the pre-commit framework and set up the hooks:

```bash
# Install pre-commit (if not already installed)
pip install pre-commit

# Install the git hooks
pre-commit install

# Optionally, run on all files
pre-commit run --all-files
```

After installation, the hooks run automatically on every `git commit` command, checking only the files being committed.

**Sources:** [.pre-commit-config.yaml:1-9]()

## Summary

The AlphaApollo code quality system provides:

1. **Automated enforcement** through Git pre-commit hooks
2. **Single-tool approach** using Ruff for both linting and formatting
3. **Auto-fixing** of common issues to reduce developer burden
4. **Transparent changes** via `--show-fixes` flag
5. **Selective exclusions** for Jupyter notebooks where appropriate

This configuration ensures that all Python code in the repository maintains consistent style and passes quality checks before being committed.

**Sources:** [.pre-commit-config.yaml:1-9]()

---
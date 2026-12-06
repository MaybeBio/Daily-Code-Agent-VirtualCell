# Development and Testing

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.github/workflows/tests.yml](.github/workflows/tests.yml)
- [python/.pre-commit-config.yaml](python/.pre-commit-config.yaml)
- [python/ruff.toml](python/ruff.toml)

</details>



This document describes the development workflow, testing framework, and continuous integration setup for mLLMCelltype. It covers both the Python and R implementations, focusing on how developers can contribute to and maintain the codebase. For specific contribution guidelines and issue templates, see [Contribution Guidelines](#6.2).

## Development Workflow

The mLLMCelltype project follows a structured development workflow with automated quality checks and testing to ensure code reliability.

### Development Process Overview

```mermaid
flowchart TD
    subgraph "Development Process"
        Dev["Developer"] -->|"Makes code changes"| LocalTest["Run local tests"]
        LocalTest --> PreCommit["Pre-commit hooks"]
        PreCommit --> PR["Create pull request"]
        PR -->|"Triggers"| CI["GitHub Actions CI"]
        CI -->|"Tests pass"| Review["Code review"]
        Review -->|"Approved"| Merge["Merge to main"]
    end
    
    subgraph "Pre-commit Checks"
        RuffCheck["ruff check"]
        RuffFormat["ruff format"]
    end
    
    PreCommit --> RuffCheck
    PreCommit --> RuffFormat
```

Sources:
- [python/.pre-commit-config.yaml:1-9]()

### Code Quality Tools

The project uses several code quality tools to maintain consistent code style and quality:

1. **Ruff**: A fast Python linter and formatter that checks for code quality issues
   - Configured in `ruff.toml` to enforce style standards
   - Handles import sorting, code formatting, and linting
2. **Pre-commit hooks**: Automatically run before each commit to catch issues early
   - Configured to run Ruff checks and formatting

```mermaid
flowchart TD
    subgraph "Code Quality Configuration"
        PreCommit["Pre-commit"] -->|"Configured in"| PreCommitConfig[".pre-commit-config.yaml"]
        Ruff["Ruff"] -->|"Configured in"| RuffConfig["ruff.toml"]
        
        PreCommitConfig -->|"Runs"| RuffLint["ruff check"]
        PreCommitConfig -->|"Runs"| RuffForm["ruff format"]
        
        RuffConfig -->|"Defines"| Rules["Lint rules: E, F, B, I"]
        RuffConfig -->|"Defines"| Ignores["Ignored rules: E501, E203"]
        RuffConfig -->|"Sets"| LineLength["Line length: 100"]
    end
```

Sources:
- [python/.pre-commit-config.yaml:1-9]()
- [python/ruff.toml:1-38]()

## Testing Framework

mLLMCelltype implements comprehensive testing to ensure code reliability across multiple platforms and Python versions.

### Testing Architecture

```mermaid
flowchart TD
    subgraph "Testing Infrastructure"
        PyTest["pytest"] -->|"Runs"| UnitTests["Unit tests"]
        PyTest -->|"Runs"| IntegrationTests["Integration tests"]
        PyTest -->|"Uses"| CoverageReporting["pytest-cov"]
        CoverageReporting -->|"Generates"| CoverageXML["coverage.xml"]
        CoverageXML -->|"Uploaded to"| Codecov["Codecov"]
    end
    
    subgraph "Test Types"
        UnitTests -->|"Test"| Components["Individual components"]
        IntegrationTests -->|"Test"| Flows["End-to-end workflows"]
        MockTests["Mock tests"] -->|"Simulate"| APIs["External LLM APIs"]
    end
```

Sources:
- [.github/workflows/tests.yml:36-48]()

### Python Testing

The Python implementation uses pytest for testing:

- Tests are located in the `python/tests/` directory
- Coverage reporting is configured to track which parts of the code are exercised by tests
- Mock tests are used to test code that interacts with external LLM APIs without making actual API calls

### R Testing

While not explicitly shown in the provided files, the R implementation likely follows standard R package testing practices:

- Using the `testthat` framework for unit testing
- Using `covr` for code coverage analysis
- Tests located in the `tests/testthat/` directory following R package conventions

## Continuous Integration

The project uses GitHub Actions for continuous integration, ensuring that all code changes are automatically tested across multiple environments.

### CI/CD Pipeline

```mermaid
flowchart TD
    PR["Pull Request"] -->|"Triggers"| TestsYML["tests.yml workflow"]
    
    subgraph "Test Job Matrix"
        TestsYML -->|"Runs on"| OSMatrix["OS Matrix"]
        OSMatrix --> Ubuntu["ubuntu-latest"]
        OSMatrix --> MacOS["macos-latest"]
        
        TestsYML -->|"Tests with"| PythonMatrix["Python Versions"]
        PythonMatrix --> Py39["Python 3.9"]
        PythonMatrix --> Py310["Python 3.10"]
        PythonMatrix --> Py311["Python 3.11"]
    end
    
    subgraph "Test Process"
        Checkout["actions/checkout@v3"]
        Setup["actions/setup-python@v4"]
        InstallDeps["Install dependencies"]
        RunTests["pytest --cov=mllmcelltype"]
        UploadCov["Upload coverage to Codecov"]
    end
    
    TestsYML -->|"Steps"| Checkout --> Setup --> InstallDeps --> RunTests --> UploadCov
    
    subgraph "Lint Job"
        LintCheck["ruff check --select=E,F,B,I"]
        FormatCheck["ruff format --check"]
    end
    
    TestsYML -->|"Also runs"| LintCheck
    TestsYML -->|"Also runs"| FormatCheck
```

Sources:
- [.github/workflows/tests.yml:1-81]()

### CI Configuration Details

The CI pipeline is configured in `.github/workflows/tests.yml` with the following key features:

1. **Test Matrix**: Tests run on multiple combinations of:
   - Operating systems: Ubuntu and macOS
   - Python versions: 3.9, 3.10, and 3.11

2. **Environment Variables**: The workflow uses GitHub Secrets to securely provide API keys for various LLM providers:
   - OpenAI, Anthropic, Google, DeepSeek, Qwen, Stepfun, Zhipu, and Minimax

3. **Test Execution**: For each environment combination, the workflow:
   - Sets up the appropriate Python version
   - Installs dependencies
   - Runs pytest with coverage reporting
   - Uploads coverage data to Codecov

4. **Linting**: A separate job runs linting checks:
   - Uses Ruff to check for code quality issues
   - Checks that code formatting meets standards

Sources:
- [.github/workflows/tests.yml:11-54]()
- [.github/workflows/tests.yml:56-81]()

## Best Practices for Contributors

When contributing to mLLMCelltype, developers should follow these practices:

1. **Run pre-commit hooks**: Set up pre-commit hooks locally to catch issues before pushing code
   ```bash
   pip install pre-commit
   pre-commit install
   ```

2. **Write tests**: Add tests for new features or bug fixes to maintain code quality

3. **Maintain compatibility**: Ensure code works across all supported Python versions (3.9+)

4. **Follow code style**: Adhere to the project's code style enforced by Ruff

5. **Test locally**: Run tests locally before submitting a pull request:
   ```bash
   cd python
   pytest
   ```

These practices help maintain a high standard of code quality and make the review process smoother.

Sources:
- [python/.pre-commit-config.yaml:1-9]()
- [.github/workflows/tests.yml:1-81]()

---
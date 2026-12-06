# Testing Framework

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.github/workflows/tests.yml](.github/workflows/tests.yml)
- [python/.pre-commit-config.yaml](python/.pre-commit-config.yaml)
- [python/ruff.toml](python/ruff.toml)
- [python/tests/conftest.py](python/tests/conftest.py)
- [python/tests/test_annotate.py](python/tests/test_annotate.py)
- [python/tests/test_consensus.py](python/tests/test_consensus.py)
- [python/tests/test_core.py](python/tests/test_core.py)
- [python/tests/test_direct.py](python/tests/test_direct.py)
- [python/tests/test_prompts.py](python/tests/test_prompts.py)

</details>



This page documents the testing infrastructure and approaches for both Python and R implementations of mLLMCelltype. The testing framework is designed to ensure functionality, reliability, and maintainability of the codebase through automated unit tests, continuous integration, and code quality tools.

## Overview of Testing Architecture

The mLLMCelltype project employs a comprehensive testing architecture that integrates various testing components and automation tools. The system uses pytest for Python testing, with an emphasis on unit testing the core functionality without requiring actual LLM API calls.

```mermaid
graph TD
    subgraph "CI Environment"
        GHActions["GitHub Actions Workflow"]
        PyTest["pytest Runner"]
        Coverage["Coverage Reporting"]
        Lint["Ruff Linting/Formatting"]
    end
    
    subgraph "Test Organization"
        TestPrompts["test_prompts.py"]
        TestConsensus["test_consensus.py"]
        TestAnnotate["test_annotate.py"]
        TestCore["test_core.py"]
        TestDirect["test_direct.py"]
    end
    
    subgraph "Test Support"
        Conftest["conftest.py"]
        Fixtures["Test Fixtures"]
        Mocks["API Mocks"]
    end
    
    GHActions --> PyTest
    GHActions --> Lint
    PyTest --> TestPrompts
    PyTest --> TestConsensus
    PyTest --> TestAnnotate
    PyTest --> TestCore
    PyTest --> TestDirect
    PyTest --> Coverage
    Conftest --> Fixtures
    Conftest --> Mocks
    Fixtures --> TestModules["All Test Modules"]
    Mocks --> TestAnnotate
    Mocks --> TestConsensus
```

Sources: [.github/workflows/tests.yml:10-54](), [python/tests/conftest.py:1-73]()

## Continuous Integration Setup

Automated testing is implemented through GitHub Actions, which ensures that all tests pass across different operating systems and Python versions before code can be merged.

```mermaid
flowchart TD
    subgraph "GitHub Actions Workflow"
        Push["Push to Repository"] --> |Triggers| Workflow["tests.yml Workflow"]
        Workflow --> TestJob["test Job"]
        Workflow --> LintJob["lint Job"]
        
        subgraph "test Job Matrix"
            TestJob --> OSMatrix["Operating Systems:<br>ubuntu-latest<br>macos-latest"]
            TestJob --> PyMatrix["Python Versions:<br>3.9, 3.10, 3.11"]
        end
        
        OSMatrix --> Setup["Set Up Environment"]
        PyMatrix --> Setup
        Setup --> InstallDeps["Install Dependencies"]
        InstallDeps --> RunTests["Run pytest with Coverage"]
        RunTests --> UploadCoverage["Upload Coverage to Codecov"]
        
        LintJob --> SetupLint["Set Up Python"]
        SetupLint --> InstallRuff["Install Ruff"]
        InstallRuff --> RunLint["Run Ruff Check"]
        RunLint --> CheckFormat["Check Formatting"]
    end
```

Key CI features:

- **Matrix Testing**: Tests run across multiple environments:
  - Operating Systems: Ubuntu and macOS
  - Python Versions: 3.9, 3.10, and 3.11
- **API Key Handling**: Secure environment variables for LLM API keys
- **Code Coverage**: Coverage reports are generated and uploaded to Codecov
- **Code Quality**: Automated linting with Ruff

Sources: [.github/workflows/tests.yml:1-81]()

## Test Organization

The Python test suite is organized into multiple modules, each focused on testing specific components of the system:

| Test Module | Focus | Key Functions Tested |
|-------------|-------|----------------------|
| `test_prompts.py` | Prompt generation | `create_prompt()`, `create_batch_prompt()`, `create_json_prompt()`, `create_discussion_prompt()`, `create_consensus_check_prompt()` |
| `test_consensus.py` | Consensus building | `check_consensus()`, `check_consensus_with_llm()`, `interactive_consensus_annotation()` |
| `test_annotate.py` | Annotation functions | `annotate_clusters()`, `batch_annotate_clusters()`, `get_model_response()` |
| `test_core.py` | Core utilities | `parse_marker_genes()`, `load_api_key()`, `create_cache_key()`, API key handling |
| `test_direct.py` | Additional utilities | `clean_annotation()`, `format_results()`, caching mechanisms |

Sources: [python/tests/test_prompts.py:1-137](), [python/tests/test_consensus.py:1-185](), [python/tests/test_annotate.py:1-197](), [python/tests/test_core.py:1-210](), [python/tests/test_direct.py:1-153]()

## Test Fixtures and Mocks

The testing framework uses fixtures and mocks defined in `conftest.py` to provide sample data and simulate API responses:

```mermaid
graph TD
    subgraph "Test Fixtures in conftest.py"
        SampleDF["sample_marker_genes_df<br>Dataframe with cluster IDs and genes"]
        SampleDict["sample_marker_genes_dict<br>Dictionary mapping cluster IDs to genes"]
        SampleList["sample_marker_genes_list<br>List of marker gene dictionaries"]
        MockResponse["mock_api_response<br>Simulated LLM API responses"]
        MockEnv["mock_env_with_api_keys<br>Simulated API key environment variables"]
    end
    
    subgraph "Test Modules"
        TestPrompts["test_prompts.py"]
        TestConsensus["test_consensus.py"]
        TestAnnotate["test_annotate.py"]
        TestCore["test_core.py"]
        TestDirect["test_direct.py"]
    end
    
    SampleDF --> TestPrompts
    SampleDF --> TestConsensus
    SampleDF --> TestAnnotate
    SampleDF --> TestCore
    SampleDF --> TestDirect
    
    SampleDict --> TestPrompts
    SampleDict --> TestConsensus
    SampleDict --> TestAnnotate
    
    SampleList --> TestPrompts
    
    MockResponse --> TestAnnotate
    
    MockEnv --> TestCore
```

Key fixtures:

- **Sample Data**:
  - `sample_marker_genes_df`: Pandas DataFrame with cluster IDs and marker genes
  - `sample_marker_genes_dict`: Dictionary mapping cluster IDs to marker genes
  - `sample_marker_genes_list`: List of marker gene dictionaries for batch testing
  
- **Mock Responses**:
  - `mock_api_response`: Simulated responses from LLM providers
  - `mock_env_with_api_keys`: Mock environment variables with API keys

Sources: [python/tests/conftest.py:12-71]()

## Test Methods and Patterns

The test suite uses several common testing patterns and techniques:

### 1. Mocking External Dependencies

The test suite heavily uses Python's `unittest.mock` to replace actual API calls:

```mermaid
flowchart TD
    Test["Test Function"] -->|Uses| MockedFunction["@patch Decorated Function"]
    MockedFunction -->|Instead of| RealFunction["Actual LLM API Call"]
    MockedFunction -->|Returns| PredefinedResponse["Predefined Test Response"]
    Test -->|Verifies| ExpectedBehavior["Expected Behavior"]
```

Example from test_consensus.py:

```python
@patch("mllmcelltype.functions.get_provider")
@patch("mllmcelltype.annotate.annotate_clusters")
@patch("mllmcelltype.consensus.check_consensus")
@patch("mllmcelltype.consensus.process_controversial_clusters")
def test_interactive_consensus_annotation(
    self,
    mock_process_controversial,
    mock_check_consensus,
    mock_annotate_clusters,
    mock_get_provider,
):
    # Test code with mocked dependencies
```

Sources: [python/tests/test_consensus.py:108-180](), [python/tests/test_annotate.py:31-79]()

### 2. Fixture-Based Test Setup

Tests use pytest fixtures for common setup:

```python
@pytest.fixture(autouse=True)
def setup(self, sample_marker_genes_df, sample_marker_genes_dict, mock_api_response):
    """Set up test fixtures."""
    self.marker_genes_df = sample_marker_genes_df
    self.marker_genes_dict = sample_marker_genes_dict
    self.mock_api_response = mock_api_response
```

Sources: [python/tests/test_annotate.py:24-29](), [python/tests/test_consensus.py:22-45]()

### 3. Parametrized Tests

Tests use parameterization to check multiple cases efficiently:

```python
def test_clean_annotation():
    """Test cleaning cell type annotations."""
    test_cases = [
        ("T cells", "T cells"),
        ("Cluster 1: T cells", "T cells"),
        ("1. T cells", "T cells"),
        # Additional test cases
    ]

    for input_str, expected in test_cases:
        assert clean_annotation(input_str) == expected
```

Sources: [python/tests/test_core.py:186-205]()

## Development Workflow and Quality Tools

The project uses several tools to maintain code quality during development:

### Pre-commit Hooks

Pre-commit hooks automatically check code quality before commits:

```mermaid
flowchart LR
    Developer["Developer"] -->|"git commit"| PreCommit["Pre-commit Hook"]
    PreCommit -->|"Run"| Ruff["Ruff Checks"]
    Ruff -->|"Passes"| Commit["Commit Accepted"]
    Ruff -->|"Fails"| Reject["Commit Rejected"]
    Reject -->|"Fix Issues"| Developer
```

Configuration includes:
- Ruff for code linting and formatting
- Import sorting with `--select=I` option

Sources: [python/.pre-commit-config.yaml:1-9]()

### Ruff Linting

Ruff configuration in `ruff.toml` specifies:

- Line length limit: 100 characters
- Target Python version: 3.9
- Selected rule sets: E (pycodestyle), F (pyflakes), B (flake8-bugbear), I (isort)
- Ignored rules: E501 (line length), E203 (whitespace around colons)

Sources: [python/ruff.toml:1-38]()

## Running Tests Locally

Developers can run tests locally using pytest:

1. **Setup the Environment**:
   ```bash
   cd python
   pip install -e .[dev]  # Install package in development mode with test dependencies
   ```

2. **Run All Tests**:
   ```bash
   pytest
   ```

3. **Run Specific Test Files**:
   ```bash
   pytest tests/test_prompts.py  # Run only prompt tests
   ```

4. **Run with Coverage**:
   ```bash
   pytest --cov=mllmcelltype tests/
   ```

Tests are designed to work without real API keys by using mocking, but can also run with real keys if environment variables are set.

Sources: [.github/workflows/tests.yml:28-48]()

## API Key Handling in Tests

The testing framework securely handles API keys through environment variables:

1. **In CI Environment**: Keys are stored as GitHub Secrets and accessed via environment variables
2. **In Local Development**: Tests mock API responses by default, but can use real API keys if available
3. **Mock Environment**: `mock_env_with_api_keys` fixture provides simulated API keys for testing key loading functionality

```python
@pytest.fixture
def mock_env_with_api_keys(monkeypatch):
    """Set up environment variables with mock API keys."""
    env_vars = {
        "OPENAI_API_KEY": "test-key-openai-xxxxxxxxxxxx",
        "ANTHROPIC_API_KEY": "test-key-anthropic-xxxxxxxxxxxx",
        # More providers...
    }

    for key, value in env_vars.items():
        monkeypatch.setenv(key, value)

    return env_vars
```

Sources: [python/tests/conftest.py:53-72](), [.github/workflows/tests.yml:36-46]()

## Test Coverage

The testing framework uses coverage reporting to ensure code quality:

- **Coverage Measurement**: Tests run with `pytest-cov` to measure code coverage
- **CI Integration**: Coverage reports are automatically uploaded to Codecov during CI runs
- **Coverage Focus**: Tests focus on core functionality including prompt generation, consensus building, and annotation logic

Sources: [.github/workflows/tests.yml:47-54]()

---
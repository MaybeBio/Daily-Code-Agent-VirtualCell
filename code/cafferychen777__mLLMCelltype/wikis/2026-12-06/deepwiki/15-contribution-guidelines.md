# Contribution Guidelines

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.github/ISSUE_TEMPLATE/bug_report.md](.github/ISSUE_TEMPLATE/bug_report.md)
- [.github/ISSUE_TEMPLATE/feature_request.md](.github/ISSUE_TEMPLATE/feature_request.md)
- [.github/ISSUE_TEMPLATE/model_integration.md](.github/ISSUE_TEMPLATE/model_integration.md)
- [.github/ISSUE_TEMPLATE/usage_question.md](.github/ISSUE_TEMPLATE/usage_question.md)

</details>



This document outlines how to contribute to the mLLMCelltype project, including reporting issues, submitting feature requests, code contributions, and integrating new LLM models. For information about the testing framework, see [Testing Framework](#6.1).

## Table of Contents

1. [Issue Reporting](#issue-reporting)
2. [Development Workflow](#development-workflow)
3. [Code Style and Quality](#code-style-and-quality)
4. [Model Integration](#model-integration)
5. [Documentation](#documentation)

## Issue Reporting

We use GitHub Issues to track bugs, feature requests, usage questions, and model integration requests. When submitting an issue, please use the appropriate issue template.

### Bug Reports

When reporting a bug, provide:
- A clear description of the bug
- Steps to reproduce
- Expected vs. actual behavior
- Environment information (mLLMCelltype version, language, OS)
- Error messages/logs
- Example dataset and code that reproduces the issue

### Feature Requests

For feature requests, include:
- A description of the desired feature
- The use case it addresses
- Any proposed implementation details
- Alternatives considered

### Usage Questions

For questions about using mLLMCelltype:
- Clearly state your question
- Provide environment information
- Include what you've already tried
- Add code examples when applicable

### Model Integration Requests

When requesting integration of a new LLM:
- Provide model information (name, provider, API documentation)
- Describe model capabilities relevant to cell type annotation
- Explain integration benefits
- Include API usage examples if possible

Sources: [.github/ISSUE_TEMPLATE/bug_report.md](), [.github/ISSUE_TEMPLATE/feature_request.md](), [.github/ISSUE_TEMPLATE/usage_question.md](), [.github/ISSUE_TEMPLATE/model_integration.md]()

## Development Workflow

### Contribution Process

The diagram below illustrates the standard contribution workflow for mLLMCelltype:

```mermaid
flowchart TD
    A["Create Issue"] --> B["Fork Repository"]
    B --> C["Create Branch"]
    C --> D["Make Changes"]
    D --> E["Run Tests"]
    E -->|Tests fail| D
    E -->|Tests pass| F["Format Code"]
    F --> G["Commit Changes"]
    G --> H["Push to Fork"]
    H --> I["Create Pull Request"]
    I --> J["CI/CD Checks"]
    J -->|Checks fail| D
    J -->|Checks pass| K["Code Review"]
    K -->|Changes requested| D
    K -->|Approved| L["Merge PR"]
```

### Branch Naming Convention

Use descriptive branch names that reflect the purpose of the changes:
- `feature/description` for new features
- `fix/issue-number-description` for bug fixes
- `docs/description` for documentation changes
- `model/provider-name` for new model integrations

### Commit Messages

Write meaningful commit messages that clearly communicate the changes:
- Begin with a concise summary (less than 50 characters)
- Use the imperative mood ("Add feature" not "Added feature")
- Reference issue numbers when applicable

### Pull Request Process

1. Ensure all tests pass and code is properly formatted
2. Create a pull request against the `main` branch
3. Fill out the PR template with all required information
4. Wait for CI/CD checks to complete
5. Address any feedback from reviewers
6. Once approved, your PR will be merged

## Code Style and Quality

### Code Style

Both Python and R implementations have specific style requirements:

#### Python
- Use [Ruff](https://github.com/charliermarsh/ruff) for linting and formatting
- Follow PEP 8 style guidelines
- Use type hints where appropriate
- Docstrings should follow the Google docstring format

#### R
- Follow the tidyverse style guide
- Use roxygen2 for documentation
- Ensure exported functions have proper documentation

### Testing Requirements

All contributions should include appropriate tests:

```mermaid
graph TD
    A["Code Contribution"] --> B["Unit Tests"]
    A --> C["Integration Tests"]
    A --> D["Documentation"]
    
    subgraph "Python Testing"
        B -->|pytest| E["Python Tests"]
        C -->|pytest| E
        E --> F["Coverage Check"]
    end
    
    subgraph "R Testing"
        B -->|testthat| G["R Tests"]
        C -->|testthat| G
        G --> H["Coverage Check"]
    end
    
    F --> I["CI Validation"]
    H --> I
    I -->|Pass| J["Review Ready"]
    I -->|Fail| K["Fix Issues"]
    K --> A
```

- Write unit tests for new functions
- Update existing tests when modifying functions
- Ensure tests cover both happy path and error cases
- Integration tests should verify model interactions (where possible)
- Include mock tests for API calls to prevent unnecessary API usage during testing

## Model Integration

Adding support for a new LLM model or provider is a common contribution. Follow these steps for a successful integration:

### Provider Integration Process

```mermaid
flowchart TD
    A["Identify Model/Provider"] --> B["Create Issue"]
    B --> C["Study API Documentation"]
    C --> D["Implement Provider Handler"]
    D --> E["Add to get_provider Function"]
    E --> F["Add Testing Support"]
    F --> G["Update Documentation"]
    G --> H["Create Pull Request"]
    
    subgraph "Implementation Steps"
        D1["Create process_provider Function"]
        D2["Handle Authentication"]
        D3["Format Prompt Correctly"]
        D4["Parse Response"]
        D5["Handle Rate Limiting"]
        D6["Implement Error Handling"]
        
        D --> D1 --> D2 --> D3 --> D4 --> D5 --> D6
    end
```

### Provider Implementation Requirements

When implementing a new provider:

1. Create a new function named `process_[provider]` in both R and Python
2. Implement proper error handling and retry logic
3. Ensure consistent response format compatible with the rest of the system
4. Add appropriate authentication handling
5. Document the expected API key environment variable name
6. Update the `get_provider` function to support the new provider

### Testing Model Integrations

- Create mock responses for provider API calls
- Test error handling and edge cases
- Verify response parsing works correctly
- Include a minimal functional test (with API key check)

## Documentation

Good documentation is critical for maintaining the project. When contributing:

- Update docstrings for all new or modified functions
- Add examples demonstrating the usage of new features
- Update relevant README sections
- For major changes, update or create wiki pages

### Documentation Style

- Be concise and factual
- Use code examples to illustrate usage
- Document function parameters, return values, and exceptions
- Include references to relevant papers or external resources when applicable

### Code Documentation Example

Python functions should include:
- Description of function purpose
- Parameters with types and descriptions
- Return value with type and description
- Examples of usage
- Notes or warnings when applicable

R functions should include:
- Title and description
- Parameter descriptions
- Return value description
- Examples
- References when applicable

## CI/CD Integration

All contributions go through automated checks:

```mermaid
flowchart TD
    A["Pull Request Created"] --> B["GitHub Actions Triggered"]
    
    B --> C["Python Tests"]
    B --> D["R Tests"]
    B --> E["Linting Checks"]
    B --> F["Documentation Build"]
    
    C -->|Pass/Fail| G["Test Results"]
    D -->|Pass/Fail| G
    E -->|Pass/Fail| G
    F -->|Pass/Fail| G
    
    G -->|All Pass| H["Ready for Review"]
    G -->|Any Fail| I["Fix Required"]
    I --> A
```

The CI/CD process ensures all contributions meet quality standards before being merged.

---
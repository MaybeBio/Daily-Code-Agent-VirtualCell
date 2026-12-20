# Integration Tests, Linting, and CI/CD

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.github/workflows/lint.yml](.github/workflows/lint.yml)
- [noxfile.py](noxfile.py)
- [tests/test_integration.py](tests/test_integration.py)

</details>



This page covers the quality assurance infrastructure for the Heimdall codebase, including the automated linting pipeline, unit testing strategy, and the integration test suite used to validate full experiment runs. The system relies on `nox` for session management and GitHub Actions for continuous integration.

## Automated Linting and Code Style

Heimdall enforces a strict coding standard using a suite of tools managed via `nox`. The primary goal is to ensure consistency across the research codebase, particularly for complex components like the tokenization layers and training loops.

### Linting Configuration
The linting process is centralized in `noxfile.py` under the `flake8` and `lint` sessions [[noxfile.py:7-30]](). The project uses `flake8` with several plugins to catch common bugs and enforce style:
*   `flake8-bugbear`: Finds likely bugs and design problems.
*   `flake8-absolute-import`: Ensures clear import paths.
*   `flake8-use-fstring`: Enforces modern string formatting.
*   `pep8-naming`: Checks for PEP 8 naming convention compliance.

The `flake8` session specifically targets the `Heimdall/` source directory and the `train.py` entry point [[noxfile.py:21-21]]().

### GitHub Actions Integration
Code quality is automatically verified on every `push` and `pull_request` through the `Lint` workflow [[.github/workflows/lint.yml:1-18]](). This workflow runs on `ubuntu-latest` and executes `nox -e lint` to ensure that no code violating the style guide is merged into the main branch [[.github/workflows/lint.yml:17-17]]().

**Sources:**
*   [[noxfile.py:7-30]](): Definition of `flake8` and `lint` nox sessions.
*   [[.github/workflows/lint.yml:1-18]](): GitHub Actions configuration for automated linting.

## Unit and Integration Testing

The testing strategy is divided into fast-running unit tests and long-running integration tests that simulate real training scenarios.

### Unit Tests
Unit tests are executed via the `unittests` nox session [[noxfile.py:33-38]](). This session handles the installation of both standard requirements and development dependencies before running `pytest` [[noxfile.py:34-37]](). These tests typically cover individual components such as `Fg`, `Fe`, and `Fc` layers.

### Integration Tests
Integration tests validate the end-to-end flow from Hydra configuration loading to model validation. These are marked with `@pytest.mark.integration` and often require a specific environment setup [[tests/test_integration.py:17-17]]().

Key integration tests include:
*   `test_default_hydra_train`: Validates a standard training run using a small Transformer model and the `spatial_cancer_split1` experiment config [[tests/test_integration.py:18-50]]().
*   `test_partitioned_hydra_train`: Tests the `partitioned` trainer logic used for large-scale datasets [[tests/test_integration.py:52-83]]().
*   `test_partitioned_precomputation`: Verifies the `PrecomputationContext` logic for saving and retrieving cached embeddings [[tests/test_integration.py:85-119]]().

### Testing Data Flow
The following diagram illustrates how the integration tests interact with the configuration system and the `HeimdallTrainer`.

**Integration Test Execution Flow**
```mermaid
graph TD
    subgraph "Test Setup"
        A["pytest.mark.integration"] --> B["hydra.initialize"]
        B --> C["hydra.compose(overrides)"]
    end

    subgraph "Core Execution"
        C --> D["setup_trainer(config)"]
        D --> E["trainer.fit()"]
        E --> F["trainer.validate_model()"]
    end

    subgraph "Verification"
        F --> G["Assert Metrics > Threshold"]
        F --> H["PrecomputationContext (Optional)"]
    end

    D -- "Initializes" --> I["HeimdallTrainer"]
    I -- "Loads" --> J["Tasklist"]
```
**Sources:**
*   [[tests/test_integration.py:18-119]](): Implementation of integration test cases.
*   [[noxfile.py:33-38]](): Unit test session definition.

## Experiment Integration Suite

Beyond standard `pytest` runs, Heimdall includes a dedicated `test_experiments` nox session. This session is designed to smoke-test the actual experiment YAML files defined in the configuration hierarchy.

### Session Logic
The `test_experiments` session dynamically discovers all YAML files in `config/experiments/` [[noxfile.py:44-45]](). It allows for tiered testing based on experiment size:
*   **Quick Run**: Only runs "small" experiments like `cta_pancreas` or `pretrain_geneformer_dev` [[noxfile.py:47-50]]().
*   **Full Run**: Includes "large" experiments like `cta_amb` or `cell_cell_interaction_full` [[noxfile.py:51-55]]().

### User Profiles and Execution
The session supports passing a `user` profile via position arguments (e.g., `nox -e test_experiments -- user=box-remy-dev`) [[noxfile.py:68-72]](). This allows the integration tests to run using the specific file paths and hardware settings defined in the user's profile YAML.

The session executes `train.py` for each experiment, overriding the `cache_preprocessed_dataset_dir` to `null` to ensure data processing logic is also exercised [[noxfile.py:92-98]]().

**Experiment Test Mapping**
```mermaid
graph LR
    subgraph "Nox Session: test_experiments"
        direction TB
        S1["Discovery: config/experiments/*.yaml"]
        S2["Filter: quick_run vs full_run"]
        S3["Loop: experiments"]
    end

    subgraph "Execution: train.py"
        direction TB
        E1["+experiments={exp}"]
        E2["user={user}"]
        E3["cache_preprocessed_dataset_dir=null"]
    end

    S3 --> E1
    S3 --> E2
    S3 --> E3
```

**Sources:**
*   [[noxfile.py:41-98]](): Implementation of the `test_experiments` session logic.

## Summary of CI/CD Commands

| Command | Purpose | Files Targeted |
| :--- | :--- | :--- |
| `nox -e lint` | Checks code style and potential bugs | `Heimdall/`, `train.py` |
| `nox -e unittests` | Runs the standard `pytest` suite | `tests/` (excluding integration) |
| `nox -e test_experiments -- quick_run` | Smoke-tests small experiment configs | `config/experiments/` |
| `nox -e test_experiments -- full_run` | Smoke-tests all experiment configs | `config/experiments/` |

**Sources:**
*   [[noxfile.py:101-104]](): Default nox sessions configuration.
*   [[noxfile.py:41-98]](): Parameterized experiment testing.

---
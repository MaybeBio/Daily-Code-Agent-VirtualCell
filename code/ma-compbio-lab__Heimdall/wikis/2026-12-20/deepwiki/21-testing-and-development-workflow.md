# Testing and Development Workflow

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [noxfile.py](noxfile.py)
- [tests/conftest.py](tests/conftest.py)
- [tests/test_f_c.py](tests/test_f_c.py)
- [tests/test_f_e.py](tests/test_f_e.py)
- [tests/test_f_g.py](tests/test_f_g.py)

</details>



The Heimdall codebase utilizes a multi-layered quality assurance infrastructure to ensure the reliability of single-cell tokenization pipelines, model architectures, and training loops. The workflow integrates standard unit testing, automated linting, and high-level integration tests that execute full training experiments on toy or development datasets.

## Workflow Overview

The development workflow is orchestrated primarily through `nox`, which manages isolated virtual environments for different tasks. This ensures that developers can run tests and linting locally in the same environment used by CI/CD pipelines.

| Component | Tooling | Purpose |
| :--- | :--- | :--- |
| **Linting** | `flake8`, `black`, `isort` | Enforces code style and catches common syntax/logic errors. |
| **Unit Testing** | `pytest` | Validates individual components like `Fg`, `Fe`, and `Fc` layers. |
| **Integration Testing** | `nox`, `train.py` | Runs short training sessions for specific experiment configurations. |
| **CI/CD** | GitHub Actions | Automates linting and testing on every pull request. |

### Development Workflow Bridge

The following diagram illustrates how the testing infrastructure interacts with the core codebase entities.

**Testing Infrastructure Mapping**
```mermaid
graph TD
    subgraph "Nox Sessions"
        LINT["nox -s lint"]
        UNIT["nox -s unittests"]
        EXP["nox -s test_experiments"]
    end

    subgraph "Code Entities"
        TR["train.py"]
        FG["Heimdall.fg.Fg"]
        FE["Heimdall.fe.Fe"]
        FC["Heimdall.fc.Fc"]
        CR["Heimdall.cell_representations.CellRepresentation"]
    end

    LINT --> TR
    UNIT --> FG
    UNIT --> FE
    UNIT --> FC
    EXP --> TR
    TR --> CR
```
Sources: [noxfile.py:6-41](), [tests/conftest.py:12-16]()

---

## Unit Testing

The unit test suite is located in the `tests/` directory and uses `pytest` to verify the mathematical correctness of tokenization and data handling. A central `conftest.py` file provides shared fixtures, including a `MockCellRepresentation` that simulates `AnnData` objects without requiring heavy disk I/O.

### Key Test Components
- **Mocking Infrastructure**: The `MockCellRepresentation` class [tests/conftest.py:25-42]() allows for testing `Fg`, `Fe`, and `Fc` logic using small, predictable matrices (e.g., `plain_toy_data` [tests/conftest.py:55-62]()).
- **Tokenization Tests**: Files like `test_f_g.py`, `test_f_e.py`, and `test_f_c.py` verify that gene identity, expression binning, and cell-level orchestration produce the expected tensor shapes and values.
- **Model Tests**: Ensure that encoder backbones and prediction heads correctly process tokenized inputs and handle attention masking.

For details on adding new test cases or using the fixture system, see **[Unit Tests: Fg, Fe, Fc, and Model Tests](#8.1)**.

Sources: [tests/conftest.py:25-42](), [tests/test_f_c.py:10-22](), [tests/test_f_g.py:12-21]()

---

## Integration and CI/CD

Heimdall uses a sophisticated integration testing strategy that treats the `train.py` entry point as a testable unit. The `test_experiments` session in `noxfile.py` iterates through defined Hydra experiment configurations to ensure that changes to the core library do not break existing benchmark pipelines.

### CI/CD Pipeline Logic
1. **Linting**: Runs `flake8` with several plugins (bugbear, comprehensions, etc.) to ensure code quality [noxfile.py:7-21]().
2. **Unit Tests**: Executes the full `pytest` suite in a clean environment [noxfile.py:33-37]().
3. **Experiment Smoke Tests**: The `test_experiments` session can run a "quick_run" which only executes small, development-focused experiments like `cta_pancreas` or `pretrain_geneformer_dev` [noxfile.py:47-50]().

**Integration Test Flow**
```mermaid
graph LR
    subgraph "Nox Environment"
        EXP_SESS["test_experiments session"]
        HYDRA["Hydra Config Loader"]
    end

    subgraph "Execution"
        TRAIN["python train.py"]
        PROF["User Profile (e.g., lane-shared-dev)"]
    end

    EXP_SESS -->|Iterates| HYDRA
    HYDRA -->|Injects +experiments=X| TRAIN
    PROF -->|Injects machine paths| TRAIN
    TRAIN -->|Validates| "End-to-End Pipeline"
```
Sources: [noxfile.py:41-98]()

For details on configuring `nox`, running full-scale integration tests, and the GitHub Actions setup, see **[Integration Tests, Linting, and CI/CD](#8.2)**.

Sources: [noxfile.py:41-98](), [noxfile.py:7-21]()

---
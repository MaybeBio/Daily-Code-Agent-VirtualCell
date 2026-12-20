# Getting Started: Installation and Quick-Start

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
- [Heimdall/__about__.py](Heimdall/__about__.py)
- [LICENSE](LICENSE)
- [README.md](README.md)
- [docs/source/installation.md](docs/source/installation.md)
- [docs/source/usage.md](docs/source/usage.md)
- [pyproject.toml](pyproject.toml)
- [requirements.txt](requirements.txt)
- [requirements_dev.txt](requirements_dev.txt)

</details>



This page provides a technical guide for setting up the Heimdall environment, installing dependencies, and executing initial experiments. It details the interaction between the command-line interface (CLI) and the Hydra configuration system.

## 1. Installation

Heimdall requires **Python >= 3.12** [pyproject.toml:38-38](). The project can be installed as a package or set up for development.

### Standard Installation
For users who wish to use Heimdall as a library:
```bash
pip install sc-heimdall
```
Sources: [docs/source/installation.md:7-11](), [pyproject.toml:5-6]()

### Development Installation
For contributors or researchers modifying the tokenization pipeline:
1. **Clone the repository**:
2. **Install core dependencies**:
   ```bash
   pip install -r requirements.txt
   ```
3. **Install development tools**:
   ```bash
   pip install -r requirements_dev.txt
   ```
   This includes `nox` for automation, `pytest` for unit testing, and `pre-commit` for linting [requirements_dev.txt:3-5]().

### Core Dependencies
Heimdall relies on several key scientific and machine learning libraries:
*   **Data Handling**: `anndata`, `scanpy`, `numpy`, `pandas`, `awkward` [pyproject.toml:17-33]().
*   **Deep Learning**: `torch`, `accelerate`, `transformers`, `einops` [pyproject.toml:16-31]().
*   **Configuration**: `hydra-core`, `omegaconf` [pyproject.toml:18-20]().
*   **Tracking**: `wandb` [pyproject.toml:23-23]().

Sources: [README.md:25-29](), [requirements.txt:1-22](), [pyproject.toml:15-34]()

## 2. Environment Setup & Quality Control

Heimdall uses `nox` to manage isolated environments for linting and testing.

### Automated Quality Checks
To run the full suite of style checks and unit tests:
```bash
nox
```
This command triggers `flake8` for linting, `black` for formatting, and `pytest` for verification [README.md:38-40, 65-67]().

### Integration Testing
To verify the entire pipeline (from data loading to training) on small "quick run" datasets:
```bash
nox -e test_experiments -- quick_run
```
Sources: [README.md:61-79](), [pyproject.toml:86-93]()

## 3. Quick-Start: Running Experiments

The primary entry point for Heimdall is `train.py`. It utilizes **Hydra** for hierarchical configuration management, allowing users to compose experiments by overriding YAML components.

### Execution Flow: CLI to Model
The following diagram illustrates how the CLI command `python train.py` interacts with the Hydra configuration to instantiate the training pipeline.

**CLI and Configuration Flow**
```mermaid
graph TD
    subgraph "CLI Entry Point"
        START["python train.py"]
    end

    subgraph "Hydra Configuration System"
        CONF["Heimdall/config.yaml"]
        EXP["+experiments=cta_pancreas"]
        USER["user=lane-remy-dev"]
        OVERRIDE["tasks.args.epochs=2"]
    end

    subgraph "Execution Logic"
        TRAIN_PY["train.py"]
        H_TRAINER["HeimdallTrainer"]
        DATA_REP["CellRepresentation"]
    end

    START --> CONF
    CONF --> EXP
    EXP --> USER
    USER --> OVERRIDE
    OVERRIDE --> TRAIN_PY
    TRAIN_PY --> DATA_REP
    TRAIN_PY --> H_TRAINER
```
Sources: [README.md:44-59](), [pyproject.toml:18-20]()

### Common Commands
Heimdall supports various execution modes via environment variables and Hydra overrides.

| Task | Command | Description |
| :--- | :--- | :--- |
| **Basic Training** | `python train.py +experiments=cta_pancreas` | Runs Cell Type Annotation on Pancreas data. |
| **No Tracking** | `WANDB_MODE=disabled python train.py ...` | Disables Weights & Biases logging. |
| **Override Hyperparams** | `python train.py ... tasks.args.epochs=2` | Overwrites the epoch count in the config. |
| **User Profile** | `python train.py ... user=your_name` | Loads machine-specific paths (e.g., data directories). |
| **Disable Cache** | `python train.py ... cache_preprocessed_dataset_dir=null` | Forces re-processing of AnnData objects. |

Sources: [README.md:44-59, 124-126]()

## 4. Understanding the CLI Entry Point

The `train.py` script acts as the orchestrator. It performs three primary functions:
1.  **Config Resolution**: Hydra merges the base `config.yaml` with the chosen `experiment` and `user` profiles.
2.  **Data Initialization**: Instantiates `CellRepresentation` to handle `.h5ad` loading and gene normalization.
3.  **Training Orchestration**: Passes the configuration to `HeimdallTrainer` to manage the training loop across GPUs using `accelerate`.

### System Entity Mapping
The following diagram maps natural language concepts to the specific code entities involved in the startup process.

**Startup Entity Mapping**
```mermaid
graph LR
    subgraph "Config Space"
        C1["experiments/"] -- "Defines task/model" --> C2["Heimdall/config.yaml"]
        C3["user/"] -- "Local paths" --> C2
    end

    subgraph "Code Space"
        E1["train.py"] -- "Instantiates" --> E2["HeimdallTrainer"]
        E1 -- "Loads" --> E3["CellRepresentation"]
        E2 -- "Uses" --> E4["accelerate.Accelerator"]
    end

    C2 -. "Configures" .-> E1
```
Sources: [README.md:44-59](), [pyproject.toml:16-18](), [.gitignore:16-19]()

## 5. Directory Structure for New Users
When starting, be aware of the following directories created during execution:
*   `outputs/`: Default location for Hydra logs and model checkpoints [ .gitignore:16-16]().
*   `data/`: Recommended location for raw `.h5ad` files [ .gitignore:17-17]().
*   `heimdall_preprocessed/`: Default directory for cached, tokenized datasets [ .gitignore:4-4]().

Sources: [README.md:119-126](), [.gitignore:1-20]()

---
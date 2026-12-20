# Project Structure

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
- [HISTORY.md](HISTORY.md)
- [pyproject.toml](pyproject.toml)
- [scprint2/VERSION](scprint2/VERSION)
- [uv.lock](uv.lock)

</details>



This page provides an overview of the scPRINT-2 repository organization, including the directory layout, key files, and their purposes. It serves as a guide for developers and contributors to navigate the codebase effectively.

For information about the core model architecture, see [Core Model Architecture](#3). For details about the configuration system, see [Configuration System](#6.1). For deployment-specific files, see [Deployment](#7).

---

## Repository Overview

The scPRINT-2 repository follows a standard Python package structure with additional directories for research artifacts, configurations, and computational infrastructure. The package is distributed via PyPI as `scprint2` and supports Python 3.10-3.12.

**Sources:** [pyproject.toml:1-10]()

---

## Top-Level Directory Structure

```mermaid
graph TB
    Root["Repository Root"]
    
    Root --> ScPrint2["scprint2/<br/>(Main Python Package)"]
    Root --> Config["config/<br/>(YAML Configurations)"]
    Root --> Slurm["slurm/<br/>(HPC Scripts)"]
    Root --> Data["data/<br/>(Data Artifacts)"]
    Root --> Notebooks["notebooks/<br/>(Jupyter Notebooks)"]
    Root --> Tests["tests/<br/>(Test Suite)"]
    Root --> GitHubActions[".github/<br/>(CI/CD Workflows)"]
    
    ScPrint2 --> MainInit["__init__.py"]
    ScPrint2 --> MainMain["__main__.py<br/>(CLI Entry)"]
    ScPrint2 --> Model["model/<br/>(Architecture)"]
    ScPrint2 --> Tasks["tasks/<br/>(Task Implementations)"]
    ScPrint2 --> Data2["data/<br/>(Data Pipeline)"]
    ScPrint2 --> Utils["utils/<br/>(Utilities)"]
    
    Config --> BaseConfigs["base_v3.yml"]
    Config --> ModelConfigs["pretrain_*.yml"]
    Config --> AblationConfigs["ablation_*.yml"]
    
    Data --> Main["main/<br/>(Gene Embeddings, Locations)"]
    Data --> TempData["temp/<br/>(Temporary Files)"]
    
    Notebooks --> ReproNbs["scPRINT-2-repro-notebooks/"]
    Notebooks --> TestNbs["tests/"]
    Notebooks --> AdditionalNbs["additional/"]
    
    Slurm --> SubmitScript["submit.sh"]
```

**Sources:** [pyproject.toml:111-125](), [.gitignore:134-221]()

---

## Core Package Structure (`scprint2/`)

The `scprint2` directory contains the main Python package with all model, task, and utility code.

```mermaid
graph LR
    ScPrint2["scprint2/"]
    
    ScPrint2 --> CLI["__main__.py<br/>CLI entry point"]
    ScPrint2 --> Version["VERSION<br/>Version string"]
    ScPrint2 --> ModelDir["model/"]
    ScPrint2 --> TasksDir["tasks/"]
    ScPrint2 --> DataDir["data/"]
    ScPrint2 --> UtilsDir["utils/"]
    
    ModelDir --> Transformer["Transformer layers"]
    ModelDir --> Encoders["Gene/Expression encoders"]
    ModelDir --> Decoders["Expression/Classification decoders"]
    ModelDir --> Losses["Loss functions"]
    
    TasksDir --> Denoiser["denoiser.py"]
    TasksDir --> Embedder["embedder.py"]
    TasksDir --> GNInfer["gninfer.py"]
    TasksDir --> Imputer["imputer.py"]
    TasksDir --> Finetune["finetune.py"]
    TasksDir --> Generate["generate.py"]
    
    DataDir --> Preprocessor["Preprocessor"]
    DataDir --> Collator["Collator"]
    DataDir --> Dataset["SimpleAnnDataset"]
```

**Key Files:**

| File/Directory | Purpose |
|---|---|
| `__main__.py` | CLI entry point (`scprint2` command) with subcommands: fit, predict, denoise, embed, gninfer |
| `VERSION` | Single-line version string (currently `0.9.8`) |
| `model/` | Core transformer architecture, encoders, decoders, attention mechanisms |
| `tasks/` | Task-specific implementations (denoising, embedding, GRN inference, etc.) |
| `data/` | Data loading, preprocessing, and batch collation |
| `utils/` | Shared utilities and helper functions |

**Sources:** [pyproject.toml:101-102](), [scprint2/VERSION:1](), [.gitignore:136-147]()

---

## Configuration Directory (`config/`)

The `config/` directory contains YAML-based Hydra configurations for training and inference.

```mermaid
graph TB
    ConfigDir["config/"]
    
    ConfigDir --> Base["base_v3.yml<br/>(Base Configuration)"]
    ConfigDir --> PretrainSmall["pretrain_small.yml<br/>90M parameters"]
    ConfigDir --> PretrainMedium["pretrain_medium.yml<br/>300M parameters"]
    ConfigDir --> PretrainLarge["pretrain_large.yml<br/>1.1B parameters"]
    ConfigDir --> PretrainVLarge["pretrain_vlarge.yml<br/>1.6B parameters"]
    ConfigDir --> Ablation["ablation_*.yml<br/>280+ experiment variants"]
    
    Base --> ModelParams["Model architecture"]
    Base --> TrainParams["Training hyperparameters"]
    Base --> DataParams["Data loading config"]
    Base --> LossWeights["Loss component weights"]
```

The configuration hierarchy allows model variants and ablation studies to inherit from the base configuration and override specific parameters.

**Sources:** [pyproject.toml:116](), [.gitignore:213]()

---

## SLURM Directory (`slurm/`)

The `slurm/` directory contains scripts for HPC execution on SLURM clusters.

```mermaid
graph LR
    SlurmDir["slurm/"]
    
    SlurmDir --> SubmitScript["submit.sh<br/>(Main SLURM batch script)"]
    
    SubmitScript --> GitCheckout["Optional git checkout"]
    SubmitScript --> LoadModules["Load CUDA modules"]
    SubmitScript --> SetEnv["Set environment variables"]
    SubmitScript --> SrunCmd["srun scprint2 command"]
    SubmitScript --> Requeue["Auto-requeue on exit 99"]
```

**Key Features:**
- **Fault tolerance:** Handles SIGUSR1 signals 180 seconds before timeout
- **Auto-requeue:** Exit code 99 triggers job requeuing
- **Environment setup:** Loads CUDA 12.2, sets `TRITON_CACHE_DIR`
- **Version control:** Optional git checkout for specific commits
- **9-hour timeouts:** Configured for long training runs on distributed systems

**Sources:** [pyproject.toml:114](), [.gitignore:151]()

---

## Data Directory (`data/`)

The `data/` directory stores gene embeddings, gene locations, and other biological data artifacts.

```mermaid
graph TB
    DataDir["data/"]
    
    DataDir --> Main["main/"]
    DataDir --> Temp["temp/<br/>(temporary files)"]
    DataDir --> GroundTruth["GroundTruth/<br/>(benchmark data)"]
    DataDir --> Fasta["fasta/<br/>(genomic sequences)"]
    
    Main --> TFs["TFs.txt<br/>(Transcription factors list)"]
    Main --> GeneEmbs["gene_embs/<br/>(ESM2/ESM3 embeddings)"]
    Main --> GeneLocs["gene_locs/<br/>(Positional info)"]
    Main --> BioMart["biomart_pos.parquet<br/>(Gene positions)"]
    Main --> AvgEmb["avg_embedding.parquet<br/>(Average embeddings)"]
```

**Included in Distribution:**
- `data/main/TFs.txt` - List of transcription factors for gene regulatory network masking

**Ignored in Version Control:**
- Gene embeddings (`.parquet` files except `avg_embedding.parquet` and `biomart_pos.parquet`)
- Gene location files
- Ground truth datasets for benchmarking
- FASTA sequences
- Temporary processing files

**Sources:** [pyproject.toml:116](), [.gitignore:139-196]()

---

## Notebooks Directory (`notebooks/`)

The `notebooks/` directory contains Jupyter notebooks for tutorials, examples, and reproducible experiments.

```mermaid
graph TB
    NotebooksDir["notebooks/"]
    
    NotebooksDir --> ReproNbs["scPRINT-2-repro-notebooks/<br/>(Paper reproduction)"]
    NotebooksDir --> TestNbs["tests/<br/>(Development testing)"]
    NotebooksDir --> Additional["additional/<br/>(Supplementary analysis)"]
    NotebooksDir --> DataNbs["data/<br/>(Data preparation)"]
    
    ReproNbs --> Denoising["Denoising experiments"]
    ReproNbs --> Embedding["Embedding analysis"]
    ReproNbs --> GRNInf["GRN inference benchmarks"]
    ReproNbs --> CrossSpecies["Cross-species analysis"]
    
    DataNbs --> XeniumData["xenium/<br/>(Spatial transcriptomics)"]
    DataNbs --> VisiumData["visium/<br/>(Spatial transcriptomics)"]
    DataNbs --> ResultsData["results_*.json<br/>(Benchmark results)"]
```

**Notebook Categories:**
- **Reproduction notebooks:** Step-by-step reproduction of paper results
- **Tutorial notebooks:** Examples for denoising, embedding, GRN inference, spatial transcriptomics
- **Test notebooks:** Development and debugging notebooks (not committed to version control)
- **Data notebooks:** Notebooks using specific datasets (e.g., xenium, visium spatial data)

**Sources:** [.gitignore:136-138, 146-147, 167, 173-174, 200-210]()

---

## Tests Directory (`tests/`)

The `tests/` directory contains the pytest-based test suite.

```mermaid
graph LR
    TestsDir["tests/"]
    
    TestsDir --> UnitTests["Unit tests"]
    TestsDir --> IntegrationTests["Integration tests"]
    TestsDir --> Fixtures["conftest.py<br/>(Test fixtures)"]
    TestsDir --> TestData["data/<br/>(Test data files)"]
    
    UnitTests --> ModelTests["Model component tests"]
    UnitTests --> TaskTests["Task implementation tests"]
    UnitTests --> DataTests["Data pipeline tests"]
    
    IntegrationTests --> E2ETests["End-to-end workflows"]
    IntegrationTests --> CLITests["CLI command tests"]
```

**Test Execution:**
- Run via `make test` (executes pytest with coverage)
- CI/CD integration via GitHub Actions
- Output files (`.h5ad` files) are ignored in version control

**Sources:** [.gitignore:171, 183]()

---

## Package Dependencies

The project has extensive dependencies organized into core requirements and optional development dependencies.

### Core Dependencies

| Category | Key Packages |
|---|---|
| **Deep Learning** | `torch==2.8.0`, `pytorch-lightning>=2.5.2`, `lightning>=2.4.0`, `torchmetrics>=1.6.0` |
| **Data Management** | `lamindb[bionty,jupyter,zarr]==1.6.2`, `scDataLoader>=2.0.7`, `anndata`, `scanpy` |
| **Biology Tools** | `fair-esm>=0.5.0`, `esm==3.1.4`, `biomart>=0.9.0`, `biopython` |
| **Network Analysis** | `GRnnData>=1.3.2`, `BenGRN>=1.3.2`, `torch_geometric>=2.6.0` |
| **Configuration** | `hydra-core>=1.1.0`, `jsonargparse>=4.0.0`, `pyyaml` |
| **Experiment Tracking** | `wandb>=0.12.0` |
| **Scientific Computing** | `numpy>=1.24.0`, `scipy>=1.11.0`, `pandas>=2.0.0`, `scikit-learn==1.6.0` |
| **Visualization** | `matplotlib==3.9.3`, `seaborn>=0.11.0` |
| **Performance** | `einops>=0.3.0`, `numba>=0.56.0`, `sparse>=0.15.4` |

### Optional Dependencies

| Group | Packages |
|---|---|
| **dev** | `pytest`, `coverage`, `ruff`, `mkdocs`, `mkdocstrings` |
| **flash** | `triton==3.4.0` (for FlashAttention support) |

**Sources:** [pyproject.toml:12-96]()

---

## Build and Distribution

The package uses `hatchling` as the build backend and includes specific files in the distribution.

```mermaid
graph TB
    BuildConfig["Build Configuration"]
    
    BuildConfig --> SourceDist["Source Distribution<br/>(sdist)"]
    BuildConfig --> Wheel["Wheel Distribution<br/>(wheel)"]
    
    SourceDist --> IncludeSdist["Included Files"]
    Wheel --> IncludeWheel["Included Files"]
    
    IncludeSdist --> ScPrint2Src["scprint2/"]
    IncludeSdist --> SlurumSrc["slurm/"]
    IncludeSdist --> ConfigSrc["config/"]
    IncludeSdist --> TFsSrc["data/main/TFs.txt"]
    
    IncludeWheel --> ScPrint2Whl["scprint2/"]
    IncludeWheel --> SlurumWhl["slurm/"]
    IncludeWheel --> ConfigWhl["config/"]
    IncludeWheel --> TFsWhl["data/main/TFs.txt"]
```

**Distribution Contents:**
- Python package (`scprint2/`)
- SLURM scripts (`slurm/`)
- Configuration templates (`config/`)
- Transcription factors list (`data/main/TFs.txt`)

**Build System:**
- Backend: `hatchling`
- Python version requirement: `>=3.10, <3.13`
- CLI entry point: `scprint2` command via `scprint2.__main__:main`

**Sources:** [pyproject.toml:10, 101-102, 111-129]()

---

## Version Control Exclusions

The `.gitignore` file specifies extensive exclusions organized by category:

### Build and Distribution Artifacts
- Python bytecode (`__pycache__/`, `*.pyc`)
- Distribution files (`dist/`, `build/`, `*.egg-info/`)
- Virtual environments (`venv/`, `.venv/`)

### Development and Testing
- Test outputs (`htmlcov/`, `.pytest_cache/`, `coverage.xml`)
- IDE settings (`.DS_Store`, `.vscode/`)
- Log files (`*.log`, `slurm-*.out`)

### Data Artifacts
- Large datasets (`*.h5ad`, `*.zarr/`)
- Gene embeddings (`data/main/*.parquet` except specific files)
- Model checkpoints (`*.ckpt`)
- Temporary files (`data/temp/*`, `step_*.h5ad`)

### Experiment Tracking
- Weights & Biases logs (`wandb/`)
- TensorBoard logs (`lightning_logs/`)
- Metric files (`metrics_*.json`)

**Sources:** [.gitignore:1-222]()

---

## CI/CD Integration

GitHub Actions workflows automate testing and release processes:

```mermaid
graph LR
    GitHubActions[".github/workflows/"]
    
    GitHubActions --> MainYml["main.yml<br/>(CI Workflow)"]
    GitHubActions --> ReleaseYml["release.yml<br/>(Release Workflow)"]
    
    MainYml --> FreeDisk["Free disk space"]
    MainYml --> InstallDeps["Install dependencies"]
    MainYml --> RunLint["make lint"]
    MainYml --> RunTest["make test"]
    MainYml --> UploadCov["Upload to Codecov"]
    
    ReleaseYml --> CreateRelease["Create GitHub release"]
    ReleaseYml --> BuildPackage["uv build"]
    ReleaseYml --> PublishPyPI["uv publish"]
```

**CI Workflow (`main.yml`):**
- Triggered on push/PR to main branch
- Frees disk space (removes Android SDK, .NET)
- Installs dependencies via `make virtualenv`
- Runs linting and testing
- Uploads coverage reports to Codecov

**Release Workflow (`release.yml`):**
- Triggered on version tags (`v*.*.*`)
- Creates GitHub release with changelog
- Builds package with `uv build`
- Publishes to PyPI with `uv publish`

**Sources:** [HISTORY.md:1-15]() (references CI/CD updates)

---

## Docker Support

The repository includes a `Dockerfile` for reproducible containerized environments:

```mermaid
graph TB
    Dockerfile["Dockerfile"]
    
    Dockerfile --> BaseImage["PyTorch NVIDIA base image"]
    BaseImage --> InstallPkg["Install scprint2 package"]
    InstallPkg --> InitLamin["Initialize lamindb"]
    InitLamin --> PopulateOnt["Populate ontologies<br/>(16 species, sex)"]
    PopulateOnt --> FinalImage["Final Docker image"]
    
    FinalImage --> Usage["Usage: scprint2 --help"]
```

**Container Features:**
- **Base:** PyTorch with NVIDIA GPU support
- **Package:** Latest scprint2 from PyPI
- **Data:** Pre-initialized lamindb with bionty ontologies
- **Species:** Pre-populated ontologies for 16 species
- **Ready-to-use:** Immediate access to `scprint2` CLI

**Sources:** [HISTORY.md references to Docker]()

---

## File Type Organization

The repository uses specific file types for different purposes:

| File Type | Purpose | Location | Version Control |
|---|---|---|---|
| `.py` | Python source code | `scprint2/`, `tests/` | ✓ Committed |
| `.yml` | Configuration files | `config/` | ✓ Committed |
| `.sh` | SLURM scripts | `slurm/` | ✓ Committed |
| `.ipynb` | Jupyter notebooks | `notebooks/` | ✓ Committed (selective) |
| `.h5ad` | AnnData files | `data/`, output | ✗ Ignored |
| `.parquet` | Gene embeddings/data | `data/main/` | ✗ Ignored (except specific) |
| `.ckpt` | Model checkpoints | Training output | ✗ Ignored |
| `.json` | Metrics, results | `notebooks/data/` | ✗ Ignored |
| `.txt` | Data lists (e.g., TFs) | `data/main/` | ✓ Committed |

**Sources:** [.gitignore:1-222](), [pyproject.toml:116]()

---

## Development Workflow Files

### Makefile
The repository uses a `Makefile` for common development tasks:
- `make virtualenv` - Create virtual environment and install dependencies
- `make lint` - Run ruff linter
- `make test` - Run pytest with coverage
- `make clean` - Remove build artifacts

### Version File
The version is stored in `scprint2/VERSION` as a single line (currently `0.9.8`). This is referenced by the build system and CI/CD pipelines.

**Sources:** [scprint2/VERSION:1](), [pyproject.toml:3]()

---

## Summary

The scPRINT-2 repository follows a well-organized structure optimized for both research and production use:

- **Main package (`scprint2/`)**: Core model, tasks, and utilities
- **Configurations (`config/`)**: Hierarchical YAML configs for experiments
- **HPC scripts (`slurm/`)**: Fault-tolerant SLURM batch scripts
- **Data artifacts (`data/`)**: Gene embeddings, locations, and biological data
- **Notebooks (`notebooks/`)**: Tutorials, examples, and reproducible experiments
- **Tests (`tests/`)**: Comprehensive test suite with fixtures
- **CI/CD (`.github/`)**: Automated testing and PyPI releases
- **Docker**: Containerized environment with pre-populated ontologies

This structure supports multiple use cases: local development, HPC training, Docker deployment, and PyPI distribution, while maintaining clear separation between source code, configuration, data, and generated artifacts.

**Sources:** [pyproject.toml:1-132](), [.gitignore:1-222]()
# Deployment

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.github/workflows/main.yml](.github/workflows/main.yml)
- [.github/workflows/release.yml](.github/workflows/release.yml)
- [HISTORY.md](HISTORY.md)
- [pyproject.toml](pyproject.toml)
- [scprint2/VERSION](scprint2/VERSION)
- [scprint2/cli.py](scprint2/cli.py)
- [uv.lock](uv.lock)

</details>



## Purpose and Scope

This page provides an overview of deploying scPRINT-2 in various environments, from local development machines to high-performance computing (HPC) clusters and containerized environments. It covers the package distribution system, installation requirements, environment configuration, and the relationship between different deployment components.

For detailed information about specific deployment methods:
- Command-line interface usage and subcommands: see [Command-Line Interface](#7.1)
- SLURM cluster deployment and job management: see [SLURM Integration](#7.2)
- Docker containerization and reproducible environments: see [Docker Containers](#7.3)

For training and model configuration: see [Training](#6) and [Configuration System](#6.1).

---

## Deployment Architecture

```mermaid
graph TB
    subgraph "Source and Build"
        Source["Source Code<br/>github.com/cantinilab/scPRINT-2"]
        PyProject["pyproject.toml<br/>Package metadata<br/>Python >=3.10, <3.13"]
        Hatch["hatchling<br/>Build backend"]
        UVBuild["uv build<br/>Package builder"]
    end
    
    subgraph "Distribution Channels"
        PyPI["PyPI Registry<br/>Package: scprint2<br/>Version: 0.9.8"]
        GHReleases["GitHub Releases<br/>Tagged versions<br/>Changelog"]
        DockerHub["Docker Images<br/>PyTorch NVIDIA base<br/>Pre-configured environment"]
    end
    
    subgraph "Installation Methods"
        PipInstall["pip install scprint2<br/>or<br/>uv pip install scprint2"]
        DockerPull["docker pull<br/>Pre-built container"]
        SourceInstall["Clone + uv sync<br/>Development install"]
    end
    
    subgraph "Execution Environments"
        LocalMachine["Local Machine<br/>CPU/GPU<br/>Python 3.10-3.12"]
        SLURMCluster["SLURM Cluster<br/>Multi-GPU nodes<br/>DDP/FSDP strategies"]
        DockerContainer["Docker Container<br/>Reproducible env<br/>lamindb initialized"]
        Notebook["Jupyter Notebooks<br/>Interactive analysis"]
    end
    
    subgraph "Entry Points"
        CLI["scprint2 CLI<br/>scprint2.__main__:main<br/>MyCLI class"]
        Subcommands["Subcommands:<br/>fit, predict, test<br/>embed, denoise, gninfer"]
        PythonAPI["Python API<br/>import scprint2<br/>Direct model usage"]
    end
    
    Source --> PyProject
    PyProject --> Hatch
    Hatch --> UVBuild
    UVBuild --> PyPI
    UVBuild --> GHReleases
    
    PyPI --> PipInstall
    GHReleases --> DockerHub
    Source --> SourceInstall
    
    PipInstall --> LocalMachine
    PipInstall --> SLURMCluster
    DockerPull --> DockerContainer
    SourceInstall --> LocalMachine
    
    LocalMachine --> CLI
    SLURMCluster --> CLI
    DockerContainer --> CLI
    LocalMachine --> Notebook
    LocalMachine --> PythonAPI
    
    CLI --> Subcommands
    
    style PyPI fill:#f9f9f9,stroke:#333,stroke-width:2px
    style CLI fill:#f9f9f9,stroke:#333,stroke-width:2px
    style SLURMCluster fill:#f9f9f9,stroke:#333,stroke-width:2px
```

**Deployment Architecture Overview**

This diagram shows the complete deployment pipeline from source code to execution. The **Source and Build** layer uses `hatchling` as the build backend ([pyproject.toml:128-129]()) with the `uv` package manager for building distributions. The **Distribution Channels** layer makes scPRINT-2 available through PyPI (as package `scprint2`), GitHub Releases, and Docker images. The **Installation Methods** support standard pip/uv installation, pre-built Docker containers, or development installs from source. The **Execution Environments** span local machines (CPU/GPU), SLURM HPC clusters with multi-GPU support, Docker containers with pre-initialized lamindb, and Jupyter notebooks. The **Entry Points** layer provides the `scprint2` CLI command ([pyproject.toml:102]()) implemented by the `MyCLI` class, along with direct Python API access.

**Sources:** [pyproject.toml:1-132](), [scprint2/cli.py:1-381](), [.github/workflows/release.yml:1-49]()

---

## Package Distribution Pipeline

```mermaid
graph LR
    subgraph "Version Control"
        GitPush["Git Push<br/>to main branch"]
        TagPush["Tag Push<br/>v*.*.*"]
        VERSION["scprint2/VERSION<br/>0.9.8"]
    end
    
    subgraph "CI Pipeline"
        CITrigger["CI Workflow<br/>.github/workflows/main.yml"]
        FreeDisk["Free Disk Space<br/>Remove Android, .NET"]
        InstallUV["Install uv<br/>astral-sh/setup-uv@v3"]
        MakeVirtualenv["make virtualenv<br/>Install dependencies"]
        MakeLint["make lint<br/>ruff linter"]
        MakeTest["make test<br/>pytest + coverage"]
        Codecov["Upload to Codecov"]
    end
    
    subgraph "Release Pipeline"
        ReleaseTrigger["Release Workflow<br/>.github/workflows/release.yml"]
        GenChangelog["Generate Changelog<br/>.github/release_message.sh"]
        CreateRelease["Create GitHub Release<br/>softprops/action-gh-release"]
        UVBuildPkg["uv build<br/>Build wheel + sdist"]
        UVPublish["uv publish<br/>-u __token__ -p POETRY_TOKEN"]
    end
    
    subgraph "Artifacts"
        PyPIPkg["PyPI Package<br/>scprint2==0.9.8<br/>Wheel + Source dist"]
        GHRelease["GitHub Release<br/>Changelog + Assets"]
    end
    
    GitPush --> CITrigger
    CITrigger --> FreeDisk
    FreeDisk --> InstallUV
    InstallUV --> MakeVirtualenv
    MakeVirtualenv --> MakeLint
    MakeLint --> MakeTest
    MakeTest --> Codecov
    
    TagPush --> ReleaseTrigger
    ReleaseTrigger --> GenChangelog
    GenChangelog --> CreateRelease
    CreateRelease --> UVBuildPkg
    UVBuildPkg --> UVPublish
    UVPublish --> PyPIPkg
    CreateRelease --> GHRelease
    
    VERSION -.version source.-> TagPush
    VERSION -.version source.-> PyPIPkg
    
    style PyPIPkg fill:#f9f9f9,stroke:#333,stroke-width:2px
    style Codecov fill:#f9f9f9,stroke:#333,stroke-width:2px
```

**Package Distribution Pipeline**

This diagram illustrates the automated CI/CD pipeline that ensures code quality and distributes scPRINT-2 packages. The **CI Pipeline** ([.github/workflows/main.yml]()) triggers on every push or pull request to the main branch, executing a sequence of checks: freeing disk space ([.github/workflows/main.yml:26-39]()), installing the `uv` package manager ([.github/workflows/main.yml:40-44]()), creating a virtual environment with `make virtualenv` ([.github/workflows/main.yml:46]()), running `make lint` with the `ruff` linter ([.github/workflows/main.yml:48-50]()), executing `make test` with pytest ([.github/workflows/main.yml:51-53]()), and uploading coverage to Codecov ([.github/workflows/main.yml:54-58]()). The **Release Pipeline** ([.github/workflows/release.yml]()) activates on version tag pushes (v*.*.*), generating a changelog, creating a GitHub Release ([.github/workflows/release.yml:26-29]()), building the package with `uv build`, and publishing to PyPI with `uv publish` ([.github/workflows/release.yml:47-48]()). The version is managed in [scprint2/VERSION]() and propagates through both pipelines.

**Sources:** [.github/workflows/main.yml:1-59](), [.github/workflows/release.yml:1-49](), [scprint2/VERSION:1-2](), [pyproject.toml:1-10]()

---

## Environment Requirements and Dependencies

### Core Dependencies

The scPRINT-2 deployment requires specific versions of core dependencies managed through `pyproject.toml`:

| Category | Package | Version Constraint | Purpose |
|----------|---------|-------------------|---------|
| **Python Runtime** | python | >=3.10, <3.13 | Core interpreter ([pyproject.toml:10]()) |
| **Deep Learning** | torch | ==2.8.0 | Model execution ([pyproject.toml:13]()) |
| | pytorch-lightning | >=2.5.2 | Training framework ([pyproject.toml:27]()) |
| | lightning | >=2.4.0 | Lightning ecosystem ([pyproject.toml:26]()) |
| **Data Management** | lamindb | ==1.6.2 | Data lake & ontologies ([pyproject.toml:19]()) |
| | scDataLoader | >=2.0.7 | Data loading ([pyproject.toml:20]()) |
| **Flash Attention** | simpler_flash | >=1.2.0 | Efficient attention ([pyproject.toml:21]()) |
| | triton | ==3.4.0 | GPU kernels (optional) ([pyproject.toml:95]()) |
| **Embeddings** | fair-esm | >=0.5.0 | Protein embeddings ([pyproject.toml:41]()) |
| | esm | ==3.1.4 | ESM2/ESM3 models ([pyproject.toml:42]()) |
| **Configuration** | hydra-core | >=1.1.0 | Config management ([pyproject.toml:43]()) |
| | jsonargparse | >=4.0.0 | CLI argument parsing ([pyproject.toml:48]()) |
| **Scientific** | numpy | >=1.24.0 | Numerical operations ([pyproject.toml:25]()) |
| | scipy | >=1.11.0 | Scientific computing ([pyproject.toml:39]()) |
| | pandas | >=2.0.0 | Data manipulation ([pyproject.toml:24]()) |
| | scikit-learn | ==1.6.0 | ML utilities ([pyproject.toml:29]()) |
| **Benchmarking** | GRnnData | >=1.3.2 | GRN data structures ([pyproject.toml:22]()) |
| | BenGRN | >=1.3.2 | GRN benchmarking ([pyproject.toml:23]()) |
| | scib-metrics | >=0.5.1 | Integration metrics ([pyproject.toml:38]()) |
| **Visualization** | matplotlib | ==3.9.3 | Plotting ([pyproject.toml:28]()) |
| | seaborn | >=0.11.0 | Statistical visualization ([pyproject.toml:31]()) |
| **Storage** | s3fs | >=2024.10.0 | S3 file system ([pyproject.toml:70]()) |
| | storage3 | >=0.10.0,<=0.11.1 | Storage backend ([pyproject.toml:56]()) |
| **Monitoring** | wandb | >=0.12.0 | Experiment tracking ([pyproject.toml:50]()) |

### Optional Dependencies

- **Development tools** ([pyproject.toml:75-92]()): pytest, coverage, ruff linter, mkdocs documentation, datasets for benchmarking
- **Flash attention acceleration** ([pyproject.toml:94-96]()): triton==3.4.0 for optimized GPU kernels

### Build System

The package uses `hatchling` as the build backend ([pyproject.toml:128-129]()) with specific inclusion rules:
- Included in distributions: `scprint2`, `slurm`, `config`, `data/main/TFs.txt` ([pyproject.toml:111-125]())

**Sources:** [pyproject.toml:10-72](), [pyproject.toml:94-129]()

---

## CLI Entry Point Architecture

```mermaid
graph TB
    subgraph "Package Entry Point"
        EntryPoint["[project.scripts]<br/>scprint2 = scprint2.__main__:main"]
        MainFunc["scprint2.__main__.main()<br/>Calls MyCLI"]
    end
    
    subgraph "MyCLI Class"
        MyCLI["MyCLI(LightningCLI)<br/>scprint2/cli.py"]
        AddArgs["add_arguments_to_parser()<br/>EarlyStopping, LRMonitor<br/>TrainingMode, Links"]
        AddSubcmds["_add_subcommands()<br/>Register fit/predict/test<br/>+ embed/gninfer/denoise"]
        RunSubcmd["_run_subcommand()<br/>Execute chosen command"]
        BeforeInst["before_instantiate_classes()<br/>Set matmul precision<br/>Configure NCCL timeouts"]
        AfterInst["after_instantiate_classes()<br/>Set model name<br/>Configure collators"]
    end
    
    subgraph "Training Subcommands"
        Fit["fit<br/>Train model"]
        Predict["predict<br/>Run inference"]
        Test["test<br/>Evaluate model"]
    end
    
    subgraph "Task Subcommands"
        Embed["embed<br/>Embedder task<br/>Cell embeddings + classification"]
        GNInfer["gninfer<br/>GNInfer task<br/>Gene regulatory networks"]
        Denoise["denoise<br/>Denoiser task<br/>Expression enhancement"]
    end
    
    subgraph "Configuration"
        TIMEOUT["TIMEOUT = 3600 * 9<br/>9 hours for distributed training"]
        NCCLTimeout["NCCL_TIMEOUT env var<br/>TORCH_DISTRIBUTED_TIMEOUT<br/>PL_TRAINER_STRATEGY_TIMEOUT"]
        DDPStrategy["DDP/FSDP Strategy<br/>Custom timeout = 9h"]
    end
    
    EntryPoint --> MainFunc
    MainFunc --> MyCLI
    MyCLI --> AddArgs
    MyCLI --> AddSubcmds
    MyCLI --> BeforeInst
    MyCLI --> AfterInst
    MyCLI --> RunSubcmd
    
    AddSubcmds --> Fit
    AddSubcmds --> Predict
    AddSubcmds --> Test
    AddSubcmds --> Embed
    AddSubcmds --> GNInfer
    AddSubcmds --> Denoise
    
    BeforeInst --> TIMEOUT
    BeforeInst --> NCCLTimeout
    BeforeInst --> DDPStrategy
    
    RunSubcmd --> Fit
    RunSubcmd --> Predict
    RunSubcmd --> Test
    RunSubcmd --> Embed
    RunSubcmd --> GNInfer
    RunSubcmd --> Denoise
    
    style MyCLI fill:#f9f9f9,stroke:#333,stroke-width:2px
    style TIMEOUT fill:#f9f9f9,stroke:#333,stroke-width:2px
```

**CLI Entry Point Architecture**

The scPRINT-2 command-line interface is accessed through the `scprint2` command, defined in [pyproject.toml:102]() as the entry point to `scprint2.__main__:main`. The `MyCLI` class ([scprint2/cli.py:28-381]()) extends PyTorch Lightning's `LightningCLI` to provide enhanced functionality. The `add_arguments_to_parser()` method ([scprint2/cli.py:36-69]()) configures callbacks (EarlyStopping, LearningRateMonitor), training parameters, and links arguments between the data loader and model. The `_add_subcommands()` method ([scprint2/cli.py:71-144]()) registers both standard Lightning commands (fit, predict, test) and custom task subcommands (embed, gninfer, denoise) with their required arguments. 

For distributed training, the system sets a **9-hour timeout** ([scprint2/cli.py:25](), `TIMEOUT = 3600 * 9`) to handle long-running multi-GPU jobs. The `before_instantiate_classes()` method ([scprint2/cli.py:332-354]()) configures environment variables (`NCCL_TIMEOUT`, `TORCH_DISTRIBUTED_TIMEOUT`, `PL_TRAINER_STRATEGY_TIMEOUT`) when using DDP or FSDP strategies ([scprint2/cli.py:343-352]()). The `instantiate_trainer()` method ([scprint2/cli.py:363-380]()) applies these timeout settings to the strategy's internal configuration ([scprint2/cli.py:377]()).

**Sources:** [pyproject.toml:101-102](), [scprint2/cli.py:1-381]()

---

## Deployment Configuration Matrix

| Environment | Installation Method | Entry Point | GPU Support | Distributed Training | Timeout Config |
|-------------|-------------------|-------------|-------------|---------------------|----------------|
| **Local Development** | `uv pip install scprint2`<br/>or clone + `uv sync` | `scprint2 <subcommand>` | CUDA if available | No | N/A |
| **Local GPU** | `uv pip install scprint2[flash]`<br/>(includes triton) | `scprint2 fit --config ...` | CUDA required | DDP multi-GPU | Default |
| **SLURM Cluster** | Module load + install<br/>or source checkout | `srun scprint2 --config ...` | Multi-GPU nodes | DDP/FSDP | 9-hour timeout |
| **Docker Container** | `docker pull <image>` | `scprint2 --help` | CUDA via nvidia-docker | DDP/FSDP | Pre-configured |
| **Jupyter Notebook** | `pip install scprint2` | Python API:<br/>`from scprint2 import scPRINT2` | CUDA if available | No | N/A |

### Key Configuration Points

1. **Float32 Matmul Precision**: Set via `--set_float32_matmul_precision true` ([scprint2/cli.py:67]()) to enable medium precision matmul operations ([scprint2/cli.py:336]())

2. **Distributed Strategy Timeout**: Automatically configured for DDP/FSDP strategies ([scprint2/cli.py:343-378]())
   - Environment variables: `NCCL_TIMEOUT`, `TORCH_DISTRIBUTED_TIMEOUT`, `PL_TRAINER_STRATEGY_TIMEOUT`
   - Strategy timeout: `timedelta(seconds=9*3600)`

3. **Experiment Tracking**: Configured via `--wandblog` and `--project` arguments ([scprint2/cli.py:68-69]())

4. **Model Name Assignment**: Set from WandB logger version after instantiation ([scprint2/cli.py:356-360]())

**Sources:** [scprint2/cli.py:332-380](), [pyproject.toml:94-96]()

---

## Deployment Lifecycle

```mermaid
graph TB
    subgraph "Pre-Deployment"
        DevInstall["Development Install<br/>Clone repo<br/>uv sync"]
        ConfigSetup["Configuration Setup<br/>YAML files in config/<br/>Hydra overrides"]
        DataPrep["Data Preparation<br/>lamindb initialization<br/>Ontology population"]
    end
    
    subgraph "Installation"
        CheckPython["Check Python Version<br/>3.10 <= version < 3.13"]
        InstallPackage["Install Package<br/>pip install scprint2<br/>or uv pip install"]
        InstallOptional["Optional: Install Flash<br/>pip install 'scprint2[flash]'<br/>Requires triton==3.4.0"]
        VerifyInstall["Verify Installation<br/>scprint2 --help"]
    end
    
    subgraph "Execution"
        SelectMode["Select Execution Mode"]
        LocalExec["Local Execution<br/>scprint2 <subcommand>"]
        SLURMExec["SLURM Execution<br/>sbatch submit.sh<br/>Job requeuing on timeout"]
        DockerExec["Docker Execution<br/>docker run ... scprint2"]
        NotebookExec["Notebook Execution<br/>import scprint2<br/>Direct API usage"]
    end
    
    subgraph "Runtime"
        LoadConfig["Load Configuration<br/>Hydra + YAML<br/>CLI overrides"]
        InitModel["Initialize Model<br/>scPRINT2.load_from_checkpoint()"]
        SetupData["Setup Data<br/>Preprocessor + Collator<br/>Gene vocabulary alignment"]
        Execute["Execute Task<br/>fit/predict/embed/etc."]
    end
    
    subgraph "Post-Execution"
        SaveOutputs["Save Outputs<br/>.h5ad files<br/>Model checkpoints"]
        LogMetrics["Log Metrics<br/>WandB dashboard<br/>Console output"]
        HandleErrors["Error Handling<br/>Exit codes<br/>Requeue on SIGUSR1"]
    end
    
    DevInstall --> ConfigSetup
    ConfigSetup --> DataPrep
    DataPrep --> CheckPython
    
    CheckPython --> InstallPackage
    InstallPackage --> InstallOptional
    InstallOptional --> VerifyInstall
    
    VerifyInstall --> SelectMode
    SelectMode --> LocalExec
    SelectMode --> SLURMExec
    SelectMode --> DockerExec
    SelectMode --> NotebookExec
    
    LocalExec --> LoadConfig
    SLURMExec --> LoadConfig
    DockerExec --> LoadConfig
    NotebookExec --> LoadConfig
    
    LoadConfig --> InitModel
    InitModel --> SetupData
    SetupData --> Execute
    
    Execute --> SaveOutputs
    Execute --> LogMetrics
    Execute --> HandleErrors
    
    style SelectMode fill:#f9f9f9,stroke:#333,stroke-width:2px
    style Execute fill:#f9f9f9,stroke:#333,stroke-width:2px
```

**Deployment Lifecycle**

This diagram illustrates the complete lifecycle of deploying and executing scPRINT-2. The **Pre-Deployment** phase involves development installation (cloning and running `uv sync`), configuring YAML files with Hydra, and preparing data through lamindb initialization and ontology population. The **Installation** phase verifies Python version compatibility (3.10-3.12) ([pyproject.toml:10]()), installs the base package, optionally adds flash attention support with triton ([pyproject.toml:94-96]()), and verifies with `scprint2 --help`. The **Execution** phase offers four modes: local execution via CLI, SLURM batch jobs with automatic requeuing, Docker containerized execution, and direct Python API usage in notebooks. The **Runtime** phase loads configuration through Hydra, initializes the model via `scPRINT2.load_from_checkpoint()` ([scprint2/cli.py:184-186]()), sets up data preprocessing with gene vocabulary alignment ([scprint2/cli.py:187-192]()), and executes the chosen task. The **Post-Execution** phase saves outputs to .h5ad files ([scprint2/cli.py:224-261]()), logs metrics to WandB and console, and handles errors with appropriate exit codes for job requeuing.

**Sources:** [pyproject.toml:10-72](), [scprint2/cli.py:161-331](), [.github/workflows/main.yml:1-59]()

---

## Environment Variable Configuration

The following environment variables control deployment behavior:

| Variable | Purpose | Set By | Default | Reference |
|----------|---------|--------|---------|-----------|
| `NCCL_TIMEOUT` | NCCL communication timeout for DDP | `before_instantiate_classes()` | 32400 (9h) | [scprint2/cli.py:350]() |
| `TORCH_DISTRIBUTED_TIMEOUT` | PyTorch distributed timeout | `before_instantiate_classes()` | 32400 (9h) | [scprint2/cli.py:351]() |
| `PL_TRAINER_STRATEGY_TIMEOUT` | Lightning strategy timeout | `before_instantiate_classes()` | 32400 (9h) | [scprint2/cli.py:352]() |
| `TRITON_CACHE_DIR` | Triton kernel cache directory | SLURM scripts | User-defined | Referenced in submit.sh |

These timeouts are critical for long-running distributed training jobs on HPC clusters where training can exceed standard communication timeouts. The 9-hour timeout ([scprint2/cli.py:25]()) accommodates typical SLURM job durations while allowing sufficient time for gradient synchronization and checkpoint saving.

**Sources:** [scprint2/cli.py:25](), [scprint2/cli.py:343-354](), [scprint2/cli.py:377]()

---

## Package Build Configuration

The build system is configured in `pyproject.toml` with specific inclusion rules:

### Source Distribution (sdist) Includes
- `scprint2/` - Main package code
- `slurm/` - SLURM submission scripts  
- `config/` - Configuration files
- `data/main/TFs.txt` - Transcription factor list

([pyproject.toml:112-117]())

### Wheel Distribution Includes
Identical to sdist ([pyproject.toml:119-125]())

### Excluded from Distributions
All other files in the repository (tests, documentation, notebooks, benchmark data) are excluded from the built package to minimize size.

The build backend uses `hatchling` ([pyproject.toml:128-129]()) which supports modern Python packaging standards (PEP 517/518).

**Sources:** [pyproject.toml:111-129]()

---

## Installation Verification

After installation, verify the deployment:

```bash
# Check package version
python -c "import scprint2; print(scprint2.__version__)"

# Verify CLI entry point
scprint2 --help

# Check available subcommands
scprint2 --help  # Shows: fit, predict, test, validate, embed, gninfer, denoise

# Test GPU availability (if using CUDA)
python -c "import torch; print(f'CUDA available: {torch.cuda.is_available()}')"

# Verify lamindb setup (required for data loading)
python -c "import lamindb as ln; print(f'Lamin instance: {ln.setup.settings.instance}')"
```

Common installation issues:
- **Python version mismatch**: Requires Python 3.10-3.12 ([pyproject.toml:10]())
- **CUDA compatibility**: torch==2.8.0 requires compatible CUDA version
- **Triton installation**: Optional flash attention requires triton==3.4.0 ([pyproject.toml:95]())
- **lamindb initialization**: Must initialize lamindb instance before using data loaders

**Sources:** [pyproject.toml:10](), [pyproject.toml:13](), [pyproject.toml:19](), [pyproject.toml:95]()

---
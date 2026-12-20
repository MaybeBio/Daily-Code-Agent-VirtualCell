# Development

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.github/workflows/main.yml](.github/workflows/main.yml)
- [.github/workflows/release.yml](.github/workflows/release.yml)
- [CONTRIBUTING.md](CONTRIBUTING.md)
- [MANIFEST.in](MANIFEST.in)
- [scprint2/cli.py](scprint2/cli.py)

</details>



This document provides a comprehensive guide for developers contributing to the scPRINT-2 codebase. It covers environment setup, code quality standards, testing practices, continuous integration pipelines, and release procedures.

For information about deploying scPRINT-2 in production environments, see [Deployment](#7). For training models, see [Training](#6). For subsystem-specific development details, see [CI/CD Pipeline](#8.2), [Testing](#8.3), and [Contributing Guidelines](#8.1).

## Development Environment Setup

### Prerequisites

scPRINT-2 requires **Python 3.10-3.12** and uses the `uv` package manager for fast, reproducible dependency resolution. The development workflow is designed for Linux-based systems (Linux, MacOS, BSD).

**Sources:** [CONTRIBUTING.md:27-28]()

### Creating a Development Environment

The project uses a `Makefile` with standardized commands for environment setup:

```bash
# Create virtual environment
make virtualenv

# Activate the environment
source .venv/bin/activate

# Install project in development mode
make install
```

The `virtualenv` target creates a `.venv` directory with all dependencies installed via `uv`. The `install` target sets up the package in editable mode for active development.

**Sources:** [CONTRIBUTING.md:40-47]()

### Forking and Cloning

To contribute to scPRINT-2:

```bash
# Fork on GitHub interface
# Clone your fork
git clone git@github.com:YOUR_GIT_USERNAME/scPRINT-2.git
cd scPRINT-2

# Add upstream remote
git remote add upstream https://github.com/jkobject/scPRINT-2
```

**Sources:** [CONTRIBUTING.md:30-38]()

## Development Workflow

The following diagram illustrates the complete development cycle from local changes to merged contributions:

```mermaid
graph TB
    Fork["Fork Repository<br/>GitHub interface"]
    Clone["git clone<br/>YOUR_FORK"]
    Upstream["git remote add upstream<br/>jkobject/scPRINT-2"]
    
    VirtualEnv["make virtualenv<br/>Create .venv"]
    Install["make install<br/>Editable mode"]
    
    Branch["git checkout -b<br/>my_contribution"]
    
    Edit["Edit source files<br/>VSCode/VIM"]
    
    Format["make fmt<br/>black & isort"]
    Lint["make lint<br/>ruff linter"]
    Test["make test<br/>pytest + coverage"]
    Docs["make docs<br/>Build documentation"]
    
    Commit["git commit<br/>Conventional format"]
    Push["git push origin<br/>my_contribution"]
    PR["Create Pull Request<br/>GitHub interface"]
    
    CI["GitHub Actions CI<br/>main.yml workflow"]
    Review["Developer Review<br/>Code review process"]
    Merge["Merge to main"]
    
    Fork --> Clone
    Clone --> Upstream
    Clone --> VirtualEnv
    VirtualEnv --> Install
    Install --> Branch
    
    Branch --> Edit
    Edit --> Format
    Format --> Lint
    Lint --> Test
    Test --> Docs
    Docs --> Commit
    Commit --> Push
    Push --> PR
    
    PR --> CI
    CI --> Review
    Review --> Merge
```

**Sources:** [CONTRIBUTING.md:30-96]()

## Code Quality Tools

scPRINT-2 enforces strict code quality standards through automated tooling.

### Linting with Ruff

The project uses `ruff` as its primary linter, configured to catch common errors and enforce style guidelines:

```bash
make lint
```

This command runs `ruff` checks on the entire codebase. The CI pipeline executes this on every push and pull request at [.github/workflows/main.yml:49-50]().

**Sources:** [CONTRIBUTING.md:65-67](), [.github/workflows/main.yml:49-50]()

### Code Formatting

Code formatting is handled by `black` and `isort`:

```bash
make fmt
```

This ensures consistent code style across the project. All code must be formatted before committing.

**Sources:** [CONTRIBUTING.md:61-63]()

### Testing Requirements

The test suite must maintain **100% code coverage**. Contributors are expected to add tests for all new functionality:

```bash
make test
```

This command runs `pytest` with coverage reporting. The CI pipeline enforces coverage requirements and uploads results to Codecov at [.github/workflows/main.yml:54-58]().

**Sources:** [CONTRIBUTING.md:69-73](), [.github/workflows/main.yml:51-58]()

## Continuous Integration Pipeline

### CI Workflow Architecture

The following diagram maps the GitHub Actions CI workflow to actual workflow steps:

```mermaid
graph TB
    subgraph "Trigger Events"
        Push["push to main"]
        PR["pull_request to main"]
        Manual["workflow_dispatch"]
    end
    
    subgraph "CI Job (ubuntu-latest, Python 3.11)"
        Checkout["actions/checkout@v4<br/>Fetch repository"]
        FreeDisk["jlumbroso/free-disk-space<br/>Remove Android, .NET, Docker"]
        SetupUV["astral-sh/setup-uv@v3<br/>Install uv package manager"]
        SetupPython["actions/setup-python@v5<br/>Python 3.11"]
        MakeVirtualenv["make virtualenv<br/>Create .venv with uv"]
        MakeLint["make lint<br/>Run ruff linter"]
        MakeTest["make test<br/>pytest + coverage"]
        UploadCov["codecov/codecov-action@v5<br/>Upload coverage report"]
    end
    
    Push --> Checkout
    PR --> Checkout
    Manual --> Checkout
    
    Checkout --> FreeDisk
    FreeDisk --> SetupUV
    SetupUV --> SetupPython
    SetupPython --> MakeVirtualenv
    MakeVirtualenv --> MakeLint
    MakeLint --> MakeTest
    MakeTest --> UploadCov
```

**Sources:** [.github/workflows/main.yml:1-59]()

### Workflow Configuration Details

The CI workflow is defined in [.github/workflows/main.yml:1-59]() with the following key characteristics:

| Configuration | Value | Purpose |
|--------------|-------|---------|
| **Trigger Events** | `push`, `pull_request` to `main`, `workflow_dispatch` | Runs on main branch changes and manual triggers |
| **OS Matrix** | `ubuntu-latest` | Linux-based testing environment |
| **Python Version** | `3.11` | Single version for CI (supports 3.10-3.12 in production) |
| **Fail Fast** | `true` | Stop all jobs on first failure |
| **Disk Space Cleanup** | Android, .NET, Docker images removed | Free ~6GB for testing |
| **Continue on Error** | `false` for lint and test | Strict enforcement of quality gates |

**Sources:** [.github/workflows/main.yml:6-23](), [.github/workflows/main.yml:26-53]()

### Free Disk Space Step

The CI workflow includes a disk space optimization step to accommodate large dependencies:

[.github/workflows/main.yml:26-39]() removes:
- Android SDK tools
- .NET framework
- Haskell toolchain
- Docker images (pre-built)

This frees approximately 6GB of disk space, preventing out-of-space errors during dependency installation and testing.

**Sources:** [.github/workflows/main.yml:26-39]()

## Release Process

### Release Workflow Architecture

```mermaid
graph TB
    subgraph "Release Trigger"
        TagPush["git push origin<br/>v*.*.*"]
        ManualDispatch["workflow_dispatch"]
    end
    
    subgraph "Release Job"
        CheckoutRelease["actions/checkout@v4<br/>fetch-depth: 0"]
        GenChangelog[".github/release_message.sh<br/>Generate changelog"]
        CreateRelease["softprops/action-gh-release@v1<br/>Create GitHub release"]
    end
    
    subgraph "Deploy Job (depends on release)"
        CheckoutDeploy["actions/checkout@v4"]
        SetupUVDeploy["astral-sh/setup-uv@v3"]
        SetupPythonDeploy["actions/setup-python@v5<br/>Python 3.11"]
        BuildPublish["uv build && uv publish<br/>-u __token__ -p POETRY_TOKEN"]
        PyPI["PyPI Package Registry<br/>pip install scprint2"]
    end
    
    TagPush --> CheckoutRelease
    ManualDispatch --> CheckoutRelease
    
    CheckoutRelease --> GenChangelog
    GenChangelog --> CreateRelease
    
    CreateRelease --> CheckoutDeploy
    CheckoutDeploy --> SetupUVDeploy
    SetupUVDeploy --> SetupPythonDeploy
    SetupPythonDeploy --> BuildPublish
    BuildPublish --> PyPI
```

**Sources:** [.github/workflows/release.yml:1-49]()

### Creating a Release

The project uses semantic versioning (`X.Y.Z`) with automated releases triggered by version tags:

```bash
# Make and commit changes
git add .
git commit -m "feat: new feature description"

# Run tests
make test

# Create release tag
make release
# (prompts for version number, e.g., 0.1.1)
```

The `make release` command:
1. Updates `HISTORY.md` with changelog
2. Commits all unstaged changes
3. Creates and pushes a new version tag

**Caution:** The `make release` command commits all unstaged changes automatically.

**Sources:** [CONTRIBUTING.md:121-145]()

### PyPI Publishing

The release workflow at [.github/workflows/release.yml:31-49]() automatically publishes to PyPI when a version tag is pushed:

1. **Release job** creates a GitHub release with auto-generated changelog from [.github/workflows/release.yml:24-25]()
2. **Deploy job** builds the package with `uv build` and publishes with `uv publish` using the `POETRY_TOKEN` secret at [.github/workflows/release.yml:48]()

The PyPI token must be configured as `POETRY_TOKEN` in repository secrets.

**Sources:** [.github/workflows/release.yml:31-49](), [CONTRIBUTING.md:127-130]()

## Makefile Utilities

The project includes a comprehensive Makefile with the following targets:

| Target | Command | Description |
|--------|---------|-------------|
| `help` | `make` or `make help` | Display all available targets |
| `virtualenv` | `make virtualenv` | Create `.venv` virtual environment with `uv` |
| `install` | `make install` | Install project in development mode |
| `fmt` | `make fmt` | Format code with `black` and `isort` |
| `lint` | `make lint` | Run `ruff` linter |
| `test` | `make test` | Run `pytest` with coverage report (requires `lint` first) |
| `watch` | `make watch` | Run tests continuously on file changes |
| `clean` | `make clean` | Remove build artifacts and cache files |
| `release` | `make release` | Create version tag and trigger release |
| `docs` | `make docs` | Build documentation locally |

**Sources:** [CONTRIBUTING.md:98-119]()

## Command-Line Interface Development

The CLI system in scPRINT-2 is implemented through `MyCLI`, a custom subclass of `LightningCLI` that extends PyTorch Lightning's command-line interface.

### CLI Architecture

```mermaid
graph TB
    subgraph "Lightning CLI Base"
        LightningCLI["lightning.pytorch.cli.LightningCLI<br/>Base CLI framework"]
    end
    
    subgraph "Custom CLI Implementation"
        MyCLI["MyCLI<br/>scprint2/cli.py:28-381"]
        AddArguments["add_arguments_to_parser<br/>Lines 36-69"]
        AddSubcommands["_add_subcommands<br/>Lines 71-144"]
        RunSubcommand["_run_subcommand<br/>Lines 146-330"]
    end
    
    subgraph "Subcommand Groups"
        LightningSubcmds["Lightning Subcommands<br/>fit, validate, test, predict"]
        TaskSubcmds["Task Subcommands<br/>embed, gninfer, denoise"]
    end
    
    subgraph "Task Classes"
        Embedder["Embedder<br/>scprint2.tasks"]
        GNInfer["GNInfer<br/>scprint2.tasks"]
        Denoiser["Denoiser<br/>scprint2.tasks"]
    end
    
    subgraph "Configuration"
        EarlyStopping["EarlyStopping<br/>scprint_early_stopping"]
        LRMonitor["LearningRateMonitor<br/>scprint_learning_rate_monitor"]
        TrainingMode["TrainingMode<br/>scprint_training"]
        Timeouts["TIMEOUT = 3600 * 9<br/>9-hour distributed training"]
    end
    
    LightningCLI --> MyCLI
    MyCLI --> AddArguments
    MyCLI --> AddSubcommands
    MyCLI --> RunSubcommand
    
    AddArguments --> EarlyStopping
    AddArguments --> LRMonitor
    AddArguments --> TrainingMode
    AddArguments --> Timeouts
    
    AddSubcommands --> LightningSubcmds
    AddSubcommands --> TaskSubcmds
    
    TaskSubcmds --> Embedder
    TaskSubcmds --> GNInfer
    TaskSubcmds --> Denoiser
    
    RunSubcommand --> TaskSubcmds
```

**Sources:** [scprint2/cli.py:1-381]()

### Parameter Linking

The CLI implements automatic parameter linking between data loader and model components at [scprint2/cli.py:52-65]():

- `data.genes_dict` → `model.genes`
- `data.decoders` → `model.label_decoders`
- `data.labels_hierarchy` → `model.labels_hierarchy`
- `data.n_bins` → `model.n_input_bins`
- `data.classes` → `model.classes`
- `data.organisms` → `model.organisms`

This ensures consistency between data preprocessing and model expectations.

**Sources:** [scprint2/cli.py:52-65]()

### Task Subcommands

Three primary task subcommands are defined at [scprint2/cli.py:24]():

```python
TASKS = [("embed", Embedder), ("gninfer", GNInfer), ("denoise", Denoiser)]
```

Each task subcommand:
1. Requires `--ckpt_path` for model checkpoint
2. Requires `--output_filename` for results
3. Requires `--adata` for input AnnData file
4. Optionally accepts `--species` if not in AnnData metadata
5. Loads model with `scPRINT2.load_from_checkpoint()` at [scprint2/cli.py:184-186]()
6. Preprocesses data with `Preprocessor` at [scprint2/cli.py:174-181]()
7. Executes task-specific inference
8. Saves results to specified output path

**Sources:** [scprint2/cli.py:95-144](), [scprint2/cli.py:160-330]()

### Distributed Training Timeout Configuration

The CLI automatically sets environment variables for long-running distributed jobs at [scprint2/cli.py:343-354]():

```python
TIMEOUT = 3600 * 9  # 9 hours in seconds
os.environ["NCCL_TIMEOUT"] = str(TIMEOUT)
os.environ["TORCH_DISTRIBUTED_TIMEOUT"] = str(TIMEOUT)
os.environ["PL_TRAINER_STRATEGY_TIMEOUT"] = str(TIMEOUT)
```

This applies when using DDP or FSDP strategies, preventing premature timeout during large-scale pretraining.

**Sources:** [scprint2/cli.py:25](), [scprint2/cli.py:343-354]()

## Commit Conventions

scPRINT-2 uses [Conventional Commits](https://www.conventionalcommits.org/en/v1.0.0/) for standardized commit messages:

**Format:** `<type>(<scope>): <description> [emoji]`

**Common types:**
- `feat`: New feature
- `fix`: Bug fix
- `docs`: Documentation changes
- `test`: Test additions or modifications
- `refactor`: Code refactoring without behavior changes
- `chore`: Maintenance tasks

**Example:**
```bash
git commit -m "feat(cli): add timeout configuration for distributed training 🚀"
git commit -m "fix(preprocessing): handle missing gene embeddings"
git commit -m "docs(tutorial): update denoising example"
```

Emojis are optional but encouraged for visual clarity in commit logs.

**Sources:** [CONTRIBUTING.md:82-86]()

## Package Manifest

The package distribution is controlled by `MANIFEST.in`, which specifies included files:

```
include LICENSE
include HISTORY.md
include Containerfile
graft tests
graft scprint2
```

The `graft` directive recursively includes all files in specified directories, ensuring test files and source code are bundled in source distributions.

**Sources:** [MANIFEST.in:1-6]()

## Development Best Practices

### Before Submitting a Pull Request

1. **Run all quality checks:**
   ```bash
   make fmt
   make lint
   make test
   ```

2. **Verify 100% coverage:** The test report must show complete code coverage for new additions.

3. **Build documentation:**
   ```bash
   make docs
   ```
   Ensure new features are documented.

4. **Test CLI commands:** If modifying CLI functionality, manually test relevant subcommands.

**Sources:** [CONTRIBUTING.md:61-79]()

### Continuous Development

The `watch` target enables test-driven development:

```bash
make watch
```

This runs tests automatically whenever source files change, providing immediate feedback during development.

**Sources:** [CONTRIBUTING.md:112]()

### Version Control Tracking

The CLI attempts to track git commit hashes for submodules at [scprint2/cli.py:339-342]():

```python
simpler_f_hash = os.system("cd ../simpler_flash && git rev-parse HEAD")
scdata_v = os.system("cd ../scdataloader && git rev-parse HEAD")
```

This helps with reproducibility by logging exact dependency versions during training runs.

**Sources:** [scprint2/cli.py:337-342]()

## Related Documentation

For deployment procedures, see [Deployment](#7). For specific subsystem details:
- Contribution workflow details: [Contributing Guidelines](#8.1)
- Detailed CI/CD pipeline documentation: [CI/CD Pipeline](#8.2)
- Testing framework and practices: [Testing](#8.3)

---
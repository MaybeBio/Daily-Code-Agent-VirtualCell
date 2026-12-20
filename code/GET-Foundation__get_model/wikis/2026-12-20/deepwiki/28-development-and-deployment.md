# Development and Deployment

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
- [Dockerfile](Dockerfile)
- [MANIFEST.in](MANIFEST.in)
- [env.yml](env.yml)
- [env_osx.yml](env_osx.yml)
- [get_model/config/__init__.py](get_model/config/__init__.py)
- [pyproject.toml](pyproject.toml)

</details>



This document covers the development environment setup, build system configuration, testing infrastructure, and deployment strategies for the GET (General Expression Transformer) foundation model. It provides technical details for developers contributing to the codebase and for deploying the model in production environments.

For information about model training and inference workflows, see [Training and Inference](#5). For configuration management details, see [Configuration System](#6).

## Build System and Package Configuration

The GET model uses a modern Python packaging system based on `pyproject.toml` with setuptools as the build backend. The package configuration supports both core functionality and optional development dependencies.

### Project Structure and Dependencies

```mermaid
graph TB
    subgraph "Build System"
        PT["pyproject.toml"]
        SB["setuptools build backend"]
        MI["MANIFEST.in"]
    end
    
    subgraph "Core Dependencies"
        TF["torch + lightning"]
        HC["hydra-core"]
        ZR["zarr storage"]
        GC["gcell external package"]
        ML["minlora adaptation"]
    end
    
    subgraph "Development Dependencies" 
        TS["pytest testing"]
        LT["pre-commit linting"]
        DC["sphinx documentation"]
        TP["mypy type checking"]
        JB["jupyter notebooks"]
    end
    
    subgraph "Bioinformatics Tools"
        BT["bedtools"]
        HT["htslib"]
        SC["scanpy + snapatac2"]
        PR["pyranges"]
    end
    
    PT --> SB
    MI --> SB
    PT --> TF
    PT --> HC
    PT --> ZR
    PT --> GC
    PT --> ML
    PT --> TS
    PT --> LT
    PT --> DC
    PT --> TP
    PT --> JB
    PT --> BT
    PT --> HT
    PT --> SC
    PT --> PR
```

The package configuration defines three main dependency groups:

| Dependency Group | Purpose | Key Components |
|------------------|---------|----------------|
| Core | Essential runtime dependencies | `torch`, `lightning`, `hydra-core`, `zarr`, `numpy` |
| Development (`dev`) | Development tools and testing | `pytest`, `sphinx`, `mypy`, `pre-commit` |
| Tutorial (`tutorial`) | Notebook and analysis tools | `jupyter`, `scanpy`, `snapatac2`, `scikit-misc` |

Sources: [pyproject.toml:23-76]()

### Package Structure and Distribution

The package uses setuptools with specific configuration for including YAML configuration files and excluding test packages:

```mermaid
graph LR
    subgraph "Package Discovery"
        PF["setuptools.packages.find"]
        IN["include: get_model*"]
        EX["exclude: test*"]
    end
    
    subgraph "Package Data"
        PD["setuptools.package-data"]
        YF["*.yaml config files"]
        JF["*.json files"]
    end
    
    subgraph "Distribution"
        WH["wheel target"]
        EI["egg-info"]
        BD["build directory"]
    end
    
    PF --> IN
    PF --> EX
    PD --> YF
    PD --> JF
    IN --> WH
    YF --> WH
    BD --> WH
```

Sources: [pyproject.toml:81-94](), [MANIFEST.in:1-2](), [.gitignore:9-10]()

## Environment Setup

### Docker Development Environment

The primary development environment uses Docker with micromamba for package management and CUDA support for GPU-accelerated training:

```mermaid
graph TD
    subgraph "Base Image"
        MB["mambaorg/micromamba:2-cuda12.5.1-ubuntu24.04"]
    end
    
    subgraph "System Dependencies"
        GCC["gcc + gxx compilers"]
        SSH["openssh client"]
        GT["git"]
    end
    
    subgraph "Environment Setup"
        EY["env.yml conda environment"]
        MM["micromamba install"]
        CC["conda clean"]
    end
    
    subgraph "Development Tools"
        VS["vscode installation"]
        AC["aws cli"]
        CR["cursor editor"]
    end
    
    subgraph "Runtime Configuration"
        PT["PATH environment"]
        MU["MAMBA_USER permissions"]
        KH["SSH known_hosts"]
    end
    
    MB --> GCC
    MB --> SSH  
    MB --> GT
    GCC --> EY
    SSH --> KH
    EY --> MM
    MM --> CC
    CC --> VS
    VS --> AC
    AC --> CR
    CR --> PT
    KH --> MU
```

The Docker setup process follows these key steps:

1. **Base Environment**: Uses micromamba with CUDA 12.5.1 support on Ubuntu 24.04
2. **System Tools**: Installs compilers, git, and SSH for development workflow  
3. **Conda Environment**: Creates environment from `env.yml` with bioinformatics dependencies
4. **Development Tools**: Adds VS Code, AWS CLI, and Cursor editor for development
5. **Permissions**: Configures user permissions and SSH access

Sources: [Dockerfile:1-54]()

### Conda Environment Configuration

The project provides conda environment files for different platforms with bioinformatics-specific dependencies:

```mermaid
graph LR
    subgraph "Environment Files"
        EY["env.yml (Linux)"]
        EO["env_osx.yml (macOS)"]
    end
    
    subgraph "Channels"
        BC["bioconda"]
        CF["conda-forge"] 
        DF["defaults"]
    end
    
    subgraph "Core Tools"
        PY["python=3.12"]
        BT["bedtools"]
        HT["htslib"]
        UT["wget + gawk"]
    end
    
    subgraph "Analysis Packages"
        SC["scanpy"]
        SA["snapatac2"]
        JP["jupyter"]
        GM["get_model from git"]
    end
    
    EY --> BC
    EO --> BC
    BC --> CF
    CF --> DF
    DF --> PY
    PY --> BT
    BT --> HT
    HT --> UT
    UT --> SC
    SC --> SA
    SA --> JP
    JP --> GM
```

Key environment differences:

| Platform | File | Specific Dependencies |
|----------|------|---------------------|
| Linux | `env.yml` | `r-pcalg`, `notebook` |
| macOS | `env_osx.yml` | Minimal bioinformatics stack |

Sources: [env.yml:1-20](), [env_osx.yml:1-17]()

## Development Tools and Dependencies

### Code Quality and Testing Infrastructure

The development workflow integrates multiple tools for code quality, testing, and documentation:

```mermaid
graph TB
    subgraph "Testing Framework"
        PT["pytest"]
        PC["pytest-cov coverage"]
        PM["pytest-mock"]
        PA["pytest-asyncio"]
    end
    
    subgraph "Code Quality"
        RF["ruff linting"]
        MT["mypy type checking"]
        PR["pre-commit hooks"]
    end
    
    subgraph "Documentation"
        SP["sphinx"]
        RT["sphinx-rtd-theme"]
        MP["myst-parser"]
        AT["sphinx-autodoc-typehints"]
        NB["nbsphinx notebooks"]
    end
    
    subgraph "Version Management"
        SS["setuptools_scm"]
        TC["towncrier changelog"]
    end
    
    PT --> PC
    PC --> PM
    PM --> PA
    RF --> MT
    MT --> PR
    SP --> RT
    RT --> MP
    MP --> AT
    AT --> NB
    SS --> TC
```

### Testing Configuration

The pytest configuration in `pyproject.toml` defines testing behavior and coverage reporting:

| Configuration | Value | Purpose |
|---------------|-------|---------|
| `testpaths` | `["./tests"]` | Test directory location |
| `addopts` | `--import-mode=importlib` | Import handling |
| `xfail_strict` | `true` | Strict handling of expected failures |
| `data_file` | `test-data/coverage` | Coverage data location |
| `source_pkgs` | `["gcell"]` | Coverage source packages |

Sources: [pyproject.toml:106-136]()

### Code Formatting and Linting

Ruff is configured for comprehensive code quality checks:

```mermaid
graph LR
    subgraph "Ruff Configuration"
        SRC["src = ['./']"]
        FMT["docstring-code-format"]
    end
    
    subgraph "Lint Rules"
        EF["E/F/W pycodestyle"]
        UP["UP pyupgrade"]
        IS["I isort"]
        TCH["TCH type checking"]
        PTH["PTH pathlib"]
        PT["PT pytest"]
    end
    
    subgraph "Import Management"
        KF["known-first-party: get_model"]
        IC["ICN import conventions"]
        TI["TID251 banned imports"]
    end
    
    SRC --> FMT
    FMT --> EF
    EF --> UP
    UP --> IS
    IS --> TCH
    TCH --> PTH
    PTH --> PT
    PT --> KF
    KF --> IC
    IC --> TI
```

Sources: [pyproject.toml:137-167]()

## Development Workflow

### Version Control and Build Artifacts

The `.gitignore` configuration excludes development artifacts and sensitive data:

```mermaid
graph TB
    subgraph "Build Artifacts"
        PC["__pycache__"]
        EI["get_model.egg-info"]
        BD["build directory"]
        CK["*.ckpt checkpoints"]
        PT["*.pth model weights"]
    end
    
    subgraph "Runtime Files"
        LG["logs + wandb"]
        OP["outputs/"]
        MR["multirun"]
        EX["experiments"]
    end
    
    subgraph "Data Files"
        ZR["*.zarr archives"]
        TS["test data"]
        BM["benchmark results"]
        TD["tutorial data"]
    end
    
    subgraph "Scripts and Configs"
        SH["*.sh scripts"]
        YM["*.yaml configs"]
        TXT["*.txt logs"]
    end
    
    PC --> BD
    EI --> BD
    BD --> CK
    CK --> PT
    LG --> OP
    OP --> MR
    MR --> EX
    ZR --> TS
    TS --> BM
    BM --> TD
    SH --> YM
    YM --> TXT
```

This configuration ensures that:
- Generated files and build artifacts are not tracked
- Large data files and model weights are excluded
- Runtime logs and experiment outputs are ignored
- Development-specific scripts remain local

Sources: [.gitignore:1-56]()

### Documentation and Release Management

The project uses Sphinx for documentation with towncrier for changelog management:

| Tool | Purpose | Configuration |
|------|---------|---------------|
| Sphinx | API documentation | RTD theme, autodoc, myst-parser |
| towncrier | Changelog generation | Fragment-based release notes |
| nbsphinx | Notebook integration | Tutorial documentation |

The towncrier configuration supports multiple fragment types for organized release notes:

- `bugfix`: Bug fixes
- `feature`: New features  
- `doc`: Documentation updates
- `performance`: Performance improvements
- `breaking`: Breaking changes
- `dev`: Development process changes

Sources: [pyproject.toml:168-197]()

## Testing Infrastructure

### Test Organization

The testing system uses pytest with comprehensive coverage and mock support. Test organization follows standard Python practices:

```mermaid
graph TB
    subgraph "Test Structure"
        TR["./tests/ root"]
        TF["test files"]
        TD["test data"]
        COV["coverage reporting"]
    end
    
    subgraph "Test Types"
        UT["unit tests"]
        IT["integration tests"] 
        DT["doctest modules"]
        AT["async tests"]
    end
    
    subgraph "Coverage Analysis"
        SRC["source: get_model"]
        OMT["omit: tests/*"]
        XML["coverage.xml output"]
        RPT["coverage reports"]
    end
    
    TR --> TF
    TF --> TD
    TD --> COV
    UT --> IT
    IT --> DT
    DT --> AT
    SRC --> OMT
    OMT --> XML
    XML --> RPT
```

### Test Execution and Coverage

Test execution supports multiple modes with strict configuration:

| Setting | Value | Impact |
|---------|-------|--------|
| `strict-markers` | enabled | Prevents undefined test markers |
| `doctest-modules` | enabled | Tests code examples in docstrings |
| `import-mode` | `importlib` | Modern import handling |
| `xfail_strict` | `true` | Expected failures must actually fail |

Sources: [pyproject.toml:106-118]()

## Deployment Strategies

### Container-Based Deployment

The Docker environment supports both development and production deployment scenarios:

```mermaid
graph LR
    subgraph "Development Deployment"
        DD["Docker development"]
        VS["VS Code integration"]
        JP["Jupyter access"]
        GB["GPU support"]
    end
    
    subgraph "Production Deployment"
        CI["Container images"]
        AW["AWS deployment"]
        SC["Scalable inference"]
        MD["Model serving"]
    end
    
    subgraph "Environment Management"
        CM["conda/mamba"]
        PY["Python 3.12"]
        CU["CUDA 12.5.1"]
        BT["bioinformatics tools"]
    end
    
    DD --> VS
    VS --> JP
    JP --> GB
    CI --> AW
    AW --> SC
    SC --> MD
    CM --> PY
    PY --> CU
    CU --> BT
```

The container environment provides:

1. **Development Features**: VS Code, Cursor editor, Jupyter notebooks
2. **Production Readiness**: CUDA support, optimized dependencies
3. **Cloud Integration**: AWS CLI for cloud deployment
4. **Bioinformatics Stack**: bedtools, htslib, and analysis packages

### Package Distribution

The package supports multiple installation methods:

| Method | Command | Use Case |
|--------|---------|----------|
| Development | `pip install -e .` | Local development |
| Git Install | `pip install git+https://github.com/...` | Direct from repository |
| Conda Environment | `conda env create -f env.yml` | Complete environment |
| Docker | `docker build -t get_model .` | Containerized deployment |

Sources: [Dockerfile:1-54](), [env.yml:17-19](), [pyproject.toml:1-197]()

---
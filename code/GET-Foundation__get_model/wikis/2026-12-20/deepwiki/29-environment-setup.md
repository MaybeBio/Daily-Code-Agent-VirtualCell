# Environment Setup

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Dockerfile](Dockerfile)
- [env.yml](env.yml)
- [env_osx.yml](env_osx.yml)

</details>



## Purpose and Scope

This document covers the development environment setup for the GET (General Expression Transformer) foundation model repository. It provides instructions for setting up both Docker-based and local conda environments, including all necessary dependencies for genomics data processing, model training, and development tools.

For information about running training and inference workflows after environment setup, see [Training and Inference](#5). For testing infrastructure and validation procedures, see [Testing](#8.2).

## Environment Options Overview

The GET model repository supports two primary environment setup approaches: Docker containerization for consistent cross-platform development and local conda environments for native performance.

**Environment Selection Diagram**
```mermaid
flowchart TD
    Start["Environment Setup"] --> Choice{"Choose Setup Method"}
    
    Choice --> Docker["Docker Environment"]
    Choice --> Conda["Local Conda Environment"]
    
    Docker --> DockerBuild["docker build"]
    Docker --> DockerRun["docker run"]
    
    Conda --> Platform{"Platform"}
    Platform --> Linux["Linux/WSL"]
    Platform --> macOS["macOS"]
    
    Linux --> EnvYml["env.yml"]
    macOS --> EnvOsxYml["env_osx.yml"]
    
    EnvYml --> CondaCreate["micromamba env create"]
    EnvOsxYml --> CondaCreate
    
    DockerRun --> Ready["Development Ready"]
    CondaCreate --> Ready
    
    Ready --> VSCode["VS Code / Cursor"]
    Ready --> Jupyter["Jupyter Notebooks"]
    Ready --> Training["Model Training"]
```

Sources: [Dockerfile:1-54](), [env.yml:1-20](), [env_osx.yml:1-17]()

## Docker Environment

The Docker environment provides a fully configured development setup with CUDA support, development tools, and all required dependencies pre-installed.

### Base Image and Core Setup

The Docker environment uses `mambaorg/micromamba:2-cuda12.5.1-ubuntu24.04` as the base image, providing CUDA 12.5.1 support on Ubuntu 24.04 with the micromamba package manager.

**Docker Container Architecture**
```mermaid
graph TB
    BaseImage["mambaorg/micromamba:2-cuda12.5.1-ubuntu24.04"]
    
    subgraph "System Dependencies"
        Git["git"]
        SSH["openssh"]
        Compilers["gcc, gxx, libgcc-ng"]
    end
    
    subgraph "Environment Installation"
        EnvYml["env.yml"]
        MicromambaInstall["micromamba install"]
    end
    
    subgraph "Development Tools"
        VSCode["VS Code"]
        Cursor["Cursor Editor"]
        AWS["AWS CLI"]
    end
    
    subgraph "Python Environment"
        Python312["python=3.12"]
        Bioinformatics["bedtools, htslib, snapatac2"]
        GetModel["get_model package"]
        Jupyter["jupyter, notebook"]
    end
    
    BaseImage --> Git
    BaseImage --> SSH
    BaseImage --> Compilers
    
    Git --> EnvYml
    SSH --> EnvYml
    Compilers --> EnvYml
    
    EnvYml --> MicromambaInstall
    MicromambaInstall --> Python312
    MicromambaInstall --> Bioinformatics
    MicromambaInstall --> GetModel
    MicromambaInstall --> Jupyter
    
    MicromambaInstall --> VSCode
    MicromambaInstall --> Cursor
    MicromambaInstall --> AWS
```

Sources: [Dockerfile:1-15]()

### System Dependencies Installation

The Docker setup installs essential system dependencies before setting up the Python environment:

| Component | Purpose | Installation Method |
|-----------|---------|-------------------|
| `git` | Version control and package installation | `micromamba install` |
| `openssh` | SSH connectivity for GitHub access | `micromamba install` |
| `gcc`, `gxx` | C/C++ compilation for native extensions | `micromamba install` |
| `libgcc-ng` | GNU C library support | `micromamba install` |

SSH is configured for GitHub access with host key verification: [Dockerfile:7-10]()

Sources: [Dockerfile:5-13]()

### Development Tools Integration

The Docker environment includes integrated development tools:

**VS Code Installation**: Downloads and installs the latest stable VS Code for Linux, providing a full IDE experience within the container [Dockerfile:29-35]().

**AWS CLI Integration**: Installs AWS CLI v2 for cloud resource management and model artifact storage [Dockerfile:37-43]().

**Cursor Editor**: Installs the Cursor AI-powered editor for enhanced development productivity [Dockerfile:46-50]().

The `PATH` environment variable is configured to include all installed tools: [Dockerfile:52]()

Sources: [Dockerfile:29-53]()

## Conda Environment Setup

Local conda environments provide platform-specific setups optimized for direct hardware access and performance.

### Environment Configuration Files

The repository provides two conda environment specifications:

**Linux/WSL Environment** (`env.yml`):
- Targets Linux systems and Windows Subsystem for Linux
- References the main GET Foundation repository
- Includes complete bioinformatics toolchain

**macOS Environment** (`env_osx.yml`):
- Optimized for macOS systems
- References alternative repository branch
- Excludes R-based dependencies that may have compatibility issues

**Environment Dependencies Comparison**
```mermaid
graph LR
    subgraph "Common Dependencies"
        Python["python=3.12"]
        Snapatac2["snapatac2"]
        Bedtools["bedtools"]
        Htslib["htslib"]
        Jupyter["jupyter"]
        Wget["wget"]
        Gawk["gawk"]
        Pip["pip"]
    end
    
    subgraph "Linux-Specific (env.yml)"
        RPcalg["r-pcalg"]
        GetFoundation["GET-Foundation/get_model"]
        Scanpy1["scanpy>=1.10 (pip)"]
    end
    
    subgraph "macOS-Specific (env_osx.yml)"
        Scanpy2["scanpy (conda)"]
        FuxiaRepo["fuxialexander/get_model"]
    end
    
    Python --> RPcalg
    Python --> GetFoundation
    Python --> Scanpy1
    
    Python --> Scanpy2
    Python --> FuxiaRepo
```

Sources: [env.yml:1-20](), [env_osx.yml:1-17]()

### Core Dependencies

Both environments share essential dependencies for genomics data processing:

| Package | Version | Purpose | Channel |
|---------|---------|---------|---------|
| `python` | 3.12 | Core runtime | conda-forge |
| `snapatac2` | latest | Single-cell ATAC-seq analysis | bioconda |
| `bedtools` | latest | Genomic interval operations | bioconda |
| `htslib` | latest | High-throughput sequencing data | bioconda |
| `jupyter` | latest | Interactive development | conda-forge |
| `wget` | latest | Data download utilities | conda-forge |
| `gawk` | latest | Text processing | conda-forge |

Sources: [env.yml:6-16](), [env_osx.yml:6-14]()

### Platform-Specific Differences

**Linux Environment Additions**:
- `r-pcalg`: R package for causal inference in genomics [env.yml:11]()
- `scanpy>=1.10`: Installed via pip for latest features [env.yml:19]()
- Repository: `GET-Foundation/get_model@master` [env.yml:18]()

**macOS Environment Modifications**:
- `scanpy`: Installed via conda for better macOS compatibility [env_osx.yml:8]()
- Repository: `fuxialexander/get_model@master` [env_osx.yml:16]()
- Excludes R dependencies that may have compilation issues on macOS

Sources: [env.yml:11-19](), [env_osx.yml:8-16]()

## Environment Installation Process

### Docker Environment

1. **Build Container**: 
   ```bash
   docker build -t get_model .
   ```

2. **Run Container**:
   ```bash
   docker run -it --gpus all get_model
   ```

### Conda Environment

1. **Create Environment**:
   ```bash
   # Linux/WSL
   micromamba env create -f env.yml
   
   # macOS
   micromamba env create -f env_osx.yml
   ```

2. **Activate Environment**:
   ```bash
   micromamba activate get
   ```

**Environment Activation Flow**
```mermaid
sequenceDiagram
    participant User
    participant Micromamba
    participant Environment
    participant GetModel
    
    User->>Micromamba: micromamba env create -f env.yml
    Micromamba->>Environment: Create 'get' environment
    Environment->>Environment: Install python=3.12
    Environment->>Environment: Install bioconda packages
    Environment->>GetModel: pip install get_model from GitHub
    GetModel->>Environment: Package installed
    Environment->>Micromamba: Environment ready
    Micromamba->>User: Environment created
    
    User->>Micromamba: micromamba activate get
    Micromamba->>User: Environment activated
```

Sources: [env.yml:1-20](), [env_osx.yml:1-17]()

## Package Installation Details

The GET model package is installed directly from GitHub repositories as the final step in environment setup. This ensures the latest compatible version is always used.

**Installation Specifications**:
- **Linux**: `git+https://github.com/GET-Foundation/get_model.git@master` [env.yml:18]()
- **macOS**: `git+https://github.com/fuxialexander/get_model.git@master` [env_osx.yml:16]()

The package installation includes all core GET model components, training infrastructure, and analysis tools required for development and research workflows.

Sources: [env.yml:17-19](), [env_osx.yml:15-16]()

---
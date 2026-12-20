# Project Structure

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
- [MANIFEST.in](MANIFEST.in)
- [get_model/__init__.py](get_model/__init__.py)
- [get_model/config/__init__.py](get_model/config/__init__.py)
- [get_model/dataset/__init__.py](get_model/dataset/__init__.py)
- [pyproject.toml](pyproject.toml)

</details>



This document provides an overview of the repository structure, key packages, and development setup for the GET (General Expression Transformer) foundation model. It covers the physical organization of code, build system configuration, and development environment setup.

For information about the logical system architecture and component relationships, see [Architecture](#2). For details about specific model components, see [Model System](#4).

## Repository Layout

The GET model repository follows a standard Python package structure with specialized directories for genomic data processing and model configurations.

```mermaid
graph TD
    ROOT["get_model/"] --> CORE["get_model/"]
    ROOT --> CONFIG["get_model/config/"]
    ROOT --> DATASET["get_model/dataset/"]
    ROOT --> DATA["data/"]
    ROOT --> TUTORIALS["tutorials/"]
    ROOT --> TEST["test/"]
    ROOT --> BUILD["build/"]
    ROOT --> BENCHMARK["benchmark/"]
    
    CORE --> MODELS["model modules"]
    CORE --> TRAINING["training modules"]
    CORE --> UTILS["utility modules"]
    
    CONFIG --> YAML["*.yaml configs"]
    CONFIG --> HYDRA["Hydra configurations"]
    
    DATASET --> LOADERS["dataset loaders"]
    DATASET --> COLLATE["collation functions"]
    
    DATA --> ZARR["*.zarr archives"]
    DATA --> MOTIFS["motif files"]
    DATA --> METADATA["cell_type_*.txt"]
    DATA --> GENOMIC["genomic resources"]
    
    TUTORIALS --> NOTEBOOKS["*.ipynb"]
    TUTORIALS --> EXAMPLES["example data"]
    
    TEST --> TESTDATA["test data"]
    TEST --> FIXTURES["test fixtures"]
    
    BUILD --> EGG["get_model.egg-info/"]
    BUILD --> DIST["distribution files"]
```

**Sources**: [.gitignore:1-56](), [pyproject.toml:84-90](), [get_model/__init__.py:1](), [get_model/config/__init__.py:1](), [get_model/dataset/__init__.py:1]()

## Core Package Structure

The main `get_model` package contains the core functionality organized into logical modules that correspond to the system components described in the architectural overview.

```mermaid
graph LR
    subgraph "get_model Package"
        BASE["get_model/"]
        
        BASE --> MODEL["model/"]
        BASE --> DATASET["dataset/"]
        BASE --> CONFIG["config/"]
        BASE --> RUN["run_*.py scripts"]
        
        MODEL --> GETMODEL["BaseGETModel"]
        MODEL --> TRANSFORMER["GETTransformer"]  
        MODEL --> HEADS["task heads"]
        MODEL --> POOLING["pooling modules"]
        
        DATASET --> REGIONDATASET["RegionDataset"]
        DATASET --> REGIONMOTIFDATASET["RegionMotifDataset"]
        DATASET --> COLLATE["collate_fn"]
        DATASET --> DATAMODULE["GETDataModule"]
        
        CONFIG --> MODELCONF["model configs"]
        CONFIG --> DATACONF["dataset configs"]
        CONFIG --> TRAINCONF["training configs"]
        
        RUN --> RUNREGION["run_region.py"]
        RUN --> RUNMPRA["run_mpra.py"]
        RUN --> RUNEVERYTHING["run_everything.py"]
    end
```

**Sources**: [pyproject.toml:84-90](), [.gitignore:10-11]()

## Build System and Dependencies

The project uses a modern Python packaging setup with `pyproject.toml` configuration and setuptools as the build backend.

### Core Dependencies

| Category | Key Dependencies | Purpose |
|----------|-----------------|---------|
| **Deep Learning** | `torch`, `lightning`, `torchmetrics` | Model training and inference |
| **Data Processing** | `zarr<3`, `numpy<2.3`, `pandas>=2.3` | Genomic data handling |
| **Configuration** | `hydra-core`, `omegaconf` | Configuration management |
| **Genomics** | `pyranges`, `gcell` | Genomic interval operations |
| **Utilities** | `einops`, `timm`, `tqdm` | Tensor operations and utilities |

### Development Dependencies

The project includes comprehensive development tooling:

```mermaid
graph TB
    subgraph "Development Environment"
        TESTING["Testing"]
        DOCS["Documentation"]  
        LINTING["Code Quality"]
        NOTEBOOKS["Tutorials"]
    end
    
    TESTING --> PYTEST["pytest>=7.0.0"]
    TESTING --> COVERAGE["pytest-cov>=4.0.0"]
    TESTING --> MOCK["pytest-mock>=3.10.0"]
    
    DOCS --> SPHINX["sphinx>=7.0.0"]
    DOCS --> RTD["sphinx-rtd-theme>=1.3.0"]
    DOCS --> MYST["myst-parser>=2.0.0"]
    
    LINTING --> MYPY["mypy>=1.0.0"] 
    LINTING --> PRECOMMIT["pre-commit>=3.0.0"]
    
    NOTEBOOKS --> JUPYTER["jupyter"]
    NOTEBOOKS --> IPYKERNEL["ipykernel"]
    NOTEBOOKS --> SCANPY["scanpy"]
```

**Sources**: [pyproject.toml:23-76]()

## Configuration System Structure

The configuration system uses Hydra for hierarchical configuration management, with YAML files organized by functionality.

### Configuration Architecture

| Configuration Type | Location | Purpose |
|-------------------|----------|---------|
| **Model Configs** | `get_model/config/model/` | Architecture parameters, task settings |
| **Dataset Configs** | `get_model/config/dataset/` | Data loading, preprocessing options |
| **Training Configs** | `get_model/config/training/` | Optimization, callbacks, machine settings |
| **Base Configs** | `get_model/config/` | Default compositions and overrides |

The build system includes configuration files in the package distribution:

**Sources**: [pyproject.toml:89-90](), [MANIFEST.in:1-2]()

## Data Directory Structure

The `data/` directory contains genomic resources and preprocessed datasets that are excluded from version control but essential for model operation.

### Data Organization

```mermaid
graph TD
    DATA["data/"] --> ZARR["*.zarr archives"]
    DATA --> MOTIFS["Motif Resources"]
    DATA --> CELLTYPES["Cell Type Metadata"]
    DATA --> GENOMIC["Genomic Intervals"]
    DATA --> VARIANTS["Variant Annotations"]
    
    ZARR --> HG38["hg38.zarr"]
    
    MOTIFS --> CONSENSUS["consensus_pwms.meme"]
    MOTIFS --> SYMBOLS["motif_symbol.txt"]
    MOTIFS --> CLUSTERS["motif_cluster.txt"]
    MOTIFS --> ANNOT["motif_annot.tsv"]
    
    CELLTYPES --> PRETRAIN["cell_type_pretrain*.txt"]
    CELLTYPES --> EXP["cell_type_pretrain_exp.txt"]
    
    GENOMIC --> LOOPS["loops/"]
    GENOMIC --> TADS["TADs/"]
    
    VARIANTS --> UKBB["ukbb_variants.hg19.tsv.bgz"]
```

**Sources**: [.gitignore:11-20](), [.gitignore:27-28]()

## Development Workflow Structure

The repository includes several directories and files that support development workflows:

### Build and Test Artifacts

| Directory | Purpose | Version Control |
|-----------|---------|-----------------|
| `build/` | Build artifacts and distributions | Excluded |
| `get_model.egg-info/` | Package metadata | Excluded |
| `test/` | Test data and fixtures | Partially excluded |
| `logs/`, `outputs/` | Training outputs | Excluded |
| `wandb/` | Experiment tracking | Excluded |

### Tutorial and Documentation

The `tutorials/` directory contains Jupyter notebooks and example data files that demonstrate model usage but are excluded from version control to keep the repository size manageable.

**Sources**: [.gitignore:1-56](), [pyproject.toml:67-75]()

This project structure supports the modular architecture described in the system overview, with clear separation between core functionality, configuration management, data processing, and development workflows. The build system and dependency management are designed to handle the complex requirements of genomic deep learning while maintaining reproducibility and ease of development.

---
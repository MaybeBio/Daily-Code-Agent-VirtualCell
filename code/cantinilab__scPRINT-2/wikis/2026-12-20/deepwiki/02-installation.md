# Installation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Dockerfile](Dockerfile)
- [HISTORY.md](HISTORY.md)
- [figures/nice_umap_explain.ipynb](figures/nice_umap_explain.ipynb)
- [pyproject.toml](pyproject.toml)
- [scprint2/VERSION](scprint2/VERSION)
- [uv.lock](uv.lock)

</details>



This page provides detailed instructions for installing scPRINT-2, including system requirements, dependency management, and post-installation configuration. For information about running your first tasks with scPRINT-2, see [Quick Start Guide](#2.2). For development environment setup and contribution workflows, see [Development](#8).

---

## System Requirements

scPRINT-2 requires a specific environment configuration to operate correctly:

### Python Version

scPRINT-2 supports Python **3.10, 3.11, and 3.12** (up to but not including 3.13). This constraint is enforced at the package level.

**Sources:** [pyproject.toml:10]()

### Hardware Requirements

| Component | Minimum | Recommended | Notes |
|-----------|---------|-------------|-------|
| **RAM** | 16 GB | 32+ GB | Large dataset processing requires substantial memory |
| **GPU** | Optional | NVIDIA GPU with CUDA 12.2+ | CPU-only mode supported but significantly slower |
| **Disk Space** | 10 GB | 50+ GB | For models, data artifacts, and ontologies |

### Operating System

scPRINT-2 supports:
- **Linux** (primary development platform)
- **macOS** (Intel and Apple Silicon)
- **Windows** (via WSL2 recommended for GPU support)

---

## Installation Methods

### Method 1: Standard Installation via pip

The simplest installation method uses pip to install from PyPI:

```bash
pip install scprint2
```

This installs the core package with all required dependencies. The current stable version is **0.9.8**.

**Sources:** [pyproject.toml:2-3](), [scprint2/VERSION:1]()

### Method 2: Installation with Flash Attention (GPU Required)

For optimal performance on NVIDIA GPUs with CUDA support, install with the flash attention acceleration:

```bash
pip install scprint2[flash]
```

This adds the `triton==3.4.0` dependency required for flash attention operations.

**Sources:** [pyproject.toml:94-96]()

### Method 3: Development Installation

For contributors or users who want to modify the source code:

```bash
# Clone the repository
git clone https://github.com/cantinilab/scPRINT-2.git
cd scPRINT-2

# Create virtual environment (recommended)
python -m venv .venv
source .venv/bin/activate  # On Windows: .venv\Scripts\activate

# Install in editable mode with development dependencies
pip install -e ".[dev]"
```

The development dependencies include testing tools (pytest, coverage), linting (ruff), and documentation generators.

**Sources:** [pyproject.toml:74-92]()

### Method 4: Docker Container

For reproducible deployments and isolated environments:

```bash
# Pull the pre-built image (when available)
docker pull cantinilab/scprint2:latest

# Or build from Dockerfile
docker build -t scprint2 .

# Run the container
docker run -it scprint2 scprint2 --help
```

The Docker image includes all dependencies pre-configured, including lamindb initialization and ontology population.

**Sources:** [Dockerfile:1-19]()

---

## Installation Architecture

```mermaid
graph TB
    subgraph "Installation Entry Points"
        PyPI["PyPI Package<br/>scprint2==0.9.8"]
        Git["GitHub Repository<br/>cantinilab/scPRINT-2"]
        DockerHub["Docker Image<br/>openproblems/base_pytorch_nvidia:1"]
    end
    
    subgraph "Core Dependencies"
        PyTorch["torch==2.8.0<br/>torchvision, torchaudio"]
        Lightning["pytorch-lightning>=2.5.2<br/>lightning>=2.4.0"]
        Lamindb["lamindb[bionty,jupyter,zarr]==1.6.2"]
        ScDataLoader["scDataLoader>=2.0.7"]
        Hydra["hydra-core>=1.1.0"]
    end
    
    subgraph "Biological Data Dependencies"
        Bionty["bionty>=1.2.1"]
        FairESM["fair-esm>=0.5.0<br/>esm==3.1.4"]
        GRnnData["GRnnData>=1.3.2<br/>BenGRN>=1.3.2"]
    end
    
    subgraph "Optional Dependencies"
        FlashDeps["triton==3.4.0<br/>simpler_flash>=1.2.0"]
        DevDeps["pytest>=7.4.3<br/>ruff>=0.6.4<br/>coverage>=7.3.2"]
    end
    
    subgraph "Post-Install Configuration"
        LaminInit["lamin init<br/>Initialize database"]
        BiontySync["sync_all_sources_to_latest<br/>Update ontology sources"]
        OntologyPop["populate_my_ontology<br/>Load organism metadata"]
    end
    
    PyPI --> PyTorch
    PyPI --> Lightning
    PyPI --> Lamindb
    PyPI --> ScDataLoader
    PyPI --> Hydra
    
    Git --> PyTorch
    Git --> DevDeps
    
    DockerHub --> PyPI
    
    Lamindb --> Bionty
    ScDataLoader --> FairESM
    ScDataLoader --> GRnnData
    
    PyPI -.optional.-> FlashDeps
    
    Lamindb --> LaminInit
    Bionty --> BiontySync
    BiontySync --> OntologyPop
```

**Sources:** [pyproject.toml:12-72](), [pyproject.toml:94-96](), [pyproject.toml:74-92](), [Dockerfile:5-16]()

---

## Core Dependencies

### Deep Learning Framework

scPRINT-2 is built on PyTorch 2.8.0 with PyTorch Lightning for training orchestration:

- **torch==2.8.0** - Core tensor operations and GPU acceleration
- **pytorch-lightning>=2.5.2** - Training loop management, distributed training
- **lightning>=2.4.0** - Lightning framework components
- **torchmetrics>=1.6.0** - Metric computation during training
- **torch_geometric>=2.6.0** - Graph neural network operations

**Sources:** [pyproject.toml:13-18, 26-27, 58]()

### Data Management

The data pipeline relies on lamindb for version control and biological ontology management:

- **lamindb[bionty,jupyter,zarr]==1.6.2** - Data versioning, artifact storage, ontology integration
- **scDataLoader>=2.0.7** - Single-cell data loading and preprocessing
- **bionty>=1.2.1** - Biological ontology access and synchronization

**Sources:** [pyproject.toml:19-20, 62]()

### Gene Embeddings

Protein language models provide gene representations:

- **fair-esm>=0.5.0** - ESM2 protein language model
- **esm==3.1.4** - ESM3 protein language model (newer version)

**Sources:** [pyproject.toml:41-42]()

### Configuration and Experiment Tracking

- **hydra-core>=1.1.0** - Hierarchical configuration management
- **wandb>=0.12.0** - Experiment tracking and visualization

**Sources:** [pyproject.toml:43, 50]()

---

## Dependency Resolution Diagram

```mermaid
graph TB
    subgraph "Package Entry"
        scprint2["scprint2<br/>Main Package"]
    end
    
    subgraph "Data Layer"
        lamindb["lamindb==1.6.2<br/>+bionty +jupyter +zarr"]
        scdataloader["scDataLoader>=2.0.7"]
        grnndata["GRnnData>=1.3.2"]
        bengrn["BenGRN>=1.3.2"]
    end
    
    subgraph "Model Layer"
        torch["torch==2.8.0"]
        lightning["pytorch-lightning>=2.5.2"]
        fairesm["fair-esm>=0.5.0<br/>esm==3.1.4"]
        simplerflash["simpler_flash>=1.2.0"]
    end
    
    subgraph "Configuration Layer"
        hydra["hydra-core>=1.1.0"]
        attridict["attridict>=0.0.9"]
        jsonargparse["jsonargparse>=4.0.0"]
    end
    
    subgraph "Scientific Computing"
        numpy["numpy>=1.24.0"]
        scipy["scipy>=1.11.0"]
        pandas["pandas>=2.0.0"]
        sklearn["scikit-learn==1.6.0"]
    end
    
    subgraph "Visualization"
        matplotlib["matplotlib==3.9.3"]
        seaborn["seaborn>=0.11.0"]
    end
    
    scprint2 --> lamindb
    scprint2 --> scdataloader
    scprint2 --> torch
    scprint2 --> lightning
    scprint2 --> hydra
    scprint2 --> grnndata
    scprint2 --> bengrn
    
    lamindb --> numpy
    lamindb --> pandas
    
    scdataloader --> fairesm
    scdataloader --> torch
    
    torch --> numpy
    
    lightning --> torch
    
    simplerflash --> torch
    
    hydra --> attridict
    
    grnndata --> numpy
    grnndata --> scipy
    
    bengrn --> pandas
    bengrn --> sklearn
    bengrn --> scipy
    
    scprint2 --> matplotlib
    scprint2 --> seaborn
```

**Sources:** [pyproject.toml:12-72](), [uv.lock:1-135]()

---

## Post-Installation Configuration

After installing scPRINT-2, several initialization steps are required to set up the data management system.

### Step 1: Initialize lamindb

lamindb manages data artifacts, versioning, and biological ontologies. Initialize a local instance:

```bash
# Initialize a new lamindb instance
lamin init --storage ./main --name main --schema bionty
```

This creates a local database in the `./main` directory with the bionty schema for biological ontologies.

Alternatively, connect to an existing shared instance:

```bash
# Load a public or shared instance
lamin load anonymous/main
```

**Sources:** [Dockerfile:7-8]()

### Step 2: Synchronize Bionty Sources

Update biological ontology sources to their latest versions:

```python
import bionty as bt

# Reset and sync all ontology sources
bt.base.reset_sources(confirm=True)
bt.core.sync_all_sources_to_latest()
```

This downloads and updates ontologies for organisms, cell types, tissues, diseases, and other biological entities.

**Sources:** [Dockerfile:10-11]()

### Step 3: Populate Organism Ontologies

Load specific organism metadata for the species you'll work with:

```python
from scdataloader.utils import populate_my_ontology

# Populate for vertebrates, human, and mouse
populate_my_ontology(
    organisms_clade=["vertebrates"],
    sex=["PATO:0000384", "PATO:0000383"],  # Male and female
    organisms=["NCBITaxon:10090", "NCBITaxon:9606"],  # Mouse and human
)
```

This step is critical for the model to recognize organism-specific genes and metadata. The example above configures:
- **Vertebrate clade** ontologies
- **Sex ontologies** (male: PATO:0000384, female: PATO:0000383)
- **Specific organisms** (Mouse: NCBITaxon:10090, Human: NCBITaxon:9606)

You can extend this to additional organisms as needed.

**Sources:** [Dockerfile:12-15]()

### Step 4: Add scBasecamp Metadata (Optional)

For users working with specific datasets:

```python
from scprint2.utils import add_scbasecamp_metadata

add_scbasecamp_metadata()
```

**Sources:** [Dockerfile:16]()

---

## Post-Installation Setup Flow

```mermaid
graph LR
    Install["pip install scprint2"] --> VerifyInstall["import scprint2"]
    VerifyInstall --> LaminInit["lamin init<br/>--storage ./main<br/>--name main<br/>--schema bionty"]
    
    LaminInit --> Choice{Shared<br/>Instance?}
    Choice -->|Yes| LoadShared["lamin load<br/>anonymous/main"]
    Choice -->|No| ResetSources["bt.base.reset_sources"]
    
    LoadShared --> PopulateOnt
    ResetSources --> SyncSources["bt.core.sync_all_sources_to_latest"]
    
    SyncSources --> PopulateOnt["populate_my_ontology<br/>organisms_clade=['vertebrates']<br/>organisms=['NCBITaxon:9606', 'NCBITaxon:10090']<br/>sex=['PATO:0000384', 'PATO:0000383']"]
    
    PopulateOnt --> AddMetadata["add_scbasecamp_metadata<br/>(optional)"]
    
    AddMetadata --> Ready["Ready to Use<br/>scprint2 --help"]
```

**Sources:** [Dockerfile:5-19]()

---

## Verification

After installation and configuration, verify that scPRINT-2 is working correctly:

### Command-Line Interface

```bash
# Check CLI is accessible
scprint2 --help

# Verify available commands
scprint2 fit --help
scprint2 predict --help
scprint2 denoise --help
scprint2 embed --help
scprint2 gninfer --help
```

The CLI entry point is registered at installation via the `scprint2` script.

**Sources:** [pyproject.toml:101-102](), [Dockerfile:19]()

### Python API

```python
# Verify imports
import scprint2
from scprint2.model import scPRINT2

# Check version
print(scprint2.__version__)  # Should print 0.9.8

# Verify lamindb connection
import lamindb as ln
ln.setup.settings.instance  # Should show your instance
```

### GPU Availability (Optional)

If you installed with flash attention support, verify GPU access:

```python
import torch

print(f"PyTorch version: {torch.__version__}")
print(f"CUDA available: {torch.cuda.is_available()}")
print(f"CUDA version: {torch.version.cuda}")
print(f"GPU count: {torch.cuda.device_count()}")

if torch.cuda.is_available():
    print(f"GPU name: {torch.cuda.get_device_name(0)}")
```

**Sources:** [pyproject.toml:13]()

---

## Package Distribution Structure

```mermaid
graph TB
    subgraph "Distributed Package Contents"
        PyProject["pyproject.toml<br/>Package metadata"]
        SourceCode["scprint2/<br/>Python source code"]
        SlurmScripts["slurm/<br/>HPC job scripts"]
        ConfigFiles["config/<br/>YAML configurations"]
        TFList["data/main/TFs.txt<br/>Transcription factors"]
    end
    
    subgraph "Build Targets"
        SDist["Source Distribution<br/>.tar.gz"]
        Wheel["Binary Wheel<br/>.whl"]
    end
    
    subgraph "Build System"
        Hatchling["hatchling<br/>Build backend"]
    end
    
    PyProject --> Hatchling
    SourceCode --> Hatchling
    SlurmScripts --> Hatchling
    ConfigFiles --> Hatchling
    TFList --> Hatchling
    
    Hatchling --> SDist
    Hatchling --> Wheel
    
    SDist --> PyPI["PyPI<br/>scprint2==0.9.8"]
    Wheel --> PyPI
```

**Sources:** [pyproject.toml:111-129]()

---

## Troubleshooting Common Installation Issues

### Issue: Python Version Mismatch

**Symptom:** `ERROR: Package 'scprint2' requires a different Python: 3.9.x not in '>=3.10, <3.13'`

**Solution:** Upgrade to Python 3.10, 3.11, or 3.12. Use a version manager like `pyenv` or `conda`:

```bash
# With conda
conda create -n scprint2 python=3.11
conda activate scprint2
pip install scprint2
```

### Issue: CUDA Version Mismatch

**Symptom:** PyTorch cannot detect GPU or triton fails to compile

**Solution:** Ensure CUDA 12.2+ is installed. Check compatibility:

```bash
nvidia-smi  # Check NVIDIA driver version
nvcc --version  # Check CUDA toolkit version
```

If incompatible, install PyTorch with the correct CUDA version before installing scPRINT-2.

### Issue: lamindb Initialization Fails

**Symptom:** `lamin init` fails or database connection errors

**Solution:** Ensure you have write permissions to the storage directory and sufficient disk space:

```bash
# Check disk space
df -h

# Create storage directory with proper permissions
mkdir -p ./main
chmod 755 ./main
lamin init --storage ./main --name main --schema bionty
```

### Issue: Memory Errors During Ontology Population

**Symptom:** Process killed or out-of-memory errors during `populate_my_ontology`

**Solution:** This step can be memory-intensive. Close other applications and consider populating fewer organisms at once:

```python
# Populate one organism at a time
populate_my_ontology(
    organisms=["NCBITaxon:9606"],  # Human only
)
```

---

## Environment Variables

scPRINT-2 respects several environment variables for configuration:

| Variable | Purpose | Default | Example |
|----------|---------|---------|---------|
| `TRITON_CACHE_DIR` | Triton kernel cache location | System temp | `/scratch/triton_cache` |
| `LAMIN_CACHE_DIR` | lamindb artifact cache | `~/.lamin` | `/data/lamin_cache` |
| `WANDB_API_KEY` | Weights & Biases authentication | None | `abc123...` |
| `CUDA_VISIBLE_DEVICES` | GPU device selection | All GPUs | `0,1` |

Set these before running scPRINT-2:

```bash
export TRITON_CACHE_DIR=/scratch/triton_cache
export CUDA_VISIBLE_DEVICES=0,1
scprint2 fit --config config/base_v3.yml
```

**Sources:** [Dockerfile:1-19]()

---

## Next Steps

After successful installation:

1. **Quick Start Guide** - Learn basic usage patterns and run your first tasks: [Quick Start Guide](#2.2)
2. **Configuration System** - Understand how to configure models and training: [Configuration System](#6.1)
3. **Command-Line Interface** - Explore all available CLI commands: [Command-Line Interface](#7.1)
4. **Development** - Set up a development environment for contributing: [Development](#8)

**Sources:** [pyproject.toml:1-132](), [Dockerfile:1-20](), [scprint2/VERSION:1]()

---
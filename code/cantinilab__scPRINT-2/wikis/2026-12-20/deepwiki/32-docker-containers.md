# Docker Containers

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



This page documents the Docker containerization setup for scPRINT-2, which provides a reproducible execution environment with all dependencies, pre-initialized data management infrastructure, and populated biological ontologies. For local installation without Docker, see [Installation](#2.1). For SLURM cluster deployment, see [SLURM Integration](#7.2). For general CLI usage, see [Command-Line Interface](#7.1).

---

## Purpose and Scope

The scPRINT-2 Docker container encapsulates:
- PyTorch with NVIDIA GPU support
- The scprint2 Python package with all dependencies
- Pre-initialized lamindb instance for data management
- Pre-populated biological ontologies for 16 species
- Ready-to-use environment for immediate inference and analysis

This containerization strategy ensures consistent execution across different computing environments and eliminates dependency conflicts.

**Sources:** [Dockerfile:1-20]()

---

## Base Image Architecture

```mermaid
graph TB
    BaseImage["openproblems/base_pytorch_nvidia:1<br/>CUDA-enabled PyTorch"]
    PipInstall["pip install scprint2==0.9.2<br/>Core Package + Dependencies"]
    LaminInit["lamin init<br/>Data Management Setup"]
    LaminLoad["lamin load anonymous/main<br/>Base Data Artifacts"]
    BiontyReset["bt.base.reset_sources<br/>bt.core.sync_all_sources_to_latest<br/>Update Ontology Sources"]
    PopulateOnt["populate_my_ontology<br/>Load Species & Sex Terms"]
    AddMetadata["add_scbasecamp_metadata<br/>Cell Type Annotations"]
    FinalImage["scprint2:latest<br/>Ready for Inference"]
    
    BaseImage --> PipInstall
    PipInstall --> LaminInit
    LaminInit --> LaminLoad
    LaminLoad --> BiontyReset
    BiontyReset --> PopulateOnt
    PopulateOnt --> AddMetadata
    AddMetadata --> FinalImage
```

**Container Build Stages**

The Docker image builds through seven sequential stages, each adding critical functionality:

| Stage | Component | Purpose | Configuration |
|-------|-----------|---------|---------------|
| 1 | Base Image | CUDA/PyTorch foundation | `openproblems/base_pytorch_nvidia:1` |
| 2 | Package Install | Core scprint2 library | Version pinned to 0.9.2 |
| 3 | LaminDB Init | Data management infrastructure | Storage: `./main`, Schema: `bionty` |
| 4 | Data Load | Base artifacts from registry | Source: `anonymous/main` |
| 5 | Ontology Sync | Latest biological ontologies | All bionty sources updated |
| 6 | Species Populate | Vertebrate organisms + sex terms | 16 species pre-loaded |
| 7 | Metadata Add | Cell type annotations | scBasecamp integration |

**Sources:** [Dockerfile:1-20](), [pyproject.toml:1-10]()

---

## Detailed Build Process

### Stage 1-2: Foundation and Package Installation

The container starts from the OpenProblems PyTorch NVIDIA base image, which provides CUDA 12.x support and PyTorch pre-configured for GPU acceleration. The scprint2 package is installed via pip, pulling in all dependencies specified in `pyproject.toml`.

```mermaid
graph LR
    subgraph "Dependencies Installed"
        torch["torch==2.8.0<br/>torchvision>=0.23.0"]
        lamin["lamindb[bionty,jupyter,zarr]==1.6.2"]
        scdata["scDataLoader>=2.0.7"]
        lightning["pytorch-lightning>=2.5.2"]
        bio["fair-esm>=0.5.0<br/>esm==3.1.4<br/>biopython"]
        ml["scikit-learn==1.6.0<br/>scipy>=1.11.0"]
        viz["matplotlib==3.9.3<br/>seaborn>=0.11.0"]
    end
    
    pip["pip install scprint2"] --> torch
    pip --> lamin
    pip --> scdata
    pip --> lightning
    pip --> bio
    pip --> ml
    pip --> viz
```

**Key Dependencies:**
- **torch==2.8.0**: Core deep learning framework with CUDA support
- **lamindb[bionty,jupyter,zarr]==1.6.2**: Data management with biological ontologies
- **scDataLoader>=2.0.7**: Single-cell data preprocessing pipeline
- **fair-esm>=0.5.0, esm==3.1.4**: Protein language models for gene embeddings
- **pytorch-lightning>=2.5.2**: Distributed training framework

**Sources:** [Dockerfile:4-5](), [pyproject.toml:12-72]()

### Stage 3-4: LaminDB Infrastructure

```mermaid
graph TB
    LaminInit["lamin init --storage ./main<br/>--name main --schema bionty"]
    CreateStorage["Create Storage Directory<br/>./main/"]
    InitDB["Initialize SQLite DB<br/>Schema: bionty"]
    LoadAnon["lamin load anonymous/main"]
    FetchArtifacts["Fetch Base Artifacts<br/>Gene vocabularies<br/>Embedding files"]
    
    LaminInit --> CreateStorage
    LaminInit --> InitDB
    CreateStorage --> LoadAnon
    InitDB --> LoadAnon
    LoadAnon --> FetchArtifacts
```

The `lamin init` command establishes a local data management instance with the bionty schema, enabling ontology-aware data tracking. The subsequent `lamin load anonymous/main` fetches essential artifacts from the public registry, including gene vocabularies and pre-computed embeddings used by the model.

**LaminDB Configuration:**
- **Storage Path**: `./main` (local directory within container)
- **Instance Name**: `main`
- **Schema**: `bionty` (enables biological ontology integration)
- **Registry Source**: `anonymous/main` (public artifact repository)

**Sources:** [Dockerfile:7-8]()

### Stage 5: Ontology Synchronization

```mermaid
graph LR
    ResetSources["bt.base.reset_sources<br/>confirm=True"]
    SyncAll["bt.core.sync_all_sources_to_latest"]
    
    subgraph "Ontology Sources Updated"
        CellType["cell_type_ontology_term_id<br/>Cell Ontology"]
        Tissue["tissue_ontology_term_id<br/>Uberon"]
        Disease["disease_ontology_term_id<br/>MONDO"]
        Organism["organism_ontology_term_id<br/>NCBITaxon"]
        Age["age_group<br/>Age ranges"]
        Assay["assay_ontology_term_id<br/>EFO"]
        Ethnicity["ethnicity_ontology_term_id<br/>HANCESTRO"]
        Sex["sex_ontology_term_id<br/>PATO"]
        CellCulture["cell_culture<br/>Cultured status"]
    end
    
    ResetSources --> SyncAll
    SyncAll --> CellType
    SyncAll --> Tissue
    SyncAll --> Disease
    SyncAll --> Organism
    SyncAll --> Age
    SyncAll --> Assay
    SyncAll --> Ethnicity
    SyncAll --> Sex
    SyncAll --> CellCulture
```

This stage ensures all biological ontology sources are at their latest versions, critical for accurate cell type classification and metadata annotation. The `reset_sources()` clears cached versions, while `sync_all_sources_to_latest()` downloads current ontology definitions.

**Sources:** [Dockerfile:10-11]()

### Stage 6: Organism and Sex Term Population

The `populate_my_ontology` function pre-loads specific organism and sex terms into the lamindb instance, avoiding runtime queries to external ontology services.

```mermaid
graph TB
    PopulateCall["populate_my_ontology"]
    
    subgraph "Organisms Loaded"
        Vertebrates["organisms_clade=['vertebrates']"]
        Mouse["NCBITaxon:10090<br/>Mus musculus"]
        Human["NCBITaxon:9606<br/>Homo sapiens"]
        OtherVert["14 additional vertebrate species"]
    end
    
    subgraph "Sex Terms Loaded"
        Female["PATO:0000384<br/>female"]
        Male["PATO:0000383<br/>male"]
    end
    
    PopulateCall --> Vertebrates
    Vertebrates --> Mouse
    Vertebrates --> Human
    Vertebrates --> OtherVert
    PopulateCall --> Female
    PopulateCall --> Male
```

**Pre-loaded Organisms:**
- **Primary Species**: Human (NCBITaxon:9606), Mouse (NCBITaxon:10090)
- **Coverage**: All vertebrate species (~16 organisms total)
- **Sex Terms**: Male (PATO:0000383), Female (PATO:0000384)

**Sources:** [Dockerfile:12-15]()

### Stage 7: Cell Type Metadata Integration

The final setup step adds curated cell type annotations from scBasecamp, a large-scale cell atlas integration project. This metadata enhances the model's classification capabilities by providing additional training signal.

```mermaid
graph LR
    AddMeta["add_scbasecamp_metadata"]
    CellTypes["Cell Type Annotations<br/>~350M cells"]
    Tissues["Tissue Annotations"]
    Diseases["Disease Annotations"]
    Integration["Integrated with lamindb"]
    
    AddMeta --> CellTypes
    AddMeta --> Tissues
    AddMeta --> Diseases
    CellTypes --> Integration
    Tissues --> Integration
    Diseases --> Integration
```

**Sources:** [Dockerfile:16]()

---

## Container Execution Model

### Default Command and Entry Point

The container's default command runs `scprint2 --help`, displaying available CLI commands. Users override this to execute specific tasks.

```mermaid
graph TB
    DockerRun["docker run scprint2:latest"]
    DefaultCmd["CMD: scprint2 --help"]
    Override["User Override:<br/>docker run scprint2:latest <command>"]
    
    subgraph "Available Commands"
        Fit["scprint2 fit<br/>Training"]
        Predict["scprint2 predict<br/>Inference"]
        Denoise["scprint2 denoise<br/>Expression enhancement"]
        Embed["scprint2 embed<br/>Cell embeddings"]
        GNInfer["scprint2 gninfer<br/>Gene network inference"]
    end
    
    DockerRun --> DefaultCmd
    DockerRun --> Override
    Override --> Fit
    Override --> Predict
    Override --> Denoise
    Override --> Embed
    Override --> GNInfer
```

**Basic Usage Patterns:**

```bash
# Build the Docker image
docker build -t scprint2:latest .

# View available commands
docker run scprint2:latest

# Run denoising task
docker run -v /data:/data scprint2:latest scprint2 denoise \
    --adata /data/input.h5ad \
    --output /data/denoised.h5ad

# Generate embeddings
docker run --gpus all -v /data:/data scprint2:latest scprint2 embed \
    --adata /data/input.h5ad \
    --model "v2_small" \
    --output /data/embeddings.h5ad

# Infer gene networks
docker run --gpus all -v /data:/data scprint2:latest scprint2 gninfer \
    --adata /data/input.h5ad \
    --output /data/grn.h5ad \
    --layer 0,1
```

**Sources:** [Dockerfile:18-19]()

---

## Volume Mounting and Data Access

### Required Mount Points

```mermaid
graph LR
    Host["Host System"]
    Container["Container"]
    
    subgraph "Host Directories"
        DataDir["/path/to/data<br/>Input .h5ad files"]
        OutputDir["/path/to/output<br/>Results"]
        ModelCache["~/.cache/huggingface<br/>Model checkpoints"]
    end
    
    subgraph "Container Mount Points"
        DataMount["/data<br/>Read-write"]
        OutputMount["/output<br/>Write"]
        CacheMount["/root/.cache/huggingface<br/>Read-only"]
    end
    
    DataDir -->|"-v mount"| DataMount
    OutputDir -->|"-v mount"| OutputMount
    ModelCache -->|"-v mount"| CacheMount
```

**Mount Recommendations:**

| Host Path | Container Path | Mode | Purpose |
|-----------|---------------|------|---------|
| `./data/` | `/data` | rw | Input AnnData files |
| `./output/` | `/output` | rw | Generated results |
| `~/.cache/huggingface/` | `/root/.cache/huggingface` | ro | Cached model weights |
| `./lamindb/` | `/lamindb` | rw | Custom lamindb instance (optional) |

**Example with Multiple Mounts:**

```bash
docker run --gpus all \
    -v $(pwd)/data:/data \
    -v $(pwd)/output:/output \
    -v ~/.cache/huggingface:/root/.cache/huggingface:ro \
    scprint2:latest scprint2 embed \
    --adata /data/pbmc.h5ad \
    --output /output/embeddings.h5ad
```

**Sources:** [Dockerfile:1-20]()

---

## GPU Configuration

### NVIDIA Runtime Requirements

```mermaid
graph TB
    HostGPU["Host GPU<br/>NVIDIA with CUDA 12.x"]
    DockerRuntime["Docker with nvidia-runtime"]
    ContainerGPU["Container GPU Access"]
    
    subgraph "GPU Detection"
        CheckCUDA["nvidia-smi in container"]
        TorchCUDA["torch.cuda.is_available()"]
    end
    
    subgraph "Inference Options"
        SingleGPU["--gpus device=0<br/>Single GPU"]
        AllGPUs["--gpus all<br/>All available"]
        CPU["No --gpus flag<br/>CPU-only"]
    end
    
    HostGPU --> DockerRuntime
    DockerRuntime --> ContainerGPU
    ContainerGPU --> CheckCUDA
    ContainerGPU --> TorchCUDA
    ContainerGPU --> SingleGPU
    ContainerGPU --> AllGPUs
    ContainerGPU --> CPU
```

**GPU Configuration Examples:**

```bash
# Use all available GPUs
docker run --gpus all scprint2:latest scprint2 embed --adata /data/input.h5ad

# Use specific GPU
docker run --gpus '"device=0"' scprint2:latest scprint2 gninfer --adata /data/input.h5ad

# CPU-only execution (slow, not recommended)
docker run scprint2:latest scprint2 denoise --adata /data/input.h5ad

# Verify GPU access inside container
docker run --gpus all scprint2:latest nvidia-smi
docker run --gpus all scprint2:latest python -c "import torch; print(torch.cuda.is_available())"
```

**Prerequisites:**
- NVIDIA GPU with compute capability ≥ 7.0
- NVIDIA Driver version ≥ 525.60.13
- Docker with NVIDIA Container Toolkit installed
- CUDA 12.x compatible hardware

**Sources:** [Dockerfile:2]()

---

## Integration with Development Workflow

### Container in CI/CD Pipeline

```mermaid
graph LR
    subgraph "Development Cycle"
        LocalDev["Local Development<br/>Python venv"]
        Testing["pytest<br/>Unit Tests"]
        Push["git push<br/>Trigger CI"]
    end
    
    subgraph "GitHub Actions"
        CIBuild["CI Workflow<br/>main.yml"]
        ReleaseBuild["Release Workflow<br/>release.yml"]
    end
    
    subgraph "Container Deployment"
        DockerBuild["docker build<br/>From Dockerfile"]
        DockerPush["docker push<br/>Registry"]
        DockerHub["Docker Hub<br/>cantinilab/scprint2"]
    end
    
    LocalDev --> Testing
    Testing --> Push
    Push --> CIBuild
    Push --> ReleaseBuild
    ReleaseBuild --> DockerBuild
    DockerBuild --> DockerPush
    DockerPush --> DockerHub
```

While the current CI/CD pipeline focuses on PyPI releases, the Dockerfile enables future container registry integration. The build process is manual but reproducible:

```bash
# Build from repository root
docker build -t scprint2:latest .

# Tag for specific version
docker build -t scprint2:0.9.8 .
docker tag scprint2:0.9.8 scprint2:latest

# Optional: Push to registry
docker push cantinilab/scprint2:0.9.8
docker push cantinilab/scprint2:latest
```

**Sources:** [Dockerfile:1-20](), [HISTORY.md:748]()

---

## Comparison with Other Deployment Methods

| Feature | Docker Container | Local Install | SLURM Cluster |
|---------|------------------|---------------|---------------|
| **Setup Complexity** | Low (single build) | Medium (manage deps) | High (module system) |
| **Reproducibility** | Perfect (frozen env) | Good (venv/conda) | Variable (cluster config) |
| **GPU Support** | Via nvidia-runtime | Direct access | Via SLURM gres |
| **Data Management** | Pre-initialized lamindb | Manual setup | Shared filesystem |
| **Ontologies** | Pre-populated | Manual populate | Manual populate |
| **Portability** | High (any docker host) | Medium (python version) | Low (cluster-specific) |
| **Multi-GPU** | docker --gpus | torchrun | srun --gpus-per-node |
| **Isolation** | Complete | Partial (venv) | User-level |
| **Update Process** | Rebuild image | pip upgrade | module load new |

**When to Use Each:**

- **Docker Container**: Best for reproducible single-node inference, sharing with collaborators, cloud deployment
- **Local Install**: Best for active development, debugging, exploratory analysis
- **SLURM Cluster**: Best for large-scale distributed training, batch processing, HPC resources

**Sources:** [Dockerfile:1-20]()

---

## Troubleshooting Common Issues

### Issue: Out of Memory During Build

**Symptom**: Docker build fails during ontology population with OOM error.

**Solution**: Increase Docker daemon memory limit or build in stages:

```bash
# Build without ontology population first
docker build --target base -t scprint2:base .

# Then run population manually
docker run -it scprint2:base bash
# Inside container:
python -c 'from scdataloader.utils import populate_my_ontology; ...'
```

### Issue: GPU Not Detected in Container

**Symptom**: `torch.cuda.is_available()` returns False inside container.

**Solution**: Verify nvidia-runtime installation:

```bash
# Test GPU access
docker run --rm --gpus all nvidia/cuda:12.2.0-base-ubuntu22.04 nvidia-smi

# Check Docker runtime configuration
docker info | grep -i runtime

# Install nvidia-container-toolkit if missing
distribution=$(. /etc/os-release;echo $ID$VERSION_ID)
curl -s -L https://nvidia.github.io/nvidia-docker/gpgkey | sudo apt-key add -
curl -s -L https://nvidia.github.io/nvidia-docker/$distribution/nvidia-docker.list | \
    sudo tee /etc/apt/sources.list.d/nvidia-docker.list
sudo apt-get update && sudo apt-get install -y nvidia-container-toolkit
sudo systemctl restart docker
```

### Issue: LaminDB Instance Conflicts

**Symptom**: "Instance already exists" error when running container multiple times.

**Solution**: Mount persistent lamindb storage or use unique instance names:

```bash
# Option 1: Persistent storage
docker run -v ./lamindb:/root/.lamin scprint2:latest <command>

# Option 2: Clean instance on each run
docker run --rm scprint2:latest <command>
```

### Issue: Model Download Timeout

**Symptom**: Container hangs during first inference while downloading model weights.

**Solution**: Pre-download models or mount cache:

```bash
# Pre-download models on host
python -c "from huggingface_hub import snapshot_download; \
    snapshot_download(repo_id='jkobject/scPRINT-v2_small')"

# Mount cache into container
docker run -v ~/.cache/huggingface:/root/.cache/huggingface:ro \
    scprint2:latest scprint2 embed --model v2_small --adata /data/input.h5ad
```

**Sources:** [Dockerfile:1-20]()

---

## Advanced Container Customization

### Extending the Base Image

Users can create custom images with additional tools or modified configurations:

```dockerfile
# custom-scprint2.dockerfile
FROM scprint2:latest

# Add custom Python packages
RUN pip install scanpy>=1.9.0 cellxgene-census

# Add custom scripts
COPY ./scripts /usr/local/bin/
RUN chmod +x /usr/local/bin/*.sh

# Add custom gene embeddings
COPY ./embeddings /embeddings
ENV GENE_EMB_PATH=/embeddings

# Override entrypoint for custom workflow
ENTRYPOINT ["python", "/usr/local/bin/run_pipeline.py"]
```

### Multi-Stage Builds for Smaller Images

Optimize image size by separating build and runtime dependencies:

```dockerfile
# Builder stage
FROM openproblems/base_pytorch_nvidia:1 AS builder
RUN pip install --no-cache-dir scprint2==0.9.8
RUN lamin init --storage ./main --name main --schema bionty && \
    lamin load anonymous/main

# Runtime stage (smaller)
FROM openproblems/base_pytorch_nvidia:1
COPY --from=builder /usr/local/lib/python3.10/site-packages /usr/local/lib/python3.10/site-packages
COPY --from=builder /main /main
CMD ["scprint2", "--help"]
```

**Sources:** [Dockerfile:1-20]()

---

## Container Resource Requirements

### Minimum and Recommended Specifications

| Component | Minimum | Recommended | Large Models |
|-----------|---------|-------------|--------------|
| **CPU** | 4 cores | 8+ cores | 16+ cores |
| **RAM** | 16 GB | 32 GB | 64+ GB |
| **GPU VRAM** | 8 GB | 16 GB | 24+ GB (A100) |
| **Disk Space** | 20 GB | 50 GB | 100+ GB |
| **Docker Version** | 20.10+ | 24.0+ | 24.0+ |
| **NVIDIA Driver** | 525.60+ | 535.0+ | 535.0+ |

### Performance Optimization

```bash
# Set Docker memory limits
docker run --memory=32g --memory-swap=64g \
    --gpus all scprint2:latest <command>

# Increase shared memory for multi-processing
docker run --shm-size=8g \
    --gpus all scprint2:latest <command>

# Use tmpfs for fast temporary storage
docker run --tmpfs /tmp:rw,size=10g \
    --gpus all scprint2:latest <command>

# Set CPU affinity for NUMA systems
docker run --cpuset-cpus="0-7" \
    --gpus all scprint2:latest <command>
```

**Sources:** [Dockerfile:1-20](), [pyproject.toml:12-72]()

---
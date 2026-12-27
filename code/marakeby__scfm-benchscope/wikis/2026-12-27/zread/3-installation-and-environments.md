
![scFM BenchScope](https://github.com/marakeby/scfm-benchscope/blob/main/docs/assets/scfm-benchscope-logo.png?raw=true)

# Installation and Environments

This page covers everything needed to get **scFM BenchScope** running on your machine: the three supported installation paths (Pixi, pip, Docker), the multi-environment workspace that isolates each foundation model's dependencies, the one-shot VM bootstrap script, and the runtime path configuration that connects your installed environment to datasets, model weights, and outputs. By the end, you will have a verified working installation and know which environment to activate for each pretrained model.

The repository's central constraint is that **single-cell foundation models have mutually incompatible dependencies** — for example, scGPT needs `torchtext 0.18` with NumPy `<2`, while legacy scBERT requires `torch 1.8.1` and Python 3.9. A single shared environment cannot satisfy both. The installation system therefore solves this with **one install prefix per model**, managed by [Pixi](https://pixi.sh).

Sources: [pixi.toml](pixi.toml#L1-L10), [pyproject.toml](pyproject.toml#L8-L17)

## Three Installation Paths at a Glance

The official installation guide offers three entry points, each optimized for a different use case. Pixi is recommended for running the bundled pretrained models because it gives every model its own dependency-isolated environment; pip is best when you only need the core Python library (for example, to plug in your own adapter); Docker is best when you want a fully contained, GPU-capable runtime with no host-side state.

| Path | Best for | Isolates model deps? | Reproducibility mechanism | GPU support |
|---|---|---|---|---|
| **Pixi** | Running bundled pretrained models | ✅ one env per model | Committed `pixi.lock` (`--frozen` install) | CUDA via feature-specific PyTorch builds |
| **pip** | Library-only use, adapters, CI | ❌ core harness only | Standard `pyproject.toml` pins | Depends on the PyPI `torch` wheel you get |
| **Docker** | Isolated runtime, VMs, cloud | ✅ one image per Pixi env | Pixi lockfile baked into image layers | NVIDIA Container Toolkit (`--gpus all`) |

Sources: [docs/installation.md](docs/installation.md#L1-L6), [docs/installation.md](docs/installation.md#L66-L73), [pyproject.toml](pyproject.toml#L24-L37)

```mermaid
flowchart TD
    A["Start: What do you need?"] --> B{"Run bundled<br/>pretrained models?"}
    B -- "Yes" --> C["Pixi path<br/>pixi install --frozen"]
    B -- "No, library only<br/>(own adapter / embedding API)" --> D["pip path<br/>python -m pip install ."]
    B -- "Isolated runtime<br/>/ GPU VM / cloud" --> E["Docker path<br/>docker build -t scfm-eval:default ."]
    C --> F{"Need a specific model env?"}
    F -- "Yes" --> G["pixi run -e geneformer / scgpt / scvi ..."]
    F -- "No" --> H["pixi run -e default ..."]
    D --> I["scfm-eval --help"]
    E --> J["docker run --gpus all<br/>mount /data /models /output"]
    G --> K["Configure runtime paths<br/>(SCFM_DATA_PATH etc.)"]
    H --> K
    J --> K
    I --> K
    K --> L["Verify: check-imports,<br/>validate-yaml-syntax, test"]
```

Sources: [docs/installation.md](docs/installation.md#L1-L14), [docs/installation.md](docs/installation.md#L25-L71)

## Path 1 — Pixi: The Recommended Workflow

### How the Workspace Is Organized

The entire environment system is declared in a single `pixi.toml` file at the repository root. The `[workspace]` section defines the project (`scfm_eval`), pulls packages from the `conda-forge` channel, and — importantly for beginners — restricts the workspace to **Linux x86-64 only**, since this project targets GPU training VMs (GCP and similar). If you are on macOS or Windows, use the Docker path or a Linux VM.

The `[tasks]` section defines named shortcuts you run through Pixi, such as `run-exp` (execute an experiment YAML), `check-imports`, `test`, `verify-gpu`, `bootstrap-vm`, and `install-scfoundation`. These tasks are available in *every* environment, which is why you will see commands like `pixi run -e geneformer run-exp ...` throughout the documentation.

Sources: [pixi.toml](pixi.toml#L25-L30), [pixi.toml](pixi.toml#L32-L42), [pixi.toml](pixi.toml#L12-L23)

The default environment's dependency set forms the **shared evaluation harness**: Python 3.11, NumPy, pandas, SciPy, scikit-learn, matplotlib, `anndata`, `scanpy`, `h5py`, and PyTorch (CPU build from conda-forge by default). On top of this, PyPI-level dependencies install the repository itself in **editable mode** (`scfm-cancer-eval = { path = ".", editable = true }`), plus the benchmarking metric libraries `scib` and `scib-metrics` and `huggingface_hub`. Editable install means the code in `src/` is referenced live rather than copied — a pattern reused across all environments.

> [!TIP]
> The repository itself is installed **editable** inside every Pixi environment. When you edit files under `src/`, the changes apply instantly in `default`, `geneformer`, `scgpt`, and every other environment — there is no reinstall step when switching between them.

Sources: [pixi.toml](pixi.toml#L48-L70), [pixi.toml](pixi.toml#L72-L82)

### Installing and Running Your First Experiment

From the repository root, the canonical Pixi workflow is three commands: install the locked environment, verify imports, and run the test suite. The `--frozen` flag tells Pixi to materialize exactly what the committed `pixi.lock` file describes — no dependency resolution happens on your machine, which is what makes installations bit-for-bit reproducible across team members and CI.

```bash
pixi install --frozen
pixi run -e default check-imports
pixi run -e default test
```

Then run a baseline (PCA/HVG) experiment in the default environment, or a pretrained model in its dedicated environment:

```bash
# CPU baseline in the shared harness
pixi run -e default run-exp exp/pca/n50/brca_cell_type.yaml

# Geneformer in its own locked environment
pixi run -e geneformer run-exp \
  exp/geneformer/V1-10M-i2048/brca_cell_type.yaml
```

Sources: [docs/installation.md](docs/installation.md#L8-L24), [pixi.toml](pixi.toml#L18-L19)

### The Environment Matrix

The `[environments]` section at the bottom of `pixi.toml` defines **twelve named environments**. Seven of them layer one model feature on top of the shared default harness; five are fully isolated (they skip the default feature entirely because their pins are incompatible with the modern stack). Each environment is **solved independently** — there is no shared solve-group — so a constraint in the scGPT stack can never leak into the scvi-tools stack.

| Environment | Isolation strategy | Key stack additions | Hardware requirement |
|---|---|---|---|
| `default` | Harness only | Python 3.11, CPU PyTorch, scanpy, anndata, scib | CPU sufficient |
| `scvi` | default + overlay | `scvi-tools ≥1.1` | CPU (harness torch) |
| `geneformer` | default + overlay | `transformers <5`, `datasets`, pinned Geneformer git commit, CUDA PyTorch | CUDA 12 GPU |
| `scgpt` | default + overlay (linux-64 only) | scGPT git, `torchtext 0.18`, NumPy `<2`, CUDA PyTorch 2.6 | CUDA 12 GPU |
| `scimilarity` | default + overlay | `scimilarity ≥0.2`, `zarr <3`, CUDA PyTorch | CUDA 12 GPU |
| `cellplm` | default + overlay | `cellplm`, conda `louvain` + `python-igraph`, `mygene` | CUDA 12 GPU |
| `state` | default + overlay | `arc-state ≥0.10` (STATE / SE-600M) | CUDA 12 GPU |
| `scf` | default + overlay | `local-attention` + editable scFoundation (installed via task) | CUDA 12 GPU |
| `scbert` | **fully isolated** | torch 1.8.1, transformers 4.6.1, Python 3.9 (legacy pins) | CPU-era legacy stack |
| `nicheformer` | **fully isolated** | HF Nicheformer, NumPy `<2`, pandas `<2.3` | CUDA 12 GPU |
| `scconcept` | **fully isolated** | scConcept git, `flash-attn`, `lamin-dataloader` | CUDA 12 GPU |
| `r-seurat` | **fully isolated** | R ≥4.3, Seurat ≥5, r-hdf5r | CPU |

Sources: [pixi.toml](pixi.toml#L313-L337), [pixi.toml](pixi.toml#L288-L311), [pixi.toml](pixi.toml#L274-L285)

### Three Isolation Strategies Explained

Understanding *why* the environments differ structurally helps you debug installation problems. The workspace uses three distinct strategies, each visible in the `pixi.toml` comments:

**Strategy A — Overlay.** Most model environments inherit the full default harness and add only the model's specific dependencies (e.g., `scvi = ["scvi"]`). This keeps environments small and consistent.

**Strategy B — Full isolation (`no-default-feature = true`).** When a model needs incompatible pins — legacy scBERT's torch 1.8.1, or Nicheformer's NumPy `<2` — the environment skips the default feature entirely and declares its own complete dependency set, including a minimal copy of the harness pieces (scanpy, scib, pyyaml) needed to run the evaluation code.

**Strategy C — Special activation scripts.** GPU environments activate `scripts/scgpt_env.sh` (a `libstdc++` compatibility fix), and isolated Python environments activate `scripts/pixi_pythonpath_src.sh` (which puts this repository on `PYTHONPATH` since they cannot install the editable package normally).

Sources: [pixi.toml](pixi.toml#L3-L10), [pixi.toml](pixi.toml#L106-L131), [pixi.toml](pixi.toml#L171-L231)

```mermaid
flowchart LR
    subgraph SA["Strategy A: Overlay"]
        D1["default feature<br/>Python 3.11 + scanpy +<br/>CPU torch + scib"] --> M1["scvi"]
        D1 --> M2["geneformer<br/>+ CUDA torch"]
        D1 --> M3["scgpt<br/>+ torchtext"]
        D1 --> M4["scimilarity / cellplm /<br/>state / scf"]
    end
    subgraph SB["Strategy B: no-default-feature"]
        I1["scbert<br/>torch 1.8.1 · py3.9"] 
        I2["nicheformer<br/>numpy&lt;2 · HF model"]
        I3["scconcept<br/>flash-attn · git deps"]
        I4["r-seurat<br/>R 4.3 · Seurat 5"]
    end
    subgraph SC["Strategy C: activation scripts"]
        A1["scgpt_env.sh<br/>LD_LIBRARY_PATH fix"]
        A2["pixi_pythonpath_src.sh<br/>PYTHONPATH + warning filters"]
    end
    SA -. "activates" .-> SC
    SB -. "activates" .-> SC
```

Sources: [pixi.toml](pixi.toml#L86-L131), [pixi.toml](pixi.toml#L288-L311)

> [!TIP]
> `pixi install --frozen` **never re-solves dependencies** — it materializes the committed `pixi.lock` byte-for-byte. Version changes happen only when a maintainer deliberately runs `pixi lock`. If an install fails, the problem is almost never "resolution conflict on your machine"; it is environment setup (disk, CUDA driver, platform) or a missing git dependency like the scFoundation checkout.

Sources: [pixi.toml](pixi.toml#L18-L19), [docs/installation.md](docs/installation.md#L25-L28)

### The scFoundation Special Case

One model cannot be installed by Pixi alone: scFoundation has no root PyPI package and is not a simple git dependency. The `scf` environment declares only `local-attention` and `protobuf`; the actual model code is fetched by a dedicated task that clones the upstream repository into `third_party/scFoundation` and pip-installs its `model/` subfolder in editable mode. If you plan to evaluate scFoundation, run this after installing:

```bash
pixi run install-scfoundation
```

Sources: [pixi.toml](pixi.toml#L21-L23), [pixi.toml](pixi.toml#L256-L272)

## Path 2 — Pip: Library-Only Installation

If you only need the Python library — for instance, to call the `evaluate()` API with your own model adapter — a standard pip install is enough. The package (`scfm-cancer-eval`) declares Python ≥3.10 and pins the core scientific stack (numpy, pandas, scanpy, torch ≥2.1, scib, huggingface_hub) in `pyproject.toml`. It also registers two console entry points, `scfm-eval` and `scfm-cancer-eval`, that expose the CLI.

```bash
# Regular install
python -m pip install .
scfm-eval --help

# Local development (editable)
python -m pip install -e .
python -m scfm_cancer_eval --help

# Build a wheel without installing
python -m pip wheel . --no-deps --wheel-dir dist
```

The crucial limitation to understand: **pip installs the core package and bundled YAML configs, but not any pretrained model's dependencies.** Geneformer, scGPT, scvi-tools and the rest are deliberately excluded — use Pixi or a model-specific Docker image when you need those.

Sources: [docs/installation.md](docs/installation.md#L29-L52), [pyproject.toml](pyproject.toml#L8-L41)

## Path 3 — Docker: Fully Contained Runtime

### The Canonical Dockerfile

The root `Dockerfile` builds the GPU-capable runtime on top of `nvidia/cuda:12.1.1-cudnn8-runtime-ubuntu22.04`. Its design is worth understanding because it explains both the build behavior and the runtime layout. Inside the image, Pixi v0.66.0 is installed to `/opt/pixi`, and three environment variables fix the canonical mount points: `SCFM_DATA_PATH=/data`, `SCFM_MODELS_PATH=/models`, `SCFM_OUTPUT_PATH=/output`.

The build is two-phase by design: first only the lockfile metadata and `src/` are copied and the chosen environment is installed frozen (the editable package is part of the Pixi lock, so its source must be present before installation), then the full repository is copied in.

```bash
# Core image (default environment)
docker build -t scfm-eval:default .
docker run --rm scfm-eval:default --help

# One locked model environment, selected via build arg
docker build \
  --build-arg SCFM_PIXI_ENV=geneformer \
  -t scfm-eval:geneformer .
```

Sources: [Dockerfile](Dockerfile#L1-L8), [Dockerfile](Dockerfile#L21-L34), [docs/installation.md](docs/installation.md#L37-L46)

### Running the Image

At runtime you mount your data, model weights, and output directory — weights and datasets are never baked into environments or images. GPU access requires the NVIDIA Container Toolkit (`--gpus all`). The default command is `--help`, so launching the image with no arguments is safe.

```bash
docker run --rm --gpus all \
  -v /path/to/data:/data:ro \
  -v /path/to/models:/models:ro \
  -v "$PWD/output":/output \
  scfm-eval:geneformer \
  exp/geneformer/V1-10M-i2048/brca_cell_type.yaml
```

| Mount (container path) | Environment variable | Recommended mount mode |
|---|---|---|
| `/data` | `SCFM_DATA_PATH` | read-only (`:ro`) |
| `/models` | `SCFM_MODELS_PATH` | read-only (`:ro`) |
| `/output` | `SCFM_OUTPUT_PATH` | read-write |

Sources: [docs/installation.md](docs/installation.md#L48-L64), [Dockerfile](Dockerfile#L10-L19), [Dockerfile](Dockerfile#L36-L45)

The entrypoint is a thin wrapper: it changes to the application root and execs `pixi run -e "${SCFM_PIXI_ENV:-default}" scfm-eval "$@"` — meaning the environment selection you made at **build time** (the `SCFM_PIXI_ENV` build arg) is replayed at **run time**. Note that specialized per-model Dockerfiles also exist under `scfm_docker/` for models with unusual build requirements; those are covered in [Per-Model Docker Images](17-per-model-docker-images).

Sources: [scripts/docker_entrypoint.sh](scripts/docker_entrypoint.sh#L1-L11), [docs/installation.md](docs/installation.md#L66-L73)

## One-Shot VM Bootstrap

For a fresh Linux GPU VM (for example, a GCP instance), you can skip the manual steps and run the bootstrap script. It chains the full setup in one command: it installs Pixi if missing, runs `pixi install --frozen`, then performs smoke checks — the import sanity task, a CUDA availability check, and `nvidia-smi` GPU identification (tolerated as absent on CPU-only nodes).

```bash
bash scripts/bootstrap_vm.sh
```

The script ends by printing the exact next steps: configure `scripts/config/runtime_paths.env`, source the path loader, then run the weight and dataset download scripts (covered in [Dataset and Weights Setup](4-dataset-and-weights-setup)). For developers who need to modify Geneformer's upstream code, `scripts/install_packages.sh` also accepts `--with-geneformer-source`, which clones the pinned Geneformer commit (with LFS smudging skipped — weights stay separate) and installs it editable into the `geneformer` environment without altering locked dependencies.

Sources: [scripts/bootstrap_vm.sh](scripts/bootstrap_vm.sh#L1-L34), [scripts/install_packages.sh](scripts/install_packages.sh#L28-L85)

## Runtime Path Configuration

### The Four Path Variables

The evaluation harness reads four filesystem locations from environment variables at import time. Two of them are required for any pretrained-model experiment (data and weights); the other two control where outputs land and where experiment YAMLs are read from.

| Variable | What it points to | Shell default (if unset) | Docker default |
|---|---|---|---|
| `SCFM_DATA_PATH` | Benchmark datasets (h5ad) | `$HOME/mnt/DATA` | `/data` |
| `SCFM_MODELS_PATH` | Model weights/checkpoints | `$HOME/mnt/MODELS` | `/models` |
| `SCFM_OUTPUT_PATH` | Run outputs + global `metrics_runs.csv` ledger | `$HOME/mnt/__output_v6` | `/output` |
| `SCFM_PARAMS_PATH` | Custom experiment YAML root (optional) | bundled package `yaml/` | bundled package `yaml/` |

Sources: [src/scfm_cancer_eval/setup_path.py](src/scfm_cancer_eval/setup_path.py#L7-L26), [scripts/config/runtime_paths.env.example](scripts/config/runtime_paths.env.example#L5-L14), [Dockerfile](Dockerfile#L10-L19)

### How Paths Are Resolved

The shell loader `scripts/set_runtime_paths.sh` implements a clean precedence chain. You must **source** it (executing it directly is deliberately blocked with an error, since a subshell could not affect your environment). It first loads an optional config file — by default `scripts/config/runtime_paths.env`, overridable via `SCFM_RUNTIME_CONFIG` — and then exports each variable **only if it is not already set**. This means ad-hoc overrides like `export SCFM_DATA_PATH=/tmp/data` always win over the config file, and if nothing is configured at all you get the historical `$HOME/mnt/...` defaults.

When `SCFM_MODELS_PATH` is set, experiment YAMLs may reference weights with *relative* paths: the `resolve_under_models_path()` helper joins any non-empty relative path onto `MODELS_PATH`, while absolute paths pass through unchanged. This resolution recurses through nested config keys such as `continue_training`.

```bash
# Recommended setup
cp scripts/config/runtime_paths.env.example scripts/config/runtime_paths.env
# edit the copied file, then:
source scripts/set_runtime_paths.sh
```

Sources: [scripts/set_runtime_paths.sh](scripts/set_runtime_paths.sh#L1-L34), [scripts/config/runtime_paths.env.example](scripts/config/runtime_paths.env.example#L1-L6), [src/scfm_cancer_eval/setup_path.py](src/scfm_cancer_eval/setup_path.py#L29-L55)

```mermaid
flowchart TD
    A["Process starts<br/>import setup_path"] --> B{"SCFM_DATA_PATH<br/>set in environment?"}
    B -- "yes" --> C["Use it"]
    B -- "no" --> D["cwd-relative fallback<br/>(cwd + /data)"]
    A2["source set_runtime_paths.sh"] --> E{"runtime_paths.env<br/>exists?"}
    E -- "yes" --> F["source config file"]
    E -- "no" --> G["skip"]
    F --> H{"var already set?"}
    G --> H
    H -- "yes" --> I["leave untouched<br/>(shell override wins)"]
    H -- "no" --> J["export default<br/>$HOME/mnt/..."]
    C --> K["Paths exported →<br/>run_exp resolves YAML +<br/>weights under MODELS_PATH"]
    D --> K
    I --> K
    J --> K
```

Sources: [scripts/set_runtime_paths.sh](scripts/set_runtime_paths.sh#L21-L34), [src/scfm_cancer_eval/setup_path.py](src/scfm_cancer_eval/setup_path.py#L16-L26)

## Verifying Your Installation

Before running a real experiment, the repository provides four verification tasks. The first three are bundled as Pixi tasks; they validate, in increasing depth, that the Python stack imports, that the CUDA toolchain is visible to PyTorch, that the ~hundreds of bundled experiment YAMLs parse, and that the full unittest suite passes.

| Check | Command | What it proves |
|---|---|---|
| Import sanity | `pixi run -e default check-imports` | `yaml, numpy, pandas, anndata, scanpy, torch, scfm_cancer_eval` all import; prints package version |
| GPU visibility | `pixi run verify-gpu` | `torch.cuda.is_available()` and the CUDA version PyTorch was built against |
| Config integrity | `pixi run -e default validate-yaml-syntax` | Every bundled experiment YAML parses |
| Full test suite | `pixi run -e default test` | The unittest discovery suite under `tests/` |

Inside Docker, the equivalent check runs through the image's own Pixi installation:

```bash
docker run --rm --entrypoint pixi \
  scfm-eval:default run -e default check-imports
```

Sources: [pixi.toml](pixi.toml#L32-L42), [docs/installation.md](docs/installation.md#L60-L71), [scripts/bootstrap_vm.sh](scripts/bootstrap_vm.sh#L11-L21)

If `verify-gpu` reports `cuda_available=False` on a GPU machine, the cause is documented directly in the workspace comments: the default feature pulls the CPU-only PyTorch build from conda-forge, so GPU model environments (geneformer, scgpt, scimilarity, …) deliberately override it with `*cuda*` builds and declare `system-requirements: cuda = "12"`. Run model experiments in their model environment, not in `default`.

Sources: [pixi.toml](pixi.toml#L62-L70), [pixi.toml](pixi.toml#L102-L104)

## Project Structure: Installation-Relevant Files

For orientation, here is the subset of the repository tree that governs environments and installation — everything else (analysis notebooks, run scripts, source modules) lives downstream of these files:

```
scfm-benchscope/
├── pixi.toml                  # ← workspace: 12 environments, tasks, dependency pins
├── pixi.lock                  # ← committed lockfile (the reproducibility contract)
├── pyproject.toml             # ← pip-installable core package + CLI entry points
├── Dockerfile                 # ← canonical GPU runtime (build-arg selects env)
├── scripts/
│   ├── bootstrap_vm.sh        # one-shot VM setup + smoke checks
│   ├── install_packages.sh    # pixi install --frozen (+ optional Geneformer source)
│   ├── docker_entrypoint.sh   # execs `pixi run -e $SCFM_PIXI_ENV scfm-eval`
│   ├── set_runtime_paths.sh   # exports SCFM_DATA_PATH / OUTPUT / MODELS
│   ├── scgpt_env.sh           # LD_LIBRARY_PATH fix (activated in GPU envs)
│   ├── pixi_pythonpath_src.sh # PYTHONPATH fix (activated in isolated envs)
│   ├── install_scfoundation_model.sh
│   └── config/
│       ├── runtime_paths.env.example   # copy → runtime_paths.env
│       ├── model_weights.env.example   # (see Dataset and Weights Setup)
│       └── data_download.env.example   # (see Dataset and Weights Setup)
├── scfm_docker/               # per-model Dockerfiles (advanced; see Deep Dive)
└── src/scfm_cancer_eval/
    └── setup_path.py          # reads SCFM_*_PATH at import time
```

Sources: [pixi.toml](pixi.toml#L1-L23), [Dockerfile](Dockerfile#L1-L45), [src/scfm_cancer_eval/setup_path.py](src/scfm_cancer_eval/setup_path.py#L1-L26)

## Where to Go Next

Your installation is complete once `check-imports` passes and your runtime paths are exported. The natural progression from here:

1. **[Quick Start](2-quick-start)** — run your first end-to-end experiment if you have not already.
2. **[Dataset and Weights Setup](4-dataset-and-weights-setup)** — configure `model_weights.env` and `data_download.env`, then fetch the benchmark datasets and pretrained checkpoints your chosen environment expects.
3. **[Running Evaluations → Experiment Runner Pipeline](7-experiment-runner-pipeline)** — understand what happens when `run-exp` executes your YAML.

For deeper background on the mechanisms introduced here, the Deep Dive section expands each one: **[Pixi Environment Isolation](16-pixi-environment-isolation)** dissects the workspace internals, **[Per-Model Docker Images](17-per-model-docker-images)** covers the specialized images under `scfm_docker/`, and **[Evaluating Your Own Model](5-evaluating-your-own-model)** shows how the pip-only path connects to the adapter API.

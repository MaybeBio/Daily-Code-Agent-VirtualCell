

Helical is a unified Python SDK that gives you access to state-of-the-art Bio Foundation Models across genomics, transcriptomics, and single-cell data modalities. Before you can generate your first embeddings, you need three things in place: a **Python 3.12 environment**, a **CUDA-enabled PyTorch installation**, and — depending on which models you plan to use — a handful of **compiled GPU accelerator packages** (Flash Attention, Mamba-SSM). This page walks you through every installation path the repository supports, from a simple `pip install helical` to prebuilt CUDA 13 wheels and containerized environments, and explains how Helical decides at runtime whether your GPU acceleration is actually active.

![Helical](https://github.com/helicalAI/helical/blob/release/docs/assets/logo_and_text_v2.png?raw=true)

## Environment Prerequisites: Why Python 3.12 and Torch 2.10 Are Pinned

Helical enforces a strict version contract that is unusual among Python packages, and understanding *why* prevents the most common installation failures. The `pyproject.toml` declares `requires-python = ">=3.12,<3.13"`, meaning only CPython 3.12.x is accepted — no 3.11, no 3.13. More critically, the dependency on PyTorch is pinned exactly at `torch==2.10.0`, with an explicit comment in the codebase explaining the rationale: prebuilt wheels for the GPU accelerator packages (`flash-attn`, `mamba-ssm`, `causal-conv1d`) are only published for torch 2.10, and only as CUDA 13 + Python 3.12 builds for Linux x86_64. Loosening this pin would force every user to compile these kernels from source, which is the single most error-prone step in the ecosystem — so the maintainers deliberately constrain the whole ABI matrix (CUDA version × torch version × Python version) to one combination where prebuilt binaries exist.

The practical takeaway for you as a beginner: do not fight these pins. Create a dedicated environment with Python 3.12, as the README recommends:

```bash
conda create --name helical-package python=3.12.13
conda activate helical-package
```

The conda step is optional, but it isolates Helical's tightly pinned dependency set (pandas `2.2.2`, scipy `1.13.1`, numpy `>=2.1.3,<2.3`, scanpy, and others) from whatever else lives on your system. Note that scipy `1.13.1` is what forces the `numpy<2.3` ceiling, and `transformers[sentencepiece]>=5.3.0,<5.21` is bounded above because Gemma2 (used by Cell2Sentence) rejects the `sdpa` attention backend in newer releases — the pins form an interlocking system, and the codebase documents each constraint inline.

Sources: [pyproject.toml](/pyproject.toml#L15), [pyproject.toml](/pyproject.toml#L24-L52), [README.md](/README.md#L66-L72)

## Choosing Your Installation Path

Helical supports five installation routes, all converging on the same package. The diagram below summarizes the decision flow — start from the top and follow the branches that match your hardware and the models you intend to run:

```mermaid
flowchart TD
    A["Start: Install Helical"] --> B{"Python 3.12<br/>environment ready?"}
    B -- "No" --> C["conda create -n helical-package<br/>python=3.12.13"]
    C --> D["conda activate helical-package"]
    B -- "Yes" --> D
    D --> E{"GPU + CUDA available?"}
    E -- "CPU only" --> F["pip install helical"]
    E -- "GPU" --> G["pip install helical<br/>--extra-index-url<br/>https://download.pytorch.org/whl/cuXXX"]
    F --> H{"Running SSM models<br/>(HyenaDNA, Caduceus, Helix-mRNA,<br/>Mamba2-mRNA) or need Flash Attention?"}
    G --> H
    H -- "Yes" --> I["pip install helical[mamba-ssm]<br/>OR pip install -r requirements_cuda.txt"]
    H -- "No" --> J["Ready: verify with<br/>torch.cuda.is_available()"]
    I --> J
```

Each path trades convenience against reproducibility. The table below compares them so you can pick deliberately:

| Method | Command | Best For |
|---|---|---|
| PyPI release | `pip install helical` | Most users; stable, tested release |
| Latest from git | `pip install --upgrade git+https://github.com/helicalAI/helical.git` | Getting fixes/features before the next release |
| Clone + local install | `git clone ... && pip install .` | Development, reading source, local modifications |
| Docker | `Dockerfile` (base image ships torch 2.10 + CUDA 13) | Reproducible GPU environment, zero host Python setup |
| Singularity/Apptainer | `singularity.def` | HPC clusters where Docker is unavailable |

Sources: [README.md](/README.md#L66-L94), [README.md](/README.md#L158-L166)

## Core Installation: The Standard Routes

For the default route, the README's recommended command is simply `pip install helical`, which pulls the latest release from PyPI together with all core dependencies — anndata for single-cell data containers, scanpy, transformers, datasets, and the pinned torch 2.10. If you want the newest state of the `main` branch rather than the last tagged release, upgrade directly from the git repository with `pip install --upgrade git+https://github.com/helicalAI/helical.git`. Contributors and anyone planning to read or modify the source should instead clone the repository and install from the local checkout (`git clone https://github.com/helicalAI/helical.git` followed by `pip install .`), which uses the Hatchling build backend declared in `pyproject.toml`.

One detail worth knowing about the git/local routes: `pyproject.toml` sets `allow-direct-references = true` under `[tool.hatch.metadata]`, which is what permits installing the package directly from a git URL. The flip side appears in `requirements_cuda.txt`, where a comment explains that PyPI *rejects* any distribution whose metadata carries a direct-reference dependency — including inside optional extras — which is precisely why the prebuilt accelerator wheels (covered below) live in a separate requirements file rather than in the package metadata.

Sources: [README.md](/README.md#L74-L94), [pyproject.toml](/pyproject.toml#L79-L81), [requirements_cuda.txt](/requirements_cuda.txt#L3-L6)

## GPU-Enabled PyTorch: Installing the Right CUDA Build

The default `pip install helical` command resolves torch from PyPI, and depending on your architecture that wheel may or may not be compiled for CUDA. The README flags this explicitly: *"Sometimes Torch is not installed as the CUDA compiled version (e.g. on different architectures)"*, and gives the remedy — point pip at the PyTorch CUDA wheel index with the version suffix matching your system's CUDA toolkit:

```bash
pip install helical --extra-index-url https://download.pytorch.org/whl/cuXXX
# replace XXX with your CUDA version, e.g. 130 for CUDA 13.0
```

For the repository's own development setup, `pyproject.toml` goes further and wires this into the [uv](https://docs.astral.sh/uv/) package manager: a named index `pytorch-cu130` pointing at `https://download.pytorch.org/whl/cu130` is declared, and `[tool.uv.sources]` forces `torch` to resolve from that index. The inline comment explains the subtle reason — the default PyPI `torch==2.10.0` is a CUDA 12 build that pins `cuda-bindings==12.9.4`, which *collides* with the CUDA 13 `cuda-python`/RAPIDS stack used elsewhere in the project; pulling torch from the `cu130` index resolves it to the CUDA 13 build with matching `cuda-bindings` 13.x. An additional `nvidia` index (`https://pypi.nvidia.com`) supplies the NVIDIA component packages.

After installation, verify your GPU stack in thirty seconds — this is also exactly the condition the runtime checks (next section) depend on:

```python
import torch
print(torch.__version__)           # expect something like 2.10.0+cu130
print(torch.cuda.is_available())   # True when drivers + CUDA build agree
print(torch.cuda.get_device_name(0))
```

Sources: [README.md](/README.md#L78-L84), [pyproject.toml](/pyproject.toml#L83-L96)

## Optional Extras: Model-Specific Dependencies

Helical keeps heavyweight model-specific packages out of the core install using pip **extras** — named dependency groups declared under `[project.optional-dependencies]` in `pyproject.toml`. This matters because some extras pull in packages that require a working CUDA toolchain to build, and you should only pay that cost when you actually need the corresponding models:

| Extra | Packages Installed | Needed For | Command |
|---|---|---|---|
| `mamba-ssm` | `mamba-ssm==2.3.2.post1`, `causal-conv1d==1.6.2.post1` | State-space and mRNA models (HyenaDNA, Caduceus, Helix-mRNA, Mamba2-mRNA family) | `pip install helical[mamba-ssm]` |
| `evo-2` | `biopython==1.85`, `transformer-engine[pytorch]==1.13.0` | Evo 2 genomic foundation model | `pip install .[evo-2]` (local repo) |
| `dev` | `pytest`, `pytest-cov`, `pytest-mock`, `nbmake`, `black` | Test/lint tooling for contributors | `pip install .[dev]` |

The README documents an important **ordering constraint** for the `mamba-ssm` extra: `causal_conv1d` requires `torch` to already be installed at install time, so a fresh machine should install Helical *first* without the extra (which brings in torch), then run a second install *with* `[mamba-ssm]` so the kernels build against the correct torch ABI. The same README note states that a GPU with CUDA is a hard requirement for both `mamba-ssm` and `causal-conv1d` — these packages have no CPU fallback. The README also documents a Tahoe-x1 install step (`pip install helical[tahoe]`) separate from the extras declared in `pyproject.toml`, so treat that as a README-level instruction tied to the Tahoe model's own dependency set.

> [!TIP]
> When building `mamba-ssm` or `flash-attn` from source fails on your cluster, don't debug the compiler toolchain — skip straight to the prebuilt wheels in `requirements_cuda.txt`, which the README offers as the sanctioned escape hatch for exactly this situation.

Sources: [pyproject.toml](/pyproject.toml#L59-L78), [README.md](/README.md#L104-L136), [README.md](/README.md#L138-L156)

## The No-Compile Path: Prebuilt CUDA 13 Accelerator Wheels

If your environment matches the golden ABI combination — **CUDA 13, torch 2.10, CPython 3.12, Linux x86_64** — you can skip compilation entirely. `requirements_cuda.txt` pins direct download URLs for prebuilt release wheels of the three GPU accelerator packages, hosted on the upstream GitHub release pages:

| Package | Pinned Wheel | Role |
|---|---|---|
| `mamba-ssm` | `2.3.2.post1+cu13torch2.10cxx11abiTRUE-cp312` | State-space model kernels |
| `causal-conv1d` | `1.6.2.post1+cu13torch2.10cxx11abiTRUE-cp312` | Causal convolution kernels |
| `flash-attn` | `2.8.3+cu13torch2.10cxx11abiTRUE-cp312` | Flash Attention 2 kernels |

The usage pattern is a deliberate two-step, and the file's comment block spells it out: install Helical normally first, then layer the wheels on top:

```bash
pip install .                       # or: pip install helical
pip install -r requirements_cuda.txt
```

Two constraints from the file's comments are essential to respect. First, torch 2.10 must already be installed *before* running the wheel install, so the ABI (`cu13` / `torch2.10` / `cp312`) matches — mismatched builds fail at import time rather than install time. Second, these direct wheel URLs cannot be moved into `pyproject.toml` extras because PyPI rejects direct-reference dependencies in published metadata; the requirements file exists specifically to sidestep that restriction. If your CUDA/torch/Python combination differs from the pinned one, the README directs you to pick the matching wheel from the [mamba releases page](https://github.com/state-spaces/mamba/releases) and install it by URL — for example `pip install https://github.com/state-spaces/mamba/releases/download/v2.3.2.post1/mamba_ssm-...whl` — so the same strategy scales to other environments, not just the pinned one.

Sources: [requirements_cuda.txt](/requirements_cuda.txt#L1-L19), [README.md](/README.md#L120-L156)

## Flash Attention and Runtime GPU Acceleration

Flash Attention 2 is required by some models and provides a fused, memory-efficient attention kernel for NVIDIA GPUs. The README's install command passes `--no-build-isolation` deliberately — building the kernel against your live torch installation rather than an isolated build environment is what makes ABI matching work:

```bash
pip install flash-attn --no-build-isolation
```

The README pairs this with an **Important** warning: your PyTorch CUDA version must match your system CUDA version, especially for flash-attn, since the kernel is compiled against torch's CUDA headers at build time. Once installed, whether flash attention is *actually used* is decided at runtime by Helical's utility function `select_attn_backend` in `helical/utils/attn_backend.py`, which returns both an attention implementation and a dtype for the transformers `from_pretrained` call:

```mermaid
flowchart TD
    A["Inference request"] --> B{"output_attentions requested?"}
    B -- "Yes" --> C["eager + float32<br/>(weights needed → no fused kernels)"]
    B -- "No" --> D{"model declares FA2 support<br/>AND flash-attn installed<br/>AND device is CUDA?"}
    D -- "Yes" --> E["flash_attention_2 + bfloat16"]
    D -- "No" --> F["sdpa + float32 (PyTorch scaled-dot-product fallback)"]
```

The logic encodes three observable rules. Requesting attention weights forces `("eager", float32)`, because fused kernels don't expose per-head weight matrices. Flash Attention 2 is selected — with `bfloat16` precision — only when all three conditions hold simultaneously: the model class declares HF's `_supports_flash_attn` dispatcher flag, `is_flash_attn_2_available()` returns true (i.e., you installed the package), *and* the target device is CUDA. Everything else falls back to `("sdpa", float32)`, PyTorch's built-in scaled-dot-product attention. For you as a beginner this means a silently missing flash-attn install never breaks your run — you just get the slower `sdpa` path.

> [!TIP]
> Check `torch.cuda.is_available()` right after install — if it returns `False`, the `select_attn_backend` guard will steer every model to the `sdpa` fallback on CPU regardless of whether flash-attn is installed, so fix the CUDA stack before troubleshooting anything else.

Sources: [README.md](/README.md#L96-L102), [attn_backend.py](/helical/utils/attn_backend.py#L6-L35)

## Container-Based Installation: Docker and Singularity

For fully reproducible environments, the repository ships two container definitions. The `Dockerfile` builds on NVIDIA's official runtime image `pytorch/pytorch:2.10.0-cuda13.0-cudnn9-runtime` — which neatly sidesteps the entire torch/CUDA matching problem, since the base image already contains a CUDA 13 torch 2.10 build. On top of that it installs system build tools (`build-essential`, `gcc`, `gfortran`, `wget`, `git`, `curl`), installs Helical from the `main` git branch, sets `NVIDIA_DRIVER_CAPABILITIES` so the container exposes GPU capabilities, and adds `lightning` and `wandb` for training workflows. The commented-out line `# RUN pip install --upgrade helical` shows the PyPI-release alternative if you prefer the stable version inside your own builds.

For HPC environments where Docker daemons are unavailable, `singularity.def` provides an Apptainer definition that bootstraps from the `library/python:3.11` Docker image and, in its `%post` section, installs system tools and `pip install helical`. The README documents the two-command workflow — build a sandbox, then shell into it with GPU passthrough enabled via the `--nv` flag:

```bash
apptainer build --sandbox singularity/helical singularity.def
apptainer shell --nv --fakeroot singularity/helical/
```

A third, model-specific container path exists for Evo 2: its model card documents building a dedicated image from the repository checkout (`docker build -t helical_with_evo_2 .` inside `helical/models/evo_2`) and running it with `docker run -it --gpus all helical_with_evo_2`. Evo 2 is also the one model with an unusual hardware floor — the model card states it is **only runnable on NVIDIA GPUs with compute capability ≥ 8.9** (Ada Lovelace generation and newer), and its conda-based manual recipe pins an older stack (`torch==2.6.0`, `transformer-engine-torch==2.3.0`, `flash-attn==2.8.0.post2`) because Transformer Engine compatibility, not the core Helical ABI, drives its requirements.

Sources: [Dockerfile](/Dockerfile#L1-L21), [singularity.def](/singularity.def#L1-L17), [README.md](/README.md#L158-L166), [evo_2/README.md](/helical/models/evo_2/README.md#L60-L94)

## Post-Install Verification and Troubleshooting

Before loading any model, run a compact verification sequence that exercises each layer of the stack independently — Python version, CUDA-visible torch, and the optional kernels — so that a failure pinpoints its own layer:

```python
import sys; print(sys.version)                      # must be 3.12.x
import torch; print(torch.__version__, torch.cuda.is_available())
from transformers.utils import is_flash_attn_2_available
print(is_flash_attn_2_available())                  # True only if flash-attn installed + CUDA
```

The table below maps the most common beginner symptoms to their root causes and fixes, all drawn from the repository's own documented guidance:

| Symptom | Root Cause | Documented Fix |
|---|---|---|
| `pip install helical` but `torch.cuda.is_available()` is `False` | pip resolved a non-CUDA torch wheel for your architecture | Reinstall with `--extra-index-url https://download.pytorch.org/whl/cuXXX` (e.g. `cu130`), or install CUDA torch first |
| `mamba-ssm`/`causal-conv1d` fails to build from source | No GPU/CUDA toolchain, or long/fragile compilation | Install the prebuilt wheels: `pip install -r requirements_cuda.txt` |
| `causal_conv1d` install error on a fresh machine | `causal_conv1d` requires torch to exist *before* it installs | Two-step install: `pip install helical` first, then `pip install helical[mamba-ssm]` |
| flash-attn build fails | torch CUDA version ≠ system CUDA version | Match both versions; always build with `--no-build-isolation` |
| Flash Attention 2 not used despite installation | Model lacks FA2 dispatcher flag, or device is not CUDA, or `output_attentions` requested | Expected behavior — `select_attn_backend` falls back to `sdpa`/`eager` automatically |
| Evo 2 fails to run on your GPU | Compute capability below 8.9 | Use an Ada Lovelace-generation (or newer) NVIDIA GPU, or the Evo 2 Docker image |

Sources: [README.md](/README.md#L96-L156), [attn_backend.py](/helical/utils/attn_backend.py#L26-L35), [evo_2/README.md](/helical/models/evo_2/README.md#L60-L94)

## What Comes Next

With your environment verified, you're ready to run your first model. The natural progression from here through the documentation catalog:

1. **[Quick Start](2-quick-start)** — a minimal end-to-end embedding generation example to confirm everything works.
2. **[Model Catalog and Selection Guide](4-model-catalog-and-selection-guide)** — choose which foundation model fits your data modality (single-cell RNA, DNA sequence, or mRNA), which also tells you which extras you actually need.
3. **[Hands-On Tutorial Notebooks](5-hands-on-tutorial-notebooks)** — guided notebooks, starting with `Quick-Start-Tutorial.ipynb`.
4. When you want to understand *why* attention backends and precision choices are made deeper in the stack, continue to **[Attention Backends and GPU Acceleration](20-attention-backends-and-gpu-acceleration)**, and for how trained weights land on your machine after install, see **[Weight Downloading and Caching](10-weight-downloading-and-caching)**.

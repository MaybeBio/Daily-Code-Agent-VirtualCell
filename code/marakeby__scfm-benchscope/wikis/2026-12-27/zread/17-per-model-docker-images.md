

Foundation models for single-cell genomics are notorious for incompatible dependency stacks: Geneformer needs pinned `transformers` versions, scGPT requires a conda-built `torchtext` linked against a specific libtorch, and scConcept demands a source-compiled `flash-attn`. This page explains how scfm-benchscope solves this at the container level: a **canonical harness image** that materializes any locked Pixi environment via a build argument, plus a family of **standalone per-model images** in `scfm_docker/` for fully isolated model stacks. You will learn the image taxonomy, how the container entrypoint wires into the `scfm-eval` CLI, the mount contract for data/weights/outputs, and how to choose between the coexisting containerization strategies.

Sources: [Dockerfile](Dockerfile#L1-L3), [pixi.toml](pixi.toml#L1-L10), [scgpt/requirements.scgpt.txt](scfm_docker/scgpt/requirements.scgpt.txt#L1-L26)

## Why Per-Model Isolation Exists

The evaluation harness (Python, torch, scanpy, anndata, scIB metrics) is shared across every model, but each foundation model brings its own dependency constraints that frequently clash. The Pixi workspace solves this locally with **one named environment per model** — `geneformer`, `scgpt`, `scimilarity`, `cellplm`, `scf`, `nicheformer`, `scconcept`, `state`, `scbert` — each solved and installed independently under `.pixi/envs/<name>/`. Docker generalizes the same principle: one image per model, so a model's pins can never poison another model's runtime or the core framework.

Sources: [pixi.toml](pixi.toml#L1-L10), [adding-a-model.md](docs/adding-a-model.md#L94-L98)

The dependency conflicts are concrete, not hypothetical. Geneformer's feature must pin `transformers = ">=4.36,<5"` because Geneformer imports `SpecialTokensMixin`, which was removed in transformers v5, and installs the model from a pinned HuggingFace revision rather than PyPI. scGPT needs conda-forge `torchtext 0.18.*` matched to CUDA-built PyTorch 2.6 because PyPI torchtext wheels break against conda-forge libtorch, plus `numpy <2` to protect older pyarrow bindings. scConcept requires `flash-attn==2.7.*` built with `--no-build-isolation`, one of the most brittle installs in the Python ecosystem. None of these constraints can coexist in a single environment.

Sources: [pixi.toml](pixi.toml#L88-L101), [pixi.toml](pixi.toml#L108-L129), [scconcept.Dockerfile](scfm_docker/base/scconcept.Dockerfile#L33-L34)

## Image Taxonomy: Three Coexisting Strategies

The repository does not commit to a single containerization pattern. Instead, three strategies coexist, each with a distinct role: a **canonical harness image** (root `Dockerfile`) that can materialize any Pixi-locked environment; a **shared base image + per-model derivatives** in `scfm_docker/base/`; and **fully standalone per-model images** in `scfm_docker/<model>/`. A fourth artifact — the multi-environment `scfm_eval` image — bundles all model stacks into one micromamba container as an alternative.

```mermaid
graph TB
    subgraph CAN["Canonical harness path"]
        D["Root Dockerfile<br/>nvidia/cuda:12.1.1-runtime-ubuntu22.04"]
        D -->|"--build-arg SCFM_PIXI_ENV=<env>"| P["pixi install --frozen -e ENV<br/>materializes locked env"]
        P --> EP["docker_entrypoint.sh<br/>pixi run -e ENV scfm-eval"]
    end

    subgraph BASEFAM["scfm_docker/base/ family"]
        SB["Dockerfile → scfm-base:cu128<br/>pytorch 2.7.1 + cu128 + shared sci stack"]
        SB -->|"FROM"| BG["geneformer.Dockerfile"]
        SB -->|"FROM"| BC["cellplm.Dockerfile<br/>(3 lines)"]
    end

    subgraph STAND["scfm_docker/&lt;model&gt;/ standalone"]
        SG["scgpt/<br/>torch 2.1.2 cu12.1"]
        SI["scimilarity/<br/>torch 2.1.2 cu12.1"]
        GF["geneformer/<br/>torch 2.7.1 cu128"]
        CP["cellplm/<br/>torch 2.7.1 cu128"]
        SF["scFoundation/<br/>torch 2.2.2 cu12.1"]
    end

    subgraph ALT["Alternative"]
        ME["scfm_eval/Dockerfile<br/>micromamba, 9 conda envs<br/>one image for all models"]
    end

    ROOT["scfm-eval experiment YAML"] --> CAN
    ROOT --> STAND
    ROOT --> ME
```

Sources: [Dockerfile](Dockerfile#L1-L45), [base/Dockerfile](scfm_docker/base/Dockerfile#L1-L82), [scfm_eval/Dockerfile](scfm_docker/scfm_eval/Dockerfile#L1-L128)

This architecture mirrors the Pixi workspace: the run helper scripts under `run/` select the model environment with `pixi run -e <model>`, and the Docker paths replicate the same "one env per model" boundary inside containers. Docker is the recommended path when you need an isolated runtime (per the installation guide) or are working on a GPU VM without managing the host Python stack.

Sources: [run/run.sh](run/run.sh#L4-L29), [installation.md](docs/installation.md#L59-L67), [running-evaluations.md](docs/running-evaluations.md#L128-L135)

## The Canonical Harness Image: Build-Arg Environment Selection

The root `Dockerfile` is the primary supported container. It starts from `nvidia/cuda:12.1.1-cudnn8-runtime-ubuntu22.04`, installs Pixi v0.66.0, and then — crucially — copies the workspace metadata (`pyproject.toml`, `pixi.toml`, `pixi.lock`) and the `src/` tree *before* running `pixi install --frozen -e "${SCFM_PIXI_ENV}"`. The editable local package is part of the Pixi lock, so its source must be present before a frozen installation can be materialized; this is why the copy order matters.

Sources: [Dockerfile](Dockerfile#L5-L37)

The key design decision is that **the same Dockerfile produces every model image** via the `SCFM_PIXI_ENV` build argument. The header documents the pattern directly:

```bash
# Canonical GPU-capable runtime. The default image installs the core environment.
# Build another locked model environment with:
#   docker build --build-arg SCFM_PIXI_ENV=geneformer -t scfm-eval:geneformer .
```

Because the image installs from the committed `pixi.lock` with `--frozen`, the container contents are bit-for-bit reproducible — the same property that governs local Pixi installs.

Sources: [Dockerfile](Dockerfile#L1-L3), [Dockerfile](Dockerfile#L34-L37), [installation.md](docs/installation.md#L32-L33)

At runtime, the image declares the standard path contract as environment variables and volumes: `/data` maps to `SCFM_DATA_PATH`, `/models` to `SCFM_MODELS_PATH`, and `/output` to `SCFM_OUTPUT_PATH`. The `ENTRYPOINT` hands every argument to `scripts/docker_entrypoint.sh`, which changes into `$SCFM_APP_ROOT` (default `/opt/scfm-eval`), defaults empty invocations to `--help`, and `exec`s `pixi run -e "${SCFM_PIXI_ENV:-default}" scfm-eval "$@"`. The default `CMD ["--help"]` means starting the image with no experiment is safe.

```mermaid
flowchart LR
    A["docker run scfm-eval:geneformer<br/>exp/.../brca_cell_type.yaml"] --> B["ENTRYPOINT<br/>docker_entrypoint.sh"]
    B --> C["cd $SCFM_APP_ROOT<br/>(/opt/scfm-eval)"]
    C --> D{"args empty?"}
    D -->|yes| E["exec pixi run -e ENV<br/>scfm-eval --help"]
    D -->|no| F["exec pixi run -e geneformer<br/>scfm-eval EXP.yaml"]
    F --> G["reads /data, /models<br/>writes /output"]
```

Sources: [Dockerfile](Dockerfile#L14-L17), [Dockerfile](Dockerfile#L41-L44), [docker_entrypoint.sh](scripts/docker_entrypoint.sh#L1-L11), [installation.md](docs/installation.md#L87-L94)

### Operating the canonical image

The documented workflow builds the core image, then a model image, then runs with mounts — data and weights read-only, output writable:

```bash
docker build -t scfm-eval:default .
docker build --build-arg SCFM_PIXI_ENV=geneformer -t scfm-eval:geneformer .

docker run --rm --gpus all \
  -v /path/to/data:/data:ro \
  -v /path/to/models:/models:ro \
  -v "$PWD/output":/output \
  scfm-eval:geneformer \
  exp/geneformer/V1-10M-i2048/brca_cell_type.yaml
```

| Concern | Mechanism | Reference |
| --- | --- | --- |
| Model stack selection | `--build-arg SCFM_PIXI_ENV=<env>` baked at build time | [Dockerfile](Dockerfile#L8-L17) |
| Reproducibility | `pixi install --frozen` against committed `pixi.lock` | [Dockerfile](Dockerfile#L36) |
| Datasets | `-v /path/to/data:/data:ro` → `SCFM_DATA_PATH` | [installation.md](docs/installation.md#L76-L91) |
| Checkpoints | `-v /path/to/models:/models:ro` → `SCFM_MODELS_PATH` | [installation.md](docs/installation.md#L76-L91) |
| Results | `-v "$PWD/output":/output` → `SCFM_OUTPUT_PATH` | [installation.md](docs/installation.md#L79-L84) |
| GPU access | `--gpus all` requires NVIDIA Container Toolkit | [installation.md](docs/installation.md#L94) |
| Post-build verification | `docker run --rm --entrypoint pixi scfm-eval:default run -e default check-imports` | [installation.md](docs/installation.md#L106-L111) |

> [!TIP]
> Build the environment in **at build time, not run time**: because `SCFM_PIXI_ENV` is consumed during `pixi install --frozen`, you cannot switch models at container startup. Plan one image tag per model environment (`scfm-eval:geneformer`, `scfm-eval:scgpt`, …) so the tag name documents the baked-in stack.

Sources: [installation.md](docs/installation.md#L59-L111), [running-evaluations.md](docs/running-evaluations.md#L137-L150)

## The Shared Base Image and Its Derivatives

`scfm_docker/base/Dockerfile` builds `scfm-base:cu128` from `pytorch/pytorch:2.7.1-cuda12.8-cudnn9-devel`. It creates a virtualenv at `/opt/venv`, installs the **shared evaluation stack once** — numpy/scipy/pandas/scikit-learn, plotting, `faiss-cpu`, anndata/scanpy, and the metrics layer (`scib==1.1.5`, `scib-metrics`, `igraph`, `leidenalg`, `harmonypy`, `bbknn`, `umap-learn`, `pynndescent`) — and finishes with a build-time sanity check that imports every critical package, failing the build early if anything is broken.

Sources: [base/Dockerfile](scfm_docker/base/Dockerfile#L1-L2), [base/Dockerfile](scfm_docker/base/Dockerfile#L22-L25), [base/Dockerfile](scfm_docker/base/Dockerfile#L30-L77)

Two model images derive from this base, illustrating the layering pattern at two extremes of complexity. `cellplm.Dockerfile` is the minimal case — three lines: inherit `scfm-base:cu128`, `pip install cellplm`, smoke-test `import CellPLM`. `geneformer.Dockerfile` adds git-lfs, clones the official Geneformer HuggingFace repo, explicitly pins `transformers==4.49.0` with `--force-reinstall` (the project has documented breakage from newer transformers versions), and installs the package editable before the smoke test.

Sources: [base/cellplm.Dockerfile](scfm_docker/base/cellplm.Dockerfile#L1-L3), [base/geneformer.Dockerfile](scfm_docker/base/geneformer.Dockerfile#L8-L27)

Other files in `base/` follow the same *shape* (isolated venv → pinned pins → git install → smoke test) but **do not** inherit `scfm-base:cu128`, because their conflicts are too fundamental for layering. `nicheformer.Dockerfile` uses the older `pytorch/pytorch:2.1.2-cuda12.1` base and pins `numpy<2`, `zarr<3`, `anndata==0.10.8` *before* anything can pull zarr v3. `scconcept.Dockerfile` starts from bare `nvidia/cuda:12.8.0-devel-ubuntu22.04` — no torch base at all — installs `torch==2.7.1+cu128`, then the full flash-attn build chain (`numpy==1.26.4`, `psutil==6.0.0`, `packaging==24.1`, `ninja`, `cmake`) and `flash-attn==2.7.*` with `--no-build-isolation`.

Sources: [base/nicheformer.Dockerfile](scfm_docker/base/nicheformer.Dockerfile#L1-L32), [base/scconcept.Dockerfile](scfm_docker/base/scconcept.Dockerfile#L1-L38)

> [!TIP]
> Every Dockerfile in this repository ends with a **build-time smoke test** — an `import` of the model package — before `CMD`. This converts a broken dependency resolution from a runtime surprise mid-benchmark into an immediate build failure. Replicate this pattern in any image you add for a new model.

Sources: [base/geneformer.Dockerfile](scfm_docker/base/geneformer.Dockerfile#L27), [base/nicheformer.Dockerfile](scfm_docker/base/nicheformer.Dockerfile#L29), [base/scconcept.Dockerfile](scfm_docker/base/scconcept.Dockerfile#L41-L47)

## Standalone Model Images in `scfm_docker/<model>/`

These images are self-contained: each pins its own torch base, copies a requirements file early for layer-cache friendliness, and installs the model. They are the most opinionated images in the repository, with pins chosen to match each model's real constraints rather than a shared stack.

| Image directory | Base image | Signature pins / steps | Smoke test | Companion script |
| --- | --- | --- | --- | --- |
| `geneformer/` | `pytorch/pytorch:2.7.1-cuda12.8-cudnn9-devel` | `requirements.geneformer.txt` copied first (cache); clone HuggingFace `ctheodoris/Geneformer` + `pip install` | `import geneformer` | `run_geneformer.sh` → `geneformer:cu128` |
| `scgpt/` | `pytorch/pytorch:2.1.2-cuda12.1-cudnn8-devel` | `setuptools<81` (keep `pkg_resources`); conda `torchtext=0.16.*`; `numpy<2`, `anndata==0.10.8`, `scvi-tools<1.0`, `jax==0.4.23` | torch + torchtext + scgpt + scvi imports | `run_scgpt.sh` → `scgpt:cu128` |
| `scimilarity/` | `pytorch/pytorch:2.1.2-cuda12.1-cudnn8-devel` | `cmake`; `requirements.scimilarity.txt`; `pip install scimilarity` from PyPI | torch + scimilarity imports | — |
| `cellplm/` | `pytorch/pytorch:2.7.1-cuda12.8-cudnn9-devel` | Full stack inline: scanpy stack, `cellplm`, `scib==1.1.5`, `igraph`/`leidenalg`, integration metrics, JupyterLab + registered ipykernel | `CellPLM` kernel registered | — |
| `scFoundation/` | `pytorch/pytorch:2.2.2-cuda12.1-cudnn8-runtime` | `COPY . /workspace` (repo baked in); `libhdf5-dev`; `scanpy`, `einops`, `local-attention` | — | — |

Sources: [geneformer/Dockerfile](scfm_docker/geneformer/Dockerfile#L1-L25), [scgpt/Dockerfile](scfm_docker/scgpt/Dockerfile#L1-L28), [scgpt/requirements.scgpt.txt](scfm_docker/scgpt/requirements.scgpt.txt#L1-L26), [scimilarity/Dockerfile](scfm_docker/scimilarity/Dockerfile#L1-L26), [cellplm/Dockerfile](scfm_docker/cellplm/Dockerfile#L1-L51), [scFoundation/Dockerfile](scfm_docker/scFoundation/Dockerfile#L1-L33)

The companion scripts wrap build + interactive run into one command. Both follow the same contract — build the tagged image, then `docker run --rm -it --gpus all --shm-size=16g` with the current repository mounted at `/workspace` — but they diverge in cache strategy: `run_geneformer.sh` additionally mounts `$HOME/.cache/huggingface` so HuggingFace weights survive container removal, while `run_scgpt.sh` does not.

```bash
# scfm_docker/geneformer/run_geneformer.sh
IMAGE="geneformer:cu128"
docker build -t "$IMAGE" .
mkdir -p "$HOME/.cache/huggingface"
docker run --rm -it \
  --gpus all \
  --shm-size=16g \
  -v "$PWD":/workspace \
  -v "$HOME/.cache/huggingface":/root/.cache/huggingface \
  "$IMAGE"
```

Sources: [run_geneformer.sh](scfm_docker/geneformer/run_geneformer.sh#L4-L15), [run_scgpt.sh](scfm_docker/scgpt/run_scgpt.sh#L4-L11)

## The Multi-Environment Alternative: One Image, Nine Envs

`scfm_docker/scfm_eval/Dockerfile` takes the opposite approach: a **single container** holding all model stacks simultaneously, using micromamba with `MAMBA_ROOT_PREFIX=/opt/micromamba`. Each model gets its own conda environment created with an explicit Python version: `cellplm` on Python 3.9 (the version its repo recommends), everything else on 3.11. Every env receives the same torch wheel (`torch==${TORCH_VERSION}+${CUDA_WHL}`, defaulting to `2.7.1`/`cu128` via `PIP_EXTRA_INDEX_URL`), plus the model package — and, for cellPLM, the metrics stack (scIB, igraph, leidenalg, harmonypy, bbknn, umap, lisi) needed to evaluate embeddings in-container. After each env, `micromamba clean -a -y` trims caches.

Sources: [scfm_eval/Dockerfile](scfm_docker/scfm_eval/Dockerfile#L1-L11), [scfm_eval/Dockerfile](scfm_docker/scfm_eval/Dockerfile#L44-L60), [scfm_eval/Dockerfile](scfm_docker/scfm_eval/Dockerfile#L53-L125)

This image is best understood as the container analog of "run any model from one machine" — the env selection that `pixi run -e <name>` performs locally becomes `micromamba run -n <name>` inside the container. It trades image size and build time (nine full installs, including the fragile flash-attn build for scConcept) for operational simplicity: one build, one tag, all models.

Sources: [scfm_eval/Dockerfile](scfm_docker/scfm_eval/Dockerfile#L104-L125), [scfm_eval/Dockerfile](scfm_docker/scfm_eval/Dockerfile#L127-L128)

## Choosing a Strategy

| Dimension | Canonical harness image (root `Dockerfile`) | Base-derived (`base/*.Dockerfile`) | Standalone (`<model>/Dockerfile`) | Multi-env (`scfm_eval/`) |
| --- | --- | --- | --- | --- |
| Reproducibility | Locked by `pixi.lock`, `--frozen` install | Manual pins in Dockerfile | Manual pins + requirements files | Torch wheel pinned via ARG |
| Model isolation | One env baked per image | Shared base + thin overlay | Complete isolation | All models coexist |
| Keeps up with repo | Yes — `src/` copied into image | No (model stack only) | Only `scFoundation/` bakes the repo | No |
| Runs `scfm-eval` CLI directly | Yes — via entrypoint | You wire it yourself | You wire it yourself | Per-env via micromamba |
| Best for | Benchmarks, CI, GPU VMs | Quick model-specific sandboxes | Reproducing a model's published environment | Single-machine, all-model setups |

Sources: [Dockerfile](Dockerfile#L30-L44), [scFoundation/Dockerfile](scfm_docker/scFoundation/Dockerfile#L17-L18), [base/cellplm.Dockerfile](scfm_docker/base/cellplm.Dockerfile#L1-L3)

The canonical image is the only path where the container's runtime is guaranteed to match what local Pixi users get, because both materialize the same `pixi.lock`. The `scfm_docker/` family is evidence-gathering infrastructure: it documents, per model, exactly which pins were needed to make the model importable — scGPT's `scvi-tools<1.0` and JAX ABI pins, Geneformer's transformers ceiling, scConcept's flash-attn build chain — and duplicates the constraints that also appear as `[feature.*]` entries in `pixi.toml`.

Sources: [scgpt/requirements.scgpt.txt](scfm_docker/scgpt/requirements.scgpt.txt#L1-L26), [pixi.toml](pixi.toml#L83-L129), [Dockerfile](Dockerfile#L32-L37)

## Where to Go Next

To understand the environment layer these containers materialize — including how feature environments declare CUDA system requirements and activation scripts — continue to [Pixi Environment Isolation](16-pixi-environment-isolation). For the experiment YAMLs you will mount and pass to the container entrypoint, see [Experiment Runner Pipeline](7-experiment-runner-pipeline) and [YAML Composition System](8-yaml-composition-system). Before your first run, provision inputs via [Dataset and Weights Setup](4-dataset-and-weights-setup), and if you are integrating a new model that needs its own image, the adapter-first workflow in [Evaluating Your Own Model](5-evaluating-your-own-model) shows that adapters need no registry entry — only an importable module in whichever environment (or container) you run.

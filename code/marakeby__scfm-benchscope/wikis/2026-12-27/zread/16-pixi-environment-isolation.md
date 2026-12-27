

Benchmarking a dozen single-cell foundation models means reconciling dependency stacks that actively contradict each other — Geneformer needs `transformers <5`, scGPT needs a conda-forge `torchtext` linked against a specific libtorch, scimilarity breaks on `zarr 3`, and the legacy scBERT stack still runs Python 3.9 with torch 1.8. This page explains how `scfm-benchscope` solves that problem with a **single Pixi workspace** that materializes one install prefix per model, how conflicts are engineered away at the manifest level, and how the locked environments compose with the per-model Docker images. It covers the *why* and the *mechanics*; for the installation commands themselves see [Installation and Environments](3-installation-and-environments).

Sources: [pixi.toml](pixi.toml#L1-L11), [docs/installation.md](docs/installation.md#L3-L7), [README.md](README.md#L14-L16)

## Why Benchmarking Needs Per-Model Environments

A shared "benchmark environment" is the naive approach — install every model's dependencies into one conda env. This repository explicitly rejects it, and the manifest header states the design contract: "one env per model" means separate named environments (geneformer, scvi, …), not one conda env for the whole repo, with each `[environments]` entry solved and installed independently under `.pixi/envs/<name>/`. The README reinforces this as the primary value proposition: "Pixi is the recommended way to run the repository because model dependencies are isolated in separate environments."

The stakes are concrete, not stylistic. The scGPT stack pins `numpy >=1.26,<2.0` because NumPy 2 breaks older pyarrow bindings in the scGPT wheel set; the nicheformer stack needs `scanpy >=1.9,<1.10` because scib 1.1.x imports a scanpy internal removed in 1.10+. Any single-environment solution would force one model's pins onto all others and silently corrupt results — exactly what a benchmark must never do.

Sources: [pixi.toml](pixi.toml#L1-L11), [README.md](README.md#L14-L16), [pixi.toml](pixi.toml#L123-L124), [pixi.toml](pixi.toml#L200-L201)

## Workspace Anatomy: One Manifest, Twelve Environments

The entire isolation system lives in one file, `pixi.toml`, which declares a workspace named `scfm_eval` restricted to `linux-64` (GCP training VMs) with conda-forge as the sole channel. Conceptually, the manifest has three layers: a **shared harness** in `[dependencies]`/`[pypi-dependencies]` (Python 3.11, scanpy, anndata, scikit-learn, CPU torch, scib metrics, and an editable install of `scfm-cancer-eval` itself), **model stacks** declared as `[feature.*]` tables, and a final **`[environments]` section** that composes features into 12 named environments.

The following diagram shows how the three composition patterns feed the lockfile and, ultimately, one install prefix per environment. Prerequisite: Pixi solves each named environment independently and writes an exact package manifest per environment/platform into `pixi.lock`; installing materializes the resolved packages under `.pixi/envs/<name>/` inside the repository.

```mermaid
flowchart TB
    subgraph MANIFEST["pixi.toml — workspace scfm_eval, linux-64"]
        HARNESS["Shared harness dependencies<br/>python 3.11 · scanpy · anndata · scikit-learn<br/>torch >= 2.1 CPU · scib · editable scfm-cancer-eval"]
        subgraph OVERLAYS["Feature overlays (reuse harness)"]
            F1["scvi · geneformer · scgpt<br/>scimilarity · cellplm · state · scf"]
        end
        subgraph ISO["no-default-feature = true"]
            F2["scbert — torch 1.8 · python 3.9"]
            F3["nicheformer · scconcept — git models, re-pinned harness"]
            F4["r-seurat — R >= 4.3 · Seurat >= 5"]
        end
    end
    HARNESS -->|"default = empty"| E1["default"]
    HARNESS -->|"harness + one feature"| E2["scvi · geneformer · scgpt<br/>scimilarity · cellplm · state · scf"]
    ISO -->|"solved without harness"| E3["scbert · nicheformer<br/>scconcept · r-seurat"]
    E1 --> LOCK["pixi.lock — exact conda + PyPI URLs per environment"]
    E2 --> LOCK
    E3 --> LOCK
    LOCK --> PREFIX["pixi install --frozen<br/>.pixi/envs/ENV-NAME/ — independent prefixes"]
```

The full environment inventory:

| Environment | Composition pattern | Model stack highlights | CUDA torch |
|---|---|---|---|
| `default` | Harness only | PCA/HVG baselines, viz, classifiers, Jupyter | No (CPU builds) |
| `scvi` | Harness + overlay | `scvi-tools >= 1.1` | No |
| `geneformer` | Harness + overlay | `transformers <5`, `datasets >= 2.16`, Geneformer pinned to HF revision `fcd26c4` | Yes |
| `scgpt` | Harness + overlay | conda-forge `torchtext 0.18`, scGPT from GitHub, `numpy < 2` | Yes |
| `scimilarity` | Harness + overlay | `scimilarity >= 0.2`, `zarr >= 2.18,<3` | Yes |
| `cellplm` | Harness + overlay | `cellplm`, conda-forge `louvain`, `setuptools < 82` | Yes |
| `state` | Harness + overlay | `arc-state >= 0.10` (SE-600M) | Yes |
| `scf` | Harness + overlay | scFoundation installed via `pixi run install-scfoundation` | Yes |
| `scbert` | Fully isolated | `torch ==1.8.1`, `transformers ==4.6.1`, `scanpy ==1.7.2`, Python 3.9 | No |
| `nicheformer` | Fully isolated | HF Nicheformer, `scanpy >=1.9,<1.10`, `zarr <3` | Yes |
| `scconcept` | Fully isolated | scConcept from GitHub, `flash-attn` built without isolation, `fsspec ==2025.9.0` | Yes |
| `r-seurat` | Fully isolated (non-Python) | `r-base >= 4.3`, `r-seurat >= 5.0`, `r-hdf5r` | No |

Sources: [pixi.toml](pixi.toml#L25-L30), [pixi.toml](pixi.toml#L51-L81), [pixi.toml](pixi.toml#L313-L336)

## Three Composition Patterns, One Solve Independence Rule

The manifest's most consequential decision is stated in the comment directly above `[environments]`: **each environment is solved independently (no shared solve-group), so conflicting stacks such as scgpt vs scvi-tools never pin each other**. This is what makes the overlay pattern safe — adding scGPT's `numpy <2` cap to the `scgpt` environment cannot leak into `geneformer`, because the two environments are separate solves with separate lockfile sections.

> [!TIP]
> Because there is no shared solve-group, the 12 environments function as 12 independent worlds: `pixi.lock` records a separate package list per environment, and `pixi install -e <name>` touches only that environment's prefix. A stale or broken environment never blocks the others.

The three patterns in the inventory table deserve a precise definition. The **overlay pattern** (scvi, geneformer, scgpt, scimilarity, cellplm, state, scf) lists features after an implicit default, so the environment inherits the entire harness plus one model stack — sufficient when the model's pins are compatible with the harness baseline. The **fully isolated pattern** (`no-default-feature = true`, used by scbert, nicheformer, scconcept, r-seurat) opts out of the shared `[dependencies]` entirely and re-lists every needed package in the feature itself, including harness pieces like scib and scikit-learn; the manifest comment calls this out explicitly for scbert and for the GitHub-only models with pins incompatible with default. Finally, **r-seurat** demonstrates that the workspace is not Python-bound — it resolves R 4.3+ with Seurat 5 from conda-forge, isolated from all torch stacks.

Sources: [pixi.toml](pixi.toml#L313-L318), [pixi.toml](pixi.toml#L329-L336), [pixi.toml](pixi.toml#L274-L286), [pixi.toml](pixi.toml#L287-L311)

## Conflict-Driven Dependency Engineering

Each feature table is a record of a specific upstream incompatibility and the resolution chosen for it. This is the archaeology layer of the manifest — the table below extracts the documented conflict for each model stack and the exact mechanism that neutralizes it.

| Environment | Upstream conflict (as documented) | Resolution in `pixi.toml` |
|---|---|---|
| `geneformer` | Geneformer imports `SpecialTokensMixin`, removed in transformers v5 | Pin `transformers >=4.36,<5`; install Geneformer from its Hugging Face repo at a pinned `rev`, recorded by the lockfile |
| `geneformer` | `datasets` pins `fsspec==2026.3.0` | Cap `fsspec >=2023.12.0,<2026.3` in the shared harness so the pin never collides |
| `scgpt` | PyPI torchtext wheels link against pip-torch and break against conda-forge libtorch | Use conda-forge `torchtext 0.18.*` with matching `pytorch 2.6.*`; feature restricted to `linux-64` |
| `scgpt` | `scgpt.utils.util` imports IPython at import time, unlisted in upstream deps | Add `ipython = "*"` to the feature's pypi-dependencies |
| `scimilarity` | `cell_embedding.py` checks `isinstance(..., zarr.core.Array)`; zarr 3 removed that API | Pin `zarr >=2.18,<3` |
| `cellplm` | pydance's `louvain` dependency resolves to a pip sdist that builds igraph via CMake | Substitute conda-forge binary `louvain >=0.8.2` + `python-igraph` |
| `cellplm` | conda-forge louvain imports `pkg_resources`; setuptools ≥82 dropped it | Pin `setuptools >=70,<82` |
| `nicheformer` | scib 1.1.x imports `scanpy._utils.deprecated_arg_names`, removed in scanpy 1.10+ | Pin `scanpy >=1.9,<1.10` inside the isolated feature |
| `scconcept` | flash-attn's setup.py imports torch, which pip build isolation hides | `pypi-options.no-build-isolation = ["flash-attn"]`; conda torch declared *before* pip deps so the build sees it |
| `scconcept` | lamin_dataloader/s3fs chain needs `fsspec 2025.9.x` | Pin `fsspec ==2025.9.0` |
| `scf` | scFoundation has no root PyPI package at all | No pypi entry — instead the `install-scfoundation` task clones into `third_party/scFoundation` and `pip install -e` the `model/` subfolder |

Sources: [pixi.toml](pixi.toml#L88-L94), [pixi.toml](pixi.toml#L64-L66), [pixi.toml](pixi.toml#L104-L129), [pixi.toml](pixi.toml#L138-L139), [pixi.toml](pixi.toml#L147-L164), [pixi.toml](pixi.toml#L200-L203), [pixi.toml](pixi.toml#L211-L222), [pixi.toml](pixi.toml#L214-L216), [pixi.toml](pixi.toml#L21-L23)

> [!TIP]
> The scf environment is the case study in *out-of-band* resolution: because an upstream model ships no PyPI package, the workspace defines an idempotent task (`install-scfoundation`) that clones and editable-installs the model *inside* the already-locked environment — the lockfile stays authoritative for everything else.

## GPU Enablement via CUDA System Requirements

The default harness deliberately installs **CPU** PyTorch builds from conda-forge, with the manifest noting that a CUDA overlay can be added locally or Docker used instead. Every GPU-bound model feature then performs two coordinated actions: it declares `[feature.*.system-requirements] cuda = "12"`, which makes the solver require the conda virtual package `__cuda` (so installation fails fast on machines without a CUDA 12 driver), and it re-declares `pytorch`/`torchvision` with the matchspec `build = "*cuda*"` — on linux-64, CPU builds are tagged `cpu_mkl`, so the wildcard selects only CUDA-enabled builds.

This pattern repeats identically across geneformer, scgpt, scimilarity, cellplm, nicheformer_isolated, scconcept_isolated, state, and scf. The workspace also ships a `verify-gpu` task that prints `torch.cuda.is_available()` and the torch CUDA version, so a mis-configured stack surfaces in seconds rather than mid-run. The comment on the harness pin makes the fallback explicit: run `pixi run verify-gpu`; if CUDA is False, add a Linux+CUDA PyTorch channel override or use Docker.

Sources: [pixi.toml](pixi.toml#L66-L72), [pixi.toml](pixi.toml#L96-L102), [pixi.toml](pixi.toml#L111-L114), [pixi.toml](pixi.toml#L171-L181), [pixi.toml](pixi.toml#L242-L248), [pixi.toml](pixi.toml#L43)

## Activation Scripts: Bridging Environments to Host and Harness

Dependency pins solve most conflicts, but two classes of problems only manifest *at runtime* — and Pixi's per-feature `[feature.*.activation]` scripts handle them by exporting environment variables before every `pixi run`/`pixi shell` in that environment. The first script, `scripts/scgpt_env.sh`, prepends `${CONDA_PREFIX}/lib` to `LD_LIBRARY_PATH`; its header explains that matplotlib/torch wheels reference symbols from a newer libstdc++ than some host systems ship, so the conda-forge copy inside the environment prefix must win. It is attached to the scgpt, scimilarity, cellplm, state, and scf features.

The second script, `scripts/pixi_pythonpath_src.sh`, serves the fully isolated environments. Because those environments intentionally do **not** install `scfm-cancer-eval` as a package (their pins often conflict with the harness's), the script reconstructs access to the harness by exporting `PYTHONPATH="${PIXI_PROJECT_ROOT}/src"` — Pixi sets `PIXI_PROJECT_ROOT` automatically, so the harness resolves regardless of the working directory. The script also suppresses `DeprecationWarning` scoped precisely to the pandas package, because nicheformer's pandas 1.5.3 pin emits warnings against newer NumPy that must not be fixed by upgrading either side.

The interaction between activation scripts, environment selection, and the evaluation harness is summarized below:

```mermaid
sequenceDiagram
    participant U as Developer
    participant P as pixi CLI
    participant A as Activation scripts
    participant H as scfm_cancer_eval harness
    U->>P: pixi run -e geneformer run-exp exp/geneformer/...yaml
    P->>P: select prefix .pixi/envs/geneformer
    P->>A: execute feature activation scripts
    A-->>P: export LD_LIBRARY_PATH / PYTHONPATH / PYTHONWARNINGS
    P->>H: python -m scfm_cancer_eval.run.run_exp YAML
    H->>H: read SCFM_DATA_PATH, SCFM_MODELS_PATH, SCFM_OUTPUT_PATH
    H-->>U: results.json, metrics.json, data.h5ad in run directory
```

Sources: [scripts/scgpt_env.sh](scripts/scgpt_env.sh#L1-L7), [scripts/pixi_pythonpath_src.sh](scripts/pixi_pythonpath_src.sh#L1-L16), [pixi.toml](pixi.toml#L116-L117), [pixi.toml](pixi.toml#L217-L218), [pixi.toml](pixi.toml#L182-L183)

## Harness Access: Editable Install vs PYTHONPATH Shim

The two scripts above encode a deeper architectural choice about *how* each pattern reaches the evaluation harness. Overlay environments install the repository itself as an editable PyPI dependency — `pixi.toml` declares `"scfm-cancer-eval" = { path = ".", editable = true }` with the comment that every Pixi env can then run `python -m scfm_cancer_eval.run.run_exp`. Isolated environments skip that install and rely on the PYTHONPATH shim, trading packaging metadata for pin freedom.

| Aspect | Overlay environments (`default`-based) | Isolated environments (`no-default-feature`) |
|---|---|---|
| Harness delivery mechanism | Editable PyPI dependency of the repo itself | `PYTHONPATH=${PIXI_PROJECT_ROOT}/src` via activation script |
| Recorded in `pixi.lock` | Yes — editable package is part of the lock | No — harness re-pinned by hand as PyPI deps if needed |
| Typical users | scvi, geneformer, scgpt, scimilarity, cellplm, state, scf | scbert, nicheformer, scconcept, r-seurat |
| Constraint | Repo's own pin set must stay solver-compatible | Harness deps duplicated per feature; drift possible |

Sources: [pixi.toml](pixi.toml#L74-L81), [scripts/pixi_pythonpath_src.sh](scripts/pixi_pythonpath_src.sh#L1-L7), [pixi.toml](pixi.toml#L192-L203)

## Lockfile Discipline and Frozen Installation

Reproducibility rests on the committed `pixi.lock` (20,562 lines, lockfile format version 6). The file records, per environment and per platform, the exact source URL of every package — conda packages as full conda-forge `.conda` URLs and PyPI packages as `https://pypi.org/simple` indexes with options such as `pypi-prerelease-mode`. Because every model feature's git dependency is recorded at a pinned revision (Geneformer at `fcd26c4...`), the lockfile is the complete, closed description of all 12 environments.

Installation therefore always uses the frozen flag: `pixi install --frozen`, which refuses to re-resolve and installs exactly what the lock records — the docs note that "Pixi uses the committed `pixi.lock`. Weights and datasets are not inside the environments." The machine bootstrap path wraps this in `scripts/install_packages.sh`, which installs Pixi itself via the official `pixi.sh` installer if absent, then runs `pixi install --frozen`; `scripts/bootstrap_vm.sh` chains that with smoke checks (`pixi run -e default check-imports`, `pixi run verify-gpu`) and an `nvidia-smi` probe. For Geneformer developers, the same script offers `--with-geneformer-source`, which clones the pinned upstream checkout and injects it with `pixi run -e geneformer pip install --no-deps -e` — deliberately `--no-deps` so the locked dependency set is never mutated.

> [!TIP]
> Frozen installs are stricter than they look: since the editable `scfm-cancer-eval` package is part of the lock, `pixi install --frozen` requires `pyproject.toml` and `src/` to exist in the workspace before it can materialize anything. This is exactly why the Docker build copies the package source into the image *before* running the frozen install.

Sources: [pixi.lock](pixi.lock#L1-L11), [docs/installation.md](docs/installation.md#L13-L33), [scripts/install_packages.sh](scripts/install_packages.sh#L41-L49), [scripts/install_packages.sh](scripts/install_packages.sh#L51-L82), [scripts/bootstrap_vm.sh](scripts/bootstrap_vm.sh#L12-L23), [pixi.toml](pixi.toml#L92-L94)

## The Task Layer: Idempotent Entry Points

Pixi tasks turn the environments into a stable command surface — every task is defined once in `[tasks]` and executed inside whichever environment you select with `-e`. The two layers of indirection (`-e` for dependencies, task for the command) mean the *same* task name runs the *right* dependency stack for the model being evaluated.

| Task | Command | Purpose |
|---|---|---|
| `run-exp` | `python -m scfm_cancer_eval.run.run_exp` | Main experiment runner; takes a YAML path (relative to the bundled `yaml/` tree) |
| `check-imports` | Inline Python import probe | Sanity check that yaml/numpy/pandas/anndata/scanpy/torch and the package resolve in the active env |
| `test` | `python -m unittest discover -s tests` | Run the test suite in the current environment |
| `validate-yaml-syntax` | `python scripts/validate_all_yaml.py --skip-exp` | Validate all bundled experiment configs |
| `verify-gpu` | Inline torch CUDA probe | Confirm CUDA builds actually see the GPU |
| `install-packages` / `bootstrap-vm` | `scripts/install_packages.sh` / `scripts/bootstrap_vm.sh` | Frozen environment installation / full VM setup |
| `download-models` / `download-data` | weight/data download scripts | Provision artifacts (kept outside environments by design) |
| `install-scfoundation` | `scripts/install_scfoundation_model.sh` | Clone + editable-install scFoundation into the `scf` env |

In practice the repository's own `run/` scripts are thin wrappers over this surface: `run/run.sh` demonstrates the per-model `-e` selection (`pixi run -e scgpt …`, `pixi run -e geneformer …`, including the isolated `pixi run -e scconcept`), while model-specific scripts such as `run/eval_scgpt_human.sh` fan out a full benchmark campaign — embedding plus four classification tasks across BRCA, LUAD, CRC, and melanoma — all through `pixi run -e scgpt scfm-eval <yaml>`.

Sources: [pixi.toml](pixi.toml#L32-L45), [run/run.sh](run/run.sh#L4-L29), [run/eval_scgpt_human.sh](run/eval_scgpt_human.sh#L1-L21), [pixi.toml](pixi.toml#L33)

## Composing Isolation Layers: Pixi Inside Docker

Pixi and Docker are not competing strategies here — the root `Dockerfile` builds the per-model images **on top of** the locked Pixi environments. The image (nvidia/cuda:12.1.1 runtime on Ubuntu 22.04) installs Pixi itself at a pinned version (`PIXI_VERSION=0.66.0`), copies the manifest, the lockfile, and the package source, then materializes exactly one locked environment chosen at build time via `--build-arg SCFM_PIXI_ENV=geneformer` (default `default`), running `pixi install --frozen -e "${SCFM_PIXI_ENV}"` followed by a cache clean. At runtime, the container entrypoint is a two-line script that dispatches everything back into Pixi: `exec pixi run -e "${SCFM_PIXI_ENV:-default}" scfm-eval "$@"`.

This composition means a single environment definition serves two execution modes: bare-metal on a GPU VM (`pixi run -e geneformer …`) and containerized (`docker run scfm-eval:geneformer …`), both guaranteed identical by the same `pixi.lock` section. Data, weights, and output remain outside the environment either way — mounted at `/data`, `/models`, `/output` and mapped to `SCFM_DATA_PATH` / `SCFM_MODELS_PATH` / `SCFM_OUTPUT_PATH`.

```mermaid
flowchart LR
    M["pixi.toml + pixi.lock<br/>(committed)"] -->|"pixi install --frozen -e SCFM_PIXI_ENV"| I["Docker image<br/>nvidia/cuda:12.1 runtime<br/>+ Pixi 0.66.0"]
    B["--build-arg SCFM_PIXI_ENV=geneformer"] --> I
    I --> E["docker_entrypoint.sh<br/>exec pixi run -e ENV scfm-eval"]
    V["Volumes: /data /models /output<br/>SCFM_DATA_PATH · SCFM_MODELS_PATH · SCFM_OUTPUT_PATH"] --> E
    E --> R["Identical results on VM or container<br/>(same lockfile section)"]
```

The per-model Dockerfiles under `scfm_docker/` extend this foundation with model-specific runtime concerns — that layer is covered in [Per-Model Docker Images](17-per-model-docker-images).

Sources: [Dockerfile](Dockerfile#L1-L8), [Dockerfile](Dockerfile#L27-L37), [scripts/docker_entrypoint.sh](scripts/docker_entrypoint.sh#L1-L11), [docs/installation.md](docs/installation.md#L59-L94)

## What Lives Outside the Environments

The isolation boundary is deliberate: environments contain *code and pinned dependencies only*. Weights and datasets are explicitly excluded ("Weights remain separate: use scripts/download_model_weights.sh"; "Weights and datasets are not inside the environments"), and runtime locations flow in through three environment variables — `SCFM_DATA_PATH`, `SCFM_MODELS_PATH`, `SCFM_OUTPUT_PATH` — that the harness's `setup_path.py` consumes. On a VM, `source scripts/set_runtime_paths.sh` exports them from an optional config file, defaulting to a `$HOME/mnt/` layout; pre-set variables are left untouched so CI or interactive overrides win.

This separation has a practical consequence for intermediate users: switching models never re-downloads data (the dataset tree is shared across all 12 environments), and re-creating an environment never invalidates model weights. The editable-package-in-lock nuance from the lockfile section is the one exception where environment materialization depends on repository content — everything else under `/data` and `/models` is orthogonal.

Sources: [pixi.toml](pixi.toml#L92-L93), [docs/installation.md](docs/installation.md#L32-L33), [scripts/set_runtime_paths.sh](scripts/set_runtime_paths.sh#L1-L14), [scripts/set_runtime_paths.sh](scripts/set_runtime_paths.sh#L24-L34), [Dockerfile](Dockerfile#L14-L17)

## Verification Workflow

The workspace ships a graduated verification ladder, from symbol resolution to GPU visibility to full tests: `pixi run -e default check-imports` confirms the interpreter sees every harness library and reports the package version; `pixi run -e default validate-yaml-syntax` validates all bundled experiment configs without executing them; `pixi run -e default test` runs the unittest suite; and `pixi run verify-gpu` (plus the bootstrap script's `nvidia-smi` probe) confirms CUDA-enabled builds actually reach the accelerator. The installation guide prescribes exactly this sequence for both Pixi and Docker installs — inside a container, the equivalent check runs as `docker run --rm --entrypoint pixi scfm-eval:default run -e default check-imports`, which again exercises the Pixi-in-Docker composition.

Sources: [pixi.toml](pixi.toml#L35-L43), [docs/installation.md](docs/installation.md#L96-L111), [scripts/bootstrap_vm.sh](scripts/bootstrap_vm.sh#L15-L23)

## Where to Go Next

This page covered the environment layer in isolation; three adjacent pages complete the picture. For the day-to-day commands (installing Pixi, choosing between Pixi/pip/Docker), return to [Installation and Environments](3-installation-and-environments). To understand what `run-exp` actually executes with a selected environment — the runner loop that turns a YAML experiment into a results directory — continue to [Experiment Runner Pipeline](7-experiment-runner-pipeline), and for how those YAML paths resolve into merged configuration, see [YAML Composition System](8-yaml-composition-system). For the Docker layer built atop these locked environments, proceed to [Per-Model Docker Images](17-per-model-docker-images), and for provisioning the data and weights that environments deliberately exclude, see [Dataset and Weights Setup](4-dataset-and-weights-setup).
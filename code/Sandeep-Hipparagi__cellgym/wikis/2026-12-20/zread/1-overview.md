

This page introduces **CellGym** — an open-source, biologically grounded Reinforcement Learning (RL) virtual laboratory built on top of Google DeepMind's [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) biological foundation model. Here you will learn what problem CellGym solves, the core concepts behind it, how its major components fit together, and where to go next in this documentation. No prior experience with biology or RL environments is required.

Sources: [README.md](README.md#L1-L3), [pyproject.toml](pyproject.toml#L8-L10)

## What Is CellGym?

Training RL agents on real wet-lab biology is slow, expensive, and often impossible to repeat. CellGym removes that barrier by pairing the `cellgemma-e4b` foundation model with a **Gymnasium-compatible Partially Observable Markov Decision Process (POMDP)** virtual lab. Inside this lab, an RL agent learns *multi-step experimental protocols* — such as sequential drug screening, combinatorial CRISPR target discovery, and reversing drug resistance — entirely in software before anyone touches a real pipette. The project ships a live web demo on [Vercel](https://cellgym-gamma.vercel.app), a [CellGemma Studio on Hugging Face](https://huggingface.co/spaces/Sandeep4235/cellgemma), and community-maintained [GGUF weights](https://huggingface.co/Sandeep4235/cellgemma-e4b-GGUF) for running inference on laptops.

Sources: [README.md](README.md#L3-L5)

The flagship demonstration is the **`thyroid_gpnmb` benchmark**: an agent must design a sequence of interventions that raises the GPNMB biomarker in thyroid cancer cell lines (e.g., `B-CPAP`) enough for CAR-T immune cells to attack the tumor. The screenshot below shows a trained agent completing this in three steps, achieving a 5.86× GPNMB fold-change and 0.729 CAR-T killing efficiency.

![CellGym RL Virtual Lab showing a B-CPAP Marimastat 3-step trajectory reaching 5.86x GPNMB fold-change and 0.729 CAR-T killing](https://github.com/Sandeep-Hipparagi/cellgym/blob/main/docs/assets/rl-virtual-lab-bcpap.png?raw=true)

Sources: [README.md](README.md#L9-L16)

## Core Concepts at a Glance

CellGym models biology as a decision-making problem. The agent observes partial measurements of a simulated cell population, chooses an **intervention** (a drug, a cytokine, or a CRISPR edit), and receives a reward based on how the population responds. The table below maps each concept to its role — these are the vocabulary terms used throughout the documentation.

| Concept | Role in the System | Where It Lives |
| :--- | :--- | :--- |
| **BioLabEnv** | The Gymnasium `env` that simulates a virtual wet lab as a POMDP | `src/cellgym/envs/biolab_env.py` |
| **Intervention** | One of `SMALL_MOLECULE`, `CYTOKINE`, `CRISPR`, `PATIENT_TUMOR_BASELINE`, or `DECLARE_RESISTANT` | `src/cellgym/types.py` |
| **Cell Population State** | Latent truth: 64 subclones × ~20,000 genes, viability, passage, stress | `src/cellgym/biology/state.py` |
| **Assay Readout** | What the agent can *measure*: `VIABILITY_ONLY`, `TARGETED_PANEL_50`, `BULK_RNA_SEQ`, `FULL_SCRNA_SEQ` | `src/cellgym/envs/biolab_env.py` |
| **CellGemma Backend** | Pluggable inference engine that predicts perturbation effects | `src/cellgym/backends/` |
| **Task / RewardRegistry** | Defines success criteria for an experiment (e.g., `sensitization`) | `src/cellgym/envs/tasks/` |
| **TrajectoryExporter** | Records rollouts to Parquet and AnnData (`.h5ad`) files | `src/cellgym/logging/trajectory_exporter.py` |

Sources: [src/cellgym/types.py](src/cellgym/types.py#L6-L12), [src/cellgym/__init__.py](src/cellgym/__init__.py#L17-L20)

Interventions deserve special attention because they are the agent's *only* way to influence the simulation. The five supported classes are: **small molecules** (drug-like compounds identified by name or SMILES), **cytokines** (immune signaling proteins such as `IFNG`), **CRISPR** edits (gene knockdowns, capped at two simultaneous targets), **patient tumor baselines** (establishing the starting culture), and **`DECLARE_RESISTANT`** (a protocol action that ends the episode with a resistance verdict). Each intervention class carries its own cost and duration in the lab budget.

Sources: [src/cellgym/types.py](src/cellgym/types.py#L6-L15), [src/cellgym/config.py](src/cellgym/config.py#L65-L74)

## How the Pieces Fit Together

The architecture follows a clean separation between *decision-making*, *biological simulation*, and *inference*. An agent (either the bundled `BaselinePPOAgent`, a `RandomAgent`, or your own policy) submits actions to `BioLabEnv`. The environment passes each intervention through a chain of biological guardrails — budget, out-of-distribution checks, Hill-kinetics dose response, scRNA-seq noise — and queries a **CellGemma backend** to determine the perturbation's effect before returning a partially observed measurement and reward to the agent.

```mermaid
flowchart TB
    subgraph CLIENT["Client Layer"]
        UI["Browser UI<br/>RL Virtual Lab"]
        CLI["Scripts<br/>examples/*.py"]
    end

    subgraph POLICY["RL Policy Layer"]
        API["FastAPI<br/>/api/simulate"]
        PPO["BaselinePPOAgent"]
    end

    subgraph ENV["BioLabEnv — Biological POMDP"]
        L5["L5: LabBudgetManager<br/>USD · hours · viability gate"]
        L4["L4: OODGuard<br/>SMILES/dose checks + uncertainty"]
        L2["L2: CellGemmaTransition<br/>Hill kinetics + saturation"]
        L1["L1: CellPopulationState<br/>64 subclones × 20k genes"]
        L3["L3: AssayNoiseInjector<br/>NB noise + dropout"]
    end

    subgraph BACKENDS["Inference Backends"]
        MOCK["MockCellGemmaBackend<br/>CPU / CI"]
        GGUF["LlamaCppCellGemmaBackend<br/>GGUF weights"]
        HF["HuggingFaceCellGemmaBackend<br/>google/cellgemma-e4b"]
    end

    UI --> API
    API --> PPO
    CLI --> PPO
    PPO -->|"action"| L5
    L5 -->|"gate"| L4 -->|"validated"| L2
    L2 -->|"latent update"| L1 -->|"true expression"| L3
    L3 -->|"masked obs + reward"| PPO
    L2 -->|"perturbation query"| MOCK & GGUF & HF
    PPO -->|"rollouts"| EXP["TrajectoryExporter<br/>Parquet / .h5ad"]
```

The central idea is the **inference backend abstraction**: `MockCellGemmaBackend`, `LlamaCppCellGemmaBackend`, and `HuggingFaceCellGemmaBackend` are interchangeable engines that all answer the same question — "what happens to gene expression after this perturbation?" — with different trade-offs in speed, fidelity, and hardware requirements.

| Backend | Hardware | Typical Use | Fidelity |
| :--- | :--- | :--- | :--- |
| `MockCellGemmaBackend` | CPU only | CI, tests, learning the API | Stochastic Perturb-seq priors |
| `LlamaCppCellGemmaBackend` | Laptop / low-VRAM GPU | Local GGUF inference via llama.cpp | Quantized model, gene-token preserving |
| `HuggingFaceCellGemmaBackend` | CUDA GPU | Full-precision research runs | `google/cellgemma-e4b` bfloat16 |

Sources: [README.md](README.md#L18-L75), [src/cellgym/__init__.py](src/cellgym/__init__.py#L6-L25)

> [!TIP]
> Every benchmark number published in the README — including the 100% success rates of the trained PPO agent — was produced by `MockCellGemmaBackend` on CPU, **not** by live GPU inference. The mock backend measures *relative* RL policy quality and is the correct starting point for experimentation.

Sources: [README.md](README.md#L200-L204)

## Repository Layout

The codebase follows the `src` layout convention, separating the installable `cellgym` package from deployment code (`api/`), runnable scripts (`examples/`), and the test suite (`tests/`). This is the complete top-level structure:

```text
cellgym/
├── src/cellgym/          # The installable Python package
│   ├── agents/           # BaselinePPOAgent, RandomAgent, eval harness
│   ├── backends/         # Mock, llama.cpp, HuggingFace + decoders
│   ├── biology/          # state, kinetics, noise, ood_guard, catalog
│   ├── envs/             # BioLabEnv, budget manager, tasks/
│   ├── logging/          # TrajectoryExporter (Parquet / AnnData)
│   ├── configs/          # Packaged YAML: tasks, noise, budgets
│   ├── config.py         # Pydantic schemas + YAML loader
│   └── types.py          # Shared enums (zero internal deps)
├── api/                  # FastAPI app, editorial UI, PPO weights (.npz)
├── examples/             # Runnable scripts: mock, GGUF, GPU, benchmarks
├── tests/                # pytest: unit + integration + bio invariants
├── docs/assets/          # Screenshots used in documentation
├── pyproject.toml        # Packaging (hatchling), ruff, mypy, pytest
├── requirements.txt      # Pinned install fallback
├── vercel.json           # Serverless deployment config
└── CONTRIBUTING.md       # Guide for decoders, assays, tasks
```

Sources: [README.md](README.md#L94-L124)

> [!TIP]
> The YAML configuration files under `src/cellgym/configs/` ship *inside* the installed wheel. This means `load_config()` resolves them via `importlib.resources` and works even from a clean install — you never need to clone the repo just to run an experiment.

Sources: [src/cellgym/config.py](src/cellgym/config.py#L143-L151), [pyproject.toml](pyproject.toml#L69-L71)

## Installation Profiles

CellGym keeps its core dependencies deliberately lean (under 60 MB unzipped) so the serverless deployment fits Vercel's 250 MB limit. Heavy capabilities — GPU inference, data export, Hydra config — are opt-in via dependency groups, so you install only what your workflow needs.

| Extra | Install Command | What It Adds |
| :--- | :--- | :--- |
| *(core)* | `pip install -e .` | FastAPI, Gymnasium, NumPy, Pydantic, PyYAML, httpx |
| `gguf` | `.[gguf]` | HTTP client for local llama.cpp GGUF servers |
| `gpu` | `.[gpu]` | PyTorch, transformers, bitsandbytes for CUDA inference |
| `export` | `.[export]` | AnnData, pandas, pyarrow for Parquet/`.h5ad` |
| `ml` | `.[ml]` | SciPy for statistical utilities |
| `dev` | `.[dev]` | pytest, ruff, mypy, and all runtime extras |

Sources: [pyproject.toml](pyproject.toml#L26-L67)

The Python requirement is **3.11 or newer** (tested up to 3.14), and the project is licensed under Apache-2.0. The build system is `hatchling`, with strict `ruff` linting and `mypy --strict` type checking enforced in the packaging configuration — useful context if you plan to contribute code.

Sources: [pyproject.toml](pyproject.toml#L14-L24), [pyproject.toml](pyproject.toml#L1-L4)

## Design Principles: Biological Guardrails

What distinguishes CellGym from a generic RL environment is its insistence on **biological realism as an anti-reward-hacking mechanism**. Five guardrails are baked into the environment so that agents cannot exploit simulation artifacts instead of learning real protocols. In summary: (1) the population model includes heterogeneous drug-tolerant persister subclones; (2) dose response follows saturating Hill kinetics rather than linear scaling; (3) assay observations are corrupted by realistic scRNA-seq noise including dropout and batch effects; (4) an OOD guard flags unphysiological actions such as malformed SMILES or excessive drug spamming; and (5) episodes terminate when culture viability collapses or the wet-lab budget is exhausted. Each of these is examined in depth on the *Biological Fidelity Engine* pages.

Sources: [README.md](README.md#L77-L92)

For example, a complete experiment protocol is just a list of interventions with doses and assay readouts. This snippet from the bundled quickstart applies a three-step immunotherapy sensitization sequence — a MEK inhibitor, interferon-gamma, then an HDAC inhibitor — and exports every step to Parquet and AnnData for downstream analysis.

```python
protocol = [
    (InterventionClass.SMALL_MOLECULE, "trametinib", 0.55, AssayReadoutType.TARGETED_PANEL_50),
    (InterventionClass.CYTOKINE, "IFNG", 0.50, AssayReadoutType.TARGETED_PANEL_50),
    (InterventionClass.SMALL_MOLECULE, "vorinostat", 0.45, AssayReadoutType.FULL_SCRNA_SEQ),
]
```

Sources: [examples/mock_quickstart.py](examples/mock_quickstart.py#L22-L26), [examples/mock_quickstart.py](examples/mock_quickstart.py#L15-L17)

## Suggested Learning Path

The documentation is organized so that each page builds on the previous one. For a beginner, we recommend this progression: first run the zero-setup **Mock** workflow and export your first trajectory, then explore the hosted web lab, then descend into the architecture and the five biological layers. Advanced users may jump directly to the benchmark or training pages.

| Step | Page | What You Will Learn |
| :--- | :--- | :--- |
| 1 | [Quick Start](2-quick-start) | Install CellGym and run the mock backend in minutes |
| 2 | [Interactive Web Lab & API](3-interactive-web-lab-and-api) | Use the hosted Vercel UI and `/api/simulate` endpoint |
| 3 | [Architecture Overview](4-architecture-overview) | The five-layer engine and backend wiring in depth |
| 4 | [Cell Population State Model](5-cell-population-state-model) | The latent 64-subclone ground truth |
| 5 | [Backend Abstraction & Mock Backend](10-backend-abstraction-and-mock-backend) | How to swap inference engines |
| 6 | [BioLabEnv POMDP Design](14-biolabenv-pomdp-design) | Observation, action, and reward spaces |
| 7 | [NumPy PPO Baseline Agent](18-numpy-ppo-baseline-agent) | Train your first policy |
| 8 | [FastAPI & Vercel Deployment](21-fastapi-and-vercel-deployment) | Ship your own hosted lab |

Sources: [README.md](README.md#L126-L167)

## Next Steps

You now have the mental model: CellGym is a virtual wet lab where RL agents learn experimental protocols, guarded by five layers of biological realism, and powered by swappable CellGemma inference backends. The natural next action is to install the package and reproduce the quickstart yourself — head over to [Quick Start](2-quick-start). If you would rather see the lab in a browser before writing any code, the [Interactive Web Lab & API](3-interactive-web-lab-and-api) page covers the hosted deployment and its FastAPI endpoints.

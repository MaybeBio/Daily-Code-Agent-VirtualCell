

CellGym is an open-source, biologically grounded reinforcement learning virtual laboratory built around Google DeepMind's `google/cellgemma-e4b` foundation model. This page maps the entire system: how the repository is organized, how data flows through a single RL step, and which architectural seams allow you to swap inference backends, tasks, and noise regimes without touching the environment core. Every claim here is traced to source so you can descend into the Deep Dive pages with a verified mental model.

## Design Philosophy: Simulated Wet Lab as a Layered Engine

The codebase follows one governing principle: **biological fidelity concerns are isolated into five numbered layers**, and the RL environment merely orchestrates them. Each module declares its layer in its docstring — `state.py` opens with "Layer 1: Heterogeneous CellPopulationState representation", `kinetics.py` with "Layer 2", `noise.py` with "Layer 3", `ood_guard.py` with "Layer 4", and the budget manager with "Layer 5". This is not cosmetic labeling; it defines a strict directional data flow where latent state is mutated by kinetics, observed through a noise channel, guarded for hallucination risk, and metered by a financial/time budget.

The result is a clean separation of three macro-concerns. The **biology simulation** (`src/cellgym/biology/`) knows nothing about Gymnasium. The **RL environment** (`src/cellgym/envs/`) knows nothing about how CellGemma inference is actually performed — it only holds a reference to an abstract backend. The **inference backends** (`src/cellgym/backends/`) know nothing about rewards or budgets. Between them, `config.py` provides typed Pydantic schemas, and `types.py` provides zero-dependency shared enums so no layer creates a circular import.

Sources: [state.py](/src/cellgym/biology/state.py#L1-L2), [kinetics.py](/src/cellgym/biology/kinetics.py#L1-L2), [noise.py](/src/cellgym/biology/noise.py#L1-L2), [ood_guard.py](/src/cellgym/biology/ood_guard.py#L1-L2), [budget.py](/src/cellgym/envs/budget.py#L1-L2), [types.py](/src/cellgym/types.py#L1-L3)

## Repository Layout at a Glance

The project uses a standard `src/` layout packaged with Hatchling, keeping importable code decoupled from deployment and example code. The `api/` directory is a self-contained serverless entrypoint (FastAPI + bundled `.npz` weights), while `examples/` and `tests/` exercise the library from the outside — a deliberate signal that `src/cellgym` is the only artifact you install.

```
cellgym/
├── src/cellgym/                  # Installable library (hatchling wheel target)
│   ├── types.py                  # Zero-dependency shared enums (InterventionClass)
│   ├── config.py                 # Pydantic schemas + YAML composition loader
│   ├── configs/                  # Packaged YAML presets: tasks/, noise/, budgets/
│   ├── biology/                  # Fidelity engine L1–L4: state, kinetics, noise, OOD
│   ├── backends/                 # CellGemma inference: ABC, mock, HF, llama.cpp, decoder
│   ├── envs/                     # BioLabEnv POMDP, budget manager (L5), task registry
│   ├── agents/                   # NumPy PPO baseline, random agent, eval harness
│   └── logging/                  # TrajectoryExporter → Parquet / AnnData
├── api/                          # Vercel FastAPI app + templates + pretrained weights
├── examples/                     # Training, benchmark, and backend recipes
└── tests/                        # One test module per architectural seam
```

Note the structural symmetry in `tests/`: `test_biological_fidelity.py`, `test_cellgemma_interface.py`, `test_env_and_tasks.py`, `test_agents_and_exporter.py` each guard one layer of the diagram above, so architecture boundaries are enforced by the test suite.

Sources: [pyproject.toml](/pyproject.toml#L96-L98), [README.md](/README.md#L1-L6)

## System Architecture Diagram

The following diagram shows the verified composition inside `BioLabEnv.__init__`: the environment is assembled by **dependency injection**, receiving a backend, a task, and a catalog (each optional, each with a sensible default). Actions flow down through the fidelity layers and observations flow back up — the policy never touches latent state directly.

```mermaid
flowchart TB
    subgraph CLIENT["Client Layer"]
        UI["Browser UI / api/templates"]
        CLI["examples/*.py training scripts"]
    end

    subgraph POLICY["Policy Layer"]
        PPO["BaselinePPOAgent (pure NumPy)"]
        RAND["RandomAgent"]
    end

    subgraph ENV["BioLabEnv — Gymnasium POMDP Orchestrator"]
        BUDGET["L5: LabBudgetManager<br/>USD · hours · viability gate"]
        OOD["L4: OODGuard + ensemble uncertainty"]
        TRANS["L2: CellGemmaTransition<br/>Hill dose-response kinetics"]
        STATE["L1: CellPopulationState<br/>64 subclones × 20,000 genes"]
        NOISE["L3: AssayNoiseInjector<br/>NB noise · dropout · panel masking"]
        TASK["BaseTask → RewardRegistry<br/>RewardBreakdown"]
    end

    subgraph BACKEND["CellGemmaBackend ABC"]
        MOCK["MockCellGemmaBackend<br/>(CPU / CI default)"]
        HF["HuggingFaceCellGemmaBackend<br/>google/cellgemma-e4b"]
        GGUF["LlamaCppCellGemmaBackend<br/>GGUF via llama-server"]
        DEC["ExpressionDecoder registry<br/>Official · RankDecay · Quantile"]
    end

    subgraph EXPORT["Artifacts"]
        EXP["TrajectoryExporter<br/>.parquet / .h5ad"]
    end

    UI -->|"POST /api/simulate"| PPO
    CLI -->|"gym API"| PPO
    RAND -.-> CLI
    PPO -->|"action dict"| BUDGET
    BUDGET -->|"gate passes"| OOD
    OOD -->|"validated query"| TRANS
    TRANS -->|"PerturbationQuery"| MOCK
    TRANS --> HF
    TRANS --> GGUF
    HF --> DEC
    GGUF --> DEC
    DEC -->|"DecodedPerturbation LFC"| TRANS
    TRANS -->|"applied_lfc"| STATE
    STATE -->|"true expression"| NOISE
    NOISE -->|"masked obs + viability"| TASK
    OOD -->|"uncertainty vector"| TASK
    BUDGET -->|"BudgetReceipt"| TASK
    TASK -->|"RewardBreakdown"| PPO
    PPO -->|"rollouts"| EXP
```

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L73-L104), [README.md](/README.md#L17-L80)

## Anatomy of a Single RL Step

The environment is typed as `gym.Env[dict[str, Any], dict[str, Any]]` — a fully partially-observable design with dictionary action and observation spaces. The action space is a `spaces.Dict` combining a discrete intervention type, a discrete catalog target index, a normalized dosage `Box(0,1)`, and a discrete assay readout type. This forces every decision to be an explicit wet-lab choice: you cannot "observe for free", because observing via `full_scrna_seq` costs $1,500 and 48 hours per the budget configuration.

Observation construction happens in `_build_observation`, which packages the noisy expression vector, a binary `observed_mask` (1.0 only for genes assayed this step), noisy viability, normalized budget/time, and a 2-D uncertainty vector `[epistemic_uncertainty, ood_score]`. The latent true state is deliberately excluded unless you opt in via `include_latent_state_in_info` — this is what makes the environment a genuine POMDP rather than a fully observed MDP.

A subtle but important determinism guarantee: `_spawn_step_seeds` derives collision-free transition and noise seeds from a single episode seed using `np.random.SeedSequence([episode_seed, step_index]).spawn(2)`. Stochastic backend rollouts and stochastic assay noise therefore never share a random stream, keeping step-level reproducibility intact.

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L21-L59), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L111-L141), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L204-L229), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L142-L149)

> [!TIP]
> The seed-derivation pattern in `_spawn_step_seeds` is worth copying into any simulator you build: spawning two child sequences from `[episode_seed, step_index]` means transition and assay randomness are reproducible per-step yet statistically independent — enabling exact replay of any trajectory from one integer seed.

## The Five-Layer Biological Fidelity Engine

Each layer has a single responsibility and a typed boundary. The table below is the authoritative map — each row links to a dedicated Deep Dive page.

| Layer | Module | Responsibility | Key Contract |
|-------|--------|----------------|--------------|
| L1 | `biology/state.py` | Latent heterogeneous `CellPopulationState`: subclones, gene expression, viability, stress, passage drift | `BASELINE_PROFILES` curated log2(1+CPM) baselines per tumor phenotype |
| L2 | `biology/kinetics.py` | `CellGemmaTransition`: calls backend, applies Hill dose-response, saturation, toxicity | `TransitionResult` (next_state + applied LFC + ensemble) |
| L3 | `biology/noise.py` | `AssayNoiseInjector`: negative-binomial noise, dropout, batch effects, panel masking | `AssayOutput` + `AssayReadoutType` (4 cost/resolution tiers) |
| L4 | `biology/ood_guard.py` | `OODGuard`: SMILES/dose validation, OOD scoring from rollout ensemble | `OODAssessment` (is_ood, ood_score, epistemic_uncertainty) |
| L5 | `envs/budget.py` | `LabBudgetManager`: reagent + assay costs, incubation hours, viability gate | `BudgetReceipt` (itemized per-step cost/time) |

Sources: [state.py](/src/cellgym/biology/state.py#L1-L7), [kinetics.py](/src/cellgym/biology/kinetics.py#L11-L50), [noise.py](/src/cellgym/biology/noise.py#L12-L25), [ood_guard.py](/src/cellgym/biology/ood_guard.py#L14-L25), [budget.py](/src/cellgym/envs/budget.py#L17-L45)

The reward signal is computed outside these layers by pluggable tasks. `BaseTask` is an abstract class requiring three methods — `evaluate_state`, `is_success`, and `compute_step_reward` — and it returns a decomposed `RewardBreakdown` (progress, alignment, toxicity, OOD, cost, parsimony, terminal bonus). The decomposition exists specifically for interpretability and anti-reward-hacking audits, and concrete tasks (`sensitization`, `pathway_discovery`, `thyroid_gpnmb`) are instantiated through the `RewardRegistry` factory.

Sources: [base.py](/src/cellgym/envs/tasks/base.py#L14-L96), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L80-L85)

## Pluggable Inference Backends

All CellGemma inference flows through one abstract contract. `CellGemmaBackend` defines `predict(query, seed, temperature) -> CellGemmaPrediction` and a default `predict_stochastic_ensemble` method that runs N seeded rollouts to quantify epistemic uncertainty — the output of which feeds Layer 4's OOD assessment. The query and prediction are frozen, slotted dataclasses (`PerturbationQuery`, `CellGemmaPrediction`), making every inference call immutable and hashable-safe across threads.

| Backend | Runtime | Weights Source | Best For |
|---------|---------|----------------|----------|
| `MockCellGemmaBackend` | Pure NumPy, no model | None (stochastic priors) | CPU/CI, unit tests, fast iteration |
| `HuggingFaceCellGemmaBackend` | PyTorch + transformers | `google/cellgemma-e4b` bfloat16 | Maximum fidelity on GPU |
| `LlamaCppCellGemmaBackend` | llama.cpp GGUF | `Sandeep4235/cellgemma-e4b-GGUF` | CPU/laptop inference, serverless |

Raw text rollouts are converted to expression vectors by an `ExpressionDecoder` registry with three interchangeable strategies (Official, RankDecay, QuantileCalibrated), plus a `CellGemmaPromptBuilder` that formats pseudobulk counts into the prompt spec. Because the environment only holds `backend: CellGemmaBackend`, switching from mock to GGUF requires zero changes to environment or agent code.

Sources: [base.py](/src/cellgym/backends/base.py#L33-L118), [backends/__init__.py](/src/cellgym/backends/__init__.py#L1-L76), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L87-L88)

> [!TIP]
> `BioLabEnv.__init__` defaults to `MockCellGemmaBackend()` when no backend is injected. This inversion of control is why the entire test suite and the PPO training example run without downloading any model weights — the mock fulfills the exact same frozen dataclass contract as the production backends.

## Configuration System and Dependency Strategy

Configuration is a single `CellGymConfig` Pydantic tree aggregating five typed sections — `BackendConfig`, `EnvironmentConfig`, `NoiseConfig`, `BudgetConfig`, `TaskConfig` — each with field-level validation (e.g., `observed_panel_size` cannot exceed `n_genes`). The `load_config()` function implements Hydra-style composition: a root `config.yaml` declares a `defaults` list mapping `tasks`, `noise`, and `budgets` to YAML presets resolved via `importlib.resources`, so packaged configs work identically from a wheel install or a source checkout.

The dependency strategy is equally deliberate. Core dependencies are kept lean enough to fit Vercel's 250 MB serverless limit, with everything optional isolated behind extras:

| Extra | Purpose | Key Packages |
|-------|---------|--------------|
| `gguf` | llama.cpp HTTP inference | `httpx` |
| `hf` | Artifact store access | `huggingface-hub`, `safetensors` |
| `gpu` | Full-precision HF inference | `torch`, `transformers`, `accelerate`, `bitsandbytes` |
| `export` | Parquet / AnnData artifacts | `pandas`, `pyarrow`, `anndata` |
| `ml` | Scientific utilities | `scipy` |

Sources: [config.py](/src/cellgym/config.py#L107-L114), [config.py](/src/cellgym/config.py#L151-L205), [pyproject.toml](/pyproject.toml#L31-L38), [pyproject.toml](/pyproject.toml#L41-L72)

## Serving Layer and Cross-Cutting Concerns

The deployment side lives in `api/index.py`, a FastAPI application exposing health and simulate endpoints over Pydantic request models (task, cell line, agent mode, seed, step cap). It bootstraps `src/` onto `sys.path`, caches compiled PPO weights and llama.cpp backends behind thread locks, and is registered in `pyproject.toml` as the Vercel entrypoint (`api.index:app`). The bundled `api/weights/*.npz` files are pretrained PPO checkpoints for the four thyroid cell lines.

Two cross-cutting modules complete the picture. The shared type vocabulary in `types.py` defines `InterventionClass` as a `StrEnum` with a public alias `InterventionType`, giving every layer one canonical spelling for "small molecule / cytokine / CRISPR / baseline". And `logging/trajectory_exporter.py` collects rollouts into `TrajectoryExporter`, lazily importing pandas/anndata so the core package never hard-depends on the scientific stack — export failures raise an actionable "install `cellgym[export]`" error instead of an import crash.

![CellGym RL Virtual Lab trajectory](https://github.com/Sandeep-Hipparagi/cellgym/blob/main/docs/assets/rl-virtual-lab-bcpap.png?raw=true)

Sources: [api/index.py](/api/index.py#L1-L80), [pyproject.toml](/pyproject.toml#L102-L103), [types.py](/src/cellgym/types.py#L5-L20), [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L24-L40)

## Suggested Reading Path Through the Deep Dive

This overview gave you the skeleton; the Deep Dive catalog fills in each organ. The recommended progression follows the data flow:

1. **[BioLabEnv POMDP Design](14-biolabenv-pomdp-design)** — the orchestrator you just saw dissected, with full action/observation semantics.
2. **[Cell Population State Model](5-cell-population-state-model)** and **[Hill Kinetics & Transition Dynamics](6-hill-kinetics-and-transition-dynamics)** — Layers 1–2, the latent simulation core.
3. **[scRNA-seq Noise Modeling](7-scrna-seq-noise-modeling)** and **[OOD Guard & Uncertainty Estimation](8-ood-guard-and-uncertainty-estimation)** — Layers 3–4, how honest observations are produced.
4. **[Backend Abstraction & Mock Backend](10-backend-abstraction-and-mock-backend)** through **[Expression Decoder Architectures](13-expression-decoder-architectures)** — the inference seam.
5. **[Reward Registry & Task Design](15-reward-registry-and-task-design)** and **[NumPy PPO Baseline Agent](18-numpy-ppo-baseline-agent)** — closing the RL loop.
6. **[FastAPI & Vercel Deployment](21-fastapi-and-vercel-deployment)** — taking it to production.

If you have not yet run the library, start instead with **[Quick Start](2-quick-start)**, then return here before descending into the fidelity engine internals.
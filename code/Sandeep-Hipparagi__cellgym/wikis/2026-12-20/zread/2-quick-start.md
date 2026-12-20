

This page gets you from zero to your first simulated wet-lab experiment in under five minutes. You will install CellGym on a CPU-only machine, run the packaged mock-mode quickstart script, and understand the small set of APIs (`load_config`, `BioLabEnv`, `step_custom`, `TrajectoryExporter`) that every other workflow in this repository builds upon. No GPU, no model weights, and no biology background are required — the default **MockCellGemmaBackend** generates stochastic Perturb-seq priors entirely on CPU.

Sources: [README.md](/README.md#L129-L146), [__init__.py](/src/cellgym/__init__.py#L1-L61)

## What You Will Run

The quickstart script `examples/mock_quickstart.py` executes a **3-step sequential immunotherapy sensitization protocol** — trametinib → IFN-γ → vorinostat — against a virtual tumor culture, printing per-step rewards, biomarker fold-change, viability, and remaining budget, then exporting the rollout as both Parquet and AnnData artifacts.

![CellGym RL Virtual Lab showing a B-CPAP Marimastat 3-step trajectory](https://github.com/Sandeep-Hipparagi/cellgym/blob/main/docs/assets/rl-virtual-lab-bcpap.png?raw=true)

The entire flow fits in one mental model:

```mermaid
flowchart LR
    A["load_config<br/>sensitization task<br/>scrna_realistic noise"] --> B["BioLabEnv<br/>MockCellGemmaBackend"]
    B --> C["env.reset(seed=42)<br/>baseline viability assay"]
    C --> D["3-step protocol loop<br/>step_custom()"]
    D --> E["reward + info dict"]
    E --> F["TrajectoryExporter"]
    F --> G["artifacts/<br/>.parquet + .h5ad"]
```

Sources: [mock_quickstart.py](/examples/mock_quickstart.py#L1-L67)

## Prerequisites

CellGym targets **Python 3.11 through 3.14** (`requires-python = ">=3.11,<3.15"`) and intentionally keeps core dependencies lean so the package stays small enough for serverless deployment: `fastapi`, `gymnasium`, `httpx`, `numpy`, `pydantic`, and `pyyaml`. For quickstart purposes you only need a working Python environment with `pip` or `uv` and internet access to fetch those six packages.

| Requirement | Minimum | Notes |
|---|---|---|
| Python | 3.11 | 3.12 recommended (CI matrix runs 3.11 & 3.12) |
| OS | Any | Mock backend is pure NumPy — no CUDA, no compilers |
| Disk | < 100 MB | Core install stays under 60 MB unzipped |
| Hardware | CPU | Mock mode requires no GPU or model weights |

Sources: [pyproject.toml](/pyproject.toml#L5-L35)

## Step 1: Install CellGym

Clone the repository and install in editable mode with the `dev` and `gguf` extras — this is the configuration the project's own CI uses, and it includes everything the quickstart needs (pytest, export libraries, and the HTTP client for later llama.cpp experiments):

```bash
# CPU / CI / Mock backend + llama.cpp GGUF HTTP client
uv venv --python 3.12
uv pip install -e ".[dev,gguf]"
```

Installation is organized as **opt-in extras** on top of the lean core, so you only pay for what you use:

| Extra | Purpose | Key packages |
|---|---|---|
| *(core)* | Env, config, mock backend, FastAPI | gymnasium, numpy, pydantic, pyyaml, httpx |
| `dev` | Tests, linting, **Parquet/AnnData export** | pytest, ruff, mypy, pandas, pyarrow, anndata |
| `gguf` | llama.cpp HTTP inference client | httpx |
| `gpu` | Local PyTorch inference of `google/cellgemma-e4b` | torch, transformers, accelerate, bitsandbytes |
| `hf` | HuggingFace artifact downloads | huggingface-hub, safetensors |
| `export` | Only `.parquet` / `.h5ad` export | pandas, pyarrow, anndata |

> [!TIP]
> If you skip the `dev` (or `export`) extra, `TrajectoryExporter.export_parquet()` / `export_anndata()` will fail with an explicit `RuntimeError` telling you to install `cellgym[export]` — the exporter imports pandas/pyarrow/anndata lazily rather than at package import time.

Sources: [README.md](/README.md#L131-L140), [pyproject.toml](/pyproject.toml#L36-L80), [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L16-L31)

## Step 2: Run the Mock Quickstart

From the repository root, run the packaged script:

```bash
python examples/mock_quickstart.py
```

The script performs the full lifecycle of a CellGym episode in ~30 lines: it loads the `sensitization` task with realistic scRNA-seq noise, instantiates `BioLabEnv` with the default mock backend, resets the culture with `seed=42`, applies three interventions, records each step, and writes two artifacts into `artifacts/`.

```mermaid
flowchart TD
    S0["python examples/mock_quickstart.py"] --> S1["load_config(task_name='sensitization',<br/>noise_name='scrna_realistic')"]
    S1 --> S2["BioLabEnv(config, include_latent_state_in_info=True)"]
    S2 --> S3["env.reset(seed=42) → obs, info"]
    S3 --> S4{"For each protocol step"}
    S4 --> S5["env.step_custom(<br/>intervention_type, target, dose, assay)"]
    S5 --> S6["reward, terminated, truncated, info"]
    S6 --> S7["exporter.record_step(episode_id, step,<br/>reward, terminated, truncated, info)"]
    S7 --> S8{"terminated or truncated?"}
    S8 -- "no" --> S4
    S8 -- "yes" --> S9["export_parquet(quickstart_trajectories.parquet)<br/>export_anndata(quickstart_cells.h5ad)"]
```

Each printed step line reports the essentials a real experimentalist would check: per-step reward, the primary biomarker (GPNMB) fold-change, culture viability, and the remaining USD budget. A typical run looks like:

```text
Initial state | baseline=melanoma_braf_resistant | metrics={...}
Step 1 | trametinib   | reward=+0.xxx | GPNMB=x.xx | viab=0.xxx | budget=$5xxx
Step 2 | IFNG         | reward=+0.xxx | GPNMB=x.xx | viab=0.xxx | budget=$4xxx
Step 3 | vorinostat   | reward=+0.xxx | GPNMB=x.xx | viab=0.xxx | budget=$2xxx
Total return: +0.xxx | task_solved=False
Exported Parquet -> artifacts/quickstart_trajectories.parquet
Exported AnnData -> artifacts/quickstart_cells.h5ad
```

Sources: [mock_quickstart.py](/examples/mock_quickstart.py#L16-L60), [config.yaml](/src/cellgym/configs/config.yaml#L1-L22)

## Step 3: Understand the Five-Line Core Loop

Every CellGym program — whether the mock quickstart, GPU inference, or PPO training — reduces to the same five calls. All public symbols are re-exported from the package root, so a single `from cellgym import ...` is enough:

```python
from cellgym import BioLabEnv, load_config, AssayReadoutType, InterventionClass
from cellgym.logging import TrajectoryExporter

config = load_config(task_name="sensitization", noise_name="scrna_realistic")  # 1. configure
env = BioLabEnv(config=config, include_latent_state_in_info=True)              # 2. build env
_obs, info = env.reset(seed=42)                                                # 3. reset culture
_obs, r, term, trunc, info = env.step_custom(                                  # 4. intervene
    intervention_type=InterventionClass.SMALL_MOLECULE,
    target_id_or_smiles="trametinib", dosage_level=0.55,
    assay_readout_type=AssayReadoutType.TARGETED_PANEL_50,
)
exporter.export_parquet("artifacts/run.parquet")                               # 5. export
```

| API | Role | Beginner-relevant detail |
|---|---|---|
| `load_config(...)` | Build a validated `CellGymConfig` from packaged YAML | Returns a pydantic model aggregating `backend`, `environment`, `noise`, `budgets`, and `task` sections |
| `BioLabEnv(config=...)` | Gymnasium-compatible POMDP virtual lab | Defaults to `MockCellGemmaBackend()` when no `backend=` is passed — that is why quickstart needs no weights |
| `env.reset(seed=...)` | Initialize the cell population | Runs a free `VIABILITY_ONLY` baseline assay; `info["baseline_profile"]` tells you which culture you got |
| `env.step_custom(...)` | Apply one intervention + assay | Convenience wrapper that resolves strings (drug names, SMILES, gene symbols) against the target catalog |
| `TrajectoryExporter` | Record & export rollouts | `record_step` → `export_parquet` / `export_anndata`; requires `info["latent_state"]` or an explicit `state=` |

The current package version is `0.2.2`, importable as `cellgym.__version__`.

Sources: [__init__.py](/src/cellgym/__init__.py#L5-L33), [config.py](/src/cellgym/config.py#L118-L125), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L74-L97), [mock_quickstart.py](/examples/mock_quickstart.py#L16-L19)

## Anatomy of One Intervention: `env.step_custom()`

`step_custom` is the beginner-friendly alternative to the raw Gymnasium `env.step(action_dict)` — it accepts readable strings instead of catalog indices. Its signature has exactly four parameters, one of which has a sensible default:

| Parameter | Type | Default | Meaning |
|---|---|---|---|
| `intervention_type` | `InterventionClass` | *required* | `SMALL_MOLECULE`, `CYTOKINE`, `CRISPR`, `PATIENT_TUMOR_BASELINE`, or `DECLARE_RESISTANT` |
| `target_id_or_smiles` | `str` | *required* | Drug name (e.g. `"trametinib"`), cytokine (e.g. `"IFNG"`), gene symbol, or SMILES string — resolved via the task's `TargetCatalog` |
| `dosage_level` | `float` | *required* | Normalized dose intensity in `[0.0, 1.0]` |
| `assay_readout_type` | `AssayReadoutType` | `TARGETED_PANEL_50` | Readout cost/fidelity tier: `VIABILITY_ONLY` ($20) → `TARGETED_PANEL_50` ($120) → `BULK_RNA_SEQ` ($450) → `FULL_SCRNA_SEQ` ($1500) |

The call returns the standard Gymnasium 5-tuple `(obs, reward, terminated, truncated, info)`, but the `info` dictionary is where CellGym's virtual-lab richness lives — the quickstart prints directly from it:

| `info` key | What it contains | Used by quickstart |
|---|---|---|
| `task_metrics` | Task-specific metrics, e.g. `primary_biomarker` (GPNMB fold-change), `viability` | Printed each step |
| `budget_receipt` | `remaining_budget_usd`, costs, elapsed hours | Printed each step |
| `task_solved` | Whether the episode goal was reached | Printed at end |
| `latent_state` | Ground-truth `CellPopulationState` (only if `include_latent_state_in_info=True`) | Required by `record_step` |

Internally, one `step_custom` call orchestrates the full biological pipeline — this is what makes each step "feel like" a real wet-lab day:

```mermaid
flowchart TD
    A["step_custom(drug, dose, assay)"] --> B["TargetCatalog resolve<br/>(string → TargetSpec)"]
    B --> C["LabBudgetManager.charge<br/>intervention + assay cost in USD & hours"]
    C --> D["CellGemmaTransition.step<br/>Hill kinetics on 64 subclones × 20k genes<br/>(3 stochastic rollouts)"]
    D --> E["OODGuard.evaluate<br/>dose/SMILES/CRISPR sanity +<br/>epistemic uncertainty"]
    E --> F["AssayNoiseInjector.measure<br/>NB noise + dropout + batch effects<br/>→ masked 256-gene observation"]
    F --> G["task.compute_step_reward<br/>→ reward breakdown"]
    G --> H["terminated / truncated?<br/>viability < 0.05, budget out,<br/>task solved, or max_steps"]
    H --> I["return (obs, reward, terminated, truncated, info)"]
```

> [!TIP]
> Episodes can end for four distinct reasons — culture death (viability < 0.05), budget exhaustion, task success, or `max_steps`. Check `info["culture_dead"]`, `info["task_solved"]`, and `info["budget_receipt"]` to distinguish them; the 5-tuple alone collapses all four into `terminated`/`truncated`.

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L576-L591), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L529-L574), [config.py](/src/cellgym/config.py#L34-L63), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L52-L71)

## Choosing Task, Noise, and Budget Presets

`load_config` resolves three named presets from YAML files packaged inside the wheel (via `importlib.resources`), so any CellGym install carries the full benchmark suite without extra downloads. Defaults come from `configs/config.yaml`: `sensitization` task, `scrna_realistic` noise, `standard_lab` budget, mock backend, 20,000 genes, 64 subclones, a 256-gene observed panel, and 12 max steps.

| Preset slot | Available names | Quickstart default | Effect |
|---|---|---|---|
| `task_name` | `sensitization`, `pathway_discovery`, `thyroid_gpnmb` | `sensitization` | Reward function, baseline profile, target signature, step limit |
| `noise_name` | `scrna_realistic`, `low_noise` | `scrna_realistic` | Library-size variation, NB dispersion, dropout, batch effects |
| `budget_name` | `standard_lab`, `strict_discovery` | `standard_lab` | USD budget ($6,000 default), hours, assay/intervention costs |

For example, the flagship benchmark preset pins the B-CPAP thyroid culture, GPNMB as the primary biomarker, a small-molecule-only screen mode, and a tighter 8-step limit:

```yaml
name: thyroid_gpnmb
baseline_profile: B-CPAP
primary_biomarker: GPNMB
screen_mode: small_molecule
max_steps: 8
```

Unknown preset names raise a clear `FileNotFoundError` (`Task config 'x' not found at ...`) rather than silently falling back — a deliberate guard against mistyped experiment names. You can also point `load_config(config_path=...)` at your own YAML tree to compose custom tasks; the full mechanism is covered in the [Configuration System](22-configuration-system) page.

Sources: [config.py](/src/cellgym/config.py#L156-L220), [config.yaml](/src/cellgym/configs/config.yaml#L1-L22), [thyroid_gpnmb.yaml](/src/cellgym/configs/tasks/thyroid_gpnmb.yaml#L1-L15)

## Exporting Your First Artifacts

The quickstart's final act is persistence, and it matters: CellGym rollouts are designed to be analyzed in standard single-cell and data-science tooling. `TrajectoryExporter.record_step(...)` captures one step per call (step-level metrics plus per-cell expression rows), and the two export methods flush to disk:

| Method | Output | Contents |
|---|---|---|
| `export_parquet(path)` | `.parquet` | Tabular RL trajectories: per-step reward, dosage, assay type, costs, viability, uncertainty, OOD score, task metrics |
| `export_anndata(path)` | `.h5ad` | AnnData with expression matrix `X` in `log2(1+CPM)` units, per-cell `obs` metadata, gene-level `var` (50-gene panel & curated flags), and task name in `uns` |

Both methods create parent directories automatically and return the resolved `Path` — which is exactly what the quickstart prints. The AnnData builder raises a helpful `ValueError` if no steps were recorded, so always pair `record_step` calls with your `env.step_custom` loop as the mock script does.

Sources: [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L40-L48), [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L136-L189), [mock_quickstart.py](/examples/mock_quickstart.py#L40-L57)

## Troubleshooting

| Symptom | Likely cause | Fix |
|---|---|---|
| `RuntimeError: Trajectory DataFrame/Parquet export requires 'cellgym[export]'` | Missing pandas/pyarrow/anndata | `uv pip install -e ".[dev]"` (or `.[export]`) |
| `RuntimeError: AnnData (.h5ad) export requires 'cellgym[export]'` | Missing anndata | Same as above |
| `KeyError: TrajectoryExporter.record_step requires 'state' or info['latent_state']` | Env built without latent state in `info` | Pass `include_latent_state_in_info=True` to `BioLabEnv`, or pass `state=env.state` explicitly |
| `FileNotFoundError: Task config '...' not found` | Typo in `task_name`/`noise_name`/`budget_name` | Use one of the names in the preset table above |
| `python: no module named cellgym` | Installed without editable mode, or wrong venv | Run `uv pip install -e .` inside the repo root with the venv active |
| Reward is always `-2.0` with `protocol_violation: True` | Task restricts intervention classes (e.g. `screen_mode: small_molecule` forbids CRISPR) | Check `info["allowed_intervention_mask"]` from `reset()` before acting |
| Culture dies mid-episode (`terminated=True`, `culture_dead: True`) | Viability dropped below `0.05` | Lower doses, fewer cytotoxic interventions, or monitor `info["task_metrics"]["viability"]` |

Sources: [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L16-L31), [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L51-L54), [config.py](/src/cellgym/config.py#L185-L207), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L330-L390)

## Quick-Start Relevant Project Layout

Only a handful of files matter for getting started; the rest of `src/cellgym` is deep-dive material:

```text
cellgym/
├── examples/
│   ├── mock_quickstart.py        # ← run this first (CPU, no weights)
│   ├── gpu_cellgemma_run.py      # ← after quickstart: real CellGemma weights
│   ├── llamacpp_cellgemma_run.py # ← laptop GGUF inference
│   ├── train_and_eval_ppo.py     # ← train the NumPy PPO baseline agent
│   └── benchmark_thyroid_gpnmb.py# ← flagship benchmark script
├── src/cellgym/
│   ├── __init__.py               # public API surface
│   ├── config.py                 # load_config + pydantic schemas
│   ├── configs/                  # packaged YAML presets (tasks/noise/budgets)
│   ├── envs/biolab_env.py        # BioLabEnv — the POMDP you drive
│   ├── biology/                  # state, kinetics, noise, OOD guard
│   ├── backends/                 # mock / HF / llama.cpp / decoders
│   ├── agents/                   # BaselinePPOAgent, RandomAgent, eval harness
│   └── logging/trajectory_exporter.py
└── tests/                        # pytest suite — `dev` extra required
```

Sources: [mock_quickstart.py](/examples/mock_quickstart.py#L1-L67), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L1-L49)

## Where to Go Next

Once `mock_quickstart.py` runs end to end, you have mastered the core loop — everything else in CellGym layers onto it. Recommended progression:

1. **See it in the browser, no code**: the hosted RL Virtual Lab runs the same PPO checkpoints you just simulated — [Interactive Web Lab & API](3-interactive-web-lab-and-api)
2. **Understand what `step_custom` really did**: the five-layer biological POMDP behind every observation and reward — [BioLabEnv POMDP Design](14-biolabenv-pomdp-design) and the [Architecture Overview](4-architecture-overview)
3. **Swap in a real inference backend**: run actual `google/cellgemma-e4b` weights via GGUF on a laptop — [llama.cpp GGUF Inference](12-llama-cpp-gguf-inference), or via PyTorch with `python examples/gpu_cellgemma_run.py --quantization 4bit` — see [Backend Abstraction & Mock Backend](10-backend-abstraction-and-mock-backend)
4. **Train an RL agent**: the packaged script trains `BaselinePPOAgent` vs `RandomAgent` on `sensitization` or `pathway_discovery` (`python examples/train_and_eval_ppo.py --task sensitization`) — start with [NumPy PPO Baseline Agent](18-numpy-ppo-baseline-agent) and [Training & Evaluation Harness](19-training-and-evaluation-harness)
5. **Attempt the flagship benchmark**: drive GPNMB fold-change and CAR-T killing on thyroid cancer cultures — [Thyroid GPNMB Benchmark](16-thyroid-gpnmb-benchmark), with reward mechanics in [Reward Registry & Task Design](15-reward-registry-and-task-design)
6. **Go deeper on artifacts & config**: production-grade trajectory analysis — [Trajectory Export: Parquet & AnnData](20-trajectory-export-parquet-and-anndata); custom YAML composition — [Configuration System](22-configuration-system)

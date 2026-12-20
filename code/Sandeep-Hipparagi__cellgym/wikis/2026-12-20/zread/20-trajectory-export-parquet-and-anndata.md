

The `TrajectoryExporter` is CellGym's bridge between RL experimentation and the two data ecosystems its users actually work in: tabular analytics (pandas/Parquet) and single-cell genomics (AnnData/Scanpy). During agent rollouts it passively accumulates every `BioLabEnv` step into two parallel data planes — a flat step-level table and an expression matrix with rich cell/gene metadata — and serializes them on demand to `.parquet` and `.h5ad` artifacts. This page explains its architecture, the exact `info`-dict contract it consumes, its dual capture modes, and the schemas of both output formats.

Sources: [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L1-L190), [\_\_init\_\_.py](/src/cellgym/logging/__init__.py#L1-L8)

## Why Two Export Formats?

The exporter serves two distinct downstream workflows from a single recording pass. RL engineers want a tidy, columnar table of every intervention, reward, cost, and uncertainty signal — ideal for pandas grouping, reward-hacking forensics, and plotting training curves. Computational biologists want a Scanpy-compatible `AnnData` object where each row is a *cell* (or population proxy) carrying a gene-expression vector, so exported rollouts can flow directly into standard QC, clustering, and differential-expression pipelines. Rather than forcing one schema onto both audiences, the exporter maintains both planes simultaneously and writes them to whichever format you request.

| Dimension | Parquet export | AnnData (`.h5ad`) export |
|---|---|---|
| Grain | One row per **environment step** | One row per **cell** (or population summary) |
| Columns | ~20 RL/budget/OOD fields + `metric_*` extras | `X` matrix + `obs` (cell metadata) + `var` (gene metadata) + `uns` (provenance) |
| Target consumer | pandas, DuckDB, Spark, dashboards | Scanpy, scVI, single-cell notebooks |
| Expression data | None (state scalars only: viability, stress, passage) | Full `log2(1 + CPM)` vector per row |
| Serialization call | `export_parquet(path)` | `export_anndata(path)` |

Sources: [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L40-L48), [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L76-L100)

The two planes are populated inside the same `record_step` call, so a single evaluation run yields both artifacts with guaranteed row alignment — every Parquet step row and every AnnData `obs` row carries the same `episode_id`, `step`, and `reward` join keys. The following diagram shows how one recording pass fans out into both destinations:

```mermaid
flowchart LR
    RS["record_step(info, state)"] --> SR["Plane 1: _step_rows<br/>step-level dict per step"]
    RS --> CM{"single_cell_log_cpm<br/>present & gene-aligned?"}
    CM -- "yes" --> PC["Plane 2: per-cell rows<br/>one obs row per cell"]
    CM -- "no" --> PS["Plane 2: population row<br/>mean_expression vector"]
    SR --> DF["to_dataframe / export_parquet<br/>.parquet"]
    PC --> AD["to_anndata / export_anndata<br/>.h5ad"]
    PS --> AD
```

Sources: [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L100-L135)

## Installation: The Lean-Core `export` Extra

Neither `pandas`, `pyarrow`, nor `anndata` is part of CellGym's core dependency set — a deliberate constraint documented in the packaging config, which keeps the core under 60 MB so serverless deployments fit Vercel's 250 MB limit. Export capabilities live behind the optional `cellgym[export]` extra:

```bash
pip install "cellgym[export]"
```

| Extra | Packages pinned | Enables |
|---|---|---|
| `export` | `anndata>=0.10.0`, `pandas>=2.2.0`, `pyarrow>=15.0.0` | DataFrame, Parquet, and `.h5ad` output |
| `dev` | includes all `export` pins plus pytest/ruff/mypy | Local development and the exporter test suite |

The exporter uses **lazy imports**: `pandas` and `anndata` are imported only via `importlib` at the moment a conversion method is invoked, not at module load. If the extra is missing, you get an actionable `RuntimeError` naming the exact extra and version pins (`"Trajectory DataFrame/Parquet export requires 'cellgym[export]' (pandas>=2.2.0, pyarrow>=15.0.0)"`), rather than an opaque `ModuleNotFoundError` at import time. This means merely importing `cellgym.logging` costs nothing on lightweight deployments.

Sources: [pyproject.toml](/pyproject.toml#L35-L60), [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L15-L36)

## Recording Steps: The `info` Contract

`TrajectoryExporter` is decoupled from the environment: it never touches `BioLabEnv` directly. Instead, it consumes the standard Gymnasium 5-tuple — `(obs, reward, terminated, truncated, info)` — through a single method:

```python
exporter.record_step(
    episode_id=f"{agent_name}_ep{ep}",
    step=ep_steps + 1,
    reward=reward,
    terminated=terminated,
    truncated=truncated,
    info=info,
    state=info.get("latent_state") or env.state,
)
```

The `info` dictionary must carry several structured objects produced by `BioLabEnv.step()`: `budget_receipt` (a `BudgetReceipt` with cost/time accounting), `ood_assessment` (an `OODAssessment` with uncertainty scores), `assay_output` (an `AssayOutput` with the noisy readout), plus scalar action fields (`intervention_class`, `target_id`, `dosage_normalized`, `assay_type`) and outcome flags (`task_solved`, `culture_dead`). Missing keys raise a `KeyError` immediately — the exporter fails fast rather than silently writing incomplete rows.

Sources: [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L50-L75), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L546-L572)

The **latent state requirement** deserves attention. Every recorded step must resolve a `CellPopulationState` — either via the explicit `state=` parameter or via `info["latent_state"]` — because viability, stress load, passage number, and expression vectors all come from the *latent* ground truth, not the noisy observation. If neither is available, `record_step` raises a `KeyError` whose message tells you exactly how to fix it: construct the environment with `BioLabEnv(include_latent_state_in_info=True)` (or pass `state=env.state` yourself). This flag exists because embedding the full latent state (an `(n_cells, n_genes)` matrix) in every `info` dict is memory-expensive, so it defaults to `False` in `EnvironmentConfig` and is opt-in.

Sources: [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L62-L68), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L75-L84), [config.py](/src/cellgym/config.py#L94-L103)

In practice you rarely call `record_step` manually. The evaluation harness accepts an optional `exporter` argument and invokes it automatically after every `env.step()`, tagging each episode `"{agent_name}_ep{N}"` — so integrating export into an existing `evaluate_agent` loop is a one-line change:

```python
summary = evaluate_agent(env, agent, agent_name="ppo", exporter=exporter, ...)
```

Sources: [eval_harness.py](/src/cellgym/agents/eval_harness.py#L50-L59), [eval_harness.py](/src/cellgym/agents/eval_harness.py#L73-L82)

## Capture Modes: Per-Cell vs Population Summary

The AnnData plane operates in two modes, selected per step by inspecting the assay output. If `assay_output.single_cell_log_cpm` is populated **and** its gene axis matches the gene universe (`shape[1] == len(state.gene_names)`), the exporter appends one `obs` row *per simulated cell*, giving the `.h5ad` file genuine single-cell resolution. Otherwise, it falls back to a single population-summary row built from `state.mean_expression` — the subclone-weighted average expression vector. Cell identifiers encode their provenance: per-cell rows are named `{episode_id}_s{step}_c{cell_idx}` while summary rows use `{episode_id}_s{step}_pop`, and `source_assay` distinguishes real assay readouts from `latent_summary (...)` placeholders.

```mermaid
flowchart TD
    AO["info['assay_output']"] --> C{"single_cell_log_cpm<br/>is not None?"}
    C -- "no" --> SUM["Population summary row<br/>source_assay = latent_summary"]
    C -- "yes" --> G{"gene axis matches<br/>state.gene_names?"}
    G -- "no" --> SUM
    G -- "yes" --> SC["Per-cell rows<br/>one obs entry per cell"]
    SC --> H5["AnnData X matrix"]
    SUM --> H5
```

Sources: [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L102-L135)

Which assay types populate `single_cell_log_cpm` is decided upstream by the `AssayNoiseInjector`, not the exporter. This produces a direct mapping from the agent's assay choice to the resolution of your exported `.h5ad`:

| Assay readout | `single_cell_log_cpm` content | Exported obs rows per step |
|---|---|---|
| `FULL_SCRNA_SEQ` | `(n_cells, n_genes)` noisy per-cell matrix | `n_cells` per-cell rows (`..._c0`, `..._c1`, …) |
| `BULK_RNA_SEQ` | `(1, n_genes)` pseudobulk vector | 1 pseudo-cell row |
| `TARGETED_PANEL_50` | `None` (calibrated panel vector only) | 1 population-summary row |
| `VIABILITY_ONLY` | `None` | 1 population-summary row |

Sources: [noise.py](/src/cellgym/biology/noise.py#L24-L35), [noise.py](/src/cellgym/biology/noise.py#L137-L145), [noise.py](/src/cellgym/biology/noise.py#L183-L215)

> [!TIP]
> Because `BULK_RNA_SEQ` fills `single_cell_log_cpm` with a one-row pseudobulk matrix, bulk steps look like single "cells" in the exported AnnData — distinguish them via the `source_assay` column in `adata.obs` before running per-cell analyses.

A subtle consequence of the fallback design: the gene universe is locked on the **first** recorded step (`self._gene_names`), and every subsequent row must match that width. Since `state.mean_expression` always spans the full gene universe while scRNA matrices already do, the `X` matrix stays rectangular across mixed-assay episodes — the shape guard in the capture condition is what makes heterogeneous assay policies exportable.

Sources: [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L73-L74), [state.py](/src/cellgym/biology/state.py#L230-L233)

## Parquet Schema: The Step-Level RL Table

Each recorded step becomes one flat dictionary with all values coerced to native Python scalars (`float`, `int`, `bool`, `str`) so the resulting DataFrame has stable dtypes. The schema is a complete RL-experiment ledger — action, cost, latent biology, uncertainty, reward, and episode outcome in a single row:

| Column group | Fields | Origin |
|---|---|---|
| Identity | `episode_id`, `step` | Harness-provided |
| Action | `intervention_class`, `target_id`, `dosage_normalized`, `assay_type` | `info` action echo |
| Budget | `cost_usd`, `remaining_budget_usd`, `elapsed_hours` | `info["budget_receipt"]` |
| Latent biology | `viability`, `stress_load`, `passage_number` | `CellPopulationState` |
| Uncertainty | `epistemic_uncertainty`, `ood_score`, `is_ood` | `info["ood_assessment"]` |
| Outcome | `reward`, `task_solved`, `culture_dead`, `terminated`, `truncated` | Step result + `info` flags |
| Task metrics | `metric_<name>` (dynamic, e.g. `metric_gpnmb_delta`) | Flattened from `info["task_metrics"]` |

The `metric_*` columns are generated dynamically by prefixing every key in `info["task_metrics"]` — task-specific signals like GPNMB fold-change appear as first-class columns without any schema changes on the exporter side. `export_parquet` creates parent directories as needed, writes via `df.to_parquet(path, index=False)` (PyArrow-backed), and returns the resolved `Path` for chaining. You can also stay in-memory with `to_dataframe()` if you want to aggregate before persisting.

Sources: [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L76-L100), [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L137-L148)

## AnnData Schema: X / obs / var / uns

The `.h5ad` output follows the AnnData convention precisely, so `sc.read_h5ad()` yields a fully annotated object. The expression matrix `X` is the stacked `float32` rows collected in capture mode; every other slot is annotated with single-cell-domain semantics:

| Slot | Content | Notes |
|---|---|---|
| `X` | `(n_rows, n_genes)` `float32` expression matrix | Units: `log2(1 + CPM)` (declared in `uns`) |
| `obs` | Per-row metadata: `episode_id`, `step`, `cell_id` (index), `source_assay`, `target_id`, `intervention_class`, `viability`, `reward`, `epistemic_uncertainty` | RL context attached to every cell |
| `var` | Gene metadata: `gene_symbol`, `in_50_panel`, `is_curated` | Indexed by gene symbol |
| `uns` | Provenance: `task_name`, `n_steps_recorded`, `units` | Experiment-level metadata |

Sources: [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L150-L182)

Two `var` annotations connect exports back to the biology catalog. `in_50_panel` flags genes belonging to `PANEL_50_GENES`, the curated targeted-panel universe used by the `TARGETED_PANEL_50` assay — so downstream analyses can instantly subset to panel genes. `is_curated` distinguishes named gene symbols from synthetic filler (anything prefixed `ENSG_PC_`, the auto-generated Ensembl-style IDs that pad the gene universe to `n_genes`), letting you filter to biologically meaningful genes. Building AnnData from an empty recorder raises `ValueError("No trajectory steps recorded; cannot build AnnData.")` — there is no valid empty-object representation.

Sources: [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L152-L169), [catalog.py](/src/cellgym/biology/catalog.py#L23-L34)

## End-to-End Usage

The canonical round trip — record during evaluation, export both formats, then read them back — is exercised verbatim by the test suite. This snippet mirrors that verified flow:

```python
from cellgym import BioLabEnv, load_config
from cellgym.agents import BaselinePPOAgent, PPOConfig, evaluate_agent
from cellgym.logging import TrajectoryExporter   # note: not re-exported at top level

env = BioLabEnv(config=load_config(task_name="sensitization"))

exporter = TrajectoryExporter(task_name="sensitization")
ppo = BaselinePPOAgent(env, config=PPOConfig(seed=42))
ppo.train(total_episodes=40, seed=42)

evaluate_agent(env, ppo, agent_name="BaselinePPOAgent",
               n_episodes=10, deterministic=True, exporter=exporter)

exporter.export_parquet("runs/traj.parquet")   # step-level RL ledger
exporter.export_anndata("runs/cells.h5ad")     # Scanpy-ready object
```

Note the import path: `TrajectoryExporter` is exported from `cellgym.logging` (`from cellgym.logging import TrajectoryExporter`) but deliberately omitted from the top-level `cellgym.__init__`, consistent with the lean-core deployment philosophy. After export, standard readers verify integrity — the test round-trips both artifacts and asserts the Parquet contains the join-key columns (`episode_id`, `step`, `target_id`, `reward`, `epistemic_uncertainty`) and the AnnData has `n_vars == 2000` with `in_50_panel` present in `var`:

```python
df = pd.read_parquet("runs/traj.parquet")
adata = sc.read_h5ad("runs/cells.h5ad")   # adata.obs["episode_id"] links back to df
```

Sources: [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L18-L60), [logging/\_\_init\_\_.py](/src/cellgym/logging/__init__.py#L1-L8), [\_\_init\_\_.py](/src/cellgym/__init__.py#L1-L65)

## Design Rationale

Three engineering decisions define this subsystem's character. **First, passive observation over environment modification**: the exporter hooks into the existing `evaluate_agent` loop as an optional side-channel, so agents and environments carry zero export-awareness — training code paths stay untouched and the exporter only activates during evaluation. **Second, fail-fast contracts over silent degradation**: missing latent state or missing `info` keys raise immediately with remediation hints in the message, because a trajectory file missing budget data is worse than no file at all. **Third, format-appropriate coercion**: every Parquet value passes through an explicit `float()`/`int()`/`bool()` cast, eliminating the NumPy-scalar-vs-Python-scalar dtype surprises that plague `df.to_parquet` consumers downstream.

> [!TIP]
> When running multi-agent comparisons, share one exporter per agent and use distinct `agent_name` values — since `episode_id` is built as `{agent_name}_ep{N}`, a single merged Parquet then supports `df.groupby("episode_id")` style cross-policy analysis without schema collisions.

Sources: [eval_harness.py](/src/cellgym/agents/eval_harness.py#L73-L82), [trajectory_exporter.py](/src/cellgym/logging/trajectory_exporter.py#L62-L75)

## Where to Go Next

The exporter is the terminal consumer of nearly every subsystem documented in this catalog, so the reading order that illuminates it most is upstream-first: start with [Cell Population State Model](5-cell-population-state-model) to understand where `viability`, `mean_expression`, and gene universes come from, then [scRNA-seq Noise Modeling](7-scrna-seq-noise-modeling) for why `single_cell_log_cpm` exists and what its noise profile means for downstream Scanpy analyses. The [OOD Guard & Uncertainty Estimation](8-ood-guard-and-uncertainty-estimation) page explains the `epistemic_uncertainty` and `ood_score` columns you'll be slicing in the Parquet, while [Lab Budget & Viability Management](9-lab-budget-and-viability-management) covers the `BudgetReceipt` fields. To see the exporter inside a full training pipeline, continue to [Training & Evaluation Harness](19-training-and-evaluation-harness); for deployment of the models these trajectories train, proceed to [FastAPI & Vercel Deployment](21-fastapi-and-vercel-deployment); and to understand the `include_latent_state_in_info` flag from the configuration side, see [Configuration System](22-configuration-system).

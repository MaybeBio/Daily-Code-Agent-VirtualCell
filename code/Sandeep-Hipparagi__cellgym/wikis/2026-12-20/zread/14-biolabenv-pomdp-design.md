

This page documents the formal POMDP (Partially Observable Markov Decision Process) structure of `BioLabEnv` — the Gymnasium-compatible virtual laboratory at the core of CellGym's RL interface. It covers the hidden state model, the composite action and observation spaces, the episode lifecycle (`reset()`/`step()` semantics), termination logic, and the reproducibility guarantees that make trajectories scientifically auditable. Component internals — noise physics, Hill kinetics, OOD statistics, and reward shaping — are treated here only as architectural interfaces; their full treatments live in the dedicated Deep Dive pages.

## The POMDP Formalism: Hidden State Behind a Noisy Assay Window

`BioLabEnv` is formally declared as `gym.Env[dict[str, Any], dict[str, Any]]` and its docstring identifies it as a POMDP virtual laboratory. The crucial design decision is the separation between the **latent state** — a `CellPopulationState` carrying ~20,000 genes across 64 simulated cells, plus viability, stress load, subclone fractions, and passage number — and what the agent actually sees. The latent state is never placed in the observation; it is only exposed through `info["latent_state"]` when the `include_latent_state_in_info` debugging flag is enabled (default `False`). This is what makes the problem *partially* observable: the agent must infer biology from noisy assay measurements rather than reading ground truth.

The observation pipeline is a four-stage cascade: a chosen intervention mutates the latent state through `CellGemmaTransition`, the resulting ensemble is scored by `OODGuard` for uncertainty, and finally `AssayNoiseInjector.measure()` produces the noisy readout the agent receives. Each stage is owned by a separate module in `src/cellgym/biology/`, so the environment orchestrates but does not implement biology itself.

```mermaid
flowchart LR
    A["RL Agent"] -->|"aₜ: (intervention_type,<br/>target, dose, assay)"| E["BioLabEnv.step()"]
    E --> C["LabBudgetManager.charge<br/>deduct USD + advance hours"]
    C --> T["CellGemmaTransition<br/>latent state update<br/>(backend rollouts)"]
    T --> G["OODGuard.evaluate<br/>epistemic + OOD score"]
    G --> N["AssayNoiseInjector.measure<br/>NB sampling + dropout<br/>+ batch effects"]
    N -->|"oₜ₊₁: partial noisy<br/>expression + masks"| A
    T -.->|"hidden CellPopulationState<br/>never in obs"| T
```

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L41-L59), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L63-L102), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L566-L567), [state.py](/src/cellgym/biology/state.py#L1-L11)

The latent state itself is constructed at episode start from curated baseline profiles (e.g., `melanoma_braf_resistant`, `B-CPAP`, `TPC-1`) that pin key transcripts to log2(1+CPM) values, making the initial hidden state a reproducible function of `(baseline_profile, seed)`. For a full treatment of this representation, see [Cell Population State Model](5-cell-population-state-model).

Sources: [state.py](/src/cellgym/biology/state.py#L12-L76), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L256-L262)

## Action Space: A Four-Component Intervention Protocol

Actions are a `spaces.Dict` with four independent components, mirroring how a real wet-lab scientist plans an experiment: choose the intervention modality, pick a target, set the dose, and decide which assay to read out. The modality axis enumerates `InterventionClass` values in a fixed `_INTERVENTION_ORDER` tuple: small molecule, cytokine, CRISPR, patient tumor baseline, and — critically — **declare resistant**, a fifth protocol action that ends the episode without touching biology (see below).

| Component | Gymnasium Space | Semantics |
|---|---|---|
| `intervention_type` | `Discrete(5)` | Index into `_INTERVENTION_ORDER`: small molecule, cytokine, CRISPR, patient baseline, declare resistant |
| `target_id_or_smiles` | `Discrete(N)` | Index into the active `TargetCatalog` (N = catalog size) |
| `dosage_level` | `Box(0.0, 1.0, (1,))` | Normalized dose / MOI intensity |
| `assay_readout_type` | `Discrete(4)` | `VIABILITY_ONLY`, `TARGETED_PANEL_50`, `BULK_RNA_SEQ`, `FULL_SCRNA_SEQ` |

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L32-L38), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L109-L116), [noise.py](/src/cellgym/biology/noise.py#L15-L21), [types.py](/src/cellgym/types.py#L8-L19)

> [!TIP]
> The class docstring still reads `Discrete(4)` for `intervention_type`, but the constructor builds `Discrete(len(_INTERVENTION_ORDER))` — five actions. The fifth, `DECLARE_RESISTANT`, is an episode-termination protocol move rather than a biological intervention, so policy code must handle five modalities regardless of what older docs claim.

Not every (modality, target) pair is valid — small molecules resolve to compound targets, CRISPR to gene targets — so the environment provides three mask helpers for constrained policy heads: `valid_target_indices()` returns catalog indices matching a class, `get_valid_target_mask()` returns a boolean catalog mask (defaulting to index 0 when a class has no targets), and `get_allowed_intervention_mask()` exposes which modalities the active task permits. The third mask is also copied into every `info` dict so logging harnesses can audit action legality per step.

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L156-L181), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L104-L107)

Target resolution is deliberately forgiving. `_resolve_action_target()` accepts either an integer catalog index or a string (SMILES / gene / target ID), and if the supplied index belongs to a different intervention class than the one chosen, it maps cleanly into the chosen class via modular indexing rather than raising. For human-facing code, `step_custom()` is a keyword wrapper that accepts string targets and `AssayReadoutType` enums directly, translating them into the raw dict action before delegating to `step()`.

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L183-L208), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L574-L589)

## Observation Space: What the Agent Actually Perceives

The observation dict packs eight channels into a fixed schema. Expression values arrive as noisy log2(1+CPM) numbers in `Box(-1.0, 20.0)`, where the low bound is a **sentinel**: `-1.0` marks genes that were not assayed this step. The companion `observed_mask` (1.0 where measured) lets policies distinguish "gene reads zero because it's silent" from "gene was never measured" — the essential mechanism of partial observability at the gene level. `obs_dim` defaults to `min(observed_panel_size=256, n_genes=20000)` = 256.

| Key | Gymnasium Space | Meaning |
|---|---|---|
| `observed_expression` | `Box(-1.0, 20.0, (obs_dim,))` | Noisy log2(1+CPM) vector; `-1.0` sentinel for unassayed genes |
| `observed_mask` | `Box(0.0, 1.0, (obs_dim,))` | 1.0 where the gene was assayed this step |
| `viability` | `Box(0.0, 1.0, (1,))` | Noisy viability readout |
| `remaining_budget` | `Box(0.0, 1.0, (1,))` | USD remaining, normalized to initial budget |
| `elapsed_time` | `Box(0.0, 1.0, (1,))` | Wall-clock hours, normalized to `max_hours` |
| `uncertainty` | `Box(0.0, 10.0, (2,))` | `[epistemic_uncertainty, ood_score]` from the OOD guard |
| `last_assay_type` | `Discrete(4)` | Assay used to produce this observation |
| `step_index` | `Discrete(max_steps + 1)` | Episode progress counter |

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L118-L133), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L210-L229), [config.py](/src/cellgym/config.py#L98-L107)

Because the agent *chooses* the assay each step, the information-acquisition strategy is part of the policy itself. The four readouts form an explicit cost/resolution frontier priced by the budget manager — a cheap viability check tells you nothing about transcripts, while full scRNA-seq yields per-cell counts at 75× the cost of the panel:

| Assay readout | Cost (USD) | Duration (hours) | Information yielded |
|---|---|---|---|
| `VIABILITY_ONLY` | 20 | 2 | Scalar viability only; no genes added to mask |
| `TARGETED_PANEL_50` | 120 | 6 | 50-gene targeted panel vector |
| `BULK_RNA_SEQ` | 450 | 24 | Pseudobulk transcriptome |
| `FULL_SCRNA_SEQ` | 1500 | 48 | Per-cell UMI counts + re-normalized log-CPM matrix |

Sources: [config.py](/src/cellgym/config.py#L46-L61), [budget.py](/src/cellgym/envs/budget.py#L11-L16), [noise.py](/src/cellgym/biology/noise.py#L24-L35)

The noise that degrades these readouts is generated by `AssayNoiseInjector`: expected counts are scaled by log-normally drawn library sizes, sampled through a Gamma-Poisson (negative binomial) mixture, then subjected to logistic dropout whose probability rises for lowly expressed transcripts, plus Gaussian batch shifts keyed to passage number. This is the observation kernel Ω of the POMDP; its statistical derivation is documented in [scRNA-seq Noise Modeling](7-scrna-seq-noise-modeling).

Sources: [noise.py](/src/cellgym/biology/noise.py#L66-L118), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L508-L514)

## Episode Lifecycle: `reset()` and the `step()` Execution Flow

`reset()` establishes the episode in five ordered steps: derive an effective seed (either the explicit argument or `SeedSequence([config_seed, episode_counter])` to prevent reset-to-reset correlation), resolve the baseline profile (honoring `options["cell_line"]`, with `"random_blinded"` sampling uniformly from the thyroid cell lines for blinded benchmarking), instantiate `CellPopulationState.from_baseline()`, reset the budget manager, and run one initial assay — viability-only by default, overridable via `options["initial_assay"]`. The returned `info` carries the resolved cell line, task metrics, remaining USD, elapsed hours, the allowed-intervention mask, and the assays run so far.

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L231-L303)

`step()` is a three-branch dispatch, and reading it as a decision tree clarifies the entire environment contract:

```mermaid
flowchart TD
    S["step(action)"] --> V{"intervention_type allowed<br/>by task mask?"}
    V -->|"No"| P["Protocol violation branch:<br/>state frozen, budget untouched<br/>reward = -2.0, flag set"]
    P --> T1["truncated only when<br/>step_count ≥ max_steps"]
    V -->|"Yes"| D{"Action is<br/>DECLARE_RESISTANT?"}
    D -->|"Yes"| DR["Set declared_resistant flag<br/>task computes reward<br/>terminated = True"]
    D -->|"No"| B["BudgetManager.charge<br/>(intervention + assay cost,<br/>incubation + assay hours)"]
    B --> T["CellGemmaTransition.step<br/>→ next latent state"]
    T --> O["OODGuard.evaluate<br/>→ epistemic + OOD score"]
    O --> M["AssayNoiseInjector.measure<br/>→ noisy AssayOutput"]
    M --> R["task.compute_step_reward<br/>→ RewardBreakdown"]
    R --> TERM{"culture dead OR budget<br/>exhausted OR task solved?"}
    TERM -->|"Yes"| ENDT["terminated = True"]
    TERM -->|"No"| TR{"time exhausted OR<br/>steps ≥ max_steps?"}
    TR -->|"Yes"| ENDX["truncated = True"]
    TR -->|"No"| CONT["continue episode"]
```

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L305-L393), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L395-L471), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L473-L538)

**Branch 1 — protocol violation.** If the chosen modality is disallowed by the active task, the environment takes a zero-cost, zero-time, zero-state-change path: it increments only the step counter, replays the last assay output, and returns a fixed reward of `-2.0` with an `OODAssessment` stub flagged `disallowed_intervention_type` and `info["protocol_violation"] = True`. No biology runs and no budget is charged — the penalty is the entire consequence, which keeps illegal actions cheap to detect but expensive in reward.

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L318-L393)

> [!TIP]
> The `-2.0` violation reward is deliberately constructed as a `RewardBreakdown` with `ood_penalty=2.0` and all other components zero, so downstream audit code can distinguish "agent broke protocol" from "biology went wrong" by inspecting the decomposition rather than the scalar.

**Branch 2 — declare resistant.** The `DECLARE_RESISTANT` action clones the current state, sets `diagnostic_evidence_flags["declared_resistant"]`, asks the task to score the episode, and returns `terminated=True` with a zero-item budget receipt. This gives policies an explicit "give up / conclude resistance" protocol move — essential for tasks where correctly identifying an unresponsive culture is itself the objective.

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L395-L471)

**Branch 3 — normal intervention.** The full pipeline runs: cost is estimated and charged (yielding a frozen `BudgetReceipt` dataclass itemizing intervention cost, assay cost, incubation hours, and assay hours), deterministic per-step seeds are spawned, `CellGemmaTransition` produces the next latent state, the OOD guard scores the ensemble, the noise injector generates the observation, and the task computes the reward. Before overwriting `self._state`, the environment also records a diagnostic flag `stalled_killing_observed` when a non-viability assay reveals high GPNMB fold-change (≥2.0) with low CAR-T killing (<0.30) — an evidence trail for downstream analysis.

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L473-L527), [budget.py](/src/cellgym/envs/budget.py#L58-L123)

## Termination and Truncation Semantics

The environment follows the Gymnasium `terminated`/`truncated` convention precisely, and the distinction is biologically meaningful: `terminated` means the *experiment concluded* (culture died, money ran out, or the goal was achieved), while `truncated` means the *protocol hit a wall-clock or step cap* without a biological verdict. Downstream bootstrapping logic should treat these differently.

| Signal | Trigger | Default threshold | Source of truth |
|---|---|---|---|
| `terminated=True` | `culture_dead` — viability below floor | `min_viability = 0.05` | `state.is_alive()` |
| `terminated=True` | `receipt.budget_exhausted` | `remaining_budget_usd ≤ 0` (initial $6,000) | `BudgetReceipt` |
| `terminated=True` | `task.is_success(next_state)` | Task-defined criteria | `BaseTask` subclass |
| `truncated=True` | `receipt.time_exhausted` | `elapsed_hours ≥ 336` | `BudgetReceipt` |
| `truncated=True` | step cap reached | `step_count ≥ max_steps = 12` | `LabBudgetManager` |

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L529-L538), [config.py](/src/cellgym/config.py#L39-L45), [tasks/base.py](/src/cellgym/envs/tasks/base.py#L34-L69)

Note that the reward returned in every branch is `float(reward_bd.total)` — the scalar projection of the interpretable `RewardBreakdown` (progress, alignment, toxicity, OOD, cost, parsimony, terminal bonus) that the task layer produces. How those components are weighted and why, is the subject of [Reward Registry & Task Design](15-reward-registry-and-task-design) and [Anti-Reward-Hacking Mechanisms](17-anti-reward-hacking-mechanisms).

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L517-L527), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L540-L572), [tasks/base.py](/src/cellgym/envs/tasks/base.py#L19-L31)

## Reproducibility: Collision-Free Seed Spawning

A subtle but load-bearing detail: transition dynamics and assay noise use *independent* RNG streams per step. `_spawn_step_seeds()` feeds `[episode_seed, step_index]` into `np.random.SeedSequence` and calls `.spawn(2)` to derive two non-overlapping child seeds — one for `CellGemmaTransition`, one for `AssayNoiseInjector`. Combined with the episode-counter reset seeding and the passage-number-keyed batch effect, this guarantees that a `(config, seed)` pair reproduces an exact trajectory, while different steps remain statistically independent streams.

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L141-L148), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L237-L244), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L270-L282)

> [!TIP]
> Set `include_latent_state_in_info=True` (constructor argument or `EnvironmentConfig`) to copy the true `CellPopulationState` into `info` each step. This converts the POMDP into a fully observable MDP for debugging, belief-state analysis, and unit tests — but must stay `False` for honest benchmark runs, since the latent state trivially leaks the biology the agent is supposed to infer.

## Component Interaction Map

The environment acts as a pure orchestrator: every scientific capability is delegated to a module in `src/cellgym/biology/` or the pluggable task registry, which is what makes each layer independently swappable (e.g., mock backend for CI, GGUF backend for local inference).

```mermaid
flowchart TB
    subgraph Env["src/cellgym/envs/"]
        ENV["BioLabEnv<br/>biolab_env.py<br/>(orchestrator)"]
        BM["LabBudgetManager<br/>budget.py"]
        TASK["BaseTask + RewardRegistry<br/>tasks/base.py"]
    end
    subgraph Bio["src/cellgym/biology/"]
        STATE["CellPopulationState<br/>state.py (latent S)"]
        TRANS["CellGemmaTransition<br/>kinetics.py (T)"]
        NOISE["AssayNoiseInjector<br/>noise.py (Ω)"]
        OOD["OODGuard<br/>ood_guard.py"]
        CAT["TargetCatalog<br/>catalog.py"]
    end
    ENV -->|"owns + resets"| BM
    ENV -->|"delegates reward + success"| TASK
    ENV -->|"resolves action → TargetSpec"| CAT
    ENV -->|"transition step"| TRANS
    ENV -->|"uncertainty query"| OOD
    ENV -->|"observation generation"| NOISE
    TRANS -->|"produces next"| STATE
    NOISE -->|"reads latent"| STATE
    TASK -->|"scores"| STATE
```

Sources: [biolab_env.py](/src/cellgym/envs/biolab_env.py#L86-L102), [envs/__init__.py](/src/cellgym/envs/__init__.py#L5-L28)

For the layers this page treated as black boxes, continue with: the transition engine in [Hill Kinetics & Transition Dynamics](6-hill-kinetics-and-transition-dynamics), uncertainty scoring in [OOD Guard & Uncertainty Estimation](8-ood-guard-and-uncertainty-estimation), cost economics in [Lab Budget & Viability Management](9-lab-budget-and-viability-management), and how the inference backend behind `CellGemmaTransition` is abstracted in [Backend Abstraction & Mock Backend](10-backend-abstraction-and-mock-backend). To build agents against this interface, proceed to [NumPy PPO Baseline Agent](18-numpy-ppo-baseline-agent).

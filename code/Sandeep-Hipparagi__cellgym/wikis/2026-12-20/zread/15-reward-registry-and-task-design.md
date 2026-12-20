

Every RL environment needs a notion of "doing well", but a virtual wet lab needs a notion of "doing good biology". CellGym separates these concerns cleanly: `BioLabEnv` owns the POMDP mechanics (state, budget, noise, OOD gating), while a **pluggable task layer** owns the biological objective, the success criteria, and the reward function. This page dissects that layer — the `RewardRegistry` plugin mechanism, the `BaseTask` contract, the three registered benchmark tasks with their exact shaping formulas, the `DECLARE_RESISTANT` protocol, and the YAML configuration surface that binds it all together.

## The Pluggable Task Layer at a Glance

The task layer is built on a classic **class-level registry pattern**: `RewardRegistry` maintains a module-level `_tasks` dictionary mapping string task names to `BaseTask` subclasses. Concrete tasks self-register at import time via the `@RewardRegistry.register(name)` decorator, which both inserts the class into the registry and stamps `task_cls.name = name` onto the class itself. Consumption is symmetrical: `RewardRegistry.create(name, config)` instantiates a task by key, and raises a `KeyError` listing all available task names if the key is unknown — a deliberate diagnostic affordance that makes misconfiguration fail loudly instead of silently.

```mermaid
classDiagram
    class RewardRegistry {
        +_tasks : ClassVar dict~str, type~
        +register(name) Callable
        +create(name, config) BaseTask
        +available() tuple~str~
    }
    class BaseTask {
        <<abstract>>
        +name : str
        +allowed_intervention_types
        +baseline_profile : str
        +evaluate_state(state)* dict~str, float~
        +is_success(state)* bool
        +compute_step_reward(...)* RewardBreakdown
    }
    class RewardBreakdown {
        <<frozen dataclass>>
        +total : float
        +progress : float
        +alignment : float
        +toxicity_penalty : float
        +ood_penalty : float
        +cost_penalty : float
        +parsimony_penalty : float
        +terminal_bonus : float
        +metrics : dict
    }
    class SensitizationTask
    class PathwayDiscoveryTask
    class ThyroidGPNMBBenchmarkTask
    BaseTask <|-- SensitizationTask : @register("sensitization")
    BaseTask <|-- PathwayDiscoveryTask : @register("pathway_discovery")
    BaseTask <|-- ThyroidGPNMBBenchmarkTask : @register("thyroid_gpnmb")
    RewardRegistry ..> BaseTask : create() instantiates
    BaseTask ..> RewardBreakdown : returns per step
```

Registration only happens when the task modules are imported, so `envs/tasks/__init__.py` eagerly imports all three task classes and re-exports them in `__all__`. `BioLabEnv` additionally imports `thyroid_gpnmb` directly, guaranteeing the registry is populated before any task lookup occurs.

Sources: [base.py](src/cellgym/envs/tasks/base.py#L67-L90), [__init__.py](src/cellgym/envs/tasks/__init__.py#L1-L19), [biolab_env.py](src/cellgym/envs/biolab_env.py#L33-L34)

## The BaseTask Contract

`BaseTask` is a minimal ABC: it holds a `TaskConfig` (falling back to a default-constructed one), exposes `baseline_profile` as a property over that config, declares an optional `allowed_intervention_types` class attribute, and requires exactly three abstract hooks. This contract is the entire interface `BioLabEnv` depends on — the environment never inspects task internals beyond these members and `task.name`.

| Contract member | Kind | Purpose |
|---|---|---|
| `evaluate_state(state)` | abstract | Computes latent biological progress metrics (e.g., signature alignment, fold change) surfaced in `info["task_metrics"]` and `render()` |
| `is_success(state)` | abstract | Boolean success predicate driving episode termination |
| `compute_step_reward(...)` | abstract | Produces the per-step `RewardBreakdown` from prev/next state plus environment context (target, assay output, OOD assessment, budget receipt) |
| `allowed_intervention_types` | class attr | `None` = all intervention classes permitted; a tuple restricts the action mask |
| `baseline_profile` | property | Delegates to `config.baseline_profile`; seeds `reset()` initial state |

Note that `compute_step_reward` receives everything the task needs as keyword-only arguments — including `AssayOutput`, `OODAssessment`, and `BudgetReceipt` — meaning reward shaping can react to *observed* assay results, uncertainty, and cost, not just latent state. The `InterventionType` used in the tuple is a public alias of `InterventionClass` from the shared types module.

Sources: [base.py](src/cellgym/envs/tasks/base.py#L34-L64), [types.py](src/cellgym/types.py#L7-L16)

## RewardBreakdown: An Auditable Reward Ledger

Rather than returning a bare float, every task returns a `RewardBreakdown` — a frozen, slotted dataclass that decomposes the scalar reward into seven interpretable components plus a free-form `metrics` dict of latent biological measurements. This decomposition is the backbone of CellGym's transparency: the environment places the full breakdown into `info["reward_breakdown"]` each step, so training harnesses and audits can attribute return to cause.

| Field | Type / default | Semantic |
|---|---|---|
| `total` | `float` | The scalar RL reward: `progress + alignment − penalties + terminal_bonus` |
| `progress` | `float` | Delta-shaped improvement between `prev_state` and `next_state` |
| `alignment` | `float` | Absolute proximity bonus to the target biological state |
| `toxicity_penalty` | `float` | Viability drops, low-viability zones, stress load, off-target drift |
| `ood_penalty` | `float` | Scaled from `OODAssessment.reward_penalty` produced by the OOD guard |
| `cost_penalty` | `float` | Scales with cumulative spend relative to `initial_budget_usd` |
| `parsimony_penalty` | `float = 0.0` | Intervention-count cost (only `pathway_discovery` uses it today) |
| `terminal_bonus` | `float = 0.0` | Death/success episode-end adjustments |
| `metrics` | `dict[str, float]` | Task-specific latent diagnostics snapshot |

> [!TIP]
> The component fields are signed by *convention* — penalties are stored as positive magnitudes and subtracted when `total` is assembled in each task. Any custom task must follow the same convention or downstream audit tooling that reads `reward_breakdown` will misinterpret signs.

Sources: [base.py](src/cellgym/envs/tasks/base.py#L19-L31)

## Registered Task Catalog

Three tasks ship in-tree, each targeting a distinct biological question and a distinct reward geometry. The table summarizes their registry keys, baselines, success predicates, and intervention restrictions; the following sections give the exact shaping formulas.

| Property | `sensitization` | `pathway_discovery` | `thyroid_gpnmb` |
|---|---|---|---|
| Class | `SensitizationTask` | `PathwayDiscoveryTask` | `ThyroidGPNMBBenchmarkTask` |
| Objective | Upregulate immunotherapy-sensitizing signature (GPNMB, HLA-A, B2M, CD274, CXCL10) | Reverse oncogenic signature (suppress MYC/STAT3/KRAS/BCL2; restore TP53/CDKN2A/HLA-A) with minimal edits | Functional GPNMB upregulation *and* CAR T killing across 3 thyroid lines |
| Baseline | `melanoma_braf_resistant` | `nsclc_egfr_tki_resistant` | `B-CPAP` / `IHH-4` / `TPC-1` |
| Success | alignment ≥ 0.72, primary ≥ target−3.0, viability ≥ 0.50 | reversal ≥ 0.65, 1 ≤ edits ≤ 2, viability ≥ 0.45 | killing ≥ 0.60, fold change ≥ 2.0, viability ≥ 0.55 — or evidence-gated resistance declaration |
| Allowed interventions | All (`None`) | All (`None`) | `SMALL_MOLECULE` + `DECLARE_RESISTANT` (small-molecule mode) |
| Distinctive penalty | Off-target background drift | CRISPR parsimony / redundancy | Cell-line resistance decoupling |

Sources: [sensitization.py](src/cellgym/envs/tasks/sensitization.py#L16-L35), [pathway_discovery.py](src/cellgym/envs/tasks/pathway_discovery.py#L16-L42), [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L17-L70)

## Sensitization: Asymmetric Alignment Shaping

`SensitizationTask` measures alignment by comparing each signature gene's mean expression against its configured target — with a deliberate **asymmetric tolerance**: expression shortfalls are penalized at full weight, while overshoot is free up to +2.0 log-units and only half-weight beyond. This encodes the biological reality that for surface-antigen upregulation, "at least as high as target" is what matters, and runaway overexpression is only mildly undesirable.

```python
norm_err = (shortfall + 0.5 * overshoot) / max(target_val, 1.0)
```

The step reward combines four channels: `progress = 4.0·Δalign + 0.15·Δprimary_biomarker`, a proximity bonus of `0.6·align`, toxicity shaping (`1.8×` viability drop, `2.0×` exposure below viability 0.65, `0.12×` stress beyond 1.2, all scaled by `config.toxicity_weight`), and a unique **background drift term** — the mean absolute expression change on genes beyond index 80, penalized at `0.25×` — which punishes interventions that move the transcriptome broadly rather than specifically. Cost is penalized at `budget_efficiency_weight × 5.0 ×` spend ratio, OOD at `ood_penalty_weight × assessment.reward_penalty`, and terminal adjustments are `−4.0` for a dead culture and `+2.0` for success.

Sources: [sensitization.py](src/cellgym/envs/tasks/sensitization.py#L37-L59), [sensitization.py](src/cellgym/envs/tasks/sensitization.py#L70-L77), [sensitization.py](src/cellgym/envs/tasks/sensitization.py#L79-L147)

## Pathway Discovery: Parsimony-Penalized Signature Reversal

`PathwayDiscoveryTask` scores a symmetric normalized error `|expr − target| / max(target, 4.0)` across a seven-gene disease/healthy signature, returning `1 − mean_err` clipped to `[0, 1]`. Its signature mechanism is **edit parsimony**: the task reconstructs the set of uniquely CRISPR-edited genes by parsing the intervention history — stripping the `CRISPR:` prefix and splitting on `+` for combinatorial edits — then penalizes sprawl. More than two unique edits incur `crispr_edit_penalty × (n − 2)` per step; *redundantly re-editing the same gene set* adds a flat `+0.25`; and any non-CRISPR intervention incurs the flat `non_crispr_penalty` (0.15 by default).

Success is a three-way conjunction — reversal ≥ 0.65, **between 1 and 2 unique edits**, viability ≥ 0.45 — and the terminal bonus encodes the scientific thesis directly: `+3.0` for a minimal (≤ 2 gene) solution versus `+1.0` for success achieved with a larger edit set. Progress uses `signature_weight × 2.0 × Δscore`, alignment adds `0.55 × score`, and the toxicity/cost channels mirror the sensitization task with slightly different constants (`1.4×` drop, low-viability threshold 0.55, stress threshold 1.5, cost `0.30 × ratio × 5.0`).

> [!TIP]
> The parsimony detector is string-convention dependent: it expects CRISPR target IDs in the exact `CRISPR:GENE1+GENE2` format. If you integrate a custom catalog or trajectory source, preserve this serialization or the edit set will silently parse as empty and parsimony penalties will never fire.

Sources: [pathway_discovery.py](src/cellgym/envs/tasks/pathway_discovery.py#L44-L56), [pathway_discovery.py](src/cellgym/envs/tasks/pathway_discovery.py#L58-L68), [pathway_discovery.py](src/cellgym/envs/tasks/pathway_discovery.py#L80-L87), [pathway_discovery.py](src/cellgym/envs/tasks/pathway_discovery.py#L111-L135)

## Thyroid GPNMB: Cell-Line-Aware Functional Endpoint

The flagship benchmark replaces "expression similarity" with a **functional endpoint**: `compute_car_t_killing_efficiency`, a static scorer that models whether engineered CAR T cells would actually clear the culture. It is a product of four terms — a sigmoid GPNMB surface-density drive (`1/(1+e^(−1.25(GPNMB−3.9)))`), an immune-readiness factor built from MHC-I (HLA-A, B2M) and chemokine (CXCL10) expression clipped to `[0.2, 1.0]`, an anti-apoptotic resistance burden from `(BCL2+MCL1+CD274+TGFBR1−19.5)/13` clipped to `[0, 0.85]`, and a `sqrt(viability)` factor. The critical line-specific mechanism: **TPC-1 resistance decoupling** — raw killing is multiplied by `0.36` and capped at `0.25`, encoding the prospective wet-lab observation that GPNMB elevation alone fails to restore CAR T susceptibility in that line.

This is why GPNMB shaping is tightly constrained in the reward: `gpnmb_progress` is `0.25·Δdelta` clipped to `[−0.5, +0.35]`, and the alignment channel is `0.08·min(max(0, ΔGPNMB), 2.0) + 0.95·killing` — an agent cannot farm reward by inflating the biomarker without moving killing efficiency. Progress on killing is worth `2.8×Δ`, the success terminal bonus is `+4.0 + 1.0 × budget_ratio`, and death costs `−4.0`. The task constructor also demonstrates configuration choreography: keyword arguments `cell_line` and `screen_mode` post-process the resolved config (`model_copy(update={"baseline_profile": ...})`) and translate `screen_mode` into the `allowed_intervention_types` restriction, raising `ValueError` on unknown modes.

Sources: [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L77-L114), [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L137-L149), [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L229-L236), [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L31-L70)

## The DECLARE_RESISTANT Protocol: Evidence-Gated Termination

`thyroid_gpnmb` introduces a fifth "intervention" that is not a perturbation at all: a terminal protocol decision where the agent declares the culture intrinsically resistant and ends screening. Because a lazy policy could farm this as an exit hatch, the task gates the payoff on **diagnostic evidence** — `has_diagnostic_evidence` is true only if at least one transcriptomic assay has run, or the environment has set the `stalled_killing_observed` flag (raised when a small molecule achieves ≥ 2.0-fold GPNMB change yet killing stays below 0.30). The outcome matrix is asymmetric and pedagogically precise:

| Declaration scenario | Step reward | Episode outcome |
|---|---|---|
| Blind guess on step 0 (no evidence, no history) | `−3.0` | Terminates, unsolved |
| False positive on a sensitizable line (B-CPAP / IHH-4) | `−4.0` | Terminates, unsolved |
| TPC-1 with diagnostic evidence (true resistance) | `+6.0 + 1.0 × budget_ratio` | Terminates, **success** |
| TPC-1 with history but no assays/evidence | `−1.5` | Terminates, unsolved |

The `budget_ratio` multiplier rewards *efficiently* reaching the correct resistance diagnosis, aligning the protocol reward with lab economics. In `BioLabEnv`, this branch is special-cased before the normal transition pipeline: the state is cloned with `declared_resistant` flagged, no budget is charged, and the episode terminates immediately with `reward_bd.total`.

Sources: [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L116-L121), [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L170-L227), [biolab_env.py](src/cellgym/envs/biolab_env.py#L494-L502), [biolab_env.py](src/cellgym/envs/biolab_env.py#L396-L475)

## How BioLabEnv Consumes the Registry

The environment wires the task in its constructor: an injected `task` object wins, otherwise `RewardRegistry.create(self.config.task.name, config=self.config.task)` resolves the YAML-selected task. The catalog is also task-conditional — `thyroid_gpnmb` gets the dedicated `build_thyroid_catalog()`, others get the generic `TargetCatalog`. The task's `allowed_intervention_types` is converted into a boolean mask over the canonical intervention order by `get_allowed_intervention_mask()`, exposed to agents in `info["allowed_intervention_mask"]` from `reset()` onward.

The reward pipeline inside `step()` follows a strict order of operations, visualized below:

```mermaid
flowchart TD
    A[Raw action dict] --> B{allowed_intervention_mask gate}
    B -- "disallowed" --> C["Protocol violation:<br/>reward = -2.0, ood_penalty = 2.0<br/>flag disallowed_intervention_type<br/>budget NOT charged"]
    B -- allowed --> D{DECLARE_RESISTANT?}
    D -- yes --> E["Terminal protocol branch:<br/>evidence-gated reward matrix<br/>episode ends"]
    D -- no --> F["budget_manager.charge<br/>(real cost accrual)"]
    F --> G["transition_engine.step<br/>CellGemma ensemble prediction"]
    G --> H["stalled_killing_observed<br/>evidence flag check"]
    H --> I["ood_guard.evaluate<br/>→ OODAssessment.reward_penalty"]
    I --> J["noise_injector.measure<br/>scRNA-seq assay readout"]
    J --> K["task.compute_step_reward<br/>→ RewardBreakdown"]
    K --> L{"is_success / culture dead /<br/>budget exhausted?"}
    L -- "any true" --> M["terminated = True"]
    L -- "otherwise" --> N["truncated on time /<br/>max_steps"]
```

Every branch funnels through the same `compute_step_reward` call signature, so tasks see a uniform context regardless of which path produced the state. Disallowed actions never reach the transition engine: the environment synthesizes a stub `OODAssessment` with `reward_penalty=2.0` and flags `("disallowed_intervention_type",)`, assembles a `RewardBreakdown(total=-2.0, ood_penalty=2.0)`, increments the step counter (so violations can still truncate the episode), and returns without charging the budget. On the normal path, the episode terminates on any of culture death, budget exhaustion, or `task.is_success`, and truncates on time exhaustion or `max_steps`.

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L81-L90), [biolab_env.py](src/cellgym/envs/biolab_env.py#L175-L181), [biolab_env.py](src/cellgym/envs/biolab_env.py#L320-L393), [biolab_env.py](src/cellgym/envs/biolab_env.py#L521-L542)

## Configuring Tasks Through YAML

Reward geometry is data, not code. The `TaskConfig` Pydantic model exposes every shaping constant the tasks consume — weights, thresholds, signature targets, and step limits — and each in-tree task ships a matching YAML file under `src/cellgym/configs/tasks/`. `load_config` resolves the task name from an explicit `task_name` argument or the `defaults` block in `config.yaml`, then loads `tasks/{name}.yaml`; importantly, the constructor pattern `config or TaskConfig(...)` in each task means a YAML-supplied config fully replaces the hard-coded in-class defaults.

| TaskConfig field | Default | Consumed by |
|---|---|---|
| `name` | `"sensitization"` | Registry lookup key |
| `baseline_profile` | `"melanoma_braf_resistant"` | Initial `CellPopulationState` |
| `primary_biomarker` | `"GPNMB"` | Sensitization progress channel |
| `screen_mode` | `"small_molecule"` | Thyroid intervention restriction |
| `target_killing_threshold` | `0.60` | Thyroid success predicate |
| `target_signature` | GPNMB/HLA-A/B2M/CD274/CXCL10 targets | Alignment scoring (both signature tasks) |
| `toxicity_weight` | `1.2` | All viability/stress channels |
| `ood_penalty_weight` | `0.8` | OOD channel scaling |
| `budget_efficiency_weight` | `0.15` | Cost channel scaling |
| `crispr_edit_penalty` / `non_crispr_penalty` | `0.35` / `0.15` | Pathway parsimony |
| `signature_weight` | `2.5` | Pathway progress gain |
| `max_steps` | `12` | Episode length hint |

For example, `thyroid_gpnmb.yaml` tightens the episode to 8 steps, sets `target_killing_threshold: 0.60`, and pins a four-gene signature — all overridable further by the `cell_line`/`screen_mode` constructor kwargs for per-line benchmark sweeps. Note that `max_steps` also appears in `BudgetConfig` and `EnvironmentConfig`; the environment reads `config.environment.max_steps` for truncation, while the task-level field shapes task-specific defaults.

Sources: [config.py](src/cellgym/config.py#L72-L95), [config.py](src/cellgym/config.py#L179-L189), [thyroid_gpnmb.yaml](src/cellgym/configs/tasks/thyroid_gpnmb.yaml#L1-L15), [pathway_discovery.yaml](src/cellgym/configs/tasks/pathway_discovery.yaml#L1-L17)

## Designing a Custom Task

Extending the catalog is deliberately mechanical — a new benchmark is one file plus one decorator, and the environment picks it up without modification. The required sequence:

1. **Subclass `BaseTask`** and implement the three hooks: `evaluate_state` (metrics for observability), `is_success` (termination predicate), and `compute_step_reward` (shaping). Accept an optional `TaskConfig` and provide sensible in-class defaults so the task works with zero configuration.
2. **Decorate with `@RewardRegistry.register("your_key")`** — the decorator stamps the `name` attribute and inserts the class into the registry, which also makes the key appear in `RewardRegistry.available()` and in `create()` error messages.
3. **Optionally restrict the action space** by setting `allowed_intervention_types` (class attribute or instance attribute, as `thyroid_gpnmb` does in its constructor). `BioLabEnv` will enforce it as a hard protocol gate with the `−2.0` violation signal.
4. **Ship a YAML file** at `configs/tasks/your_key.yaml` so the task is selectable through `load_config(task_name="your_key")` and the packaged defaults resolution.
5. **Ensure the module is imported** before first use — either re-export from `envs/tasks/__init__.py` (as all in-tree tasks do) or import explicitly in your training entry point, since registration is import-time side-effect only.

Because the `RewardBreakdown` contract fixes the component vocabulary, your task's reward decomposes automatically in `info["reward_breakdown"]` and composes with the existing budget and OOD plumbing — you never touch `BioLabEnv` internals. The deep implications of the shaping choices you make (caps, asymmetric tolerances, evidence gates) are analyzed further in [Anti-Reward-Hacking Mechanisms](17-anti-reward-hacking-mechanisms).

Sources: [base.py](src/cellgym/envs/tasks/base.py#L72-L90), [__init__.py](src/cellgym/envs/tasks/__init__.py#L7-L10), [biolab_env.py](src/cellgym/envs/biolab_env.py#L320-L393)

## Where to Go Next

The reward layer sits at the intersection of several subsystems covered elsewhere in this catalog. To understand where the `OODAssessment.reward_penalty` and `BudgetReceipt` inputs originate, see [OOD Guard & Uncertainty Estimation](8-ood-guard-and-uncertainty-estimation) and [Lab Budget & Viability Management](9-lab-budget-and-viability-management). For the POMDP mechanics surrounding this pipeline — observation construction, action spaces, and the transition engine — continue with [BioLabEnv POMDP Design](14-biolabenv-pomdp-design). The prospective validation methodology behind the `thyroid_gpnmb` task's cell-line behaviors is covered in [Thyroid GPNMB Benchmark](16-thyroid-gpnmb-benchmark), and the full YAML loading and override resolution in [Configuration System](22-configuration-system).

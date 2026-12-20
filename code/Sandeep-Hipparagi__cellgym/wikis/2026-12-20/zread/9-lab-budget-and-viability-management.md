

Every real drug-discovery campaign is bounded by two unforgiving clocks: money and biology. CellGym encodes both as first-class citizens of its RL environment — a **financial budget** that charges dollars for every intervention and assay, and a **viability threshold** that terminates the episode when the cell culture dies. This page explains how `LabBudgetManager` (the "Layer 5" of the Biological Fidelity Engine) enforces wet-lab realism, how viability evolves and gates episodes, and how both signals are wired into the reward function to keep agents from gaming the simulation.

![RL Virtual Lab — a B-CPAP episode where budget and viability govern every decision](https://github.com/Sandeep-Hipparagi/cellgym/blob/main/docs/assets/rl-virtual-lab-bcpap.png?raw=true)

Sources: [budget.py](src/cellgym/envs/budget.py#L1), [biolab_env.py](src/cellgym/envs/biolab_env.py#L1-L3)

## Position in the Fidelity Stack: Layer 5

The budget manager self-identifies as **Layer 5** of the biological fidelity stack — the financial, reagent, sequencing, and wall-clock constraint layer that sits on top of the state model, kinetics engine, noise injector, and OOD guard. Its job is narrow but decisive: convert every RL action into an itemized **cost receipt** (dollars and hours), and flag when either resource runs out. Without this layer, an optimal agent would trivially spam the most informative assay (full scRNA-seq, $1,500 per call) every step and dose aggressively without consequence — behaviors that would not survive contact with a real lab.

The design principle is that **constraints create the RL problem**. The budget is not decorative bookkeeping: it appears directly in the observation space, in the reward function, and in the episode termination logic, making resource allocation a learned skill rather than a free resource.

Sources: [budget.py](src/cellgym/envs/budget.py#L1), [sensitization.py](src/cellgym/envs/tasks/sensitization.py#L18-L25), [biolab_env.py](src/cellgym/envs/biolab_env.py#L145-L170)

## Architecture: The Budget–Viability Control Loop

Three modules cooperate every step: `BioLabEnv` orchestrates, `LabBudgetManager` prices and charges, and the transition engine consumes the charged time as biological duration. The sequence below traces one RL step end-to-end — notice that the **money is deducted before the biology runs**, and the incubation hours paid for become the simulation's `duration_hours`:

```mermaid
flowchart TB
    A["Action: intervention class<br/>+ target + dose + assay type"] --> B{"Task allows this<br/>intervention class?"}
    B -- "No: protocol violation" --> V["step_count += 1<br/>zero-cost receipt<br/>reward = -2.0"]
    B -- "Yes" --> C["LabBudgetManager.estimate_step_cost()<br/>→ intervention_cost, assay_cost,<br/>incubation_hours, assay_hours"]
    C --> D["LabBudgetManager.charge()<br/>remaining_budget -= total_cost<br/>elapsed_hours += total_hours"]
    D --> E["CellGemmaTransition.step()<br/>duration_hours = incubation + assay hours<br/>(72 h for CRISPR, 18–24 h otherwise)"]
    E --> F["AssayNoiseInjector.measure()<br/>→ noisy viability + expression readout"]
    F --> G["Task.compute_step_reward()<br/>cost_penalty · viability penalties · terminal bonus"]
    G --> H{"Termination gate"}
    H -- "viability < min_viability OR<br/>budget ≤ 0 OR task solved" --> T["terminated = True"]
    H -- "time exhausted OR<br/>step_count ≥ max_steps" --> X["truncated = True"]
    H -- "resources remain" --> O["Observation:<br/>remaining_budget, elapsed_time, viability"]
```

The module-level interaction is equally explicit: the environment owns the budget manager, forwards charged hours into the kinetics layer, and hands the resulting `BudgetReceipt` to the task for reward shaping:

```mermaid
classDiagram
    class BioLabEnv {
        -LabBudgetManager budget_manager
        -float min_viability
        +step(action)
        +reset()
    }
    class LabBudgetManager {
        +float remaining_budget_usd
        +float elapsed_hours
        +int step_count
        +estimate_step_cost() tuple
        +charge() BudgetReceipt
    }
    class BudgetReceipt {
        +float total_cost_usd
        +float total_hours
        +bool budget_exhausted
        +bool time_exhausted
    }
    class CellPopulationState {
        +float viability
        +float stress_load
        +float elapsed_hours
        +is_alive(min_viability) bool
    }
    class CellGemmaTransition {
        +step(..., duration_hours) TransitionResult
    }
    class BaseTask {
        +compute_step_reward(budget_receipt, min_viability)
        +is_success(state) bool
    }
    BioLabEnv *-- LabBudgetManager : owns and resets
    LabBudgetManager ..> BudgetReceipt : emits per step
    BioLabEnv ..> CellGemmaTransition : duration_hours from receipt
    BioLabEnv ..> BaseTask : receipt + min_viability
    CellGemmaTransition ..> CellPopulationState : viability/stress updates
    BaseTask ..> CellPopulationState : is_alive() gate
```

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L473-L486), [budget.py](src/cellgym/envs/budget.py#L92-L124), [state.py](src/cellgym/biology/state.py#L243-L245), [tasks/base.py](src/cellgym/envs/tasks/base.py#L49-L77)

## LabBudgetManager: Cost and Time Accounting

`LabBudgetManager` is a small, stateful class holding exactly three counters — `remaining_budget_usd`, `elapsed_hours`, and `step_count` — all reset to their configured origins by `reset()` at the start of every episode. Two normalized properties expose the same state as fractions in `[0, 1]`: `normalized_remaining_budget` (floored at 0) and `normalized_elapsed_time` (capped at 1), which are precisely the values injected into the agent's observation.

Sources: [budget.py](src/cellgym/envs/budget.py#L35-L56), [biolab_env.py](src/cellgym/envs/biolab_env.py#L210-L229)

### The Per-Step Pricing Model

`estimate_step_cost()` returns a four-tuple — intervention cost, assay cost, incubation hours, assay hours — computed from three rules. The intervention pricing encodes real wet-lab economics: vehicle control is nearly free, combinatorial CRISPR scales superlinearly with guide count (sgRNA library synthesis plus lentiviral packaging), and drug cost grows with dosage (more compound consumed per well):

| Cost component | Pricing rule | Rationale encoded |
|---|---|---|
| DMSO vehicle | Flat **$25.00** | Cheap washout / recovery action |
| CRISPR (n guides) | `base × (1 + 0.65 × (n_guides − 1))` | sgRNA synthesis + packaging scale combinatorially |
| Drug / cytokine / baseline | `base × (0.75 + 0.5 × dosage_normalized)` | Reagent consumption scales with dose |
| Assay | Lookup from `assay_costs_usd` | Sequencing depth dominates cost |

Sources: [budget.py](src/cellgym/envs/budget.py#L58-L77)

### Incubation Time as a Biophysical Cost

The third and fourth tuple elements are time costs, differentiated by intervention class — and these hours are not merely bookkeeping. They flow into `CellGemmaTransition.step()` as `duration_hours`, directly driving biological state evolution:

| Intervention class | Incubation hours |
|---|---|
| CRISPR | **72.0** |
| Small molecule / default | 24.0 |
| Patient tumor baseline | 24.0 |
| Cytokine | 18.0 |

The assay adds its own duration on top (2 h for viability-only up to 48 h for full scRNA-seq). This coupling means a time-cheap strategy is also a biologically conservative one: fewer elapsed hours means fewer passage increments and less cumulative stress accumulation.

> [!TIP]
> Budget is charged **before** the transition engine runs, and `incubation_hours + assay_hours` becomes the biological `duration_hours`. A single CRISPR step's 72 h incubation alone crosses the 36 h threshold that increments `passage_number` — so your spending choices literally accelerate cellular aging in the simulation.

Sources: [budget.py](src/cellgym/envs/budget.py#L79-L90), [biolab_env.py](src/cellgym/envs/biolab_env.py#L473-L486), [kinetics.py](src/cellgym/biology/kinetics.py#L144-L155)

### The BudgetReceipt Contract

`charge()` deducts the total cost, advances elapsed time, increments the step counter, and returns an immutable, itemized `BudgetReceipt`. Its two boolean flags are the canonical resource-exhaustion signals consumed by the environment:

| Field | Type | Meaning |
|---|---|---|
| `intervention_cost_usd` / `assay_cost_usd` | float | Itemized spend for audit |
| `total_cost_usd` / `total_hours` | float | Aggregate per-step consumption |
| `remaining_budget_usd` | float | Clamped at 0.0 after overspend |
| `elapsed_hours` | float | Cumulative wall-clock |
| `budget_exhausted` | bool | `remaining_budget_usd <= 0.0` |
| `time_exhausted` | bool | `elapsed_hours >= max_hours` |

Because the receipt is a frozen dataclass and is attached to every `info` dict under `"budget_receipt"`, downstream consumers (loggers, exporters, evaluation harnesses) can audit exactly what each decision cost — a deliberate anti-reward-hacking trail.

Sources: [budget.py](src/cellgym/envs/budget.py#L19-L32), [budget.py](src/cellgym/envs/budget.py#L92-L124), [biolab_env.py](src/cellgym/envs/biolab_env.py#L546-L565)

## Budget Profiles and Configuration Schema

All pricing constants live in the pydantic `BudgetConfig` schema, overridable through packaged YAML profiles under `src/cellgym/configs/budgets/`. The repository ships two contrasting profiles that define materially different RL problems:

| Parameter | `standard_lab` | `strict_discovery` |
|---|---|---|
| `initial_budget_usd` | **6000.0** | **2500.0** |
| `max_hours` | 336.0 (2 weeks) | 240.0 (10 days) |
| `max_steps` | 12 | 8 |
| `min_viability` | 0.05 | 0.05 |
| Small molecule cost | $100 | $110 |
| CRISPR cost | $420 | $450 |
| Viability-only assay | $20 / 2 h | $20 / 2 h |
| Full scRNA-seq assay | $1500 / 48 h | $1500 / 48 h |

The strategic tension is visible in the assay table alone: a **viability-only** readout costs $20 and 2 hours, while a **full scRNA-seq** panel costs $1,500 and 48 hours — a 75× price gap for information. An agent that sequences indiscriminately exhausts a `strict_discovery` budget after roughly two full-sequencing steps; an agent that never sequences beyond viability flies blind. The task configs reinforce this by penalizing "unnecessary high-cost sequencing every step" as an explicit design objective.

> [!TIP]
> The environment sources its death threshold from **`EnvironmentConfig.min_viability`**, not `BudgetConfig.min_viability` — even though both default to 0.05 and both budget YAMLs carry the field. If you override `min_viability` in a budget profile expecting stricter death checks, nothing changes; the environment wiring reads `config.environment.min_viability` exclusively.

Sources: [config.py](src/cellgym/config.py#L39-L69), [standard_lab.yaml](src/cellgym/configs/budgets/standard_lab.yaml#L1-L21), [strict_discovery.yaml](src/cellgym/configs/budgets/strict_discovery.yaml#L1-L21), [biolab_env.py](src/cellgym/envs/biolab_env.py#L82-L104), [sensitization.py](src/cellgym/envs/tasks/sensitization.py#L18-L25)

## Viability as a Managed State Variable

Viability lives on `CellPopulationState` as a scalar in `[0, 1]`, clipped at instantiation, and initialized to **0.98** with `stress_load = 0.10` for every fresh population spawned from a baseline profile. It is simultaneously a latent biological quantity (updated by the kinetics layer) and a partially observed one (the agent only ever sees `noisy_viability` from the assay injector).

The death criterion is a single clean comparison in `CellPopulationState.is_alive()`:

```python
def is_alive(self, min_viability: float = 0.05) -> bool:
    """Return True if population viability remains above the death threshold."""
    return self.viability >= min_viability
```

The kinetics layer governs *how* viability decays. `KineticsParams` exposes two dedicated biophysical weights — `apoptosis_viability_weight = 0.14` and `dose_toxicity_weight = 0.28` — alongside `stress_clearance_rate = 0.25` and `passage_senescence_drift = 0.03`, and every `TransitionResult` surfaces a `viability_delta` so the applied damage per step is auditable. Two dynamics make viability management strategically interesting: the Hill dose-response amplifies stress at supra-physiological doses (up to a 1.35× saturation boost), and repeated drug application incurs tolerance decay (`desensitization_decay = 0.22` per repeat), pushing agents toward escalating — and increasingly toxic — doses to achieve the same effect.

The cheapest lever for recovery is the DMSO vehicle: kinetics special-cases it as a **washout** with `effective_scale = 0.15`, producing partial reversion toward baseline expression and stress recovery — and at a flat $25, it is by design the cheapest action in the catalog.

Sources: [state.py](src/cellgym/biology/state.py#L147-L164), [state.py](src/cellgym/biology/state.py#L243-L245), [state.py](src/cellgym/biology/state.py#L274-L334), [kinetics.py](src/cellgym/biology/kinetics.py#L17-L27), [kinetics.py](src/cellgym/biology/kinetics.py#L30-L40), [kinetics.py](src/cellgym/biology/kinetics.py#L57-L73), [kinetics.py](src/cellgym/biology/kinetics.py#L170-L185), [biolab_env.py](src/cellgym/envs/biolab_env.py#L210-L229)

## Episode Termination Semantics: Dead Cultures, Empty Wallets, Solved Tasks

The step function converts resource state into Gymnasium's `terminated`/`truncated` pair with a precise asymmetry — **biological and financial failures end the episode as terminations, while mere time limits produce truncations**:

| Condition | Signal source | Gym flag | Semantic |
|---|---|---|---|
| Viability < `min_viability` | `next_state.is_alive()` | `terminated` | Culture died — intervention killed the population |
| `remaining_budget_usd <= 0` | `receipt.budget_exhausted` | `terminated` | Out of money — no further work is possible |
| Task success criteria met | `task.is_success()` | `terminated` | Scientific goal achieved |
| `elapsed_hours >= max_hours` | `receipt.time_exhausted` | `truncated` | Wall-clock limit — episode cut short, not failed |
| `step_count >= max_steps` | budget manager counter | `truncated` | Step limit — episode cut short, not failed |

This distinction matters for RL training: `truncated` episodes typically trigger bootstrapped value targets, while `terminated` episodes propagate true terminal returns — so a budget bankruptcy is correctly treated as a hard failure, not a timeout.

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L529-L538), [budget.py](src/cellgym/envs/budget.py#L19-L32)

### Two Zero-Cost Edge Paths

Not every step passes through the pricing model, and the two exceptions are carefully asymmetric:

- **Protocol violation** (disallowed intervention class): the step counter still increments — violations consume a slot — but **no money is charged**. The environment returns a zero-cost receipt, a stubbed OOD assessment flagged `disallowed_intervention_type`, and a fixed reward of −2.0, with `terminated=False` and truncation checked only against the step cap.
- **DECLARE_RESISTANT** (voluntary termination): a special intervention class that ends the episode immediately (`terminated=True`) with a zero-cost receipt and zero duration, letting the agent concede that the culture is resistant to the screening panel — the financially rational exit when no affordable intervention remains.

Both paths still route through `task.compute_step_reward()` with the zero receipt and `min_viability`, so reward decomposition stays uniform across all step types.

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L320-L393), [biolab_env.py](src/cellgym/envs/biolab_env.py#L396-L471), [biolab_env.py](src/cellgym/envs/biolab_env.py#L262)

## Coupling Budget and Viability into the Reward Signal

The budget receipt and viability threshold are formal parameters of the task reward interface — every task receives `budget_receipt`, `initial_budget_usd`, and `min_viability`, guaranteeing that no benchmark can ignore resource costs. The reference `SensitizationTask` implements the coupling as five distinct terms:

| Reward component | Formula (sensitization task) | What it teaches the agent |
|---|---|---|
| `cost_penalty` | `0.15 × (total_cost / initial_budget) × 5.0` | Expensive steps are proportionally taxed |
| Viability drop penalty | `toxicity_weight × 1.8 × max(0, prev_v − next_v)` | Killing cells to shift expression is punished |
| Low viability penalty | `toxicity_weight × 2.0 × max(0, 0.65 − viability)` |Operating near the death zone is risky |
| Death terminal bonus | **−4.0** if `not is_alive(min_viability)` | Extermination is the worst outcome |
| Success terminal bonus | **+2.0**, gated on `viability >= 0.50` | Success requires a *living*, sensitized culture |

Two design details deserve attention. First, the **success gate is viability-aware**: `is_success()` requires `state.viability >= 0.50` in addition to signature alignment — an agent cannot win by nuking the culture into the target expression profile, because a dead population has no therapeutic value. Second, the cost penalty is *proportional*, computed against `initial_budget_usd`, so the same $1,500 scRNA-seq call hurts four times more under `strict_discovery` ($2,500) than under `standard_lab` ($6,000) — the budget profile genuinely reshapes the optimal policy, not just the episode length.

Combined with the observation-level budget signals, this closes the loop: the agent sees normalized `remaining_budget` and `elapsed_time` every step, pays proportional taxes per step, and faces terminal penalties for bankruptcy or culture death — making "spend efficiently, keep the culture alive" a learned competency rather than an external constraint. This is also a core anti-reward-hacking mechanism: every shortcut (free sequencing, toxic dose escalation) has a priced, penalized counterweight. For the full reward decomposition pipeline, see [Reward Registry & Task Design](15-reward-registry-and-task-design) and [Anti-Reward-Hacking Mechanisms](17-anti-reward-hacking-mechanisms).

Sources: [tasks/base.py](src/cellgym/envs/tasks/base.py#L15-L28), [tasks/base.py](src/cellgym/envs/tasks/base.py#L49-L77), [sensitization.py](src/cellgym/envs/tasks/sensitization.py#L70-L77), [sensitization.py](src/cellgym/envs/tasks/sensitization.py#L98-L121), [sensitization.py](src/cellgym/envs/tasks/sensitization.py#L113-L121), [biolab_env.py](src/cellgym/envs/biolab_env.py#L517-L527)

## Observing the Wallet: Budget Signals in the Agent's View

The observation space makes resource state first-class sensory input. Every observation dict carries `remaining_budget` and `elapsed_time` as normalized scalars in `[0, 1]`, alongside the (noisy) `viability` readout and a `step_index` clamped to `max_steps`:

```python
"viability": np.array([assay_output.noisy_viability], dtype=np.float32),
"remaining_budget": np.array(
    [self.budget_manager.normalized_remaining_budget], dtype=np.float32
),
"elapsed_time": np.array(
    [self.budget_manager.normalized_elapsed_time], dtype=np.float32
),
...
"step_index": int(min(self.budget_manager.step_count, self.max_steps)),
```

Note the deliberate noise asymmetry: the agent observes *exact* budget and time (money is counted precisely at the bench) but only *noisy* viability (biology requires an assay to measure). This forces an interesting information economy — the agent always knows what it can afford, but must spend assays to know whether its culture is dying. Episode resets restore the full wallet via `budget_manager.reset()`, and the `info` dict additionally exposes raw units (`remaining_budget_usd`, `elapsed_hours`) plus the itemized `budget_receipt` for logging and evaluation. Environment-side details of this loop are covered in [BioLabEnv POMDP Design](14-biolabenv-pomdp-design).

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L210-L229), [biolab_env.py](src/cellgym/envs/biolab_env.py#L145-L170), [biolab_env.py](src/cellgym/envs/biolab_env.py#L231-L262), [budget.py](src/cellgym/envs/budget.py#L50-L56)

## Verifying the Behavior

The budget and viability contract is exercised by the environment test suite — `tests/test_env_and_tasks.py` covers episode stepping and task semantics, and `tests/test_thyroid_benchmark.py` validates the benchmark task that layers budget pressure on top. A practical reproduction: run a few steps with a full scRNA-seq assay on every step under `strict_discovery.yaml` and watch `receipt.budget_exhausted` flip the episode to `terminated` after roughly two expensive readouts — the fastest way to internalize why the $20 viability-only assay exists.

Sources: [strict_discovery.yaml](src/cellgym/configs/budgets/strict_discovery.yaml#L1-L21), [budget.py](src/cellgym/envs/budget.py#L108-L124)

## Where to Go Next

Budget and viability are the constraint skeleton of the environment; the surrounding pages complete the picture:

- Upstream in this section: [Cell Population State Model](5-cell-population-state-model) (the viability field's home), [Hill Kinetics & Transition Dynamics](6-hill-kinetics-and-transition-dynamics) (how viability actually decays), and [OOD Guard & Uncertainty Estimation](8-ood-guard-and-uncertainty-estimation) (the penalty channel referenced in the reward).
- Downstream: [BioLabEnv POMDP Design](14-biolabenv-pomdp-design) for the full observation/action contract, [Reward Registry & Task Design](15-reward-registry-and-task-design) for how other tasks price costs differently, and [Configuration System](22-configuration-system) for overriding budget profiles in your own experiments.
- For the benchmark that stresses this system hardest under a tight budget, see [Thyroid GPNMB Benchmark](16-thyroid-gpnmb-benchmark).

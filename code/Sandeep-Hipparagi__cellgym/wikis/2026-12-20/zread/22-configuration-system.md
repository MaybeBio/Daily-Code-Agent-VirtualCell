

CellGym's configuration system is the connective tissue that binds the inference backend, the biological simulation, the wet-lab budget, and the RL task into a single validated object: `CellGymConfig`. It combines a **Pydantic v2 schema layer** (typed defaults with range validation) with a **Hydra-inspired YAML composition layer** (composable presets in three independent groups: tasks, noise, budgets). This page covers both layers, the resolution algorithm behind `load_config()`, validation semantics, and the runtime override patterns used across the repository's examples and tests. For how the resulting config drives the environment, see [BioLabEnv POMDP Design](14-biolabenv-pomdp-design); for how backend fields translate to inference behavior, see [Backend Abstraction & Mock Backend](10-backend-abstraction-and-mock-backend).

## Two-Layer Architecture at a Glance

The system separates *what a valid configuration looks like* (Python schemas) from *which preset values to combine* (YAML files). The loader composes YAML fragments into kwargs, then delegates all type-checking, range-checking, and defaulting to Pydantic. This means a YAML file that omits fields entirely is still valid — the schema's defaults fill the gaps.

```mermaid
flowchart LR
    subgraph YAML["YAML Composition Layer · src/cellgym/configs/"]
        ROOT["config.yaml<br/>defaults + backend + environment"]
        TASKS["tasks/*.yaml<br/>sensitization · pathway_discovery · thyroid_gpnmb"]
        NOISE["noise/*.yaml<br/>scrna_realistic · low_noise"]
        BUDGETS["budgets/*.yaml<br/>standard_lab · strict_discovery"]
    end
    subgraph LOADER["load_config() · config.py"]
        RESOLVE["defaults resolution<br/>(arg → config.yaml → hard-coded fallback)"]
        MERGE["max_steps propagation<br/>task → env + budget"]
    end
    subgraph PYDANTIC["Pydantic Schema Layer · config.py"]
        BC["BackendConfig"]
        EC["EnvironmentConfig<br/>+ cross-field validator"]
        NC["NoiseConfig"]
        BUC["BudgetConfig"]
        TC["TaskConfig"]
        TOP["CellGymConfig<br/>(aggregate root)"]
    end
    ENV["BioLabEnv(config=cfg)"]

    ROOT --> RESOLVE
    TASKS --> RESOLVE
    NOISE --> RESOLVE
    BUDGETS --> RESOLVE
    RESOLVE --> MERGE
    MERGE --> BC & EC & NC & BUC & TC
    BC & EC & NC & BUC & TC --> TOP
    TOP --> ENV
```

Sources: [config.py](/src/cellgym/config.py#L118-L125), [config.yaml](/src/cellgym/configs/config.yaml#L1-L22), [__init__.py](/src/cellgym/__init__.py#L28)

## The Pydantic Schema Layer

Five bounded sub-configs aggregate under `CellGymConfig`. Every numeric field carries explicit `Field` constraints (`ge`, `le`, `gt`, `lt`), so a mistyped or out-of-range YAML value fails at load time — not deep inside a training run. `EnvironmentConfig` additionally enforces a **cross-field invariant**: the observed gene panel can never exceed the total gene count, checked via a `@field_validator` that reads sibling field `n_genes` from the validation context.

| Config class | YAML source | Responsibility | Notable constraints |
| :--- | :--- | :--- | :--- |
| `BackendConfig` | `config.yaml → backend` | CellGemma inference: type (`mock`/`huggingface`), sampling, quantization (`none`/`4bit`/`8bit`), uncertainty rollouts | `temperature ∈ [0, 2]`, `max_new_tokens ∈ [64, 32768]`, `n_rollouts_uncertainty ∈ [1, 16]` |
| `EnvironmentConfig` | `config.yaml → environment` | BioLabEnv dimensions: gene/cell counts, panel size, seed | `n_genes ∈ [256, 30000]`, `n_cells ∈ [4, 4096]`, `observed_panel_size ≤ n_genes` (cross-field) |
| `NoiseConfig` | `noise/*.yaml` | scRNA-seq technical noise: library size, NB dispersion, logistic dropout, batch effects | `nb_dispersion ∈ [0, 5]`, `dropout_midpoint ∈ [0, 16]` |
| `BudgetConfig` | `budgets/*.yaml` | Wet-lab constraints: USD budget, wall-clock hours, assay/intervention cost tables | `max_steps ∈ [1, 200]`, `min_viability ∈ [0, 1)` |
| `TaskConfig` | `tasks/*.yaml` | RL task: baseline profile, target signature, reward weights, penalties | `screen_mode ∈ {small_molecule, unrestricted}`, `max_steps ∈ [1, 200]` |

Note that `include_latent_state_in_info` exists in `EnvironmentConfig` but is *also* accepted as a `BioLabEnv` constructor kwarg — the examples pass it there rather than editing the config, keeping the debug flag a per-environment concern. The latent-state opt-in behavior itself is covered in [Cell Population State Model](5-cell-population-state-model).

Sources: [config.py](/src/cellgym/config.py#L14-L115), [config.py](/src/cellgym/config.py#L118-L125), [mock_quickstart.py](/examples/mock_quickstart.py#L17-L18)

## Packaged Preset Library

The bundled YAML tree is intentionally small and orthogonal: three tasks, two noise profiles, two budget regimes. Tasks pair naturally with budgets — `pathway_discovery` is designed to run under `strict_discovery`, while `sensitization` assumes `standard_lab` — a convention the PPO training harness encodes directly.

```text
src/cellgym/configs/
├── config.yaml                  # defaults list + backend + environment sections
├── tasks/
│   ├── sensitization.yaml       # melanoma BRAF-resistant, GPNMB target, 12 steps
│   ├── pathway_discovery.yaml   # NSCLC EGFR-TKI-resistant, CRISPR combinatorial, 8 steps
│   └── thyroid_gpnmb.yaml       # B-CPAP line, small-molecule screen, 8 steps
├── noise/
│   ├── scrna_realistic.yaml     # 10k library, CV 0.35, batch effects ON
│   └── low_noise.yaml           # 20k library, CV 0.10, batch effects OFF
└── budgets/
    ├── standard_lab.yaml        # $6,000 / 336 h / 12 steps
    └── strict_discovery.yaml    # $2,500 / 240 h / 8 steps
```

| Group | Preset | Distinguishing values | Intended use |
| :--- | :--- | :--- | :--- |
| task | `sensitization` | 5-gene signature (GPNMB 9.5, HLA-A 8.8…), `toxicity_weight: 1.2` | Multi-step immunotherapy sensitization; default task |
| task | `pathway_discovery` | 7-gene signature incl. TP53/CDKN2A, CRISPR penalties active | Combinatorial CRISPR interventions |
| task | `thyroid_gpnmb` | `baseline_profile: B-CPAP`, `target_killing_threshold: 0.60` | Prospective thyroid carcinoma benchmark |
| noise | `scrna_realistic` | `nb_dispersion: 0.18`, `enable_batch_effects: true` | Publication-grade biological fidelity |
| noise | `low_noise` | `batch_effect_std: 0.02`, `enable_batch_effects: false` | Debugging and unit experiments (ablation) |
| budget | `standard_lab` | `$6,000`, `max_steps: 12`, crispr $420 | Default academic lab regime |
| budget | `strict_discovery` | `$2,500`, `max_steps: 8`, crispr $450 | Resource-constrained discovery runs |

Sources: [config.yaml](/src/cellgym/configs/config.yaml#L1-L22), [sensitization.yaml](/src/cellgym/configs/tasks/sensitization.yaml#L1-L14), [pathway_discovery.yaml](/src/cellgym/configs/tasks/pathway_discovery.yaml#L1-L17), [thyroid_gpnmb.yaml](/src/cellgym/configs/tasks/thyroid_gpnmb.yaml#L1-L15), [scrna_realistic.yaml](/src/cellgym/configs/noise/scrna_realistic.yaml#L1-L9), [low_noise.yaml](/src/cellgym/configs/noise/low_noise.yaml#L1-L9), [standard_lab.yaml](/src/cellgym/configs/budgets/standard_lab.yaml#L1-L21), [strict_discovery.yaml](/src/cellgym/configs/budgets/strict_discovery.yaml#L1-L21)

## The `load_config()` Resolution Algorithm

`load_config` is the single public entry point (re-exported from the package root), with one positional argument and three keyword-only overrides. Resolution for each group follows a **three-tier precedence**: explicit argument → `defaults` list in `config.yaml` → hard-coded fallback constant. The defaults list uses a Hydra-style list-of-mappings format (`- tasks: sensitization`), flattened into a plain dict by the loader.

```mermaid
flowchart TD
    START["load_config(config_path=None, *, task_name, noise_name, budget_name)"]
    START --> PATH{"config_path given?"}
    PATH -- "yes" --> CUSTOM["Load custom YAML<br/>base_node = its parent dir"]
    PATH -- "no" --> PKG["_resolve_configs_root()<br/>importlib.resources → cellgym/configs"]
    CUSTOM --> DEFAULTS["Parse defaults list:<br/>tasks / noise / budgets"]
    PKG --> DEFAULTS
    DEFAULTS --> GROUP["For each group (task, noise, budget):"]
    GROUP --> P1{"Override arg passed?"}
    P1 -- yes --> P2{"Group file exists?"}
    P2 -- yes --> LOAD["Load YAML mapping"]
    P2 -- no --> ERR["❌ FileNotFoundError<br/>(strict: explicit request must exist)"]
    P1 -- no --> P3{"Named in config.yaml defaults?"}
    P3 -- yes --> P4{"File exists?"}
    P4 -- yes --> LOAD
    P4 -- no --> EMPTY["∅ empty dict<br/>(silent: schema defaults apply)"]
    P3 -- no --> EMPTY
    LOAD --> MS{"task YAML has max_steps?"}
    EMPTY --> MS
    MS -- yes --> PROP["Overwrite environment.max_steps<br/>and budgets.max_steps"]
    MS -- no --> BUILD
    PROP --> BUILD["CellGymConfig(backend=…, environment=…,<br/>noise=…, budgets=…, task=…)"]
    BUILD --> VALID["Pydantic validation<br/>(ranges + cross-field checks)"]
```

Two behaviors in this flowchart deserve emphasis. First, the loader resolves the packaged directory through `importlib.resources` **Traversable** objects rather than raw paths, so it works identically whether cellgym is installed from a wheel, an editable install, or a zip — custom `config_path` values fall back to ordinary `Path` handling. Second, error behavior is deliberately **asymmetric**: an explicitly requested name that is missing raises `FileNotFoundError` immediately, while a missing *default* degrades silently to schema defaults.

> [!TIP]
> Watch the `max_steps` propagation rule: if the task YAML defines `max_steps`, the loader copies it into **both** `environment.max_steps` and `budgets.max_steps`, overriding whatever `config.yaml` declared (e.g., `thyroid_gpnmb`'s 8 beats the root default of 12). The task file is the single source of truth for episode length — setting `max_steps` in your root `environment:` block has no effect when the task preset also declares it.

Sources: [config.py](/src/cellgym/config.py#L128-L153), [config.py](/src/cellgym/config.py#L156-L220), [__init__.py](/src/cellgym/__init__.py#L61), [test_env_and_tasks.py](/tests/test_env_and_tasks.py#L93-L106)

## Runtime Override Patterns

Because Pydantic v2 models are mutable by default, CellGym supports a post-load mutation workflow that the repository uses consistently: load the nearest matching preset, then surgically patch individual fields before constructing `BioLabEnv`. This avoids duplicating full YAML files for one-off experiments. The three canonical patterns observed in the codebase:

| Pattern | Example | When to use |
| :--- | :--- | :--- |
| **Keyword preset selection** | `load_config(task_name="sensitization", noise_name="scrna_realistic")` | Standard runs choosing from packaged presets |
| **Coherent preset pairing** | `load_config(task_name="pathway_discovery", budget_name="strict_discovery")` | Matching task difficulty to its designed budget regime |
| **Post-load field mutation** | `cfg.task.baseline_profile = cohort; cfg.environment.n_genes = 256` | Parameter sweeps, CPU-sized test reductions, cohort iteration |

The thyroid benchmark demonstrates the sweep pattern most clearly: a single `load_config(task_name="thyroid_gpnmb")` call is reused per cohort, with only `cfg.task.baseline_profile` patched between B-CPAP, IHH-4, TPC-1, and the blinded control — five environment constructions from one preset. The test suite exercises the shrink pattern for speed: `n_genes` reduced to 256 and `n_cells` to 16 so the Gymnasium `check_env` compliance test runs in seconds.

```python
# Pattern 1+2 (mock_quickstart.py / train_and_eval_ppo.py)
config = load_config(task_name=args.task, budget_name=budget_name)
env = BioLabEnv(config=config)

# Pattern 3 (benchmark_thyroid_gpnmb.py)
cfg = load_config(task_name="thyroid_gpnmb")
cfg.task.baseline_profile = cohort          # mutate before env construction
env = BioLabEnv(config=cfg)
```

Sources: [mock_quickstart.py](/examples/mock_quickstart.py#L17-L18), [train_and_eval_ppo.py](/examples/train_and_eval_ppo.py#L18-L20), [benchmark_thyroid_gpnmb.py](/examples/benchmark_thyroid_gpnmb.py#L83-L85), [test_env_and_tasks.py](/tests/test_env_and_tasks.py#L13-L16)

## Error & Fallback Semantics

The strictness contract is fully pinned by tests. When you pass an explicit name, the loader demands the file exists at `{base}/<group>/<name>.yaml`; when you pass nothing, missing defaults are absorbed by schema defaults. This distinction matters operationally: a typo in an explicit override fails loudly at startup, but a deleted preset directory can silently change experimental conditions for callers relying on defaults.

| Scenario | Behavior | Verified by |
| :--- | :--- | :--- |
| `task_name="nonexistent_task"` | `FileNotFoundError` naming the missing task and expected path | `pytest.raises(..., match="Task config 'nonexistent_task'")` |
| `noise_name="nonexistent_noise"` | `FileNotFoundError` naming the missing noise profile | `pytest.raises(..., match="Noise config ...")` |
| `budget_name="nonexistent_budget"` | `FileNotFoundError` naming the missing budget | `pytest.raises(..., match="Budget config ...")` |
| `config_path="nonexistent_dir/config.yaml"` | `FileNotFoundError` from path existence check | `pytest.raises(..., match="Config file not found")` |
| No override, default file missing | Empty dict → Pydantic defaults (silent degradation) | Loader control flow, [config.py](/src/cellgym/config.py#L185-L207) |
| YAML root is not a mapping (e.g., a list) | `ValueError` identifying the file and offending type | `load_yaml` / `_load_yaml_node` type guard |
| `observed_panel_size > n_genes` | `pydantic.ValidationError` at construction | Cross-field validator in `EnvironmentConfig` |

> [!TIP]
> When authoring custom configs, place overrides in a directory containing the same `tasks/`, `noise/`, `budgets/` subfolder structure and pass the root `config.yaml` via `config_path` — the loader uses that file's parent as `base_node` for all group lookups. This gives you the full composition system against your own preset library, while `defaults` entries can even point at preset names you define locally.

Sources: [test_env_and_tasks.py](/tests/test_env_and_tasks.py#L93-L106), [config.py](/src/cellgym/config.py#L128-L143), [config.py](/src/cellgym/config.py#L109-L115)

## Where to Go Next

The configuration system is best understood by seeing its output consumed. Follow the resolution pipeline into the environment with [BioLabEnv POMDP Design](14-biolabenv-pomdp-design), examine how `TaskConfig` reward weights shape learning signals in [Reward Registry & Task Design](15-reward-registry-and-task-design), or see `BudgetConfig` cost tables enforce economic realism in [Lab Budget & Viability Management](9-lab-budget-and-viability-management). For the backend half of `config.yaml`, continue to [Backend Abstraction & Mock Backend](10-backend-abstraction-and-mock-backend) and [CellGemma Interface Compliance](11-cellgemma-interface-compliance).
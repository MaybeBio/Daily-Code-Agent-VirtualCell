

nanomirrors supports three independently implemented model families — scGPT, Geneformer, and State — each consisting of configurations, input encoders, base models, task-specific models, trainer configs, and trainers. Hand-wiring every combination would scatter `if model == "scGPT"` branches across the codebase. Instead, a single declarative registry maps checkpoint names to model families and lets a one-function resolution engine dynamically import and return the correct class at call time. This page explains the registry's data model, the mechanics of `resolve_class`, how the `Auto*` facades consume it, and the design trade-offs of this approach versus alternatives. Deeper treatment of the facades themselves lives in [Auto Facades: Model, Encoder, Trainer](8-auto-facades-model-encoder-trainer).

Sources: [registry.py](/src/nanomirrors/auto/registry.py#L1-L30), [\_\_init\_\_.py](/src/nanomirrors/auto/__init__.py#L1-L15)

## Why a Registry: Two Consumption Patterns Compared

The repository deliberately ships both architectural styles, and contrasting them clarifies what the registry buys you. The script [tasks/scgpt_prp.py](/src/nanomirrors/tasks/scgpt_prp.py#L14-L16) uses **direct imports** — it hard-codes `scGPTForPerturbationResponsePrediction`, `scGPTConfig`, and `scGPTTrainerForPerturbationResponsePrediction` at the top of the file, making it a per-family entry point that cannot be reused for other models without forking. The generic entry point [tasks/perturbation_response_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L148-L156) instead delegates to `AutoTrainerForPerturbationResponsePrediction` and sources its CLI `--model` choices from `list_models()`, so one script serves all four checkpoints. The user-facing example collapses to a four-line workflow as a result.

| Aspect | Direct import (`scgpt_prp.py`) | Registry-driven (`perturbation_response_prediction.py`) |
|---|---|---|
| Imports needed | One per class, per family | One facade import |
| Adding a model family | New script or `if` branches | Registry table entries only |
| CLI model choices | Hard-coded list | `list_models()` — always in sync |
| Risk of family drift | High (duplicate pipelines) | Low (single funnel) |

Sources: [scgpt\_prp.py](/src/nanomirrors/tasks/scgpt_prp.py#L14-L16), [scgpt\_prp.py](/src/nanomirrors/tasks/scgpt_prp.py#L109-L119), [perturbation\_response\_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L16-L18), [perturbation\_response\_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L148-L156), [example\_perturbation\_response\_prediction.py](/example_perturbation_response_prediction.py#L3-L16)

## The Registry Data Model

The registry lives entirely in `src/nanomirrors/auto/registry.py` as frozen, declarative data. Its foundational primitive is `ModelFamily`, a frozen dataclass with four string fields — `module`, `config_class`, `input_encoder_class`, `model_class` — describing where a family's code lives and the names of its task-agnostic classes. Three tables build on it: `_FAMILIES` maps a family name to its `ModelFamily` record; `_CHECKPOINTS` maps public checkpoint identifiers (`"scGPT_human"`, `"Geneformer-V2-104M"`, `"Geneformer-V1-10M"`, `"State"`) to family names; and four task-specific tables (`_TASK_MODELS`, `_TASK_INPUT_ENCODERS`, `_TASK_TRAINER_CONFIGS`, `_TASK_TRAINERS`) map task names to per-family class names for task heads. Note the two-level indirection: users always speak in checkpoint names, and the registry translates checkpoint → family → component class name.

| Table | Key structure | Purpose |
|---|---|---|
| `_FAMILIES` | family name → `ModelFamily` | Canonical per-family class names for base components |
| `_CHECKPOINTS` | checkpoint name → family name | Public API vocabulary; the only table users touch |
| `_TASK_MODELS` | task → family → class name | Task head classes, e.g. `*ForPerturbationResponsePrediction` |
| `_TASK_INPUT_ENCODERS` | task → family → class name | Task-specific encoders, e.g. `*InputEncoderForPerturbation` |
| `_TASK_TRAINER_CONFIGS` / `_TASK_TRAINERS` | task → family → class name | Training-time components (require a task) |

Sources: [registry.py](/src/nanomirrors/auto/registry.py#L10-L30), [registry.py](/src/nanomirrors/auto/registry.py#L36-L70)

## The Resolution Engine: `resolve_class`

Every facade funnels through one function: `resolve_class(model_name, component, *, task_name=None)`. The resolution proceeds in three phases. **Phase 1 — lookup**: the checkpoint name is translated to a family record via `_CHECKPOINTS` and `_FAMILIES`; unknown names fail fast with a `ValueError` that lists available checkpoints. **Phase 2 — class-name selection**: a `component` switch (`config`, `input_encoder`, `model`, `trainer_config`, `trainer`) determines both the target module and the class name — base components come straight from the `ModelFamily` record, while task-specific components are looked up in the task tables with structured errors when a task or a family's task capability is missing. **Phase 3 — dynamic import**: the module path is assembled by convention and imported lazily, then the class object is retrieved with `getattr`.

```mermaid
flowchart TD
    A["Checkpoint name<br/>e.g. 'scGPT_human'"] --> B{"_CHECKPOINTS<br/>checkpoint to family"}
    B -->|"unknown name"| ERR1["ValueError:<br/>lists available checkpoints"]
    B --> C["ModelFamily record in _FAMILIES"]
    C --> D{"component switch"}
    D -->|"config"| E1["configuration_{module}<br/>family.config_class"]
    D -->|"input_encoder"| E2["input_encoding_{module}<br/>base name or _TASK_INPUT_ENCODERS"]
    D -->|"model"| E3["modeling_{module}<br/>base name or _TASK_MODELS"]
    D -->|"trainer_config / trainer"| E4["training_{module}<br/>task name required<br/>_TASK_TRAINER_*"]
    E1 --> F["import_module(..models.{family}.{module})"]
    E2 --> F
    E3 --> F
    E4 --> F
    F --> G["getattr(module, class_name)"]
    G --> H["Resolved class object"]
```

The **module naming convention** is the registry's quiet workhorse: `resolve_class` never stores module paths — it *derives* them by prefixing the family's `module` field (`"scgpt"`, `"geneformer"`, `"state"`) with `configuration_`, `input_encoding_`, `modeling_`, or `training_`. This contract is enforced physically by the directory layout under `models/`, where each family folder contains exactly those four files. The import itself is deliberately lazy: `import_module(f"..models.{family.module}.{module_name}", package=__package__)` executes only when a facade is actually invoked, so `import nanomirrors` never pays the cost of loading any model implementation.

> [!TIP]
> The error messages that report "Supported checkpoints" are *computed*, not hard-coded: on a capability miss, `resolve_class` reverse-maps `_CHECKPOINTS` through the task table to list every checkpoint that *would* have worked. This keeps diagnostics automatically correct as tables evolve — extend the pattern when you add families rather than writing static messages.

Sources: [registry.py](/src/nanomirrors/auto/registry.py#L72-L124), [registry.py](/src/nanomirrors/auto/registry.py#L125-L171), [models/scgpt](/src/nanomirrors/models/scgpt), [models/geneformer](/src/nanomirrors/models/geneformer), [models/state](/src/nanomirrors/models/state)

## Facade Layer: Thin Consumers Over One Funnel

The seven `Auto*` entry points exposed by `nanomirrors.auto` contain essentially no logic of their own — each is a classmethod wrapper that calls `resolve_class` with the right `component` (and, for task-specific facades, a fixed `task_name`), then forwards the call to the resolved class's constructor or `from_pretrained`, passing `**kwargs` through untouched. `AutoModel` and `AutoConfig` resolve task-agnostically; `AutoModelForPerturbationResponsePrediction`, `AutoInputEncoderForPerturbationResponsePrediction`, and the trainer facades pin `task_name="perturbation_response_prediction"`. Because all concrete knowledge lives in the registry tables, the facades are structurally identical — which is exactly why adding a new family requires no facade changes. The full behavioral contract of each facade is covered in [Auto Facades: Model, Encoder, Trainer](8-auto-facades-model-encoder-trainer).

```mermaid
flowchart LR
    subgraph FacadeLayer["Facade layer (auto/)"]
        AC["AutoConfig"]
        AIE["AutoInputEncoder"]
        AIET["AutoInputEncoderForPRP"]
        AM["AutoModel"]
        AMT["AutoModelForPRP"]
        ATC["AutoTrainerConfig"]
        ATP["AutoTrainerForPRP"]
    end
    subgraph Core["Resolution core (registry.py)"]
        R["resolve_class"]
        T["Static tables<br/>_FAMILIES / _CHECKPOINTS / _TASK_*"]
    end
    subgraph ModelLayer["Model layer (models/)"]
        SC["scgpt/"]
        GF["geneformer/"]
        ST["state/"]
    end
    T --> R
    AC --> R
    AIE --> R
    AIET --> R
    AM --> R
    AMT --> R
    ATC --> R
    ATP --> R
    R -. "lazy import_module + getattr" .-> SC
    R -.-> GF
    R -.-> ST
```

| Facade | Resolves component | Task behavior |
|---|---|---|
| `AutoConfig` | `config` | Task-agnostic |
| `AutoInputEncoder` | `input_encoder` | Task-agnostic unless `task_name` would apply |
| `AutoInputEncoderForPerturbationResponsePrediction` | `input_encoder` | Task-pinned |
| `AutoModel` | `model` | Task-agnostic |
| `AutoModelForPerturbationResponsePrediction` | `model` | Task-pinned |
| `AutoTrainerConfig` | `trainer_config` | Task required (defaults to PRP) |
| `AutoTrainerForPerturbationResponsePrediction` | `trainer_config` + `model` + `trainer` | Task-pinned composite |

Sources: [configuration\_auto.py](/src/nanomirrors/auto/configuration_auto.py#L1-L9), [input\_encoding\_auto.py](/src/nanomirrors/auto/input_encoding_auto.py#L1-L18), [modeling\_auto.py](/src/nanomirrors/auto/modeling_auto.py#L1-L22), [\_\_init\_\_.py](/src/nanomirrors/auto/__init__.py#L1-L15)

## The Composite Factory: Wiring Three Resolutions Into One Trainer

`AutoTrainerForPerturbationResponsePrediction.from_model` is the highest-level expression of the registry: a single call that performs three resolutions and assembles a ready-to-train object graph. It resolves the trainer config class and instantiates it with `trainer_config_params`; resolves the task-specific model class and calls its `from_pretrained` with `n_genes` and `model_config_params` (note this is the *task head's* signature, e.g. `scGPTForPerturbationResponsePrediction.from_pretrained(n_genes, model_name)` — distinct from the base model's `from_pretrained(model_type)`); and finally resolves the trainer class, injecting the freshly built model, config, device, logger, and save directory. The generic task script and the quick-start example both rely on this composite, which is why they need no per-family code at all. How the resolved model loads its weights from the Hub is detailed in [Checkpoint Loading from Hugging Face Hub](9-checkpoint-loading-from-hugging-face-hub), and the trainer it produces is examined in [Trainer Loop Design: AMP and Early Stopping](18-trainer-loop-design-amp-and-early-stopping).

```mermaid
sequenceDiagram
    participant U as User / Task script
    participant AT as AutoTrainerForPRP
    participant R as resolve_class
    participant TC as Trainer Config class
    participant M as Task Model class
    participant T as Trainer class
    U->>AT: from_model(model_name, n_genes, ...)
    AT->>R: resolve_class(name, "trainer_config", task=PRP)
    R-->>AT: TrainerConfig class
    AT->>TC: instantiate(**trainer_config_params)
    TC-->>AT: trainer_config
    AT->>R: resolve_class(name, "model", task=PRP)
    R-->>AT: Task Model class
    AT->>M: from_pretrained(n_genes, model_name, **model_config_params)
    M-->>AT: model (moved to device)
    AT->>R: resolve_class(name, "trainer", task=PRP)
    R-->>AT: Trainer class
    AT->>T: Trainer(model, config, device, logger, save_dir)
    T-->>AT: wired trainer
    AT-->>U: trainer (train / test / load_checkpoint)
```

Sources: [training\_auto.py](/src/nanomirrors/auto/training_auto.py#L7-L51), [modeling\_scgpt.py](/src/nanomirrors/models/scgpt/modeling_scgpt.py#L276-L287), [perturbation\_response\_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L148-L156)

## Component Capability Matrix

A subtle but consequential property of the task tables is that **capabilities are per-family opt-in**. The perturbation-response-prediction task defines models, trainer configs, and trainers for all three families, but its input-encoder table lists only scGPT and Geneformer — `State` is absent. Consequently, `resolve_class("State", "input_encoder", task_name="perturbation_response_prediction")` raises a `ValueError` listing the supported checkpoints, while the base (task-agnostic) `StateInputEncoder` resolves fine. This asymmetry is the mechanism by which the registry encodes "which checkpoint works for which task" — a question otherwise requiring documentation prose.

| Component | scgpt | geneformer | state |
|---|:---:|:---:|:---:|
| `config` | ✓ | ✓ | ✓ |
| base `model` | ✓ | ✓ | ✓ |
| base `input_encoder` | ✓ | ✓ | ✓ |
| PRP `model` | ✓ | ✓ | ✓ |
| PRP `input_encoder` | ✓ | ✓ | — |
| PRP `trainer_config` | ✓ | ✓ | ✓ |
| PRP `trainer` | ✓ | ✓ | ✓ |

Sources: [registry.py](/src/nanomirrors/auto/registry.py#L36-L70), [registry.py](/src/nanomirrors/auto/registry.py#L93-L108)

## Design Trade-offs: Static Tables vs Decorator Registration

nanomirrors chose plain declarative dictionaries over the alternatives common in the ecosystem — HuggingFace-style lazy module mappings with `__init_subclass__` self-registration, or metaclass registries. The trade is explicit: registrations are centralized and greppable (one file answers "what exists"), imports stay lazy by construction, and the checkpoint→family vocabulary is a single source of truth. The cost is that adding a family requires editing a central table rather than dropping in a self-registering file, and there is no plugin discovery for out-of-tree models. Given nanomirrors's scope — a curated set of reimplemented foundation models with verifiable equivalence — central curation is the right default, and [Extending with New Models](21-extending-with-new-models) walks through exactly which tables to touch.

| Criterion | Static tables (nanomirrors) | Decorator / `__init_subclass__` registration | Entry-point plugins |
|---|---|---|---|
| Registration location | Central, one file | Distributed at each class definition | External package metadata |
| Import cost before first use | None (lazy at resolve time) | Must import modules to trigger registration | None until load |
| Discoverability for readers | High — all mappings visible at once | Requires runtime inspection | Requires installed packages |
| Third-party extensibility | None (in-tree edits) | Good | Excellent |
| Failure mode | Explicit `ValueError` with computed suggestions | Silent if import order is wrong | Silent if plugin missing |

Sources: [registry.py](/src/nanomirrors/auto/registry.py#L18-L30), [modeling\_auto.py](/src/nanomirrors/auto/modeling_auto.py#L21-L22)

## Next Steps

With the resolution mechanics established, the natural reading order continues through the Unified API Layer: [Auto Facades: Model, Encoder, Trainer](8-auto-facades-model-encoder-trainer) details each facade's behavioral contract, and [Checkpoint Loading from Hugging Face Hub](9-checkpoint-loading-from-hugging-face-hub) follows the chain one hop further — what happens *after* a class is resolved and its `from_pretrained` runs. To see how the generic task script drives the registry end-to-end, revisit [Perturbation Response Prediction Workflow](4-perturbation-response-prediction-workflow); to add your own family to the tables, proceed to [Extending with New Models](21-extending-with-new-models).
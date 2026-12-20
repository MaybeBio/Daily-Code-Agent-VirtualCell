

This page explains the **`nanomirrors.auto` package** — the unified API layer that lets you load configs, models, input encoders, and trainers for any supported model family with nothing more than a checkpoint string such as `"scGPT_human"` or `"State"`. We cover the facade design, the registry-driven resolution mechanism behind every `from_pretrained` call, the composition logic of the trainer facade, and the exact contract each facade exposes. The implementations themselves are deliberately thin; the interesting engineering lives in how six small classes map onto three heterogeneous model families without any per-model branching in user code.

Sources: [__init__.py](src/nanomirrors/auto/__init__.py#L1-L15), [registry.py](src/nanomirrors/auto/registry.py#L1-L30)

## Why a Facade Layer Exists

Start from the structural facts. The `nanomirrors.models` package contains three families — `scgpt`, `geneformer`, `state` — and each one follows an identical four-file layout: `configuration_{family}.py`, `input_encoding_{family}.py`, `modeling_{family}.py`, and `training_{family}.py`. This uniform layout is the load-bearing design decision: it means "give me the model class for family X" can always be answered mechanically, by string composition, rather than by hand-written per-family dispatch code. The facade layer converts that structural uniformity into a *behavioral* uniformity: you swap scGPT for Geneformer by changing one string, never by changing imports.

The package exports exactly seven symbols: `AutoConfig`, `AutoModel`, `AutoModelForPerturbationResponsePrediction`, `AutoInputEncoder`, `AutoInputEncoderForPerturbationResponsePrediction`, `AutoTrainerForPerturbationResponsePrediction`, and the helper `list_models`. The naming deliberately mirrors the Hugging Face `Auto*` convention — task-suffixed facades (`...ForPerturbationResponsePrediction`) resolve task-specialized classes, while bare facades resolve generic ones.

```mermaid
graph TD
    U["User code — one string, e.g. 'scGPT_human'"]

    subgraph AUTO["nanomirrors.auto — Unified API Layer"]
        direction LR
        FM["AutoModel<br/>AutoModelForPerturbationResponsePrediction"]
        FE["AutoInputEncoder<br/>AutoInputEncoderForPerturbationResponsePrediction"]
        FC["AutoConfig"]
        FT["AutoTrainerForPerturbationResponsePrediction<br/>(composition facade)"]
    end

    RC["resolve_class() in registry.py<br/>checkpoint → family → class"]

    subgraph MODELS["nanomirrors.models — per-family modules"]
        direction LR
        SG["scgpt/"]
        GF["geneformer/"]
        ST["state/"]
    end

    HF[("Hugging Face Hub<br/>weights · vocab")]

    U --> FM & FE & FC & FT
    FM & FE & FC & FT --> RC
    RC --> SG & GF & ST
    SG & GF & ST --> HF
```

Sources: [registry.py](src/nanomirrors/auto/registry.py#L12-L30), [\_\_init\_\_.py](src/nanomirrors/auto/__init__.py#L1-L15), [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L1-L9)

## The Facade Inventory

Every facade is **stateless**: classes expose only `classmethod` entry points, carry no `__init__`, and hold no mutable state. They exist purely to (1) resolve a class through the registry and (2) delegate construction to that class. This keeps the API surface predictable — you never instantiate a facade, you call one static method on it.

| Facade | Entry method | Component resolved | Task scope | Typical product |
|---|---|---|---|---|
| `AutoConfig` | `from_pretrained` | `config` | task-agnostic | family config dataclass |
| `AutoModel` | `from_pretrained` | `model` | task-agnostic | pretrained base model |
| `AutoModelForPerturbationResponsePrediction` | `from_pretrained` | `model` | PRP | backbone + prediction head |
| `AutoInputEncoder` | `from_pretrained` | `input_encoder` | task-agnostic | generic batch encoder |
| `AutoInputEncoderForPerturbationResponsePrediction` | `from_pretrained` | `input_encoder` | PRP | perturbation-aware encoder |
| `AutoTrainerForPerturbationResponsePrediction` | `from_model` | `trainer_config` + `model` + `trainer` | PRP | fully assembled trainer |
| `list_models()` | direct call | — | filter arg (currently unused) | list of checkpoint IDs |

Note the two method-name conventions: component facades use `from_pretrained` (consistent with checkpoint-backed construction), while the trainer facade uses `from_model` because it *assembles* several components rather than loading one artifact. Also note that `list_models(task_name)` accepts a task filter parameter but currently returns the full checkpoint list regardless of its value — a fact worth knowing when programmatically enumerating models.

Sources: [\_\_init\_\_.py](src/nanomirrors/auto/__init__.py#L1-L15), [modeling_auto.py](src/nanomirrors/auto/modeling_auto.py#L5-L22), [input_encoding_auto.py](src/nanomirrors/auto/input_encoding_auto.py#L4-L16), [training_auto.py](src/nanomirrors/auto/training_auto.py#L7-L12)

## Resolution Pipeline: What Happens Behind `from_pretrained`

All facades funnel through a single function: `resolve_class(model_name, component, task_name=None)` in `registry.py`. The pipeline has four stages, each verifiable in the source:

1. **Checkpoint → family.** The input string must be a key in `_CHECKPOINTS` (`"scGPT_human" → "scgpt"`, `"Geneformer-V2-104M"` and `"Geneformer-V1-10M" → "geneformer"`, `"State" → "state"`). Multiple checkpoints may share a family — two Geneformer generations map to one implementation module.
2. **Family → component name.** A frozen `ModelFamily` dataclass records the module name and the default config/encoder/model class names for the family. For trainer components, there is no taskless default: passing no `task_name` raises immediately, because a trainer is meaningless without a task.
3. **Task refinement.** When a `task_name` is provided, the family key is looked up in the task-specific registries (`_TASK_MODELS`, `_TASK_INPUT_ENCODERS`, `_TASK_TRAINER_CONFIGS`, `_TASK_TRAINERS`). A family absent from the registry for that task produces an error that enumerates which checkpoints *are* supported.
4. **Lazy import + attribute fetch.** The module path is composed from the family's naming convention — `..models.{family.module}.{module_name}` — imported on demand, and the class is fetched with `getattr`.

```mermaid
sequenceDiagram
    autonumber
    participant U as User
    participant AM as AutoModel
    participant RC as resolve_class
    participant SM as scGPTModel
    participant HF as Hugging Face Hub

    U->>AM: AutoModel.from_pretrained("scGPT_human")
    AM->>RC: resolve_class("scGPT_human", "model")
    RC->>RC: _CHECKPOINTS → family "scgpt"
    RC->>RC: _FAMILIES["scgpt"].model_class = "scGPTModel"
    RC->>RC: import_module("..models.scgpt.modeling_scgpt")
    RC-->>AM: class scGPTModel
    AM->>SM: scGPTModel.from_pretrained("scGPT_human")
    SM->>HF: hf_hub_download(repo_id, "model.safetensors")
    HF-->>SM: weights file
    SM-->>U: initialized model
```

A deliberate error-handling property: every failure mode produces a `ValueError` whose message enumerates valid alternatives — unknown checkpoints list all available checkpoints, unsupported tasks list all tasks, and family gaps list the checkpoints that *do* support the requested task. This makes registry typos self-diagnosing rather than requiring you to read source.

> [!TIP]
> The module import in `resolve_class` happens *only* after checkpoint validation, inside the function body. This makes `from nanomirrors.auto import AutoModel` effectively free — heavy dependencies (PyTorch, `transformers`, `huggingface_hub`) are not touched until a facade actually resolves and constructs a concrete class.

Sources: [registry.py](src/nanomirrors/auto/registry.py#L72-L172), [registry.py](src/nanomirrors/auto/registry.py#L33-L70)

## Model and Config Facades

`AutoConfig` is the thinnest facade — a single classmethod that resolves the `config` component and forwards `from_pretrained(model_name, **kwargs)`. The registry's `config` branch ignores `task_name` entirely: configurations are family-level artifacts, and no task-specific configs exist in the codebase. Resolved configs are dataclasses with per-family defaults (for example, `scGPTConfig` ships vocab size 60697, 12 layers, 512-dim embeddings, and flash-attention selection).

`AutoModel` and `AutoModelForPerturbationResponsePrediction` differ only in the registry lookup they trigger, but that difference changes *what gets loaded*:

| Aspect | Generic facade (`AutoModel`) | Task facade (`AutoModelForPerturbationResponsePrediction`) |
|---|---|---|
| Registry lookup | family default `model_class` | `_TASK_MODELS["perturbation_response_prediction"]` |
| Resolved class (scGPT) | `scGPTModel` | `scGPTForPerturbationResponsePrediction` |
| Weights | fully pretrained backbone | pretrained backbone + **freshly initialized** decoder head |
| Typical use | cell/gene embedding inference | fine-tuning for perturbation response prediction |

The concrete scGPT implementations make the contrast tangible. `scGPTModel.from_pretrained` builds the model from default config and loads a safetensors checkpoint from the Hub with `strict=False`; the task wrapper `scGPTForPerturbationResponsePrediction.from_pretrained` instead loads the base weights *into* its backbone attribute and leaves the `AffineExprDecoder` randomly initialized — the pretrained/fresh split the facade table describes.

One argument-forwarding detail to keep in mind: component facades forward `model_name` positionally and everything else as `**kwargs`, untouched. The standalone `AutoModelForPerturbationResponsePrediction.from_pretrained("scGPT_human", n_genes=G)` therefore binds the checkpoint string to the resolved class's first parameter — when in doubt, mirror the trainer facade's explicit keyword style (`n_genes=..., model_name=...`), which is how the library itself calls task models internally.

Sources: [configuration_auto.py](src/nanomirrors/auto/configuration_auto.py#L1-L9), [modeling_auto.py](src/nanomirrors/auto/modeling_auto.py#L5-L22), [configuration_scgpt.py](src/nanomirrors/models/scgpt/configuration_scgpt.py#L1-L32), [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L211-L222), [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L275-L286)

## Input Encoder Facades

Input encoders are the bridge between raw expression matrices and model-specific tensors, and the facade pair mirrors the model pair: `AutoInputEncoder` resolves the family's generic encoder, `AutoInputEncoderForPerturbationResponsePrediction` resolves a task-registered one. Two forwarding details differ subtly from the model facades: the resolved encoder receives `model_name` as an explicit **keyword** argument, and all user kwargs (such as `gene_names`) pass through unchanged — which is why the canonical embedding example supplies `gene_names=genes` at the facade call and the resolved `scGPTInputEncoder.from_pretrained(model_name=..., gene_names=...)` accepts it.

The task registry for PRP input encers reveals a **support asymmetry** worth internalizing: only `scgpt` and `geneformer` have registered `...InputEncoderForPerturbation` classes; `state` does not. The support matrix below is read directly from the registry tables:

| Checkpoint | PRP model | PRP input encoder | PRP trainer config | PRP trainer |
|---|---|---|---|---|
| `scGPT_human` | ✅ | ✅ | ✅ | ✅ |
| `Geneformer-V2-104M` | ✅ | ✅ | ✅ | ✅ |
| `Geneformer-V1-10M` | ✅ | ✅ | ✅ | ✅ |
| `State` | ✅ | ❌ (generic encoder path) | ✅ | ✅ |

Attempting `AutoInputEncoderForPerturbationResponsePrediction.from_pretrained("State")` fails fast with a `ValueError` listing the checkpoints that *do* provide a PRP input encoder — the registry's enumerated-error behavior described earlier doing its job. This asymmetry reflects an architectural difference in how the State family consumes perturbation inputs, which is covered on the [State Bidirectional Set Transformer](12-state-bidirectional-set-transformer) page.

Sources: [input_encoding_auto.py](src/nanomirrors/auto/input_encoding_auto.py#L4-L16), [registry.py](src/nanomirrors/auto/registry.py#L42-L52), [input_encoding_scgpt.py](src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L160-L193), [example.py](example.py#L14-L15)

## The Trainer Facade: Composition in One Call

`AutoTrainerForPerturbationResponsePrediction.from_model` is qualitatively different from the other facades: it is a **composition facade**. In a single call it resolves and wires together three components — a trainer config, a task model, and a trainer — and returns a ready-to-train object. The assembly sequence, exactly as implemented:

```mermaid
flowchart TD
    A["from_model(model_name, n_genes, ...)"] --> B["AutoTrainerConfig.from_model<br/>resolve 'trainer_config' + task<br/>→ TrainerConfig(**trainer_config_params)"]
    A --> C["resolve 'model' + task<br/>→ TaskModel.from_pretrained(<br/>n_genes=n_genes, model_name=model_name)"]
    B --> D["model.to(device)"]
    C --> D
    D --> E["resolve 'trainer' + task<br/>→ Trainer(model=model, config=trainer_config,<br/>device=device, logger=logger, save_dir=save_dir)"]
    E --> F["Ready-to-train trainer returned"]
```

Each step has a precise contract. The trainer config is instantiated as a plain dataclass (`TrainerConfig(**kwargs)`), with explicit keyword overrides accepted through the `trainer_config_params` dict. The task model receives `n_genes` and `model_name` as *explicit keywords* (unlike the standalone model facade's positional forwarding), plus overrides through `model_config_params`, and is then moved to `device`. Finally, the trainer is constructed with exactly the five keyword arguments its family implementations declare: `model`, `config`, `device`, `logger`, `save_dir` — the facade and the `scGPTTrainerForPerturbationResponsePrediction.__init__` signature match one-to-one.

Why does this facade exist at all? Because per-family training hyperparameters differ substantially, and hard-coding them into user scripts would break the one-string portability promise:

| Hyperparameter | `scGPTTrainerConfig` | `GeneformerTrainerConfig` |
|---|---|---|
| `lr` | `1e-4` | `1e-3` |
| `max_steps` | `10000` | `20000` |
| `batch_size` | `64` | `32` |
| `amp` | `True` | `True` |
| `early_stopping_patience` | `20` | `40` |
| `gradient_clip_norm` | `1.0` | `10.0` |
| `val_every` | `50` | `100` |

By resolving `trainer_config` through the same registry, the facade guarantees you get family-appropriate defaults for free, while `trainer_config_params` lets you override any single field without touching the rest.

> [!TIP]
> `AutoTrainerConfig` is intentionally *not* exported in `nanomirrors.auto.__all__` — it is an internal building block of the trainer facade. Its `from_model` also instantiates the resolved config as a bare dataclass rather than calling `from_pretrained`, because trainer configs carry training-time hyperparameters, not checkpoint artifacts stored on the Hub.

Sources: [training_auto.py](src/nanomirrors/auto/training_auto.py#L7-L51), [training_scgpt.py](src/nanomirrors/models/scgpt/training_scgpt.py#L20-L41), [training_geneformer.py](src/nanomirrors/models/geneformer/training_geneformer.py#L19-L40)

## End-to-End Usage: The Two Facade Workflows

The two example scripts map one-to-one onto the two facade families and are worth reading as contracts. The **embedding workflow** uses the generic pair — resolve the model, put it in eval mode, resolve an encoder bound to your gene columns, encode once, and call `encode_cell`/`encode_gene` on the outputs:

```python
model = AutoModel.from_pretrained(model_name)          # one string decides the family
model.eval()
input_encoder = AutoInputEncoder.from_pretrained(model_name, gene_names=genes)
inputs = input_encoder.encode({"exprs": exprs})
cell_embeddings = model.encode_cell(**inputs)          # (N, D)
gene_embeddings = model.encode_gene(**inputs)          # (N, G, D)
```

The **perturbation response prediction workflow** collapses everything into the composition facade — one call produces config, model, and trainer, and a second call starts training on a Hub-loaded dataset:

```python
data = load_dataset("adamson2016")
trainer = AutoTrainerForPerturbationResponsePrediction.from_model(
    model_name="State",
    n_genes=data.shape[1],
    device=device,
)
history = trainer.train(train_data=data, val_data=None, checkpoint_path="./run")
```

Note how `n_genes` — the only genuinely task-specific, data-dependent argument — flows through the facade into the task model's constructor, while everything family-specific stays invisible. Both workflows are walked through step by step in [Cell Embedding Workflow](3-cell-embedding-workflow) and [Perturbation Response Prediction Workflow](4-perturbation-response-prediction-workflow).

Sources: [example.py](example.py#L1-L20), [example_perturbation_response_prediction.py](example_perturbation_response_prediction.py#L1-L19)

## Key Takeaways and Where to Go Next

The facade layer's value comes from three verifiable properties. **Uniformity by convention**: every family's four-module layout lets `resolve_class` compute class locations instead of encoding them. **Failure with enumeration**: every invalid input yields an error listing valid alternatives, at the earliest possible point. **Composition where it pays**: only the trainer — the one component that inherently spans config, model, and runtime concerns — gets a multi-component facade; everything else stays single-delegation.

To go deeper, the logical reading order from here:

- [Model Registry and Dynamic Class Resolution](7-model-registry-and-dynamic-class-resolution) — the internals of `_FAMILIES`, `_CHECKPOINTS`, and the task registries this page treats as a black box.
- [Checkpoint Loading from Hugging Face Hub](9-checkpoint-loading-from-hugging-face-hub) — what happens inside the `from_pretrained` methods the facades delegate to.
- [Trainer Loop Design: AMP and Early Stopping](18-trainer-loop-design-amp-and-early-stopping) — what the assembled trainer does once `from_model` hands it back to you.
- [Extending with New Models](21-extending-with-new-models) — adding a family means one `ModelFamily` entry, checkpoint mappings, and task-registry rows; the facades themselves never change.

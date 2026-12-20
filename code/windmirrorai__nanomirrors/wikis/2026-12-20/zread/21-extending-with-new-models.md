

This page is the implementer's guide for adding a new model family to nanomirrors. The library's central promise — *"swap `scGPT` for `Geneformer`, `State` and more by changing one string"* ([README](README.md#L17-L18)) — rests on a small, deliberate extension surface: a model family is a four-module package plus five dictionary entries. Nothing else changes. Auto facades, task pipelines, and the CLI resolve your model dynamically at import time, so a correctly registered family is immediately available to every workflow in the library.

Sources: [README.md](README.md#L15-L30), [registry.py](src/nanomirrors/auto/registry.py#L1-L7)

## The Extension Surface: One Package, Five Entries

Every shipped family (`scgpt`, `geneformer`, `state`) follows an identical anatomy. Under `src/nanomirrors/models/<family>/` you provide exactly four modules, each owning one architectural concern:

| Module | Naming convention | Owns |
|---|---|---|
| `configuration_<family>.py` | `XxxConfig` | Architecture hyperparameters as a plain `dataclass` |
| `input_encoding_<family>.py` | `XxxInputEncoder`, `XxxInputEncoderForPerturbation` | Dataset → model-tensor translation |
| `modeling_<family>.py` | `XxxModel`, `XxxForPerturbationResponsePrediction` | Weights, `forward`, `from_pretrained` |
| `training_<family>.py` | `XxxTrainerConfig`, `XxxTrainerForPerturbationResponsePrediction` | Loss, optimizer, AMP/early-stopping loop |

The `state` family is the canonical template — read it top-to-bottom before writing your own.

Sources: [configuration_state.py](src/nanomirrors/models/state/configuration_state.py#L1-L47), [input_encoding_state.py](src/nanomirrors/models/state/input_encoding_state.py#L1-L109), [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L165-L231), [training_state.py](src/nanomirrors/models/state/training_state.py#L1-L200)

Resolution is centralized in `resolve_class`, which composes a module path from the family name and imports the class lazily via `importlib`:

```python
module = import_module(
    f"..models.{family.module}.{module_name}", package=__package__
)
return getattr(module, class_name)
```

This is the single line of code that makes registration-without-modification possible: the registry stores *strings*, and the import only fires when a facade is invoked.

Sources: [registry.py](src/nanomirrors/auto/registry.py#L155-L172)

```mermaid
flowchart TD
    A["AutoModel / AutoTrainer<br/>from_model(model_name)"] --> B["resolve_class(model_name,<br/>component, task_name)"]
    B --> C{"_CHECKPOINTS<br/>checkpoint → family"}
    C --> D{"_TASK_*[task][family]<br/>task-specific class name"}
    D --> E["import_module(<br/>models.&lt;family&gt;.&lt;component_type&gt;_&lt;family&gt;)"]
    E --> F["getattr(module, class_name)"]
    F --> G["Class.from_pretrained(...)"]
    G --> H["Ready-to-use model / trainer"]
    C -.->|"unknown checkpoint"| X["ValueError with<br/>supported list"]
    D -.->|"family missing for task"| Y["ValueError with<br/>supported checkpoints"]
```

Sources: [modeling_auto.py](src/nanomirrors/auto/modeling_auto.py#L4-L21), [registry.py](src/nanomirrors/auto/registry.py#L65-L172)

## Registering a Family in the Registry

`registry.py` is the only file in `auto/` you ever edit. It holds five frozen dictionaries, and each serves a distinct resolution role:

| Dictionary | Key → Value | Role |
|---|---|---|
| `_FAMILIES` | `"state"` → `ModelFamily("state", "StateConfig", "StateInputEncoder", "StateModel")` | Base components per family |
| `_CHECKPOINTS` | `"State"` → `"state"` | User-facing checkpoint names → family |
| `_TASK_MODELS` | `"state"` → `"StateForPerturbationResponsePrediction"` | Task head class |
| `_TASK_INPUT_ENCODERS` | `"state"` → `"StateInputEncoderForPerturbation"` | Task encoder class |
| `_TASK_TRAINER_CONFIGS` / `_TASK_TRAINERS` | `"state"` → `"StateTrainerConfig"` / `"StateTrainerForPerturbationResponsePrediction"` | Training stack |

`ModelFamily` is a frozen dataclass binding the family to its module directory and the three base class names; the checkpoint table then maps public identifiers (possibly several — Geneformer has two) to that single family.

Sources: [registry.py](src/nanomirrors/auto/registry.py#L9-L63)

> [!TIP]
> Adding a new checkpoint *alias* for an existing family (e.g., a fine-tuned `"scGPT_lung"`) requires exactly one line in `_CHECKPOINTS` — no new classes, no new modules. The alias inherits every component of its family, and `list_models()` picks it up automatically.

For a genuinely new architecture, the registration diff is five entries. Note how the task dictionaries also encode *capability*: `State` appears in the PRP tables but has no embedding encoder registered, matching its "—" in the README support matrix.

```python
_FAMILIES = {
    "mynewmodel": ModelFamily(
        "mynewmodel",
        "MyNewModelConfig",
        "MyNewModelInputEncoder",
        "MyNewModelModel",
    ),
    ...  # existing families
}

_CHECKPOINTS = { "MyNewModel": "mynewmodel", ... }

_TASK_MODELS["perturbation_response_prediction"]["mynewmodel"] = \
    "MyNewModelForPerturbationResponsePrediction"
_TASK_TRAINER_CONFIGS["perturbation_response_prediction"]["mynewmodel"] = \
    "MyNewModelTrainerConfig"
_TASK_TRAINERS["perturbation_response_prediction"]["mynewmodel"] = \
    "MyNewModelTrainerForPerturbationResponsePrediction"
```

Sources: [registry.py](src/nanomirrors/auto/registry.py#L16-L28), [registry.py](src/nanomirrors/auto/registry.py#L33-L63)

## Component Contracts

The registry resolves strings; the facades call methods. For `AutoTrainerForPerturbationResponsePrediction.from_model` — the highest-level entry point — the implied sequence fixes the exact signatures your classes must honor:

```python
trainer_config = AutoTrainerConfig.from_model(model_name, task_name=..., **params)
# → trainer_config_class(**kwargs)            (dataclass constructor)

model = model_class.from_pretrained(n_genes=n_genes, model_name=model_name, **params)
model.to(device)

trainer = trainer_class(model=model, config=trainer_config,
                        device=device, logger=logger, save_dir=save_dir)
```

Sources: [training_auto.py](src/nanomirrors/auto/training_auto.py#L16-L51)

### Configuration

A dataclass with sensible defaults and type-annotated fields is the whole contract. `StateConfig` demonstrates the conventions worth copying: dataset-dependent dimensions default to `None`, categorical choices use `Literal`, and every field carries a comment explaining the units or trade-off (e.g., `cell_set_size: int = 64 # 256 for bigger datasets`). Since `AutoTrainerConfig` instantiates it with `**kwargs`, any field you add becomes an override point for free via `trainer_config_params` / `model_config_params`.

Sources: [configuration_state.py](src/nanomirrors/models/state/configuration_state.py#L1-L47), [training_auto.py](src/nanomirrors/auto/training_auto.py#L10-L14)

### Model

The task model must expose:

1. **`from_pretrained(n_genes, model_name=..., **kwargs)`** — the canonical constructor. Three loading strategies exist in the codebase; choose per your model's provenance:
   - *From-scratch*: `StateForPerturbationResponsePrediction` builds a fresh config from `n_genes` and selectively applies kwargs (`use_multi_hot`, `cell_set_size`, `pert_dim`), printing a parameter count instead of loading weights.
   - *Full checkpoint*: `scGPTModel.from_pretrained(model_name)` pulls pretrained weights, wrapped by `scGPTForPerturbationResponsePrediction.from_pretrained`, which attaches a randomly initialized decoder on top.
   - *Hub artifacts*: tokenizers and feature tables download lazily via `hf_hub_download` (Geneformer pulls four pickle dictionaries from `ctheodoris/Geneformer`; State pulls ESM2 perturbation embeddings from `windmirror/pretrained_embeddings`).
2. **`forward(...)`** — task models receive encoder outputs and return predictions.
3. **`encode_cell(**inputs)` / `encode_gene(**inputs)`** — only required if your family supports the embedding task, returning `(N, D)` and `(N, G, D)` respectively.

Sources: [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L208-L229), [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L274-L287), [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L316-L359), [README.md](README.md#L52-L65)

> [!TIP]
> Follow the established signature discipline precisely: task models take `n_genes` and `model_name` as the first two arguments of `from_pretrained`, and treat additional kwargs as *config overrides only* — never silent new hyperparameters. This is what lets `AutoTrainerForPerturbationResponsePrediction` pass `model_config_params` through unchanged for every family.

Checkpoint placement on the Hub, revision pinning, and cache behavior are covered in depth on the dedicated page — reuse `hf_hub_download(repo_id=..., filename=..., revision="main")` as seen in `StateTrainerForPerturbationResponsePrediction.__init__` rather than inventing a new download path. See [Checkpoint Loading from Hugging Face Hub](9-checkpoint-loading-from-hugging-face-hub).

Sources: [training_state.py](src/nanomirrors/models/state/training_state.py#L36-L52), [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L336-L353)

### Input Encoder

Two conventions coexist and you must match the *base* versus *task* split:

| Variant | Registration key | `encode(batch)` contract | Construction |
|---|---|---|---|
| Base (`AutoInputEncoder`) | `family.input_encoder_class` | `{"exprs": ...}` → model kwargs | `from_pretrained(model_name, **kwargs)` |
| Task (`AutoInputEncoderForPerturbationResponsePrediction`) | `_TASK_INPUT_ENCODERS[task][family]` | paired batch → model kwargs | Instantiated **by the trainer**, typically without `from_pretrained` |

The task encoder is where dataset conventions (log1p normalization, `"+"`-joined multi-gene perturbations, control handling) meet model tensors: `StateInputEncoderForPerturbation` splits `perturbations`, merges pretrained ESM2 features by mean, and emits exactly `{basal_exprs, perts, targets}` — the tensors its model's `forward` expects. Encoding/normalization pitfalls and schema rules live in [AnnData Input Schema and Conventions](14-anndata-input-schema-and-conventions) and [Gene Identifier Normalization](16-gene-identifier-normalization).

Sources: [input_encoding_auto.py](src/nanomirrors/auto/input_encoding_auto.py#L1-L18), [input_encoding_state.py](src/nanomirrors/models/state/input_encoding_state.py#L44-L109), [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L362-L412)

### Trainer

Your trainer class is instantiated with the fixed keyword set `(model, config, device, logger, save_dir)` and must implement the loop methods the task pipeline drives: `train_step(batch) -> float`, `val_step(batch) -> float`, and `test_step(batch)`. The bundled pattern is worth replicating wholesale — gradient clipping with scaler-aware finite-norm checks, autocast device/dtype selection that prefers bf16 when available, and a config dataclass (`lr`, `max_steps`, `batch_size`, `amp`, `gradient_clip_norm`, `early_stopping_patience`, `val_every`, `log_every`) that reads as a complete training recipe. The loop mechanics (AMP strategy, early stopping semantics) are analyzed in [Trainer Loop Design: AMP and Early Stopping](18-trainer-loop-design-amp-and-early-stopping); perturbation-specific evaluation hooks come from `compute_perturbation_metrics` as shown in the State trainer's imports.

Sources: [training_state.py](src/nanomirrors/models/state/training_state.py#L16-L87), [training_state.py](src/nanomirrors/models/state/training_state.py#L89-L151)

Finally, expose the public surface through the family's `__init__.py` so direct imports stay clean:

```python
from .modeling_state import StateForPerturbationResponsePrediction
from .training_state import StateTrainerConfig, StateTrainerForPerturbationResponsePrediction
__all__ = [...]
```

Sources: [__init__.py](src/nanomirrors/models/state/__init__.py#L1-L12)

## Declaring Partial Task Support

Capability is expressed by *omission*. `resolve_class` consults the task dictionaries before touching the module: if your family is absent from `_TASK_INPUT_ENCODERS[task]`, it raises a precise `ValueError` — `Checkpoint {model_name} has no input encoder for task {task_name}` — listing every checkpoint that *is* supported. This is why `AutoInputEncoder.from_pretrained("State", ...)` fails loudly rather than crashing with an unrelated `AttributeError`: only register classes that actually exist in your modules. Design your registry entries to mirror reality, and the error messages become user documentation.

Sources: [registry.py](src/nanomirrors/auto/registry.py#L85-L113), [registry.py](src/nanomirrors/auto/registry.py#L23-L28)

## Verification: The Numerical Equivalence Bar

The project's stated ethos is that every implementation is *"verified numerically against the original"* — `from_pretrained` loading a checkpoint is only half the work; equivalence testing against the reference codebase is the acceptance criterion for merging a new family. Build the paired forward-pass comparison (same inputs, tolerance-bounded output agreement) before opening your PR, using the methodology page as the recipe.

Sources: [README.md](README.md#L19-L22)

```mermaid
flowchart LR
    A["1. Create models/&lt;family&gt;/<br/>4 modules + __init__.py"] --> B["2. Register 5 entries<br/>in registry.py"]
    B --> C["3. Smoke test facades<br/>AutoModel / AutoTrainer"]
    C --> D["4. Equivalence tests<br/>vs. original code"]
    D --> E["5. Update README<br/>support matrix + license notes"]
```

Sources: [README.md](README.md#L19-L22), [registry.py](src/nanomirrors/auto/registry.py#L16-L63)

After registration, a minimal end-to-end check exercises the full resolution chain with zero per-family glue code:

```python
from nanomirrors.auto import AutoTrainerForPerturbationResponsePrediction
trainer = AutoTrainerForPerturbationResponsePrediction.from_model(
    model_name="MyNewModel", n_genes=data.shape[1], device=torch.device("cuda")
)
history = trainer.train(train_data=data, val_data=None, checkpoint_path="./run")
```

Sources: [training_auto.py](src/nanomirrors/auto/training_auto.py#L25-L51), [README.md](README.md#L85-L100)

## Where to Go Next

Three decisions remain after the code compiles, and each has a dedicated page:

- **Provenance and licensing** — if your checkpoint derives from a third-party implementation or non-permissive weights, review the compatibility matrix before shipping: [Model Licensing Landscape](22-model-licensing-landscape).
- **Head design** — if your PRP model needs a new decoder architecture rather than a full family, the modular head patterns may already cover it: [Perturbation Prediction Heads and Decoders](13-perturbation-prediction-heads-and-decoders).
- **Evaluation fidelity** — wire your test path into the shared perturbation metrics so results are comparable across families: [Perturbation Metrics and DE Gene Analysis](19-perturbation-metrics-and-de-gene-analysis), and validate numerics with [Numerical Equivalence Verification Methodology](20-numerical-equivalence-verification-methodology).

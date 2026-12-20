

GET employs **Hydra** backed by **OmegaConf** and Python **dataclasses** to manage the full lifecycle of experiment configuration — from data paths and hardware profiles through model architecture, optimization, and fine-tuning strategies. Rather than scattering hyperparameters across scripts, every runtime knob flows through a composable YAML layer that resolves against strongly-typed schema defaults. This page explains the architectural principles of that layer, the composition mechanism that stitches config groups together, and the concrete dataclass schemas that define what is legal to configure.

## Configuration Architecture Overview

The configuration system is organized as a three-tier hierarchy: **schema definitions** (Python dataclasses in `config.py`), **config groups** (YAML files in named subdirectories), and **entry-point compositions** (top-level YAML files that select which groups to merge). ConfigStore bridges tier 1 and tier 2 by registering base schemas that Hydra can reference by name. The entry-point YAML files then use Hydra's `defaults` list to pull in the appropriate group variants, with `_self_` controlling override precedence.

```mermaid
graph TD
    subgraph "Entry-Point YAML"
        EP["pretrain_tutorial.yaml<br/>finetune_tutorial.yaml<br/>fetal_region.yaml ..."]
    end
    subgraph "Config Groups (YAML)"
        MG["model/<br/>GETRegionPretrain<br/>GETRegionFinetune<br/>GETRegionFinetuneATAC<br/>MLPRegionFinetune<br/>..."]
        MC["machine/<br/>pc.yaml<br/>mac.yaml"]
        FT["finetune/<br/>v1_finetune<br/>v1_pretrain<br/>lightning"]
    end
    subgraph "Schema Registry (Dataclasses)"
        CS["ConfigStore<br/>base_config<br/>base_region_config<br/>base_region_zarr_config"]
        DC["DatasetConfig<br/>RegionDatasetConfig<br/>RegionMotifDatasetConfig<br/>OptimizerConfig<br/>TrainingConfig<br/>FinetuneConfig<br/>MachineConfig<br/>TaskConfig<br/>RunConfig"]
    end
    EP -->|"defaults list<br/>selects groups"| MG
    EP -->|"defaults list<br/>selects groups"| MC
    EP -->|"defaults list<br/>selects groups"| FT
    MG -->|"validated against"| CS
    MC -->|"validated against"| CS
    FT -->|"validated against"| CS
    CS -->|"backed by"| DC
    EP -->|"overrides with<br/>_self_ precedence"| CS
```

At runtime, Hydra reads the entry-point YAML, resolves its `defaults` list to assemble a composite config, validates the result against the registered schema, and produces a single `DictConfig` object. This `DictConfig` is what gets passed to `run()` and eventually to the `LitModel` constructor.

Sources: [config.py](get_model/config/config.py#L1-L467), [pretrain_tutorial.yaml](get_model/config/pretrain_tutorial.yaml#L1-L62)

## ConfigStore and Base Schemas

The **ConfigStore** singleton registers three named base schemas, each corresponding to a distinct data regime. These schemas define the legal top-level keys, their types, and sensible defaults. Any key present in the schema but absent from a YAML file will fall back to the dataclass default.

| Store Name | Dataclass | `type` Field | Dataset Type | Primary Use |
|---|---|---|---|---|
| `base_config` | `Config` | `"nucleotide"` | `DatasetConfig` | Peak-level pretraining with ATAC attention |
| `base_region_config` | `RegionConfig` | `"region"` | `RegionDatasetConfig` | Region-level fine-tuning from raw data |
| `base_region_zarr_config` | `RegionZarrConfig` | `"region"` | `RegionMotifDatasetConfig` | Region-level fine-tuning from Zarr stores |

All three schemas share the same structural skeleton — they differ only in `type` and the dataset sub-config class. This means the `training`, `optimizer`, `finetune`, `machine`, `task`, and `run` sections are structurally identical across all three, ensuring a consistent interface regardless of the data regime.

```python
# Registration at module load time (config.py L459-L467)
cs = ConfigStore.instance()
cs.store(name="base_config", node=Config)

csr = ConfigStore.instance()
csr.store(name="base_region_config", node=RegionConfig)

csz = ConfigStore.instance()
csz.store(name="base_region_zarr_config", node=RegionZarrConfig)
```

The entry-point YAML files reference these store names in their `defaults` list. For example, `pretrain_tutorial.yaml` specifies `base_region_zarr_config` as its first default, which tells Hydra to use the `RegionZarrConfig` schema as the structural foundation.

Sources: [config.py](get_model/config/config.py#L353-L467)

## YAML Composition and the Defaults List

Hydra's `defaults` list is the composition engine. Each entry-point YAML declares an ordered list of config groups to merge. The order matters: earlier entries provide base values, later entries override them. The special `_self_` keyword marks the position where the current file's own top-level keys are applied — placing it last ensures that inline overrides take final precedence.

Consider `pretrain_tutorial.yaml` as a worked example:

```yaml
defaults:
  - base_region_zarr_config    # 1. Schema skeleton (RegionZarrConfig defaults)
  - model/GETRegionPretrain@_here_  # 2. Model group → merged at root
  - finetune/v1_pretrain@finetune   # 3. Finetune group → nested under "finetune"
  - machine/pc                 # 4. Machine group → hardware profile
  - _self_                     # 5. Inline overrides win over everything
```

The composition resolves in five steps: (1) the `base_region_zarr_config` schema provides the full default tree with `RegionMotifDatasetConfig` for dataset, (2) `model/GETRegionPretrain` is merged **at the root level** (`@_here_`) because `RegionZarrConfig` expects `model` as a top-level key, (3) `finetune/v1_pretrain` is nested under the `finetune` key via `@finetune`, (4) `machine/pc` provides concrete paths and device counts, and (5) the inline keys like `assembly`, `dataset`, `training`, etc. override any values from prior steps.

> [!TIP]
> The `@_here_` syntax for model configs is critical — it means the YAML's contents merge directly at the root rather than under a `model/` subdirectory key. This is necessary because the base schema already defines `model` as a top-level `Any = MISSING` field that the model group YAML populates with its `_target_` and `cfg` structure.

### Config Group Directory Layout

```
get_model/config/
├── model/                          # Model architecture variants
│   ├── GETRegionPretrain.yaml      # Pretrain with masked prediction head
│   ├── GETRegionFinetune.yaml      # Finetune for expression prediction
│   ├── GETRegionFinetuneATAC.yaml  # Finetune with ATAC regression head
│   ├── GETRegionFinetuneHiC.yaml   # Finetune with HiC contact head
│   ├── GETRegionFinetuneHiCOE.yaml # HiC with order-encoding variant
│   ├── GETRegionFinetunePositional.yaml
│   ├── GETRegionFinetuneExpHiCABC.yaml
│   ├── DistanceContactMap.yaml     # Distance-based contact baseline
│   └── MLPRegionFinetune.yaml      # MLP baseline (no transformer)
├── machine/                        # Hardware profiles
│   ├── pc.yaml                     # Linux workstation
│   └── mac.yaml                    # macOS laptop
└── finetune/                       # Checkpoint loading strategies
    ├── v1_finetune.yaml            # Finetune rename rules + checkpoint
    ├── v1_pretrain.yaml            # Pretrain rename rules + checkpoint
    └── lightning.yaml              # Lightning checkpoint format
```

Switching between hardware environments or model variants requires changing a single line in the `defaults` list — no code modification needed.

Sources: [pretrain_tutorial.yaml](get_model/config/pretrain_tutorial.yaml#L1-L7), [finetune_tutorial.yaml](get_model/config/finetune_tutorial.yaml#L1-L7)

## Dataclass Schema Reference

Each sub-config is a Python dataclass with typed fields and defaults. Fields marked `MISSING` are required — they must be provided by a YAML file or command-line override or Hydra will raise a validation error at compose time. The following table summarizes all sub-configs and their responsibilities.

| Dataclass | Role | Required Fields (`MISSING`) | Key Optional Fields |
|---|---|---|---|
| `RunConfig` | Experiment identity & logging | `project_name`, `run_name` | `use_wandb: True` |
| `MachineConfig` | Hardware & paths | `codebase`, `data_path`, `output_dir`, `fasta_path` | `num_devices: 1`, `batch_size: 16`, `num_workers: 32` |
| `DatasetConfig` | Peak-level dataset params | `zarr_dirs` | `mask_ratio: 0.5`, `n_peaks_upper_bound: 10` |
| `RegionDatasetConfig` | Region-level raw data params | — | `num_region_per_sample: 900`, `sampling_step: 100` |
| `RegionMotifDatasetConfig` | Region-level Zarr params | `zarr_path`, `celltypes` | `num_region_per_sample: 1000`, `mask_ratio: 0.0` |
| `OptimizerConfig` | Optimizer settings | — | `lr: 0.001`, `weight_decay: 0.05`, `opt: "adamw"` |
| `TrainingConfig` | Training loop control | — | `epochs: 100`, `warmup_epochs: 5`, `use_fp16: True` |
| `FinetuneConfig` | Checkpoint & LoRA strategy | — | `use_lora: False`, `checkpoint: None`, `layers_with_lora` |
| `TaskConfig` | Inference/interpretation mode | — | `test_mode: "predict"`, `gene_list`, `layer_names` |
| `ModelConfig[T]` | Generic model wrapper | (derived from `T.__name__`) | `_target_` auto-resolved, `cfg: T` |

### The Generic ModelConfig Pattern

The `ModelConfig[T]` dataclass is the bridge between the config system and Hydra's `instantiate()` mechanism. It uses Python's `Generic` type variable to automatically derive the `_target_` field from the model class name:

```python
@dataclass
class ModelConfig(Generic[T]):
    _target_: str = field(
        default_factory=lambda: get_target_from_class_name(T.__name__)
    )
    cfg: T = default_cfg()
```

When a model YAML file like `GETRegionPretrain.yaml` is loaded, its `_target_: get_model.model.model.GETRegionPretrain` tells `hydra.utils.instantiate()` which Python class to construct, while the nested `cfg` block supplies the constructor arguments. This pattern is what enables the `LitModel.get_model()` method to create any model variant from a single line: `model = instantiate(self.cfg.model)`.

Sources: [config.py](get_model/config/config.py#L42-L56), [config.py](get_model/config/config.py#L59-L143), [config.py](get_model/config/config.py#L195-L256), [config.py](get_model/config/config.py#L275-L308), [run.py](get_model/run.py#L115-L116)

## Interpolation and Reference Resolution

OmegaConf's interpolation syntax `${...}` enables DRY configuration by referencing one value from another location. Model YAML files use this extensively to avoid repeating dimensions across nested sub-configs:

```yaml
# From GETRegionPretrain.yaml
model:
  _target_: get_model.model.model.GETRegionPretrain
  cfg:
    num_motif: 283
    embed_dim: 768
    num_heads: 12
    output_dim: ${model.cfg.num_motif}       # ← references sibling
    region_embed:
      num_features: ${model.cfg.num_motif}   # ← same source
      embed_dim: ${model.cfg.embed_dim}
    encoder:
      num_heads: ${model.cfg.num_heads}
      embed_dim: ${model.cfg.embed_dim}
      flash_attn: ${model.cfg.flash_attn}
```

Changing `num_motif` at the top level propagates automatically to `output_dim`, `region_embed.num_features`, and any other interpolated reference. This eliminates an entire class of dimension-mismatch bugs.

Interpolation also appears in the Hydra runtime config for dynamic job naming and output directories:

```yaml
hydra:
  job:
    name: ${run.project_name}_${run.run_name}
  run:
    dir: ${machine.output_dir}/${hydra.job.name}/${now:%Y-%m-%d_%H-%M-%S}/
```

This creates timestamped, experiment-named output directories without any manual path construction in Python code.

> [!TIP]
> When overriding interpolated values from the command line (e.g., `model.cfg.num_motif=500`), OmegaConf re-resolves all dependent interpolations automatically. However, overriding a reference target (like `model.cfg.embed_dim`) from the CLI will propagate to all `${model.cfg.embed_dim}` references — use this power deliberately, as it changes multiple architectural dimensions simultaneously.

Sources: [GETRegionPretrain.yaml](get_model/config/model/GETRegionPretrain.yaml#L1-L41), [GETRegionFinetune.yaml](get_model/config/model/GETRegionFinetune.yaml#L1-L45), [pretrain_tutorial.yaml](get_model/config/pretrain_tutorial.yaml#L57-L62)

## Machine and Finetune Config Groups

### Machine Profiles

Machine configs isolate environment-specific paths and resource allocations. Switching between development machines requires changing only the group selection in the `defaults` list.

| Field | `pc.yaml` | `mac.yaml` |
|---|---|---|
| `data_path` | `/home/xf2217/Projects/get_data/` | `/Users/xf2217/Repos/get_model/` |
| `codebase` | `/home/xf2217/Projects/get_model/` | `/Users/xf2217/Repos/get_model/` |
| `output_dir` | `/home/xf2217/output` | `/Users/xf2217/Downloads` |
| `num_devices` | 1 | 1 |
| `num_workers` | 2 | 4 |
| `batch_size` | 8 | 4 |

### Finetune Strategies

Finetune configs encode checkpoint-loading semantics — specifically the `rename_config` mapping that translates checkpoint key names to the current model's parameter names. This is essential when loading weights from older model versions or different training frameworks.

| Config | `model_key` | Key Rename Mappings | Use Case |
|---|---|---|---|
| `v1_finetune` | `"model"` | `blocks.` → `encoder.blocks.`, `head.` → `head_exp.head.` | Fine-tuning from v1 pretrained checkpoint |
| `v1_pretrain` | `"model"` | `encoder.head.` → `head_mask.`, drops head_exp | Pretrain-style masked prediction resume |
| `lightning` | `"state_dict"` | `model.` → `` (strip prefix) | Lightning Trainer checkpoint format |

Sources: [pc.yaml](get_model/config/machine/pc.yaml#L1-L6), [mac.yaml](get_model/config/machine/mac.yaml#L1-L6), [v1_finetune.yaml](get_model/config/finetune/v1_finetune.yaml#L1-L11), [v1_pretrain.yaml](get_model/config/finetune/v1_pretrain.yaml#L1-L8), [lightning.yaml](get_model/config/finetune/lightning.yaml#L1-L6)

## Programmatic Config Utilities

Beyond Hydra's declarative composition, `config.py` provides four utility functions for programmatic config manipulation:

| Function | Purpose | Signature |
|---|---|---|
| `load_config` | Initialize Hydra and compose a named config | `(config_name, config_path="./") → DictConfig` |
| `export_config` | Serialize a resolved config to YAML file | `(cfg, yaml_file) → None` |
| `load_config_from_yaml` | Load a previously exported YAML without Hydra | `(yaml_file) → DictConfig` |
| `pretty_print_config` | Log the full resolved config as YAML | `(cfg) → None` |

The `load_config` function is the primary entry point for non-Hydra-entry-point usage — it clears any existing `GlobalHydra` instance, initializes Hydra with the config directory, and composes the named config. This is useful in notebooks or scripts where you want config loading without the `@hydra.main` decorator:

```python
from get_model.config.config import load_config, export_config, pretty_print_config

cfg = load_config("pretrain_tutorial", config_path="get_model/config")
pretty_print_config(cfg)             # Log the full resolved tree
export_config(cfg, "my_experiment.yaml")  # Save for reproducibility
```

The `load_config_from_yaml` function bypasses Hydra entirely, loading a plain YAML file via `OmegaConf.load()`. This is useful for loading previously exported configs or for inference-time configuration where Hydra initialization overhead is unnecessary.

Sources: [config.py](get_model/config/config.py#L23-L39)

## Config Flow at Runtime

The complete path from YAML file to model instantiation follows a precise sequence. Understanding this flow is essential for debugging configuration issues and extending the system.

```mermaid
flowchart LR
    A["Entry-Point YAML<br/>(e.g., finetune_tutorial.yaml)"] -->|"Hydra<br/>composes"| B["Resolved<br/>DictConfig"]
    B -->|"passed as<br/>cfg: DictConfig"| C["run_zarr(cfg)<br/>run(cfg)"]
    C -->|"cfg passed to"| D["RegionLitModel(cfg)"]
    D -->|"instantiate<br/>(cfg.model)"| E["Model Object<br/>(e.g., GETRegionFinetune)"]
    D -->|"cfg.dataset<br/>unpacking"| F["RegionMotifDataset<br/>(**cfg.dataset)"]
    D -->|"cfg.finetune<br/>checkpoint logic"| G["load_state_dict<br/>+ LoRA + freeze"]
    B -->|"cfg.machine<br/>resource config"| H["Lightning Trainer<br/>(devices, precision)"]
```

The `DictConfig` object serves as the single source of truth: `LitModel.__init__` stores it as `self.cfg`, and every subsequent decision — model construction via `instantiate(self.cfg.model)`, dataset creation via `**self.cfg.dataset`, optimizer configuration, checkpoint loading, and freezing strategy — reads from this object. This means any runtime behavior can be traced back to a specific config key.

Sources: [run_region.py](get_model/run_region.py#L423-L438), [run.py](get_model/run.py#L103-L116), [run.py](get_model/run.py#L115-L205)

## Next Steps

Now that you understand how Hydra composes and validates configurations, the following pages provide deeper detail on specific aspects:

- **[Model Config YAML Reference](14-model-config-yaml-reference)** — exhaustive field-by-field documentation for every model variant YAML, including the `_target_` classes and their constructor signatures.
- **[Lightning Training Loop and Run Entry](15-lightning-training-loop-and-run-entry)** — how the resolved `DictConfig` flows into PyTorch Lightning's `Trainer`, callback configuration, and the `run_shared()` orchestration function.
- **[LoRA Fine-Tuning Workflow](9-lora-fine-tuning-workflow)** — how the `FinetuneConfig` fields (`use_lora`, `layers_with_lora`, `patterns_to_freeze`) control the LoRA injection and layer freezing logic.
- **[Zarr Dataset and Data Loading](11-zarr-dataset-and-data-loading)** — how `RegionMotifDatasetConfig` and `DatasetConfig` parameters map to the Zarr dataset constructors.
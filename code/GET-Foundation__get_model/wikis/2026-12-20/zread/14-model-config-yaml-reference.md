

The GET model uses **Hydra** to manage all configuration through structured YAML files. This page is your definitive reference for understanding what every field means, how the YAML files compose together, and which model variant to pick for your task. If you've never worked with Hydra configs before, think of each YAML file as a blueprint: it declares *what* to build (via `_target_`) and *how* to configure it (via nested parameters), while Hydra handles the actual assembly at runtime.

## Config File Organization

All configuration files live under `get_model/config/`. The directory is structured so that each concern—model architecture, machine environment, fine-tuning strategy—lives in its own subdirectory, and top-level YAML files compose them together through Hydra's `defaults` list.

```
get_model/config/
├── model/                          # ← Model architecture blueprints (this page's focus)
│   ├── GETRegionPretrain.yaml
│   ├── GETRegionFinetune.yaml
│   ├── GETRegionFinetuneATAC.yaml
│   ├── GETRegionFinetunePositional.yaml
│   ├── GETRegionFinetuneHiC.yaml
│   ├── GETRegionFinetuneHiCOE.yaml
│   ├── GETRegionFinetuneExpHiCABC.yaml
│   ├── DistanceContactMap.yaml
│   └── MLPRegionFinetune.yaml
├── machine/                        # Hardware-specific settings
│   ├── pc.yaml
│   └── mac.yaml
├── finetune/                       # Checkpoint loading & weight renaming
│   ├── v1_finetune.yaml
│   ├── v1_pretrain.yaml
│   └── lightning.yaml
├── finetune_tutorial.yaml          # Top-level compose: finetune tutorial
├── finetune_tutorial_pbmc.yaml     # Top-level compose: PBMC finetune
├── pretrain_tutorial.yaml          # Top-level compose: pretrain tutorial
└── config.py                       # Dataclass schema definitions
```

A top-level config (e.g., `finetune_tutorial.yaml`) pulls in pieces via `defaults`:

```yaml
defaults:
  - base_region_zarr_config          # Base dataclass schema
  - model/GETRegionFinetune@_here_   # Model YAML → merged at root
  - finetune/v1_finetune@finetune    # Finetune YAML → under "finetune" key
  - machine/pc                       # Machine YAML
  - _self_                           # Current file's values override all above
```

The `@_here_` syntax merges the model config directly at the root level (under the `model` key), while `@finetune` nests the finetune config under the `finetune` key. The `_self_` entry must come last and ensures the current file's values take precedence over defaults.

Sources: [finetune_tutorial.yaml](/get_model/config/finetune_tutorial.yaml#L1-L6), [config.py](/get_model/config/config.py#L459-L467)

## Model YAML Files at a Glance

The `model/` directory contains nine YAML files, each corresponding to a distinct model class. The table below maps each YAML file to its Python target class and describes when you should use it.

| YAML File | `_target_` Class | Purpose | Key Difference |
|---|---|---|---|
| `GETRegionPretrain.yaml` | `GETRegionPretrain` | **Pretraining** with masked region prediction | Uses `head_mask` + MSE loss on masked motif vectors |
| `GETRegionFinetune.yaml` | `GETRegionFinetune` | **Fine-tuning** for gene expression | Uses `head_exp` + PoissonNLL loss |
| `GETRegionFinetuneATAC.yaml` | `GETRegionFinetuneATAC` | Fine-tuning for **ATAC signal** (aTPM) | Single scalar output, PoissonNLL on `atpm` |
| `GETRegionFinetunePositional.yaml` | `GETRegionFinetunePositional` | Fine-tuning with **absolute positional encoding** | Same as Finetune but adds `AbsolutePositionalEncoding` |
| `GETRegionFinetuneHiC.yaml` | `GETRegionFinetuneHiC` | Fine-tuning for **Hi-C contact** prediction | Uses `head_hic` with hidden dim, MSE loss |
| `GETRegionFinetuneHiCOE.yaml` | `GETRegionFinetuneHiCOE` | Hi-C prediction with **distance contact map** (OE) | Adds `distance_contact_map` + `header_hic` MLP head |
| `GETRegionFinetuneExpHiCABC.yaml` | `GETRegionFinetuneExpHiCABC` | **Multi-task**: expression + Hi-C + ABC score | Three loss components with weighted sum |
| `DistanceContactMap.yaml` | `DistanceContactMap` | Baseline **distance-only** contact map | Minimal config, no motif/region embed |
| `MLPRegionFinetune.yaml` | `MLPRegionFinetune` | **MLP baseline** (no transformer) | Only `input_dim`, `output_dim`, `use_atac` |

Sources: [GETRegionPretrain.yaml](/get_model/config/model/GETRegionPretrain.yaml#L1-L41), [GETRegionFinetune.yaml](/get_model/config/model/GETRegionFinetune.yaml#L1-L45), [GETRegionFinetuneATAC.yaml](/get_model/config/model/GETRegionFinetuneATAC.yaml#L1-L45), [GETRegionFinetuneHiC.yaml](/get_model/config/model/GETRegionFinetuneHiC.yaml#L1-L44), [GETRegionFinetuneHiCOE.yaml](/get_model/config/model/GETRegionFinetuneHiCOE.yaml#L1-L45), [GETRegionFinetuneExpHiCABC.yaml](/get_model/config/model/GETRegionFinetuneExpHiCABC.yaml#L1-L66), [GETRegionFinetunePositional.yaml](/get_model/config/model/GETRegionFinetunePositional.yaml#L1-L45), [DistanceContactMap.yaml](/get_model/config/model/DistanceContactMap.yaml#L1-L17), [MLPRegionFinetune.yaml](/get_model/config/model/MLPRegionFinetune.yaml#L1-L18)

## Anatomy of a Model YAML

Every model YAML shares the same top-level structure. Here's a fully annotated example using `GETRegionFinetune.yaml`:

```yaml
model:                              # Top-level key — always "model"
  _target_: get_model.model.model.GETRegionFinetune  # Python class to instantiate
  cfg:                              # All model hyperparameters live under "cfg"
    # ── Core Architecture ──
    num_regions: 900                # Max genomic regions per sample
    num_motif: 283                  # Number of motif features (PWM count)
    embed_dim: 768                  # Transformer embedding dimension
    num_layers: 12                  # Number of transformer encoder layers
    num_heads: 12                   # Number of attention heads per layer
    dropout: 0.1                    # DropPath rate for stochastic depth
    output_dim: 2                   # Output dimension of the prediction head
    flash_attn: false               # Whether to use Flash Attention
    pool_method: "mean"             # Pooling strategy (currently "mean")

    # ── Sub-module Configs ──
    region_embed:                   # Region embedding layer config
      num_regions: ${model.cfg.num_regions}   # Hydra interpolation
      num_features: ${model.cfg.num_motif}
      embed_dim: ${model.cfg.embed_dim}
    encoder:                        # Transformer encoder config
      num_heads: ${model.cfg.num_heads}
      embed_dim: ${model.cfg.embed_dim}
      num_layers: ${model.cfg.num_layers}
      drop_path_rate: ${model.cfg.dropout}
      drop_rate: 0                  # General dropout (not drop path)
      attn_drop_rate: 0             # Attention dropout
      use_mean_pooling: false
      flash_attn: ${model.cfg.flash_attn}
    head_exp:                       # Expression prediction head config
      embed_dim: ${model.cfg.embed_dim}
      output_dim: ${model.cfg.output_dim}
      use_atac: false               # Whether to concatenate ATAC signal

    # ── Mask Token (used in pretrain, harmless in finetune) ──
    mask_token:
      embed_dim: ${model.cfg.embed_dim}
      std: 0.02                     # Std dev for truncated normal init

    # ── Training Objective ──
    loss:
      components:
        exp:                        # Loss name must match prediction key
          _target_: torch.nn.PoissonNLLLoss
          reduction: "mean"
          log_input: False
      weights:
        exp: 1.0                    # Weight for this loss component
    metrics:
      components:
        exp: ["pearson", "spearman", "r2"]  # Eval metrics per component
```

Sources: [GETRegionFinetune.yaml](/get_model/config/model/GETRegionFinetune.yaml#L1-L45), [model.py](/get_model/model/model.py#L545-L589)

## Core Architecture Parameters

These parameters appear in every transformer-based model config and control the fundamental model capacity. Understanding them is essential before you start experimenting.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `num_regions` | int | 900 | Maximum number of genomic regions per sample. Directly affects the sequence length fed into the transformer. Pretrain uses 900; tutorials often use 200 for speed. |
| `num_motif` | int | 283 | Dimensionality of the motif feature vector per region. This is the input feature count for `region_embed`. 283 = standard human PWM set; 284 adds an extra feature (e.g., for HiCOE). |
| `embed_dim` | int | 768 | Internal embedding dimension throughout the model. Must be divisible by `num_heads`. Larger values = more capacity + more memory. |
| `num_layers` | int | 12 | Number of transformer encoder blocks. More layers = deeper representations but slower training. |
| `num_heads` | int | 12 | Number of attention heads in each encoder layer. `embed_dim / num_heads` gives the per-head dimension (64 for defaults). |
| `dropout` | float | 0.1 | **DropPath rate** for stochastic depth in the encoder. This is *not* standard dropout—see `drop_rate` and `attn_drop_rate` for those. |
| `output_dim` | int | varies | Dimensionality of the final prediction. For expression: typically 2 (positive + negative). For ATAC: 1. For masked pretrain: equals `num_motif`. |
| `flash_attn` | bool | false | Enable Flash Attention for faster, memory-efficient attention. Requires compatible GPU (Ampere+). |
| `pool_method` | string | "mean" | How to aggregate region embeddings. Currently only `"mean"` is standard. |

> [!TIP]
> When adjusting `embed_dim`, always verify that it is evenly divisible by `num_heads`. The default 768/12 = 64 per head. If you set `embed_dim=512`, consider `num_heads=8` (64 per head) or `num_heads=4` (128 per head).

Sources: [GETRegionPretrain.yaml](/get_model/config/model/GETRegionPretrain.yaml#L3-L12), [model.py](/get_model/model/model.py#L490-L496)

## Sub-module Configuration Blocks

Each model YAML breaks down the architecture into named sub-module blocks. These map directly to Python `nn.Module` attributes in the model class. Below is a reference for every block you'll encounter.

### `region_embed` — Region Embedding Layer

Converts raw motif vectors (shape: `num_motif`) into dense embeddings (shape: `embed_dim`). Present in all transformer-based configs.

| Field | Type | Description |
|---|---|---|
| `num_regions` | int | Number of positional slots. Passed via `${model.cfg.num_regions}`. |
| `num_features` | int | Input feature dimension (= `num_motif`). Passed via `${model.cfg.num_motif}`. |
| `embed_dim` | int | Output embedding dimension. Passed via `${model.cfg.embed_dim}`. |

Sources: [GETRegionFinetune.yaml](/get_model/config/model/GETRegionFinetune.yaml#L13-L16), [model.py](/get_model/model/model.py#L547-L548)

### `encoder` — Transformer Encoder

The core transformer stack. All fields are passed as keyword arguments to `GETTransformer`.

| Field | Type | Default | Description |
|---|---|---|---|
| `num_heads` | int | — | Attention heads per layer. Usually via interpolation. |
| `embed_dim` | int | — | Embedding dimension. Must match `region_embed.embed_dim`. |
| `num_layers` | int | — | Number of transformer blocks. |
| `drop_path_rate` | float | — | Stochastic depth rate. Mapped from top-level `dropout`. |
| `drop_rate` | float | 0 | Standard dropout on MLP outputs. 0 = disabled. |
| `attn_drop_rate` | float | 0 | Dropout on attention weights. 0 = disabled. |
| `use_mean_pooling` | bool | false | Whether to use mean pooling instead of CLS token for the encoder output. |
| `flash_attn` | bool | — | Flash Attention toggle. Mapped from top-level `flash_attn`. |

Sources: [GETRegionPretrain.yaml](/get_model/config/model/GETRegionPretrain.yaml#L16-L24), [model.py](/get_model/model/model.py#L113-L122)

### `head_mask` — Masked Prediction Head (Pretrain Only)

A simple linear layer that predicts the original motif values for masked regions. Only present in `GETRegionPretrain.yaml`.

| Field | Type | Description |
|---|---|---|
| `in_features` | int | Input dimension (= `embed_dim`). |
| `out_features` | int | Output dimension (= `num_motif`, reconstructing the motif vector). |

Sources: [GETRegionPretrain.yaml](/get_model/config/model/GETRegionPretrain.yaml#L25-L27), [model.py](/get_model/model/model.py#L310-L311)

### `head_exp` — Expression Prediction Head (Finetune)

Predicts gene expression from transformer output. Used in all fine-tuning configs (except HiC-only variants).

| Field | Type | Description |
|---|---|---|
| `embed_dim` | int | Input dimension from the encoder. |
| `output_dim` | int | Number of expression values to predict (e.g., 2 for pos+neg). |
| `use_atac` | bool | Whether to concatenate ATAC signal before the final prediction. Typically `false`. |

Sources: [GETRegionFinetune.yaml](/get_model/config/model/GETRegionFinetune.yaml#L26-L29), [model.py](/get_model/model/model.py#L549-L551)

### `head_hic` / `header_hic` — Hi-C Prediction Head

Used in Hi-C prediction variants. `head_hic` (in `GETRegionFinetuneHiC`) is a smaller head with a hidden bottleneck; `header_hic` (in `GETRegionFinetuneHiCOE` and `GETRegionFinetuneExpHiCABC`) is an MLP head.

| Field | Type | Which Config | Description |
|---|---|---|---|
| `embed_dim` | int | HiC | Input dimension from encoder. |
| `hidden_dim` | int | HiC | Bottleneck dimension (8). |
| `output_dim` | int | HiC | Typically 1 (contact frequency). |
| `input_dim` | int | HiCOE / ExpHiCABC | MLP input dimension (128). |
| `hidden_dim` | int | HiCOE / ExpHiCABC | MLP hidden dimension (64). |
| `output_dim` | int | HiCOE / ExpHiCABC | Output dimension (1). |

### `header_abc` — ABC Score Head

Only in `GETRegionFinetuneExpHiCABC`. Predicts Activity-By-Contact scores.

| Field | Type | Description |
|---|---|---|
| `input_dim` | int | MLP input dimension (128). |
| `hidden_dim` | int | MLP hidden dimension (64). |
| `output_dim` | int | Output dimension (1). |

### `distance_contact_map` — Distance Prior Module

Present in `GETRegionFinetuneHiCOE` and `GETRegionFinetuneExpHiCABC`. Adds a learnable (or frozen) distance-based contact map prior.

| Field | Type | Description |
|---|---|---|
| `freezed` | bool | If `true`, the distance contact map weights are frozen during training. |

Sources: [GETRegionFinetuneHiCOE.yaml](/get_model/config/model/GETRegionFinetuneHiCOE.yaml#L13-L14), [GETRegionFinetuneExpHiCABC.yaml](/get_model/config/model/GETRegionFinetuneExpHiCABC.yaml#L28-L39), [GETRegionFinetuneHiC.yaml](/get_model/config/model/GETRegionFinetuneHiC.yaml#L26-L29)

### `mask_token` — Learnable Mask Token

Used during pretraining to replace masked region embeddings. Present in all configs for compatibility but only actively used in `GETRegionPretrain`.

| Field | Type | Description |
|---|---|---|
| `embed_dim` | int | Dimension of the mask token vector. Matches `embed_dim`. |
| `std` | float | Standard deviation for truncated normal initialization (0.02). |

Sources: [GETRegionPretrain.yaml](/get_model/config/model/GETRegionPretrain.yaml#L28-L30), [model.py](/get_model/model/model.py#L324-L326)

## Loss and Metrics Configuration

Every model YAML defines a `loss` and `metrics` block under `cfg`. These are critical: they determine *what* the model optimizes and *how* it's evaluated.

### Loss Structure

```yaml
loss:
  components:
    <name>:                          # Must match the key in before_loss()
      _target_: <torch.nn.LossClass> # Fully qualified class path
      <loss_param>: <value>          # Any constructor argument
  weights:
    <name>: <float>                  # Scalar weight for this component
```

The `components` dictionary maps a **loss name** to a PyTorch loss class. The `weights` dictionary assigns a scalar multiplier to each component. The final training loss is `sum(weight_i * loss_i)` for all components. For multi-task models (like `ExpHiCABC`), you'll see multiple entries:

```yaml
# From GETRegionFinetuneExpHiCABC.yaml — multi-task example
loss:
  components:
    exp:
      _target_: torch.nn.PoissonNLLLoss
      reduction: "mean"
      log_input: False
    hic:
      _target_: torch.nn.PoissonNLLLoss
      reduction: "mean"
      log_input: False
  weights:
    exp: 0.1           # Expression loss weighted down
    hic: 1.0           # Hi-C loss dominates
```

### Loss Classes Used Across Configs

| Loss Class | Used In | When to Use |
|---|---|---|
| `torch.nn.MSELoss` | Pretrain, HiC, HiCOE | Continuous regression targets (motif reconstruction, contact frequency) |
| `torch.nn.PoissonNLLLoss` | Finetune, ATAC, ExpHiCABC | Count-based targets (expression, aTPM, Hi-C contacts). Set `log_input=False` when predictions are already in count space (after softplus). |

> [!TIP]
> The `log_input: False` parameter in `PoissonNLLLoss` is intentional and important. The model applies `F.softplus()` before output (see `model.py`), so predictions are already in positive count space. Setting `log_input=True` would double-log them and produce incorrect gradients.

### Metrics Structure

```yaml
metrics:
  components:
    <name>: ["pearson", "spearman", "r2"]  # List of metric names
```

Each loss component can have its own set of evaluation metrics. The supported metric names are:

| Metric | Description |
|---|---|
| `pearson` | Pearson correlation coefficient |
| `spearman` | Spearman rank correlation coefficient |
| `mse` | Mean squared error |
| `r2` | R² score (coefficient of determination) |

Pretrain configs typically use `["pearson", "mse", "r2"]` (no rank correlation needed for motif reconstruction), while fine-tuning configs use `["pearson", "spearman", "r2"]` (rank correlation matters for expression prediction).

Sources: [GETRegionFinetuneExpHiCABC.yaml](/get_model/config/model/GETRegionFinetuneExpHiCABC.yaml#L43-L65), [model.py](/get_model/model/model.py#L102-L149), [model.py](/get_model/model/model.py#L160-L197)

## Hydra Interpolation Reference

The YAML configs make heavy use of Hydra's **interpolation** syntax—`${path.to.value}`—to avoid duplicating values. This is not string substitution; Hydra resolves these references at compose time, so changing one value propagates everywhere.

| Interpolation | Found In | Resolves To |
|---|---|---|
| `${model.cfg.embed_dim}` | `region_embed`, `encoder`, `head_exp`, `mask_token` | The top-level `embed_dim` (768) |
| `${model.cfg.num_heads}` | `encoder` | The top-level `num_heads` (12) |
| `${model.cfg.num_layers}` | `encoder` | The top-level `num_layers` (12) |
| `${model.cfg.num_motif}` | `region_embed`, `output_dim` (pretrain) | The top-level `num_motif` (283) |
| `${model.cfg.num_regions}` | `region_embed` | The top-level `num_regions` (900/200) |
| `${model.cfg.output_dim}` | `head_exp`, `head_hic` | The top-level `output_dim` |
| `${model.cfg.dropout}` | `encoder.drop_path_rate` | The top-level `dropout` (0.1) |
| `${model.cfg.flash_attn}` | `encoder` | The top-level `flash_attn` |
| `${machine.output_dir}` | Top-level configs | Path from machine YAML |
| `${run.project_name}` | `hydra.job.name` | The project name string |

This means you typically only need to change the top-level values under `model.cfg`—all sub-modules automatically follow. For example, changing `embed_dim: 512` in `GETRegionFinetune.yaml` will propagate to `region_embed.embed_dim`, `encoder.embed_dim`, `head_exp.embed_dim`, and `mask_token.embed_dim` without any other edits.

Sources: [GETRegionFinetune.yaml](/get_model/config/model/GETRegionFinetune.yaml#L1-L45), [pretrain_tutorial.yaml](/get_model/config/pretrain_tutorial.yaml#L57-L61)

## Variant Comparison: Choosing the Right Config

The following decision flowchart helps you select the correct model YAML for your task:

```mermaid
flowchart TD
    A[What is your goal?] --> B{Pretraining or Fine-tuning?}
    B -->|Pretrain| C[GETRegionPretrain.yaml]
    B -->|Fine-tune| D{What to predict?}
    D -->|Gene Expression| E{Need positional encoding?}
    E -->|No| F[GETRegionFinetune.yaml]
    E -->|Yes| G[GETRegionFinetunePositional.yaml]
    D -->|ATAC Signal only| H[GETRegionFinetuneATAC.yaml]
    D -->|Hi-C Contacts| I{With distance prior?}
    I -->|No| J[GETRegionFinetuneHiC.yaml]
    I -->|Yes, OE| K[GETRegionFinetuneHiCOE.yaml]
    D -->|Expression + Hi-C + ABC| L[GETRegionFinetuneExpHiCABC.yaml]
    D -->|Baseline comparison| M{Transformer or MLP?}
    M -->|Distance-only baseline| N[DistanceContactMap.yaml]
    M -->|MLP baseline| O[MLPRegionFinetune.yaml]
```

### Side-by-Side Parameter Differences

The table below highlights how the same core parameters differ across the most commonly used configs:

| Parameter | Pretrain | Finetune | FinetuneATAC | FinetuneHiCOE | MLP |
|---|---|---|---|---|---|
| `num_regions` | 900 | 900 | 200 | 200 | — |
| `num_motif` | 283 | 283 | 283 | 284 | 283 |
| `embed_dim` | 768 | 768 | 768 | 768 | — |
| `num_layers` | 12 | 12 | 12 | 12 | — |
| `num_heads` | 12 | 12 | 12 | 12 | — |
| `output_dim` | 283 (=num_motif) | 2 | 1 | 2 | 2 |
| Prediction head | `head_mask` | `head_exp` | `head_exp` | `header_hic` | — |
| Loss function | MSE | PoissonNLL | PoissonNLL | MSE | PoissonNLL |
| Loss component name | `masked` | `exp` | `atpm` | `hic` | `exp` |
| `distance_contact_map` | — | — | — | `freezed: true` | — |
| `input_dim` (MLP only) | — | — | — | — | 283 |

Sources: [GETRegionPretrain.yaml](/get_model/config/model/GETRegionPretrain.yaml#L1-L41), [GETRegionFinetune.yaml](/get_model/config/model/GETRegionFinetune.yaml#L1-L45), [GETRegionFinetuneATAC.yaml](/get_model/config/model/GETRegionFinetuneATAC.yaml#L1-L45), [GETRegionFinetuneHiCOE.yaml](/get_model/config/model/GETRegionFinetuneHiCOE.yaml#L1-L45), [MLPRegionFinetune.yaml](/get_model/config/model/MLPRegionFinetune.yaml#L1-L18)

## Minimal Config for Common Scenarios

### Scenario 1: Fine-tune on a New Cell Type

Start from `finetune_tutorial_pbmc.yaml` as a template. The key fields you must change:

```yaml
dataset:
  zarr_path: ./your_data.zarr          # Your preprocessed Zarr dataset
  celltypes: 'your_cell_type'           # Comma-separated cell type names
  num_region_per_sample: 200            # Adjust based on data size
  quantitative_atac: true               # true = use ATAC values; false = binarize

model:                                  # Selected via defaults, but override if needed:
  cfg:
    output_dim: 2                       # Match your label dimension
    num_regions: 200                    # Match dataset.num_region_per_sample

finetune:
  use_lora: true                        # Recommended for limited data
  layers_with_lora: ['region_embed', 'encoder']
  checkpoint: "/path/to/pretrained.ckpt"
```

### Scenario 2: Pretrain from Scratch

Use `pretrain_tutorial.yaml` as template. The critical pretrain-specific settings:

```yaml
dataset:
  mask_ratio: 0.5                       # Fraction of regions to mask for prediction

model:                                  # GETRegionPretrain selected via defaults
  cfg:
    output_dim: ${model.cfg.num_motif}  # Must reconstruct the motif vector
    num_regions: 200                    # Match your data

training:
  epochs: 100
  warmup_epochs: 1
```

Sources: [finetune_tutorial_pbmc.yaml](/get_model/config/finetune_tutorial_pbmc.yaml#L1-L64), [pretrain_tutorial.yaml](/get_model/config/pretrain_tutorial.yaml#L1-L62)

## Relationship to Dataclass Schemas

The YAML files are not free-form—they are validated against Python dataclass schemas defined in two places:

1. **`config.py`** defines the top-level config structure (`RegionZarrConfig`, `FinetuneConfig`, `TrainingConfig`, etc.). These schemas are registered with Hydra's `ConfigStore` so that the `defaults` composition system works correctly.

2. **`model.py`** defines the model-level config dataclasses (`GETRegionPretrainModelConfig`, `GETRegionFinetuneModelConfig`, etc.). Each dataclass field has a type annotation and a default value. The YAML's `cfg` block must conform to these fields.

For example, `GETRegionPretrainModelConfig` in `model.py` declares:

```python
@dataclass
class GETRegionPretrainModelConfig(BaseGETModelConfig):
    region_embed: RegionEmbedConfig = field(default_factory=RegionEmbedConfig)
    encoder: EncoderConfig = field(default_factory=EncoderConfig)
    head_mask: dict = field(default_factory=lambda: {'in_features': 768, 'out_features': 283})
    mask_token: dict = field(default_factory=lambda: {'embed_dim': 768, 'std': 0.02})
```

This means the YAML's `cfg` section for `GETRegionPretrain` must contain exactly `region_embed`, `encoder`, `head_mask`, and `mask_token` sub-blocks, plus any fields inherited from `BaseGETModelConfig` (which adds `loss` and `metrics`). The YAML also includes top-level parameters like `num_regions` and `embed_dim` because `BaseGETModelConfig` does not enforce them—they are read dynamically by the model class.

Sources: [config.py](/get_model/config/config.py#L42-L55), [config.py](/get_model/config/config.py#L459-L467), [model.py](/get_model/model/model.py#L490-L497), [model.py](/get_model/model/model.py#L200-L204)

## Where to Go Next

Now that you understand the YAML structure and every parameter's role, here are the logical next steps:

- **To see how the Hydra composition system assembles these YAML files at runtime**, read [Hydra Configuration System](13-hydra-configuration-system).
- **To understand how the training loop actually consumes these configs**, read [Lightning Training Loop and Run Entry](15-lightning-training-loop-and-run-entry).
- **To start fine-tuning with a hands-on walkthrough**, read [LoRA Fine-Tuning Workflow](9-lora-fine-tuning-workflow).
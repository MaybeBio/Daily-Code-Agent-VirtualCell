

The GET framework is engineered for extensibility at every layer—from nucleotide-level motif scanning to multi-task prediction heads. This page provides the architectural blueprints, concrete patterns, and integration contracts required to create custom model variants that slot seamlessly into the existing training, inference, and configuration pipelines. Mastery of three interlocking systems is essential: the **BaseModule/BaseGETModel class hierarchy**, the **Hydra-driven config dataclass pattern**, and the **composable head/encoder architecture** that lets you mix and match components without modifying the framework core.

## Class Hierarchy and Extension Contracts

The entire model zoo is built atop two abstract base classes that define the lifecycle hooks every variant must implement. Understanding these contracts is the prerequisite to any extension work.

```mermaid
classDiagram
    class BaseModule {
        +cfg: BaseConfig
        +freeze_parameters()
        +generate_dummy_data()
        +forward(x)
        +test(device)
    }
    class BaseGETModel {
        +loss: GETLoss
        +metrics: RegressionMetrics
        +get_input(batch)
        +forward(batch)
        +before_loss(output, batch)
        +after_loss(loss)
        +freeze_layers(patterns, invert_match)
        +get_layer(name)
        +get_layer_names()
        +no_weight_decay()
    }
    class GETPretrain
    class GETFinetune
    class GETRegionFinetune
    class GETRegionFinetuneExpHiCABC
    class MLPRegionFinetune

    BaseModule <|-- BaseGETModel
    BaseGETModel <|-- GETPretrain
    BaseGETModel <|-- GETFinetune
    BaseGETModel <|-- GETRegionFinetune
    BaseGETModel <|-- GETRegionFinetuneExpHiCABC
    BaseGETModel <|-- MLPRegionFinetune
    GETFinetune <|-- GETFinetuneGBM
    GETPretrain <|-- GETPretrainMaxNorm
    GETFinetune <|-- GETFinetuneMaxNorm
    GETRegionFinetune <|-- GETRegionFinetunePositional
    GETRegionFinetune <|-- MLPRegionFinetune
```

**BaseModule** (`get_model.model.modules`) is the foundational building block for every composable component—MotifScanner, RegionEmbed, SplitPool, and every prediction head inherit from it. It enforces three contracts: a `cfg` attribute bound to a corresponding `BaseConfig` dataclass, a `generate_dummy_data()` method for smoke-testing, and a `freeze_parameters()` method that supports both blanket freezing and pattern-matched selective freezing via the `freezed` config field. When `freezed` is a string, only parameters whose names contain that string are frozen; when `True`, all parameters freeze.

**BaseGETModel** (`get_model.model.model`) extends BaseModule to become the top-level model container. It adds the training-critical lifecycle: `get_input(batch)` extracts relevant tensors from a data batch, `forward(...)` implements the computational graph, `before_loss(output, batch)` maps raw outputs and batch data into the `{name: tensor}` dictionaries that `GETLoss` expects, and `after_loss(loss)` aggregates multi-component losses into a scalar. The `freeze_layers(patterns_to_freeze, invert_match)` method provides pattern-based freezing at the model level—when `invert_match=True`, matched layers stay trainable while everything else freezes, which is the standard pattern for fine-tuning heads while freezing the encoder.

> [!TIP]
> The `before_loss` → `GETLoss` → `after_loss` pipeline is the critical integration point for new variants. `GETLoss.forward()` expects `pred` and `obs` to be dictionaries with matching keys. Each key maps to a `(loss_fn, weight)` pair registered in the loss config. Return mismatched keys and your variant will crash at the first training step—not at initialization.

Sources: [modules.py](get_model/model/modules.py#L30-L79), [model.py](get_model/model/model.py#L200-L291)

## The Config-Dataclass Pattern and Hydra Instantiation

Every module in GET follows a strict pairing: a `@dataclass` configuration class and its corresponding module class. The config dataclass specifies all hyperparameters with defaults, and the `_target_` field tells Hydra's `instantiate()` which class to construct. This pattern is what makes the entire system configurable from YAML without touching Python code.

The config hierarchy mirrors the model hierarchy:

| Config Class | Module Class | Role |
|---|---|---|
| `BaseConfig` | `BaseModule` | Root config with `freezed` param |
| `MotifScannerConfig` | `MotifScanner` | PWM convolution hyperparams |
| `ATACSplitPoolConfig` | `ATACSplitPool` | ATAC-weighted pooling params |
| `RegionEmbedConfig` | `RegionEmbed` | Feature→embedding projection |
| `EncoderConfig` | `GETTransformer` | Transformer encoder architecture |
| `ExpressionHeadConfig` | `ExpressionHead` | Expression prediction head |
| `HiCHeadConfig` | `HiCHead` | Contact map via outer product |
| `ContactMapHeadConfig` | `ContactMapHead` | ResNet contact map from distance |
| `LossConfig` | `GETLoss` | Multi-component loss with weights |
| `MetricsConfig` | `RegressionMetrics` | Per-target metric registry |

A top-level model config nests these sub-configs using `dataclasses.field(default_factory=...)`. For example, `GETFinetuneModelConfig` composes `MotifScannerConfig`, `ATACSplitPoolConfig`, `RegionEmbedConfig`, `EncoderConfig`, and `ExpressionHeadConfig`. The YAML config then overrides any nested field using Hydra's `${model.cfg.embed_dim}` interpolation syntax, ensuring consistency across components without duplication.

The YAML instantiation path is straightforward. The `_target_` field in the YAML's `model:` block points to the fully-qualified class name:

```yaml
model:
  _target_: get_model.model.model.GETRegionFinetune
  cfg:
    embed_dim: 768
    region_embed:
      num_features: 283
      embed_dim: ${model.cfg.embed_dim}
    encoder:
      num_heads: ${model.cfg.num_heads}
      embed_dim: ${model.cfg.embed_dim}
    head_exp:
      embed_dim: ${model.cfg.embed_dim}
      output_dim: 2
```

When Hydra resolves this config, `instantiate(cfg)` recursively constructs the model with all nested sub-modules, each receiving their own config dataclass. This means a new model variant needs only: (1) a config dataclass, (2) a model class, and (3) a YAML file—no registration boilerplate required.

Sources: [model.py](get_model/model/model.py#L293-L398), [GETRegionFinetune.yaml](get_model/config/model/GETRegionFinetune.yaml#L1-L45)

## Existing Model Variant Catalog

The codebase already demonstrates several distinct extension strategies. Studying these patterns reveals the three primary axes of variation: **input modality** (nucleotide sequence vs. pre-computed region motifs), **encoder architecture** (vanilla transformer vs. contact-map-augmented vs. axial-attention), and **prediction heads** (single expression vs. multi-task with Hi-C/ABC).

| Model Variant | Input | Encoder | Heads | Extension Strategy |
|---|---|---|---|---|
| `GETPretrain` | Sequence + ATAC | `GETTransformer` | Masked prediction | Base pretraining model |
| `GETPretrainMaxNorm` | Sequence + ATAC | `GETTransformer` | Masked prediction | Subclass swap: `ATACSplitPoolMaxNorm` |
| `GETFinetune` | Sequence + ATAC | `GETTransformer` | Expression | Pretrain→finetune, new head |
| `GETFinetuneGBM` | Sequence + ATAC | `GETTransformer` | Expression + ATAC | Multi-head via subclass |
| `GETRegionPretrain` | Region motifs | `GETTransformer` | Masked prediction | Different input pipeline, cls_token |
| `GETRegionFinetune` | Region motifs | `GETTransformer` | Expression | Region-based fine-tuning |
| `GETRegionFinetunePositional` | Region motifs | `GETTransformer` | Expression | Adds `AbsolutePositionalEncoding` |
| `MLPRegionFinetune` | Region motifs | None (MLP) | Expression | Replaces transformer with MLP |
| `GETRegionFinetuneATAC` | Region motifs | `GETTransformer` | ATAC (aTPM) | Different head + input masking |
| `GETRegionFinetuneHiC` | Region motifs | `GETTransformer` | Hi-C (outer product) | Swaps head type entirely |
| `GETRegionFinetuneExpHiCABC` | Region motifs + distance | `GETTransformerWithContactMap` | Exp + Hi-C + ABC | Multi-task with contact-augmented encoder |
| `GETRegionFinetuneExpHiCAxial` | Region motifs + distance | `GETTransformerWithContactMapAxial` | Exp + Hi-C | Axial attention for scalability |
| `GETRegionFinetuneHiCOE` | Region motifs + distance + peak length | `GETTransformerWithContactMapOE` | Hi-C only | Contact-map encoder variant |
| `DistanceContactMap` | Distance map only | None (Conv2d) | Contact map | Standalone baseline model |
| `GETChrombpNetBias` | Sequence | Dilated conv tower | aTPM + profile | ChromBPNet-style bias model |
| `GETNucleotideMotifAdaptor` | Sequence + ATAC | None (Conv1d) | Motif reconstruction | Adaptor bridging nucleotide→region |

Sources: [model.py](get_model/model/model.py#L316-L500), [model.py](get_model/model/model.py#L545-L742), [model.py](get_model/model/model.py#L808-L1004), [model.py](get_model/model/model.py#L1009-L1121), [model.py](get_model/model/model.py#L1123-L1195)

## Extension Strategy 1: Subclass with Component Swap

The simplest extension—demonstrated by `GETPretrainMaxNorm` and `GETFinetuneMaxNorm`—swaps a single component in an existing model by subclassing and overriding the component initialization. The pattern is minimal: create a new config that replaces one sub-config field, then override `__init__` to instantiate the replacement component.

```python
# Config: replace ATACSplitPoolConfig with ATACSplitPoolMaxNormConfig
@dataclass
class GETPretrainMaxNormModelConfig(GETPretrainModelConfig):
    atac_attention: ATACSplitPoolMaxNormConfig = field(
        default_factory=ATACSplitPoolMaxNormConfig)

# Model: swap the component after super().__init__()
class GETPretrainMaxNorm(GETPretrain):
    def __init__(self, cfg: GETPretrainMaxNormModelConfig):
        super().__init__(cfg)
        self.atac_attention = ATACSplitPoolMaxNorm(cfg.atac_attention)
```

The key insight is that `super().__init__(cfg)` already builds the base model with the default component, then the subclass immediately replaces it. Since `forward()` references `self.atac_attention` by attribute name, the swap is transparent to the computational graph. This pattern works cleanly when the replacement component has an identical `forward()` signature.

The `GETFinetuneGBM` variant demonstrates a different flavor of this strategy: **adding** a component rather than replacing one. It extends `GETFinetune` by adding an `ATACHead` and overriding `forward()` to produce a multi-task output `(exp, atac)`. The corresponding `before_loss()` then maps both outputs into the loss dictionary.

Sources: [model.py](get_model/model/model.py#L374-L384), [model.py](get_model/model/model.py#L450-L476)

## Extension Strategy 2: Encoder Architecture Variation

When the extension requires a fundamentally different attention mechanism, the encoder itself becomes the extension point. The codebase provides three encoder variants—`GETTransformer`, `GETTransformerWithContactMap`, and `GETTransformerWithContactMapAxial`—each supporting different structural biases.

```mermaid
flowchart TD
    A[Region Embeddings] --> B{Encoder Choice}
    B --> C[GETTransformer]
    B --> D[GETTransformerWithContactMap]
    B --> E[GETTransformerWithContactMapAxial]
    B --> F[GETTransformerWithContactMapOE]
    
    C --> G[Standard self-attention]
    D --> H[Self-attention + distance map fusion]
    E --> I[Axial attention + distance map]
    F --> J[Outer product + distance map]
    
    G --> K[Expression Head]
    H --> L[Expression + Hi-C/ABC Heads]
    I --> M[Expression + Hi-C Head]
    J --> N[Hi-C Head Only]
```

The `GETRegionFinetuneExpHiCABC` model exemplifies this pattern. It uses `GETTransformerWithContactMap` which fuses a genomic distance map into the transformer's attention computation, then projects the resulting pairwise representation through `ContactMapHead` modules. The model config declares both the specialized encoder and the additional heads:

```python
@dataclass
class GETRegionFinetuneExpHiCABCConfig(BaseGETModelConfig):
    region_embed: RegionEmbedConfig = field(default_factory=RegionEmbedConfig)
    encoder: EncoderConfig = field(default_factory=EncoderConfig)
    head_exp: ExpressionHeadConfig = field(default_factory=ExpressionHeadConfig)
    header_hic: ContactMapHeadConfig = field(default_factory=ContactMapHeadConfig)
    header_abc: ContactMapHeadConfig = field(default_factory=ContactMapHeadConfig)
    distance_contact_map: DistanceContactHeadConfig = field(default_factory=DistanceContactHeadConfig)
```

The `get_input()` method computes the distance map from peak coordinates, the `forward()` passes both region embeddings and distance maps through the contact-augmented encoder, and `before_loss()` handles the conditional logic for real vs. distance-imputed Hi-C targets. This tripartite override—`get_input`, `forward`, `before_loss`—is the standard template for encoder-level extensions.

> [!TIP]
> When extending with a contact-map encoder, the `distance_contact_map` sub-module is typically frozen (`freezed: true` in YAML) and used as a fallback target when real Hi-C data is unavailable. The `before_loss()` method checks `batch['hic_matrix']` shape to decide whether to use real observations or the distance-based approximation. This dual-target pattern prevents NaN losses in data-sparse regimes.

Sources: [model.py](get_model/model/model.py#L808-L912), [transformer.py](get_model/model/transformer.py#L1-L200)

## Extension Strategy 3: Custom Prediction Heads

Adding a new prediction head is the most common extension for domain-specific tasks. The framework provides a gallery of head implementations that serve as templates:

| Head | Architecture | Output Shape | Activation | Use Case |
|---|---|---|---|---|
| `ExpressionHead` | `nn.Linear` | `(B, N, output_dim)` | Softplus | Gene expression |
| `ATACHead` | Linear→GELU→Drop→Linear→Drop | `(B, N, 1)` | None | Chromatin accessibility |
| `HiCHead` | `OuterProductMean` | `(B, N, N, 1)` | None | Pairwise contact |
| `ContactMapHead` | ResNet (4×Conv2d) | `(B, N, N, 1)` | Softplus | Distance→contact refinement |
| `DistanceContactHead` | ResNet (3×Conv2d) | `(B, N, N, 1)` | Softplus | Distance baseline |

To create a custom head, implement a new `BaseModule` subclass with its paired config dataclass. The contract requires: (1) a config dataclass inheriting from `BaseConfig`, (2) an `_target_` field for Hydra instantiation, and (3) a `forward()` method whose output shape matches what your `before_loss()` expects. For example, a custom classification head:

```python
@dataclass
class ClassificationHeadConfig(BaseConfig):
    _target_: str = "get_model.model.modules.ClassificationHeadConfig"
    embed_dim: int = 768
    num_classes: int = 10
    drop: float = 0.1

class ClassificationHead(BaseModule):
    def __init__(self, cfg: ClassificationHeadConfig):
        super().__init__(cfg)
        self.head = nn.Sequential(
            nn.Linear(cfg.embed_dim, cfg.embed_dim // 2),
            nn.GELU(),
            nn.Dropout(cfg.drop),
            nn.Linear(cfg.embed_dim // 2, cfg.num_classes),
        )

    def forward(self, x):
        return self.head(x)  # (B, N, num_classes) logits
```

Then compose it into a model variant by declaring it in the model config and wiring it in `forward()` and `before_loss()`. The loss config in YAML registers the corresponding loss function with its weight:

```yaml
loss:
  components:
    classification:
      _target_: torch.nn.CrossEntropyLoss
  weights:
    classification: 1.0
```

Sources: [modules.py](get_model/model/modules.py#L227-L294), [modules.py](get_model/model/modules.py#L349-L431), [GETRegionFinetuneExpHiCABC.yaml](get_model/config/model/GETRegionFinetuneExpHiCABC.yaml#L43-L60)

## Extension Strategy 4: Alternative Input Pipelines

The most architecturally significant extensions alter the input modality—moving from nucleotide-level sequence processing to region-level motif features, or adding auxiliary inputs like distance maps. The codebase demonstrates two distinct input paradigms:

**Nucleotide-level models** (`GETPretrain`, `GETFinetune`, `GETChrombpNetBias`) begin with raw one-hot sequence, pass it through `MotifScanner` for PWM-based convolution, then through `ATACSplitPool` (or `ConvPool`) for ATAC-weighted pooling into region-level representations. The `get_input()` method extracts `sample_peak_sequence`, `sample_track`, `chunk_size`, `n_peaks`, and `motif_mean_std`.

**Region-level models** (`GETRegionPretrain`, `GETRegionFinetune`, and all Hi-C variants) bypass the motif scanner entirely, accepting pre-computed region motif features directly. Their `get_input()` extracts `region_motif` and optionally `peak_coord` for distance computation. The `GETRegionFinetuneATAC` variant demonstrates input manipulation within `get_input()`—it sets the last feature dimension to 1 (binary ATAC) via `input[:, :, -1] = 1`, effectively ablating quantitative ATAC signal.

The `MLPRegionFinetune` variant takes this further by replacing the entire transformer encoder with a 3-layer MLP, demonstrating that even the core architectural assumption (transformer encoding) is swappable. It calls `super(GETRegionFinetune, self).__init__(cfg)` to skip the parent's encoder construction and builds its own linear stack instead.

Sources: [model.py](get_model/model/model.py#L330-L371), [model.py](get_model/model/model.py#L563-L598), [model.py](get_model/model/model.py#L627-L650), [model.py](get_model/model/model.py#L670-L676)

## Step-by-Step: Creating a New Model Variant

The following flowchart outlines the complete process for creating and integrating a custom model variant:

```mermaid
flowchart TD
    A[Define Config Dataclass] --> B[Define Model Class]
    B --> C[Implement get_input]
    C --> D[Implement forward]
    D --> E[Implement before_loss]
    E --> F[Implement generate_dummy_data]
    F --> G[Create YAML Config File]
    G --> H[Define Loss Components + Weights]
    H --> I[Define Metrics]
    I --> J[Run Smoke Test with model.test]
    
    style A fill:#2d5986,color:#fff
    style B fill:#2d5986,color:#fff
    style G fill:#86402d,color:#fff
    style J fill:#2d8640,color:#fff
```

**Step 1: Create the config dataclass.** Inherit from `BaseGETModelConfig` and declare all sub-module configs using `field(default_factory=...)`. Any new component needs its own paired config:

```python
@dataclass
class MyCustomModelConfig(BaseGETModelConfig):
    region_embed: RegionEmbedConfig = field(default_factory=RegionEmbedConfig)
    encoder: EncoderConfig = field(default_factory=EncoderConfig)
    head_exp: ExpressionHeadConfig = field(default_factory=ExpressionHeadConfig)
    head_custom: MyCustomHeadConfig = field(default_factory=MyCustomHeadConfig)
    my_hyperparameter: float = 0.5
```

**Step 2: Create the model class.** Inherit from `BaseGETModel`, instantiate all sub-modules in `__init__`, and implement the four lifecycle methods:

```python
class MyCustomModel(BaseGETModel):
    def __init__(self, cfg: MyCustomModelConfig):
        super().__init__(cfg)
        self.region_embed = RegionEmbed(cfg.region_embed)
        self.encoder = GETTransformer(**cfg.encoder)
        self.head_exp = ExpressionHead(cfg.head_exp)
        self.head_custom = MyCustomHead(cfg.head_custom)
        self.apply(self._init_weights)

    def get_input(self, batch):
        return {'region_motif': batch['region_motif']}

    def forward(self, region_motif):
        x = self.region_embed(region_motif)
        x, _ = self.encoder(x)
        exp = F.softplus(self.head_exp(x))
        custom = self.head_custom(x)
        return exp, custom

    def before_loss(self, output, batch):
        exp, custom = output
        pred = {'exp': exp, 'custom': custom}
        obs = {'exp': batch['exp_label'], 'custom': batch['custom_label']}
        return pred, obs

    def generate_dummy_data(self):
        B, R, M = 2, 900, 283
        return {'region_motif': torch.randn(B, R, M).float().abs()}
```

**Step 3: Create the YAML config.** Place it in `get_model/config/model/MyCustomModel.yaml` following the established interpolation pattern:

```yaml
model:
  _target_: get_model.model.model.MyCustomModel
  cfg:
    embed_dim: 768
    region_embed:
      num_features: 283
      embed_dim: ${model.cfg.embed_dim}
    encoder:
      num_heads: 12
      embed_dim: ${model.cfg.embed_dim}
      num_layers: 12
      drop_path_rate: 0.1
      drop_rate: 0
      attn_drop_rate: 0
      flash_attn: false
    head_exp:
      embed_dim: ${model.cfg.embed_dim}
      output_dim: 2
    head_custom:
      embed_dim: ${model.cfg.embed_dim}
      output_dim: 10
    loss:
      components:
        exp:
          _target_: torch.nn.PoissonNLLLoss
          reduction: "mean"
          log_input: False
        custom:
          _target_: torch.nn.MSELoss
      weights:
        exp: 1.0
        custom: 0.5
    metrics:
      components:
        exp: ["pearson", "spearman"]
        custom: ["mse", "r2"]
```

**Step 4: Validate with smoke test.** Every `BaseModule` inherits a `test(device)` method that calls `generate_dummy_data()` and runs a forward pass. Use this to verify tensor shapes flow correctly before integrating with the training loop.

Sources: [model.py](get_model/model/model.py#L200-L291), [modules.py](get_model/model/modules.py#L41-L67), [GETRegionFinetune.yaml](get_model/config/model/GETRegionFinetune.yaml#L1-L45)

## Freezing, LoRA, and Partial Fine-Tuning

The framework provides multiple levels of parameter control for fine-tuning custom variants. Understanding these is critical when your variant loads pretrained weights and you need to control which components update.

**Config-level freezing** is the coarsest mechanism. Every `BaseConfig` has a `freezed: bool | str = False` field. When set on a sub-module's config, that module's `freeze_parameters()` method disables gradients for matching parameters. This is invoked during model construction or manually afterward.

**Model-level pattern freezing** via `freeze_layers(patterns_to_freeze, invert_match)` offers surgical control. The method iterates over `self.named_parameters()` and matches parameter names against a list of string patterns. With `invert_match=False` (default), matched patterns freeze; with `invert_match=True`, matched patterns remain trainable while everything else freezes. Common patterns:

| Goal | `patterns_to_freeze` | `invert_match` | Effect |
|---|---|---|---|
| Freeze encoder, train heads | `['encoder']` | `False` | Only encoder params frozen |
| Train encoder, freeze heads | `['head_exp', 'head_custom']` | `True` | Everything except heads frozen |
| Freeze motif scanner | `['motif_scanner']` | `False` | Only motif scanner frozen |
| Train only LoRA params | `['lora']` | `True` | Only LoRA-adapted params trainable |

**LoRA integration** operates through the `minlora` library, managed by the utility functions in `lora.py`. After applying LoRA parametrizations to the model (via `minlora.add_lora`), the `freeze_layers` method with `invert_match=True` and pattern `['lora']` ensures only the low-rank adapters are updated. Post-training, `merge_lora()` folds the LoRA weights back into the base weights, removing the parametrization overhead for inference. The `extract_lora_weights()` and `extract_finetuned_weights()` functions enable checkpoint surgery—extracting just the adapted weights for distribution or merging with different base checkpoints.

Sources: [modules.py](get_model/model/modules.py#L69-L78), [model.py](get_model/model/model.py#L246-L273), [lora.py](get_model/lora.py#L1-L37)

## Advanced: Nucleotide-to-Region Adaptor Pattern

The `GETNucleotideMotifAdaptor` and `GETNucleotideRegionFinetuneExpHiCAxial` models demonstrate the most complex extension pattern: bridging the nucleotide-level and region-level paradigms by adding convolutional refinement between the motif scanner and the region pooling step. The adaptor inserts `ConvBlock` layers after motif scanning but before pooling, allowing the model to learn local sequence context that the fixed PWM scanner cannot capture.

The `GETNucleotideMotifAdaptor` trains against the `RegionEmbed` output as a reconstruction target (`self.region_embed(batch['region_motif']).detach()`), using the pretrained region embedder as a teacher signal. This distillation-style training bridges the representation gap between nucleotide-derived and pre-computed motif features. The `GETNucleotideRegionFinetuneExpHiCAxial` extends this further by combining the adaptor with the axial-attention contact-map encoder, producing a full nucleotide-to-contact-to-expression pipeline.

This pattern illustrates the composability principle at the heart of the framework: any combination of input processing, encoder architecture, and prediction heads can be assembled by declaring the appropriate sub-modules in the config and wiring them in `forward()`.

Sources: [model.py](get_model/model/model.py#L1320-L1377), [model.py](get_model/model/model.py#L1379-L1499)

## Next Steps

- For the Hydra configuration system that makes all of this work without code changes, see [Hydra Configuration System](13-hydra-configuration-system).
- For the LoRA fine-tuning workflow built on top of these freezing mechanisms, see [LoRA Fine-Tuning Workflow](9-lora-fine-tuning-workflow).
- For the contact-map encoder variants used in Hi-C prediction, see [Hi-C and Contact Map Prediction](18-hi-c-and-contact-map-prediction).
- For perturbation analysis using custom variants, see [Perturbation and Mutation Analysis](17-perturbation-and-mutation-analysis).
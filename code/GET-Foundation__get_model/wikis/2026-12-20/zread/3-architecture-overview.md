

The GET (Gene Expression Transformer) model is a modular, multi-task deep learning framework designed to predict gene expression from chromatin accessibility and DNA sequence features. At its core, GET transforms raw DNA sequences and ATAC-seq signals into regulatory region embeddings, propagates these through a transformer encoder to capture long-range cis-regulatory interactions, and dispatches the resulting representations to task-specific prediction heads. The architecture is deliberately composable: every major stage—motif scanning, region embedding, transformer encoding, and output prediction—is encapsulated as an independent `nn.Module` with its own configuration dataclass, enabling both pretraining via masked prediction and fine-tuning for downstream tasks such as expression regression, Hi-C contact map prediction, and ATAC-seq profile generation.

## System Architecture Diagram

The following diagram illustrates the primary data flow through the GET model. DNA sequence and ATAC-seq track data enter at the top, pass through four sequential processing stages, and exit through task-specific heads. The diagram also shows the two principal model families—the **sequence-level** models (which operate on raw one-hot sequence) and the **region-level** models (which operate on pre-computed motif feature vectors)—highlighting how they share the transformer encoder backbone while differing in their upstream processing.

```mermaid
flowchart TB
    subgraph Input["Input Layer"]
        DNA["DNA One-Hot Sequence<br/>(B, R×L, 4)"]
        ATAC["ATAC-seq Track<br/>(B, R×L)"]
        MOTIF_VEC["Motif Feature Vector<br/>(B, N, M)"]
    end

    subgraph Encoder["Feature Encoding"]
        MS["MotifScanner<br/>Conv1D(4→637, k=29) + ReLU<br/>PWM-initialized, optionally frozen"]
        ATSP["ATACSplitPool<br/>Joint Conv1D + SplitPool<br/>(B, R, 639+161=800)"]
        RE["RegionEmbed<br/>Linear(800→768)"]
        RE2["RegionEmbed<br/>Linear(M→768)"]
    end

    subgraph Transformer["Transformer Encoder"]
        TE["GETTransformer<br/>N× Block(LN→Attn→LN→MLP)<br/>w/ optional Flash Attention<br/>+ stochastic depth"]
        TE_CM["GETTransformerWithContactMap<br/>+ Distance Map Fusion<br/>per-layer outer-sum update"]
    end

    subgraph Heads["Task-Specific Heads"]
        EH["ExpressionHead<br/>Linear(768→D)"]
        AH["ATACHead<br/>Linear→GELU→Linear"]
        HH["HiCHead<br/>OuterProductMean"]
        CMH["ContactMapHead<br/>4-layer Conv2D ResNet"]
        MH["Masked Prediction Head<br/>Linear(768→800)"]
    end

    subgraph Losses["Loss & Metrics"]
        GL["GETLoss<br/>Weighted multi-component loss"]
        RM["RegressionMetrics<br/>Pearson / Spearman / MSE / R²"]
    end

    DNA --> MS
    ATAC --> ATSP
    MS --> ATSP
    ATSP --> RE
    RE --> TE
    MOTIF_VEC --> RE2
    RE2 --> TE
    TE --> EH
    TE --> AH
    TE --> MH
    TE --> TE_CM
    TE_CM --> HH
    TE_CM --> CMH

    EH --> GL
    AH --> GL
    HH --> GL
    CMH --> GL
    MH --> GL
    GL --> RM
```

Sources: [model.py](get_model/model/model.py#L316-L358), [modules.py](get_model/model/modules.py#L129-L217), [transformer.py](get_model/model/transformer.py#L301-L367)

## Core Processing Pipeline

The GET model's forward pass follows a strict four-stage pipeline. Each stage corresponds to a well-defined module boundary with explicit tensor shape contracts, making the architecture both inspectable and extensible.

**Stage 1 — Motif Scanning** converts raw one-hot DNA sequences into position-wise motif hit scores. The `MotifScanner` implements a 1D convolution whose kernels are initialized from a curated PWM database (637 consensus motifs from the Vierstra motif clustering v2.1beta). Critically, the convolution weights can be frozen (`learnable=False`), making this stage act as a deterministic feature extractor, or unfrozen for end-to-end training. The scanner supports reverse-complement aggregation, with a special bidirectional mode for CTCF that preserves separate forward/reverse scores. The output tensor has shape `(B, R×L, num_motif)` where each position encodes the motif match intensity across all scanned PWMs.

**Stage 2 — ATAC-Conditioned Region Pooling** is implemented by `ATACSplitPool`, the architectural component that most distinctly characterizes GET. This module performs a dual-path computation: (a) a `forward_x` path that directly splits and pools the motif scores by peak boundaries using the `SplitPool` mechanism, and (b) a `forward_joint` path that first downsamples both motif and ATAC signals via `MaxPool1d(25)`, then applies a learned 1D convolution over the concatenated `[motif; atac_conv]` features to capture their joint distribution. The two paths are concatenated to form the final region representation of dimension `639 + 161 = 800`, with a log2 transform on the joint features and optional batch normalization.

**Stage 3 — Region Embedding** is a simple linear projection `nn.Linear(num_features, embed_dim)` that maps the 800-dimensional region feature vector into the transformer's embedding space (default 768). This is the boundary between the modality-specific encoding and the modality-agnostic transformer.

**Stage 4 — Transformer Encoding** applies a stack of `Block` modules, each following the pre-norm architecture: `LayerNorm → Multi-Head Attention → DropPath → LayerNorm → MLP → DropPath`, with optional learnable layer-scale parameters (`gamma_1`, `gamma_2`). Stochastic depth is applied via linearly increasing drop-path rates across layers. The transformer supports both standard PyTorch attention and Flash Attention for memory-efficient computation on long sequences.

Sources: [model.py](get_model/model/model.py#L340-L352), [modules.py](get_model/model/modules.py#L839-L964), [modules.py](get_model/model/modules.py#L82-L107), [transformer.py](get_model/model/transformer.py#L180-L257)

## Model Family Hierarchy

GET is not a single model but a family of models organized around a shared base class `BaseGETModel`. The hierarchy reflects two orthogonal design axes: **input modality** (sequence-level vs. region-level) and **training objective** (pretraining vs. fine-tuning). The following table maps each concrete model class to its position in this design space, along with the specific prediction heads it employs.

| Model Class | Input Modality | Objective | Encoder Variant | Prediction Heads |
|---|---|---|---|---|
| `GETPretrain` | Sequence + ATAC | Masked prediction | `GETTransformer` | `head_mask` (Linear 768→800) |
| `GETPretrainMaxNorm` | Sequence + ATAC | Masked prediction | `GETTransformer` | `head_mask` + MaxNorm pooling |
| `GETFinetune` | Sequence + ATAC | Expression | `GETTransformer` | `ExpressionHead` |
| `GETFinetuneGBM` | Sequence + ATAC | Expression + ATAC | `GETTransformer` | `ExpressionHead` + `ATACHead` |
| `GETRegionPretrain` | Motif vector | Masked prediction | `GETTransformer` | `head_mask` (Linear 768→283) + CLS token |
| `GETRegionFinetune` | Motif vector | Expression | `GETTransformer` | `ExpressionHead` + CLS token |
| `GETRegionFinetunePositional` | Motif vector | Expression | `GETTransformer` | `ExpressionHead` + AbsolutePosEnc + CLS token |
| `GETRegionFinetuneHiC` | Motif vector | Hi-C contact | `GETTransformer` | `HiCHead` (OuterProductMean) |
| `GETRegionFinetuneExpHiCABC` | Motif vector + distance | Expression + Hi-C + ABC | `GETTransformerWithContactMap` | `ExpressionHead` + `ContactMapHead` × 2 + CLS token |
| `GETRegionFinetuneHiCOE` | Motif vector + distance | Hi-C | `GETTransformerWithContactMapOE` | `ContactMapHead` + CLS token |
| `GETRegionFinetuneExpHiCAxial` | Motif vector + distance | Expression + Hi-C | `GETTransformerWithContactMapAxial` | `ExpressionHead` + proj_distance + CLS token |
| `GETChrombpNetBias` | Sequence | ATAC profile | None | `ConvPool` (DilatedConv1d + profile header) |
| `MLPRegionFinetune` | Motif vector | Expression | None | 3-layer MLP |

> [!TIP]
> The sequence-level models (`GETPretrain`, `GETFinetune`) use `MotifScanner → ATACSplitPool → RegionEmbed` as their upstream pipeline, while region-level models (`GETRegionPretrain`, `GETRegionFinetune`) accept pre-computed motif vectors directly and use only `RegionEmbed`. This distinction is critical for understanding the computational cost: sequence-level models perform the expensive Conv1D motif scan on every forward pass, while region-level models amortize this cost in a preprocessing step.

Sources: [model.py](get_model/model/model.py#L316-L448), [model.py](get_model/model/model.py#L499-L698), [model.py](get_model/model/model.py#L822-L912), [model.py](get_model/model/model.py#L1129-L1195)

## Transformer Encoder Variants

The `GETTransformer` serves as the backbone encoder across all model variants, but three specialized subclasses extend it to incorporate genomic distance information for contact map prediction tasks. Each variant introduces a different strategy for fusing the pairwise distance map with the region-level embeddings.

The base `GETTransformer` is a standard pre-norm transformer: it stacks `num_layers` `Block` modules, applies a final `LayerNorm`, and optionally computes mean pooling across positions. It supports attention masking (for variable-length peak padding) and attention bias injection.

`GETTransformerWithContactMap` performs **incremental per-layer fusion**: after each transformer block, it computes an outer sum of the region embeddings (`x[:, 1:].unsqueeze(2) + x[:, :-1].unsqueeze(1)`) and adds it to the running distance map with stop-gradient on the embeddings. The distance map is thus progressively refined by each layer's representation, while gradients flow only from the distance map back through the transformer—not from the distance map into the embeddings. This creates a feedback loop where the distance map accumulates pairwise structural information at each depth level.

`GETTransformerWithContactMapOE` takes a simpler **post-hoc fusion** approach: it runs the transformer blocks without any distance map interaction, then computes a single outer sum of the final normalized embeddings and concatenates it with the original distance map along the feature dimension, producing a `(B, R, R, embed_dim+1)` tensor for the downstream `ContactMapHead`.

`GETTransformerWithContactMapAxial` implements the most sophisticated fusion: every other transformer block triggers an outer-sum update to the distance map (similar to `WithContactMap`), but additionally applies **axial attention** to the distance map itself via `PairedBlock` modules (which perform 2D axial attention on the N×N contact matrix). This allows the distance map representation to self-attend along rows and columns, capturing higher-order chromatin interaction patterns.

Sources: [transformer.py](get_model/model/transformer.py#L301-L367), [transformer.py](get_model/model/transformer.py#L370-L427), [transformer.py](get_model/model/transformer.py#L429-L489), [transformer.py](get_model/model/transformer.py#L492-L568)

## Prediction Heads and Loss Architecture

Each model variant terminates in one or more task-specific prediction heads, and the `GETLoss` framework provides a unified mechanism for combining their losses. The `GETLoss` module stores a dictionary mapping loss names to `(loss_fn, weight)` pairs; during `forward`, it computes each component loss independently and returns them as a named dictionary. The `BaseGETModel.after_loss` method then sums all component losses into a single scalar for the optimizer.

The pretraining objective uses a **masked region prediction** scheme: a learnable `mask_token` parameter replaces randomly selected region embeddings, and the `head_mask` (a simple linear layer) predicts the original (unmasked) region features from the transformer output. The loss is applied only at masked positions via element-wise multiplication with the `loss_mask` tensor. Two specialized loss functions support this: `MNLLLoss` (multinomial negative log-likelihood for count distributions) and `log1pMSELoss` (MSE on log-transformed counts).

For fine-tuning, the `ExpressionHead` applies a linear projection (with small weight initialization via `trunc_normal_` scaled by 0.001) followed by `F.softplus` to ensure non-negative expression predictions. The `ATACHead` adds a hidden layer with GELU activation and dropout. The `HiCHead` uses an `OuterProductMean` module that computes pairwise outer products of region embeddings to produce an N×N contact matrix. The `ContactMapHead` applies a 4-layer Conv2D ResNet with residual connections to refine distance maps into contact predictions.

> [!TIP]
> The `GETLoss` design with named components and per-component weights enables granular control over multi-task training. You can freeze individual loss components via `freeze_component(name)` which sets the weight to zero without removing the computation—useful for curriculum-style training where you gradually introduce loss terms.

Sources: [model.py](get_model/model/model.py#L125-L157), [model.py](get_model/model/model.py#L25-L99), [model.py](get_model/model/model.py#L340-L358), [modules.py](get_model/model/modules.py#L239-L294), [modules.py](get_model/model/modules.py#L297-L374), [modules.py](get_model/model/modules.py#L390-L431)

## Position Encoding Strategies

GET provides two position encoding strategies that can be composed with region-level models. `AbsolutePositionalEncoding` implements the standard sinusoidal encoding from "Attention Is All You Need," applied additively to the region embeddings before transformer encoding. `CTCFPositionalEncoding` is a domain-specific alternative that uses CTCF motif positional information as the positional signal: it takes a multi-level CTCF position tensor of shape `(B, N, 5)` and generates sinusoidal embeddings for each level, then averages them. This encodes the relative position of CTCF binding sites—a biologically motivated structural signal that replaces the arbitrary sequential position with functional chromatin boundary information. The region-level models that use a CLS token prepend it before the region sequence, following the BERT-style convention for gathering a global representation.

Sources: [position_encoding.py](get_model/model/position_encoding.py#L1-L60), [model.py](get_model/model/model.py#L592-L618)

## Training Infrastructure

The `LitModel` class wraps the configurable GET model as a PyTorch Lightning module, handling the full training lifecycle. Model construction is delegated to Hydra's `instantiate` mechanism, which builds the model from the YAML configuration hierarchy. The fine-tuning workflow supports four scenarios for checkpoint loading: (1) loading a plain checkpoint without LoRA, (2) loading a LoRA-containing checkpoint with `use_lora=True`, (3) adding LoRA to a plain checkpoint when `use_lora=True`, and (4) rejecting a LoRA checkpoint when `use_lora=False`. LoRA is applied via the `minlora` library, targeting `nn.Linear` layers with rank 8 and `nn.Conv2d` layers with rank 4. The `lora.py` utility module provides standalone CLI commands for extracting, loading, and merging LoRA weights—enabling a workflow where fine-tuned LoRA adapters can be distributed separately from the base model weights.

Sources: [run.py](get_model/run.py#L103-L199), [lora.py](get_model/lora.py#L1-L38)

## What to Read Next

Now that you understand the overall architecture, the following pages provide deep dives into each component:

- **[Motif Scanner and PWM Encoding](4-motif-scanner-and-pwm-encoding)** — How PWM priors are parsed, converted to Conv1D kernels, and optionally fine-tuned
- **[Region Embedding and ATAC Attention](5-region-embedding-and-atac-attention)** — The dual-path ATACSplitPool mechanism and its pooling strategies
- **[Transformer Encoder with Flash Attention](6-transformer-encoder-with-flash-attention)** — Block architecture, attention variants, and distance map fusion
- **[Pretraining with Masked Prediction](8-pretraining-with-masked-prediction)** — The masked region prediction objective in detail
- **[LoRA Fine-Tuning Workflow](9-lora-fine-tuning-workflow)** — Practical LoRA adapter management and multi-scenario checkpoint loading
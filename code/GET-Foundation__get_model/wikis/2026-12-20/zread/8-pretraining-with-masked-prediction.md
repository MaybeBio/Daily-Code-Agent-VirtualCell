

The GET model's pretraining stage employs a **masked region prediction** objective—conceptually analogous to Masked Language Modeling in BERT, but operating at the level of regulatory region embeddings rather than tokens. During pretraining, a subset of region representations is replaced with a learnable mask token, and the model must reconstruct the original region features from the unmasked context. This self-supervised objective forces the Transformer encoder to learn meaningful cross-region dependencies that later transfer to downstream tasks like gene expression prediction and chromatin contact forecasting.

## The Masked Prediction Principle

The core idea is deceptively simple: hide parts of the input, then predict what was hidden. In GET, the "parts" are entire regulatory region embeddings—each representing a genomic interval characterized by its motif composition and ATAC signal. By masking some fraction of these regions and requiring the model to recover their original feature vectors, the encoder learns to reason about the regulatory grammar of the genome: which motifs co-occur, which regions are functionally linked, and how chromatin accessibility patterns correlate across neighboring loci.

Two pretraining architectures implement this principle, differing in how the input representation is constructed before masking occurs:

| Aspect | `GETPretrain` | `GETRegionPretrain` |
|---|---|---|
| **Input** | Raw one-hot DNA sequence + ATAC signal tracks | Pre-computed motif-by-region matrix |
| **Upstream modules** | `MotifScanner` → `ATACSplitPool` → `RegionEmbed` | `RegionEmbed` only |
| **Mask application** | After `RegionEmbed`, before `Encoder` | After `RegionEmbed`, before `Encoder` |
| **[CLS] token** | None | Learnable `cls_token` prepended |
| **Loss target** | Full embedding at masked positions (`x_original * loss_mask`) | Motif features at masked positions (`region_motif[loss_mask]`) |
| **Config YAML** | Not in repo (programmatic) | `GETRegionPretrain.yaml` |

The `GETPretrain` variant is the full pipeline that processes raw sequence through motif scanning and ATAC-weighted pooling before applying the mask, making it suitable for end-to-end pretraining from genomic sequence. The `GETRegionPretrain` variant operates on pre-extracted motif features stored in Zarr datasets, trading end-to-end differentiability for computational efficiency during large-scale pretraining.

Sources: [model.py](get_model/model/model.py#L316-L372), [model.py](get_model/model/model.py#L490-L542), [GETRegionPretrain.yaml](get_model/config/model/GETRegionPretrain.yaml#L1-L41)

## Architecture and Forward Pass

The following diagram illustrates the masked prediction data flow through the `GETPretrain` model:

```mermaid
flowchart TD
    A["sample_peak_sequence<br/>(B, R×L, 4)"] --> B["MotifScanner"]
    C["sample_track<br/>(B, R×L)"] --> D["ATACSplitPool"]
    B --> D
    D --> E["x_original<br/>(B, R, num_motif)"]
    E --> F["RegionEmbed"]
    F --> G["x<br/>(B, R, embed_dim)"]
    
    H["loss_mask<br/>(B, R, 1)"] --> I["Mask Token Injection<br/>x = x·(1-w) + mask_token·w"]
    G --> I
    J["mask_token<br/>(1, 1, embed_dim)<br/>learnable"] --> I
    
    I --> K["GETTransformer Encoder<br/>(12 layers)"]
    K --> L["head_mask<br/>Linear(768 → 283)"]
    L --> M["x_masked<br/>(predicted features)"]
    
    E --> N["before_loss:<br/>pred = x_masked · loss_mask<br/>obs = x_original · loss_mask"]
    M --> N
```

The forward pass of `GETPretrain` proceeds through five stages. First, the **MotifScanner** converts one-hot DNA sequences into motif hit scores. Second, **ATACSplitPool** aggregates motif scores per peak region, weighted by ATAC signal intensity, producing `x_original`. Third, **RegionEmbed** projects the motif-level features into the embedding dimension. Fourth, the **mask is applied** by blending the original embedding with a learnable `mask_token` according to the binary `loss_mask`. Finally, the **Transformer encoder** processes the partially masked sequence, and a linear **head_mask** projects the output back to the motif feature dimension for reconstruction.

The critical mask injection step is a smooth interpolation: `x = x * (1 - w) + mask_token * w`, where `w` is the binary loss mask broadcast across the embedding dimension. At masked positions (`w=1`), the embedding is entirely replaced by the learned mask token; at unmasked positions (`w=0`), the original embedding passes through unchanged.

Sources: [model.py](get_model/model/model.py#L340-L358), [model.py](get_model/model/model.py#L316-L328)

## The `GETRegionPretrain` Variant

The region-level pretraining variant follows a similar masked prediction logic but with a streamlined architecture that omits the sequence-processing frontend. Its forward pass accepts a pre-computed `region_motif` tensor directly:

```python
def forward(self, region_motif, mask):
    x = self.region_embed(region_motif)       # (B, R, embed_dim)
    B, N, C = x.shape
    cls_tokens = self.cls_token.expand(B, -1, -1)
    mask_token = self.mask_token.expand(B, N, -1)
    w = mask.type_as(mask_token)
    x = x * (1 - w) + mask_token * w          # inject mask tokens
    x = torch.cat((cls_tokens, x), dim=1)     # prepend [CLS]
    x, _ = self.encoder(x)                    # Transformer encoding
    x = x[:, 1:][mask.squeeze()].reshape(-1, C)  # extract masked positions
    x_masked = self.head_mask(x)              # predict original features
    return x_masked, region_motif, mask
```

A notable architectural difference is the **[CLS] token**—a learnable parameter prepended to the region sequence before encoding. This token aggregates global contextual information across all regions and is stripped from the output before the prediction head is applied. The `[CLS]` token provides a single, fixed reference point for the model to attend to, which can improve the quality of cross-region representations.

The `before_loss` method in this variant selects only the masked positions for loss computation: `x_masked` contains the predicted features for masked regions only, while `x_original[loss_mask.squeeze()]` provides the corresponding ground-truth motif features. This selective loss computation ensures that the model is evaluated solely on its ability to reconstruct masked information, not on positions it already observed.

Sources: [model.py](get_model/model/model.py#L518-L536), [model.py](get_model/model/model.py#L499-L510)

## Mask Generation and Data Flow

Masks are generated in two distinct places depending on the data pipeline stage. At the **dataset level**, when `mask_ratio > 0`, the `RegionDataset.__getitem__` method creates a binary mask by constructing an array with the appropriate proportion of ones (masked) and zeros (visible), then randomly shuffling it. At the **collate level**, the `get_rev_collate_fn` function performs random masking after batch assembly, using `np.random.choice` to select maskable positions (non-padding regions) and marking them with a value of `1` in the mask tensor.

The mask tensor serves a dual purpose through two extraction functions:

| Function | Purpose | Value Interpretation |
|---|---|---|
| `get_mask_pos(mask)` | Identifies **intentionally masked** positions | Positions with value `1` (masking targets) |
| `get_padding_pos(mask)` | Identifies **padding** positions | Positions with value `-10000` (beyond valid regions) |

This dual-purpose mask tensor is constructed in the collate function: valid (non-padding) positions start at `0`, padding positions are set to `-10000`, and then a subset of valid positions is promoted to `1` to indicate masking targets. The separation ensures that the loss is computed only on genuinely masked positions, never on padding—padding positions are instead communicated to the Transformer as attention masks to prevent information leakage from empty regions.

The `mask_ratio` parameter in the dataset configuration controls what fraction of regions are masked during pretraining. The tutorial configuration sets `mask_ratio: 0.0` because it is used for inference/interpretation rather than pretraining; during actual pretraining, typical values range from 0.15 to 0.4.

Sources: [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L58-L68), [zarr_dataset.py](get_model/dataset/zarr_dataset.py#L229-L244), [collate.py](get_model/dataset/collate.py#L127-L135)

## Loss Function and Training Metrics

The masked prediction objective is implemented as a straightforward **mean squared error (MSE)** loss between predicted and observed features at masked positions. The loss configuration in `GETRegionPretrain.yaml` specifies:

| Component | Loss Function | Weight |
|---|---|---|
| `masked` | `torch.nn.MSELoss(reduction="mean")` | 1.0 |

The `GETLoss` class manages the weighted combination of loss components. For pretraining, there is only one component (`masked`), but the architecture supports multi-component losses with configurable weights—this same infrastructure handles the more complex loss landscapes of fine-tuning (e.g., simultaneous expression + ATAC prediction). The `after_loss` method in `BaseGETModel` sums all component losses into a single scalar for backpropagation.

Three metrics are tracked during pretraining to monitor reconstruction quality:

| Metric | What It Measures | Interpretation |
|---|---|---|
| **Pearson** | Linear correlation between predicted and true features | Higher is better; indicates monotonic relationship |
| **MSE** | Mean squared error | Lower is better; directly tracks the training objective |
| **R²** | Coefficient of determination | Approaching 1.0 indicates good reconstruction |

> [!TIP]
> The `output_dim` in `GETRegionPretrain.yaml` is explicitly set to `${model.cfg.num_motif}` (283 by default), meaning the prediction head reconstructs the full motif feature vector. This design choice is significant: by predicting motif-level features rather than abstract embeddings, the pretraining objective has a concrete biological interpretation—learning to infer the transcription factor binding landscape of masked regions from their regulatory context.

Sources: [model.py](get_model/model/model.py#L125-L157), [GETRegionPretrain.yaml](get_model/config/model/GETRegionPretrain.yaml#L31-L40), [model.py](get_model/model/model.py#L230-L244)

## Configuration and Checkpoint Transfer

The pretraining configuration is composed through Hydra's defaults mechanism. The tutorial configuration `pretrain_tutorial.yaml` inherits from four configuration sources:

```yaml
defaults:
  - base_region_zarr_config          # base dataset/data loader settings
  - model/GETRegionPretrain@_here_   # model architecture definition
  - finetune/v1_pretrain@finetune    # checkpoint loading and weight mapping
  - machine/pc                       # hardware-specific settings
```

The `v1_pretrain.yaml` fine-tuning configuration defines the **checkpoint mapping** that bridges pretraining and downstream fine-tuning. This is critical because the pretraining model's architecture differs from the fine-tuning model's—specifically, the `head_mask` prediction head is replaced by a `head_exp` expression head:

| Pretraining Name | Fine-tuning Name | Purpose |
|---|---|---|
| `encoder.head.` | `head_mask.` | Masked prediction linear head |
| `encoder.region_embed` | `region_embed` | Region embedding layer |
| `region_embed.proj.` | `region_embed.embed.` | Projection within region embed |
| `encoder.cls_token` | `cls_token` | [CLS] token parameter |

The `strict: True` setting means that all pretraining weights must find a matching parameter in the fine-tuning model. The `head_mask` weights from pretraining are discarded during transfer (they have no counterpart in the fine-tuning model), while the shared encoder and embedding weights are loaded as initialization for downstream task learning.

> [!TIP]
> When `finetune.pretrain_checkpoint` is set to `false` (as in the tutorial config), no pretraining checkpoint is loaded and the model trains from scratch. Set this to a valid checkpoint path to leverage pretraining—this is the primary mechanism by which masked prediction pretraining transfers to downstream tasks.

Sources: [pretrain_tutorial.yaml](get_model/config/pretrain_tutorial.yaml#L1-L62), [v1_pretrain.yaml](get_model/config/finetune/v1_pretrain.yaml#L1-L8), [run.py](get_model/run.py#L115-L205)

## Training Loop Integration

The `LitModel` class in `run.py` orchestrates the training loop through Lightning's standard step methods. The `_shared_step` method encapsulates the core training/validation logic:

1. **Input extraction**: `self.model.get_input(batch)` selects the relevant tensor keys from the batch dictionary
2. **Forward pass**: `self(input)` invokes the model's `forward` method
3. **Loss preparation**: `self.model.before_loss(output, batch)` constructs the prediction/observation dictionaries for loss computation
4. **Loss computation**: `self.loss(pred, obs)` computes the weighted MSE loss
5. **Loss aggregation**: `self.model.after_loss(loss)` sums component losses into a single scalar

During validation, the `RegressionMetrics` module additionally computes Pearson, MSE, and R² metrics. When `log_image` is enabled, the first validation batch generates a scatter plot comparing predicted vs. observed values via Weights & Biases, providing a visual health check on reconstruction quality.

The training configuration defaults include 100 epochs with 1 warmup epoch, AdamW optimizer with learning rate 1e-4 and weight decay 0.05, and gradient clipping via the `clip_grad` parameter (disabled by default in the tutorial). The `accumulate_grad_batches` parameter allows effective batch size scaling without increased memory usage.

Sources: [run.py](get_model/run.py#L210-L282), [pretrain_tutorial.yaml](get_model/config/pretrain_tutorial.yaml#L21-L36), [model.py](get_model/model/model.py#L160-L197)

## From Pretraining to Fine-Tuning

The transition from masked prediction pretraining to task-specific fine-tuning is architecturally clean. The shared components—`RegionEmbed` and `GETTransformer` encoder—are loaded from the pretraining checkpoint via the rename mapping in `v1_pretrain.yaml`. The pretraining-specific `head_mask` and `mask_token` are discarded, replaced by task-specific heads (e.g., `ExpressionHead` for gene expression prediction). The [CLS] token, if present, carries over as well, maintaining the global context aggregation capability learned during pretraining.

This transfer pattern is implemented in `LitModel.get_model()`, which loads the checkpoint, applies the rename configuration, and optionally injects LoRA adapters for parameter-efficient fine-tuning. The `patterns_to_freeze` configuration allows selective layer freezing—for example, freezing the encoder while training only the new prediction head, which is a common strategy when fine-tuning on small datasets.

For the next step in understanding the fine-tuning workflow, including LoRA adapter injection and layer freezing strategies, see [LoRA Fine-Tuning Workflow](9-lora-fine-tuning-workflow). For details on how the Zarr datasets that feed pretraining are constructed, see [Zarr Dataset and Data Loading](11-zarr-dataset-and-data-loading). For the complete Hydra configuration hierarchy that governs pretraining runs, see [Hydra Configuration System](13-hydra-configuration-system).

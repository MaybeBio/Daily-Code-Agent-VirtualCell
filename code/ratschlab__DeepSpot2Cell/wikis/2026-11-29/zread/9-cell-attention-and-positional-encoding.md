

DeepSpot2Cell's core is a DeepSets-style ensemble: per-cell embeddings pass through `Phi`, are pooled into a spot representation, and decoded by `Rho`. This page documents the two **optional refinement modules** that sit between per-cell feature extraction and spot aggregation: `CellAttentionModule`, a masked multi-head self-attention that lets cells exchange information before pooling, and `CellPositionalEncoding`, a learned spatial embedding injected from cell centroid coordinates. We cover their internal mechanics, the exact ordering contract inside the forward pass, masking/NaN-safety behavior, and the configuration flags that activate them. For the surrounding ensemble design, see [DeepSet Phi-Rho Ensemble Design](8-deepset-phi-rho-ensemble-design); for how neighbors and context enter the picture, see [Dataset Class and Neighbor Context](16-dataset-class-and-neighbor-context).

Sources: [model.py](deepspot2cell/model.py#L23-L27), [model.py](deepspot2cell/model.py#L160-L161)

## Architectural Position: Refining Cells Before Aggregation

Both modules operate on the **identity track** — the per-cell `phi_cells` tensor — while the **environment track** (own-spot context plus the mean of neighbor-spot embeddings) bypasses them entirely. This separation is deliberate: attention refines *what each cell is* by letting cells consult each other's morphology, whereas context provides *where the spot sits in tissue* independently. In `_forward_superspot`, the pipeline is strictly ordered: ensemble `Phi` produces `phi_cells` → positional embeddings are **added** to them → attention runs over the position-aware cell features → only then are context features concatenated per-cell, masked, pooled, and handed to `Rho`.

```mermaid
flowchart TD
    subgraph Base["Base DeepSets (permutation invariant)"]
        X["Cell embeddings x<br/>[B, C, D_in]"] --> PHI["phi_cell ensemble<br/>(mean over members)"]
        PHI --> POOL["Sum/Mean pooling<br/>over valid cells"]
        POOL --> RHO["rho ensemble"] --> OUT["Spot expression<br/>log1p"]
    end
    subgraph Enhanced["With attention + positional encoding"]
        X2["Cell embeddings x<br/>[B, C, D_in]"] --> PHI2["phi_cell ensemble"]
        PHI2 --> ADD["+ positional embedding<br/>(added, not concatenated)"]
        ADD --> ATT["CellAttentionModule<br/>(masked multi-head self-attention)"]
        ATT --> CAT["Concat with context features"]
        CAT --> POOL2["Sum/Mean pooling"] --> RHO2["rho ensemble"] --> OUT2["Spot expression"]
    end
```

The critical structural property: attention is **permutation-equivariant** (permuting input cells permutes its outputs identically), so composing it with the permutation-invariant sum pooling preserves the DeepSets guarantee of order-independent spot predictions — attention adds cell-to-cell communication without breaking set semantics. Positional encoding, by contrast, intentionally *breaks* pure set symmetry by injecting absolute within-patch coordinates, letting the model distinguish "nucleus near the spot center" from "nucleus at the rim."

| Pipeline variant | Cell interaction | Spatial awareness | Aggregation invariance preserved |
|---|---|---|---|
| Base (DeepSets only) | None (cells independent until pooling) | None | Yes |
| + Attention | Full self-attention across cells | No | Yes (equivariant → invariant) |
| + Positional encoding | None | Absolute (x, y) within patch | No (coordinates break set symmetry) |
| + Both | Position-aware attention | Absolute + relational | No |

Sources: [model.py](deepspot2cell/model.py#L440-L453), [model.py](deepspot2cell/model.py#L454-L486), [model.py](deepspot2cell/model.py#L518-L519)

## CellAttentionModule: Masked Multi-Head Self-Attention

`CellAttentionModule` is a standard scaled dot-product multi-head attention block with learned Q/K/V and output projections. Cell-level `Phi` features of dimension `phi_size` (the `phi2rho_size` hidden width, 512 by default) are split across `num_heads` heads (`head_dim = phi_size // num_heads`, with an explicit divisibility assertion), projected, and scored pairwise: `scores = Q·Kᵀ / √head_dim`, producing a `[B, H, C, C]` attention matrix where every valid cell can attend to every other valid cell in the same spot.

```mermaid
flowchart LR
    A["phi_cells<br/>[B, C, D]"] --> B["q_proj / k_proj / v_proj<br/>[B, C, D]"]
    B --> C["Reshape to heads<br/>[B, H, C, d]"]
    C --> D["Scaled dot product<br/>scores [B, H, C, C]"]
    D --> E["Key mask:<br/>padded keys → -inf"]
    E --> F["Query mask:<br/>padded queries → -inf"]
    F --> G["Softmax"]
    G --> H["nan_to_num<br/>(empty spots → 0)"]
    H --> I["Dropout on weights"]
    I --> J["Weighted sum of V<br/>[B, H, C, d]"]
    J --> K["Merge heads + out_proj<br/>[B, C, D]"]
```

The masking strategy is **dual-sided** and is the module's most safety-critical detail. Because spots are zero-padded to a fixed `max_cells` per batch, the `mask` tensor (`1` for valid cells, `0` for padding) is applied twice: broadcast as `[B, 1, 1, C]` to zero out padded **keys** (valid cells cannot attend to padding), and as `[B, 1, C, 1]` to kill padded **query** rows (padding produces no output influence). The second mask has an important consequence: a fully padded row becomes all `-inf`, its softmax yields `NaN`, and the explicit `torch.nan_to_num(..., nan=0.0)` converts these to zero attention weights — so degenerate spots with *zero* valid cells collapse to all-zero attended features instead of propagating `NaN` gradients through training.

| Component | Tensor shape | Role |
|---|---|---|
| Input `phi_cells` | `[B, C, D]` | Ensemble-averaged per-cell morphology features |
| Input `mask` | `[B, C]` | `1` = valid cell, `0` = zero-padding |
| Q/K/V projections | `[B, C, D]` each | Learned linear maps (`nn.Linear`) |
| Head reshape | `[B, H, C, d]` | `H` heads of dimension `d = D/H` |
| Attention scores | `[B, H, C, C]` | Pairwise cell affinities, scaled by `√d` |
| Attended values | `[B, H, C, d]` | Context-aware cell features |
| Output projection | `[B, C, D]` | Return to model width for concatenation |

> [!TIP]
> The single attention module is **not ensembled**: while `Phi` runs as a mean over `n_ensemble_phi` members before attention (via `_apply_phi_cell`), there is exactly one `CellAttentionModule` instance. Attention therefore operates on already-ensemble-smoothed cell embeddings, making it cheap relative to the ensemble trunk — a single `[B, H, C, C]` score matrix per batch.

Sources: [model.py](deepspot2cell/model.py#L23-L44), [model.py](deepspot2cell/model.py#L46-L94), [model.py](deepspot2cell/model.py#L518-L519)

## CellPositionalEncoding: Learned Spatial Layout

`CellPositionalEncoding` is a small learned MLP — not a sinusoidal scheme — mapping normalized `(x, y)` coordinates through `Linear(2 → hidden_size=64) → ReLU → Linear(64 → phi2rho_size)`, followed by a `LayerNorm`. Its forward pass documents the input contract precisely: coordinates must be **normalized to `[0, 1]` within the patch**. The output is *added* to `phi_cells` (residual-style addition, not concatenation), so the positional signal rides on top of morphology features without growing the attention input dimension.

```mermaid
flowchart LR
    A["Shapely cell polygon<br/>centroid (x, y) px"] --> B["Adjusted to patch frame<br/>at dataset creation"]
    B --> C["Stored per patch in H5<br/>cell_centroids"]
    C --> D["DS2CDataset: filtered by<br/>nonzero mask, zero-padded<br/>to [max_cells, 2]"]
    D --> E["Batched tensor<br/>cell_centroids [B, C, 2]"]
    E --> F["CellPositionalEncoding<br/>MLP 2→64→phi2rho_size + LayerNorm"]
    F --> G["Added to phi_cells<br/>before attention"]
```

The coordinate provenance traces back through the data pipeline. At preprocessing time, each cell's centroid is computed from its (geometry-fixed) Shapely polygon via `cell_shape.centroid`, and centroids are re-expressed relative to the patch frame (`cell_centroids_adjusted`) when cells are assigned to hex-grid patches. The H5 store keeps them per patch alongside `cell_ids`; the `DS2CDataset.__getitem__` then filters centroids by the same nonzero-embedding mask applied to cell embeddings, zero-pads them to `max_cells × 2`, and ships them in the batch dict as `cell_centroids`. In `training_step`, this tensor is cast to float and threaded into the forward call. Note that the padded centroid rows are `(0, 0)` — the same corner coordinate — but they are harmless in practice: padded cells are stripped by the attention masks, and their features are zeroed by `mask` before pooling.

> [!TIP]
> Ordering matters: positional encoding is applied **before** attention, not after. This means Q/K/V projections see position-aware features, so attention logits themselves become a function of both morphology *and* spatial layout — cells can upweight relevant neighbors based on where they sit in the patch, not just how they look. Swapping the two stages would confine positional information to per-cell identity only and forfeit position-dependent attention patterns.

Sources: [model.py](deepspot2cell/model.py#L160-L179), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L459-L465), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L638-L643), [dataloader.py](deepspot2cell/dataloader.py#L502-L528), [model.py](deepspot2cell/model.py#L526-L534)

## Class Interaction and Forward-Pass Data Flow

The two modules are owned by `DeepSpot2Cell` (a `L.LightningModule`) and instantiated only when their flags are enabled; otherwise the attributes are set to `None` and every downstream usage site is flag-guarded. The forward entry point dispatches to `_forward_superspot` for batched training/evaluation; a separate `_forward_single_cell` path replicates the same stage ordering (positional add → attention with an all-ones mask) for single-cell inference. Together with the dataset, the interaction looks like this:

```mermaid
classDiagram
    class DS2CDataset {
        +__getitem__(idx) dict
        +cell_centroids: [max_cells, 2]
        +cell_mask: [max_cells]
        +neighb_embeddings / neighb_masks
    }
    class DeepSpot2Cell {
        +phi_cell: ModuleList~Phi~
        +cell_attention: CellAttentionModule
        +cell_pos_encoder: CellPositionalEncoding
        +context_dropout_layer: Dropout
        +_forward_superspot(x, mask, context, context_mask, cell_centroids)
    }
    class CellAttentionModule {
        +q_proj / k_proj / v_proj
        +out_proj
        +forward(phi_cells, mask)
    }
    class CellPositionalEncoding {
        +model: Sequential~Linear, ReLU, Linear~
        +norm: LayerNorm
        +forward(coords)
    }
    DS2CDataset ..> DeepSpot2Cell : batch dict
    DeepSpot2Cell *-- CellAttentionModule : optional
    DeepSpot2Cell *-- CellPositionalEncoding : optional
```

Inside `_forward_superspot`, the six stages execute in a fixed contract. (1) Cell embeddings are flattened and pushed through the `phi_cell` ensemble, reshaped to `[B, C, phi2rho_size]`. (1b) If enabled *and* `cell_centroids` was provided, positional embeddings are added — note the double guard: the flag alone is insufficient, a `None` centroids argument silently skips encoding, which keeps inference backward-compatible with checkpoints that never used coordinates. (2) Attention runs on the masked cell features. (3) Context features (`phi_context_spot_own` and `mean_phi_neighbors`) are computed and pass through `context_dropout_layer` — context dropout regularizes only the environment track and never touches attention inputs. (4) The refined `phi_cells` are concatenated with the two broadcast context tensors. (5) The concatenated tensor is element-wise zeroed by `mask` — the safety net that removes any residual padding contribution regardless of what attention produced. (6) Pooling (`sum`/`mean`, or the `predict_then_sum` variant covered in [Loss Functions and Spot Consistency](11-loss-functions-and-spot-consistency)) followed by the `rho` ensemble produces `log1p` spot predictions.

Sources: [model.py](deepspot2cell/model.py#L370-L371), [model.py](deepspot2cell/model.py#L373-L387), [model.py](deepspot2cell/model.py#L430-L513), [model.py](deepspot2cell/model.py#L227-L230)

## Configuration and Activation

Both features ship **disabled by default** and are activated purely through the `model:` section of the training YAML — no code changes required. `use_attention: true` instantiates `CellAttentionModule(phi2rho_size, attention_heads, dropout=p)`; `use_positional_encoding: true` instantiates `CellPositionalEncoding(phi2rho_size, hidden_size=64)`. Two coupling constraints are worth internalizing: the attention width is hard-bound to `phi2rho_size` (change one and the other follows), and `phi2rho_size % attention_heads == 0` is asserted at module construction. All constructor arguments are persisted via `save_hyperparameters`, so checkpoints record which variant was trained.

| Flag (configs/training.example.yaml) | Default | Effect when enabled |
|---|---|---|
| `use_attention` | `false` | Adds masked multi-head self-attention over cell features before aggregation |
| `attention_heads` | `4` (code) | Head count; requires `phi2rho_size` divisible by it (`512/4 = 128` per head) |
| `use_positional_encoding` | `false` | Adds learned `(x, y)` embedding to `phi_cells`; requires `cell_centroids` in batch |
| `dropout` (`p`) | `0.3` | Reused as the attention-weight dropout inside `CellAttentionModule` |
| `pooling` | `sum` | Receives attention-refined features; `mean` normalizes by valid-cell count |
| `context_dropout` | `0.0` | Regularizes the context track only; independent of attention |

Choosing between the two modules is a modeling trade-off rather than a free lunch. Attention is the safest enhancement: it respects set semantics, costs a single `[C × C]` score matrix per spot, and degrades gracefully on sparse spots via the NaN guard. Positional encoding injects strictly more information (absolute layout) but forfeits permutation symmetry — appropriate when within-patch geography matters for the downstream virtual single-cell task, and provided your preprocessing emits reliable patch-relative centroids into the H5 store. Because both are independent flags, the common configuration matrix is:

| Configuration | Recommended when |
|---|---|
| Neither (baseline) | Reproducing base DeepSets behavior; sparse/irregular cell counts |
| Attention only | You want cell-to-cell morphology exchange with minimal risk |
| Positional encoding only | Spatial layout matters; you want minimal added compute |
| Both | Full model: position-aware attention over patch layout |

Sources: [training.example.yaml](configs/training.example.yaml#L145-L174), [model.py](deepspot2cell/model.py#L271-L288), [model.py](deepspot2cell/model.py#L29-L35), [model.py](deepspot2cell/model.py#L216-L218)

## Where This Fits in the Wider System

Attention and positional encoding refine only the per-cell representation — everything downstream (gene decoding, losses, neighbor handling) is agnostic to whether they were used. The refined features flow into either the flat `Rho` head or the bilinear head described in [Gene Embedding Prediction Head](10-gene-embedding-prediction-head); their contribution is scored by the losses covered in [Loss Functions and Spot Consistency](11-loss-functions-and-spot-consistency); and the batch tensors they consume are produced by the loader detailed in [Dataset Class and Neighbor Context](16-dataset-class-and-neighbor-context). To see these flags in the full training loop — including how `cell_centroids` reaches `training_step` and how `aux_loss_weight` taps the pre-pooling cell features exposed via `return_cell_features` — continue to [Lightning Training Workflow](17-lightning-training-workflow), and consult [Configuration Reference](20-configuration-reference) for the complete option inventory.



This page explains the **core scientific problem DeepSpot2Cell is built to solve**: how to produce gene expression predictions at single-cell resolution from H&E histology images when the only available training signal is coarse, spot-level Visium data. Rather than describing implementation mechanics, we formalize the problem as the repository's code does — through its input structure, supervision contract, and aggregation constraints — so that the architecture pages that follow can be read as direct answers to the constraints defined here.

## The Resolution Gap in Spatial Transcriptomics

Spatial transcriptomics platforms face a fundamental trade-off between throughput and resolution. Visium provides genome-wide expression but each spot is a 55 µm circle that aggregates transcripts from multiple cells (typically around ten); single-cell-resolution platforms such as Xenium resolve individual cells but require dedicated, expensive assays and produce smaller panels over smaller tissue areas. DeepSpot2Cell's positioning is explicit in the repository: it "predicts virtual single-cell spatial transcriptomics from H&E images using spot-level supervision" — meaning the model is *trained* on Visium spots but *queried* per segmented cell at inference time. The term "virtual" signals that predicted per-cell profiles never existed as measured ground truth; they are decompositions of real spot-level measurements.

Sources: [README.md](README.md#L1-L6), [llms.txt](llms.txt#L3-L11), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L300-L331)

The problem therefore decomposes into two coupled sub-problems. First, a **representation problem**: each cell's morphology (from a cropped tile defined by its segmentation mask), the surrounding spot tile (55 µm), and neighboring spot tiles must be compressed into informative feature vectors by pathology foundation models (UNI, H-optimus-0, Phikon v2). Second, a **decomposition problem**: given only the *sum* of expression over all cells inside a spot, the model must assign plausible per-cell contributions. The preprocessing pipeline normalizes this geometry physically — crops are sized in microns (`spot_diameter_um = 55.0`, `target_context_um = 112.0`) and converted to pixels per-slide using the estimated microns-per-pixel resolution, so that "one spot" means the same physical area across slides.

Sources: [README.md](README.md#L20-L21), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L300-L331)

```mermaid
flowchart TB
    subgraph OBS["Observed world (what exists as data)"]
        HE["H&E Whole-Slide Image"] --> SEG["Cell segmentation masks"]
        SEG --> CT["Per-cell tiles<br/>(crops around each cell)"]
        HE --> ST["Spot tile (55 µm circle)"]
        HE --> NT["Neighbor spot tiles (context)"]
        SPX["Visium spot expression<br/>(the ONLY expression ground truth)"]
    end

    subgraph VM["Virtual world (what must be inferred)"]
        VC1["Cell 1 expression"]
        VC2["Cell 2 expression"]
        VC3["... Cell C expression"]
    end

    VC1 & VC2 & VC3 -. "sum (additivity contract)" .-> SPX
    CT --> FM["Foundation model embeddings"] --> VC1 & VC2 & VC3
    ST --> FM
    NT --> FM

    style SPX fill:#f9e79f
    style VC1 fill:#d6eaf8
    style VC2 fill:#d6eaf8
    style VC3 fill:#d6eaf8
```

The diagram captures the asymmetry that defines the problem: spot expression (yellow) is *observed*, per-cell expression (blue) is *virtual*. The only mathematical bridge between them is the additivity arrow — which is exactly why the training objective and aggregation strategy, covered below, are the load-bearing elements of the entire design.

Sources: [llms.txt](llms.txt#L3-L11), [loss.py](deepspot2cell/loss.py#L41-L70)

## Problem Formalization: Spot-Level Supervision, Cell-Level Targets

The canonical training sample is a **"superspot" patch**: all cells associated with one Visium spot, padded to a fixed tensor shape. Each batch element contains the per-cell foundation-model embeddings (`cell_embeddings`, shape `[B, C, D]`), the spot's log-normalized expression vector (`spot_expression`, shape `[B, G]`), spot-plus-neighbor tile embeddings (`neighb_embeddings`), and two binary masks. The first mask, `cell_mask`, distinguishes real cells from padding. The second, `is_inside_spot`, is the semantically decisive one: during preprocessing, every segmented cell is geometrically tested against the spot circle and cells whose centroid falls outside are tagged with an `_out` suffix on their cell ID. The dataloader recovers this membership at load time — `[0.0 if cell_id[-4:] == "_out" else 1.0 ...]` — making the inside/outside boundary an explicit, first-class signal of the problem rather than a hidden preprocessing artifact.

Sources: [dataloader.py](deepspot2cell/dataloader.py#L405-L415), [dataloader.py](deepspot2cell/dataloader.py#L293-L298), [dataloader.py](deepspot2cell/dataloader.py#L437-L459)

| Batch field | Shape | Role in the problem |
|---|---|---|
| `cell_embeddings` | `[B, max_cells, D]` | Per-cell morphology features (foundation-model embedding of each cell tile) |
| `spot_expression` | `[B, G]` | **The sole expression ground truth** — log-normalized Visium spot counts |
| `neighb_embeddings` | `[B, 1+N, D]` | Own spot tile at index 0, then hex-grid neighbor spot tiles |
| `cell_mask` | `[B, max_cells]` | 1 = real cell, 0 = padding |
| `is_inside_spot` | `[B, max_cells]` | 1 = cell lies inside the spot circle, 0 = contextual cell (tagged `_out`) |
| `cell_centroids` | `[B, max_cells, 2]` | Normalized (x, y) positions, enabling optional spatial encoding |
| `cell_expressions` | `[B, max_cells, G]` | **Zero tensor in Visium mode** — real values only when Xenium ground truth exists |

Sources: [dataloader.py](deepspot2cell/dataloader.py#L405-L415), [dataloader.py](deepspot2cell/dataloader.py#L421-L429)

The last row deserves emphasis: in the Visium regime (`cell_gt_available=False`), the dataset synthesizes a placeholder of zeros for cell expressions because no such measurements exist. This is the honest encoding of the problem — the model never sees a per-cell expression label during Visium training. The `is_inside_spot` mask is applied at the very start of the training step: cell embeddings of outside cells are zeroed and their mask bits cleared, so **only cells inside the spot participate in the decomposition**, while outside cells exist purely to support neighbor-style context if used downstream.

Sources: [model.py](deepspot2cell/model.py#L563-L575), [dataloader.py](deepspot2cell/dataloader.py#L421-L429)

## The Supervision Contract: Sum Consistency

The mathematical heart of the virtual single-cell problem is a single constraint encoded in `training_step` and formalized by `spot_consistency_loss`: **the sum of per-cell predictions must reconstruct the observed spot expression**. The auxiliary loss docstring states it verbatim — "per-cell rho outputs, summed, should match spot expression" — and implements it by applying the output head to each cell independently in linear (count) space, zeroing padded cells via the mask, summing over the cell axis, and comparing `log1p(sum)` against the log-normalized spot target with MSE. When enabled via `aux_loss_weight > 0`, this loss is added to the main spot-level loss, injecting the additivity contract directly into per-cell representations instead of relying on it emerging implicitly from feature pooling.

Sources: [loss.py](deepspot2cell/loss.py#L41-L70), [model.py](deepspot2cell/model.py#L577-L595)

The same contract governs the main forward path through an explicit design choice called **`predict_then_sum`**. The code comment justifies it precisely: applying the output head per cell *before* summing "respects the physical additivity of transcript counts: `log1p(sum_of_linear_cell_counts)` vs incorrect `log(A)+log(B)=log(A*B)`." In other words, transcripts from neighboring cells add in linear count space; summing in log space would multiply instead of add, violating the biology the spot measurement actually captures. This makes the problem's physical constraint — transcript counts are additive over cells — a structural property of the model rather than a soft penalty.

Sources: [model.py](deepspot2cell/model.py#L486-L504)

```mermaid
flowchart TB
    CE["cell_embeddings<br/>[B, C, D]"] --> PHIC["φ_cell per cell"]
    PHIC --> ATT["optional cell attention"]
    CTX["spot + neighbor tile embeddings"] --> PHIS["φ_spot"]
    PHIS --> BCAST["broadcast context<br/>to every cell"]
    ATT --> CAT["concat: [cell φ ‖ own-spot φ ‖ neighbor-φ̄]"]
    BCAST --> CAT
    CAT --> MASK["× mask (inside-spot cells only)"]
    MASK --> BRANCH

    BRANCH -->|"predict_then_sum"| RHO1["ρ per cell → linear counts"] --> SUM["sum over cells"] --> L1["log1p"]
    BRANCH -->|"default (DeepSets)"| POOL["sum-pool features"] --> RHO2["ρ once"] --> L2["log1p"]

    L1 --> SP["spot_pred [B, G]"]
    L2 --> SP
    SPX["spot_true [B, G]"] --> LOSS["main loss (+ aux spot-consistency loss)"]
    SP --> LOSS

    style SPX fill:#f9e79f
    style MASK fill:#d5f5e3
```

Two aggregation strategies coexist in the codebase, and the choice between them is a trade-off over where additivity is enforced:

| Strategy | Where ρ is applied | Additivity guarantee | Trade-off |
|---|---|---|---|
| **Feature sum-pooling** (default DeepSets) | Once, after pooling concatenated features into a spot vector | Implicit — ρ learns to invert a sum of features, not counts | Cheaper (one ρ call per spot); per-cell outputs have no dedicated supervision |
| **Predict-then-sum** (`predict_then_sum=True`) | Per cell, in linear count space, then summed and `log1p`'d | Explicit and physically exact — linear counts add | ρ runs C times per spot; per-cell outputs exist only through the aux consistency loss |
| **Aux spot-consistency loss** (`aux_loss_weight>0`) | Per cell, evaluated independently of the main path | Explicit — penalizes any per-cell split whose sum ≠ spot | Adds a second graph traversal; weight must be tuned |

Sources: [model.py](deepspot2cell/model.py#L286-L291), [model.py](deepspot2cell/model.py#L486-L504), [loss.py](deepspot2cell/loss.py#L41-L70)

> [!TIP]
> The comment in `_forward_superspot` is the single most important implementation insight on this page: log-space summation (`log(A)+log(B)`) silently multiplies contributions, so any variant of this problem that aggregates in the transformed domain inherits a multiplicative — not additive — mixing model. DeepSpot2Cell avoids this either by pooling *before* the only nonlinearity-bearing head, or by summing in linear space *before* applying `log1p`.

## Training vs. Inference: One Problem, Two Regimes

The virtual single-cell problem is asymmetric by construction, and the code mirrors this with two distinct forward paths. During **training**, the model always operates in the superspot regime (`_forward_superspot`): all inside-spot cells are processed jointly, context tiles are encoded once and broadcast to every cell, and the loss is computed at spot level only. During **inference**, `_forward_single_cell` handles one cell at a time — cell features are computed, spot context and the mean of neighbor context features are broadcast to that single cell, concatenation and ρ are applied, and `log1p` returns that cell's virtual expression profile. The decomposition is therefore learned implicitly through thousands of spot-level consistency constraints, then *harvested* cell-by-cell at inference.

Sources: [model.py](deepspot2cell/model.py#L395-L417), [model.py](deepspot2cell/model.py#L419-L512)

| Dimension | Training regime (superspot) | Inference regime (single cell) |
|---|---|---|
| Entry point | `_forward_superspot` | `_forward_single_cell` |
| Cell axis | All cells of one spot, padded to `max_cells` | Exactly one cell |
| Aggregation | Sum over cells → spot prediction | None — direct per-cell output |
| Supervision signal | `spot_expression` (always) + `cell_expressions` (Xenium mode only, for metrics) | None (pure prediction) |
| Context handling | Spot + neighbor φ features broadcast to all cells | Identical broadcast, but to a single cell |
| Outside-spot cells | Masked out of the loss entirely | Irrelevant — inference never needs membership |

Sources: [model.py](deepspot2cell/model.py#L563-L575), [model.py](deepspot2cell/model.py#L597-L640)

This asymmetry also explains the dual-variant dataset design. In the **Xenium variant** (`cell_gt_available=True`), real per-cell expressions exist, so the training step additionally runs per-cell predictions under `torch.no_grad()` and tracks inside- vs outside-spot prediction metrics — a validation instrument, not a training signal change. In the **Visium variant**, those tensors are zeros and only spot-level loss drives learning. The problem class is thus identical; only the availability of diagnostic ground truth differs.

Sources: [dataloader.py](deepspot2cell/dataloader.py#L421-L429), [model.py](deepspot2cell/model.py#L597-L640)

```mermaid
flowchart LR
    subgraph DATA["DS2CDataset.__getitem__"]
        H5["H5 patch store<br/>(spot_expression, cell_ids,<br/>centroids, `_out` tags)"] --> NPY["Embedding .npy<br/>(index 0 = spot tile,<br/>1.. = cell tiles)"]
        NPY --> BATCH["Padded batch dict:<br/>cell_embeddings, cell_mask,<br/>is_inside_spot, spot_expression,<br/>neighb_embeddings"]
    end

    subgraph MODEL["DeepSpot2Cell (LightningModule)"]
        TS["training_step:<br/>zero outside cells,<br/>combine masks"] --> FS["_forward_superspot:<br/>aggregate → spot_pred"]
        FS --> LF["loss_fn(spot_pred, spot_true)<br/>+ aux_loss_weight · spot_consistency_loss"]
        FSC["_forward_single_cell:<br/>inference-time harvest"]
    end

    BATCH --> TS
    BATCH -. "same tensors,<br/>no masks/aggregation" .-> FSC

    style LF fill:#fadbd8
    style FSC fill:#d6eaf8
```

The interaction diagram shows why the problem statement lives *between* the dataset and the model: the dataset encodes the physical decomposition (inside/outside membership, cell tiling), the model encodes the mathematical decomposition (sum consistency), and the loss encodes the supervision contract. Each module is a faithful transcription of one facet of the problem.

Sources: [dataloader.py](deepspot2cell/dataloader.py#L405-L415), [model.py](deepspot2cell/model.py#L563-L595), [loss.py](deepspot2cell/loss.py#L41-L70)

## Why the Problem Is Learnable — and Where It Is Ill-Posed

Intellectual honesty requires stating what this problem *cannot* determine. The mapping from a spot's summed expression to individual cell contributions is underdetermined: many distinct per-cell splits sum to the same spot vector. The problem becomes learnable only because of two additional information sources. First, **morphology**: each cell's foundation-model embedding of its H&E tile correlates with cell type and state, providing the signal from which the split can be guessed. Second, **consistency pressure across thousands of spots**: because the same cell morphology must sum correctly with *many different* co-occurring contexts, the only solutions that satisfy all constraints simultaneously are those where per-cell outputs genuinely track morphology. The context inputs (own spot tile, mean of hex-grid neighbor tiles, optional cell attention and positional encoding) further disambiguate by telling each cell where it sits in the tissue.

Sources: [model.py](deepspot2cell/model.py#L438-L484), [model.py](deepspot2cell/model.py#L486-L504), [loss.py](deepspot2cell/loss.py#L42-L53)

The neighbor structure is itself part of the problem definition: Visium spots sit on a hexagonal grid, and the dataloader assembles context from the six lateral/diagonal offsets (`(±1, ±1)` and `(0, ±2)`), marking missing tiles with `neighb_masks`. Mean aggregation over valid neighbors — with padding spots clamped to count ≥ 1 — makes the context invariant to boundary spots at tissue edges. A `context_dropout` mechanism exists to make the model robust when context is absent at inference.

Sources: [dataloader.py](deepspot2cell/dataloader.py#L505-L560), [model.py](deepspot2cell/model.py#L278-L282)

> [!TIP]
> When reasoning about any prediction quality issue, classify it against the three information sources above before touching code: poor decomposition (morphology signal), poor calibration of sums (consistency contract), or poor context (neighbor/tile handling). The repository's modular flags — `predict_then_sum`, `aux_loss_weight`, `use_attention`, `neighb_degree` — map one-to-one onto these levers.

## Summary: The Problem in One Contract

The virtual single-cell ST problem, as encoded in DeepSpot2Cell, reduces to the following contract: *given foundation-model embeddings of segmented cell tiles, a 55 µm spot tile, and neighboring spot tiles, produce per-cell expression estimates in log-normalized gene space such that the linear sum of inside-spot cell counts, log-transformed, reproduces the observed spot profile.* Every architectural element in the repository is a mechanism for satisfying this contract under its constraints — phi-rho ensembles provide the per-cell function class, masks encode the physical membership, attention and positional encoding refine the per-cell representation, and the loss family enforces both spot fidelity and count additivity.

The natural reading progression from here is to see how each contract clause is implemented: the function class in [DeepSet Phi-Rho Ensemble Design](8-deepset-phi-rho-ensemble-design), the per-cell refinement mechanisms in [Cell Attention and Positional Encoding](9-cell-attention-and-positional-encoding), the output space in [Gene Embedding Prediction Head](10-gene-embedding-prediction-head), the full loss family in [Loss Functions and Spot Consistency](11-loss-functions-and-spot-consistency), and how the raw data that instantiates this problem is produced in [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing) and [Dataset Class and Neighbor Context](16-dataset-class-and-neighbor-context).



This page maps the end-to-end architecture of **DeepSpot2Cell** — a system that predicts *virtual single-cell* spatial transcriptomics from H&E histology images, trained only with spot-level supervision. It sits at the top of the Deep Dive section: it establishes the vocabulary, component inventory, and data-flow contracts that the specialized pages on model internals, the data pipeline, and training build upon. After reading it, you should be able to trace any tensor from an H&E tile to a per-cell gene expression vector and know exactly which page details each stage.

Sources: [README.md](/README.md#L1-L13)

## Design at a Glance: From H&E Tiles to Virtual Single Cells

DeepSpot2Cell's central trick is **supervision transfer**: the model never sees true single-cell expression during training. Instead, it learns to decompose a Visium spot (55 µm, containing many cells) into per-cell predictions whose sum is supervised to reconstruct the spot's measured expression. Each cell is represented by three ingredients fed to the network: (i) its own cropped cell-tile embedding, (ii) the embedding of the full spot tile containing it, and (iii) embeddings of neighboring spot tiles as spatial context.

Sources: [README.md](/README.md#L13), [deepspot2cell/model.py](/deepspot2cell/model.py#L430-L513)

The repository is organized into four cooperating layers. The **preprocessing layer** (`dataset_creation_*.py`, `utils/utils_image.py`) crops tiles from whole-slide images and runs pathology foundation models to produce fixed-size embeddings; the **data layer** (`dataloader.py`) assembles super-spots with neighbor context and normalization; the **model layer** (`model.py`, `loss.py`) is a PyTorch Lightning module implementing a DeepSet-style phi–rho ensemble; and the **orchestration layer** (`scripts/train.py`) wires everything into Lightning's Trainer with callbacks and logging.

```mermaid
flowchart LR
    subgraph PREP["1. Preprocessing Layer"]
        WSI["H&E WSI + Segmentation<br/>(HEST-1k)"] --> TILE["Tile Extraction<br/>cell / spot / neighbor tiles"]
        TILE --> QC["Tile QC Filters<br/>foreground + HSV"]
        QC --> FM["Foundation Model<br/>UNI / H-optimus-0 / Phikon-v2"]
        FM --> EMB["Embeddings (.npy)"]
    end
    subgraph DATA["2. Data Layer"]
        EMB --> DS["DS2CDataset<br/>super-spots + neighbor context<br/>normalization"]
        GENES["Hybrid Gene List<br/>HVG + Xenium panel"] --> DS
    end
    subgraph MODEL["3. Model Layer"]
        DS --> DS2C["DeepSpot2Cell (LightningModule)<br/>Phi ensemble → attention →<br/>Rho ensemble"]
        LOSS["loss.py<br/>mse / pearson_mse / huber /<br/>spot_consistency"] --> DS2C
    end
    subgraph ORCH["4. Orchestration Layer"]
        CFG["configs/*.yaml"] --> TRAIN["scripts/train.py<br/>Trainer + callbacks"]
        TRAIN --> DS2C
        DS2C --> OUT["Per-cell expression<br/>+ dataset_stats.pt"]
    end
```

To read this diagram: solid boxes are code modules, arrows show data products flowing between layers, and the numbered subgraphs correspond to the Deep Dive catalog's structure (Model Architecture → Data Pipeline → Training and Evaluation). Note that preprocessing is an *offline, cache-producing* stage — training never touches pixels, only cached embeddings.

Sources: [deepspot2cell/dataset_creation_visium.py](/deepspot2cell/dataset_creation_visium.py#L60-L80), [deepspot2cell/dataloader.py](/deepspot2cell/dataloader.py#L9-L53), [deepspot2cell/model.py](/deepspot2cell/model.py#L182-L215), [scripts/train.py](/scripts/train.py#L6-L13)

The architecture is decoupled from any single vision backbone through the foundation-model abstraction. Any Hugging Face-compatible pathology model can be plugged in via config paths; the repo was tested with UNI, H-optimus-0, and Phikon v2, and a `MidnightWrapper` demonstrates how non-standard output formats are normalized (concatenating the CLS token with mean patch tokens into a single 3072-dim vector).

| Foundation Model | Provider | Integration Notes |
|---|---|---|
| UNI | MahmoodLab | Standard HF `AutoModel` load; set path in config |
| H-optimus-0 | bioptimus | Standard HF `AutoModel` load; set path in config |
| Phikon v2 | owkin | Standard HF `AutoModel` load; set path in config |
| Midnight (kaiko-ai) | kaiko-ai | Requires `MidnightWrapper`: CLS ⊕ mean-patch → 3072-dim |

Sources: [README.md](/README.md#L44-L52), [deepspot2cell/utils/utils_image.py](/deepspot2cell/utils/utils_image.py#L28-L45)

## The Model Anatomy: Core Components

The `deepspot2cell` package exposes a deliberately small public API — `DeepSpot2Cell`, `Phi`, `Rho`, `GeneProjectionHead`, and `DS2CDataset` — making the module boundaries easy to reason about. Everything else (`CellAttentionModule`, `CellPositionalEncoding`, loss functions) supports these five from within.

Sources: [deepspot2cell/__init__.py](/deepspot2cell/__init__.py#L1-L4)

Each component plays a precise role in the "extract per-cell features, add context, then decode to genes" pipeline:

| Component | Type | Role | Key Hyperparameters |
|---|---|---|---|
| `Phi` | MLP | Extracts per-cell and per-spot features from embeddings (2× Linear + Dropout + ReLU) | `input_size`, `output_size` (= `phi2rho_size`), dropout `p` |
| `Rho` | MLP | Decodes pooled features into gene expression, Softplus output ensuring non-negativity | `input_size` (3×`phi2rho_size`), `output_size` (n genes) |
| `GeneProjectionHead` | Bilinear head | Gene-conditioned alternative to `Rho`: dot-product scoring of cell states against gene embeddings → panel-agnostic inference | `cell_dim`, `gene_emb_dim`, `proj_dim` |
| `CellAttentionModule` | Multi-head attention | Lets cells exchange morphological context *before* aggregation | `num_heads` (default 4), dropout |
| `CellPositionalEncoding` | MLP | Learned embedding from normalized (x, y) cell centroids, LayerNorm output | `hidden_size` (64) |
| `DeepSpot2Cell` | LightningModule | Orchestrates ensembles of Phi/Rho, masks, pooling, loss selection, optimizers | `n_ensemble` (10), `lr`, `loss_type`, `pooling`, `predict_then_sum` |

Sources: [deepspot2cell/model.py](/deepspot2cell/model.py#L23-L179), [deepspot2cell/model.py](/deepspot2cell/model.py#L182-L215)

Critically, Phi and Rho are never instantiated singly. The model holds `n_ensemble_phi` copies of two *separate* Phi families — `phi_cell` (applied to per-cell embeddings) and `phi_spot` (applied to spot-context embeddings) — plus `n_ensemble_rho` copies of the decoder. Every forward pass averages outputs across the ensemble members, which stabilizes training under spot-only supervision.

Sources: [deepspot2cell/model.py](/deepspot2cell/model.py#L328-L366), [deepspot2cell/model.py](/deepspot2cell/model.py#L515-L524)

> [!TIP]
> The `phi_cell` and `phi_spot` families are kept separate even though both are `Phi` instances of identical shape. This lets per-cell morphology and spot-level tissue context learn distinct representation spaces before concatenation — a design detail that matters if you are swapping in custom encoders.

## Forward Pass: The Super-Spot Data Flow

The unit of computation is a **super-spot**: one spot, all its cells (padded to a fixed maximum), plus its neighbor spots. Each batch element therefore carries a structured dictionary of tensors: `cell_embeddings` `[B, MaxCells, D]`, `neighb_embeddings` `[B, 1+N, D]` (own spot first, neighbors after), companion masks (`cell_mask`, `neighb_masks`), `cell_centroids`, `is_inside_spot`, and supervision targets (`spot_expression`, optionally `cell_expressions` when Xenium ground truth exists).

Sources: [deepspot2cell/model.py](/deepspot2cell/model.py#L526-L537), [scripts/train.py](/scripts/train.py#L56-L64)

The forward pass (`_forward_superspot`) executes in six numbered stages, matching the code's inline comments:

```mermaid
flowchart TD
    A["1. cell_embeddings [B, C, D]"] -->|"input_norm → phi_cell ensemble (mean)"| B["phi_cells [B, C, phi2rho_size]"]
    B -->|"optional: + positional encoding"| C["phi_cells + pos_emb"]
    C -->|"2. optional: cell-to-cell<br/>multi-head attention (masked)"| D["attended phi_cells"]
    E["context[:, 0] = own spot [B, D]"] -->|"phi_spot ensemble"| F["phi_own [B, phi2rho_size]"]
    G["context[:, 1:] = neighbors [B, N, D]"] -->|"phi_spot ensemble →<br/>masked mean"| H["phi_neighbors [B, phi2rho_size]"]
    F -->|"context_dropout"| I
    H -->|"context_dropout"| I["broadcast to cells"]
    D --> J["3. concat per-cell:<br/>[phi_cells ‖ phi_own ‖ phi_neighbors] → 3×phi2rho_size"]
    I --> J
    J --> K["4. mask invalid cells"]
    K --> L{"5. aggregation mode"}
    L -->|"predict_then_sum"| M["rho per-cell → sum<br/>in linear space → log1p"]
    L -->|"standard DeepSets"| N["pool (sum/mean) →<br/>rho once → log1p"]
    M --> O["6. spot_pred [B, G]"]
    N --> O
```

Two details in this flow deserve emphasis. First, context dropout is applied independently to the own-spot and neighbor features, so the model is regularized to not over-rely on any single context source. Second, cells outside the spot boundary are zeroed via `is_inside_spot` before the forward pass, constraining the decomposition to the physically plausible cell population of that spot.

Sources: [deepspot2cell/model.py](/deepspot2cell/model.py#L430-L513), [deepspot2cell/model.py](/deepspot2cell/model.py#L536-L539)

> [!TIP]
> The `predict_then_sum` branch exists because of a subtle log-domain pitfall the code comments call out explicitly: pooling log-space predictions and then summing would multiply counts (`log(A) + log(B) = log(A·B)`), violating transcript-count additivity. Applying Rho per-cell in linear space, summing, then taking `log1p` preserves the physics the spot-level supervision assumes.

## Aggregation Strategies: One Decision Point, Two Philosophies

The aggregation step is the architectural hinge between "cell features" and "spot expression," and the model supports two mutually exclusive strategies selected by the `predict_then_sum` flag (with `pooling` and `pool_layer_norm` only relevant in the standard path):

| Aspect | Standard DeepSets (pool → rho) | Predict-then-Sum (rho → sum) |
|---|---|---|
| Where Rho runs | Once, on pooled 3×`phi2rho_size` features | Per cell, on `[B·C, 3×phi2rho_size]` |
| Count semantics | Feature-space pooling (sum or mean) | Linear-space count addition, then `log1p` |
| Auxiliary knobs | `pooling`: `sum`/`mean`; optional `pool_layer_norm` | Ignored (flag prints a notice if set) |
| Computational cost | O(B·G) decode | O(B·C·G) decode |
| Interpretability of per-cell output | Only via the auxiliary path (`_forward_single_cell`) | Native: per-cell counts are the intermediate |

Sources: [deepspot2cell/model.py](/deepspot2cell/model.py#L488-L509), [deepspot2cell/model.py](/deepspot2cell/model.py#L307-L326)

The standard path is the canonical DeepSets formulation — permutation-invariant pooling followed by a single decoder — while predict-then-sum trades compute for exact count additivity. Both paths produce a `log1p`-transformed spot prediction `[B, G]` suitable for the loss functions described on the dedicated loss page.

Sources: [deepspot2cell/model.py](/deepspot2cell/model.py#L497-L509)

## Output Heads: Flat Rho vs Gene-Conditioned Projection

The decoder side has a variant mechanism that determines the model's gene flexibility. When no gene embeddings are supplied (`gene_emb_dim=0`), each ensemble member is a flat `Rho` MLP mapping the concatenated cell-state directly to `output_size` genes. When gene embeddings are provided, the ensemble is instead composed of `GeneProjectionHead` modules, which project cell states and gene embeddings into a shared `proj_dim` space and score each (cell, gene) pair by dot product — enabling inference on gene panels unseen at training time.

| Property | `Rho` (flat) | `GeneProjectionHead` (bilinear) |
|---|---|---|
| Input → Output | `3×phi2rho_size` → `output_size` genes | Cell state + `[N_genes, gene_emb_dim]` → `[·, N_genes]` |
| Gene set flexibility | Fixed to training panel | Panel-agnostic via gene embeddings |
| Activation | `Softplus` (non-negative counts) | `Softplus(cell_proj @ gene_proj.T + bias)` |
| Ensemble integration | Stacked and averaged identically | Same `_apply_rho` averaging path |

Sources: [deepspot2cell/model.py](/deepspot2cell/model.py#L113-L157), [deepspot2cell/model.py](/deepspot2cell/model.py#L341-L366), [deepspot2cell/model.py](/deepspot2cell/model.py#L521-L524)

The gene-embedding tensors are registered as a non-persistent-style buffer excluded from hyperparameter logging (`save_hyperparameters(ignore=["gene_embs"])`), so checkpoints stay configurable without baking large embedding matrices into the config dump.

Sources: [deepspot2cell/model.py](/deepspot2cell/model.py#L218), [deepspot2cell/model.py](/deepspot2cell/model.py#L341-L348)

## Module Interaction Map

At runtime, the components interact in a strict hub-and-spoke pattern around the Lightning module. `scripts/train.py` loads the YAML config, builds train/val `DS2CDataset` instances, constructs `DeepSpot2Cell`, and hands both to Lightning's `Trainer`; the module pulls loss functions from `loss.py` and normalization statistics flow from the dataset into a persisted `dataset_stats.pt` for inference reuse. Data never bypasses the dataset class, and loss logic never lives inside the model file.

```mermaid
classDiagram
    class TrainScript["scripts/train.py"] {
        +load_config(path)
        +build_datasets(cfg)
        +save_dataset_statistics(train_ds, out)
    }
    class Config["configs/training.example.yaml"]
    class DS2CDataset["DS2CDataset (dataloader.py)"] {
        +cell_embeddings, spot_expression
        +neighb_embeddings, cell_centroids
        +spot_scaler / cell_scaler
    }
    class DeepSpot2Cell["DeepSpot2Cell (model.py)"] {
        +phi_cell: ModuleList[Phi]
        +phi_spot: ModuleList[Phi]
        +rho: ModuleList[Rho or GeneProjectionHead]
        +forward() -> spot_pred
        +training_step(batch)
        +configure_optimizers()
    }
    class Loss["loss.py"] {
        +mse / pearson_mse / huber
        +spot_consistency_loss()
    }
    class Lightning["Lightning Trainer"] {
        +callbacks: EarlyStopping, ModelCheckpoint
    }
    Config --> TrainScript
    TrainScript --> DS2CDataset
    TrainScript --> DeepSpot2Cell
    DS2CDataset --> DeepSpot2Cell: batch dict
    Loss --> DeepSpot2Cell: imported losses
    Lightning --> DeepSpot2Cell: steps + logging
    DeepSpot2Cell --> StatsOut["dataset_stats.pt"]: persisted normalization
```

Sources: [scripts/train.py](/scripts/train.py#L6-L13), [scripts/train.py](/scripts/train.py#L74-L99), [deepspot2cell/model.py](/deepspot2cell/model.py#L12-L20), [deepspot2cell/model.py](/deepspot2cell/model.py#L758-L802)

Beyond the spot-level objective, the module maintains an internal evaluation contract: whenever cell-level ground truth is available (`cell_gt_available=True`, the Xenium setting), each training and validation step additionally runs `_forward_single_cell` on valid cells and accumulates inside-spot versus outside-spot Pearson correlations, logged per epoch. This dual-granularity logging is how the architecture self-monitors whether its virtual cells behave consistently with both supervision levels.

Sources: [deepspot2cell/model.py](/deepspot2cell/model.py#L569-L599), [deepspot2cell/model.py](/deepspot2cell/model.py#L717-L756)

## Visual Reference

The paper's architecture figure summarizes the training-time data contract described above — cell tile, containing spot tile (55 µm), and neighbor spot tiles feeding one shared representation that decomposes into per-cell predictions:

![deepspot2cell architecture](https://github.com/ratschlab/DeepSpot2Cell/blob/main/figures/architecture.jpg?raw=true)

Sources: [README.md](/README.md#L11-L13)

## Where to Go Next

This page gave you the system-level map; the Deep Dive section now zooms into each box. Recommended progression from here:

1. **[Virtual Single-Cell ST Problem](6-virtual-single-cell-st-problem)** — if you have not yet read it, it grounds *why* the spot-level supervision contract exists.
2. **[DeepSet Phi-Rho Ensemble Design](8-deepset-phi-rho-ensemble-design)** — the ensemble mathematics behind `_apply_phi`/`_apply_rho`.
3. **[Cell Attention and Positional Encoding](9-cell-attention-and-positional-encoding)** — the optional stages 2–3 of the forward pass.
4. **[Gene Embedding Prediction Head](10-gene-embedding-prediction-head)** — the bilinear decoder in depth.
5. **[Loss Functions and Spot Consistency](11-loss-functions-and-spot-consistency)** — including the auxiliary `spot_consistency_loss`.
6. **[Dataset Class and Neighbor Context](16-dataset-class-and-neighbor-context)** — how `DS2CDataset` materializes the super-spot batch you saw above.
7. **[Lightning Training Workflow](17-lightning-training-workload)** — how `scripts/train.py` orchestrates checkpoints, early stopping, and stats persistence; then close with **[Configuration Reference](20-configuration-reference)**.
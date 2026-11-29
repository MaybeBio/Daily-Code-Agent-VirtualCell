

Every expression value that enters or leaves the DeepSpot2Cell model passes through a layered normalization pipeline defined inside `DS2CDataset`, and every statistic that pipeline depends on — per-gene min/max bounds, fitted `StandardScaler` objects, and normalization hyperparameters — is captured once during training setup and persisted to disk for inference reuse. This page documents that mechanism end-to-end: the normalization switches exposed in the training config, the three-stage transform applied at data-fetch time, the single-pass statistics computation performed at dataset initialization, the `dataset_stats.pt` checkpoint written by the training script, and the inversion path that converts model predictions back to comparable expression space. It also covers the auxiliary statistics artifacts (ordered gene lists and hybrid-panel stats CSVs) that the pipeline persists and later re-consumes.

## The Normalization Configuration Surface

Normalization behavior is not hard-coded; it is driven by a `normalization` block in the training YAML that `build_datasets` reads before constructing any dataset. Four flags control the entire pipeline: `standard_scaling`, `normalize`, `minmax`, and `norm_counts`. These are passed as constructor arguments to `DS2CDataset` for **both** the train and validation splits, which guarantees both splits share identical transform semantics — only the fitted statistics are later synchronized (see below).

| Config key | Default | Role in the pipeline |
|---|---|---|
| `normalize` | `True` | Enables library-size normalization + `log1p`; without it, raw counts flow into the model |
| `norm_counts` | `1e4` | Target library size for CPM-style scaling (classic "counts per 10k") |
| `standard_scaling` | config-defined | Fits per-gene `StandardScaler` (z-score) on log-normalized training data |
| `minmax` | config-defined | Computes per-gene min/max on log-normalized training data and squashes to [0, 1] |

Sources: [train.py](/scripts/train.py#L102-L125), [dataloader.py](/deepspot2cell/dataloader.py#L10-L30), [dataloader.py](/deepspot2cell/dataloader.py#L47-L54)

## The Three-Stage Normalization Pipeline

The `preprocess` method is the single choke point through which all expression data flows at fetch time — `__getitem__` invokes it separately for spot expression (shape `[1, G]`) and for cell expression matrices (shape `[N, G]`). The pipeline is strictly ordered:

```mermaid
flowchart LR
    A[Raw counts] --> B{"normalize?"}
    B -- yes --> C["Stage 1: Library scaling<br/>norm_counts * x / sum"]
    C --> D["Stage 2: log1p<br/>np.log1p(norm_data)"]
    B -- no --> D
    D --> E{"standard_scaling?"}
    E -- yes --> F["Stage 3a: spot_scaler /<br/>cell_scaler.transform"]
    E -- no --> G{"minmax?"}
    F --> G
    G -- yes --> H["Stage 3b: (x - min) / range<br/>per-gene squash to [0,1]"]
    G -- no --> I[Output tensor]
    H --> I
```

**Stage 1 asymmetry between spots and cells is the subtle part.** Spots are normalized independently: each spot vector is divided by its own total. Cells, however, are normalized *as a group relative to their parent spot* — only in-spot cells contribute to the denominator (`inspot_total`), and out-spot cells are scaled by that same denominator rather than their own sums. This preserves the relative contribution of each cell to its spot's total, which is exactly the quantity the model learns to reconstruct.

```mermaid
flowchart TD
    subgraph Spot path
        S[spot_expression] -->|"divide by own sum"| SN[norm_counts * x / spot_sum]
    end
    subgraph Cell path (per patch)
        CE[cell_expressions N x G] --> M[is_inside_spot mask]
        M -->|"in-spot cells: own / inspot_total"| CN1[scaled in-spot rows]
        M -->|"out-spot cells: own / inspot_total<br/>(borrowed denominator)"| CN2[scaled out-spot rows]
        CN1 --> LOG[np.log1p]
        CN2 --> LOG
    end
    SN --> LOG
```

Sources: [dataloader.py](/deepspot2cell/dataloader.py#L604-L628), [dataloader.py](/deepspot2cell/dataloader.py#L480-L489)

## Statistics Computation at Dataset Initialization

Because standard-scaling and min-max transforms are *stateful*, their parameters must be learned from data before any sample can be transformed. `DS2CDataset.__init__` triggers `_compute_dataset_statistics` immediately after loading metadata — a full pass over every patch in the dataset that replicates the exact Stage 1–2 transform, then accumulates statistics. Two families of statistics are produced in the same pass:

| Statistic family | Contents | Consumed by |
|---|---|---|
| **Padding geometry** | `max_cells` (largest cell count across all patches), mean cells per patch/spot | Cell-dimension padding in `__getitem__` |
| **Per-gene bounds** (minmax mode) | `spot_gene_min/max/range`, `cell_gene_min/max/range` — with ranges floored at `1e-8` to avoid division by zero | Stage 3b in `preprocess` and `inverse_transform` |
| **Fitted scalers** (standard mode) | `spot_scaler`, `cell_scaler` — sklearn `StandardScaler` objects fit on stacked log-normalized expressions (non-zero cells only, for the cell scaler) | Stage 3a in `preprocess` and `inverse_transform` |
| **Gene dimension** | `num_genes`, read from the first patch's spot expression shape | Zero-fill fallbacks for Visium mode |

For Visium mode (`cell_gt_available=False`), cell-level statistics are skipped or replaced with dummy ranges of ones, so the same code path serves both platforms without branching in the transform methods.

> [!TIP]
> The cell scaler is deliberately fit **only on non-zero-expression cells** (`nonzero_cells = log_cells[np.sum(cell_expr, axis=1) > 0]`). Silent nuclei would otherwise drag every gene's mean toward zero and shrink the learned std, corrupting the z-score geometry the loss operates in.

Sources: [dataloader.py](/deepspot2cell/dataloader.py#L87-L88), [dataloader.py](/deepspot2cell/dataloader.py#L219-L247), [dataloader.py](/deepspot2cell/dataloader.py#L287-L322), [dataloader.py](/deepspot2cell/dataloader.py#L324-L350), [dataloader.py](/deepspot2cell/dataloader.py#L368-L392)

## Persistence: The `dataset_stats.pt` Artifact

The training script is the single writer of normalization state. `save_dataset_statistics` bundles every transform-relevant attribute of the training dataset into one dictionary and serializes it with `torch.save` to `<output_dir>/dataset_stats.pt`. Its docstring states the intent plainly: *"Saves normalization statistics for inference reuse."* The payload is a complete, self-describing recipe — a consumer can reconstruct the exact training-time transform from the file alone:

| Key | Type | Meaning |
|---|---|---|
| `standard_scaling`, `minmax`, `normalize` | `bool` | Which transform stages were active |
| `norm_counts` | `float` | Library-size target |
| `spot_scaler`, `cell_scaler` | `StandardScaler` or `None` | Fitted z-score parameters (mean/scale per gene) |
| `spot_gene_min/max/range`, `cell_gene_min/max/range` | `np.ndarray` or `None` | Per-gene min-max bounds |
| `num_genes` | `int` | Gene dimension of the training run |

Sources: [train.py](/scripts/train.py#L74-L99)

## In-Process Statistics Sharing: Train → Validation

Before anything touches disk, the validation dataset receives the training statistics *by reference* in `build_datasets`. Validation is constructed with `shuffle=False` but identical normalization kwargs, and because its own `_compute_dataset_statistics` would otherwise fit scalers on validation data — a leakage bug — the script overwrites the freshly-computed statistics with the training dataset's objects:

```mermaid
flowchart TD
    T[DS2CDataset train<br/>shuffle=True] -->|"_compute_dataset_statistics<br/>(fits scalers on train only)"| TS{Train statistics}
    TS -->|"cell_scaler, spot_scaler<br/>+ 6 min/max attrs copied by reference"| V[DS2CDataset val<br/>shuffle=False]
    T -->|DataLoader| L1[Training loop]
    V -->|DataLoader| L2[Validation loop]
    T -->|"save_dataset_statistics"| PT[dataset_stats.pt<br/>persisted artifact]
```

> [!TIP]
> The sharing is done by direct attribute assignment (`val_ds.cell_scaler = train_ds.cell_scaler`) for scalers and by a loop over the six min/max attribute names for arrays — meaning validation transforms are bit-identical to training transforms, and the *same Python objects* later serialized into `dataset_stats.pt` are the ones validation already used. There is no possibility of drift between the three consumers.

Sources: [train.py](/scripts/train.py#L139-L174)

## Inversion: From Model Output Back to Expression Space

Model predictions live in *transformed* space — whatever `preprocess` produced as training targets. `inverse_transform` is the mirror-image method that walks the stages backward: it un-squashes the min-max scaling (multiply by range, add min), then applies `scaler.inverse_transform` to recover **log-space** values (the `log1p` stage is intentionally not inverted — output stays in log-normalized space, the standard currency for downstream Scanpy-style analysis and benchmark metrics).

The method contains a deliberate robustness guard for evaluation: when an evaluation dataset has a *filtered* gene dimension (e.g., a Xenium panel subset selected via `cell_gene_indices`) but inherits training statistics computed over the full gene list, applying the cell min/max arrays would be shape-mismatched. The guard checks `data.shape[-1] == len(self.cell_gene_range)` before applying that stage and silently skips it otherwise, while the standard-scaler stage is applied only if its scaler was assigned.

| Transform stage | Forward (`preprocess`) | Backward (`inverse_transform`) |
|---|---|---|
| Library scaling + `log1p` | `log1p(norm_counts · x / sum)` | *not inverted* — output remains log-space |
| Standard scaling | `scaler.transform(x)` | `scaler.inverse_transform(x)` |
| Min-max | `(x − min) / range` | `x · range + min` (guarded against gene-dim mismatch) |

Sources: [dataloader.py](/deepspot2cell/dataloader.py#L653-L684)

## Auxiliary Statistics Artifacts: Gene-List Persistence

Beyond expression normalization, the pipeline persists two gene-level statistics artifacts during preprocessing, both of which are re-consumed at later stages — this is the other half of "statistics persistence":

1. **Ordered gene list JSON** — `order_genes` scans training samples via `iter_hest`, filters transcripts by QV threshold and cell-assignment, keeps only genes passing cell-count thresholds in *all* samples, ranks them by variability with `sc.pp.highly_variable_genes(flavor='seurat_v3')`, and writes the sorted gene names to `<data_folder>/<ordered_genes_file>`. Every later sample processed by the dataset-creation scripts loads this JSON via `load_master_gene_list` to enforce a consistent gene ordering across the corpus.

2. **Hybrid gene stats CSV** — `generate_hybrid_gene_list` computes per-gene evidence across Visium training samples (`hvg_votes`, `presence_count`, `visium_fraction`) and Xenium panel membership (`in_xenium`, `xenium_samples`), then persists both the final gene list JSON **and** the detailed `..._stats.csv` alongside it. The CSV is not a passive log: `load_xenium_gene_indices` reads it back at training time, selecting the `in_xenium == True` subset to slice cell-expression columns — the evaluation-side shape guard in `inverse_transform` exists precisely because this slicing changes the gene dimension.

```mermaid
flowchart LR
    subgraph Preprocessing time
        OG[order_genes] -->|JSON| GL1[ordered_genes_file]
        HG[generate_hybrid_gene_list] -->|JSON| GL2[hybrid_genes_*.json]
        HG -->|CSV| CS[hybrid_genes_*_stats.csv]
    end
    subgraph Dataset creation time
        GL1 -->|load_master_gene_list| DC[dataset_creation_*.py]
    end
    subgraph Training time
        GL2 --> LXR[load_xenium_gene_indices]
        CS -->|"in_xenium column → indices"| LXR
        LXR -->|"cell_gene_indices"| DS[DS2CDataset]
    end
```

Sources: [utils.py](/deepspot2cell/utils/utils.py#L172-L260), [utils.py](/deepspot2cell/utils/utils.py#L128-L149), [generate_hybrid_gene_list.py](/deepspot2cell/generate_hybrid_gene_list.py#L120-L161), [generate_hybrid_gene_list.py](/deepspot2cell/generate_hybrid_gene_list.py#L209-L236), [dataloader.py](/deepspot2cell/dataloader.py#L158-L160)

## Summary: The Statistics Lifecycle

The normalization system follows a strict *compute-once, consume-everywhere* discipline. Statistics are computed exactly once from training data (at `DS2CDataset` init), shared in-process with validation by reference, serialized once to `dataset_stats.pt` by the training script, and remain valid indefinitely for inference — provided the consuming dataset reconstructs the same gene dimension or relies on the shape guard in `inverse_transform`. Understanding this lifecycle is a prerequisite for interpreting evaluation results: a prediction restored through `inverse_transform` reflects the *training* run's per-gene geometry, not the evaluation cohort's.

| Artifact | Written by | Format | Read back for |
|---|---|---|---|
| `dataset_stats.pt` | `scripts/train.py` | `torch.save` dict | Inference/evaluation transform & inversion |
| `ordered_genes_file` JSON | `order_genes` | JSON list | Gene ordering at dataset creation |
| `hybrid_genes_*_stats.csv` | `generate_hybrid_gene_list` | CSV | Xenium panel subsetting (`in_xenium`) |

Sources: [train.py](/scripts/train.py#L74-L99), [dataloader.py](/deepspot2cell/dataloader.py#L653-L684), [utils.py](/deepspot2cell/utils/utils.py#L256-L259)

## Where to Go Next

- To see how these normalized targets feed the training objective, continue with [Loss Functions and Spot Consistency](11-loss-functions-and-spot-consistency).
- For the surrounding orchestration — checkpoints, loggers, and the trainer setup that wraps `build_datasets` — see [Lightning Training Workflow](17-lightning-training-workflow).
- For how persisted statistics are consumed during benchmark scoring and cell-type correlation metrics, proceed to [Benchmark Evaluation Protocols](19-benchmark-evaluation-protocols).
- For the exact YAML keys feeding the `normalization` block, consult [Configuration Reference](20-configuration-reference).
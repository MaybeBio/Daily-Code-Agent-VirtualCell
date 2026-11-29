

DeepSpot2Cell ships two purpose-built evaluation drivers — `scripts/evaluation_visium.py` and `scripts/evaluation_xenium.py` — that operationalize the virtual single-cell ST claim under two distinct measurement regimes: **spot-level prediction against Visium bulk-capture ground truth**, and **cell-level prediction against Xenium sub-cellular ground truth**. Both scripts share a common protocol skeleton (checkpoint restoration → deterministic inference → inverse transformation of predictions → per-gene correlation computation → rank-stratified reporting), but diverge sharply in their ranking axes, metric families, and memory-management strategies. This page documents the verifiable evaluation machinery end-to-end, so you can reproduce the published benchmark numbers or extend the protocol to new platforms.

Sources: [evaluation_visium.py](scripts/evaluation_visium.py#L1-L30), [evaluation_xenium.py](scripts/evaluation_xenium.py#L1-L27)

## Two Platform Drivers, One Protocol Family

Both drivers are invoked as standalone scripts requiring a training-style YAML config and a Lightning checkpoint. The Visium driver defaults to evaluating the `val` split; the Xenium driver defaults to `test`. Before any computation, both perform a pre-flight existence check over the expected `{data_folder}/expressions{dataset_variant}/{sample_id}_expressions.h5` files and abort with a fatal error if any are missing — a guard that prevents wasting GPU hours on incomplete preprocessing runs.

```bash
# Visium spot-level benchmark (defaults to val split)
python scripts/evaluation_visium.py --config configs/dataset.example.yaml --checkpoint runs/<exp>/checkpoints/best.ckpt --split test

# Xenium cell-level benchmark (defaults to test split, --debug enables RAM/VRAM tracing)
python scripts/evaluation_xenium.py --config configs/dataset.example.yaml --checkpoint runs/<exp>/checkpoints/best.ckpt --split test
```

| Argument | Visium driver | Xenium driver |
|---|---|---|
| `--config` | Required YAML | Required YAML |
| `--checkpoint` | Lightning `.ckpt` | Lightning `.ckpt` |
| `--split` | `train`/`val`/`test` (default `val`) | Any split key (default `test`) |
| `--device` | Auto `cuda`/`cpu` | Auto `cuda`/`cpu` |
| `--debug` | — | Enables `psutil` RAM + VRAM tracing |

Sources: [evaluation_visium.py](scripts/evaluation_visium.py#L238-L256), [evaluation_xenium.py](scripts/evaluation_xenium.py#L367-L389), [evaluation_visium.py](scripts/evaluation_visium.py#L36-L50), [evaluation_xenium.py](scripts/evaluation_xenium.py#L53-L67), [evaluation_xenium.py](scripts/evaluation_xenium.py#L30-L45)

## Protocol Pipeline at a Glance

The two pipelines share the inference→metric core but differ in their pre-inference and post-inference stages. The Visium protocol computes a **model-independent biological consensus** before the model is even loaded, while the Xenium protocol pre-filters the dataset to the Xenium panel gene space at load time.

```mermaid
flowchart TD
    subgraph VIS["evaluation_visium.py — Spot-Level Protocol"]
        A1["STEP 1: Raw HVG Consensus<br/>(model-independent, iter_hest)"] --> A2["STEP 2: DS2CDataset<br/>(cell_gt_available=False)"]
        A2 --> A3["Load dataset_stats.pt<br/>from checkpoint parent"]
        A3 --> A4["Batched inference (bs=64)<br/>with is_inside_spot masking"]
        A4 --> A5["Inverse transform + clamp ≥ 0"]
        A5 --> A6["Valid-gene filter<br/>(target sum > 0)"]
        A6 --> A7["torchmetrics Pearson/Spearman<br/>per gene"]
        A7 --> A8["Merge test votes + train votes"]
        A8 --> A9["Plots A–E × {Pearson, Spearman}<br/>+ spatial maps"]
    end

    subgraph XEN["evaluation_xenium.py — Cell-Level Protocol"]
        B1["load_xenium_gene_indices<br/>(panel genes from _stats.csv)"] --> B2["DS2CDataset pre-filtered<br/>via cell_gene_indices"]
        B2 --> B3["Load dataset_stats.pt<br/>(spot + cell scalers)"]
        B3 --> B4["Per-cell _forward_single_cell<br/>loop (bs=32 patches)"]
        B4 --> B5["Chunked inverse transform<br/>(200k cells) + clamp_"]
        B5 --> B6["Gene filter + name offset remap"]
        B6 --> B7["Chunked Pearson / Spearman /<br/>Spearman_Clipped (500-gene chunks)"]
        B7 --> B8["KNN-3 / KNN-5 spatial<br/>smoothing metrics"]
        B8 --> B9["Per-sample ceiling summary<br/>+ 7 ceiling plots"]
    end

    VIS ~~~ XEN
```

Sources: [evaluation_visium.py](scripts/evaluation_visium.py#L77-L142), [evaluation_visium.py](scripts/evaluation_visium.py#L258-L348), [evaluation_xenium.py](scripts/evaluation_xenium.py#L391-L534), [evaluation_xenium.py](scripts/evaluation_xenium.py#L574-L684)

## Stage 1: Model-Independent Ground-Truth Consensus (Visium Only)

The Visium driver's first step runs *before* the model or dataset is constructed. `get_test_set_raw_hvg_votes` re-iterates the raw HEST samples (`iter_hest` with `load_transcripts=False`), applies the same gene-name standardization used during training (`standardize_gene_names`, which prefers the `SYMBOL`/`gene_name` metadata columns and applies `clean_gene_string` to strip bytes-prefix artifacts and `GRCH38_` prefixes), filters genes observed in fewer than 10 cells, and then performs Seurat-v3 highly-variable-gene selection on **raw counts** (`n_top_genes=min(5000, n_vars)`, `span=0.3`). Crucially, it accumulates two per-gene counters — `test_hvg_votes` (how many test samples ranked the gene as an HVG) and `test_presence_count` (how many samples expressed it) — and collapses duplicate gene symbols via `groupby(...).sum()` after name cleaning.

The design intent is statistical hygiene: the "biological relevance" ranking axis is computed from raw expression data alone, completely decoupled from model behavior. Per-gene correlations can then be evaluated against a biologically meaningful ordering that the model could not have gamed.

> [!TIP]
> Because the consensus is computed on RAW pre-normalization counts with the identical `seurat_v3/span=0.3` recipe as [Hybrid Gene List Construction](15-hybrid-gene-list-construction), the test-set votes are directly comparable to the training-time `hvg_votes` — enabling the Plot B generalization analysis without any recipe drift between train and evaluation.

Sources: [evaluation_visium.py](scripts/evaluation_visium.py#L77-L142), [utils.py](deepspot2cell/utils/utils.py#L22-L56)

## Stage 2: Checkpoint Restoration and Deterministic Inference

Both drivers reconstruct the exact normalization context used during training before running inference. `DS2CDataset` is instantiated with the config's normalization flags (`standard_scaling`, `normalize`, `minmax`, `norm_counts`) and `shuffle=False`; then `load_stats_from_file` looks for `dataset_stats.pt` at `Path(checkpoint).parent.parent` and reinstates the persisted scalers or min/max ranges onto the dataset object (the persistence mechanism itself is detailed in [Normalization and Statistics Persistence](18-normalization-and-statistics-persistence)). The Xenium variant additionally restores the **cell-level** min/max/range statistics, falling back to spot statistics when absent — a distinction that matters because cell expressions and spot expressions follow different scales. If the stats file is missing, evaluation proceeds with a warning but *no scaling*, which silently degrades fidelity.

Determinism is enforced up front via `fix_seed(cfg["experiment"]["random_seed"])`, which pins Python/NumPy/Torch seeds and sets `cudnn.deterministic=True` plus `CUBLAS_WORKSPACE_CONFIG=':4096:8'`. Models are loaded with `DeepSpot2Cell.load_from_checkpoint`, moved to the target device, and set to `eval()` under `torch.no_grad()`.

The inference loops differ fundamentally. The Visium driver runs *batched* patch-level forward passes, but masks out cells flagged outside the spot before prediction: `cell_emb_masked = cell_emb * is_inside.unsqueeze(-1)` and `mask_inspot = mask * is_inside`, so only in-spot cells contribute to the predicted spot expression. The Xenium driver instead iterates per patch over only the real cells (`mask[b] > 0`), calling the model's dedicated `model._forward_single_cell(curr_cells, curr_ctx, curr_ctx_mask)` entry point — producing one prediction vector per cell rather than per spot.

Sources: [evaluation_visium.py](scripts/evaluation_visium.py#L53-L74), [evaluation_visium.py](scripts/evaluation_visium.py#L261-L312), [evaluation_xenium.py](scripts/evaluation_xenium.py#L70-L94), [evaluation_xenium.py](scripts/evaluation_xenium.py#L396-L470), [utils.py](deepspot2cell/utils/utils.py#L152-L163), [dataloader.py](deepspot2cell/dataloader.py#L26-L35)

## Restoring the Evaluation Space

Correlations are never computed in the normalized training space. Both drivers apply `test_ds.inverse_transform(...)` — the exact inverse of the training-time normalization, parameterized by the restored statistics — to **both predictions and ground truth symmetrically**, then clamp both tensors at zero (`clamp(min=0.0)` in Visium, in-place `clamp_` in Xenium) since negative expression is unphysical. This symmetric treatment guarantees metrics reflect model error rather than transformation artifacts.

A second filter keeps only genes whose ground-truth expression sums to a positive value across the evaluated set (`torch.where(gene_expression_sum > 0)`), removing all-zero columns that would produce undefined correlations. Gene identities are recovered from the master `ordered_genes_file` JSON list, cleaned via `clean_gene_string`. The Xenium driver handles a subtle indexing complication: because the dataset was pre-filtered to the panel via `cell_gene_indices`, the post-filter indices are *relative to the panel tensor* and must be remapped through `xenium_gene_indices` to recover offsets into the full master gene list.

> [!TIP]
> The Xenium dataset pre-filter (`cell_gene_indices=xenium_gene_indices`) is a memory optimization with a correctness contract: it avoids materializing the full 18,422-gene expression matrices for every sample at load time, while model outputs remain in the full gene space and are filtered *after* inference (`preds[:, xenium_gene_indices]`). Any custom evaluation driver must preserve this two-sided filtering or metrics will compare misaligned gene axes.

Sources: [evaluation_visium.py](scripts/evaluation_visium.py#L318-L347), [evaluation_xenium.py](scripts/evaluation_xenium.py#L497-L554), [utils.py](deepspot2cell/utils/utils.py#L128-L149), [dataloader.py](deepspot2cell/dataloader.py#L26-L35)

## The Metric Matrix

The Xenium protocol computes a richer metric family because single-cell predictions admit failure modes invisible at spot level. Spearman correlations are computed via a vectorized rank-then-Pearson trick (`argsort` of `argsort`, then `_pearson_per_gene`), avoiding per-gene SciPy calls. The `Spearman_Clipped` variant zeroes predictions below `CLIP_THRESHOLD = 0.5` before ranking — penalizing models that hedge by predicting uniformly small values, and exposing whether high rank correlation is driven by genuine dynamic range or by sparse large predictions.

| Metric | Axis | Definition | Purpose |
|---|---|---|---|
| `Pearson` | per gene | Linear correlation of pred vs. GT across cells/spots | Standard sensitivity benchmark |
| `Spearman` | per gene | Rank correlation (rank-then-Pearson) | Scale-invariant ordering quality |
| `Spearman_Clipped` | per gene | Spearman with preds `< 0.5` zeroed | Punishes low-confidence hedging |
| `Pearson_Smooth3/5` | per gene | Pearson vs. k-nearest-neighbor-averaged GT | Spatial-noise ceiling |
| `Spearman_Smooth3/5` | per gene | Spearman vs. KNN-averaged GT | Spatial-noise ceiling (rank) |
| `cell-Pearson` / `cell-Spearman` | per cell | Correlation across genes within each cell | Per-cell transcriptome fidelity |
| `Test_Set_Variance` | per gene | GT variance | Ranking tie-breaker / difficulty axis |

Both protocols chunk computation to bound memory: the Xenium driver processes 500 genes at a time (`GENE_CHUNK=500`) for per-gene metrics and 10,000 cells at a time (`CELL_CHUNK=10_000`) for per-cell metrics, explicitly mitigating the int64 `argsort` intermediates that would otherwise explode on large `(n_cells × n_genes)` matrices. The Visium driver, whose matrices are far smaller, uses `torchmetrics.PearsonCorrCoef` / `SpearmanCorrCoef` with `num_outputs=n_genes` directly, converting NaN results to 0.

Sources: [evaluation_xenium.py](scripts/evaluation_xenium.py#L24-L25), [evaluation_xenium.py](scripts/evaluation_xenium.py#L211-L226), [evaluation_xenium.py](scripts/evaluation_xenium.py#L574-L620), [evaluation_visium.py](scripts/evaluation_visium.py#L384-L399)

## Spatial KNN Smoothing Ceilings (Xenium)

Single-cell spatial transcriptomics ground truth is inherently noisy: transcript assignment errors and segmentation imprecision inject spatially structured noise into per-cell counts. The protocol quantifies how much apparent error is attributable to this noise versus genuine model failure by comparing predictions against **KNN-smoothed ground truth**. `compute_smoothed_for_k` builds a `scipy.spatial.cKDTree` per sample over reconstructed global cell coordinates, queries `k+1` nearest neighbors (including the cell itself), and replaces each cell's target with the mean of its neighborhood's targets.

```mermaid
flowchart LR
    GT["Raw per-cell GT<br/>(noisy)"] --> S["cKDTree per sample<br/>query k+1 incl. self"]
    S --> M["Mean of neighbor targets<br/>→ smoothed GT"]
    P["Raw predictions"] --> C1["Pearson vs GT<br/>(strict ceiling)"]
    P --> C2["Pearson vs smoothed GT<br/>(spatial-noise ceiling)"]
    M --> C2
```

The k=3 and k=5 variants are computed sequentially (each smoothed matrix is deleted and garbage-collected before the next), deliberately trading wall-clock time to halve peak RAM. The interpretation convention: metrics that jump substantially under smoothing indicate predictions are capturing real spatial expression structure that noisy single-cell GT fails to register.

Sources: [evaluation_xenium.py](scripts/evaluation_xenium.py#L341-L364), [evaluation_xenium.py](scripts/evaluation_xenium.py#L624-L641)

## Rank-Stratified Reporting: The Five Canonical Plots (Visium)

A single mean correlation over 18,000+ genes conflates distinct phenomena, so the Visium protocol reports mean-metric-over-top-K curves at buckets `[10, 50, 100, 300, 500, 1000, 2000, N]` under five different gene orderings, each answering a different scientific question. Every curve point carries a bootstrap standard error (1,000 resamples via `bootstrap_se`) rendered as error bars by `create_staggered_plot`.

| Plot | Sort key (descending) | Question answered |
|---|---|---|
| A — Biological Relevance | `test_hvg_votes`, then `Test_Set_Variance` | How well does the model predict genes biologists care about? |
| B — Generalization | training `hvg_votes` | Does performance transfer from training-relevant genes? |
| C — Utility | `in_xenium` subset vs. Visium fillers | Are Xenium-panel genes actually better predicted than fillers? |
| D — Overall Model Ceiling | the metric itself | What is the best achievable performance? |
| E — Ceiling Breakdown | metric, split by `in_xenium` | Where does the ceiling come from — panel or filler genes? |

Plots A–E are produced twice, once under Pearson and once under Spearman (each with its own re-sorting for D and E), yielding ten PNG artifacts. Plot C and E activate conditionally, only when the `in_xenium` flags (merged from the training stats CSV) are populated. The `hvg_votes` for Plot B come from `{ordered_genes_file_stem}_stats.csv` — the same file that [Hybrid Gene List Construction](15-hybrid-gene-list-construction) emits — joined left onto the metrics table with missing votes filled as 0.

Sources: [evaluation_visium.py](scripts/evaluation_visium.py#L450-L530), [evaluation_visium.py](scripts/evaluation_visium.py#L533-L609), [evaluation_visium.py](scripts/evaluation_visium.py#L156-L163), [evaluation_visium.py](scripts/evaluation_visium.py#L218-L235), [evaluation_visium.py](scripts/evaluation_visium.py#L407-L444)

## Per-Sample Ceiling Summary (Xenium)

The Xenium driver replaces the A–E narrative with a compact console table from `print_per_sample_summary`. For each sample with at least 10 cells, it reports the mean of every metric family over the top-50, top-100, and all genes — where "top" for each row means *sorted by that row's own metric*, i.e., each row is that metric's ceiling. It also reports per-cell Pearson/Spearman (correlation across genes within each cell) with mean/median/std, then closes with an AGGREGATE block pooling all samples from `results_df`. This table is the fastest way to detect per-sample failure: a sample whose ceiling collapses across all metric families indicates a preprocessing or alignment problem rather than a model weakness, since [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing) quality is sample-specific.

Sources: [evaluation_xenium.py](scripts/evaluation_xenium.py#L229-L338), [evaluation_xenium.py](scripts/evaluation_xenium.py#L661-L665)

## Xenium Ceiling Plots and Statistical Uncertainty

Post-summary, the driver emits seven ceiling curves — Pearson, Spearman, Spearman_Clipped, and the four KNN-smoothed variants — each sorted by its own metric over buckets `[10, 50, 100, 200, 300, 500, N]`, color-coded (purple for strict, navy for clipped, green for KNN-3, red for KNN-5). Every point's error bar derives from the same 1,000-resample bootstrap used in Visium, providing uncertainty quantification over gene subsampling rather than cell subsampling.

Sources: [evaluation_xenium.py](scripts/evaluation_xenium.py#L137-L156), [evaluation_xenium.py](scripts/evaluation_xenium.py#L667-L684), [evaluation_xenium.py](scripts/evaluation_xenium.py#L127-L134)

## Qualitative Verification: Spatial Expression Maps

Both drivers render side-by-side predicted-vs-ground-truth spatial maps for a small, strategically selected gene set, serving as the qualitative sanity layer of the protocol. Coordinates are recovered purely from barcode parsing: patch barcodes follow the `patch_{row}_{col}_{sample}` convention (`parse_patch_barcodes`), and the Xenium driver additionally reconstructs absolute cell centroids by adding each cell's patch-relative centroid to the patch origin (`Global_X = col + rel_x`, `Global_Y = row + rel_y`).

Gene selection follows different heuristics per platform: Visium picks the top-4 genes by Pearson among the top-500 by biological relevance (votes + variance), whereas Xenium picks top-4 by Pearson among the top-50 by variance. Both plot the first 8 samples at 300 DPI, sharing a single color scale per gene (1st–99th percentile across pred and GT jointly) so that visual intensity differences are meaningful, and embed the per-sample Pearson R directly into the prediction panel titles.

Sources: [evaluation_visium.py](scripts/evaluation_visium.py#L145-L153), [evaluation_visium.py](scripts/evaluation_visium.py#L166-L215), [evaluation_visium.py](scripts/evaluation_visium.py#L611-L628), [evaluation_xenium.py](scripts/evaluation_xenium.py#L98-L125), [evaluation_xenium.py](scripts/evaluation_xenium.py#L159-L208), [evaluation_xenium.py](scripts/evaluation_xenium.py#L686-L709)

## Console Sanity Diagnostics

Before metrics, both drivers print targeted prediction-vs-ground-truth tables to catch catastrophic failures (all-zero outputs, scale mismatches) without opening plot files. The Visium driver prints per-spot predicted/true/difference values for the top consensus HVGs (the slice covers up to 30 genes despite the legacy "Top 10" label) sampled across 30 random spots. The Xenium driver prints mean and standard deviation of predicted vs. true values for the top-10 highest-variance genes across 10 random cells — a scale-comparison view that immediately exposes systematic under- or over-prediction.

Sources: [evaluation_visium.py](scripts/evaluation_visium.py#L349-L382), [evaluation_xenium.py](scripts/evaluation_xenium.py#L556-L572)

## Output Artifacts

All artifacts land beside the checkpoint, in a split-suffixed directory, making multi-experiment comparison a simple directory diff.

| Artifact | Location | Producer |
|---|---|---|
| `visium_{split}_full_metrics.csv` | `{checkpoint_dir}/Visium_{split}_results/` | Per-gene: Gene, Pearson, Spearman, Test_Set_Variance, test votes, presence, train votes, `in_xenium` |
| `xenium_full_metrics.csv` | `{checkpoint_dir}/Xenium_{split}_results/` | Per-gene: Gene, Pearson, Spearman, Spearman_Clipped, Smooth3/5 pairs, Test_Set_Variance |
| `plot_A…E_{pearson,spearman}.png` | Visium results dir | Rank-stratified curves with bootstrap error bars |
| `ceiling_{metric}.png` ×7 | Xenium results dir | Per-metric ceiling curves |
| `spatial_plot_{sample}.png` / `xenium_spatial_plot_{sample}.png` | Respective results dir | Pred-vs-GT spatial maps, up to 8 samples |

Sources: [evaluation_visium.py](scripts/evaluation_visium.py#L446-L448), [evaluation_xenium.py](scripts/evaluation_xenium.py#L656-L659)

## Engineering Constraints: Memory-First Evaluation

The Xenium driver treats peak RAM as a first-class constraint, and its code structure is a catalog of reusable patterns for large-scale evaluation. Predictions and targets are concatenated one list at a time with immediate `del` + `gc.collect()` between them; inverse transformation runs in 200,000-cell chunks with in-place tensor overwrites; clamping is in-place (`clamp_`); the gene filter produces new contiguous tensors *before* the four multi-gigabyte originals are released (with the deletion sequenced ahead of garbage collection). Metric computation operates on numpy **views** of the torch tensors (zero-copy), and spatial plot generation slices the 4-gene subset to numpy *before* the function call, avoiding an estimated ~10 GB of redundant copies. The optional `--debug` flag activates `print_system_status`, tracing process RAM and CUDA allocated/reserved memory at each pipeline stage.

Sources: [evaluation_xenium.py](scripts/evaluation_xenium.py#L472-L534), [evaluation_xenium.py](scripts/evaluation_xenium.py#L574-L584), [evaluation_xenium.py](scripts/evaluation_xenium.py#L694-L701), [evaluation_xenium.py](scripts/evaluation_xenium.py#L30-L45)

## Prerequisites and Reproduction Checklist

To reproduce a benchmark run, the following artifacts must exist before invocation — both drivers validate them eagerly:

| Prerequisite | Verified by | Role |
|---|---|---|
| `{data_folder}/expressions{variant}/{id}_expressions.h5` for every split id | `check_data_exists` (hard abort) | Preprocessed expression tensors from preprocessing pipeline |
| `{checkpoint_parent.parent}/dataset_stats.pt` | `load_stats_from_file` (warn + proceed unscaled) | Normalization statistics persistence |
| `data.ordered_genes_file` JSON | Gene naming (falls back to `Gene_i` placeholders) | Master gene ordering |
| `{ordered_genes_file_stem}_stats.csv` | `load_xenium_gene_indices` (hard abort in Xenium) / optional in Visium | `in_xenium` flags, training `hvg_votes` |
| Trained `.ckpt` from [Lightning Training Workflow](17-lightning-training-workflow) | `load_from_checkpoint` | Model weights + hyperparameters |

The `dataset_split` selection (`--split`) must be a key defined under `data.split` in the config; both drivers fail fast otherwise. Note the evaluation-time dataset construction passes `shuffle=False` and disables any training-specific sampling limits, so every patch/cell in the split participates in the benchmark. Full config semantics are catalogued in [Configuration Reference](20-configuration-reference).

Sources: [evaluation_visium.py](scripts/evaluation_visium.py#L36-L50), [evaluation_visium.py](scripts/evaluation_visium.py#L282-L290), [evaluation_xenium.py](scripts/evaluation_xenium.py#L396-L429), [evaluation_xenium.py](scripts/evaluation_xenium.py#L128-L149)

## Where to Go Next

The evaluation scripts consume the outputs of several upstream stages documented elsewhere: the persisted normalization statistics and their schema are covered in [Normalization and Statistics Persistence](18-normalization-and-statistics-persistence); the provenance of the gene list and `_stats.csv` votes file in [Hybrid Gene List Construction](15-hybrid-gene-list-construction); the dataset class contract including `cell_gene_indices` and neighbor-context tensors in [Dataset Class and Neighbor Context](16-dataset-class-and-neighbor-context); and the checkpoint production workflow in [Lightning Training Workflow](17-lightning-training-workflow). To extend the protocol to a new spatial platform, the lowest-friction path is forking `evaluation_xenium.py` — its vectorized numpy metric core and chunked memory discipline generalize cleanly — while inheriting the spot-level consensus logic from the Visium driver's Stage 1.

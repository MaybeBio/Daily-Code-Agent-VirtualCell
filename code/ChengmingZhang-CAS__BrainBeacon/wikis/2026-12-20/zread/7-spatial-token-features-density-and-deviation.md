

BrainBeacon's Stage 1 tokenizer does more than translate genes into vocabulary IDs: it augments every cell's token sequence with two spatially-derived features. The **cell density token** condenses local tissue crowding into one discrete token per cell, while the **gene deviation bin** annotates each expressed gene with how strongly it departs from the mean expression of its spatial neighborhood. This page dissects both features — their computation, platform-aware geometry, quantization semantics, and how they are packed into the on-disk training bundles. All core logic lives in `brainbeacon/tokenizer.py`, with vocabulary constants in `brainbeacon/configs/config.py`.

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L249-L273), [config.py](/brainbeacon/configs/config.py#L25-L33)

## Two Spatial Signals in the Stage 1 Token Stream

The two features operate at different granularities and are stored in different AnnData fields. The density token is a *cell-level* scalar written to `adata.obs["density_token"]`; the deviation bin is a *gene-level* matrix written to `adata.obsm["deviation_bin"]` with one small integer per gene per cell. Both derive from the same spatial metadata but use entirely different neighborhood definitions and quantization schemes, as the concept map below shows.

```mermaid
flowchart TD
    subgraph A["AnnData inputs"]
        S["obsm['spatial']"] -->|"unit-normalized"| U["obsm['spatial_um'] (μm)"]
        X["X: raw counts"]
        BR["obs: slice / brain_region /<br/>brain_region_main"]
    end

    U --> D["compute_density_token<br/>BallTree radius count → log1p →<br/>per-slice 5-bin quantization"]
    X -->|"sf_normalize (CP10K)"| N["neighbor mean over KNN-50<br/>within slice_brain_area"]
    BR --> D
    BR --> N
    N --> DV["deviation = cell − neighbor mean<br/>(|·| in rapid v2) → per-gene quintiles"]
    X --> DV

    D -->|"bins 0–4 → token IDs 15–19"| T1["density_token<br/>1 token / cell"]
    DV -->|"bins 0–5"| T2["deviation_bin<br/>1 token / gene"]

    T1 --> P["_sub_tokenize_data:<br/>pack alongside expression-sorted<br/>gene / homology / rna-type tokens"]
    T2 --> P
    P --> B["training bundle:<br/>x_seq + x_neighbor_gene_distribution"]
```

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L249-L273), [tokenizer.py](/brainbeacon/tokenizer.py#L490-L564)

## Cell Density Token: From Coordinates to a Five-Level Token

Before any distance is measured, coordinates must share a physical unit. `convert_spatial_to_um` multiplies `adata.obsm["spatial"]` by a platform-specific factor from `platform_resolution_um` (XENIUM: 0.2, STARMAP: 0.1, SLIDESEQV2: 10.0, STEREO: 0.5 μm per coordinate unit), storing the result in `obsm["spatial_um"]`. MERFISH has no fixed factor: `estimate_resolution` fits a 2-nearest-neighbor `NearestNeighbors` model, then computes `factor = 20.0 / mean(dists[:, 1])` under the assumption that neighboring bins are ~20 μm apart physically.

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L119-L141), [tokenizer.py](/brainbeacon/tokenizer.py#L38-L44)

`compute_density_token` then works slice-by-slice: for each unique value in `obs["slice"]`, it builds a `BallTree` over that slice's μm coordinates and counts neighbors within `radius_um` via `query_radius(..., count_only=True)`. Counts are compressed with `log1p`, split into `n_bins=5` intervals by `np.linspace(min, max, 6)` interior edges, and discretized with `np.digitize(..., right=True)` into `int8` values 0–4, written to `obs["density_token"]`. A degenerate case is guarded: if a slice has constant density, `max_val` is nudged to `min + 1e-3` so binning remains well-defined.

> [!TIP]
> Density quantization is calibrated **per slice**, not per dataset. "Density bin 3" in a dense XENIUM slice and in a sparse Slide-seq slice correspond to very different absolute cell counts — the token encodes *ordinal* crowding within the local tissue context, which is what makes one shared vocabulary usable across platforms.

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L249-L273)

## Platform-Aware Geometry and Fallbacks

The search radius is platform-dependent and configurable. `standardize_adata_obs` selects between `platform_radius_map` (used for pretraining) and `platform_radius_map_recommended` via the `radius_map` parameter (`"pretrain"` or `"recommended"`; anything else raises `ValueError`), and an unsupported platform raises `KeyError`.

| Platform | μm per coordinate unit | Pretrain radius (μm) | Recommended radius (μm) |
|---|---|---|---|
| XENIUM | 0.2 | 10 | 10 |
| STARMAP | 0.1 | 120 | 40 |
| SLIDESEQV2 | 10.0 | 80 | 40 |
| STEREO | 0.5 | 200 | 200 |
| MERFISH | auto (20 μm / mean 2-NN distance) | 150 | 150 |

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L38-L61), [tokenizer.py](/brainbeacon/tokenizer.py#L845-L875)

Non-spatial data falls back gracefully. For snRNA-seq, `standardize_adata_obs` writes `x = y = 0` into `obs`, and `tokenization_h5ad` forcibly disables `cell_density`, `gene_niche`, and `spatial_imputation`; every cell then receives the fixed `DUMMY_DENSITY_TOKEN = 17` — the ID of `cell_density_bin_2`, the middle bin — so non-spatial cells are indistinguishable from moderately dense spatial cells in the vocabulary. Missing metadata is likewise neutralized: absent `slice`/`brain_region` columns are filled with `"unknown"` before any grouping occurs.

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L828-L843), [tokenizer.py](/brainbeacon/tokenizer.py#L904-L907), [tokenizer.py](/brainbeacon/tokenizer.py#L870-L875)

## Token ID Allocation: Where Density Lives in the Vocabulary

Density bins are remapped into reserved auxiliary vocabulary slots. `cell_density_bin_dict` maps bins 0–4 to token IDs 15–19, while `AUX_TOKEN = 20` marks where gene token IDs begin — inside `_sub_tokenize_data`, every gene ID is emitted as `gene_id + aux_tokens`, so gene IDs never collide with the density band.

| Density bin (0–4) | Token ID | Notes |
|---|---|---|
| 0 (sparsest quintile) | 15 | `cell_density_bin_0` |
| 1 | 16 | `cell_density_bin_1` |
| 2 | 17 | Also `DUMMY_DENSITY_TOKEN` for non-spatial data |
| 3 | 18 | `cell_density_bin_3` |
| 4 (densest quintile) | 19 | `cell_density_bin_4` |
| — | ≥ 20 | Gene token space (`gene_id + AUX_TOKEN`) |

The remapping happens in `standardize_adata_obs`, which builds `density_map = {i: cell_density_bin_dict[f"cell_density_bin_{i}"] for i in range(5)}` and applies it to `obs["density_token"]`; the `"density_token"` column survives the obs-pruning step via `keys_to_keep` and is later exported with each token batch.

Sources: [config.py](/brainbeacon/configs/config.py#L25-L33), [tokenizer.py](/brainbeacon/tokenizer.py#L845-L875), [tokenizer.py](/brainbeacon/tokenizer.py#L846-L878), [tokenizer.py](/brainbeacon/tokenizer.py#L1040-L1044)

## Gene Deviation Bin: Quantifying Local Expression Context

The deviation feature answers: *how much does this cell's expression of gene *g* differ from its spatial neighbors'?* The neighborhood is defined by a composite grouping key — `slice_brain_area = brain_region + "_" + brain_region_main` — and within each group a `ball_tree` KNN with `n_neighbors=50` (capped at group size) returns neighbor index lists for every cell. Because queries run against the fitted group itself, each cell's neighborhood includes the cell.

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L490-L510), [tokenizer.py](/brainbeacon/tokenizer.py#L597-L633)

Deviation itself is computed on library-size-normalized expression. Inputs are scaled by `sf_normalize` (counts-per-10K), the neighbor mean expression `neighbor_gene_distribution` is averaged over each cell's neighbor set, and the raw deviation is `cell_expr − neighbor_mean`. Two masking rules prevent sparse tissue from producing phantom signal: entries where *both* the cell and its neighborhood are near-zero are set to `NaN` (exact zero in the classic version, `< zero_threshold = 1e-4` in rapid v2), and raw counts are restored into `adata.X` after computation (`adata.X = x_raw`), so the deviation computation leaves no side effects on downstream expression handling.

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L499-L526), [tokenizer.py](/brainbeacon/tokenizer.py#L612-L684)

Quantization is per-gene, not per-cell: for each gene column, quantile cut points are drawn at `np.linspace(0, 1, n_bins + 1)[1:-1]` (i.e., quintiles) over valid, non-NaN deviations. Bin 0 is explicitly reserved for `NaN` ("no deviation signal"); valid values map to bins 1–5. The classic implementation uses nested loops; rapid v2 vectorizes this as `deviation_bin[valid_mask] = 1` followed by cumulative comparisons against each quantile threshold.

| Bin | Meaning |
|---|---|
| 0 | No signal — cell and neighborhood both ~0 (`NaN` masked) |
| 1 | Deviation in the lowest per-gene quintile |
| 2–4 | Intermediate quintiles |
| 5 | Deviation above all quintile thresholds (strongest local uniqueness) |

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L541-L562), [tokenizer.py](/brainbeacon/tokenizer.py#L686-L697)

## Classic vs Rapid v2: A Memory-Driven Rewrite

Two implementations coexist, and `tokenization_h5ad` routes between them based on `use_dev_abs`. The rapid version exists to bound memory: it processes each region in `batch_size=2000` cell chunks, and for sparse expression matrices builds a CSR weight matrix (uniform `1/num_sample` weight per neighbor) so the neighbor mean becomes a single sparse matmul `weight_matrix @ x_group` instead of a Python loop over per-cell index lists. Quantiles are then computed in one vectorized `np.nanquantile` pass over the full deviation matrix.

| Aspect | `compute_deviation_bin` | `compute_deviation_bin_rapid_v2` |
|---|---|---|
| Deviation sign | signed (`cell − mean`) | absolute by default (`use_abs=True`); signed available |
| Zero masking | both expressions `== 0` | both `< zero_threshold` (default `1e-4`) |
| Neighbor aggregation | per-cell Python loop | batched chunks; sparse path via CSR uniform-weight matmul, dense path via `mean(axis=1)` |
| Quantile binning | nested per-cell loop per gene | vectorized `nanquantile` + broadcast comparisons |
| Neighbor distribution storage | always written to `obsm` | optional (`store_neighbor_gene_distribution`) |
| Wrapper entry | — | `compute_deviation_bin_rapid` delegates to v2 with `use_abs=False`, `zero_threshold=0.0` |

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L490-L564), [tokenizer.py](/brainbeacon/tokenizer.py#L567-L699)

At the pipeline level, `tokenization_h5ad` first constructs the grouping semantics: with `use_dev_abs=True` both `brain_region` and `brain_region_main` are set to `obs["slice"]`, otherwise `brain_region_main` falls back to `obs["cell_label"]` — meaning the absolute-deviation mode groups purely by tissue slice, while the signed mode groups by slice + cell type. When `gene_niche=False`, the deviation matrix is simply zero-filled, and snRNA-seq inputs skip the entire computation.

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L965-L995), [tokenizer.py](/brainbeacon/tokenizer.py#L904-L907)

## Wiring into the Token Stream

The module interaction chain from raw AnnData to the training bundle is short and linear: `tokenization_h5ad` orchestrates, `standardize_adata_obs` produces the density token IDs, the deviation functions fill `obsm["deviation_bin"]`, and `tokenize_data`/`_sub_tokenize_data` fuse everything into parallel integer arrays before `_write_job_bundle` persists them.

```mermaid
flowchart LR
    TH["tokenization_h5ad"] --> SAO["standardize_adata_obs<br/>(density token IDs 15–19)"]
    SAO --> DEV["compute_deviation_bin_rapid(_v2)<br/>or zero-fill"]
    DEV --> TD["tokenize_data<br/>(CP10K + mean-matrix scaling)"]
    TD --> SUB["_sub_tokenize_data<br/>(numba nopython)"]
    SUB --> WB["_write_job_bundle<br/>x_seq, x_connect_comp, x_rna_type,<br/>x_neighbor_gene_distribution, x_exp"]
```

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L890-L1068), [tokenizer.py](/brainbeacon/tokenizer.py#L806-L887)

Inside the numba-jitted `_sub_tokenize_data`, each cell's non-zero genes are sorted by descending expression and truncated to `MAX_LENGTH = 1000`; deviation bins are then gathered with `dev_bins = deviation_bin[i][sorted_indices]` and written into the output slot aligned with the same gene. This alignment is the critical invariant: for every position *j* in the sequence, the gene ID (offset by `AUX_TOKEN`), homology token, RNA-type token, deviation bin, and expression value all refer to the *same* gene — so a deviation bin of 5 attached to slot *j* unambiguously means "this highly expressed gene is far above its spatial neighborhood."

> [!TIP]
> Naming quirk worth remembering when reading the data loader: the deviation bins are persisted under the bundle keyword **`x_neighbor_gene_distribution`** (`_write_job_bundle(..., x_neighbor_gene_distribution=tokenized_deviation_bin, ...)`), not under a deviation-specific name.

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L702-L758), [tokenizer.py](/brainbeacon/tokenizer.py#L761-L786), [tokenizer.py](/brainbeacon/tokenizer.py#L1028-L1067)

## Feature Summary

| Property | Cell Density Token | Gene Deviation Bin |
|---|---|---|
| Scope | 1 token per cell | 1 bin per gene token |
| Input | `obsm["spatial_um"]` + platform radius | CP10K-normalized expression + `obs["x","y"]` + region keys |
| Neighborhood | all cells within `radius_um` (BallTree radius query) | KNN-50 within `slice_brain_area` |
| Transform | `log1p(neighbor count)` | `cell − neighbor mean` (absolute in rapid v2 default) |
| Quantization | per-slice linear bins → values 0–4 | per-gene quintiles → values 0–5 (0 = no signal) |
| Vocabulary placement | token IDs 15–19; dummy 17 for non-spatial | raw small ints carried in the token bundle |
| Storage field | `adata.obs["density_token"]` (`int8`) | `adata.obsm["deviation_bin"]` (`int8` matrix) |
| Disabled behavior | `DUMMY_DENSITY_TOKEN = 17` everywhere | all-zeros matrix |

Sources: [tokenizer.py](/brainbeacon/tokenizer.py#L249-L273), [tokenizer.py](/brainbeacon/tokenizer.py#L490-L564), [config.py](/brainbeacon/configs/config.py#L25-L33), [tokenizer.py](/brainbeacon/tokenizer.py#L845-L875)

## Where to Go Next

With both spatial features understood, natural continuations are: [Tokenization Pipeline](6-tokenization-pipeline) for the complete end-to-end tokenization walkthrough including homology and RNA-type tokens; [Pretraining Dataset and Masking Strategy](9-pretraining-dataset-and-masking-strategy) for how these token bundles feed pretraining; [Spatial Masking and Patch Sampling](12-spatial-masking-and-patch-sampling) for how Stage 2 exploits spatial structure during training; and [Prior Knowledge: Homology and ESM2 Embeddings](8-prior-knowledge-homology-and-esm2-embeddings) for the companion gene-level features that share the same packed sequence.



Cell Niche Perturbation (CNP) is BrainBeacon's framework for asking a causal question that gene-level perturbation cannot answer: *when the cellular composition of a spatial microenvironment changes, how does the niche reorganize?* Instead of editing genes inside a token sequence, CNP performs **surgery on the spatial AnnData itself** — injecting or replacing whole cells inside a region of interest (ROI) — then re-runs the frozen dual-stage model to observe how embeddings of both the perturbed cells and their untouched neighbors respond. This page covers the two CNP modes (injection and replacement), the three injection operators, the niche-response metric suite, and the end-to-end notebook workflow, using the aging-hippocampus case study as the reference implementation.

Sources: [CNP_injection.ipynb](downstream_tasks/cell_niche_perturbation/CNP_injection.ipynb#L2-L46), [perturbation.py](brainbeacon/pipeline/perturbation.py#L1492-L1645)

## What Cell Niche Perturbation Solves

The reference tutorial targets the aging mouse hippocampus, using Stereo-seq data from Ma et al., *Cell* (2024), which captures spatial expression in young (2-month-old) versus aged (25-month-old) mice. Hippocampal ROIs from both ages serve as localized spatial contexts, and CNP uses them to causally link cellular identity to niche organization during aging. Two perturbation modes are defined:

1. **Cell Replacement** — aged cells within a target niche are replaced by their young counterparts, partially overwriting the aged tissue context; this evaluates how rejuvenated cellular identities reshape surrounding microenvironments.
2. **Cell Injection** — young cells are introduced into aged ROIs *without removing* native aged cells; this isolates how rejuvenating cues propagate through an intact aged structural substrate.

For both modes, evaluation measures spatial remodeling within ROIs, cell- and niche-level embedding similarity to the young reference, and microenvironmental responses across major cell types.

```mermaid
graph LR
    subgraph Q["Scientific question"]
        A["Does changing cell identity<br/>in a niche reshape<br/>the microenvironment?"]
    end
    subgraph OP["CNP operator (data space)"]
        B["Cell Injection<br/>young donors + aged ROI"]
        C["Cell Replacement<br/>aged cells swapped for young"]
    end
    subgraph M["Frozen BrainBeacon re-inference"]
        D["Tokenizer: density + deviation<br/>recomputed from new coordinates"]
        E["Stage 1 embedder"]
        F["Stage 2 inter-cell context<br/>num_neighbors aggregation"]
    end
    subgraph E2["Evaluation"]
        G["Niche similarity to<br/>young reference"]
        H["Per-celltype ΔCosine"]
        I["Decoder reconstruction deltas"]
    end
    A --> B
    A --> C
    B --> D
    C --> D
    D --> E --> F
    F --> G
    F --> H
    F --> I
```

Sources: [CNP_injection.ipynb](downstream_tasks/cell_niche_perturbation/CNP_injection.ipynb#L2-L46), [CNP_replacement.ipynb](downstream_tasks/cell_niche_perturbation/CNP_replacement.ipynb#L2-L46)

## Perturb-Then-Embed Architecture

CNP's defining architectural decision is that perturbation happens **before tokenization, in data space** — never inside the model's latent or token space. The notebooks import `run_bbcellformer_pipeline` (the standard embedding entry point) alongside the injection operators and the analysis suite, which means the edited AnnData flows through the *same* tokenizer and embedder path as normal inference. The tokenizer helpers imported in the notebooks — `compute_density_token` and `compute_deviation_bin_rapid_v2` — confirm that the spatial token features are recomputed from the perturbed coordinates rather than inherited from the original slice.

This contrasts sharply with the gene-level virtual perturbation pipeline, where perturbation is a token-space operation: `delete_gene_from_rank` overwrites selected gene indices with the padding token (`1`) directly in `real_indices`, and `InSilicoPerturberPipeline` runs original-versus-perturbed forward passes on the same cells. The two frameworks also leverage different model capacities: gene perturbation is observable within a single cell's token sequence, while CNP's effects manifest through the inter-cell context — the BrainBeacon constructor explicitly sizes this capacity as `total_context_length = context_length * num_neighbors`, meaning neighbor cells jointly condition each cell's representation. That conditioning is what makes CNP measurable on *bystander* cells that were never edited.

```mermaid
graph TB
    subgraph CNP["Cell Niche Perturbation (this page)"]
        A1["Edit AnnData:<br/>add/swap cells + coordinates"] --> A2["Tokenize perturbed niche<br/>(density/deviation recomputed)"]
        A2 --> A3["run_bbcellformer_pipeline<br/>→ X_emb, X_pred"]
    end
    subgraph GNP["Virtual Gene Perturbation"]
        B1["Edit real_indices tokens:<br/>gene idx → padding 1"] --> B2["Original vs perturbed<br/>forward passes"]
        B2 --> B3["masked_mean_pooling<br/>cos_sim per cell/gene"]
    end
    A3 --> R["Niche metrics on<br/>obsm['X_emb'] / obsm['X_pred']"]
    B3 --> R
```

| Dimension | Cell Niche Perturbation (CNP) | Virtual Gene Perturbation |
|---|---|---|
| Edit locus | AnnData rows + `obsm["spatial"]` coordinates | Token positions in `real_indices` |
| Perturbed object | Cell composition of a spatial niche | Expression of specific genes |
| Model mechanism exercised | Stage-2 inter-cell context (`num_neighbors`) | Stage-1 intra-cell token attention |
| Primary readout | Niche embedding distance to a reference slice | Per-cell/per-gene cosine shift |
| Entry point | `inject_cells_*` + `run_bbcellformer_pipeline` | `InSilicoPerturberPipeline` |

Sources: [CNP_injection.ipynb](downstream_tasks/cell_niche_perturbation/CNP_injection.ipynb#L48-L100), [perturbation.py](brainbeacon/pipeline/perturbation.py#L148-L165), [perturbation.py](brainbeacon/pipeline/perturbation.py#L35-L48)

## The Three Injection Operators

All operators share one contract: they return a combined AnnData where injected/ donor cells are flagged via `obs["injected"] = True` and traceable via `injected_from_slice` or `injected_celltype`, while native target cells carry `injected = False`. They differ in *where* donor coordinates land and *how* donors are sampled.

| Operator | Spatial placement | Donor sampling | Coordinate source | Name uniquification | Typical use |
|---|---|---|---|---|---|
| `inject_cells_into_niche` | Near a randomly chosen target cell, plus Gaussian jitter | Without replacement (`n_inject` ≤ pool) | Target cell position + `N(0, median_nn_dist × spatial_jitter_std)` | None (relies on distinct slice IDs) | Niche-aware injection preserving local spacing |
| `inject_cells_randomly` | Uniform random within target bounding box | **With replacement** (`rng.integers`) | `(x_min..x_max) × (y_min..y_max)` uniform draw | `_inj{i}` suffix | Global diffusion of donor signal across the ROI |
| `inject_cells_theory` | Exactly at replaced cells' coordinates | **With replacement**, count-matched | Copied from `target_to_replace.obsm["spatial"]` | `_rep{i}` suffix | Replacement mode ("theory replacement") |

`inject_cells_into_niche` is the most spatially principled operator: it estimates the target niche's characteristic spacing via `NearestNeighbors(n_neighbors=2)` and takes the median of the second neighbor distance (skipping self-distance), then scales the coordinate jitter by that spacing. Donor cells are each assigned to a randomly selected target cell's base position (`replace=True` on the *host* selection), so injected cells cluster around real niche structure rather than floating in empty space. The combination step uses `target_adata.concatenate(donor_cells, batch_key=None, index_unique=None)`.

`inject_cells_randomly` takes the opposite design stance: donor coordinates are drawn uniformly over the target's bounding box (`coords.min/max(axis=0)`), deliberately decoupling donor placement from niche geometry. Note that donor sampling here uses `rng.integers` — with replacement — so the same donor cell can be instantiated multiple times at different positions.

> [!TIP]
> `inject_cells_randomly` and `inject_cells_theory` both sample donors **with replacement**. When your donor pool for a cell type is small, the perturbed niche may contain many duplicate copies of the same donor cell — check `donor_pool.n_obs` against `n_inject`/`n_target` before interpreting niche-level metrics, or the result conflates dosage with identity.

Sources: [perturbation.py](brainbeacon/pipeline/perturbation.py#L1492-L1565), [perturbation.py](brainbeacon/pipeline/perturbation.py#L1567-L1610), [perturbation.py](brainbeacon/pipeline/perturbation.py#L1612-L1645)

## Replacement Mode Mechanics

`inject_cells_theory` implements the replacement mode's semantics: the target cell type is *partitioned*, not augmented. Cells of `celltype` in the target slice are removed entirely, and an equal number of donor cells (of the same type, drawn with replacement from the young donor pool) inherit their exact coordinates. Everything else — `target_rest` — is preserved untouched, which is why the docstring calls this "theory replacement": the niche's spatial scaffold is held fixed while only one cell type's molecular identities are swapped in place.

The mechanics matter for downstream interpretation. Because donor cells reuse target coordinates verbatim, the tokenizer's density and deviation features for neighboring cells are only *indirectly* affected (through the changed expression of the cells occupying those positions), and non-target cells keep their original spatial relationships. Injected names are uniquified with a `_rep{i}` suffix keyed to the replaced cell's name, preserving a one-to-one positional audit trail between the removed aged cell and its young replacement. The replacement notebook imports this operator together with `plot_cosine_to_centroids_non_target` — the exclude-target-cell-type variant of the centroid plot — reflecting that replacement analysis focuses on how the *remaining* niche responds.

Sources: [perturbation.py](brainbeacon/pipeline/perturbation.py#L1612-L1645), [CNP_replacement.ipynb](downstream_tasks/cell_niche_perturbation/CNP_replacement.ipynb#L48-L100)

## Niche Response Metrics

After the perturbed AnnData is embedded (producing result AnnData objects with `obsm["X_emb"]` cell embeddings and `obsm["X_pred"]` decoder reconstructions), the analysis suite quantifies niche reorganization. All embedding-based analyzers share a direction convention: **`direction="KO"`** treats the old slice as perturbed and the young slice as reference (the rejuvenation experiment), while `direction="OE"` inverts the roles (aging the young niche).

| Function | Reference frame | What it measures | Output |
|---|---|---|---|
| `analyze_embedding_similarity_change_similarity_niche` | Young/old niche, **excluding** target cell type | Cosine to mean reference embedding, Euclidean, EMD (per-dim Wasserstein averaged), RBF MMD — before vs after | `dict` of `(before, after)` tuples |
| `analyze_embedding_similarity_change` | Young/old cells of the **target cell type only** | Same four metrics, cell-type-matched | `dict` of `(before, after)` tuples |
| `analyze_embedding_similarity_change_ot` | Young manifold projected onto old cells | Unbalanced Sinkhorn (POT, `reg=1`, `uot_lambda=10`) transport plan `T_norm.T @ Z_young`; per-cell cosine/distance change | Means + per-cell arrays |
| `analyze_gene_reconstruction_change` | Decoder output `obsm["X_pred"]` | Per-gene mean reconstruction delta between original and perturbed results, top-N by `abs_delta` | DataFrame (`gene_id`, `gene_symbol`, `delta_expr`, …) |
| `compute_delta_cosine` | L2-normalized young centroid | Per-cell ΔCosine to young centroid, baseline = per-celltype old-slice mean; skips `"other"` cell types | DataFrame (`perturb_injected`, `celltype`, `delta_cos`) |
| `plot_cosine_to_centroids_with_perturb` | Young vs old centroids | Scatter of cos-to-young (x) vs cos-to-old (y); `exclude_celltype=True` for niche-level view; `perturb_scope="highlight"` isolates actual perturbed cells | Plot + dict of cos arrays and masks |

The niche-level analyzer is the centerpiece: it builds three masks — reference (`young slice ∧ cell_type ≠ target`), original (`old slice ∧ cell_type ≠ target`), and perturbed (`old slice in the perturbed result ∧ cell_type ≠ target`) — then compares each to the mean reference embedding. Distributional metrics go beyond mean-shift: EMD is computed per embedding dimension and averaged, and MMD uses an RBF kernel (`compute_mmd` = `Kxx + Kyy − 2Kxy`). A nonzero niche response here means the *bystander* cells — which were never edited — moved toward the young reference purely through the model's inter-cell conditioning.

> [!TIP]
> For niche-level claims, always use the `exclude_celltype=True` / `similarity_niche` variants. The cell-type-matched analyzers measure the injected/replaced cells themselves, which trivially move toward the young reference — conflating donor identity with genuine niche remodeling.

Sources: [perturbation.py](brainbeacon/pipeline/perturbation.py#L1846-L1926), [perturbation.py](brainbeacon/pipeline/perturbation.py#L1928-L1995), [perturbation.py](brainbeacon/pipeline/perturbation.py#L431-L437), [perturbation.py](brainbeacon/pipeline/perturbation.py#L1769-L1843), [perturbation.py](brainbeacon/pipeline/perturbation.py#L1710-L1767), [perturbation.py](brainbeacon/pipeline/perturbation.py#L1997-L2040), [perturbation.py](brainbeacon/pipeline/perturbation.py#L2043-L2098)

## End-to-End Notebook Workflow

Both notebooks (`CNP_injection.ipynb`, `CNP_replacement.ipynb`) follow an identical skeleton, differing only in the operator and plotting imports. The working configuration is anchored on the Ma et al. 2024 Stereo-seq hippocampus dataset:

| Asset | Value | Role |
|---|---|---|
| Processed data | `adata_outer_ensembl.h5ad` (direct download link in notebook; raw from CNGBdb STOmics `STDS0000247`) | Target aged ROI + young donor source |
| BrainBeacon checkpoint | `epoch_0_step_800000.pt` | Frozen Stage-1/Stage-2 weights |
| CellFormer checkpoint | `cellformer_epoch99.pt` — "trained on all ma2024aging data" (alternative: CellPLM original `cellformer.ckpt`) | Downstream embedding head |
| ESM embeddings | `esm2_embeddings_d5120.pt` | Protein prior token features |
| Gene means | `stereo-seq_gene_nonzero_means_metacell_2.npy` | Expression normalization prior |
| Gene dictionary | `model_h5ad_1211.h5ad` via `cfg.DEFAULT_PATHS["GENE_DICT_PATH"]` | Gene metadata lookup |

The notebooks fail fast with `assert` statements on every path, force `device = cuda` with seed `set_seed(42)`, and tag the run as `dataset_name = "niche2cell_injection"` (injection) or `"niche2cell_replacement"` (replacement). Paths are synchronized into `cfg.DEFAULT_PATHS` and `cfg_train["esm_embedding_path"]` so the embedding pipeline resolves priors consistently.

```mermaid
flowchart TD
    S1["1. Load aged ROI adata +<br/>young donor adata (Ma 2024)"] --> S2{"2. Choose CNP mode"}
    S2 -- "Injection" --> S3a["inject_cells_into_niche<br/>or inject_cells_randomly"]
    S2 -- "Replacement" --> S3b["inject_cells_theory<br/>(swap cell type in place)"]
    S3a --> S4["Combined AnnData with<br/>injected flags"]
    S3b --> S4
    S4 --> S5["Tokenize: density + deviation<br/>recomputed from perturbed coords"]
    S5 --> S6["run_bbcellformer_pipeline<br/>→ result adata: X_emb, X_pred"]
    S6 --> S7a["Niche similarity metrics<br/>(cosine/EMD/MMD, exclude target)"]
    S6 --> S7b["Per-celltype ΔCosine +<br/>centroid scatter plots"]
    S6 --> S7c["Decoder reconstruction deltas<br/>(analyze_gene_reconstruction_change)"]
```

The analysis functions consume *pairs* of result AnnData objects — `adata_ori_result` (unperturbed embedding of the original slices) and `adata_perturb_result` (embedding of the edited niche) — matched on `obs["slice"]` and `obs["cell_type"]`. Because the perturbation only adds, removes, or re-identifies cells at the AnnData level, the original-result AnnData can be produced once and reused across every operator/dosage combination you test on a given ROI.

Sources: [CNP_injection.ipynb](downstream_tasks/cell_niche_perturbation/CNP_injection.ipynb#L48-L200), [CNP_replacement.ipynb](downstream_tasks/cell_niche_perturbation/CNP_replacement.ipynb#L48-L200)

## Direction Conventions and Compatibility Aliases

The metric suite encodes a deliberate symmetry between the two experimental directions. In KO direction, the perturbed group is the old slice and the reference is the young niche — rejuvenation moves old cells toward young. In OE direction, the young slice is perturbed and the old niche is the reference — the inverse experiment. Because several analyzers hardcode KO semantics, the module ships thin wrappers that inject `direction="OE"` into kwargs: `analyze_embedding_similarity_change_OE`, `analyze_embedding_similarity_change_similarity_niche_OE`, and `plot_cosine_to_centroids_with_perturb_OE`, plus `plot_cosine_to_centroids_old` passthrough. A comment marks these as backward-compatible aliases that external callers depend on — do not remove them when refactoring.

One alias carries semantic weight beyond the direction flag: `plot_cosine_to_centroids_non_target(adata_ori, adata_perturb, slice_young, slice_old, target_cell, **kwargs)` delegates to `plot_cosine_to_centroids_with_perturb` with `exclude_celltype=True` hardcoded. The replacement notebook imports precisely this alias, while the injection notebook imports the general `plot_cosine_to_centroids_with_perturb` — a small import-level signature of each mode's analytical focus (niche-bystander response vs. full-slice repositioning). The centroid plot also supports `perturb_scope="highlight"`, restricting the perturbed group to explicitly named cells via `obs_names` matching, which is useful when you want per-injection-batch readouts rather than slice-wide aggregates.

Sources: [perturbation.py](brainbeacon/pipeline/perturbation.py#L2428-L2450), [CNP_injection.ipynb](downstream_tasks/cell_niche_perturbation/CNP_injection.ipynb#L48-L100), [CNP_replacement.ipynb](downstream_tasks/cell_niche_perturbation/CNP_replacement.ipynb#L48-L100)

## Where to Go Next

CNP sits at the intersection of several other Deep Dive topics. The inter-cell conditioning that makes niche perturbation observable is detailed in [Spatial Masking and Patch Sampling](12-spatial-masking-and-patch-sampling) and the encoder stack in [OmicsFormer Encoder and Flowformer Layers](10-omicsformer-encoder-and-flowformer-layers); the embedding pipeline invoked by the notebooks is documented in [Cell and Gene Embedding Pipelines](13-cell-and-gene-embeddping-pipelines) and [Pooling and Readout Strategies](14-pooling-and-readout-strategies). For the token-space counterpart of perturbation — knockout/overexpression of individual genes — see [Virtual Gene Perturbation: KO and OE](17-virtual-gene-perturbation-ko-and-oe). To run the CNP notebooks yourself, start with [Pretrained Weights and Data Setup](3-pretrained-weights-and-data-setup) and the [Tutorial Notebooks Guide](4-tutorial-notebooks-guide).


Virtual gene perturbation in BrainBeacon answers a counterfactual question: *how would the transcriptomic state of a cell change if a gene were deleted (KO) or amplified (OE)?* The implementation operates on **raw expression counts in an AnnData object before tokenization**, so the full inference pipeline — tokenization, Stage 1 encoding, Stage 2 latent modeling, and ZINB decoding — re-runs on the edited counts and produces a comparable prediction. This page covers the two perturbation interfaces (expression-space KO/OE and token-space KO), the exact gating semantics that decide which cells are "truly perturbable," the response quantification workflow based on decoder count deltas, and the validation metrics for comparing virtual against experimentally measured perturbations.

Sources: [perturbation.py](/brainbeacon/pipeline/perturbation.py#L387-L427), [decoder_expression_response.py](/downstream_tasks/gene_niche_perturbation/decoder_expression_response.py#L1-L8)

## Architecture: Two Perturbation Interfaces

The repository exposes two distinct, complementary perturbation pathways. The **expression-space pathway** is the primary KO/OE interface: `apply_gene_perturbation` edits the count matrix, after which the complete Stage 1 → Stage 2 → decoder pipeline produces new predicted expression, enabling *magnitude-level* response measurement. The **token-space pathway** (`InSilicoPerturberPipeline`) intervenes earlier — at the gene-token rank level — and measures how the Stage 1 encoder's *embedding geometry* shifts when a gene token is removed from the sequence. These serve different analytical questions: expression-space perturbation asks "what downstream genes respond," while token-space perturbation asks "which embeddings are structurally dependent on this gene."

```mermaid
flowchart TB
    subgraph EX["Expression-Space Interface (KO + OE)"]
        A[AnnData counts .X] --> B["apply_gene_perturbation<br/>(mode=knockout / overexpress)"]
        B --> C[perturbed_adata copy]
        C --> D[Tokenizer]
        D --> E[Stage 1 Encoder]
        E --> F[Stage 2 Latent + Decoder]
        F --> G["X_pred counts (obsm)"]
    end
    subgraph TK["Token-Space Interface (KO only)"]
        H[real_indices token ranks] --> I["apply_perturbation<br/>(gene token → PAD)"]
        I --> J[Stage 1 Encoder forward]
        J --> K["Gene embedding shift<br/>(cosine / L2)"]
    end
    G --> L["decoder_expression_response.py<br/>delta_log1p per gene"]
    K --> M["analyze_gene_impact<br/>top-changed genes"]
```

Sources: [perturbation.py](/brainbeacon/pipeline/perturbation.py#L387-L652), [gene_perturbation.py](/brainbeacon/pipeline/gene_perturbation.py#L150-L180), [perturbation.py](/brainbeacon/pipeline/perturbation.py#L95-L124)

## The Expression-Space Entrypoint: `apply_gene_perturbation`

The function `apply_gene_perturbation(adata, gene_list, mode=...)` is the single entrypoint for both KO and OE, and it is deliberately structured as a seven-step state machine operating on a **full copy** of the input AnnData — the original object is never mutated. Candidate cells are selected via explicit `target_obs_names`, an `obs`-column `filter_by` dict, or all cells; genes are resolved by Ensembl ID first with fallback to unique `var['gene_symbol']` matching (ambiguity raises immediately). The function returns two artifacts that downstream tooling depends on: `perturbed_adata` (same obs/var ordering as input, with edited `.X`) and `perturbed_cells` (the `obs_names` actually edited — the ground-truth "edited" set).

```mermaid
flowchart TD
    S1["Step 1<br/>Select candidate cells<br/>(target_obs_names | filter_by | all)"] --> S2["Step 2<br/>Resolve genes<br/>(Ensembl ID → gene_symbol fallback)"]
    S2 --> S3{"Step 3<br/>mode?"}
    S3 -- knockout --> S4["Step 4<br/>Gate: keep cells with<br/>expr > KO threshold"]
    S3 -- overexpress --> S5["Step 5<br/>Subsample by perturb_percent<br/>(seeded RNG)"]
    S4 --> S5
    S5 --> S6{"Step 6<br/>Apply edit"}
    S6 -- KO --> E1["X[cell, gene] = 0.0"]
    S6 -- OE --> E2["X[cell, gene] = value<br/>or max_val * multiplier"]
    E1 --> S7["Step 7<br/>Verbose summary"]
    E2 --> S7
    S7 --> OUT["(perturbed_adata, perturbed_cells)"]
```

Sources: [perturbation.py](/brainbeacon/pipeline/perturbation.py#L429-L463), [perturbation.py](/brainbeacon/pipeline/perturbation.py#L468-L495), [perturbation.py](/brainbeacon/pipeline/perturbation.py#L615-L652)

## Knockout Semantics: Perturbable-Cell Gating

KO is not a naive zero-fill. Because spatial transcriptomics platforms differ radically in panel width, the function gates perturbations by an **effective expression threshold** so that genes with negligible expression are not "knocked out" (an edit with no biological meaning). When `knockout_expr_threshold="auto"` (the default), the threshold is data-driven: if `adata.n_vars < knockout_var_cutoff` (default 1000) — a targeted panel such as Xenium — the threshold is `0.0` (expr > 0); for whole-transcriptome assays such as Stereo-seq, it is `knockout_high_var_threshold` (default 5.0). With `knockout_only_expressed=True`, cells expressing the target gene below this threshold are **excluded** from the perturbation set, and an empty result raises an error rather than silently returning nothing.

| Parameter | Default | Behavior |
|---|---|---|
| `knockout_only_expressed` | `True` | Restrict KO to cells expressing the target above threshold |
| `knockout_expr_threshold` | `"auto"` | `"auto"` resolves by panel width; else float threshold |
| `knockout_var_cutoff` | `1000` | Gene-count boundary separating panel vs. whole-transcriptome regimes |
| `knockout_high_var_threshold` | `5.0` | Threshold used in whole-transcriptome regime |
| Effective threshold (panel) | `0.0` | Any detected expression qualifies |
| Effective threshold (whole-txome) | `5.0` | Suppresses low-count noise KO |

Sources: [perturbation.py](/brainbeacon/pipeline/perturbation.py#L403-L418), [perturbation.py](/brainbeacon/pipeline/perturbation.py#L500-L540), [perturbation.py](/brainbeacon/pipeline/perturbation.py#L588-L589)

> [!TIP]
> The `perturbed_cells` index returned by `apply_gene_perturbation` is not a convenience log — it is the *edited ground truth* consumed downstream. `decoder_expression_response.py` requires this exact list (via `--edited-cells`) to split response statistics into `edited` vs `unedited` groups, so persist it to a text file immediately after perturbation.

## Overexpression Semantics: Absolute Value Injection

OE replaces the target gene's expression in selected cells with a new absolute count. Two mutually compatible specification channels exist: an explicit `value` (direct count assignment) or a `multiplier` (default `2`). Under multiplier mode, the reference level is the **dataset-wide maximum** of the target gene across all cells — `max_val * multiplier` — not the per-cell value. This design decision means every selected cell receives the identical, supra-physiological expression level, producing a uniform gain-of-function signal; it also makes OE results sensitive to outliers in the baseline data, since one extreme-expressing cell shifts the injected value for all perturbed cells.

Sources: [perturbation.py](/brainbeacon/pipeline/perturbation.py#L591-L610)

## KO vs. OE: Side-by-Side

| Dimension | Knockout (KO) | Overexpress (OE) |
|---|---|---|
| Edit operation | `X[cell, gene_idx] = 0.0` | `X[cell, gene_idx] = value` or `max_val * multiplier` |
| Default intensity | N/A (silent) | `multiplier=2` × dataset max |
| Cell gating | Expression-threshold filter, only-expressing cells | No expression filter |
| Subsampling | Shared `perturb_percent` + `random_state` | Shared `perturb_percent` + `random_state` |
| Selectable subset | `target_obs_names` / `filter_by` / all | `target_obs_names` / `filter_by` / all |
| Return contract | `(perturbed_adata, perturbed_cells)` | `(perturbed_adata, perturbed_cells)` |
| Failure mode | Error if zero cells pass threshold | Error if neither `value` nor `multiplier` given |
| Token-space analog | Gene token replaced with PAD in `InSilicoPerturberPipeline` | Not implemented at token level |

Sources: [perturbation.py](/brainbeacon/pipeline/perturbation.py#L585-L613), [perturbation.py](/brainbeacon/pipeline/perturbation.py#L545-L575)

> [!TIP]
> OE's `multiplier` references the global column maximum of the target gene, computed once from the *unperturbed* matrix. If you need per-cell fold-changes (e.g., "double each cell's own expression"), pass a per-cell computed vector through `target_obs_names` batches with explicit `value`, since the multiplier path cannot express cell-relative scaling.

## Quantifying the Response: Decoder Count Deltas

After editing, the paired baseline/perturbed AnnData objects run through the full inference stack (tokenization → Stage 1 → Stage 2 → ZINB-style decoder — see [Tokenization Pipeline](6-tokenization-pipeline) and [Latent VAE and Reconstruction Objectives](11-latent-vae-and-reconstruction-objectives)), each producing an H5AD with decoder-predicted counts in `obsm['X_pred']`. The standalone CLI `decoder_expression_response.py` then computes the response profile: for each gene and each group (`edited` / `unedited`), it reports `delta_log1p = mean(log1p(perturbed counts)) − mean(log1p(baseline counts))`, evaluated strictly on the **same cells in both files** to guarantee a paired comparison. The script enforces unique `obs_names`/`var_names`, identical gene sets across the pair, finite nonnegative count predictions, and supports memory-batched accumulation plus backed-mode H5AD reading for large datasets.

| CLI Argument | Required | Role |
|---|---|---|
| `baseline` | Yes | Stage 2 result H5AD with `obsm['X_pred']` |
| `perturbed` | Yes | Perturbed counterpart, same gene IDs in `var_names` |
| `--edited-cells` | Yes | Text file of edited cell IDs (from `perturbed_cells`) |
| `--evaluation-cells` | No | Restrict stats to a shared cell subset |
| `--output` | Yes | CSV: `group, n_cells, gene_id, gene_symbol, baseline_mean_log1p, perturbed_mean_log1p, delta_log1p` |

Sources: [decoder_expression_response.py](/downstream_tasks/gene_niche_perturbation/decoder_expression_response.py#L51-L83), [decoder_expression_response.py](/downstream_tasks/gene_niche_perturbation/decoder_expression_response.py#L86-L117)

## Token-Level KO: Embedding-Shift Analysis

The second interface, `InSilicoPerturberPipeline` in both pipeline modules, performs KO by **deleting the gene's token from the rank-ordered token sequence** rather than editing counts. In `gene_perturbation.py`, `apply_perturbation` replaces every occurrence of the target gene index with the padding token (index 1) and updates the attention mask, after which `infer` executes a **paired dual forward pass** — baseline then perturbed — through the Stage 1 encoder, collecting per-gene token embeddings from both runs. In `perturbation.py`, the analogous `perturb_batch` path additionally supports cell sampling (`sample_cells` / `sample_ratio`) and emits both cell-level (masked mean-pooled) and gene-level cosine similarities between baseline and perturbed states, with `get_perturb_info` recording per-cell metadata: perturbed token ranks, perturbed-gene count, and expressed-gene count.

Sources: [gene_perturbation.py](/brainbeacon/pipeline/gene_perturbation.py#L244-L271), [gene_perturbation.py](/brainbeacon/pipeline/gene_perturbation.py#L276-L377), [perturbation.py](/brainbeacon/pipeline/perturbation.py#L240-L248), [perturbation.py](/brainbeacon/pipeline/perturbation.py#L268-L367)

The downstream analysis layer transforms these paired embeddings into interpretable rankings. `analyze_gene_impact` computes per-gene change scores (`1 − cosine` or L2 distance) for perturbed cells and extracts top-k responders; `get_gene_change_matrix` aggregates these into a gene × cell matrix; and the plotting utilities (`plot_top_changed_gene_frequency`, `plot_gene_change_heatmap`, `plot_top_perturbed_genes_spatial`) visualize responder frequency across cells, clustermap the change matrix (with per-gene z-scoring), and project top responder expression back onto spatial coordinates. This token-space readout complements the decoder-based response and feeds naturally into the workflows described in [Interpretability Analysis](22-interpretability-analysis).

Sources: [gene_perturbation.py](/brainbeacon/pipeline/gene_perturbation.py#L389-L450), [gene_perturbation.py](/brainbeacon/pipeline/gene_perturbation.py#L505-L554), [gene_perturbation.py](/brainbeacon/pipeline/gene_perturbation.py#L453-L502), [gene_perturbation.py](/brainbeacon/pipeline/gene_perturbation.py#L556-L598)

## Validating Virtual Perturbations Against Real Data

For benchmarking against experimental ground truth (the scenario behind the `05_experimental_ko.ipynb` / `05_experimental_oe.ipynb` tutorials), `perturbation.py` provides a validation triad. `align_public_perturbation_pair` intersects `obs_names` (and optionally `var_names`) between baseline and virtual AnnData; `public_perturbation_condition_masks` extracts control and `real_perturb` cells from `obs['condition']`; and `compute_public_perturbation_embedding_metrics` compares the **virtual perturbation trajectory** (control cells: baseline → virtual) against the **real perturbation trajectory** (control cells → real perturbed cells) using cosine/Euclidean distance to the real centroid, mean shift-vector cosine alignment, and MMD with a median-heuristic RBF kernel (capped at 500 sampled cells). The `fraction_cells_cosine_improved` and `fraction_cells_euclidean_improved` metrics quantify what proportion of cells moved in the biologically correct direction.

```mermaid
flowchart LR
    A["baseline AnnData<br/>(control + real_perturb)"] --> B[align_public_perturbation_pair]
    C["virtual AnnData<br/>(control cells, virtually edited)"] --> B
    B --> D["public_perturbation_condition_masks"]
    D --> E["compute_public_perturbation_embedding_metrics"]
    E --> F["delta_cosine / delta_euclidean<br/>vs real centroid"]
    E --> G["MMD virtual-vs-real<br/>(median-heuristic RBF)"]
    E --> H["embedding_shift_cosine<br/>(real shift vs virtual shift)"]
```

Sources: [perturbation.py](/brainbeacon/pipeline/perturbation.py#L698-L712), [perturbation.py](/brainbeacon/pipeline/perturbation.py#L715-L732), [perturbation.py](/brainbeacon/pipeline/perturbation.py#L735-L799)

## End-to-End Workflow

The reference workflows live in `downstream_tasks/gene_niche_perturbation/` — `GNP_KO.ipynb` and `GNP_OE.ipynb` — which operate on Ma2024 aging mouse Stereo-seq data and wire together perturbation, niche context, and analysis imports (`apply_gene_perturbation`, `inject_cells_into_niche`, embedding-similarity analyzers, GSEA via `gseapy`). The canonical KO execution sequence:

1. Load and preprocess the spatial AnnData; select target gene(s) and candidate cell population.
2. Call `apply_gene_perturbation(..., mode="knockout")`; capture `perturbed_adata` and write `perturbed_cells` to a text file.
3. Run the embedding/inference pipeline on **both** baseline and perturbed copies (paired, unshuffled ordering).
4. Export both Stage 2 results as H5AD with `obsm['X_pred']`.
5. Run `python decoder_expression_response.py baseline.h5ad perturbed.h5ad --edited-cells ids.txt --output response.csv`.
6. Interpret `delta_log1p` per gene; optionally stratify by cell type via `--evaluation-cells`, and follow with enrichment analysis.

For OE, only steps 2 changes: `mode="overexpress"` with `value` or `multiplier`. The spatial-context extension of this workflow — injecting perturbed cells back into a neighborhood and measuring niche-level effects — is covered in [Cell Niche Perturbation](18-cell-niche-perturbation). Notebook-level walkthroughs, including the aging-cohort KO/OE studies and experimental-validation cases, are indexed in the [Tutorial Notebooks Guide](4-tutorial-notebooks-guide).

Sources: [GNP_KO.ipynb](/downstream_tasks/gene_niche_perturbation/GNP_KO.ipynb#L4-L10), [GNP_KO.ipynb](/downstream_tasks/gene_niche_perturbation/GNP_KO.ipynb#L46-L68), [decoder_expression_response.py](/downstream_tasks/gene_niche_perturbation/decoder_expression_response.py#L86-L117)

## API Surface Summary

The documented public API for this feature is minimal by design — a single perturbation entrypoint plus the niche injection utility exported from `brainbeacon.pipeline.perturbation`, per the Sphinx autosummary in `docs/api/perturbation.md`. Configuration of model dimensions, context lengths, and ESM embedding paths flows through the standard config system rather than perturbation-specific parameters; see [Configuration System Reference](19-configuration-system-reference) for the underlying keys (notably `context_length`, `num_neighbors`, and `ems_embedding_dim` consumed during model reconstruction in both pipelines).

| API Symbol | Module | Purpose |
|---|---|---|
| `apply_gene_perturbation` | `brainbeacon.pipeline.perturbation` | Expression-space KO/OE on AnnData |
| `inject_cells_into_niche` | `brainbeacon.pipeline.perturbation` | Spatial niche re-integration (see [Cell Niche Perturbation](18-cell-niche-perturbation)) |
| `InSilicoPerturberPipeline` | `brainbeacon.pipeline.perturbation` / `.gene_perturbation` | Token-level KO with dual-pass embedding comparison |
| `analyze_gene_impact` / `get_gene_change_matrix` | `brainbeacon.pipeline.gene_perturbation` | Token-space responder ranking and matrixization |
| `decoder_expression_response.py` (CLI) | `downstream_tasks.gene_niche_perturbation` | Paired `delta_log1p` response summary |

Sources: [perturbation.md](/docs/api/perturbation.md#L1-L12), [gene_perturbation.py](/brainbeacon/pipeline/gene_perturbation.py#L21-L50)

## Where to Go Next

Having mastered virtual single-gene perturbation, the natural progression through the catalog extends this capability in three directions: extend the perturbation unit from genes to entire spatial neighborhoods with [Cell Niche Perturbation](18-cell-niche-perturbation); understand the Stage 2 machinery your perturbed counts pass through in [Latent VAE and Reconstruction Objectives](11-latent-vae-and-reconstruction-objectives) and [Spatial Masking and Patch Sampling](12-spatial-masking-and-patch-sampling); or dive into the mechanistic interpretation of embedding shifts in [Interpretability Analysis](22-interpretability-analysis). For a refresher on how the edited counts become token sequences in the first place, revisit [Tokenization Pipeline](6-tokenization-pipeline) and the rank-based ordering assumptions described in [Pretraining Dataset and Masking Strategy](9-pretraining-dataset-and-masking-strategy).
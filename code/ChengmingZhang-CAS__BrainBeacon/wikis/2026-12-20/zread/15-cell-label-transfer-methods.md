

Cell label transfer is the downstream application where a **reference** dataset with known cell-type labels teaches a model how to annotate an unlabeled **query** dataset — typically a spatial transcriptomics (ST) slice annotated from single-nucleus RNA-seq (snRNA-seq). BrainBeacon implements this not as a single algorithm but as a layered system: a set of interchangeable **embedding-space classifiers**, a **cross-domain gene alignment** layer built on homology groups, a **BB mean-corrected marker** selection framework, and an optional **fit-based deep transfer** workflow that fine-tunes the frozen two-stage backbone. This page explains how these layers fit together, what each method assumes, and how to choose between them. For hands-on species-specific walkthroughs, see [Cross-Species Annotation Workflows](16-cross-species-annotation-workflows).

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L1-L21), [label_transfer.py](brainbeacon/evaluation/label_transfer.py#L17-L28)

## Architecture: Three Method Families on a Shared Foundation

Every transfer path in BrainBeacon shares the same substrate — cell embeddings produced by the frozen Stage 1 encoder, and (for cross-domain queries) a gene space aligned through `homo_connect_id` homology groups rather than raw gene-name intersections. On top of that substrate sit three method families: **instant classifiers** that operate directly on embeddings, **marker-profile methods** that score cells against label-specific homology-group signatures, and the **fit-based transfer loop** that lightly adapts Stage 2 with projection, classification, and teacher-distillation heads. The evaluation module mirrors the classifier API so benchmarks and production runs use identical logic.

```mermaid
graph TB
    subgraph Shared["Shared Foundation"]
        S1["Stage 1 cell embeddings<br/>(obsm['bb_emb'])"]
        ALIGN["Gene alignment layer<br/>(gene / homo modes)"]
        HMC["BB mean-corrected expression<br/>(lib 1e4 ÷ gene mean)"]
    end

    subgraph F1["Family 1: Embedding Classifiers"]
        KNN["run_knn_voting<br/>native / hnsw / faiss"]
        PROT["run_prototype_classifier<br/>(nearest centroid)"]
        LR["run_logreg_classifier"]
    end

    subgraph F2["Family 2: Marker-Profile Transfer"]
        MS["compute_ref_homo_marker_scores"]
        SEL["select_ref_homo_marker_space<br/>(subclass / hier)"]
        PROF["homo_profile_matrix<br/>+ profile_similarity"]
    end

    subgraph F3["Family 3: Fit-Based Deep Transfer"]
        FIT["fit_label_transfer"]
        ENC["encode_label_transfer"]
    end

    S1 --> KNN & PROT & LR
    ALIGN --> MS & FIT
    HMC --> MS & PROF & FIT
    MS --> SEL
    FIT --> ENC
    EVAL["evaluation/label_transfer.py<br/>(mirrored classifiers + metrics)"] -.-> KNN & PROT & LR
```

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L130-L139), [label_transfer.py](brainbeacon/evaluation/label_transfer.py#L109-L117)

All three families are dispatched through one uniform entry point, `run_label_transfer`, which maps a `method` string (`native`, `hnsw`, `faiss`, `prototype`, `logreg`) to its implementation. The identical dispatcher exists in the evaluation module, meaning a method chosen in a tutorial notebook translates unchanged to benchmark scripts.

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L130-L139), [label_transfer.py](brainbeacon/evaluation/label_transfer.py#L109-L117)

## Family 1: Embedding-Space Classifiers

The most direct transfer strategy treats label transfer as supervised classification in embedding space: fit a classifier on `X_ref` with labels `y_ref`, then predict on `X_query`. BrainBeacon ships three classifiers, each wrapped in a single function in the pipeline module.

**KNN voting** (`run_knn_voting`) is the workhorse and supports three interchangeable backends. The `native` backend uses scikit-learn's `KNeighborsClassifier` with distance weighting; `hnsw` builds an approximate-nearest-neighbor graph via `hnswlib` for large references; `faiss` uses exact flat indexes (`IndexFlatL2` for euclidean, `IndexFlatIP` on L2-normalized vectors for cosine) and can be moved to GPU with `faiss.index_cpu_to_gpu`. Reproducibility with FAISS + CUDA is protected by setting `CUBLAS_WORKSPACE_CONFIG=:4096:8` at module import.

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L24-L102)

**Prototype classification** (`run_prototype_classifier`) computes one centroid per label as the mean reference embedding, then assigns each query cell to the nearest centroid under euclidean distance or cosine similarity. It is the cheapest method — useful as a fast baseline and as the conceptual core of the marker-profile family below.

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L105-L120)

**Logistic regression** (`run_logreg_classifier`) fits a linear multinomial model over embeddings, which tends to produce smoother decision boundaries than KNN when reference labels are abundant but embedding clusters are elongated or overlapping.

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L123-L128)

| Method | `method` value | Backend | Approximate NN | GPU | Unassigned support |
|---|---|---|---|---|---|
| KNN voting | `native` | scikit-learn `KNeighborsClassifier` | No (exact) | No | ✅ threshold on top-T similarity |
| KNN voting | `hnsw` | hnswlib HNSW graph | Yes | No | ❌ majority vote only |
| KNN voting | `faiss` | FAISS flat index (L2 / IP) | No (exact) | ✅ `device="cuda"` | ❌ majority vote only |
| Prototype | `prototype` | NumPy centroids | — | No | ❌ |
| Logistic regression | `logreg` | scikit-learn `LogisticRegression` | — | No (parallel `n_jobs=-1`) | ❌ |

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L24-L128)

### The Unassigned Mechanism

Only the `native` backend supports abstention. When `unassigned_threshold` is set, the code retrieves distances to all K neighbors, keeps only the top `T = sqrt(K)` closest, converts distances into similarities (directly for cosine, min-max rescaled otherwise), and computes a distance-weighted mean similarity per query cell. Cells whose weighted mean similarity falls below the threshold are relabeled `"unassigned"` — a critical safeguard when the query contains cell types absent from the reference.

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L40-L66)

> [!TIP]
> The unassigned check uses only the top √K neighbors rather than all K. This makes the abstention signal sensitive to the *closest* neighborhood: a query cell sitting near a tight reference cluster stays assigned even if its wider K-ring is mixed. When tuning the threshold on unfamiliar data, start with cosine metric and small K (e.g., 15–30) so the top-T window remains informative.

## Family 2: Cross-Domain Alignment and Marker-Profile Transfer

When reference and query come from different species, assays, or panels, raw `var_names` intersections become unusable. The pipeline's alignment layer maps every dataset's genes to **homology-group IDs** (`homo_connect_id`) stored in `gene_dict.var`, then restricts all datasets to the intersection of homology groups.

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L159-L182)

`build_gene_dict_maps` constructs per-species lookup tables that resolve a gene through multiple identifier namespaces (`var_names`, `ensembl_id`, `gene_id`, `gene_symbol`, `genenames`), and `annotate_homo_ids` fills `adata.var["homo_connect_id"]` from either existing annotations or these maps. `filter_all_by_common_homo` then intersects the homology sets across all datasets and reports per-dataset mapping statistics (genes before, mapped, unique groups, retained).

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L185-L269)

For the multi-query case (one reference, several query slices), `align_ref_query_list_genes` offers both modes: `mode="gene"` performs a plain `var_names` intersection across all inputs, while `mode="homo"` intersects homology groups and keeps *every* gene whose group survives — the function explicitly notes this avoids over-restricting cross-species data, since many-to-one and many-to-many homolog mappings are preserved rather than collapsed.

| Alignment mode | Mechanism | Best for | Preserves many-to-one homologs? |
|---|---|---|---|
| `mode="gene"` | intersect `var_names` across ref + all queries | Same-species, same-panel data | n/a |
| `mode="homo"` | intersect `homo_connect_id` groups; keep all genes per surviving group | Cross-species / cross-panel transfer | ✅ (deliberately not collapsed) |

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L1182-L1349)

### BB Mean-Corrected Homology Profiles

Aligned genes alone do not make expression comparable across domains. The pipeline builds profiles on **mean-corrected expression**: each cell's counts are library-normalized to 1e4, then divided by an aligned per-gene mean vector derived from the gene dictionary (`mean_vector_for_adata` → `corrected_expression_matrix`). Gene-level values are then averaged into a fixed homology-group feature space by `homo_profile_matrix_from_expression`, which builds a sparse gene→group mapping weighted by the inverse of each group's gene count so multi-gene groups contribute a proper mean.

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L272-L325)

> [!TIP]
> The mean-correction (`lib 1e4 ÷ gene mean`) is the same transform exposed as the `lib_hmc` transform in the evaluation module's profile-evaluation toolkit. If your downstream comparison diverges between notebook results and evaluation results, first confirm both sides use `lib_hmc` — the alternatives `lib_log1p` (conventional log-normalization) and `lib` (depth-only) intentionally produce different profile scales.

### Reference Marker Selection

The marker layer asks: which homology groups best *discriminate* each reference label? `compute_ref_homo_marker_scores` computes, per label, the class mean and the "rest" mean over mean-corrected expression, and offers two scoring modes: `marker_score_mode="second"` scores each gene against the **nearest other subclass** (a margin criterion), while `"rest"` scores against all other cells. Genes are filtered to available homology groups with positive mean expression, sorted by score, deduplicated per group, and capped at `topk_per_label`.

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L328-L433)

`select_ref_homo_marker_space` wraps this in two selection strategies. `selection_mode="subclass"` runs one flat pass over subclass labels. `selection_mode="hier"` runs a first pass over class labels, then per-class passes over subclasses, merging the results via `combine_hier_homo_marker_selections` — producing marker groups annotated with `marker_level:class` / `marker_level:subclass` provenance. Separately, `apply_reference_label_space` controls which reference labels are even eligible for transfer: `mode="shared"` restricts both reference and evaluator to labels shared between them, while `mode="all"` keeps all reference labels and records the evaluable subset in `adata.uns`.

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L436-L587)

The evaluation module completes this family with label-profile similarity readouts: `centroid_matrix` builds L2-normalized label centroids, and `profile_similarity` compares query-to-reference profiles by cosine, Pearson (`pcc`), or Spearman (`spearman`) correlation — the latter two operating on mean-centered (and rank-transformed, for Spearman) rows.

Sources: [label_transfer.py](brainbeacon/evaluation/label_transfer.py#L164-L214)

## Family 3: Fit-Based Deep Transfer

For the highest-fidelity path, `fit_label_transfer` lightly adapts the pretrained Stage 2 model to the transfer task while keeping Stage 1 frozen. Its behavior is governed by four opt-in flags read from `stage2_config["label_transfer"]` via `_get_label_transfer_config`:

| Flag | Effect when `True` |
|---|---|
| `use_expr` | Adds an expression-space projector fitted on reference/query features (`_fit_transfer_expression`) |
| `use_cls` | Adds a classification head over reference labels (requires ≥ 2 classes) |
| `use_teacher` | Builds a soft-label teacher from reference neighborhoods and applies distillation loss — **requires `use_cls=True`** |
| `use_homo` | Enables homology-group feature inputs in the transfer dataset |

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L2081-L2096), [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L2826-L2874)

The fit loop itself is conventional but carefully engineered: embeddings for all domains are produced once by the frozen Stage 1 (`_transfer_stage1_embeddings` → `_encode_transfer_stage1`, which reuses native tokenization and masked weighted pooling); an AdamW optimizer with 5-epoch linear warmup, gradient clipping at 2.0, and a `ReduceLROnPlateau` scheduler trains the model; a monitoring split selects the best epoch, and the docstring is explicit that *query true labels are never used* and the monitoring split is not a held-out test. Spatial domains get coordinates; `snrna`-assay inputs are forced non-spatial and lose their positional features.

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L2682-L2759), [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L2891-L2958)

With all four flags off, `fit_label_transfer` delegates to `_fit_transfer_legacy`, which routes through the original `run_stage2_pipeline` (optionally fitting jointly on reference + queries when `recon_scope="joint"`) and saves a checkpoint under `output_dir/transfer_model.pt`. This legacy route preserves the historical update order via `steps_per_dataset=1` and returns a bundle flagged `legacy: True`, so downstream encoding knows to use the full native Stage 2 pipeline instead of the fitted fusion model.

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L2782-L2823)

After fitting, `encode_label_transfer` produces latents for any cohort. It validates uniqueness of cell/gene IDs, restricts the query to the saved homology panel (raising `The query does not cover every saved HOMO group` if the panel is incomplete), and — importantly — fits normalization **without any true labels**. A saved cohort name must reproduce the original cell order exactly; a new complete slice should use a new name.

```mermaid
sequenceDiagram
    participant Ref as Reference (labeled)
    participant Q as Queries (unlabeled)
    participant Fit as fit_label_transfer
    participant Enc as encode_label_transfer
    participant M as Fitted transfer model

    Ref->>Fit: labels + AnnData
    Q->>Fit: AnnData (no labels used)
    Fit->>Fit: frozen Stage 1 embeddings (once)
    Fit->>Fit: projector / teacher / panel setup
    Fit->>Fit: Stage 2 loop (warmup, clip 2.0, best-epoch)
    Fit->>Enc: bundle (model, panel, projector, stats)
    Q->>Enc: full query slice
    Enc->>M: validate HOMO panel coverage
    M-->>Enc: latents (batched, fixed RNG contexts)
    Enc-->>Q: obsm latents for downstream classifiers
```

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L2960-L3005), [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L3008-L3049)

### Spatial Smoothing for ST Queries

ST queries benefit from a spatial prior: `manual_spatial_smooth` builds a KNN graph over `obsm["spatial"]`, derives a Gaussian bandwidth σ (median, mean, or fixed neighbor distance), and propagates expression through a row-normalized weighted adjacency. In the transfer path, `_transfer_stage1_view` applies this with alpha blending — `X ← (1-α)·X + α·smoothed` — using the median-neighbor-distance σ, and skips smoothing for snRNA-seq inputs while also disabling deviation and density features for them. Each query can control this independently through `transfer_spatial` options; if no transfer mode is active, the code enforces that spatial controls remain untouched.

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L641-L694), [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L2650-L2679)

## Evaluation-Side Readouts and Posthoc Transforms

The evaluation module extends the transfer toolkit with a **posthoc transform** layer applied pairwise to ref/query features before any classifier: `raw`, `l2`, three centering variants (`global_center`, `within_center`, `ref_center`), PCA with optional first-component removal (`pca`, `pca_rmPC1`), and L2-renormalized combinations (`global_center_l2`, `within_center_l2`, `ref_center_l2`). PCA is fitted on the reference and applied to both sides, so query cells never leak into the projection. Natural cortical-layer ordering of labels (`L2/3` before `L4`, inhibitory subclasses by canonical priority) is handled by `label_order`, keeping confusion matrices and heatmaps consistently sorted across scripts.

| Transform | Description | Use when |
|---|---|---|
| `raw` | no-op baseline | embeddings already comparable |
| `l2` | row-wise L2 normalization | magnitude drift between batches |
| `global_center` / `within_center` / `ref_center` | subtract joint / per-domain / reference mean | domain shift in means |
| `pca` / `pca_rmPC1` | PCA on ref, applied to query (50 PCs default; PC1 removable) | dominant technical direction suspected |
| `*_l2` variants | centering followed by L2 renormalization | combining the above |

Sources: [label_transfer.py](brainbeacon/evaluation/label_transfer.py#L120-L161), [label_transfer.py](brainbeacon/evaluation/label_transfer.py#L359-L400)

For expression-level (non-embedding) comparisons, `expression_matrix_for_profile_eval` generates the three transform variants discussed above, and `direct_gene_profile_pair` / `homo_profile_pair` assemble matched ref/query matrices on exact shared genes or homology-averaged profiles respectively — the two `profile_eval_gene_mode_label` values `gene-matched` and `homo-mean`.

Sources: [label_transfer.py](brainbeacon/evaluation/label_transfer.py#L226-L335)

## Choosing a Method: A Decision Guide

```mermaid
flowchart TD
    A["Label transfer task"] --> B{"Same species &<br/>overlapping gene panel?"}
    B -- Yes --> C{"Reference size?"}
    C -- "Large (>100k cells)" --> D["faiss KNN<br/>(GPU exact IP on L2-normalized)"]
    C -- "Small / medium" --> E{"Novel cell types expected<br/>in query?"}
    E -- Yes --> F["native KNN<br/>+ unassigned_threshold"]
    E -- No --> G["prototype (fast baseline)<br/>or logreg (smooth boundaries)"]
    B -- No --> H{"Need label-aware<br/>feature engineering?"}
    H -- Yes --> I["Marker-profile transfer<br/>(homo alignment + marker scores,<br/>hier mode for class→subclass)"]
    H -- No --> J["fit_label_transfer<br/>with use_homo, optional<br/>use_cls/use_teacher/use_expr"]
    I --> K{"Very large panel gap or<br/>domain shift persists?"}
    J --> K
    K -- Yes --> L["Add posthoc transforms<br/>(center/pca_rmPC1) +<br/>profile_similarity (pcc/spearman)"]
    K -- No --> M["Done — evaluate"]
```

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L130-L139), [label_transfer.py](brainbeacon/evaluation/label_transfer.py#L373-L400)

A few practical defaults worth internalizing: the pipeline module and evaluation module deliberately duplicate the classifier API, so a method string tuned in evaluation notebooks is production-ready; multi-query transfer should prefer `mode="homo"` alignment unless inputs share a panel; and the legacy route exists specifically so that "all flags off" reproduces the original embedding pipeline rather than introducing new preprocessing. Legacy variants of the pipeline (`cell_label_transfer_old.py`, `cell_label_transfer_raw.py`) remain in the repository for reproducibility of historical runs.

Sources: [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L1182-L1199), [cell_label_transfer.py](brainbeacon/pipeline/cell_label_transfer.py#L2845-L2858)

## Related Pages and Next Steps

- To understand where `bb_emb` comes from and how pooling weights are computed before classification, read [Cell and Gene Embedding Pipelines](13-cell-and-gene-embedding-pipelines) and [Pooling and Readout Strategies](14-pooling-and-readout-strategies).
- For the homology resources (`gene_dict.h5ad`, ESM2 embeddings) that power `mode="homo"` alignment, see [Prior Knowledge: Homology and ESM2 Embeddings](8-prior-knowledge-homology-and-esm2-embeddings).
- To run the complete species-pair workflows built on these methods, continue to [Cross-Species Annotation Workflows](16-cross-species-annotation-workflows).
- For how transfer outputs are scored (ARI, classification reports, profile-similarity benchmarks), see [Clustering and Annotation Metrics](20-clustering-and-annotation-metrics) and [Benchmark Scripts for Public Datasets](21-benchmark-scripts-for-public-datasets).
- The `label_transfer` config block consumed by `fit_label_transfer` is documented in [Configuration System Reference](19-configuration-system-reference).
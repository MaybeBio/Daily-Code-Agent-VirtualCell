

Cross-species cell annotation in BrainBeacon answers a concrete question: given a labeled reference from one species (e.g., macaque snRNA-seq) and an unlabeled query from another (e.g., human Stereo-seq), can we project the reference's cell-type labels onto the query in a biologically faithful way? The workflow rests on two pillars — **homology-based gene-space alignment** that maps every dataset into a shared ortholog vocabulary, and a **fine-tuned shared embedding space** where a lightweight classifier (kNN, prototype, or logistic regression) performs the actual transfer. This page covers the alignment machinery in `cell_label_transfer.py`, the fine-tune → embed → transfer pipeline as executed in the `downstream_tasks/cell_label_transfer/` notebooks, and the marker-guided and evaluation utilities that harden the result.

Sources: [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L24-L139), [macaque_snrna_to_st.ipynb](/downstream_tasks/cell_label_transfer/macaque_snrna_to_st.ipynb#L8-L23)

## Architectural Overview

The end-to-end flow treats cross-species annotation as a *representation alignment* problem rather than a batch-correction problem. Instead of forcing raw expression matrices into a common matrix, each dataset is tokenized and encoded independently after its genes are re-anchored to a target species' namespace via an ortholog table. The pretrained BrainBeacon checkpoint (`epoch_0_step_800000_0.33B.pt`) provides the backbone; a Flowformer encoder head is then fine-tuned jointly over reference and query so both land in one embedding space, and label transfer reduces to nearest-neighbor voting in that space.

```mermaid
flowchart TD
    A[Reference AnnData<br/>species A, labeled] --> B[_preprocess_one_adata<br/>convert_id=False]
    C[Query AnnData<br/>species B, unlabeled] --> D[_preprocess_one_adata<br/>convert_id=True + homology_df]
    H[(Homology CSV<br/>one-to-one orthologs)] --> D
    G[(gene_dict.h5ad<br/>homo_connect_id)] --> E[align_ref_query_genes<br/>mode=homo]
    B --> E
    D --> E
    E --> F[train_encoder_on_multi_adata<br/>fine-tune Flowformer jointly]
    P[(Pretrained BB checkpoint)] --> F
    F --> X[run_bbcellformer_pipeline<br/>obs m: X_emb]
    X --> K[run_knn_voting / prototype / logreg]
    K --> Y[predicted_label + confidence<br/>spatial visualization]
```

Sources: [macaque_snrna_to_st.ipynb](/downstream_tasks/cell_label_transfer/macaque_snrna_to_st.ipynb#L66-L91), [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L886-L1045)

## Homology Resources: Two Complementary Vocabularies

The repository ships two distinct homology artifacts, and understanding their division of labor is essential. The **gene dictionary** (`prior_knowledge/gene_dict.h5ad`) is an AnnData whose `var` table carries per-species gene identifiers (`ensembl_id`, `gene_id`, `gene_symbol`, `genenames`) plus a `species` column and a `homo_connect_id` grouping column; `build_gene_dict_maps` compiles this into per-species lookup tables that resolve any identifier style to a homology group. The **homology CSV** used by the notebooks (`mart_export.humanMacaqeMarmosetMouse.oneToOneOrth.ensembl91.20220428.csv`) is a BioMart one-to-one ortholog export across human, macaque, marmoset, and mouse, consumed directly by `map_homologs` during preprocessing.

Sources: [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L159-L182), [macaque_snrna_to_st.ipynb](/downstream_tasks/cell_label_transfer/macaque_snrna_to_st.ipynb#L151-L157)

Three functions operationalize the gene-dictionary route. `homo_ids_for_adata` resolves each gene in an AnnData's `var` table through multiple identifier columns in priority order, `annotate_homo_ids` returns a copy with the resolved `homo_connect_id` column attached (respecting pre-existing valid annotations), and `filter_all_by_common_homo` intersects homology groups across a dict of datasets — critically, it **retains all genes sharing a homo group without collapsing many-to-one mappings**, trading matrix width for information preservation, and emits both a summary DataFrame (`n_vars_before_homo` → `n_vars_after_homo` per dataset) and a per-group count audit table.

Sources: [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L185-L269)

For the pairwise ref/query case, `align_ref_query_genes` offers two modes. Mode `"gene"` performs a direct `var_names` intersection — appropriate after `map_homologs` has already rewritten both datasets into the target species' gene symbols. Mode `"homo"` maps each dataset's genes through the gene dictionary and keeps genes whose `homo_connect_id` appears in both, which the docstring notes **avoids over-restricting cross-species data by direct var_names intersection**. The list variant `align_ref_query_list_genes` generalizes this to one reference plus multiple queries simultaneously.

Sources: [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L1060-L1180), [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L1182-L1199)

| Alignment tool | Input | Strategy | When to use |
|---|---|---|---|
| `map_homologs` | homology CSV | Rewrite source gene symbols → target species symbols; sum counts on duplicate targets | Query preprocessing (notebook route) |
| `align_ref_query_genes` mode=`"gene"` | Preprocessed ref + query | Direct `var_names` intersection | Post-conversion symbol alignment |
| `align_ref_query_genes` mode=`"homo"` | gene_dict + both datasets | Intersect `homo_connect_id` groups | Heterogeneous ID namespaces |
| `filter_all_by_common_homo` | Dict of datasets + gene_dict | Global ortholog-group intersection, no many-to-one collapse | Multi-dataset / hierarchical transfer |

Sources: [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L1400-L1448), [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L1093-L1180), [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L221-L269)

## Cross-Species Preprocessing Inside `preprocess_one_adata`

`preprocess_one_adata` is the single entry point that both notebooks route through, and its branch structure encodes the cross-species decision explicitly. Common steps run first for every dataset: ensure a `genenames` column exists, project spatial coordinates from `obsm["spatial"]` or `rx/ry`/`x/y`/`coor_x`/`coor_y` observation columns, apply Gaussian-kernel spatial smoothing into a `smooth` layer (skipped for `assay == "snrna"`), then dynamic light QC (`min_genes = min(200, 1% of n_vars)`, `min_cells = 3`), optional marker computation, and HVG selection with optional marker-gene forcing via `apply_hvg_with_add` (supporting `seurat_v3` and `seurat` flavors).

Sources: [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L886-L1016)

The decisive fork is at step 6: **if the dataset's species equals `target_species` or `convert_id=False`, the same-species branch only normalizes Ensembl IDs and selects HVGs**. Otherwise the cross-species branch executes: `map_homologs` translates the source `genenames` column into target-species symbols (aggregating duplicate targets by summing counts and rebuilding the AnnData while preserving `obs`/`obsm`/`uns`), then `ensure_ensembl_ids` from the tokenizer converts to Ensembl IDs for the supported target set — `["macaque", "marmoset", "human", "mouse"]` — duplicated target `genenames` are dropped, and HVG selection runs in the target namespace with `prefer_target_gene=True` so forced marker genes match the converted names.

> [!TIP]
> The notebook preprocesses the reference with `convert_id=False` and the query with `convert_id=True, target_species=REF_SPECIE` — meaning the *query's* genes are rewritten into the reference species' namespace, not vice versa. All downstream fine-tuning and HVG statistics therefore operate in a single consistent vocabulary anchored on the labeled reference.

Sources: [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L997-L1045), [macaque_snrna_to_st.ipynb](/downstream_tasks/cell_label_transfer/macaque_snrna_to_st.ipynb#L280-L299)

## The Notebook Workflow: snRNA-seq → Stereo-seq Across Species

Both notebooks in `downstream_tasks/cell_label_transfer/` follow an identical six-stage skeleton organized around a single `Config` class that isolates every tunable: paths, preprocessing flags, sampling policy, and training budget. The `macaque_snrna_to_st.ipynb` instantiation pairs a macaque snRNA-seq reference (`REF_ASSAY = "snrna"`) with a Stereo-seq query (`QUERY_ASSAY = "stereo"`), while `st_macaque_to_human.ipynb` demonstrates the macaque-ST → human direction using the same machinery — confirming the workflow is direction-agnostic as long as the homology table covers the species pair.

Sources: [macaque_snrna_to_st.ipynb](/downstream_tasks/cell_label_transfer/macaque_snrna_to_st.ipynb#L129-L184), [st_macaque_to_human.ipynb](/downstream_tasks/cell_label_transfer/st_macaque_to_human.ipynb#L8-L23)

The reference is additionally **subsampled for class balance** before training via `_subsample_adata` with `SAMPLE_MODE = "fix"` and `MIN_CELLS_PER_CLASS = 100`; the underlying `subsample_adata` supports `"fix"` (cap cells per class), `"prop"` (frequency-weighted sampling with a flattening exponent `alpha`), optional marker-guided ranking within each class, and an `oversample_dict` for rare-class boosting — all seeding with `random_state=42` for reproducibility.

```mermaid
flowchart LR
    S1[1. Config class<br/>paths + params] --> S2[2. Load homology CSV<br/>pd.read_csv]
    S2 --> S3[3. Preprocess ref<br/>no ID conversion]
    S3 --> S4[4. Preprocess query<br/>map_homologs to ref species]
    S4 --> S5[5. Subsample reference<br/>class-balanced, mode=fix]
    S5 --> S6[6. Write h5ad +<br/>train_encoder_on_multi_adata]
    S6 --> S7[7. run_bbcellformer_pipeline<br/>embed both datasets]
    S7 --> S8[8. kNN vote on X_emb<br/>k=30, cosine]
    S8 --> S9[9. Spatial plots +<br/>confusion matrix]
```

Sources: [macaque_snrna_to_st.ipynb](/downstream_tasks/cell_label_transfer/macaque_snrna_to_st.ipynb#L259-L311), [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L1487-L1559)

| Config parameter | Notebook value | Role |
|---|---|---|
| `N_HVG` | 3000 | HVGs retained during preprocessing |
| `CONVERT_ID` | `True` | Enables homology mapping for the query (required cross-species) |
| `SMOOTH_REF / SMOOTH_QUERY` | `True`, k=25 | Gaussian spatial smoothing (ST side) |
| `SAMPLE_MODE / MIN_CELLS_PER_CLASS` | `"fix"` / 100 | Class-balanced reference subsampling |
| `CLASS_COL` | `"SubClass"` | Label column in `adata.obs` |
| `N_HVG_TRAIN` | 1000 | HVGs used by the fine-tuned encoder |
| `NUM_GLOBAL_EPOCHS / PER_DATASET_EPOCHS` | 100 / 50 | Joint-vs-per-dataset fine-tuning budget |
| `BB_CKPT_NAME` | `epoch_0_step_800000_0.33B.pt` | Frozen pretrained backbone |

Sources: [macaque_snrna_to_st.ipynb](/downstream_tasks/cell_label_transfer/macaque_snrna_to_st.ipynb#L159-L184)

## Fine-Tuning the Shared Encoder

The fine-tuning call is deliberately thin: `train_encoder_on_multi_adata` receives a `dataset_info_list` (name, directory, filename, species, assay per dataset), the pretrained backbone path, an `initial_ckpt_path` (`cellformer_epoch99.pt` for the Flowformer head), and schedules `num_global_epochs` joint passes interleaved with `per_dataset_epochs` dataset-local passes at `batch_size=32`. Checkpoint reuse is honored — the notebook sets `SKIP_TRAINING = True` and short-circuits when `checkpoints/flowformer_epoch{NUM_GLOBAL_EPOCHS}.pt` already exists, which makes re-runs of the expensive embedding stage deterministic.

Sources: [macaque_snrna_to_st.ipynb](/downstream_tasks/cell_label_transfer/macaque_snrna_to_st.ipynb#L405-L438)

After fine-tuning, `run_bbcellformer_pipeline` re-tokenizes both saved h5ad files at `N_HVG_TRAIN = 1000` genes (the notebook log shows `(2300, 3000) → (2300, 1000)` for the reference) and writes embeddings back into each AnnData: the result dictionary's query object carries `obsm` keys `bb_emb` (backbone embedding), `X_emb` (fine-tuned encoder output, used for transfer), and `X_pred` (reconstruction), alongside the persisted `smooth` layer.

Sources: [macaque_snrna_to_st.ipynb](/downstream_tasks/cell_label_transfer/macaque_snrna_to_st.ipynb#L452-L499), [macaque_snrna_to_st.ipynb](/downstream_tasks/cell_label_transfer/macaque_snrna_to_st.ipynb#L686-L704)

## Label Transfer Classifiers in the Shared Space

Transfer itself is a pure scikit-learn operation in the notebook: `KNeighborsClassifier(n_neighbors=30, metric="cosine")` fit on `(X_ref = adata_ref.obsm["X_emb"], y_ref = obs[CLASS_COL])`, then `predict` / `predict_proba` on the query, storing `predicted_label` and `prediction_confidence` (max class probability) back into `adata_query.obs`. For production use, prefer the library's hardened `run_knn_voting`, which layers three backends and an abstention mechanism onto the same interface.

Sources: [macaque_snrna_to_st.ipynb](/downstream_tasks/cell_label_transfer/macaque_snrna_to_st.ipynb#L733-L763)

| Method | Backend | Notes |
|---|---|---|
| `native` | `sklearn.KNeighborsClassifier` | `weight_mode="distance"`, any metric; supports `unassigned_threshold` |
| `hnsw` | `hnswlib` | Approximate NN, `ef_construction=200, M=16`, majority vote |
| `faiss` | FAISS `IndexFlatL2`/`IndexFlatIP` | L2-normalized inner product for cosine; optional `device="cuda"` |
| `prototype` | Nearest centroid | Per-label mean prototypes, cosine or euclidean |
| `logreg` | `sklearn.LogisticRegression` | `max_iter=200, C=1.0`, multinomial |

Sources: [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L24-L139)

The `unassigned_threshold` mechanism deserves attention for cross-species work, where genuinely novel or poorly conserved cell states are common. When set, only the top-T neighbors (T = ⌊√K⌋, capped at K) are examined; their distances are converted to similarities (identity for cosine, min-max rescaling otherwise), combined as an inverse-distance weighted mean, and any query cell below threshold is relabeled `"unassigned"` — with the notebook-visible side effect of printing the unassigned percentage for calibration. The `run_label_transfer` dispatcher exposes all five methods through one signature, and `brainbeacon/evaluation/label_transfer.py` mirrors the identical implementations so benchmark scores and application outputs use the same code paths.

Sources: [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L41-L66), [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L130-L139), [label_transfer.py](/brainbeacon/evaluation/label_transfer.py#L17-L117)

> [!TIP]
> Because the notebook transfers layer-by-layer cortical subclasses (`L2/3`, `L4/5`, `PVALB`, `OLG`, ...), label-space ordering matters for every plot and confusion matrix. Both `evaluation/label_transfer.py` (`label_order` + `label_sort_key`) and the notebooks' `predefined_palette` hard-code cortical-layer-aware sorting (e.g., `L4/5` parses numerically before `L5`) and species-consistent colors, so always render predictions through these helpers rather than ad-hoc `sc.pl.spatial` calls.

Sources: [label_transfer.py](/brainbeacon/evaluation/label_transfer.py#L120-L161), [macaque_snrna_to_st.ipynb](/downstream_tasks/cell_label_transfer/macaque_snrna_to_st.ipynb#L778-L809)

## Marker-Guided Enhancements for Cross-Species Robustness

Beyond embedding-space voting, the pipeline provides a **homology-group marker scoring** track that operates directly on expression, independent of the model. `mean_vector_for_adata` aligns the BrainBeacon gene-mean prior to each dataset's genes, `corrected_expression_matrix` library-normalizes to 1e4 and divides by that mean (yielding the "BB mean-corrected" expression used throughout), and `homo_profile_matrix_from_expression` collapses gene-level values into a fixed ortholog-group feature space using inverse multiplicity weights so one-to-many orthologs don't dominate their group.

Sources: [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L272-L325)

On top of corrected profiles, `compute_ref_homo_marker_scores` scores each reference gene per label against either its nearest competing subclass (`marker_score_mode="second"`, a margin score) or all other cells (`"rest"`), keeps only positively-scoring homo groups present in the target vocabulary, deduplicates per group, and truncates to `topk_per_label` with rank annotations. `select_ref_homo_marker_space` wraps this in two strategies — flat `"subclass"` selection, or `"hier"` which scores class-level markers plus per-class subclass markers and merges them via `combine_hier_homo_marker_selections` (recording `marker_level:marker_label` provenance per group). This marker space feeds both label-space restriction and sampling guidance.

Sources: [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L328-L433), [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L485-L587)

`apply_reference_label_space` enforces the final discipline: in `mode="shared"` both reference and evaluator datasets are filtered to labels present in both (with before/after cell counts logged), while `mode="all"` retains every reference label but records the evaluable intersection in `adata.uns["expected_shared_labels"]` and stamps `uns["ref_label_space"]` for downstream audit. This is what lets a macaque-annotated reference transfer a human query while still producing honest accuracy numbers against human ground truth.

Sources: [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L436-L482)

## Troubleshooting and Method Selection

| Symptom | Likely cause | Mitigation |
|---|---|---|
| Query collapses to few genes after preprocessing | `homology_df` doesn't cover the query species' symbols; unmapped genes dropped in `map_homologs` | Verify the ortholog CSV spans both species; check the `[INFO] Found N mappable genes` log |
| `Unsupported species for gene_dict mapping` | Species key missing from gene_dict's `species` column | Restrict to `macaque`/`marmoset`/`human`/`mouse` or extend `gene_dict.var` |
| `No common homo_connect_id groups across datasets` | Ortholog intersection empty after annotation | Inspect the `filter_all_by_common_homo` summary DataFrame; relax to per-pair alignment |
| High `"unassigned"` ratio | Cross-species divergence in embedding space | Raise `N_HVG`, lower `unassigned_threshold`, or increase `K` with `weight_mode="distance"` |
| Labels leaked across assays rather than species | Reference subsampling imbalanced | Use `SAMPLE_MODE="prop"` with `ALPHA≈0.2`, or marker-guided sampling via `build_marker_dict` |
| Non-deterministic reruns | Approximate NN backends | FAISS/HNSW are seeded (`random_seed=42`) but verify `CUBLAS_WORKSPACE_CONFIG` is set, as the module does at import |

Sources: [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L1400-L1448), [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L194-L242), [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L17-L18), [cell_label_transfer.py](/brainbeacon/pipeline/cell_label_transfer.py#L621-L639)

## Related Notebooks and Next Steps

The two cross-species notebooks are complemented by the within-species ST-to-ST variant documented in the notebooks folder (`docs/notebooks/03_st_to_st_annotation.ipynb`), and the same transfer classifiers are re-used by the spatial holdout benchmarks. For the conceptual foundations of the homology tables and ESM2 priors consumed here, continue to [Prior Knowledge: Homology and ESM2 Embeddings](8-prior-knowledge-homology-and-esm2-embeddings); for the classifier mechanics in the same-species setting, see [Cell Label Transfer Methods](15-cell-label-transfer-methods); for embedding generation details, see [Cell and Gene Embedding Pipelines](13-cell-and-gene-embedding-pipelines); for quantitative scoring of transfer results, see [Clustering and Annotation Metrics](20-clustering-and-annotation-metrics); and to run the published benchmark comparisons end-to-end, see [Benchmark Scripts for Public Datasets](21-benchmark-scripts-for-public-datasets).

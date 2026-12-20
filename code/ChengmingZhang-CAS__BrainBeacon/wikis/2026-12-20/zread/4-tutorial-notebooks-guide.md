

This guide orients you within the tutorial notebooks shipped with BrainBeacon — the hands-on, executable counterparts to every downstream workflow the model supports. BrainBeacon is a cross-species foundation model for single-cell-resolved brain spatial transcriptomics, built on a dual-stage Transformer architecture that first models gene dependencies inside each cell and then spatial context across cells ([README.md](README.md#L12-L23)). The tutorials live in `docs/notebooks/`, are published through the project's Read the Docs site, and are organized as a numbered learning path: start with zero-shot cell embeddings, then reference-guided annotation, then virtual gene perturbation, and finally applied case studies and holdout validations ([docs/notebooks/index.md](docs/notebooks/index.md#L1-L18)). By the end of this page you will know what each notebook does, what inputs it requires, how to configure your local paths, and which page of this documentation to read next for deeper theory.

![BrainBeacon overview: pretraining corpus, dual-stage architecture, and downstream applications](https://github.com/ChengmingZhang-CAS/BrainBeacon/blob/main/docs/_static/overview.png?raw=true)

Sources: [README.md](README.md#L9-L23), [docs/notebooks/index.md](docs/notebooks/index.md#L1-L18)

## The Tutorial Catalog at a Glance

The notebook index registers eleven tutorials in a toctree with numbered prefixes that encode a recommended reading order ([docs/notebooks/index.md](docs/notebooks/index.md#L3-L17)). The numbering is meaningful: `02` tutorials are the simplest entry point requiring only inference, `03` tutorials add reference-guided adaptation, `04` tutorials introduce virtual gene manipulation, and the `05` series contains paper-grade case studies and validation protocols. Use this table to pick the notebook matching your goal:

| Notebook | Task family | What you learn | Difficulty |
|---|---|---|---|
| `02_cell_embeddings.ipynb` | Embeddings | Zero-shot cell embeddings with frozen pretrained checkpoints | Beginner — start here |
| `03_sn_to_st_annotation.ipynb` | Label transfer | Annotate a spatial (ST) target using a single-nucleus (SN) reference | Intermediate |
| `03_st_to_st_annotation.ipynb` | Label transfer | Annotate a spatial target using a spatial reference | Intermediate |
| `04_aging_ko.ipynb` | Perturbation | Virtual *Igkc* knockdown (KO) in the aging hippocampus | Intermediate–Advanced |
| `04_aging_oe.ipynb` | Perturbation | Virtual overexpression (OE) counterpart of the aging study | Intermediate–Advanced |
| `05_depression.ipynb` | Case study | Disease-context perturbation analysis (depression dataset) | Advanced |
| `05_glioma.ipynb` | Case study | Measured + virtual *PTEN* perturbation in healthy/GBM comparison | Advanced |
| `05_experimental_ko.ipynb` | Case study | Knockdown against experimental perturbation data | Advanced |
| `05_experimental_oe.ipynb` | Case study | Overexpression against experimental perturbation data | Advanced |
| `05_target_holdout.ipynb` | Validation | Gene-level agreement under target holdout | Advanced |
| `05_spatial_holdout.ipynb` | Validation | Gene-level expression agreement under spatial holdout | Advanced |

Sources: [docs/notebooks/index.md](docs/notebooks/index.md#L3-L17), [docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L7-L15)

## Prerequisites: Four Assets Every Notebook Needs

Every tutorial resolves the same four model assets before doing any science: the **gene dictionary**, the **ESM2 gene embedding**, and the **Stage 1 and Stage 2 pretrained checkpoints**. The annotation tutorial makes this contract explicit — its `model_settings` helper raises a `FileNotFoundError` for any missing asset among `gene_dict`, `esm_embedding`, `stage1`, and `stage2` before proceeding ([docs/notebooks/03_sn_to_st_annotation.ipynb](docs/notebooks/03_sn_to_st_annotation.ipynb#L66-L77)). The checkpoints are not stored in Git; you download `brainbeacon_pretrained_checkpoints.zip` from Zenodo and extract two files — `stage1_fix_step_800000.pt` and `stage2_ep280_200.pt` — directly into the `pretrained/` directory ([README.md](README.md#L63-L83)). The gene dictionary ships with the repository at `prior_knowledge/gene_dict.h5ad` and maps Ensembl gene IDs to symbols and homology groups ([README.md](README.md#L85)).

Your Python environment must be **3.10 or newer** with a CUDA-enabled PyTorch build; the annotation tutorial hard-fails with `RuntimeError("Full model training requires a CUDA GPU environment.")` when a GPU is absent because Stage 2 fine-tuning is compute-intensive ([README.md](README.md#L28-L30), [docs/notebooks/03_sn_to_st_annotation.ipynb](docs/notebooks/03_sn_to_st_annotation.ipynb#L305-L310)). Install the package from the repository before running any notebook ([README.md](README.md#L34-L44)).

| Asset | Repository path / source | Role in tutorials |
|---|---|---|
| Gene dictionary | `prior_knowledge/gene_dict.h5ad` | Maps Ensembl IDs to symbols, homology groups, RNA types for tokenization |
| ESM2 embedding | `prior_knowledge/esm2_embeddings_d5120.pt` (downloaded) | Protein-language prior injected per gene token |
| Stage 1 checkpoint | `pretrained/stage1_fix_step_800000.pt` | Intra-cell gene-level encoder (frozen in zero-shot mode) |
| Stage 2 checkpoint | `pretrained/stage2_ep280_200.pt` | Inter-cell spatial encoder producing final embeddings |
| Input data | Downloaded per tutorial (e.g., Zenodo 15425563 for XE4) | AnnData with raw counts, Ensembl `var_names`, `obsm['spatial']` |

Sources: [README.md](README.md#L63-L85), [docs/notebooks/03_sn_to_st_annotation.ipynb](docs/notebooks/03_sn_to_st_annotation.ipynb#L66-L77), [docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L114-L129)

## Recommended Learning Path

The notebooks form a dependency-aware curriculum. The embeddings tutorial is self-contained and teaches the data-validation conventions (raw counts, Ensembl IDs, spatial coordinates) that every later notebook silently assumes. Annotation notebooks then introduce the reference/target data model, perturbation notebooks build on those to modify gene expression in silico, and the `05` series demonstrates full experimental protocols. If you have already read [Pretrained Weights and Data Setup](3-pretrained-weights-and-data-setup), you are ready to start with `02`.

```mermaid
flowchart TD
    A["Setup: checkpoints + gene dictionary<br/>(README / Pretrained Weights page)"] --> B["02_cell_embeddings<br/>Zero-shot inference, frozen stages"]
    B --> C{"Add a labeled reference?"}
    C -->|Single-nucleus reference| D["03_sn_to_st_annotation"]
    C -->|Spatial reference| E["03_st_to_st_annotation"]
    D --> F["04_aging_ko / 04_aging_oe<br/>Virtual KO and OE workflows"]
    E --> F
    F --> G["05 case studies:<br/>depression · glioma · experimental KO/OE"]
    G --> H["05 holdouts:<br/>spatial_holdout · target_holdout"]
```

Sources: [docs/notebooks/index.md](docs/notebooks/index.md#L3-L17), [docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L7-L15)

## The Common Notebook Anatomy

Despite spanning datasets from Xenium to Stereo-seq and tasks from clustering to perturbation, all tutorials share one skeleton, which lowers the cognitive cost of moving between them. A typical notebook proceeds through: (1) imports and device selection, (2) path configuration via `DEFAULT_PATHS.update(...)`, (3) input loading and validation, (4) stage configuration dictionaries, (5) a single call into a `brainbeacon.pipeline` function, and (6) optional downstream analysis or visualization ([docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L22-L335), [docs/notebooks/04_aging_ko.ipynb](docs/notebooks/04_aging_ko.ipynb#L32-L115)). The path configuration step is universal: notebooks write absolute locations into `brainbeacon.configs.config.DEFAULT_PATHS` (keys such as `BASE_DIR`, `PRIOR_DIR`, `PRETRAIN_DIR`, `GENE_DICT_PATH`, `ESM_EMBED_PATH`) so every downstream module resolves paths consistently without hardcoding ([docs/notebooks/04_aging_ko.ipynb](docs/notebooks/04_aging_ko.ipynb#L107-L115), [docs/notebooks/05_glioma.ipynb](docs/notebooks/05_glioma.ipynb#L34-L45), [downstream_tasks/readme.md](downstream_tasks/readme.md#L65-L71)).

```mermaid
flowchart LR
    S1["1. Imports +<br/>device check"] --> S2["2. Paths →<br/>DEFAULT_PATHS.update()"]
    S2 --> S3["3. Load AnnData +<br/>validate schema"]
    S3 --> S4["4. stage1_config /<br/>stage2_config dicts"]
    S4 --> S5["5. Pipeline call<br/>(embed / fit / perturb)"]
    S5 --> S6["6. Inspect obsm keys<br/>+ save outputs"]
    S6 --> S7["7. Optional UMAP,<br/>spatial plots, metrics"]
```

Sources: [docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L22-L335), [docs/notebooks/04_aging_ko.ipynb](docs/notebooks/04_aging_ko.ipynb#L32-L115), [downstream_tasks/readme.md](downstream_tasks/readme.md#L65-L71)

## Walkthrough: `02_cell_embeddings.ipynb`

This is the canonical entry tutorial. It generates **zero-shot** cell embeddings for the human Xenium XE4 sample (Kotah et al., Zenodo record 15425563) using both pretrained stages with no target-dataset fitting ([docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L7-L15)). The tutorial is worth studying cell-by-cell because it establishes the input contract the rest of the library depends on.

**Data validation (Section 3)** enforces the model's expectations before inference: raw counts (pulled from a `counts` layer when present), Ensembl IDs in `adata.var_names` (recovered from `var['ensembl_id']` or `var['gene_ids']` if needed), and two-dimensional coordinates in `adata.obsm['spatial']` (recovered from common Xenium columns like `x_centroid`/`y_centroid` otherwise), followed by minimal `min_genes=3`/`min_cells=3` QC ([docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L152-L245)). Optional cell-type label columns (`cell_label`, `celltype_broad`, `cell_type`) are used *only* for visualization and evaluation, never during inference ([docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L239-L244)).

**Inference (Sections 4–5)** configures two dictionaries and makes one call. The Stage 1 config selects 5000 HVGs, expression-weighted pooling, and all spatial token features (homology, ESM, RNA type, gene deviation, cell density); the Stage 2 config enables spatial patch sampling. The critical switch is `do_fit=False` with `fit_epochs=0`, which keeps both pretrained stages frozen — the definition of zero-shot ([docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L268-L335)):

```python
adata = run_brainbeacon_pipeline(
    adata=adata, species=species, assay=assay,
    gene_dict_path=gene_dict_path,
    stage1_ckpt_path=stage1_ckpt_path,
    stage2_ckpt_path=stage2_ckpt_path,
    output_dir=output_dir, output_prefix=output_prefix,
    stage1_config=stage1_config, stage2_config=stage2_config,
    do_fit=False, fit_epochs=0, stage1_mode="memory",
    save_model=False, device=device, seed=42, deterministic=True,
)
```

**Outputs (Section 6)** are three AnnData obsm matrices with distinct semantics: `bb_emb` is the Stage 1 intra-cell representation (1024-dim), `X_emb` is the final spatially contextualized Stage 2 representation (512-dim) that you should use for all downstream embedding-based analysis, and `X_pred` is decoder-reconstructed expression aligned to the input gene axis (266 genes for XE4) ([docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L352-L381)). Sections 7–8 add optional UMAP/spatial plots and a Leiden clustering sanity check reporting ARI, NMI, and spatial neighbor agreement — with the explicit note that paper-level benchmarking belongs in the dedicated scripts under `downstream_tasks/cell_clustering/` ([docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L386-L452)).

Under the hood, the `"memory"` Stage 1 mode maps to `run_bb_inference_fast`, which executes *adata → in-memory tokenization → DataLoader → GPU inference → weighted pooling*, skipping intermediate token files entirely ([brainbeacon/pipeline/cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L919-L944)). Tokenization honors the config flags you set (`use_cell_density`, `use_gene_deviation`, `hvg_log1p`, `radius_map`), and pooling defaults to `weight_mode="expression"` with two auxiliary tokens skipped ([brainbeacon/pipeline/cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L946-L1075)).

> [!TIP]
> The `X_emb` vs `bb_emb` distinction trips up newcomers: always point `sc.pp.neighbors(use_rep="X_emb")` at the **Stage 2** matrix — `bb_emb` lacks spatial context and will degrade neighborhood quality in tissue-level analyses.

Sources: [docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L7-L15), [docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L152-L245), [docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L268-L381), [docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L386-L452), [brainbeacon/pipeline/cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L919-L975)

## Annotation Tutorials: `03_sn_to_st_annotation` and `03_st_to_st_annotation`

The `03` pair teaches **reference-guided label transfer** — annotating an unlabeled spatial target using a labeled reference atlas. The SN-to-ST tutorial uses a labeled macaque single-nucleus RNA reference (with `Class` and `SubClass` columns) to annotate a macaque T33 spatial section, and is explicit that exactly these two datasets define the feature and label space ([docs/notebooks/03_sn_to_st_annotation.ipynb](docs/notebooks/03_sn_to_st_annotation.ipynb#L7-L16)). The ST-to-ST variant swaps the reference for a spatially resolved atlas, relevant when nuclear and spatial transcriptomes differ too much for direct transfer.

Three workflow ideas distinguish these notebooks from simple inference. First, **cross-species gene alignment**: the notebooks intersect reference and target gene spaces through homology groups via `filter_all_by_common_homo` before any model call, which is what makes cross-species annotation possible ([docs/notebooks/03_sn_to_st_annotation.ipynb](docs/notebooks/03_sn_to_st_annotation.ipynb#L237-L241)). Second, **marker-space selection**: `select_ref_homo_marker_space` picks discriminative homolog groups per label, in either `hier` (class-aware) or `subclass` mode, and writes the selection to `selected_homolog_groups.csv` for auditability ([docs/notebooks/03_sn_to_st_annotation.ipynb](docs/notebooks/03_sn_to_st_annotation.ipynb#L243-L264)). Third, **asymmetric stage handling**: Stage 1 stays frozen while `train_stage2_on_multi_adata` adapts Stage 2 on reference expression only — the annotated knowledge enters through Stage 2 fine-tuning rather than retraining the whole model ([docs/notebooks/03_sn_to_st_annotation.ipynb](docs/notebooks/03_sn_to_st_annotation.ipynb#L294-L330)). Each run is self-documenting: a timestamped output directory receives a `settings.json` snapshot of every configuration value ([docs/notebooks/03_sn_to_st_annotation.ipynb](docs/notebooks/03_sn_to_st_annotation.ipynb#L57-L64)). For the conceptual background on the three label-transfer strategies and their trade-offs, continue to [Cell Label Transfer Methods](15-cell-label-transfer-methods) after running the notebook.

> [!TIP]
> The annotation notebooks pin an exact install commit (`git+...@32c719ceb...`) because the Stage 2 fitting path evolved with the revised transfer workflow — reproduce results with that pinned version before experimenting on `main`.

Sources: [docs/notebooks/03_sn_to_st_annotation.ipynb](docs/notebooks/03_sn_to_st_annotation.ipynb#L7-L16), [docs/notebooks/03_sn_to_st_annotation.ipynb](docs/notebooks/03_sn_to_st_annotation.ipynb#L57-L64), [docs/notebooks/03_sn_to_st_annotation.ipynb](docs/notebooks/03_sn_to_st_annotation.ipynb#L237-L264), [docs/notebooks/03_sn_to_st_annotation.ipynb](docs/notebooks/03_sn_to_st_annotation.ipynb#L294-L330)

## Perturbation Tutorials: the `04` and `05` Series

The `04` pair introduces **virtual gene perturbation** — simulating knockdown (KO) or overexpression (OE) in silico and measuring the embedding-level response. `04_aging_ko.ipynb` performs a virtual *Igkc* knockdown on OL-WM cells in an aged hippocampal slice and examines cell-state and spatial responses (paper Fig. 4C–D); its OE twin, `04_aging_oe.ipynb`, mirrors the protocol for overexpression ([docs/notebooks/04_aging_ko.ipynb](docs/notebooks/04_aging_ko.ipynb#L8-L14)). The perturbation knobs are plain Python constants at the top of the notebook — `MODE="KO"`, `GENE="Igkc"`, `TARGET_CELLTYPE="OL-WM"`, `ROI_MODE` (with 1×/2× and affected-cell ROI options), `FIT_EPOCHS=100`, `PE_WEIGHT=0.1` — making it easy to adapt the protocol to your own gene and region ([docs/notebooks/04_aging_ko.ipynb](docs/notebooks/04_aging_ko.ipynb#L89-L104)).

Mechanically, the notebooks import `apply_gene_perturbation` plus analysis/plotting helpers (`analyze_embedding_similarity_change`, `plot_cosine_to_centroids_with_perturb`, `plot_spatial_delta_cosine_after_perturbation`) from `brainbeacon.pipeline.perturbation` ([docs/notebooks/04_aging_ko.ipynb](docs/notebooks/04_aging_ko.ipynb#L55-L61)). Inside that module, gene removal is implemented at the token level: `delete_gene_from_rank` masks the target gene's index out of the ranked token sequence and pads with the reserved padding id `1`, so KO never reorders the remaining ranked genes ([brainbeacon/pipeline/perturbation.py](brainbeacon/pipeline/perturbation.py#L39-L46)). The `05` series scales this machinery to full case studies — `05_glioma.ipynb` contrasts measured *PTEN* expression with virtual *PTEN* overexpression in a healthy/GBM pair plus two fixed local GBM domains, fitting each for 100 epochs ([docs/notebooks/05_glioma.ipynb](docs/notebooks/05_glioma.ipynb#L8-L15)), and the holdout notebooks validate prediction quality against real held-out data: `05_spatial_holdout.ipynb` constructs a spatial holdout ROI, adapts Stage 2 and the decoder, and scores inferred versus measured expression in the held-out region ([docs/notebooks/05_spatial_holdout.ipynb](docs/notebooks/05_spatial_holdout.ipynb#L8-L20)). The mathematical foundations and KO/OE semantics are unpacked in [Virtual Gene Perturbation: KO and OE](17-virtual-gene-perturbation-ko-and-oe), and region-level manipulation in [Cell Niche Perturbation](18-cell-niche-perturbation).

Sources: [docs/notebooks/04_aging_ko.ipynb](docs/notebooks/04_aging_ko.ipynb#L8-L14), [docs/notebooks/04_aging_ko.ipynb](docs/notebooks/04_aging_ko.ipynb#L55-L104), [brainbeacon/pipeline/perturbation.py](brainbeacon/pipeline/perturbation.py#L39-L46), [docs/notebooks/05_glioma.ipynb](docs/notebooks/05_glioma.ipynb#L8-L15), [docs/notebooks/05_spatial_holdout.ipynb](docs/notebooks/05_spatial_holdout.ipynb#L8-L20)

## docs/notebooks vs downstream_tasks: Which Do I Run?

The repository ships notebooks in two places with different contracts, and confusing them is a common beginner mistake. The `docs/notebooks/` tutorials are curated, documentation-published, and hard-code generous defaults with `FileNotFoundError` guards — they are meant to run top-to-bottom after editing only the `project_root` path. The `downstream_tasks/` directory holds the reproduction-grade scripts and notebooks used for the paper's benchmark tables (clustering, annotation, cross-species transfer, gene/cell-niche perturbation), governed by a separate environment-and-path README that expects a `BASE_DIR` plus a prior-knowledge directory containing files like `model_h5ad_1211.h5ad` and `stereo-seq_gene_nonzero_means_metacell_2.npy` ([downstream_tasks/readme.md](downstream_tasks/readme.md#L10-L49)). Start in `docs/notebooks/`; move to `downstream_tasks/` only when you need exact paper-level comparisons ([docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L450-L452)).

| Dimension | `docs/notebooks/` tutorials | `downstream_tasks/` scripts |
|---|---|---|
| Purpose | Learning and adaptation | Benchmark reproduction |
| Path config | Single `project_root` edit + `DEFAULT_PATHS.update` | External `BASE_DIR` + prior-knowledge directory |
| Error handling | Explicit validation, early `FileNotFoundError` | Assumes checklist in readme satisfied |
| Evaluation | Optional sanity checks (ARI/NMI in-notebook) | Full paper benchmark protocols |
| Publishing | Rendered in Read the Docs toctree | Not rendered; standalone |

Sources: [docs/notebooks/index.md](docs/notebooks/index.md#L3-L17), [downstream_tasks/readme.md](downstream_tasks/readme.md#L10-L49), [docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L450-L452)

## Key Configuration Parameters Reference

These are the settings you will actually touch when adapting tutorials to your data. The zero-shot defaults come from `02_cell_embeddings.ipynb`; annotation- and perturbation-specific values are noted separately.

| Parameter | Where | Tutorial default | Effect |
|---|---|---|---|
| `do_fit` / `fit_epochs` | `run_brainbeacon_pipeline` | `False` / `0` | Frozen-stage zero-shot inference; set `True`/positive to fine-tune Stage 2 |
| `stage1_mode` | `run_brainbeacon_pipeline` | `"memory"` | In-memory tokenization path, no joblib token cache on disk |
| `n_hvg` / `use_hvg` | `stage1_config` | `5000` / `True` | Highly-variable-gene subspace for tokenization |
| `weight_mode` | `stage1_config` | `"expression"` | Readout pooling scheme (`expression`, `none`, `linear`, `expdecay`, `softmax`) |
| `use_gene_deviation` / `use_cell_density` | `stage1_config` | `True` / `True` | Spatial token features: gene-wise deviation and local density |
| `force_tokenize` | `stage1_config` | `False` | Regenerate cached tokens after data or tokenization changes |
| `slice_num` / `use_patch` | `stage2_config` | `2000` / `True` | Spatial patch sampling for inter-cell modeling |
| `GENE` / `MODE` | perturbation notebooks | e.g. `"Igkc"` / `"KO"` | Target gene and perturbation direction |
| `FIT_EPOCHS` / `PE_WEIGHT` | perturbation notebooks | `100` / `0.1` | Baseline-fitting epochs and positional-encoding weight during perturbation fitting |

Sources: [docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L268-L303), [docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L314-L335), [brainbeacon/pipeline/cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L150-L159), [docs/notebooks/04_aging_ko.ipynb](docs/notebooks/04_aging_ko.ipynb#L89-L104)

## Troubleshooting Guide

The tutorials validate inputs early and fail with descriptive errors; these are the four failure modes beginners hit most, each with the exact remedy derived from the tutorial code.

| Symptom | Root cause | Fix |
|---|---|---|
| `FileNotFoundError` on a checkpoint or gene dict | Assets not extracted into `pretrained/` or wrong `project_root` | Download the Zenodo archive, place `stage1_fix_step_800000.pt` and `stage2_ep280_200.pt` in `pretrained/`, verify with the notebook's path-existence loop |
| `KeyError: "The input AnnData must contain obsm['spatial']"` | No spatial coordinates and no recognized centroid columns | Add `adata.obsm['spatial']` (n_cells × 2) or ensure `x_centroid`/`y_centroid` columns exist |
| `ValueError` asking for Ensembl IDs in `var_names` | Gene symbols instead of Ensembl IDs | Populate `var['ensembl_id']` or `var['gene_ids']`; tokenization requires `ENS*` identifiers |
| `RuntimeError: Full model training requires a CUDA GPU` | CPU-only environment during Stage 2 fitting | Run annotation/perturbation notebooks on a CUDA machine; zero-shot `02` tolerates CPU but is slow |
| Embedding order mismatch after inference | Cell ordering changed between tokenization and output | Keep `adata.obs_names` stable; the pipeline reorders embeddings back to `obs_names` order and raises on missing IDs |

Sources: [README.md](README.md#L63-L85), [docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L127-L129), [docs/notebooks/02_cell_embeddings.ipynb](docs/notebooks/02_cell_embeddings.ipynb#L198-L230), [docs/notebooks/03_sn_to_st_annotation.ipynb](docs/notebooks/03_sn_to_st_annotation.ipynb#L305-L310), [brainbeacon/pipeline/cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L1085-L1099)

## Where to Go Next

Once your first notebook completes, the catalog offers two directions. To understand *why* the pipelines behave as they do — tokenization features, the dual-stage encoder, VAE latent objectives, and spatial patch sampling — follow the Deep Dive track starting with [Dual-Stage Architecture Overview](5-dual-stage-architecture-overview) and [Tokenization Pipeline](6-tokenization-pipeline). To go deeper on the workflows you just executed, read [Cell and Gene Embedding Pipelines](13-cell-and-gene-embedding-pipelines) for the `run_brainbeacon_pipeline` internals you called in `02`, [Cell Label Transfer Methods](15-cell-label-transfer-methods) and [Cross-Species Annotation Workflows](16-cross-species-annotation-workflows) for the `03` notebooks, [Virtual Gene Perturbation: KO and OE](17-virtual-gene-perturbation-ko-and-oe) for the `04` series, and [Benchmark Scripts for Public Datasets](21-benchmark-scripts-for-public-datasets) when you are ready to graduate from tutorials to the `downstream_tasks/` reproduction suite. The API signatures for every function the notebooks import are cataloged under the API reference pages ([api/cell_embedding.md](api/cell_embedding.md), [api/cell_label_transfer.md](api/cell_label_transfer.md), [api/perturbation.md](api/perturbation.md)).

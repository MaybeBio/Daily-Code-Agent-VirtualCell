

BrainBeacon's reproducibility story rests on a small set of self-contained benchmark scripts under `downstream_tasks/` that evaluate cell embeddings on public spatial transcriptomics datasets — most notably the **Heffel 2024** MERFISH human temporally-3D dataset. This page documents the two core benchmark harnesses (zero-shot logistic regression annotation and Leiden clustering), the embedding artifact contract they consume, and the embedding-generation script that produces BrainBeacon's own submissions. These scripts are intentionally decoupled from the training stack: they operate on pre-computed `.npz` embedding files, so any embedding model — including the five competitor models bundled into the comparison — can be benchmarked through the identical evaluation path.

## Benchmark Architecture at a Glance

The benchmark suite follows a strict **produce-then-evaluate** separation. Embedding generation (the expensive, GPU-bound step) writes compressed `.npz` archives to a shared output directory; the evaluation harnesses then load every method's embeddings side-by-side and score them with identical classifiers, clustering algorithms, and metrics. This design means you can add a new method to the comparison by dropping a single `.npz` file into the right directory — no harness modification required.

```mermaid
flowchart TD
    A[Heffel 2024 MERFISH AnnData<br/>Heffel2024Temporally3D.h5ad] --> B[Embedding Generation]
    B --> C1[geneformer]
    B --> C2[cellplm]
    B --> C3[scgpt]
    B --> C4[nicheformer]
    B --> C5[uce]
    B --> C6[brainbeacon<br/>bbcell_clustering_heffel2024.py]
    C1 --> D["outputs/heffel2024/&lt;model&gt;/<br/>heffel2024_&lt;model&gt;_embeddings.npz"]
    C2 --> D
    C3 --> D
    C4 --> D
    C5 --> D
    C6 --> D
    D --> E[benchmark_zslogreg_heffel2024.py<br/>Annotation: LogReg + Acc/F1/P/R]
    D --> F[benchmark_clustering_heffel2024.py<br/>Clustering: Leiden + ARI/NMI/Silhouette]
    E --> G[CSV tables, confusion matrices,<br/>spatial plots]
    F --> H[CSV tables, grouped barplots,<br/>boxplots, summary stats]
```

Sources: [downstream_tasks/readme.md](downstream_tasks/readme.md#L1-L20), [downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py](downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py#L259-L307)

## Script Inventory

The `downstream_tasks/` tree contains two evaluation harnesses and one embedding producer, all keyed to the `heffel2024` dataset name. The remaining subdirectories (`cell_label_transfer/`, `cell_niche_perturbation/`, `gene_niche_perturbation/`) contain notebook-driven workflows covered in their own catalog pages.

| Script | Role | Key Input | Key Output |
|---|---|---|---|
| `cell_annotation/benchmark_zslogreg_heffel2024.py` | Zero-shot logistic regression annotation benchmark | Embedding `.npz` files + raw AnnData | Per-method Accuracy / F1 / Precision / Recall, confusion matrices, spatial plots |
| `cell_clustering/benchmark_clustering_heffel2024.py` | Leiden clustering benchmark with resolution search | Embedding `.npz` files + raw AnnData | Per-slice ARI / NMI / Silhouette, barplots, boxplots, summary CSV |
| `cell_clustering/bbcell_clustering_heffel2024.py` | Generates BrainBeacon's own embeddings via the two-stage pipeline | Raw AnnData + pretrained checkpoints | BrainBeacon embedding `.npz` consumed by both benchmarks |

Sources: [downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py](downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py#L1-L19), [downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py](downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py#L1-L9), [downstream_tasks/cell_clustering/bbcell_clustering_heffel2024.py](downstream_tasks/cell_clustering/bbcell_clustering_heffel2024.py#L1-L26)

## The Embedding Artifact Contract

Both harnesses load embeddings from a single, uniform format: an `.npz` archive whose `"embeddings"` key maps to a NumPy array of shape `(n_cells, d)`. The pipeline side writes these archives via `np.savez_compressed(save_embedding_path, embeddings=data.obsm['X_emb'])` after Stage-2 inference stores the latent representation in `adata.obsm['X_emb']`. The expected path convention is `{dataset_name}_{model}_embeddings.npz` under a per-model subdirectory of the benchmark output root.

This contract creates a clean interface boundary. The evaluation scripts know nothing about tokenization, checkpoints, or model internals — they only know how to call `np.load(emb_path)["embeddings"]`. It also means a crashed or partially-complete benchmark run is cheap to resume: the clustering harness explicitly skips methods whose result rows already exist in the prior CSV.

> [!TIP]
> When integrating the scripts with the current `brainbeacon` package, note that the pipeline's canonical output names are `{output_prefix}_stage1_embeddings.npz` and `{output_prefix}_stage2_embeddings.npz` (see `resolve_pipeline_paths`), while the benchmark scripts expect `{dataset_name}_{model}_embeddings.npz`. Either rename the produced file or point `output_prefix` at the benchmark's expected name — a mismatch triggers only a warning and silently skips the method.

Sources: [brainbeacon/pipeline/cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L1592-L1605), [brainbeacon/pipeline/cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L1617-L1650), [downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py](downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py#L43-L52), [downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py](downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py#L164-L187)

## Cell Annotation Benchmark: Zero-Shot Logistic Regression

The annotation harness (`benchmark_zslogreg_heffel2024.py`) follows the Heffel 2024 protocol: freeze embeddings, train a lightweight logistic regression head on a stratified train split, and measure held-out accuracy. A **baseline embedding** is constructed in-script from 1,000 highly variable genes (total-count normalization to 1e4, log1p, `seurat_v3` HVG selection), which serves as the floor every foundation model must beat.

The harness then systematically probes whether each embedding's *representation* or its *geometry* drives performance, by generating six transformed variants per method before training:

| Variant | Transformation | Purpose |
|---|---|---|
| `pca` (default dim 50) | PCA reduction | Tests whether full dimensionality matters |
| `l2` | L2 row-normalization | Tests directional vs. magnitude information |
| `zscore` | Per-feature standardization | Tests feature-scale sensitivity |
| `minmax` | Min-max scaling | Bounded-range probe |
| `zscore_pca` | Standardize → PCA | Combined geometric probe |
| `pca_l2` | PCA → L2 normalization | Reduced + normalized probe |

Sources: [downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py](downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py#L22-L52), [downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py](downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py#L55-L105), [downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py](downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py#L179-L213)

### Split Strategies

The `set_split` function supports two experimental designs that answer different generalization questions. After either split, the harness filters cells to labels present in *both* train and test partitions, preventing degenerate class sets from inflating scores.

| Mode | Mechanism | Question Answered |
|---|---|---|
| `random` | Stratified `train_test_split` (default `test_frac=0.2`, `random_state=0`) | Can the embedding linearly decode labels at all? |
| `slice` | Explicit train/test slice lists via `slice_key` | Does the embedding generalize to *unseen tissue sections*? |

Sources: [downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py](downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py#L108-L176), [downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py](downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py#L286-L297)

### Evaluation Loop and Outputs

For every (model × variant × label_key) combination, the harness trains `LogisticRegression(max_iter=1000, random_state=42)` on the train partition and reports four metrics — **Accuracy, F1_macro, Precision_macro, Recall_macro** — twice: once *overall* across all test cells and once *per spatial slice* (restricted to that slice's test cells). Each run emits a confusion matrix heatmap (PNG + PDF), a spatial plot of predicted labels annotated with the achieved Acc/F1, and cumulative CSV tables with a fixed column schema (`method, variant, case, slice, label_key` + metric columns) suitable for direct cross-paper comparison.

```mermaid
flowchart LR
    A[Load embeddings<br/>+ build HVG baseline] --> B[set_split<br/>random or slice mode]
    B --> C[add_variants<br/>PCA / L2 / zscore ...]
    C --> D{For each model<br/>x variant x label}
    D --> E[evaluate_logreg<br/>LogisticRegression max_iter=1000]
    E --> F[Overall metrics]
    E --> G[Per-slice metrics]
    F --> H[Confusion matrix<br/>+ spatial plot]
    G --> H
    H --> I[all_results CSV<br/>+ overall_results CSV]
```

Sources: [downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py](downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py#L179-L213), [downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py](downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py#L216-L256), [downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py](downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py#L304-L363), [downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py](downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py#L376-L399)

## Cell Clustering Benchmark

The clustering harness (`benchmark_clustering_heffel2024.py`) removes the supervised classifier entirely and asks whether each embedding's intrinsic geometry recovers ground-truth cell types via Leiden community detection. Scores are computed per spatial slice against `cell_label` ground truth using three complementary metrics:

| Metric | Measures | Sensitivity |
|---|---|---|
| **ARI** (adjusted Rand index) | Pairwise label agreement, chance-corrected | Main headline score |
| **NMI** (normalized mutual information) | Information shared between partitions | Robust to cluster-count mismatch |
| **Silhouette** | Cluster cohesion/separation in embedding space | Rewards geometrically well-separated embeddings |

Sources: [downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py](downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py#L190-L207)

### Resolution Search: Matching Cluster Counts Fairly

A subtle but critical design decision: raw Leiden at a fixed resolution would penalize embeddings whose cluster structure differs from ground truth for reasons unrelated to quality. The harness therefore runs a **binary search over Leiden resolution** to drive the cluster count toward the ground-truth class count. Initialization uses `resolution = max(0.1, n_clusters / 10)`, then bisection proceeds with a tolerance band of 5% of the target count, early-stopping after three consecutive stable cluster counts or a hard cap of 10 iterations. If the initial run already lands within tolerance, the search is skipped entirely. For large datasets (>100k cells), neighbor-graph construction automatically switches to the GPU-accelerated RAPIDS implementation.

```mermaid
flowchart TD
    A[Embedding from obsm] --> B{dim > 50?}
    B -- yes --> C[PCA to 50 dims]
    B -- no --> D[use as-is]
    C --> E[n_neighbors graph<br/>RAPIDS if >100k cells]
    D --> E
    E --> F[Initial Leiden<br/>res = max(0.1, n_clusters/10)]
    F --> G{within 5% tolerance?}
    G -- yes --> L[Accept result]
    G -- no --> H[Bisect resolution<br/>low/high bracket]
    H --> I{clusters == target<br/>or 3 stable iters<br/>or 10 iterations?}
    I -- no --> H
    I -- yes --> J[Keep best resolution<br/>min diff to target]
    J --> L
```

Sources: [downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py](downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py#L87-L161)

### Resume Capability and Reporting

The harness is built for long-running, interruptible benchmarking. Before evaluating any (method × label_key × slice) triple, it checks a pre-existing results CSV and reuses prior rows rather than recomputing — this is why the code queries `clustering_evaluation_existingxxx.csv` read-only at startup. Processing is organized **per spatial slice**: ground-truth spatial plots are saved first, then each method is clustered and scored within the slice, results are persisted as `{slice_id}_results.h5ad` and `{slice_id}_clustering_results.csv`, and horizontal grouped barplots are generated per metric. At the end, a `clustering_summary.csv` aggregates mean and median per method across slices, and per-metric boxplots visualize score distributions.

Sources: [downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py](downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py#L275-L283), [downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py](downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py#L314-L356), [downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py](downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py#L389-L428)

## Generating BrainBeacon's Own Embeddings

`bbcell_clustering_heffel2024.py` is the producer script that runs BrainBeacon's two-stage pipeline on the benchmark dataset and writes the embedding archive the harnesses consume. It configures the run through a compact parameter block, and its **method name encodes the full experimental configuration** so benchmark outputs remain self-describing:

| Parameter | Value | Encoded in Method Name |
|---|---|---|
| Stage-2 checkpoint | `epoch_0_step_800000_0.33B.pt` | `epoch_0_step_800000_0.33B` |
| HVG count | `n_hvg = 1000` | `hvg1000` |
| Cell-detection weight | `cd_weight = 0.02` | `cd0.02` |
| On-the-fly fine-tuning | `do_fit = False` (default) / `True` + `fit_epochs=10` | appended as `_fit10` |

The resulting name (e.g., `bbcell_cf100_epoch_0_step_800000_0.33B_hvg1000_cd0.02`) doubles as the output directory name under `downstream_tasks/cell_clustering/outputs/heffel2024/`, and the script delegates all heavy lifting to `run_bbcellformer_pipeline` — passing species (`human`), assay (`merfish`), the gene dictionary, per-assay gene-mean statistics, both checkpoints, and feature toggles (`use_hvg`, `use_batch`, `use_spatial`, `weight_mode="expression"`).

> [!TIP]
> The commented-out model lists in both benchmark harnesses reveal BrainBeacon's full ablation taxonomy — dozens of `bbcell_*`, `bbcellformer_*`, and `brainbeacon_*` checkpoint variants spanning cell-detection weights (`cd0.01`–`cd0.1`), feature toggles (`nogid`, `lin`), and fit regimes. When reproducing paper numbers, the uncommented entries are the canonical configuration; the commented ones are documented ablations, not dead code.

Sources: [downstream_tasks/cell_clustering/bbcell_clustering_heffel2024.py](downstream_tasks/cell_clustering/bbcell_clustering_heffel2024.py#L29-L89), [downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py](downstream_tasks/cell_clustering/benchmark_clustering_heffel2024.py#L224-L258), [brainbeacon/pipeline/cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L1652-L1689)

## Environment and Path Configuration

All scripts share a fixed `BASE_DIR`-anchored layout (currently hardcoded to a local path at the top of each `main()`). Adapt them to your machine by editing `BASE_DIR` and the prior-knowledge paths, following the contract documented in `downstream_tasks/readme.md`:

| Resource | Expected File | Role |
|---|---|---|
| Project root | `BASE_DIR = /path/to/BrainBeacon/` | Anchor for `data/`, `pretrained/`, outputs |
| Gene dictionary | `model_h5ad_1211.h5ad` | Gene-ID → symbol/homology mapping for tokenization |
| ESM2 embeddings | `esm2_embeddings_d5120.pt` | Precomputed protein embeddings used by Stage 1 |
| Gene statistics | `stereo-seq_gene_nonzero_means_metacell_2.npy` | Per-gene non-zero means for normalization |
| Benchmark input | `data/MERFISH_Human_Heffel2024Temporally3D/processed/Heffel2024Temporally3D.h5ad` | The public dataset under test |

Sources: [downstream_tasks/readme.md](downstream_tasks/readme.md#L10-L50), [downstream_tasks/readme.md](downstream_tasks/readme.md#L75-L86), [downstream_tasks/cell_clustering/bbcell_clustering_heffel2024.py](downstream_tasks/cell_clustering/bbcell_clustering_heffel2024.py#L26-L53)

## Adapting the Scripts: Known Friction Points

For intermediate developers integrating these scripts into a fresh checkout, three adaptation points recur. First, `bbcell_clustering_heffel2024.py` imports from legacy module paths (`model.utils`, `model.pipeline.cell_embedding`, `config.config_cdniche`) that predate the current `brainbeacon.*` package layout — remap them to `brainbeacon.pipeline.cell_embedding` and the config modules under `brainbeacon/configs/`. Second, all paths are hardcoded constants rather than CLI arguments; the intended workflow is in-place editing per the readme's checklist. Third, the annotation harness reads embeddings from the *clustering* output directory (`downstream_tasks/cell_clustering/outputs/{dataset_name}`), so the clustering-side embedding generation must complete before annotation benchmarking starts.

Sources: [downstream_tasks/cell_clustering/bbcell_clustering_heffel2024.py](downstream_tasks/cell_clustering/bbcell_clustering_heffel2024.py#L13-L17), [downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py](downstream_tasks/cell_annotation/benchmark_zslogreg_heffel2024.py#L271-L272), [downstream_tasks/readme.md](downstream_tasks/readme.md#L65-L84)

## Where to Go Next

To understand what the benchmark metrics mean and how BrainBeacon's `evaluation/` module generalizes them beyond these scripts, continue with [Clustering and Annotation Metrics](20-clustering-and-annotation-metrics). For the embedding pipelines that feed the `.npz` contract, see [Cell and Gene Embedding Pipelines](13-cell-and-gene-embedding-pipelines) and [Pooling and Readout Strategies](14-pooling-and-readout-strategies). For the checkpoint naming conventions referenced by the ablation lists, consult [Pretrained Weights and Data Setup](3-pretrained-weights-and-data-setup) and [Configuration System Reference](19-configuration-system-reference). Notebook-based downstream workflows that complement these scripted benchmarks are cataloged in [Tutorial Notebooks Guide](4-tutorial-notebooks-guide), with label-transfer-specific evaluation covered in [Cell Label Transfer Methods](15-cell-label-transfer-methods).
